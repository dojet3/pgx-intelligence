"""Command-line interface.

    pgx setup                      stage 0: resolve gene coordinates (Ensembl)
    pgx fetch giab HG002           download PGx regions of a public genome
    pgx fetch 1kgp HG00096
    pgx callable -i <bam|cram>     stage 0b: callable regions from an alignment
    pgx analyze -i <vcf> [-b bed]  run the whole pipeline
    pgx validate / normalize       run single stages for inspection
    pgx serve                      start the web API + frontend
"""
from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path

import typer
import yaml

from .ingestion import validate_vcf
from .models import Status
from .runs import read_pointer, storage_id_for

ROOT = Path(__file__).resolve().parents[2]
app = typer.Typer(add_completion=False, help="PGx Intelligence - research pharmacogenomics pipeline",
                  no_args_is_help=True)


def _ca_bundle() -> None:
    """htslib (remote VCF/FASTA access) reads CURL_CA_BUNDLE behind TLS-inspecting proxies."""
    for cand in (os.getenv("CURL_CA_BUNDLE"), os.getenv("REQUESTS_CA_BUNDLE"),
                 str(Path.home() / ".ccr/ca-bundle.crt")):
        if cand and Path(cand).exists():
            os.environ.setdefault("CURL_CA_BUNDLE", cand)
            return


@app.command()
def setup(ensembl_release: int | None = typer.Option(
        None, "--ensembl-release",
        help="pin the Ensembl release; fails if the server serves another (coordinates move)")) -> None:
    """Stage 0: resolve GRCh38 gene coordinates from Ensembl and write the target BED."""
    from .references import resolve_gene_regions, write_bed
    _ca_bundle()
    reg = resolve_gene_regions(ROOT / "config/genes.yaml", ROOT / "data/references/gene_regions.json",
                               release=ensembl_release)
    write_bed(reg, ROOT / "data/references/pgx_targets.bed")
    for g, r in reg["genes"].items():
        typer.echo(f"  {g:8} {r['chrom']}:{r['start']:,}-{r['end']:,}  ({r['ensembl_id']})")
    typer.echo(f"Ensembl release {reg['ensembl_release']} -> data/references/gene_regions.json")


@app.command()
def fetch(
    source: str = typer.Argument(..., help="giab | 1kgp"),
    sample: str = typer.Argument(..., help="GIAB: HG001-HG005; 1kgp: any of the 3,202 sample IDs"),
    out_dir: Path = typer.Option(ROOT / "data/samples", "--out"),
) -> None:
    """Download only the PGx regions of a public genome (+ confident BED for GIAB)."""
    import requests

    from .references import extract_regions
    from .sources import KGP_RAW, giab_urls
    _ca_bundle()
    regions_file = ROOT / "data/references/gene_regions.json"
    if not regions_file.exists():
        typer.echo("Run `pgx setup` first.")
        raise typer.Exit(1)
    regions = json.loads(regions_file.read_text())
    if source == "giab":
        vcf_url, bed_url = giab_urls(sample)
        out = extract_regions(vcf_url, regions, out_dir / f"{sample}_giab_pgx.vcf.gz")
        bed = ROOT / f"data/references/{sample}_GRCh38_v4.2.1_benchmark.bed"
        if not bed.exists():
            r = requests.get(bed_url, timeout=300, verify=os.getenv("CURL_CA_BUNDLE", True))
            r.raise_for_status()
            bed.write_bytes(r.content)
        typer.echo(f"VCF: {out}\nBED: {bed}\nNext: pgx analyze -i {out} -b {bed} --qc-profile truth_set")
    elif source == "1kgp":
        out = extract_regions(KGP_RAW, regions, out_dir / f"{sample}_1kgp_raw_pgx.vcf.gz", sample=sample)
        typer.echo(f"VCF: {out}  (joint-called, VQSR filters kept; no confident BED)\n"
                   f"Next: pgx analyze -i {out}")
    else:
        typer.echo("source must be giab or 1kgp")
        raise typer.Exit(1)


@app.command("callable")
def callable_regions(
    input: str = typer.Option(..., "--input", "-i", help="BAM or CRAM, local path or URL"),
    output: Path = typer.Option(..., "--output", "-o", help="BED to write; the summary goes next to it as .json"),
    regions: Path | None = typer.Option(None, help="BED of regions to assess "
                                                   "(default: data/references/pgx_targets.bed)"),
    reference: Path | None = typer.Option(None, help="GRCh38 FASTA, required for a CRAM"),
    index: Path | None = typer.Option(None, help="alignment index, if it is not beside the file"),
    min_depth: int = typer.Option(10, help="reads needed to call a position assessed"),
    min_mapq: int = typer.Option(20, help="ignore reads below this mapping quality"),
    min_baseq: int = typer.Option(20, help="ignore bases below this base quality"),
    allow_unread_regions: bool = typer.Option(False, "--allow-unread-regions",
                                              help="write the BED even if a region returned no reads at all"),
    force: bool = typer.Option(False, "--force", help="replace existing output files"),
) -> None:
    """Stage 0b: the regions an alignment actually assessed, as a BED for `analyze -b`.

    A variant-only VCF cannot distinguish "reference here" from "never looked here". This
    answers the second half from the reads. It does not establish that a covered position is
    homozygous reference: the alignment must be the same sample as the VCF and come from a
    compatible calling workflow, and an alternate allele the caller missed or a filter dropped
    is invisible here. The thresholds are a policy choice, recorded in the JSON summary.
    """
    from pydantic import ValidationError

    from .coverage import (
        CoverageError,
        DepthThresholds,
        depth_profile,
        merge_regions,
        source_name,
        summarise,
        validate_regions,
        write_bed,
    )
    _ca_bundle()
    bed = regions or ROOT / "data/references/pgx_targets.bed"
    sidecar = output.with_suffix(".json")
    alignment = None if "://" in input else Path(input)
    try:
        _check_outputs(output, sidecar, [bed, reference, index, alignment], force)
    except ValueError as e:
        typer.echo(str(e))
        raise typer.Exit(1) from None
    try:
        thresholds = DepthThresholds(min_depth=min_depth, min_mapq=min_mapq, min_baseq=min_baseq)
    except ValidationError as e:
        bad = ", ".join(str(err["loc"][0]) for err in e.errors())
        typer.echo(f"invalid threshold ({bad}): min-depth must be at least 1 and the quality "
                   "floors cannot be negative")
        raise typer.Exit(1) from None
    try:
        genes = _regions_by_gene(bed)
        spans = merge_regions(validate_regions(span for spans_of_gene in genes.values()
                                               for span in spans_of_gene))
    except (OSError, ValueError, CoverageError) as e:
        typer.echo(f"cannot use the regions BED {bed.name}: {e}")
        raise typer.Exit(1) from None
    try:
        report, intervals = summarise(depth_profile(input, spans, thresholds, reference, index), thresholds,
                                      regions_bp=sum(e - s for _, s, e in spans),
                                      source=source_name(input), genes=genes)
        output.parent.mkdir(parents=True, exist_ok=True)
        _check_read(report, output, sidecar, allow_unread_regions)
        _write_both(intervals, report, output, sidecar, write_bed)
    except CoverageError as e:
        typer.echo(str(e))
        raise typer.Exit(1) from None
    except OSError as e:
        typer.echo(f"cannot write the output: {e}")
        raise typer.Exit(1) from None
    pct = 100 * report.callable_bp / report.regions_bp if report.regions_bp else 0.0
    typer.echo(f"{report.callable_bp:,}/{report.regions_bp:,} bp callable ({pct:.1f}%) in "
               f"{report.intervals:,} intervals, mean depth {report.mean_depth}")
    for gene, g in report.genes.items():
        typer.echo(f"  {gene:9} {g['callable']:>7,}/{g['positions']:<7,} {100 * g['fraction']:5.1f}%")
    typer.echo(f"-> {output} and {sidecar.name}")


def _check_outputs(output: Path, sidecar: Path, inputs: list[Path | None], force: bool) -> None:
    """Refuse to write over an input, over the other output, or over an earlier run.

    `pgx callable -i x.bam -o x.bam` would destroy the alignment, because the whole file is read
    before anything is written. The two outputs may also be the same file - a hard link between
    the BED and the .json defeats a comparison of names - in which case one would silently
    contain the other. An earlier run's pair is kept unless --force, so a failed re-run cannot
    leave a stale BED standing beside a fresh summary, possibly from a different sample.
    """
    if output.suffix.lower() != ".bed":
        raise ValueError(f"--output must end in .bed, not {output.suffix or 'nothing'}")
    def key(path: Path) -> tuple:
        resolved = path.expanduser().resolve()
        try:                                          # same file under another name, or a hard link
            st = resolved.stat()
            return (st.st_dev, st.st_ino)
        except OSError:
            return (str(resolved),)
    taken = {key(p): p for p in inputs if p is not None}
    for out in (output, sidecar, output.with_suffix(".failed.json")):
        clash = taken.get(key(out))
        if clash is not None:
            raise ValueError(f"{out.name} would overwrite the input {clash.name}; choose another --output")
    if output.exists() and sidecar.exists() and key(output) == key(sidecar):
        raise ValueError(f"{output.name} and {sidecar.name} are the same file; the summary would "
                         "overwrite the BED. Choose another --output")
    if not force:
        existing = [p.name for p in (output, sidecar) if p.exists()]
        if existing:
            raise ValueError(f"{' and '.join(existing)} already exist(s); pass --force to replace, "
                             "or choose another --output")


def _staged(beside: Path, prefix: str) -> Path:
    """A uniquely named scratch file in the output directory.

    A name derived from the output path (`<output>.part`) is predictable, so it can land on a
    file the caller gave as an input, and two runs sharing a directory can collide. mkstemp
    creates the file itself and never returns a name that already exists.
    """
    fd, name = tempfile.mkstemp(dir=beside, prefix=f".{prefix}-", suffix=".part")
    os.close(fd)
    return Path(name)


def _write_both(intervals, report, output: Path, sidecar: Path, write_bed) -> None:
    """Put the BED and its summary in place together, each staged first.

    The two describe one measurement, so a reader must not find one of them left over from
    another run. This is not a transaction: the two renames cannot be made atomic as a pair, and
    the window between them is where a failure can still be observed by a concurrent reader.
    What is guaranteed is that a failure of the second rename is undone - whatever stood at the
    output path before is put back, or it is removed if nothing did - so no run ends with a new
    BED beside an older summary.
    """
    bed_part = _staged(output.parent, output.stem)
    json_part = _staged(output.parent, sidecar.stem)
    previous: Path | None = None
    try:
        write_bed(intervals, bed_part)
        json_part.write_text(report.model_dump_json(indent=2))
        if output.exists():
            previous = _staged(output.parent, f"{output.stem}-previous")
            os.replace(output, previous)
        os.replace(bed_part, output)
        try:
            os.replace(json_part, sidecar)
        except OSError:
            if previous is not None:
                os.replace(previous, output)
                previous = None
            else:
                output.unlink(missing_ok=True)
            raise
    finally:
        for part in (bed_part, json_part, previous):
            if part is not None:
                part.unlink(missing_ok=True)


def _check_read(report, output: Path, sidecar: Path, allowed: bool) -> None:
    """Refuse to write a BED built from regions that returned no reads at all.

    A region that was never read and a region with no coverage are the same thing to a depth
    measurement, and the difference matters: a BED missing a gene silently removes the evidence
    for it, which is the confusion this command exists to prevent. A transient remote failure is
    the common cause, so failing is usually the right answer and retrying costs nothing.

    The summary goes to a separate `.failed.json` so that a failed run never leaves a file a
    later reader would take for the result, and any pair this run was told to replace is removed
    rather than left standing with contents from another run, or another sample.
    """
    unread = report.regions_without_a_single_read
    if not unread or allowed:
        return
    failed = output.with_suffix(".failed.json")
    failed.write_text(report.model_dump_json(indent=2))
    replaced = [p.name for p in (output, sidecar) if p.exists()]
    for stale in (output, sidecar):
        stale.unlink(missing_ok=True)
    also = f" {' and '.join(replaced)} from an earlier run were removed." if replaced else ""
    typer.echo(f"no reads at all in {', '.join(unread)}; the alignment may be unreachable or "
               f"truncated, or those regions may be absent from it. The BED was not written "
               f"because it would silently drop the evidence there. Details in {failed.name}."
               f"{also} Re-run, or pass --allow-unread-regions if the regions really hold no reads.")
    raise typer.Exit(1)


def _regions_by_gene(bed: Path) -> dict[str, list[tuple[str, int, int]]]:
    """Read a regions BED into gene -> spans. Column 4 names the gene; whitespace separates."""
    genes: dict[str, list[tuple[str, int, int]]] = {}
    for n, line in enumerate(bed.read_text().splitlines(), 1):
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        cols = line.split()
        if len(cols) < 3:
            raise ValueError(f"line {n} has {len(cols)} column(s), expected at least 3")
        try:
            span = (cols[0], int(cols[1]), int(cols[2]))
        except ValueError as e:
            raise ValueError(f"line {n}: {e}") from None
        genes.setdefault(cols[3] if len(cols) > 3 else "regions", []).append(span)
    if not genes:
        raise ValueError("no regions found")
    return genes


@app.command()
def analyze(
    input: Path = typer.Option(..., "--input", "-i", help="bgzipped, indexed VCF (GRCh38)"),
    sample: str | None = typer.Option(None, "--sample", "-s"),
    callable_bed: Path | None = typer.Option(None, "--callable-bed", "-b",
                                             help="confident/callable regions (e.g. GIAB BED)"),
    output: Path = typer.Option(Path("outputs"), "--output", "-o"),
    no_annotation: bool = typer.Option(False, "--no-annotation", help="skip Ensembl VEP"),
    no_pharmcat: bool = typer.Option(False, "--no-pharmcat", help="skip PharmCAT comparison"),
    explain: str = typer.Option("template", help="template | llm | none"),
    max_missing: float = typer.Option(0.5, help="no-call a gene above this fraction of missing positions"),
    qc_profile: str | None = typer.Option(None, "--qc-profile",
                                          help="QC profile from config/quality.yaml: default | truth_set"),
    pharmcat_native: bool = typer.Option(False, "--pharmcat-native",
                                         help="also run PharmCAT's own preprocessor + jar on the original VCF"),
    reference_fasta: Path | None = typer.Option(None, "--reference-fasta",
                                                help="local GRCh38 FASTA (+ .fai), required by --pharmcat-native"),
    native_absent_to_ref: bool = typer.Option(False, "--native-absent-to-ref",
                                              help="sensitivity run: PharmCAT preprocessor --absent-to-ref "
                                                   "(only for VCFs known to be reference at absent sites)"),
) -> None:
    """Run all stages and write report.html + findings.json."""
    from .interpretation.matcher import short_name
    from .pipeline import RunOptions, run
    _ca_bundle()
    manifest, findings = run(RunOptions(
        input_vcf=input, sample=sample, output_dir=output, callable_bed=callable_bed,
        annotate=not no_annotation, pharmcat=not no_pharmcat, explain=explain,
        max_missing_fraction=max_missing, qc_profile=qc_profile,
        pharmcat_native=pharmcat_native, reference_fasta=reference_fasta,
        native_absent_to_ref=native_absent_to_ref))
    if findings is None:
        typer.echo("Pipeline stopped - see manifest.json")
        raise typer.Exit(1)
    typer.echo("")
    for g in findings.genes:
        pc = "" if g.concordant_with_pharmcat is None else (
            "  [PharmCAT agrees]" if g.concordant_with_pharmcat
            else f"  [PharmCAT: {', '.join(map(short_name, g.pharmcat_diplotypes or [])) or 'no call'}]")
        dips = " or ".join(short_name(d) for d in g.diplotypes) or "-"
        typer.echo(f"  {g.gene:8} {dips:34} {(g.phenotype or '-'):28} {g.status}{pc}")
        for line in uncertainty_lines(g):
            typer.echo(f"  {'':8} {line}")
    provisional = [r for r in findings.drug_guidance.matched if r.provisional]
    if provisional:
        impacts = [r.provisional_impact for r in provisional]
        same = impacts.count("same_advice")
        flagged = sum(1 for r in provisional if r.provisional_impact == "same_advice" and r.strength_differs)
        typer.echo(f"\nProvisional guidance: {impacts.count('different_advice')} change with the open "
                   f"question, {same} keep the same CPIC text"
                   + (f" ({flagged} of them with a different evidence strength)" if flagged else "")
                   + (f", {impacts.count('unknown')} undetermined" if "unknown" in impacts else "")
                   + " (see the report for the alternatives)")
    cc = findings.native_crosscheck
    if cc is not None:
        typer.echo("\nNative PharmCAT cross-check (original VCF, PharmCAT preprocessor"
                   + (", --absent-to-ref" if cc.absent_to_ref else "") + "):")
        if cc.status != "OK":
            typer.echo(f"  {cc.status} ({cc.error_kind}): {cc.error}  - the report was still produced")
        for c in cc.genes:
            typer.echo(f"  {c.gene:8} diplotype {c.diplotype_verdict:22} preferred phenotype {c.phenotype_agreement:15}"
                       + (f" possible factors: {'; '.join(c.possible_factors)}" if c.possible_factors else ""))
        if cc.status == "OK":
            typer.echo(f"  CPIC drug lists identical: {cc.drug_lists_identical}")
    typer.echo(f"\nRun {manifest.run_id} (published as LATEST for {findings.sample})")
    typer.echo(f"Report: {Path(manifest.run_dir or '') / 'report.html'}")


def uncertainty_lines(g) -> list[str]:
    """One-line notes under a gene in the summary: what would resolve it, or why it is a no-call."""
    lines = []
    for p in g.resolving_positions:
        options = "; ".join(f"{gt} {' or '.join(oc)}" for gt, oc in p.outcomes_by_genotype.items())
        verdict = "may settle it" if p.resolves_fully else "narrows only"
        lines.append(f"would resolve: {p.rsid or p.position} ({p.source}, {verdict}) - {options}")
    d = g.no_call_detail
    if d is not None:
        hypo = (f"; if assumed reference: {d.hypothetical_diplotype} (hypothetical, not a result)"
                if d.hypothetical_diplotype else "")
        lines.append(f"no call by policy: {d.missing}/{d.total} positions uncalled, "
                     f"limit {d.threshold:.0%}{hypo}")
    return lines


@app.command()
def validate(
    input: Path = typer.Option(..., "--input", "-i"),
    sample: str | None = typer.Option(None, "--sample", "-s"),
    build: str = typer.Option("GRCh38", "--build"),
    max_records: int = typer.Option(200_000, help="0 = scan whole file"),
    output: Path = typer.Option(Path("outputs"), "--output", "-o"),
) -> None:
    """Stage 1 only: validate the input VCF and write 01_ingestion.json."""
    report = validate_vcf(input, sample, build, max_records or None)
    output.mkdir(parents=True, exist_ok=True)
    out_dir = output / storage_id_for(output, report.sample_id or "unknown_sample")
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "01_ingestion.json").write_text(report.model_dump_json(indent=2))
    typer.echo(f"Status: {report.validation_status.value}   ->  {out_dir / '01_ingestion.json'}")
    for issue in report.issues:
        typer.echo(f"  [{issue.level.value}] {issue.code}: {issue.message}")
    if report.validation_status == Status.FAIL:
        raise typer.Exit(code=1)


@app.command()
def normalize(
    input: Path = typer.Option(..., "--input", "-i"),
    sample: str = typer.Option(..., "--sample", "-s"),
    output: Path = typer.Option(Path("outputs"), "--output", "-o"),
) -> None:
    """Stage 2 only: left-align, split multiallelics, flag het-alt genotypes, check REF."""
    from .normalization import normalize_vcf
    _ca_bundle()
    ref = yaml.safe_load((ROOT / "config/pipeline.yaml").read_text())["reference"]["fasta"]
    output.mkdir(parents=True, exist_ok=True)
    out_dir = output / storage_id_for(output, sample)
    report = normalize_vcf(input, ref, out_dir / "normalized.vcf.gz", sample)
    (out_dir / "02_normalization.json").write_text(report.model_dump_json(indent=2))
    typer.echo(f"Status: {report.validation_status.value}   in={report.records_in} out={report.records_out} "
               f"split={report.split_records} realigned={report.realigned_records} "
               f"ref_mismatch={report.ref_mismatches}")
    for issue in report.issues:
        typer.echo(f"  [{issue.level.value}] {issue.code}: {issue.message}")


@app.command()
def latest(
    sample: str = typer.Argument(..., help="storage ID (folder name under outputs/)"),
    output: Path = typer.Option(Path("outputs"), "--output", "-o"),
) -> None:
    """Print the directory of the latest successful run of a sample."""
    run_dir = read_pointer(output / sample)
    if run_dir is None:
        typer.echo(f"No successful run for {sample} under {output}")
        raise typer.Exit(1)
    typer.echo(run_dir)


@app.command()
def benchmark(
    truth: Path = typer.Option(..., help="truth VCF after stage 2 (e.g. outputs/HG001/normalized.vcf.gz)"),
    query: Path = typer.Option(..., help="query VCF after stage 3 (e.g. outputs/NA12878/qc.vcf.gz)"),
    bed: Path = typer.Option(..., help="confident-region BED of the truth set"),
    sample: str | None = typer.Option(None, help="sample name in the query VCF"),
    out: Path | None = typer.Option(None, help="write JSON here"),
) -> None:
    """Precision / recall of a call set against a GIAB truth set (inside confident regions)."""
    from .benchmark import benchmark as bm
    r = bm(truth, query, bed, sample)
    typer.echo(f"TP={r.tp} FP={r.fp} FN={r.fn}  precision={r.precision} recall={r.recall} "
               f"F1={r.f1}  genotype concordance={r.genotype_concordance}")
    for k, v in r.by_type.items():
        typer.echo(f"  {k:6} {v}")
    if out:
        out.write_text(r.model_dump_json(indent=2))


@app.command()
def serve(host: str = "127.0.0.1", port: int = 8000) -> None:
    """Start the REST API and the web frontend (http://127.0.0.1:8000). Local demo: no authentication."""
    import uvicorn
    if host not in ("127.0.0.1", "localhost", "::1"):
        typer.secho(f"WARNING: binding to {host} exposes an unauthenticated API with genomic results "
                    "to the network. Use only on a trusted, isolated network.", fg=typer.colors.RED)
    _ca_bundle()
    uvicorn.run("pgx.api.app:app", host=host, port=port)


if __name__ == "__main__":
    app()

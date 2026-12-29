#!/usr/bin/env python3
"""Validate calls against the GeT-RM consensus, one 1000 Genomes sample at a time.

Per sample: fetch the PGx subset of the joint-called 1000 Genomes VCF, derive a callable-regions
BED from that sample's 30x CRAM so absent positions become evidence where the reads support it,
analyse, and compare each gene against the published consensus.

What this does NOT establish: GeT-RM is a laboratory consensus, so agreement is agreement between
this pipeline and that consensus, and the verdicts are reported separately rather than summed into
an accuracy figure. See docs/VALIDATION.md.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
import time
from datetime import UTC, datetime
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from run_validation import environment, reference_info, sha256  # noqa: E402

from pgx.getrm import compare_call, load_truth  # noqa: E402

GENES = [g["symbol"] for g in yaml.safe_load((ROOT / "config/genes.yaml").read_text())["genes"]]
VERDICTS = ["AGREE", "AMBIGUOUS", "DISAGREE", "ABSTAIN", "UNCERTAIN_TRUTH", "NO_TRUTH"]
FETCH_ATTEMPTS = 3        # the public 1000 Genomes VCF drops a read now and then


def cram_urls(index_url: str, samples: list[str], cache: Path) -> dict[str, str]:
    """sample -> CRAM URL, from the 1000 Genomes sequence index."""
    if not cache.exists():
        cache.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["curl", "-fsSL", "--retry", "5", "--retry-all-errors", "--retry-delay", "10",
                        "-o", str(cache), index_url], check=True)
    found = {}
    for line in cache.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) > 9 and fields[0].endswith(".cram") and fields[9] in samples:
            found[fields[9]] = fields[0].replace("ftp://", "https://")
    return found


def fetch_index(cram: str, work: Path) -> Path | None:
    """Each CRAM needs its own .crai, which EBI serves through a redirect htslib does not follow.

    Fetched here rather than passed in, so a run over several samples is not limited to one index.
    """
    index = work / (cram.rsplit("/", 1)[-1] + ".crai")
    if index.exists() and index.stat().st_size:
        return index
    index.parent.mkdir(parents=True, exist_ok=True)
    proc = subprocess.run(["curl", "-fsSL", "--retry", "5", "--retry-all-errors", "--retry-delay",
                           "15", "--connect-timeout", "30", "--remove-on-error",
                           "-o", str(index), cram + ".crai"], capture_output=True, text=True)
    if proc.returncode != 0 or not index.exists() or not index.stat().st_size:
        return None
    return index


def run(cmd: list[str], out: Path, label: str) -> tuple[int, float]:
    """Run one step, keeping its output beside the results rather than on this terminal."""
    start = time.time()
    with open(out / f"{label}.log", "w") as log:
        proc = subprocess.run(cmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
    return proc.returncode, round(time.time() - start, 1)


def analyse(sample: str, cram: str, reference: Path, index: Path | None, work: Path) -> dict:  # noqa: PLR0911
    """Fetch, build a callable BED, analyse. Returns the record for this sample."""
    record: dict = {"sample": sample, "cram": cram.rsplit("/", 1)[-1], "steps": {}}
    work.mkdir(parents=True, exist_ok=True)

    vcf = ROOT / f"data/samples/{sample}_1kgp_raw_pgx.vcf.gz"
    attempts = []
    for attempt in range(1, FETCH_ATTEMPTS + 1):
        code, secs = run([sys.executable, "-m", "pgx.cli", "fetch", "1kgp", sample], work, "fetch")
        attempts.append({"exit_code": code, "wall_seconds": secs})
        if code == 0 and vcf.exists():
            break
        if attempt < FETCH_ATTEMPTS:
            time.sleep(30 * attempt)       # the public VCF drops a read now and then
    record["steps"]["fetch"] = {**attempts[-1], "attempts": len(attempts)}
    if attempts[-1]["exit_code"] != 0 or not vcf.exists():
        record["error"] = (f"could not fetch the PGx subset after {len(attempts)} attempts "
                           "(see fetch.log)")
        return record

    crai = index or fetch_index(cram, work)
    if crai is None:
        record["error"] = "could not fetch the CRAM index"
        return record
    bed = work / f"{sample}_callable.bed"
    callable_cmd = [sys.executable, "-m", "pgx.cli", "callable", "-i", cram, "-o", str(bed),
                    "--reference", str(reference), "--index", str(crai), "--force"]
    code, secs = run(callable_cmd, work, "callable")
    record["steps"]["callable"] = {"exit_code": code, "wall_seconds": secs}
    if code != 0 or not bed.exists():
        record["error"] = "could not derive callable regions from the CRAM"
        return record
    summary = bed.with_suffix(".json")
    if summary.exists():
        detail = json.loads(summary.read_text())
        record["callable"] = {k: detail[k] for k in
                              ("callable_bp", "regions_bp", "mean_depth", "intervals") if k in detail}

    code, secs = run([sys.executable, "-m", "pgx.cli", "analyze", "-i", str(vcf), "-b", str(bed),
                      "--no-annotation", "-o", str(work / "runs")], work, "analyze")
    record["steps"]["analyze"] = {"exit_code": code, "wall_seconds": secs}
    findings = sorted((work / "runs").rglob("findings.json"))
    if code != 0 or not findings:
        record["error"] = "the analysis did not produce findings"
        return record
    record["findings"] = json.loads(findings[-1].read_text())
    return record


def _variant_sets(gene: str) -> dict[str, frozenset[tuple[int, str]]]:
    """Each named allele's non-reference defining variants, read from the translation file.

    Used only to describe a disagreement, never to decide one. Two tools can name the same
    chromosome differently when one assay tested a variant the other did not, and the definitions
    both tools read are the place that is visible.
    """
    path = ROOT / f"data/references/pharmcat/alleles/{gene}_translation.json"
    if not path.exists():
        return {}
    body = json.loads(path.read_text())
    positions = [v["position"] for v in body["variants"]]
    reference = next((a for a in body["namedAlleles"] if a.get("reference")), None)
    ref_alleles = dict(zip(positions, reference["alleles"], strict=True)) if reference else {}
    out = {}
    for allele in body["namedAlleles"]:
        out[allele["name"]] = frozenset(
            (p, v) for p, v in zip(positions, allele["alleles"], strict=True)
            if v and v != ref_alleles.get(p))
    return out


def refines(gene: str, ours: list[str], consensus: str) -> bool | None:
    """Whether our single call is the consensus plus more: same chromosomes, finer names.

    True when, for some pairing, every non-reference variant defining each consensus allele also
    defines ours. CYP4F2 *4 is *3 plus rs3093105, and SLCO1B1 *37 carries one variant where *1
    carries none, so an assay that did not test those variants reports the coarser name. This is
    reported beside the verdict; the verdict itself stays a plain comparison of what each tool
    wrote, so nothing is quietly reclassified as agreement.
    """
    variants = _variant_sets(gene)
    if len(ours) != 1 or not variants:
        return None
    mine = [a.strip() for a in ours[0].split("/")]
    theirs = [a.strip() for a in consensus.split("/")]
    if len(mine) != 2 or len(theirs) != 2:
        return None
    if any(a not in variants for a in mine + theirs):
        return None
    return any(all(variants[theirs[i]] <= variants[mine[order[i]]] for i in (0, 1))
               for order in ((0, 1), (1, 0)))


def reuse(sample: str, cram: str, work: Path) -> dict:
    """Rebuild a sample's record from a run already on disk, so the summary can be regenerated
    without reading the alignment again."""
    record: dict = {"sample": sample, "cram": cram.rsplit("/", 1)[-1], "steps": {}, "reused": True}
    summary = work / f"{sample}_callable.json"
    if summary.exists():
        detail = json.loads(summary.read_text())
        record["callable"] = {k: detail[k] for k in
                              ("callable_bp", "regions_bp", "mean_depth", "intervals") if k in detail}
    findings = sorted((work / "runs").rglob("findings.json")) if (work / "runs").exists() else []
    if not findings:
        record["error"] = "no findings on disk for this sample"
        return record
    record["findings"] = json.loads(findings[-1].read_text())
    return record


def unknown_alleles(gene: str, consensus: str) -> list[str]:
    """Consensus allele names the current definitions do not carry at all.

    GeT-RM published some genotypes under earlier nomenclature - SLCO1B1 *1B and *17 appear in the
    2016 characterisation and are not names in the vendored PharmCAT definitions - so a comparison
    across nomenclature versions can differ without the two tools disagreeing about any variant.
    Sub-allele names are resolved to their parent, as the matcher does.
    """
    path = ROOT / f"data/references/pharmcat/alleles/{gene}_translation.json"
    if not path.exists():
        return []
    body = json.loads(path.read_text())
    known = set()
    for allele in body["namedAlleles"]:
        known.add(allele["name"])
        known.add(allele["name"].split(".")[0])      # *45.001 -> *45
    return [a.strip() for a in consensus.split("/") if a.strip() not in known]


def verdicts_for(findings: dict, truth: dict[str, str]) -> dict[str, dict]:
    """Per gene: our candidates, the consensus, how they stand, and what explains a difference."""
    calls = {g["gene"]: g for g in findings.get("genes", [])}
    out = {}
    for gene in GENES:
        call = calls.get(gene, {})
        ours = call.get("diplotypes", [])
        consensus = truth.get(gene)
        verdict = compare_call(ours, consensus)
        item = {"ours": ours, "getrm": consensus, "verdict": verdict,
                "status": call.get("status"), "phenotype": call.get("phenotype")}
        if verdict in ("DISAGREE", "AMBIGUOUS") and consensus:
            # describe it, do not re-decide it
            item["refines_consensus"] = refines(gene, ours, consensus)
            item["consensus_alleles_not_in_definitions"] = unknown_alleles(gene, consensus)
            item["genotype_only"] = call.get("genotype_only", False)
        out[gene] = item
    return out


def tally(results: list[dict]) -> dict[str, dict[str, int]]:
    """Counts over samples that actually ran. A failed run is reported under `failed`, not as a
    column of ABSTAINs that would look like a conservative call."""
    counts: dict[str, dict[str, int]] = {g: dict.fromkeys(VERDICTS, 0) for g in GENES}
    for r in results:
        if r.get("error"):
            continue
        for gene, item in (r.get("verdicts") or {}).items():
            counts[gene][item["verdict"]] += 1
    return counts


def md_summary(payload: dict) -> str:
    counts = payload["per_gene"]
    lines = ["# GeT-RM validation", "",
             f"{sum(1 for r in payload['samples'] if not r.get('error'))} of "
             f"{len(payload['samples'])} samples from the {payload['source']['name']} "
             f"({payload['source']['version']}), compared gene by gene.", "",
             "GeT-RM is a laboratory consensus across methods and sites, not absolute truth, and the",
             "verdicts below are reported separately rather than summed into an accuracy figure.",
             "`ABSTAIN` is this pipeline declining to call; `UNCERTAIN_TRUTH` is the consensus itself",
             "being qualified; `NO_TRUTH` is a gene the table does not cover for that sample.", "",
             "| Gene | " + " | ".join(VERDICTS) + " |",
             "|---" * (len(VERDICTS) + 1) + "|"]
    for gene in GENES:
        lines.append(f"| {gene} | " + " | ".join(str(counts[gene][v]) for v in VERDICTS) + " |")
    lines += ["", "## Per sample", "", "| Sample | " + " | ".join(GENES) + " |",
              "|---" * (len(GENES) + 1) + "|"]
    for r in payload["samples"]:
        if r.get("error"):
            lines.append(f"| {r['sample']} | " + " | ".join(["run failed"] * len(GENES)) + " |")
            continue
        row = [r["sample"]]
        for gene in GENES:
            item = (r.get("verdicts") or {}).get(gene, {})
            row.append(item.get("verdict", "—").replace("_", " ").lower())
        lines.append("| " + " | ".join(row) + " |")
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser(description="Validate calls against the GeT-RM consensus.")
    ap.add_argument("--reference", type=Path, required=True, help="GRCh38 FASTA for CRAM decoding")
    ap.add_argument("--index", type=Path, default=None,
                    help="a CRAM index to use for every sample; by default each sample's is fetched")
    ap.add_argument("--samples", nargs="*", help="override the samples in config/getrm.yaml")
    ap.add_argument("--limit", type=int, default=None, help="use only the first N samples")
    ap.add_argument("--out", type=Path, default=ROOT / "docs/validation")
    ap.add_argument("--work", type=Path, default=Path(tempfile.gettempdir()) / "getrm",
                    help="where per-sample inputs and logs are kept")
    ap.add_argument("--allow-failures", action="store_true", help="exit 0 even if a sample failed")
    ap.add_argument("--from-work", action="store_true",
                    help="rebuild the summary from runs already in --work, without re-reading CRAMs")
    args = ap.parse_args()

    config = yaml.safe_load((ROOT / "config/getrm.yaml").read_text())
    table = ROOT / "data/references/getrm/consolidated.xlsx"
    digest = sha256(table)
    if digest != config["source"]["sha256"]:
        sys.exit(f"the vendored GeT-RM table does not match the checksum in config/getrm.yaml\n"
                 f"  expected {config['source']['sha256']}\n  found    {digest}")

    samples = args.samples or config["samples"]
    if args.limit:
        samples = samples[: args.limit]
    truth = load_truth(table, GENES, config)
    unknown = [s for s in samples if s not in truth]
    if unknown:
        sys.exit(f"not in the GeT-RM table: {', '.join(unknown)}")

    urls = cram_urls(config["alignments"]["index"], samples, args.work / "sequence.index")
    missing = [s for s in samples if s not in urls]
    if missing:
        sys.exit(f"no 30x CRAM in the 1000 Genomes index for: {', '.join(missing)}")

    records = []
    for n, sample in enumerate(samples, 1):
        print(f"[{n}/{len(samples)}] {sample}", flush=True)
        if args.from_work:
            record = reuse(sample, urls[sample], args.work / sample)
        else:
            record = analyse(sample, urls[sample], args.reference, args.index, args.work / sample)
        # A sample whose run failed contributes no verdicts. Computing them would read every gene
        # as ABSTAIN - this pipeline declining to call - when in fact nothing was analysed.
        if not record.get("error"):
            record["verdicts"] = verdicts_for(record.get("findings") or {}, truth[sample])
        record.pop("findings", None)          # the full findings stay in the run directory
        records.append(record)
        if record.get("error"):
            print(f"    FAILED: {record['error']}", flush=True)
            continue
        for gene, item in record["verdicts"].items():
            if item["verdict"] not in ("NO_TRUTH",):
                print(f"    {gene:8} {item['verdict']:16} ours={item['ours'] or '-'} "
                      f"getrm={item['getrm']}", flush=True)

    payload = {
        "generated_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "environment": environment(),
        "reference": reference_info(args.reference),
        # the YAML carries a date; JSON does not have one
        "source": {k: (v.isoformat() if hasattr(v, "isoformat") else v)
                   for k, v in {**config["source"], "sha256_verified": digest}.items()},
        "alignments": config["alignments"],
        "genes_not_in_table": config.get("genes_not_in_table", []),
        "caveats": [
            "GeT-RM is a laboratory consensus across methods and sites, not absolute truth.",
            "The samples are immortalised cell lines, not patients.",
            "Verdicts are reported separately and never summed into an accuracy figure.",
            "No nomenclature is translated: a legacy allele name reads as a disagreement.",
        ],
        "per_gene": tally(records),
        "samples": records,
    }
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "getrm-v0.2.0.json").write_text(json.dumps(payload, indent=1) + "\n")
    (args.out / "getrm-v0.2.0.md").write_text(md_summary(payload))
    print(f"\nwrote {args.out / 'getrm-v0.2.0.json'} and .md")

    failed = [r["sample"] for r in records if r.get("error")]
    if failed:
        print(f"failed: {', '.join(failed)}", file=sys.stderr)
        if not args.allow_failures:
            sys.exit(1)


if __name__ == "__main__":
    os.environ.setdefault("REF_PATH", "")     # htslib's remote reference registry hangs on CRAM
    main()

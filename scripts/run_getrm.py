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
import re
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

from pgx.getrm import TruthValue, compare_call, load_truth  # noqa: E402
from pgx.runs import read_pointer, storage_id_for  # noqa: E402
from pgx.targets import SOURCES  # noqa: E402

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


def fetch_index(cram: str, work: Path) -> Path | str:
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
        # Return why, not just that it failed. A record saying only "could not fetch the CRAM
        # index" leaves a reader unable to tell a refusing host from a defect here.
        detail = (proc.stderr or proc.stdout or "").strip().splitlines()
        return f"curl exit {proc.returncode}: {detail[-1] if detail else 'no output'}"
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
            # pgx fetch now retries each region's remote read itself; these outer attempts cover
            # a failure of the whole command, not a dropped read mid-region.
            time.sleep(30 * attempt)
    record["steps"]["fetch"] = {**attempts[-1], "attempts": len(attempts)}
    if attempts[-1]["exit_code"] != 0 or not vcf.exists():
        record["error"] = (f"could not fetch the PGx subset after {len(attempts)} attempts "
                           "(see fetch.log)")
        return record

    crai = index or fetch_index(cram, work)
    if isinstance(crai, str):
        record["error"] = f"could not fetch the CRAM index from the public host ({crai})"
        return record
    bed = work / f"{sample}_callable.bed"
    callable_cmd = [sys.executable, "-m", "pgx.cli", "callable", "-i", cram, "-o", str(bed),
                    "--reference", str(reference), "--index", str(crai), "--force"]
    code, secs = run(callable_cmd, work, "callable")
    record["steps"]["callable"] = {"exit_code": code, "wall_seconds": secs}
    if code != 0 or not bed.exists():
        tail = (work / "callable.log").read_text().strip().splitlines() \
            if (work / "callable.log").exists() else []
        record["error"] = ("could not derive callable regions from the CRAM"
                           + (f": {tail[-1]}" if tail else ""))
        return record
    summary = bed.with_suffix(".json")
    if summary.exists():
        detail = json.loads(summary.read_text())
        record["callable"] = {k: detail[k] for k in
                              ("callable_bp", "regions_bp", "mean_depth", "intervals") if k in detail}

    code, secs = run([sys.executable, "-m", "pgx.cli", "analyze", "-i", str(vcf), "-b", str(bed),
                      "--no-annotation", "-o", str(work / "runs")], work, "analyze")
    record["steps"]["analyze"] = {"exit_code": code, "wall_seconds": secs}
    if code != 0:
        record["error"] = "the analysis did not produce findings"
        return record
    # Same pointer the reuse path uses, for the same reason: the newest published run, not whatever
    # a recursive search happens to sort last.
    try:
        run_dir = read_pointer((work / "runs") / storage_id_for(work / "runs", sample))
    except Exception as exc:                                  # noqa: BLE001 - reported, not raised
        record["error"] = f"could not resolve the published run: {exc}"
        return record
    if run_dir is None:
        record["error"] = "the analysis did not publish a run"
        return record
    try:
        record["findings"], record["targets"] = load_run(run_dir, sample)
    except FindingsError as exc:
        record["error"] = str(exc)
        return record
    record["run"] = provenance_of(record["findings"], run_dir)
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
    # Resolve the run through the pipeline's own LATEST pointer, which names the newest run that
    # published successfully. A recursive search for findings.json would pick up an abandoned or
    # half-written run from an earlier attempt and compare it as though it were the result.
    root = work / "runs"
    if not root.exists():
        record["error"] = "no runs directory for this sample"
        return record
    try:
        storage = storage_id_for(root, sample)
        run_dir = read_pointer(root / storage)
    except Exception as exc:                                  # noqa: BLE001 - reported, not raised
        record["error"] = f"could not resolve the published run: {exc}"
        return record
    if run_dir is None:
        record["error"] = "no successfully published run for this sample"
        return record
    try:
        record["findings"], record["targets"] = load_run(run_dir, sample)
    except FindingsError as exc:
        record["error"] = str(exc)
        return record
    record["run"] = provenance_of(record["findings"], run_dir)
    return record


def load_run(run_dir: Path, sample: str) -> tuple[dict, dict]:
    """The findings and the per-position target calls of one published run.

    Malformed JSON is raised as a FindingsError so the caller records it against this sample alone;
    letting a decode error escape would abort a multi-sample run because one run wrote a bad file.
    """
    out = []
    for name in ("findings.json", "04_targets.json"):
        path = run_dir / name
        if not path.exists():
            raise FindingsError(f"{sample}: the published run {run_dir.name} has no {name}")
        try:
            body = json.loads(path.read_text())
        except (json.JSONDecodeError, UnicodeDecodeError) as exc:
            raise FindingsError(f"{sample}: {name} in run {run_dir.name} is not valid JSON: {exc}")\
                from exc
        if not isinstance(body, dict):
            raise FindingsError(f"{sample}: {name} in run {run_dir.name} is not an object")
        out.append(body)
    return out[0], out[1]


def provenance_of(findings: dict, run_dir: Path) -> dict:
    """What identifies the run these verdicts came from.

    Recorded so a reader can tell which analysis produced a verdict and on what inputs, rather than
    assuming the environment that generated the summary is the one that did the analysis.
    """
    body: dict = {
        "run_id": run_dir.name,
        "storage_id": findings.get("storage_id"),
        "analysed_utc": findings.get("generated_at"),
        "pipeline_version": findings.get("pipeline_version"),
    }
    prov = findings.get("provenance")
    if isinstance(prov, dict):
        # The whole provenance block, as the run recorded it: inputs, knowledge-base versions and
        # the QC configuration the call was made under. Filtering it here would mean a reader of
        # the summary cannot tell what the verdicts were computed from.
        body["inputs"] = dict(prov)
    quality = findings.get("quality")
    if isinstance(quality, dict):
        body["quality"] = {
            stage: {k: v for k, v in detail.items() if k != "records"}
            for stage, detail in quality.items() if isinstance(detail, dict)
        }
    return body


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


# The statuses src/pgx/interpretation/matcher.py actually assigns. Anything else in a findings file
# means the file was not written by this matcher, so it is not a result to compare.
CALLING_STATUSES = {"CALLED", "CALLED_WITH_MISSING", "AMBIGUOUS"}
MATCHER_STATUSES = CALLING_STATUSES | {"NO_CALL"}


class FindingsError(RuntimeError):
    """The findings are not a usable record of a run of the requested sample."""


def validate_findings(findings: object, sample: str) -> dict:
    """Reject anything that is not a complete, well-formed run of the sample we asked for.

    Every check here exists because its absence would turn a technical failure into a biological
    statement: a findings file for another sample, a truncated report, a duplicated or missing gene
    record would all otherwise be compared and recorded as this pipeline declining to call.
    """
    if not isinstance(findings, dict):
        raise FindingsError(f"{sample}: findings is {type(findings).__name__}, not an object")
    got = str(findings.get("sample") or "").strip()
    if got != sample:
        raise FindingsError(f"expected findings for {sample}, found {got or 'no sample field'}")
    genes = findings.get("genes")
    if not isinstance(genes, list) or not genes:
        raise FindingsError(f"{sample}: findings carries no gene records")
    seen: dict[str, int] = {}
    for record in genes:
        if not isinstance(record, dict):
            raise FindingsError(
                f"{sample}: a gene record is {type(record).__name__}, not an object")
        gene = record.get("gene")
        if not isinstance(gene, str) or not gene.strip():
            raise FindingsError(f"{sample}: a gene record names {gene!r}, which is not a gene name")
        seen[gene] = seen.get(gene, 0) + 1
    duplicated = sorted(g for g, n in seen.items() if n > 1)
    if duplicated:
        raise FindingsError(f"{sample}: duplicate gene records for {duplicated}")
    absent = [g for g in GENES if g not in seen]
    if absent:
        raise FindingsError(f"{sample}: findings has no record for {absent}")
    for record in genes:
        gene = record["gene"]
        if gene not in GENES:
            continue
        status = record.get("status")
        # Checked for type before membership: an unhashable value such as [] raised TypeError out
        # of the `in` test, ending the run instead of failing this sample.
        if not isinstance(status, str) or status not in MATCHER_STATUSES:
            raise FindingsError(
                f"{sample}: {gene} has status {status!r}, which the matcher does not produce "
                f"(expected one of {sorted(MATCHER_STATUSES)})"
            )
        if "diplotypes" not in record:
            raise FindingsError(f"{sample}: {gene} has no diplotypes field")
        diplotypes = record["diplotypes"]
        if not isinstance(diplotypes, list):
            raise FindingsError(
                f"{sample}: {gene} diplotypes is {type(diplotypes).__name__}, not a list")
        for entry in diplotypes:
            if not isinstance(entry, str) or not entry.strip():
                raise FindingsError(f"{sample}: {gene} has a diplotype that is not a name: {entry!r}")
            # Exactly two allele names around exactly one slash. The comparison splits on "/" and
            # drops empty parts, so "*2/*3/" and "*2//*3" both compared equal to "*2/*3" - a
            # malformed call producing agreement. This checks the diplotypes our own matcher
            # produced; the published consensus is parsed separately and keeps its own forms,
            # such as "(*2)/*3".
            parts = entry.split("/")
            if len(parts) != 2 or not all(part.strip() for part in parts):
                raise FindingsError(
                    f"{sample}: {gene} diplotype {entry!r} is not two allele names separated by "
                    "a single slash"
                )
        # A status and its diplotypes have to agree. The matcher sets NO_CALL when nothing was
        # called and the other three only once it has candidates, so either combination the other
        # way round is a malformed record, not a result - and one of them would otherwise be
        # compared and recorded as agreement.
        if status in CALLING_STATUSES and not diplotypes:
            raise FindingsError(f"{sample}: {gene} is {status} with no diplotype")
        if status == "NO_CALL" and diplotypes:
            raise FindingsError(
                f"{sample}: {gene} is NO_CALL yet carries {len(diplotypes)} diplotype(s)")
    return findings


# Per-position sources that carry a genotype we can compare, and what each means. A reference call
# is a real result: the position was examined and found to carry the reference base. Which kind of
# reference it is still matters to a reader, so the source travels with the genotype.
CALLED_SOURCES = {
    "OBSERVED": "a variant record for this position",
    "REF_CALL": "a reference record for this position",
    "INFERRED_REF": "no record, within a callable region: reference by this pipeline's policy",
}
# The sources the pipeline actually writes come from pgx.targets, so this comparison cannot drift
# from the evidence model it reads. Anything else in a report is not a source this pipeline
# produced, and a near-miss like "REF_CAL" must fail rather than quietly become an abstention.
KNOWN_SOURCES = set(SOURCES)
assert CALLED_SOURCES.keys() <= KNOWN_SOURCES, "CALLED_SOURCES must name real pgx.targets sources"

# A called allele is a run of bases. Validating the representation is what stops a malformed value
# from being joined into a genotype string: alleles like ["C/", "C"] became "C/C/", which the
# diplotype comparison then read as a match for "C/C" because it splits on "/" and drops the empty
# component - a malformed report producing agreement.
# fullmatch, not match: `$` also matches just before a trailing newline, so "C\n" passed this
# check and was joined into "C/C\n", which the comparison then read as "C/C".
BASES = re.compile(r"[ACGTN]+")


def validate_targets(targets: object, sample: str, genes: dict[str, str]) -> dict:
    """Reject a per-position report that is not a usable record of this sample's run.

    Introduced with the per-position comparison, this is a second data boundary, and it needs the
    same identity check as the findings: a report for one sample read against another's findings
    produced agreement when the genotypes happened to match.

    Only the positions the comparison actually needs are validated. A position that was examined and
    came back FAILED_QC or MISSING is a valid result and stays a no-call; what is rejected here is a
    report whose structure cannot be trusted - a missing gene, a missing or duplicated required
    position, or a call whose fields are the wrong shape.
    """
    if not isinstance(targets, dict):
        raise FindingsError(f"{sample}: target calls are {type(targets).__name__}, not an object")
    got = str(targets.get("sample") or "").strip()
    if got != sample:
        raise FindingsError(
            f"expected target calls for {sample}, found {got or 'no sample field'}")
    body = targets.get("genes")
    if not isinstance(body, dict):
        raise FindingsError(f"{sample}: target calls carry no genes object")
    for gene, rsid in genes.items():
        record = body.get(gene)
        if not isinstance(record, dict):
            raise FindingsError(f"{sample}: target calls have no record for {gene}")
        calls = record.get("calls")
        if not isinstance(calls, list):
            raise FindingsError(f"{sample}: {gene} target calls are not a list")
        # The reader walks this list and reads fields off each entry, so every entry has to be an
        # object - a null before the required call passed validation and then raised AttributeError
        # in the reader.
        for position, entry in enumerate(calls):
            if not isinstance(entry, dict):
                raise FindingsError(
                    f"{sample}: {gene} target call {position} is "
                    f"{type(entry).__name__}, not an object")
        # Only this rsID has to be unique. Positions without an rsID are normal and repeat.
        matches = [c for c in calls if c.get("rsid") == rsid]
        if len(matches) != 1:
            raise FindingsError(
                f"{sample}: {gene} target calls name {rsid} {len(matches)} times, expected once")
        call = matches[0]
        source = call.get("source")
        # Matched exactly, not stripped: the reader selects on the exact value, so accepting a
        # padded variant here would let it through validation and then read as a no-call.
        if not isinstance(source, str) or source not in KNOWN_SOURCES:
            raise FindingsError(
                f"{sample}: {gene} {rsid} has source {source!r}, which this pipeline does not "
                f"produce (expected one of {sorted(KNOWN_SOURCES)})"
            )
        if source in CALLED_SOURCES:
            alleles = call.get("alleles")
            if (not isinstance(alleles, list) or len(alleles) != 2
                    or any(not isinstance(b, str) or not BASES.fullmatch(b) for b in alleles)):
                raise FindingsError(
                    f"{sample}: {gene} {rsid} is {source} but its alleles are not a pair of bases: "
                    f"{alleles!r}"
                )
    return targets


def our_variant_genotype(targets: dict, gene: str, rsid: str) -> tuple[list[str], str | None]:
    """Our genotype at one position, as `C/T`, plus the source it came from.

    Read from the per-position target calls rather than from `evidence_variants`, which carries only
    positions that depart from the reference: REF_CALL and INFERRED_REF are filtered out of it, so
    reading it here reported a homozygous reference call as no call at all. A hundred of the 363
    samples in the pinned table have exactly that genotype for VKORC1.

    An absent position is still not a reference genotype. Only an explicit call counts, and
    FAILED_QC, MISSING, UNVERIFIED and AMBIGUOUS yield no call, as they do everywhere else.

    `validate_targets` must have passed for this gene and rsID; it guarantees the position is
    present exactly once and well formed, so anything this returns no call for was examined and
    genuinely produced no usable genotype.
    """
    body = (targets.get("genes") or {}).get(gene) or {}
    for call in body.get("calls") or []:
        if call.get("rsid") != rsid:
            continue
        source = call.get("source")
        if source not in CALLED_SOURCES:
            return [], source
        alleles = call.get("alleles")
        if not isinstance(alleles, list) or len(alleles) != 2:
            return [], source
        if any(not isinstance(b, str) or not b for b in alleles):
            return [], source
        return ["/".join(sorted(alleles))], source
    return [], None


def verdicts_for(findings: dict, truth: dict[str, TruthValue], sample: str,
                 targets: dict | None = None) -> dict[str, dict]:
    """Per gene: our candidates, the consensus, how they stand, and what is known about a difference.

    `findings` must already have passed `validate_findings`; this function assumes a real run and
    reads an absent call as a genuine no-call, which is only true once that holds.
    """
    validate_findings(findings, sample)
    variant_genes = {
        gene: value.rsid for gene, value in truth.items()
        if value.kind == "variant" and gene in GENES and value.rsid
    }
    if variant_genes:
        if targets is None:
            raise FindingsError(
                f"{sample}: {sorted(variant_genes)} are compared per variant and need the "
                "per-position target calls, which were not supplied"
            )
        validate_targets(targets, sample, variant_genes)
    calls = {g["gene"]: g for g in findings.get("genes", [])}
    out = {}
    for gene in GENES:
        call = calls[gene]
        consensus = truth.get(gene)
        source = None
        if consensus is not None and consensus.kind == "variant":
            assert targets is not None       # guaranteed above for every variant gene in truth
            ours, source = our_variant_genotype(targets, gene, consensus.rsid or "")
        else:
            ours = call.get("diplotypes") or []
        verdict = compare_call(ours, consensus)
        item: dict = {
            "ours": ours,
            "getrm": consensus.raw if consensus else None,
            "verdict": verdict,
            "status": call.get("status"),
            "phenotype": call.get("phenotype"),
            "phenotype_resolution": call.get("phenotype_resolution"),
            "compatible_diplotypes": call.get("compatible_diplotypes"),
            "competing_outcomes": call.get("competing_outcomes") or [],
        }
        if consensus is not None and consensus.kind == "variant":
            # Which kind of call produced our genotype: observed, reference record, or reference by
            # policy. A reader can tell these apart rather than seeing one undifferentiated match.
            item["our_evidence_source"] = source
            item["our_evidence_meaning"] = CALLED_SOURCES.get(source or "")
        if consensus is not None:
            item["getrm_detail"] = consensus.as_dict()
        if verdict in ("DISAGREE", "AMBIGUOUS") and consensus is not None:
            # Describe it; do not re-decide it. Both fields below are statements about the current
            # allele definitions, which is all they can be: a subset relationship says our call is
            # compatible with the consensus and more specific, and says nothing about which variants
            # the contributing assays actually tested. Published renamings and per-sample assay
            # evidence are recorded in docs/VALIDATION.md with their sources, not asserted here.
            item["refines_consensus_in_current_definitions"] = refines(gene, ours, consensus.raw)
            item["consensus_alleles_not_in_definitions"] = unknown_alleles(gene, consensus.raw)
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
                    help="a CRAM index for a single-sample run; each sample's is fetched by default")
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
    if args.index is not None and len(samples) > 1:
        # An index belongs to one CRAM. Reusing it across samples would either fail or, worse,
        # decode one sample's alignment against another's index.
        sys.exit("--index applies to a single CRAM; run one sample at a time or omit it so each "
                 "sample's index is fetched")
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
            try:
                record["verdicts"] = verdicts_for(
                    record.get("findings") or {}, truth[sample], sample,
                    targets=record.get("targets"),
                )
            except FindingsError as exc:
                # Unusable findings are a technical failure of this run, recorded as one. Comparing
                # them anyway would publish ABSTAIN verdicts for a run that produced no evidence.
                record["error"] = f"findings rejected: {exc}"
                record.pop("verdicts", None)
        # Both stay in the run directory; the summary carries the verdicts and the provenance that
        # identifies the run they came from.
        record.pop("findings", None)
        record.pop("targets", None)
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
        # The environment this summary was generated in. For a reused run it is NOT necessarily the
        # environment the analysis ran in; each sample's own `run.inputs` and `run.pipeline_version`
        # describe that.
        "summary_environment": environment(),
        "reference": reference_info(args.reference),
        # the YAML carries a date; JSON does not have one
        "source": {k: (v.isoformat() if hasattr(v, "isoformat") else v)
                   for k, v in {**config["source"], "sha256_verified": digest}.items()},
        "alignments": config["alignments"],
        "variant_genes": config.get("variant_genes", {}),
        "caveats": [
            "GeT-RM is a laboratory consensus across methods and sites, not absolute truth.",
            "The samples are immortalised cell lines, not patients.",
            "Verdicts are reported separately and never summed into an accuracy figure.",
            "No nomenclature is translated: a legacy allele name reads as a disagreement.",
            "A difference is not evidence about what an assay measured: the published materials do "
            "not record which variants were covered for an individual sample.",
            "No phenotype agreement is claimed; GeT-RM publishes genotypes, not phenotypes.",
            "summary_environment describes where this summary was generated, which for a reused "
            "run is not necessarily where the analysis ran; see each sample's run block.",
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

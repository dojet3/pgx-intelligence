"""Stage 7b (optional) - independent cross-check with PharmCAT's *own* pipeline.

Stage 6 runs PharmCAT on our stage-4 VCF, so it validates the matcher but
shares our normalisation, QC and BED-based reference inference. This stage
feeds the ORIGINAL input VCF to PharmCAT's official VCF preprocessor
(bcftools-based normalisation, PharmCAT position extraction) and then to the
PharmCAT jar, with PharmCAT defaults: no callable BED, no QC filtering beyond
PharmCAT's own, absent positions treated as missing. Disagreements are
reported and explained, never forced into concordance.

Requires: scripts/install_pharmcat_preprocessor.sh, bcftools >= 1.18, bgzip,
pip extra [native], and a local GRCh38 FASTA (+ .fai) passed explicitly.
"""
from __future__ import annotations

import gzip
import resource
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, Field

from .pharmcat import ROOT, PharmcatResult, run_pharmcat

MAX_LISTED = 20
PREPROCESSOR = ROOT / "tools/preprocessor/pharmcat_vcf_preprocessor"

Verdict = Literal["MATCH", "OURS_MORE_SPECIFIC", "NATIVE_MORE_SPECIFIC", "DIFFERENT",
                  "NATIVE_NO_CALL", "OURS_NO_CALL", "BOTH_NO_CALL"]


class NativeGeneComparison(BaseModel):
    gene: str
    ours: list[str]
    native: list[str]                        # at most MAX_LISTED; see native_count
    native_count: int = 0
    ours_phenotype: str | None = None
    native_phenotypes: list[str] = Field(default_factory=list)
    phenotype_match: bool | None = None
    native_missing_positions: int = 0        # defining positions absent from the input VCF
    verdict: Verdict
    explanation: str = ""


class NativeCrossCheck(BaseModel):
    available: bool
    error: str | None = None
    pharmcat_version: str | None = None
    reference_fasta: str | None = None       # file name only (findings.json is shareable)
    absent_to_ref: bool = False              # preprocessor --absent-to-ref (sensitivity analysis)
    seconds: float | None = None
    peak_child_rss_mb: float | None = None   # largest subprocess (bcftools / java) so far
    genes: list[NativeGeneComparison] = Field(default_factory=list)
    drugs_ours_only: list[str] = Field(default_factory=list)
    drugs_native_only: list[str] = Field(default_factory=list)


def missing_requirements(reference: Path | None) -> str | None:
    if reference is None:
        return "no --reference-fasta given (a local GRCh38 FASTA with .fai is required)"
    if not reference.is_file() or not (Path(f"{reference}.fai").is_file() or Path(f"{reference}.gzi").is_file()):
        return f"reference FASTA or its index not found: {reference.name}"
    if not PREPROCESSOR.exists():
        return "PharmCAT preprocessor not installed (run scripts/install_pharmcat_preprocessor.sh)"
    for tool in ("bcftools", "bgzip", "java"):
        if shutil.which(tool) is None:
            return f"{tool} not found on PATH"
    try:
        import colorama  # noqa: F401
        import pandas  # noqa: F401
    except ImportError:
        return "preprocessor Python dependencies missing (pip install -e '.[native]')"
    return None


def _missing_by_gene(missing_vcf: Path) -> dict[str, int]:
    """Count positions per gene in the preprocessor's *.missing_pgx_var.vcf (INFO PX=gene)."""
    counts: dict[str, int] = {}
    if not missing_vcf.exists():
        return counts
    opener = gzip.open if missing_vcf.suffix in {".gz", ".bgz"} else open
    with opener(missing_vcf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            info = line.rstrip("\n").split("\t")[7]
            for field in info.split(";"):
                if field.startswith("PX="):
                    for gene in field[3:].split(","):
                        counts[gene] = counts.get(gene, 0) + 1
    return counts


NativeRun = tuple[PharmcatResult | None, dict[str, int], str | None]


def run_native(input_vcf: Path, out_dir: Path, reference: Path | None, genes: list[str],
               sample: str | None, timeout: int = 3600, absent_to_ref: bool = False) -> NativeRun:
    """Preprocess the original VCF with PharmCAT's tool, then run the jar on its output."""
    problem = missing_requirements(reference)
    if problem:
        return None, {}, problem
    assert reference is not None
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, str(PREPROCESSOR), "-vcf", str(Path(input_vcf).resolve()),
           "-refFna", str(reference.resolve()), "-o", str(out_dir.resolve()), "-bf", "native"]
    if sample:
        cmd += ["-s", sample]
    if absent_to_ref:          # PharmCAT calls this DANGEROUS: only for data known to be reference
        cmd += ["--absent-to-ref"]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, cwd=out_dir)
    except subprocess.TimeoutExpired:
        return None, {}, f"PharmCAT preprocessor timed out after {timeout} s"
    (out_dir / "preprocessor.log").write_text(proc.stdout + proc.stderr)
    if proc.returncode != 0:
        return None, {}, "PharmCAT preprocessor failed: " + (proc.stderr or proc.stdout)[-1500:]
    vcfs = sorted(out_dir.glob("native*.preprocessed.vcf*"))
    if not vcfs:
        return None, {}, "PharmCAT preprocessor produced no output VCF"
    missing = _missing_by_gene(next(iter(sorted(out_dir.glob("native*.missing_pgx_var.vcf*"))), Path("-")))
    pc = run_pharmcat(vcfs[0], out_dir, genes, basename="native", timeout=timeout)
    return pc, missing, pc.error


def compare(findings, native: PharmcatResult, missing: dict[str, int],
            absent_to_ref: bool = False) -> NativeCrossCheck:
    """Gene-by-gene comparison of our final calls with the native PharmCAT run."""
    cc = NativeCrossCheck(available=True, pharmcat_version=native.version)
    has_bed = (findings.provenance or {}).get("callable_bed", "none") != "none"
    for g in findings.genes:
        call = native.calls.get(g.gene)
        theirs = [] if call is None or call.uncallable else list(call.diplotypes)
        ours = list(g.diplotypes)
        if not ours and not theirs:
            verdict: Verdict = "BOTH_NO_CALL"
        elif not theirs:
            verdict = "NATIVE_NO_CALL"
        elif not ours:
            verdict = "OURS_NO_CALL"
        elif set(ours) == set(theirs):
            verdict = "MATCH"
        elif set(ours) < set(theirs):
            verdict = "OURS_MORE_SPECIFIC"
        elif set(theirs) < set(ours):
            verdict = "NATIVE_MORE_SPECIFIC"
        else:
            verdict = "DIFFERENT"
        native_ph = sorted({p for d in (call.per_diplotype.values() if call and theirs else [])
                            if (p := d.get("phenotype"))})
        item = NativeGeneComparison(
            gene=g.gene, ours=ours, native=theirs[:MAX_LISTED], native_count=len(theirs), ours_phenotype=g.phenotype,
            native_phenotypes=native_ph, native_missing_positions=missing.get(g.gene, 0), verdict=verdict,
            phenotype_match=(native_ph == [g.phenotype]) if (native_ph and g.phenotype) else None)
        item.explanation = _explain(item, g, absent_to_ref, has_bed)
        cc.genes.append(item)
    ours_drugs = {m.drug.lower() for m in findings.drug_guidance.matched}
    cc.drugs_ours_only = sorted(ours_drugs - set(native.cpic_drugs))
    cc.drugs_native_only = sorted(set(native.cpic_drugs) - ours_drugs)
    return cc


def _explain(item: NativeGeneComparison, g, absent_to_ref: bool = False, has_bed: bool = True) -> str:
    if item.verdict in {"MATCH", "BOTH_NO_CALL"}:
        return "Same result." if item.verdict == "MATCH" else "Neither pipeline makes a call."
    why = []
    src = g.position_sources or {}
    if item.native_missing_positions:
        why.append(f"{item.native_missing_positions} defining position(s) are absent from the input VCF; "
                   + ("PharmCAT was told to assume reference there (--absent-to-ref)" if absent_to_ref
                      else "PharmCAT treats them as missing"))
        if src.get("INFERRED_REF") and not absent_to_ref:
            why.append(f"our pipeline inferred reference at {src['INFERRED_REF']} position(s) inside "
                       "the callable BED")
    if src.get("FAILED_QC"):
        why.append(f"our QC rejected {src['FAILED_QC']} call(s) that PharmCAT does not filter")
    if src.get("AMBIGUOUS"):
        why.append(f"{src['AMBIGUOUS']} position(s) had contradictory records in our pipeline")
    if src.get("MISSING") and (absent_to_ref or not item.native_missing_positions):
        where = "outside the callable BED" if has_bed else "absent from the VCF (no callable BED given)"
        why.append(f"{src['MISSING']} position(s) {where} stayed uncalled in our pipeline"
                   + (" (PharmCAT assumed reference)" if absent_to_ref else ""))
    if item.verdict == "OURS_NO_CALL" and src.get("MISSING"):
        why.append("our pipeline no-calls a gene above max_missing_fraction instead of assuming reference")
    if item.verdict == "NATIVE_NO_CALL" and not why:
        why.append("PharmCAT did not call this gene (see native/native.report.json messages)")
    return "; ".join(why) or "Different allele-matching outcome; inspect both reports."


def peak_child_rss_mb() -> float:
    """Peak resident memory of the largest finished child process (Linux: KiB)."""
    kb = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    return round(kb / (1024 * 1024 if sys.platform == "darwin" else 1024), 1)


def crosscheck(input_vcf: Path, out_dir: Path, reference: Path | None, genes: list[str],
               sample: str | None, findings, absent_to_ref: bool = False) -> NativeCrossCheck:
    t0 = time.time()
    pc, missing, err = run_native(input_vcf, out_dir, reference, genes, sample, absent_to_ref=absent_to_ref)
    if pc is None or err:
        return NativeCrossCheck(available=pc is not None, error=err, absent_to_ref=absent_to_ref,
                                reference_fasta=reference.name if reference else None)
    cc = compare(findings, pc, missing, absent_to_ref)
    cc.reference_fasta = reference.name if reference else None
    cc.absent_to_ref = absent_to_ref
    cc.seconds = round(time.time() - t0, 1)
    cc.peak_child_rss_mb = peak_child_rss_mb()
    return cc

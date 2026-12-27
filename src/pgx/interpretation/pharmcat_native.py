"""Stage 7b (optional) - independent cross-check with PharmCAT's *own* pipeline.

Stage 6 runs PharmCAT on our stage-4 VCF, so it validates the matcher but
shares our normalisation, QC and BED-based reference inference. This stage
feeds the ORIGINAL input VCF to PharmCAT's official VCF preprocessor
(bcftools-based normalisation, PharmCAT position extraction) and then to the
PharmCAT jar, with PharmCAT defaults: no callable BED, no QC filtering beyond
PharmCAT's own, absent positions treated as missing.

Design rules:
- The comparison is reported only. It never changes our calls.
- Any failure here is contained: the stage returns status FAILED or SKIPPED and
  the run (report included) continues. An *execution* failure (tool missing,
  crash, timeout, unreadable output) is never shown as a gene-level no-call.
- Error messages end up in findings.json and report.html, which are meant to be
  portable, so absolute paths are reduced to file names.
- Explanations list *possible contributing factors* derived from the data; they
  are not demonstrated causes.

Requires: scripts/install_pharmcat_preprocessor.sh, bcftools >= 1.18, bgzip >= 1.18,
pip extra [native], Java, and a local GRCh38 FASTA with a valid index.
"""
from __future__ import annotations

import gzip
import json
import math
import re
import resource
import shutil
import subprocess
import sys
import time
from functools import lru_cache
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, Field

from .pharmcat import ROOT, PharmcatError, PharmcatResult, find_jar, parse_report, run_pharmcat

MAX_LISTED = 20                         # native candidate diplotypes listed per gene (all are counted)
MIN_HTSLIB_TOOLS = (1, 18)              # PharmCAT 3.4.0 preprocessor minimum for bcftools and bgzip
PREPROCESSOR = ROOT / "tools/preprocessor/pharmcat_vcf_preprocessor"
POSITIONS = ROOT / "tools/preprocessor/pharmcat_positions.vcf.bgz"

DiplotypeVerdict = Literal["MATCH", "OURS_MORE_SPECIFIC", "NATIVE_MORE_SPECIFIC", "DIFFERENT",
                           "NATIVE_NO_CALL", "OURS_NO_CALL", "BOTH_NO_CALL"]
# Preferred-phenotype agreement: the phenotype(s) of OUR PREFERRED (reported) diplotypes vs the phenotypes
# of ALL diplotypes PharmCAT reports. Our lower-ranked compatible alternatives are not included here; they
# are covered by phenotype_resolution / competing_outcomes.
# AGREE = same set; OVERLAP = the sets share a value but differ (one side less specific);
# DISAGREE = no phenotype in common; NOT_COMPARABLE = a side has no phenotype
PhenotypeAgreement = Literal["AGREE", "OVERLAP", "DISAGREE", "NOT_COMPARABLE"]
Status = Literal["OK", "SKIPPED", "FAILED"]
ErrorKind = Literal["requirements", "reference_index", "startup", "timeout", "tool_error",
                    "missing_output", "malformed_output", "internal"]


class NativeGeneComparison(BaseModel):
    gene: str
    ours: list[str]
    native: list[str]                        # at most MAX_LISTED; see native_count
    native_count: int = 0
    diplotype_verdict: DiplotypeVerdict
    ours_phenotype: str | None = None
    ours_phenotype_resolution: str | None = None   # our own uncertainty (UNIQUE / PARTIAL / ...)
    native_phenotypes: list[str] = Field(default_factory=list)
    phenotype_agreement: PhenotypeAgreement = "NOT_COMPARABLE"   # preferred-phenotype agreement (see above)
    # Activity score, for the genes CPIC scores that way (CYP2C9, SLCO1B1...). Two tools can agree
    # on the phenotype band and still differ on the score CPIC keys on, so it is compared on its own.
    ours_activity_score: str | None = None
    native_activity_scores: list[str] = Field(default_factory=list)
    activity_score_agreement: PhenotypeAgreement = "NOT_COMPARABLE"
    # The matcher's own output, where it differs from the diplotype guidance keys on.
    native_source_diplotypes: list[str] = Field(default_factory=list)
    native_missing_positions: int = 0        # defining positions absent from the input VCF
    possible_factors: list[str] = Field(default_factory=list)   # data-derived, not proven causes


class NativeCrossCheck(BaseModel):
    status: Status
    error_kind: ErrorKind | None = None
    error: str | None = None                 # path-free, safe for findings.json / report.html
    pharmcat_version: str | None = None
    tool_versions: dict[str, str] = Field(default_factory=dict)
    reference_fasta: str | None = None       # file name only
    absent_to_ref: bool = False              # preprocessor --absent-to-ref (sensitivity analysis)
    seconds: float | None = None
    peak_child_rss_mb: float | None = None   # largest child process of this run so far (Java or bcftools)
    genes: list[NativeGeneComparison] = Field(default_factory=list)
    drug_lists_identical: bool | None = None
    drugs_ours_only: list[str] = Field(default_factory=list)
    drugs_native_only: list[str] = Field(default_factory=list)


class NativeError(Exception):
    def __init__(self, kind: ErrorKind, message: str):
        super().__init__(message)
        self.kind: ErrorKind = kind


# ---- path hygiene -------------------------------------------------------------------------
_ABS_PATH = re.compile(r"(?<![\w.])(?:[A-Za-z]:)?(?:[/\\][^\s/\\:'\"(),;]+)+[/\\]?")


def scrub(text: str | None, limit: int = 600) -> str | None:
    """Replace absolute paths with their last component; keep the message short."""
    if text is None:
        return None
    def short(m: re.Match[str]) -> str:
        parts = [p for p in re.split(r"[/\\]", m.group(0)) if p]
        return f"<…>/{parts[-1]}" if parts else m.group(0)
    text = _ABS_PATH.sub(short, text).strip()
    return text if len(text) <= limit else "…" + text[-limit:]


# ---- requirements -------------------------------------------------------------------------
def _tool_version(tool: str) -> tuple[int, ...] | None:
    try:
        out = subprocess.run([tool, "--version"], capture_output=True, text=True, timeout=20).stdout
    except (OSError, subprocess.SubprocessError):
        return None
    m = re.search(r"(\d+)\.(\d+)", out)
    return (int(m.group(1)), int(m.group(2))) if m else None


@lru_cache(maxsize=1)
def _positions_contigs() -> frozenset[str]:
    if not POSITIONS.exists():
        return frozenset()
    with gzip.open(POSITIONS, "rt") as fh:
        return frozenset(line.split("\t", 1)[0] for line in fh if not line.startswith("#"))


def _is_bgzf(path: Path) -> bool:
    with open(path, "rb") as fh:
        head = fh.read(16)
    return len(head) >= 14 and head[:4] == b"\x1f\x8b\x08\x04" and head[12:14] == b"BC"


def check_reference(reference: Path) -> None:
    """Raise NativeError('reference_index') unless the FASTA and its index are usable."""
    if not reference.is_file():
        raise NativeError("reference_index", f"reference FASTA not found: {reference.name}")
    fai = Path(f"{reference}.fai")
    if not fai.is_file():
        raise NativeError("reference_index", f"missing FASTA index {fai.name} (samtools faidx)")
    with open(reference, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    if gz:
        if not _is_bgzf(reference):
            raise NativeError("reference_index", f"{reference.name} is gzip but not bgzip; "
                                                 "re-compress with bgzip or use plain FASTA")
        if not Path(f"{reference}.gzi").is_file():
            raise NativeError("reference_index", f"missing {reference.name}.gzi for a bgzip FASTA")
    contigs: set[str] = set()
    for n, line in enumerate(fai.read_text().splitlines(), 1):
        cols = line.split("\t")
        if len(cols) != 5 or not all(c.isdigit() for c in cols[1:]):
            raise NativeError("reference_index", f"{fai.name} line {n} is not a valid .fai record")
        contigs.add(cols[0])
    lacking = sorted(_positions_contigs() - contigs)
    if lacking:
        raise NativeError("reference_index", f"reference lacks contigs used by PharmCAT: {', '.join(lacking[:5])}"
                                             " (GRCh38 with 'chr' names is required)")


def missing_requirements(reference: Path | None) -> str | None:
    """First unmet requirement, or None. Reference problems are checked separately."""
    if reference is None:
        return "no --reference-fasta given (a local GRCh38 FASTA with .fai is required)"
    if not PREPROCESSOR.exists() or not POSITIONS.exists():
        return "PharmCAT preprocessor not installed (run scripts/install_pharmcat_preprocessor.sh)"
    if shutil.which("java") is None:
        return "java not found on PATH"
    if find_jar() is None:
        return "PharmCAT jar not found or failed its checksum (run scripts/install_pharmcat.sh)"
    for tool in ("bcftools", "bgzip"):
        if shutil.which(tool) is None:
            return f"{tool} not found on PATH"
        v = _tool_version(tool)
        if v is None or v < MIN_HTSLIB_TOOLS:
            found = ".".join(map(str, v)) if v else "unknown"
            return f"{tool} >= {'.'.join(map(str, MIN_HTSLIB_TOOLS))} required (found {found})"
    try:
        import colorama  # noqa: F401
        import pandas  # noqa: F401
    except ImportError:
        return ("preprocessor Python dependencies missing "
                "(pip install -c requirements.lock -c requirements-native.lock -e '.[native]')")
    return None


def tool_versions() -> dict[str, str]:
    out = {"preprocessor": "3.4.0" if PREPROCESSOR.exists() else "absent"}
    for tool in ("bcftools", "bgzip"):
        v = _tool_version(tool)
        out[tool] = ".".join(map(str, v)) if v else "absent"
    return out


# ---- execution ----------------------------------------------------------------------------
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
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue
            for field in cols[7].split(";"):
                if field.startswith("PX="):
                    for gene in field[3:].split(","):
                        counts[gene] = counts.get(gene, 0) + 1
    return counts


def run_native(input_vcf: Path, out_dir: Path, reference: Path, genes: list[str], sample: str | None,
               timeout: int = 3600, absent_to_ref: bool = False) -> tuple[PharmcatResult, dict[str, int]]:
    """Preprocess the original VCF with PharmCAT's tool, then run the jar. Raises NativeError."""
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, str(PREPROCESSOR), "-vcf", str(Path(input_vcf).resolve()),
           "-refFna", str(reference.resolve()), "-o", str(out_dir.resolve()), "-bf", "native"]
    if sample:
        cmd += ["-s", sample]
    if absent_to_ref:          # PharmCAT calls this DANGEROUS: only for data known to be reference
        cmd += ["--absent-to-ref"]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, cwd=out_dir)
    except subprocess.TimeoutExpired as e:
        raise NativeError("timeout", f"PharmCAT preprocessor timed out after {timeout} s") from e
    except OSError as e:
        raise NativeError("startup", f"could not start the PharmCAT preprocessor: {e}") from e
    (out_dir / "preprocessor.log").write_text(proc.stdout + proc.stderr)
    if proc.returncode != 0:
        raise NativeError("tool_error", "PharmCAT preprocessor failed: " + (proc.stderr or proc.stdout)[-1500:])
    vcfs = sorted(out_dir.glob("native*.preprocessed.vcf*"))
    if not vcfs:
        raise NativeError("missing_output", "PharmCAT preprocessor produced no preprocessed VCF")
    missing = _missing_by_gene(next(iter(sorted(out_dir.glob("native*.missing_pgx_var.vcf*"))), Path("-")))
    report = out_dir / "native.report.json"
    try:
        pc = run_pharmcat(vcfs[0], out_dir, genes, basename="native", timeout=timeout)
    except PharmcatError as e:
        # the report parsed but is not the shape a comparison needs; run_pharmcat reads it, so this
        # is where it surfaces, not only in load_native_report
        raise NativeError("malformed_output", str(e)) from e
    except FileNotFoundError as e:
        # distinguish "PharmCAT wrote no report" from "PharmCAT would not start"; both are OSError
        if e.filename and Path(e.filename).resolve() == report.resolve():
            raise NativeError("missing_output", f"PharmCAT produced no {report.name}") from e
        raise NativeError("startup", f"could not start PharmCAT: {e}") from e
    except OSError as e:
        raise NativeError("startup", f"could not start PharmCAT: {e}") from e
    except json.JSONDecodeError as e:
        raise NativeError("malformed_output", f"PharmCAT report JSON is malformed: {e.msg}") from e
    except (AttributeError, TypeError, UnicodeDecodeError) as e:
        raise NativeError("malformed_output",
                          f"PharmCAT report has an unexpected structure ({type(e).__name__})") from e
    if pc.error:
        kind: ErrorKind = "timeout" if "timed out" in pc.error else "tool_error"
        if not report.exists() and kind == "tool_error":
            kind = "missing_output"
        raise NativeError(kind, pc.error)
    validate_report_structure(report, genes)
    return pc, missing


def validate_report_structure(report_json: Path, genes: list[str]) -> None:
    """Check that the PharmCAT report has the expected shape *before* an absent result is read as a
    biological no-call: a JSON object with a 'genes' object that contains every requested gene, each
    with a diplotype list ('recommendationDiplotypes', or 'sourceDiplotypes' for a report that
    predates it). Raises NativeError('missing_output' | 'malformed_output')."""
    if not report_json.exists():
        raise NativeError("missing_output", f"{report_json.name} not found")
    try:
        data = json.loads(report_json.read_text())
    except (json.JSONDecodeError, UnicodeDecodeError) as e:
        raise NativeError("malformed_output", f"{report_json.name} is not valid JSON ({type(e).__name__})") from e
    if not isinstance(data, dict) or not isinstance(data.get("genes"), dict):
        raise NativeError("malformed_output", f"{report_json.name} has no 'genes' object")
    absent = [g for g in genes if g not in data["genes"]]
    if absent:
        raise NativeError("malformed_output", f"{report_json.name} lacks requested gene(s): {', '.join(absent)}")
    bad = []
    for g in genes:
        entry = data["genes"][g]
        if not isinstance(entry, dict):
            bad.append(g)
            continue
        present = [f for f in ("recommendationDiplotypes", "sourceDiplotypes") if f in entry]
        # no default here: a gene with neither field used to pass on an empty-list default, which
        # is how a missing structure reached the comparison as a biological no-call
        if not present or any(not isinstance(entry[f], list) for f in present):
            bad.append(g)
    if bad:
        raise NativeError("malformed_output", f"unexpected structure for gene(s): {', '.join(bad)}")


def load_native_report(out_dir: Path, genes: list[str]) -> PharmcatResult:
    """Parse an existing native report (used by tests and re-analysis); raises NativeError."""
    path = out_dir / "native.report.json"
    validate_report_structure(path, genes)
    try:
        return parse_report(path, genes)
    except PharmcatError as e:
        # the report exists and parses but is not the shape a comparison needs: a technical
        # failure, classified as such so the optional stage is skipped rather than compared
        raise NativeError("malformed_output", str(e)) from e
    except (json.JSONDecodeError, UnicodeDecodeError, AttributeError, TypeError) as e:
        raise NativeError("malformed_output", f"native.report.json is malformed ({type(e).__name__})") from e


# ---- comparison ---------------------------------------------------------------------------
def compare(findings, native: PharmcatResult, missing: dict[str, int],
            absent_to_ref: bool = False) -> NativeCrossCheck:
    """Gene-by-gene comparison of our final calls with the native PharmCAT run.

    Diplotype agreement, phenotype agreement, our own uncertainty and the drug lists are
    reported separately: agreement on one does not imply agreement on the others."""
    cc = NativeCrossCheck(status="OK", pharmcat_version=native.version, absent_to_ref=absent_to_ref)
    has_bed = (findings.provenance or {}).get("callable_bed", "none") != "none"
    for g in findings.genes:
        call = native.calls.get(g.gene)
        theirs = [] if call is None or call.uncallable else list(call.diplotypes)
        ours = list(g.diplotypes)
        if not ours and not theirs:
            verdict: DiplotypeVerdict = "BOTH_NO_CALL"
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
        ours_ph = {p for p in (g.phenotype or "").split(" | ") if p}
        agreement: PhenotypeAgreement = (
            "NOT_COMPARABLE" if not (native_ph and ours_ph)
            else "AGREE" if set(native_ph) == ours_ph
            else "OVERLAP" if set(native_ph) & ours_ph else "DISAGREE")
        raw_native = [d.get("activity_score") for d in
                      (call.per_diplotype.values() if call and theirs else [])]
        native_as = sorted({str(a) for a in raw_native if a not in (None, "")})
        raw_ours = (getattr(g, "activity_scores", None)
                    or ([one] if (one := getattr(g, "activity_score", None)) else []))
        native_scores = {v for a in raw_native if (v := _score(a)) is not None}
        our_scores = {v for a in raw_ours if (v := _score(a)) is not None}
        # a side carrying both known and unknown scores has not fully agreed with anything
        native_unknown = any(_score(a) is None for a in raw_native)
        ours_unknown = any(_score(a) is None for a in raw_ours)
        as_agreement: PhenotypeAgreement = (
            "NOT_COMPARABLE" if not (native_scores and our_scores)
            else "AGREE" if (native_scores == our_scores
                             and not (native_unknown or ours_unknown))
            else "OVERLAP" if native_scores & our_scores else "DISAGREE")
        source = list(call.source_diplotypes) if call else []
        item = NativeGeneComparison(
            gene=g.gene, ours=ours, native=theirs[:MAX_LISTED], native_count=len(theirs),
            ours_activity_score=" | ".join(_tidy(s) for s in sorted(our_scores)) or None,
            native_activity_scores=native_as, activity_score_agreement=as_agreement,
            native_source_diplotypes=(source[:MAX_LISTED] if source != theirs else []),
            diplotype_verdict=verdict, ours_phenotype=g.phenotype,
            ours_phenotype_resolution=getattr(g, "phenotype_resolution", None),
            native_phenotypes=native_ph, phenotype_agreement=agreement,
            native_missing_positions=missing.get(g.gene, 0))
        item.possible_factors = _possible_factors(item, g, absent_to_ref, has_bed)
        cc.genes.append(item)
    ours_drugs = {m.drug.lower() for m in findings.drug_guidance.matched}
    cc.drugs_ours_only = sorted(ours_drugs - set(native.cpic_drugs))
    cc.drugs_native_only = sorted(set(native.cpic_drugs) - ours_drugs)
    cc.drug_lists_identical = not cc.drugs_ours_only and not cc.drugs_native_only
    return cc


def _tidy(score: float) -> str:
    """2.0 -> "2.0", 1.5 -> "1.5": CPIC writes one decimal."""
    return f"{score:.1f}"


def _score(value: object) -> float | None:
    """A CPIC activity score as a number, or None when there is no usable score.

    Both sides are normalised through this, so "1", "1.0" and 1 compare equal and 0 survives as a
    real score. PharmCAT writes "n/a" where a candidate has no score, and a phenotype key is a word
    rather than a number; neither is a score that can disagree with ours, so both become None.
    """
    if value is None or isinstance(value, bool):
        return None
    try:
        score = float(value)                       # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None
    return score if math.isfinite(score) else None


def _possible_factors(item: NativeGeneComparison, g, absent_to_ref: bool = False,
                      has_bed: bool = True) -> list[str]:
    """Data-derived factors that *may* contribute to a difference (causality not demonstrated)."""
    if item.diplotype_verdict in {"MATCH", "BOTH_NO_CALL"}:
        return []
    why = []
    src = g.position_sources or {}
    if item.native_missing_positions:
        why.append(f"{item.native_missing_positions} defining position(s) absent from the input VCF; "
                   + ("PharmCAT assumed reference there (--absent-to-ref)" if absent_to_ref
                      else "PharmCAT treats them as missing"))
        if src.get("INFERRED_REF") and not absent_to_ref:
            why.append(f"our pipeline inferred reference at {src['INFERRED_REF']} position(s) inside "
                       "the callable BED")
    if src.get("FAILED_QC"):
        why.append(f"our QC rejected {src['FAILED_QC']} call(s); PharmCAT applies no equivalent filter")
    if src.get("AMBIGUOUS"):
        why.append(f"{src['AMBIGUOUS']} position(s) had contradictory records in our pipeline")
    if src.get("MISSING") and (absent_to_ref or not item.native_missing_positions):
        where = "outside the callable BED" if has_bed else "absent from the VCF (no callable BED given)"
        why.append(f"{src['MISSING']} position(s) {where} stayed uncalled in our pipeline"
                   + (" while PharmCAT assumed reference" if absent_to_ref else ""))
    if item.diplotype_verdict == "OURS_NO_CALL" and src.get("MISSING"):
        why.append("our pipeline no-calls a gene above max_missing_fraction instead of assuming reference")
    if not why:
        why.append("no data-level difference identified; inspect native/native.report.json")
    return why


def peak_child_rss_mb() -> float:
    """Largest peak RSS among *finished* child processes of this run so far (cumulative, not per stage)."""
    kb = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    return round(kb / (1024 * 1024 if sys.platform == "darwin" else 1024), 1)


def crosscheck(input_vcf: Path, out_dir: Path, reference: Path | None, genes: list[str],
               sample: str | None, findings, absent_to_ref: bool = False,
               timeout: int = 3600) -> NativeCrossCheck:
    """Never raises: every problem becomes status SKIPPED (requirements) or FAILED (execution)."""
    t0 = time.time()
    ref_name = reference.name if reference else None

    def failed(status: Status, kind: ErrorKind, message: str) -> NativeCrossCheck:
        return NativeCrossCheck(status=status, error_kind=kind, error=scrub(message), absent_to_ref=absent_to_ref,
                                reference_fasta=ref_name, seconds=round(time.time() - t0, 1))

    try:
        problem = missing_requirements(reference)
        if problem or reference is None:
            return failed("SKIPPED", "requirements", problem or "no reference")
        check_reference(reference)
        pc, missing = run_native(input_vcf, out_dir, reference, genes, sample, timeout, absent_to_ref)
        cc = compare(findings, pc, missing, absent_to_ref)
    except NativeError as e:
        return failed("FAILED", e.kind, str(e))
    except Exception as e:          # noqa: BLE001 - optional stage must never break the run
        return failed("FAILED", "internal", f"{type(e).__name__}: {e}")
    cc.reference_fasta = ref_name
    cc.tool_versions = tool_versions()
    cc.seconds = round(time.time() - t0, 1)
    cc.peak_child_rss_mb = peak_child_rss_mb()
    return cc

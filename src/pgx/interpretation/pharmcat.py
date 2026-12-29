"""Stage 6b - PharmCAT as the reference implementation.

PharmCAT (ClinPGx: PharmGKB + CPIC + PharmCAT) is run on exactly the same
PharmCAT-ready VCF that our matcher consumed (stage 4 output), so any
disagreement comes from the algorithms, not the input.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path

from pydantic import BaseModel, Field


class PharmcatError(Exception):
    """The report exists but does not have the structure a comparison needs."""


class PharmcatCall(BaseModel):
    gene: str
    # `diplotypes` is what CPIC guidance keys on (recommendationDiplotypes when the report has it),
    # which is the value comparable with ours. `source_diplotypes` is the matcher's own output, kept
    # because the two are not always the same thing: for a gene whose CPIC model scores component
    # variants rather than a pair of named alleles, the matcher reports the variants it found.
    diplotypes: list[str] = Field(default_factory=list)
    source_diplotypes: list[str] = Field(default_factory=list)
    diplotype_field: str = "sourceDiplotypes"    # which field `diplotypes` came from
    phenotypes: list[str] = Field(default_factory=list)
    activity_scores: list[str] = Field(default_factory=list)
    per_diplotype: dict[str, dict] = Field(default_factory=dict)   # label -> phenotype, activity_score
    uncallable: bool = False
    messages: list[str] = Field(default_factory=list)


class PharmcatResult(BaseModel):
    available: bool
    version: str | None = None
    calls: dict[str, PharmcatCall] = Field(default_factory=dict)
    cpic_drugs: list[str] = Field(default_factory=list)      # drugs with a matched CPIC annotation
    html_report: str | None = None
    error: str | None = None


ROOT = Path(__file__).resolve().parents[3]
_verified: dict[tuple[str, float], bool] = {}


def pinned_sha256() -> str | None:
    f = ROOT / "scripts/pharmcat.sha256"
    return f.read_text().split()[0] if f.exists() else None


def verify_jar(jar: Path) -> bool:
    """SHA-256 check against scripts/pharmcat.sha256, cached per (path, mtime)."""
    expected = pinned_sha256()
    if expected is None:
        return False
    key = (str(jar.resolve()), jar.stat().st_mtime)
    if key not in _verified:
        h = hashlib.sha256()
        with open(jar, "rb") as fh:
            for block in iter(lambda: fh.read(1 << 20), b""):
                h.update(block)
        _verified[key] = h.hexdigest() == expected
    return _verified[key]


def find_jar(explicit: str | Path | None = None) -> Path | None:
    """First existing jar among explicit / $PHARMCAT_JAR / tools/pharmcat.jar.

    The default location must match the pinned checksum; an explicitly chosen jar
    (argument or PHARMCAT_JAR) is the user's decision and is used as given."""
    for cand in [explicit, os.getenv("PHARMCAT_JAR")]:
        if cand and Path(cand).exists():
            return Path(cand)
    default = ROOT / "tools/pharmcat.jar"
    return default if default.exists() and verify_jar(default) else None


def run_pharmcat(targets_vcf: Path, out_dir: Path, genes: list[str],
                 jar: str | Path | None = None, timeout: int = 600,
                 basename: str = "pharmcat") -> PharmcatResult:
    jar = find_jar(jar)
    if jar is None or shutil.which("java") is None:
        return PharmcatResult(available=False,
                              error="PharmCAT jar not found, failed its checksum, or Java is missing "
                                    "(run scripts/install_pharmcat.sh)")
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = ["java", "-jar", str(Path(jar).resolve()), "-vcf", str(Path(targets_vcf).resolve()),
           "-o", str(out_dir.resolve()),
           "-bf", basename, "-reporterJson", "-reporterHtml", "-matcher", "-phenotyper",
           "-reporter", "-g", ",".join(genes)]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout,
                              cwd=out_dir)        # PharmCAT writes pharmcat.log into cwd
    except subprocess.TimeoutExpired:
        return PharmcatResult(available=True, error=f"PharmCAT timed out after {timeout} s")
    if proc.returncode != 0:
        return PharmcatResult(available=True, error=(proc.stderr or proc.stdout)[-2000:])
    return parse_report(out_dir / f"{basename}.report.json", genes, out_dir / f"{basename}.report.html")


def parse_report(report_json: Path, genes: list[str], html: Path | None = None) -> PharmcatResult:
    """Read a PharmCAT report, rejecting anything that is not the shape a comparison needs.

    A report that omits a requested gene, or carries no diplotype structure for it, is a technical
    failure: returning an empty-but-successful result would let a comparison record "PharmCAT made
    no call" when PharmCAT was never asked, or never answered.
    """
    data = json.loads(report_json.read_text())
    if not isinstance(data, dict) or not isinstance(data.get("genes"), dict):
        raise PharmcatError(f"{report_json.name} has no 'genes' object")
    absent = [g for g in genes if g not in data["genes"]]
    if absent:
        raise PharmcatError(f"{report_json.name} lacks requested gene(s): {', '.join(absent)}")
    res = PharmcatResult(available=True, version=data.get("pharmcatVersion"),
                         html_report=str(html) if html and html.exists() else None)
    for gene, g in data["genes"].items():
        if gene not in genes:
            continue
        if not isinstance(g, dict):
            raise PharmcatError(f"{gene}: the report holds a {type(g).__name__}, not an object")
        call = PharmcatCall(gene=gene)
        # PharmCAT reports some genes' matcher output as component haplotypes rather than as a
        # diplotype - DPYD, whose CPIC model scores the two lowest-activity variants - and then
        # builds the diplotype CPIC keys on in `recommendationDiplotypes`. That is the value
        # comparable with ours, and for every other gene the two lists are identical, so it is
        # preferred when present rather than special-cased by gene name.
        # Validate BOTH fields whenever they are present, not only the one used: a malformed
        # sourceDiplotypes beside a valid recommendationDiplotypes still means the report is not
        # what it claims to be, and discarding it silently hides that.
        for field in ("recommendationDiplotypes", "sourceDiplotypes"):
            if field in g and not isinstance(g[field], list):
                raise PharmcatError(f"{gene}: {field} is {type(g[field]).__name__}, not a list")
            for entry in g.get(field) or []:
                if not isinstance(entry, dict) or not entry.get("label"):
                    raise PharmcatError(f"{gene}: an entry in {field} has no label; a malformed "
                                        "report is not a biological no-call")
        # An absent field and an explicitly empty one are different: a report that carries
        # `recommendationDiplotypes: []` is saying there is no recommendation-level call, and
        # falling back to the matcher's component variants would answer a different question.
        if "recommendationDiplotypes" in g:
            entries, call.diplotype_field = g["recommendationDiplotypes"], "recommendationDiplotypes"
        elif "sourceDiplotypes" in g:
            entries, call.diplotype_field = g["sourceDiplotypes"], "sourceDiplotypes"
        else:
            raise PharmcatError(f"{gene}: the report carries neither recommendationDiplotypes nor "
                                "sourceDiplotypes; a missing structure is not a biological no-call")
        call.source_diplotypes = [str(d["label"]) for d in g.get("sourceDiplotypes") or []]
        for d in entries:
            label = str(d["label"])
            call.diplotypes.append(label)
            call.phenotypes.extend(d.get("phenotypes") or [])
            # `0` is a real CPIC activity score and a falsy value, so test for presence
            if d.get("activityScore") is not None:
                call.activity_scores.append(str(d["activityScore"]))
            phen = [p for p in d.get("phenotypes") or [] if p != "n/a"]     # 'n/a' = no CPIC phenotype
            call.per_diplotype[label] = {
                "phenotype": phen[0] if len(phen) == 1 else (" | ".join(phen) or None),
                "activity_score": (str(d["activityScore"])
                                   if d.get("activityScore") is not None else None)}
        call.messages = [m.get("message", "") for m in g.get("messages") or []]
        call.uncallable = (g.get("callSource") != "MATCHER" or not call.diplotypes
                           or all("Unknown" in (x or "") for x in call.diplotypes))
        res.calls[gene] = call
    cpic = (data.get("drugs") or {}).get("CPIC Guideline Annotation") or {}
    res.cpic_drugs = sorted(name.lower() for name, drug in cpic.items()
                            if any(g.get("annotations") for g in drug.get("guidelines") or []))
    return res

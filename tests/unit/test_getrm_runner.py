"""The GeT-RM runner's own guards.

Every test here defends one boundary: a technical failure must never be recorded as a biological
statement. Unusable findings, findings for another sample, an unpublished run and a failed sample
all have to stay out of the verdicts rather than appear as this pipeline declining to call.
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
_spec = importlib.util.spec_from_file_location("run_getrm", ROOT / "scripts/run_getrm.py")
assert _spec and _spec.loader
run_getrm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(run_getrm)

FindingsError = run_getrm.FindingsError
GENES = run_getrm.GENES


def findings_for(sample: str = "NA18564", **overrides) -> dict:
    """A minimally complete findings document: every panel gene with a status."""
    genes = [{"gene": g, "status": "NO_CALL", "diplotypes": []} for g in GENES]
    return {"sample": sample, "genes": genes, **overrides}


def test_a_complete_record_passes():
    body = findings_for()
    assert run_getrm.validate_findings(body, "NA18564") is body


@pytest.mark.parametrize(
    ("body", "match"),
    [
        ({}, "no sample field"),
        ([], "not an object"),
        ({"sample": "NA18992", "genes": [{"gene": g, "status": "NO_CALL"} for g in GENES]},
         "expected findings for NA18564"),
        ({"sample": "NA18564"}, "no gene records"),
        ({"sample": "NA18564", "genes": []}, "no gene records"),
    ],
)
def test_unusable_findings_are_rejected(body, match):
    with pytest.raises(FindingsError, match=match):
        run_getrm.validate_findings(body, "NA18564")


def test_findings_for_another_sample_are_rejected():
    """Reproduces the case the review found: a run of one sample compared as another."""
    with pytest.raises(FindingsError, match="expected findings for NA18564"):
        run_getrm.validate_findings(findings_for("NA19819"), "NA18564")


def test_a_duplicated_gene_record_is_rejected():
    body = findings_for()
    body["genes"].append({"gene": "CYP2C9", "status": "CALLED", "diplotypes": ["*1/*1"]})
    with pytest.raises(FindingsError, match="duplicate gene records"):
        run_getrm.validate_findings(body, "NA18564")


def test_a_missing_gene_record_is_rejected():
    body = findings_for()
    body["genes"] = [g for g in body["genes"] if g["gene"] != "TPMT"]
    with pytest.raises(FindingsError, match="no record for"):
        run_getrm.validate_findings(body, "NA18564")


@pytest.mark.parametrize(
    "record",
    [
        {"gene": "CYP2C9", "status": None, "diplotypes": []},
        {"gene": "CYP2C9", "status": "", "diplotypes": []},
        {"gene": "CYP2C9", "status": "CALLED", "diplotypes": []},       # called with nothing
        {"gene": "CYP2C9", "status": "NO_CALL", "diplotypes": "*1/*1"},  # not a list
    ],
)
def test_an_inconsistent_call_is_rejected(record):
    body = findings_for()
    body["genes"] = [record if g["gene"] == "CYP2C9" else g for g in body["genes"]]
    with pytest.raises(FindingsError):
        run_getrm.validate_findings(body, "NA18564")


def test_an_empty_report_cannot_become_an_abstention():
    """`verdicts_for({}, ...)` previously returned ABSTAIN with status None for every gene."""
    truth = {"CYP2C9": run_getrm.TruthValue(
        gene="CYP2C9", kind="star", raw="*1/*1", comparable="*1/*1")}
    with pytest.raises(FindingsError):
        run_getrm.verdicts_for({}, truth, "NA18564")


def test_a_genuine_no_call_is_still_an_abstention():
    """The distinction only works if a real run that declined to call still reports ABSTAIN."""
    truth = {"CYP2C9": run_getrm.TruthValue(
        gene="CYP2C9", kind="star", raw="*1/*1", comparable="*1/*1")}
    out = run_getrm.verdicts_for(findings_for(), truth, "NA18564")
    assert out["CYP2C9"]["verdict"] == "ABSTAIN"
    assert out["CYP2C9"]["status"] == "NO_CALL"


def test_tally_excludes_a_failed_sample():
    """Direct regression cover: a failed run contributes no counts at all."""
    ran = {"sample": "A", "verdicts": {g: {"verdict": "AGREE"} for g in GENES}}
    failed = {"sample": "B", "error": "could not fetch the PGx subset",
              "verdicts": {g: {"verdict": "ABSTAIN"} for g in GENES}}
    counts = run_getrm.tally([ran, failed])
    for gene in GENES:
        assert counts[gene]["AGREE"] == 1
        assert counts[gene]["ABSTAIN"] == 0


def test_our_variant_genotype_reads_the_called_bases():
    call = {"evidence_variants": [
        {"rsid": "rs9923231", "genotype": ["T", "C"], "source": "OBSERVED"}]}
    assert run_getrm.our_variant_genotype(call, "rs9923231") == ["C/T"]


@pytest.mark.parametrize(
    "variant",
    [
        {"rsid": "rs9923231", "genotype": ["C"], "source": "OBSERVED"},          # not a pair
        {"rsid": "rs9923231", "genotype": None, "source": "OBSERVED"},
        {"rsid": "rs9923231", "genotype": ["C", "T"], "source": "FAILED_QC"},
        {"rsid": "rs9923231", "genotype": ["C", "T"], "source": "MISSING"},
        {"rsid": "other", "genotype": ["C", "T"], "source": "OBSERVED"},
    ],
)
def test_a_position_without_usable_evidence_yields_no_call(variant):
    """Uncalled is not reference. The evidence model draws that line and this must not blur it."""
    assert run_getrm.our_variant_genotype({"evidence_variants": [variant]}, "rs9923231") == []


def test_reuse_requires_a_published_run(tmp_path):
    """No LATEST pointer means no completed run; a stray findings.json must not stand in for one."""
    work = tmp_path / "NA18564"
    stray = work / "runs" / "NA18564" / "runs" / "20260101T000000Z-aaaaaa"
    stray.mkdir(parents=True)
    (stray / "findings.json").write_text('{"sample": "NA18564", "genes": []}')
    record = run_getrm.reuse("NA18564", "https://example.invalid/NA18564.final.cram", work)
    assert "error" in record
    assert "findings" not in record

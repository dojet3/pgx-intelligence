"""Real end-to-end stage 7b: official PharmCAT preprocessor + PharmCAT jar + comparison + report.

Runs on the committed 28 KB HG001 PGx subset. Skipped automatically unless the native toolchain is
installed (Java, PharmCAT jar, preprocessor, bcftools/bgzip >= 1.18, [native] extra) and a GRCh38
FASTA is available: $PGX_NATIVE_REFERENCE or data/references/grch38_pgx_masked.fa.bgz
(scripts/build_masked_reference.py). Executed by .github/workflows/release-validation.yml.
The same FASTA is used for stage 2, so the test needs no network.
"""
import json
import os
from pathlib import Path

import pytest

import pgx.pipeline as pipeline
from pgx.interpretation.pharmcat_native import missing_requirements
from pgx.runs import read_pointer

ROOT = Path(__file__).resolve().parents[2]
REF = Path(os.getenv("PGX_NATIVE_REFERENCE", ROOT / "data/references/grch38_pgx_masked.fa.bgz"))
_why = missing_requirements(REF) or (None if REF.exists() else f"no reference at {REF.name}")
pytestmark = [pytest.mark.native, pytest.mark.skipif(_why is not None, reason=f"native toolchain: {_why}")]


@pytest.fixture(scope="module", params=[False, True], ids=["default", "absent_to_ref"])
def result(request, tmp_path_factory):
    tmp = tmp_path_factory.mktemp("native")
    cfg = tmp / "pipeline.yaml"
    cfg.write_text(f"reference:\n  build: GRCh38\n  fasta: {REF.resolve()}\n")
    opts = pipeline.RunOptions(input_vcf=ROOT / "data/samples/HG001_pgx.vcf.gz", output_dir=tmp,
                               callable_bed=ROOT / "tests/fixtures/HG001_confident_pgx_regions.bed",
                               qc_profile="truth_set", annotate=False, pipeline_config=cfg,
                               pharmcat_native=True, reference_fasta=REF,
                               native_absent_to_ref=request.param)
    manifest, findings = pipeline.run(opts)
    run_dir = read_pointer(tmp / manifest.sample)
    return request.param, run_dir, manifest, json.loads((run_dir / "findings.json").read_text())


def test_native_run_executes_and_is_recorded(result):
    _, run_dir, manifest, f = result
    cc = f["native_crosscheck"]
    assert cc["status"] == "OK", cc["error"]
    assert cc["pharmcat_version"].startswith("3.4") and cc["tool_versions"]["preprocessor"] == "3.4.0"
    assert (run_dir / "native/native.report.json").exists()
    assert (run_dir / "native/native.preprocessed.vcf.bgz").exists()
    assert next(s for s in manifest.stages if s.stage == "7b_pharmcat_native").status == "PASS"
    assert len(cc["genes"]) == 10


def test_native_verdicts_match_the_documented_results(result):
    absent_to_ref, _, _, f = result
    v = {c["gene"]: c["diplotype_verdict"] for c in f["native_crosscheck"]["genes"]}
    assert v["CYP2C19"] == v["VKORC1"] == "MATCH"
    if absent_to_ref:   # docs/VALIDATION.md: 5/6 match, SLCO1B1 native more specific
        assert v == {"CYP2C19": "MATCH", "CYP2C9": "MATCH", "VKORC1": "MATCH",
                     "SLCO1B1": "NATIVE_MORE_SPECIFIC", "TPMT": "MATCH", "NUDT15": "MATCH",
                     # added in v0.2.0; DPYD matches only because PharmCAT's recommendation
                     # diplotype is compared, not its per-haplotype matcher output
                     "CYP2B6": "MATCH", "CYP3A5": "MATCH", "CYP4F2": "MATCH", "DPYD": "MATCH"}
        assert f["native_crosscheck"]["drug_lists_identical"]
    else:               # variant-only truth set: PharmCAT treats absent positions as missing
        assert v["TPMT"] == v["NUDT15"] == "NATIVE_NO_CALL"


def test_our_calls_are_not_changed_by_the_crosscheck(result):
    _, _, _, f = result
    calls = {g["gene"]: g["diplotypes"] for g in f["genes"]}
    assert calls["CYP2C19"] == ["*1/*2"] and calls["CYP2C9"] == ["*1/*2"]
    assert set(calls["SLCO1B1"]) == {"*1/*15", "*1/*45"}


def test_report_shows_the_crosscheck(result):
    _, run_dir, _, f = result
    html = (run_dir / "report.html").read_text()
    assert "Optional cross-check: PharmCAT's own pipeline" in html and "Possible contributing factors" in html
    assert "/home/" not in json.dumps(f["native_crosscheck"])

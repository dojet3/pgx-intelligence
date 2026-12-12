"""A failing optional stage 7b must never prevent the report (pipeline-level, offline).

Normalisation (which reads the remote reference) is replaced by a copy of the committed,
already normalised HG001 fixture; everything after it runs for real.
"""
import json
import shutil
from pathlib import Path

import pytest

import pgx.interpretation.pharmcat_native as nat
import pgx.pipeline as pipeline
from pgx.models import NormalizationReport
from pgx.runs import read_pointer

ROOT = Path(__file__).resolve().parents[2]
FIX = ROOT / "tests/fixtures"


@pytest.fixture
def offline(monkeypatch):
    def fake_normalize(inp, reference, out, sample_id=None, max_examples=20):
        shutil.copy(inp, out)
        return NormalizationReport(input_path=str(inp), output_path=str(out), reference=reference)
    monkeypatch.setattr(pipeline, "normalize_vcf", fake_normalize)


def run(tmp_path, ref):
    opts = pipeline.RunOptions(input_vcf=FIX / "HG001_pgx_normalized.vcf.gz", output_dir=tmp_path,
                               callable_bed=FIX / "HG001_confident_pgx_regions.bed", annotate=False,
                               pharmcat=False, pharmcat_native=True, reference_fasta=ref)
    manifest, findings = pipeline.run(opts)
    assert findings is not None
    run_dir = read_pointer(tmp_path / manifest.sample)          # LATEST was published
    stage = next(s for s in manifest.stages if s.stage == "7b_pharmcat_native")
    return run_dir, stage, json.loads((run_dir / "findings.json").read_text())


def test_missing_requirements_are_skipped_and_report_is_written(offline, monkeypatch, tmp_path):
    monkeypatch.setattr(nat, "missing_requirements", lambda ref: "bcftools not found on PATH")
    run_dir, stage, f = run(tmp_path, tmp_path / "ref.fa")
    assert stage.status == "SKIPPED"
    assert f["native_crosscheck"]["status"] == "SKIPPED" and f["genes"][0]["diplotypes"]
    assert "Cross-check skipped" in (run_dir / "report.html").read_text()


def test_execution_failure_is_a_warning_not_a_failed_run(offline, monkeypatch, tmp_path):
    monkeypatch.setattr(nat, "missing_requirements", lambda ref: None)
    monkeypatch.setattr(nat, "check_reference", lambda ref: None)

    def crash(*a, **k):
        raise nat.NativeError("tool_error", "bcftools crashed on /secret/dir/in.vcf.gz")
    monkeypatch.setattr(nat, "run_native", crash)
    run_dir, stage, f = run(tmp_path, tmp_path / "ref.fa")
    assert stage.status == "WARN"
    cc = f["native_crosscheck"]
    assert cc["status"] == "FAILED" and cc["error_kind"] == "tool_error" and not cc["genes"]
    assert "/secret/dir" not in json.dumps(f)
    html = (run_dir / "report.html").read_text()
    assert "execution problem" in html and "/secret/dir" not in html
    # biological calls are untouched by the failed cross-check
    assert {g["gene"]: g["diplotypes"] for g in f["genes"]}["CYP2C19"] == ["*1/*2"]


def test_bad_reference_is_a_typed_failure(offline, monkeypatch, tmp_path):
    monkeypatch.setattr(nat, "missing_requirements", lambda ref: None)
    _, stage, f = run(tmp_path, tmp_path / "absent.fa")
    assert stage.status == "WARN"
    assert f["native_crosscheck"]["error_kind"] == "reference_index"

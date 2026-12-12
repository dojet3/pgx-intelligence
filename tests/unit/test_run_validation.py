"""scripts/run_validation.py: strict failure handling, input checks, Markdown escaping."""
import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("run_validation", ROOT / "scripts/run_validation.py")
rv = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rv)

MODES = {"pipeline": [], "native_default": ["--pharmcat-native"]}


def results(**modes):
    return {"modes": MODES, "samples": [{"id": "S", "modes": modes}], "wgs": []}


def test_successful_runs_have_no_failures():
    ok = {"exit_code": 0, "native_crosscheck": {"status": "OK"}}
    assert rv.failures(results(pipeline={"exit_code": 0}, native_default=ok)) == []


@pytest.mark.parametrize("run", [
    {"exit_code": 1, "error": "analyze failed"},                                  # crashed
    {"exit_code": 0},                                                             # no cross-check recorded
    {"exit_code": 0, "native_crosscheck": {"status": "SKIPPED", "error_kind": "requirements"}},
    {"exit_code": 0, "native_crosscheck": {"status": "FAILED", "error_kind": "timeout"}},
])
def test_failed_or_skipped_required_runs_are_reported(run):
    out = rv.failures(results(pipeline={"exit_code": 0}, native_default=run))
    assert len(out) == 1 and out[0].startswith("S/native_default")


def test_missing_bed_is_reported_clearly(tmp_path, monkeypatch):
    monkeypatch.setattr(rv, "ROOT", tmp_path)
    (tmp_path / "x.vcf.gz").write_bytes(b"")
    with pytest.raises(SystemExit) as e:
        rv.ensure_inputs({"id": "S", "vcf": "x.vcf.gz", "bed": "x.bed"}, allow_download=False)
    assert "x.bed" in str(e.value) and "required input" in str(e.value)


def test_missing_bed_triggers_fetch(tmp_path, monkeypatch):
    monkeypatch.setattr(rv, "ROOT", tmp_path)
    (tmp_path / "x.vcf.gz").write_bytes(b"")
    calls = []
    monkeypatch.setattr(rv, "_fetch", lambda args: (calls.append(args), (tmp_path / "x.bed").write_text("")))
    vcf = rv.ensure_inputs({"id": "S", "vcf": "x.vcf.gz", "bed": "x.bed", "fetch": ["giab", "HG001"]},
                           allow_download=False)
    assert calls == [["giab", "HG001"]] and vcf == tmp_path / "x.vcf.gz"


def test_markdown_cells_escape_pipes():
    assert rv.md("Indeterminate | Normal Function") == "Indeterminate \\| Normal Function"

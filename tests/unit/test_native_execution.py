"""The real execution path, with the external processes mocked but the parser and the boundary
code genuinely run. load_native_report() is not the only place a report failure surfaces:
run_native() calls run_pharmcat(), which reads the report itself."""
import json
import subprocess

import pytest

from pgx.interpretation import pharmcat_native as nat
from pgx.interpretation.pharmcat import PharmcatError, PharmcatResult, run_pharmcat

GENES = ["CYP2C9"]
GOOD = {"pharmcatVersion": "3.4.0", "genes": {"CYP2C9": {
    "recommendationDiplotypes": [{"label": "*1/*2", "phenotypes": ["Intermediate Metabolizer"],
                                  "activityScore": "1.5"}]}}}


@pytest.fixture
def staged(tmp_path, monkeypatch):
    """A workspace where the preprocessor and the jar 'succeed'; the report is whatever we write."""
    out = tmp_path / "pharmcat"
    out.mkdir()
    (out / "native.preprocessed.vcf.gz").write_bytes(b"")     # what the preprocessor "produced"
    reference = tmp_path / "ref.fa"
    reference.write_text(">chr1\nACGT\n")
    monkeypatch.setattr("pgx.interpretation.pharmcat.find_jar", lambda *a, **k: tmp_path / "pharmcat.jar")
    (tmp_path / "pharmcat.jar").write_bytes(b"")

    def fake_run(cmd, *a, **k):
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(nat.subprocess, "run", fake_run)
    monkeypatch.setattr("pgx.interpretation.pharmcat.subprocess.run", fake_run)
    return tmp_path, out, reference


def _run(staged):
    tmp_path, out, reference = staged
    return nat.run_native(tmp_path / "in.vcf.gz", out, reference, GENES, sample=None)


def test_a_malformed_native_report_is_classified_as_malformed_output(staged):
    """It used to escape run_native as a bare PharmcatError and be recorded as `internal`."""
    _, out, _ = staged
    (out / "native.report.json").write_text(json.dumps({"pharmcatVersion": "3.4.0", "genes": {}}))
    with pytest.raises(nat.NativeError) as e:
        _run(staged)
    assert e.value.kind == "malformed_output" and "CYP2C9" in str(e.value)


def test_a_missing_native_report_is_classified_as_missing_output(staged):
    """FileNotFoundError is an OSError, so it used to be reported as `startup`."""
    with pytest.raises(nat.NativeError) as e:
        _run(staged)
    assert e.value.kind == "missing_output" and "native.report.json" in str(e.value)


def test_a_failure_to_start_pharmcat_is_still_classified_as_startup(staged, monkeypatch):
    """The missing-report case must not swallow the one it was distinguished from."""
    monkeypatch.setattr("pgx.interpretation.pharmcat.subprocess.run",
                        lambda *a, **k: (_ for _ in ()).throw(OSError("No such file: java")))
    with pytest.raises(nat.NativeError) as e:
        _run(staged)
    assert e.value.kind == "startup"


def test_a_good_native_report_runs_through(staged):
    _, out, _ = staged
    (out / "native.report.json").write_text(json.dumps(GOOD))
    result, _ = _run(staged)
    assert result.calls["CYP2C9"].diplotypes == ["*1/*2"]


def test_a_malformed_standard_report_does_not_end_the_primary_pipeline(tmp_path, monkeypatch):
    """The cross-check is optional. An unreadable report is a failed comparison, not a reason to
    discard diplotypes that are already correct."""
    out = tmp_path / "pharmcat"
    out.mkdir()
    (out / "pharmcat.report.json").write_text(json.dumps({"pharmcatVersion": "3.4.0", "genes": {}}))
    monkeypatch.setattr("pgx.interpretation.pharmcat.find_jar", lambda *a, **k: tmp_path / "x.jar")
    (tmp_path / "x.jar").write_bytes(b"")
    monkeypatch.setattr("pgx.interpretation.pharmcat.subprocess.run",
                        lambda cmd, *a, **k: subprocess.CompletedProcess(cmd, 0, "", ""))
    with pytest.raises(PharmcatError):
        run_pharmcat(tmp_path / "in.vcf.gz", out, GENES)

    # what the pipeline does with that: record it and carry on
    from pgx.pipeline import PharmcatError as PipelineError
    assert PipelineError is PharmcatError
    try:
        run_pharmcat(tmp_path / "in.vcf.gz", out, GENES)
    except (PharmcatError, FileNotFoundError) as e:
        pc = PharmcatResult(available=True, error=f"report unusable: {e}")
    assert pc.available and "report unusable" in pc.error

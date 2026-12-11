"""REST API tests: read endpoints, path safety, upload limits, queue limit, error hygiene."""
import importlib
import json

import pytest

fastapi = pytest.importorskip("fastapi")
from fastapi.testclient import TestClient  # noqa: E402

from pgx.runs import RunLayout  # noqa: E402

FINDINGS = {
    "sample": "DEMO", "generated_at": "now", "pipeline_version": "0.1.0", "conflicts": [],
    "provenance": {"run_id": "r1"},
    "genes": [{"gene": "CYP2C19", "diplotypes": ["*1/*2"], "phenotype": "Intermediate Metabolizer",
               "status": "CALLED", "concordant_with_pharmcat": True}],
    "drug_guidance": {"matched": [{"drug": "clopidogrel"}], "not_evaluable": []}}


@pytest.fixture()
def api(tmp_path, monkeypatch):
    lay = RunLayout(tmp_path / "outputs", "DEMO")
    lay.create()
    (lay.dir / "findings.json").write_text(json.dumps(FINDINGS))
    (lay.dir / "report.html").write_text("<html>RESEARCH USE ONLY</html>")
    lay.publish()
    (tmp_path / "secret.txt").write_text("do not serve")
    monkeypatch.setenv("PGX_OUTPUTS", str(tmp_path / "outputs"))
    monkeypatch.setenv("PGX_UPLOADS", str(tmp_path / "uploads"))
    monkeypatch.setenv("PGX_MAX_UPLOAD_MB", "0.001")          # ~1 KB, to exercise the limit
    import pgx.api.app as appmod
    importlib.reload(appmod)
    return appmod, TestClient(appmod.app)


def test_health(api):
    assert api[1].get("/api/health").json()["status"] == "ok"


def test_samples_findings_report(api):
    _, c = api
    s = c.get("/api/samples").json()
    assert s[0]["sample"] == "DEMO" and s[0]["display_name"] == "DEMO"
    assert s[0]["recommendations"] == 1 and s[0]["run_id"] == "r1"
    assert c.get("/api/samples/DEMO/findings").json()["genes"][0]["diplotypes"] == ["*1/*2"]
    assert "RESEARCH USE ONLY" in c.get("/api/samples/DEMO/report").text


@pytest.mark.parametrize("name", ["..%2F..%2Fsecret.txt", "..", "DEMO%2F..%2F..", "NOPE"])
def test_unknown_or_traversal_is_404(api, name):
    assert api[1].get(f"/api/samples/{name}/findings").status_code == 404


def test_upload_rejects_non_vcf(api):
    assert api[1].post("/api/runs", files={"vcf": ("notes.txt", b"hello")}).status_code == 400


def test_upload_size_limit_streams_and_cleans_up(api, tmp_path):
    r = api[1].post("/api/runs", files={"vcf": ("big.vcf", b"#" * 5000)})
    assert r.status_code == 413
    assert not any((tmp_path / "uploads").rglob("big.vcf"))       # partial file removed


def test_public_run_validates_sample(api):
    _, c = api
    assert c.post("/api/runs/public", json={"source": "giab", "sample": "../../x"}).status_code == 400
    assert c.post("/api/runs/public", json={"source": "giab", "sample": "HG999"}).status_code == 400
    assert c.post("/api/runs/public", json={"source": "ftp", "sample": "HG001"}).status_code == 400


def test_queue_limit(api):
    appmod, c = api
    for i in range(appmod.MAX_PENDING_JOBS):
        appmod._jobs[f"j{i}"] = {"id": f"j{i}", "status": "running"}
    r = c.post("/api/runs", files={"vcf": ("a.vcf", b"##fileformat=VCFv4.2\n")})
    assert r.status_code == 429


def test_failed_job_hides_internals(api):
    appmod, c = api
    appmod._jobs["x"] = {"id": "x", "status": "queued"}
    appmod._fail("x", "Pipeline error - see the server log for details")
    body = c.get("/api/runs/x").json()
    assert "trace" not in body and "Traceback" not in json.dumps(body)


# ---- job lifecycle: every failure ends in a terminal state and frees the queue ---
def _pending(appmod):
    return sum(1 for j in appmod._jobs.values() if j["status"] in ("queued", "running"))


def _no_uploads_left(tmp_path):
    return not any(p.is_file() for p in (tmp_path / "uploads").rglob("*"))


def test_index_failure_is_terminal_and_cleaned(api, tmp_path):
    appmod, c = api
    appmod.MAX_UPLOAD_BYTES = 10_000
    r = c.post("/api/runs", files={"vcf": ("bad.vcf", b"not a vcf\n")})
    assert r.status_code == 400
    assert _pending(appmod) == 0 and _no_uploads_left(tmp_path)
    assert list(appmod._jobs.values())[-1]["status"] == "failed"


@pytest.mark.parametrize("exc", [OSError("disk full"), RuntimeError("boom")])
def test_io_errors_during_upload_are_terminal(api, tmp_path, monkeypatch, exc):
    appmod, c = api

    async def broken(*_a, **_k):
        raise exc
    monkeypatch.setattr(appmod, "_save_upload", broken)
    with pytest.raises(type(exc)):
        c.post("/api/runs", files={"vcf": ("a.vcf", b"x")})
    assert _pending(appmod) == 0 and _no_uploads_left(tmp_path)


def test_cancelled_request_is_terminal(api, tmp_path, monkeypatch):
    import asyncio
    appmod, c = api

    async def cancelled(*_a, **_k):
        raise asyncio.CancelledError()
    monkeypatch.setattr(appmod, "_save_upload", cancelled)
    with pytest.raises(BaseException):  # noqa: B017 - cancellation propagates by design
        c.post("/api/runs", files={"vcf": ("a.vcf", b"x")})
    assert _pending(appmod) == 0 and _no_uploads_left(tmp_path)


def test_submission_failure_is_terminal(api, tmp_path, monkeypatch):
    appmod, c = api
    appmod.MAX_UPLOAD_BYTES = 10_000
    monkeypatch.setattr(appmod._executor, "submit", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("down")))
    vcf = (b"##fileformat=VCFv4.2\n##contig=<ID=chr10,length=133797422>\n"
           b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    r = c.post("/api/runs", files={"vcf": ("ok.vcf", vcf)})
    assert r.status_code == 503
    assert _pending(appmod) == 0 and _no_uploads_left(tmp_path)


def test_failed_uploads_do_not_exhaust_the_queue(api):
    appmod, c = api
    for _ in range(appmod.MAX_PENDING_JOBS + 3):                 # more failures than the limit
        assert c.post("/api/runs", files={"vcf": ("big.vcf", b"#" * 5000)}).status_code == 413
    assert _pending(appmod) == 0

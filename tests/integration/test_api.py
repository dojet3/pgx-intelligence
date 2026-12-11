"""REST API smoke tests (no pipeline run: a findings.json is written directly)."""
import importlib
import json

import pytest

fastapi = pytest.importorskip("fastapi")
from fastapi.testclient import TestClient  # noqa: E402


@pytest.fixture()
def client(tmp_path, monkeypatch):
    s = tmp_path / "outputs" / "DEMO"
    s.mkdir(parents=True)
    (s / "findings.json").write_text(json.dumps({
        "sample": "DEMO", "generated_at": "now", "pipeline_version": "0.1.0", "conflicts": [],
        "genes": [{"gene": "CYP2C19", "diplotypes": ["*1/*2"], "phenotype": "Intermediate Metabolizer",
                   "status": "CALLED", "concordant_with_pharmcat": True}],
        "drug_guidance": {"matched": [{"drug": "clopidogrel"}], "not_evaluable": []}}))
    (s / "report.html").write_text("<html>RESEARCH USE ONLY</html>")
    monkeypatch.setenv("PGX_OUTPUTS", str(tmp_path / "outputs"))
    import pgx.api.app as appmod
    importlib.reload(appmod)
    return TestClient(appmod.app)


def test_health(client):
    assert client.get("/api/health").json()["status"] == "ok"


def test_samples_and_findings(client):
    s = client.get("/api/samples").json()
    assert s[0]["sample"] == "DEMO" and s[0]["recommendations"] == 1
    assert client.get("/api/samples/DEMO/findings").json()["genes"][0]["diplotypes"] == ["*1/*2"]
    assert "RESEARCH USE ONLY" in client.get("/api/samples/DEMO/report").text


def test_path_traversal_and_unknown(client):
    assert client.get("/api/samples/..%2F..%2Fetc/findings").status_code == 404
    assert client.get("/api/samples/NOPE/findings").status_code == 404
    assert client.get("/api/runs/unknown").status_code == 404


def test_upload_rejects_non_vcf(client):
    r = client.post("/api/runs", files={"vcf": ("notes.txt", b"hello")})
    assert r.status_code == 400

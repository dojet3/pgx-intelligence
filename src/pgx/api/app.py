"""Stage 10 - REST API + static frontend (FastAPI).

LOCAL DEMO SERVER. There is no authentication: bind it to 127.0.0.1 (the default
of `pgx serve`) and do not expose it to a network. Genomic results are personal
data; see docs/ARCHITECTURE.md ("Security model").

GET  /api/health
GET  /api/genomes                     public genomes that can be fetched
GET  /api/samples                     analysed samples (latest successful run)
GET  /api/samples/{s}/findings        findings.json
GET  /api/samples/{s}/manifest        manifest.json (stage status, timings)
GET  /api/samples/{s}/report          report.html
POST /api/runs                        upload a VCF (+ optional BED) and analyse it
POST /api/runs/public                 fetch a public genome (GIAB / 1000G) and analyse it
GET  /api/runs, /api/runs/{job_id}    job status and current stage

Hardening: uploads are streamed to disk with a size limit and deleted after the
run; every job reaches a terminal state (done/failed) on any error, including
cancelled requests, so failures cannot exhaust the bounded queue; sample names are
mapped to collision-free storage IDs; results are read through the atomic LATEST
pointer; clients get short error messages while details go to the server log.
"""
from __future__ import annotations

import json
import logging
import os
import re
import shutil
import threading
import uuid
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pysam
from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

from .. import __version__
from ..pipeline import RunOptions, run
from ..runs import display_id, ensure_inside, read_pointer, safe_id
from ..sources import GIAB_CORIELL, GIAB_SAMPLES

ROOT = Path(__file__).resolve().parents[3]
OUTPUTS = Path(os.getenv("PGX_OUTPUTS", ROOT / "outputs")).resolve()
UPLOADS = Path(os.getenv("PGX_UPLOADS", ROOT / "data/uploads")).resolve()
FRONTEND = ROOT / "frontend/dist"
MAX_UPLOAD_BYTES = int(float(os.getenv("PGX_MAX_UPLOAD_MB", "500")) * 1024 * 1024)
MAX_BED_BYTES = 50 * 1024 * 1024
MAX_PENDING_JOBS = int(os.getenv("PGX_MAX_PENDING_JOBS", "3"))
KEEP_UPLOADS = os.getenv("PGX_KEEP_UPLOADS", "0") == "1"
CHUNK = 1024 * 1024
PUBLIC_SAMPLE = re.compile(r"^[A-Za-z0-9_-]{2,32}$")

log = logging.getLogger("pgx.api")
app = FastAPI(title="PGx Intelligence API", version=__version__)
_executor = ThreadPoolExecutor(max_workers=1)
_jobs: dict[str, dict] = {}
_lock = threading.Lock()
STAGE_ORDER = ["1_ingestion", "1b_region_subset", "2_normalization", "3_quality_control",
               "4_pgx_targets", "5_annotation", "6_interpretation", "7_evidence_integration",
               "8_explanations", "9_report"]


def _next_stage(done: str) -> str:
    i = STAGE_ORDER.index(done) if done in STAGE_ORDER else -1
    return STAGE_ORDER[i + 1] if i + 1 < len(STAGE_ORDER) else "finishing"


class PublicRun(BaseModel):
    source: str            # giab | 1kgp
    sample: str
    annotate: bool = True
    pharmcat: bool = True


def _set(job_id: str, **kw) -> None:
    with _lock:
        _jobs[job_id].update(kw)


def _fail(job_id: str, public_message: str) -> None:
    """Log the full traceback server-side; give the client a short message only."""
    log.exception("job %s failed", job_id)
    if job_id in _jobs:
        _set(job_id, status="failed", detail=public_message)


def _execute(job_id: str, opts: RunOptions, cleanup: Path | None = None) -> None:
    try:
        _set(job_id, status="running", stage="1_ingestion")
        manifest, findings = run(opts, progress=lambda s: _set(job_id, stage=_next_stage(s)))
        last = manifest.stages[-1] if manifest.stages else None
        _set(job_id, status="done" if findings else "failed", sample=manifest.sample,
             run_id=manifest.run_id, stage="finished" if findings else (last.stage if last else None),
             detail=None if findings else (last.detail if last else "pipeline stopped"))
    except Exception:
        _fail(job_id, "Pipeline error - see the server log for details")
    finally:
        if cleanup is not None and not KEEP_UPLOADS:
            shutil.rmtree(cleanup, ignore_errors=True)


def _new_job(kind: str, label: str) -> str:
    with _lock:
        pending = sum(1 for j in _jobs.values() if j["status"] in ("queued", "running"))
        if pending >= MAX_PENDING_JOBS:
            raise HTTPException(429, f"Too many jobs in progress (limit {MAX_PENDING_JOBS}); try again later")
        job_id = uuid.uuid4().hex[:10]
        _jobs[job_id] = {"id": job_id, "kind": kind, "label": label, "status": "queued", "stage": None}
    return job_id


def _latest_dir(sample: str) -> Path:
    """`sample` is a storage ID; resolve it through the atomic LATEST pointer."""
    if safe_id(sample) != sample:
        raise HTTPException(404, "Unknown sample")
    try:
        sample_dir = ensure_inside(OUTPUTS, OUTPUTS / sample)
    except ValueError:
        raise HTTPException(404, "Unknown sample") from None
    run_dir = read_pointer(sample_dir)
    if run_dir is None:
        raise HTTPException(404, "Unknown sample")
    return run_dir


def _file(sample: str, name: str) -> Path:
    p = _latest_dir(sample) / name
    if not p.exists():
        raise HTTPException(404, f"No {name} for this sample")
    return p


async def _save_upload(upload: UploadFile, dest: Path, limit: int) -> int:
    """Stream to disk in 1 MB chunks; never hold the whole file in memory."""
    size = 0
    with open(dest, "wb") as fh:
        while chunk := await upload.read(CHUNK):
            size += len(chunk)
            if size > limit:
                fh.close()
                dest.unlink(missing_ok=True)
                raise HTTPException(413, f"File larger than {limit // (1024 * 1024)} MB")
            fh.write(chunk)
    return size


@app.get("/api/health")
def health() -> dict:
    return {"status": "ok", "version": __version__,
            "pharmcat": (ROOT / "tools/pharmcat.jar").exists() and shutil.which("java") is not None,
            "max_upload_mb": MAX_UPLOAD_BYTES // (1024 * 1024)}


@app.get("/api/genomes")
def genomes() -> dict:
    return {"giab": [{"sample": s, "coriell": GIAB_CORIELL[s]} for s in GIAB_SAMPLES],
            "1kgp": {"note": "any of the 3,202 1000 Genomes 30x samples, e.g. HG00096, NA12878, NA19240"}}


@app.get("/api/samples")
def samples() -> list[dict]:
    out = []
    for sample_dir in sorted(d for d in OUTPUTS.glob("*") if d.is_dir()):
        run_dir = read_pointer(sample_dir)
        if run_dir is None or not (run_dir / "findings.json").exists():
            continue
        f = json.loads((run_dir / "findings.json").read_text())
        out.append({"sample": sample_dir.name, "display_name": display_id(sample_dir),
                    "generated_at": f["generated_at"],
                    "run_id": f.get("provenance", {}).get("run_id"),
                    "genes": [{"gene": g["gene"], "diplotypes": g["diplotypes"], "phenotype": g["phenotype"],
                               "status": g["status"], "concordant": g["concordant_with_pharmcat"]}
                              for g in f["genes"]],
                    "conflicts": len(f["conflicts"]), "recommendations": len(f["drug_guidance"]["matched"])})
    return out


@app.get("/api/samples/{sample}/findings")
def findings(sample: str) -> dict:
    return json.loads(_file(sample, "findings.json").read_text())


@app.get("/api/samples/{sample}/manifest")
def manifest(sample: str) -> dict:
    return json.loads(_file(sample, "manifest.json").read_text())


@app.get("/api/samples/{sample}/report")
def report(sample: str):
    return FileResponse(_file(sample, "report.html"), media_type="text/html")


def _submit(job_id: str, fn, *args) -> None:
    """Hand a job to the worker; if that fails the job must still end in a terminal state."""
    try:
        _executor.submit(fn, *args)
    except Exception:
        _fail(job_id, "Could not start the job")
        raise HTTPException(503, "Could not start the job") from None


@app.post("/api/runs")
async def create_run(vcf: UploadFile = File(...), bed: UploadFile | None = File(None),
                     sample: str | None = Form(None), annotate: bool = Form(True),
                     pharmcat: bool = Form(True)) -> dict:
    name = safe_id(Path(vcf.filename or "input.vcf.gz").name, "input.vcf.gz")
    if not name.endswith((".vcf.gz", ".vcf.bgz", ".vcf")):
        raise HTTPException(400, "Upload a .vcf or bgzipped .vcf.gz file")
    job_id = _new_job("upload", name)
    work = UPLOADS / job_id
    handed_over = False
    try:
        work.mkdir(parents=True, exist_ok=True)
        raw = work / name
        await _save_upload(vcf, raw, MAX_UPLOAD_BYTES)
        vcf_path = work / "input.vcf.gz"
        try:
            if name.endswith(".vcf"):
                pysam.tabix_compress(str(raw), str(vcf_path), force=True)
            else:
                vcf_path = raw
            pysam.tabix_index(str(vcf_path), preset="vcf", force=True)
        except Exception:
            raise HTTPException(400, "Could not compress/index the VCF: it must be a sorted VCF, "
                                     "plain or bgzip-compressed") from None
        bed_path = None
        if bed is not None and bed.filename:
            bed_path = work / "callable.bed"
            await _save_upload(bed, bed_path, MAX_BED_BYTES)
        opts = RunOptions(input_vcf=vcf_path, sample=sample or None, output_dir=OUTPUTS,
                          callable_bed=bed_path, annotate=annotate, pharmcat=pharmcat)
        _submit(job_id, _execute, job_id, opts, work)
        handed_over = True                         # the worker now owns `work` and cleans it up
    except HTTPException as exc:
        if _jobs[job_id]["status"] not in ("failed", "done"):
            _set(job_id, status="failed", detail=str(exc.detail))
        raise
    except BaseException:                          # I/O errors, client disconnect / cancellation
        _fail(job_id, "Upload failed")
        raise
    finally:
        if not handed_over:
            shutil.rmtree(work, ignore_errors=True)
    return _jobs[job_id]


@app.post("/api/runs/public")
def create_public_run(req: PublicRun) -> dict:
    from ..references import extract_regions
    from ..sources import KGP_RAW, giab_urls

    if req.source not in ("giab", "1kgp"):
        raise HTTPException(400, "source must be giab or 1kgp")
    if not PUBLIC_SAMPLE.match(req.sample) or (req.source == "giab" and req.sample not in GIAB_SAMPLES):
        raise HTTPException(400, "Unknown or invalid sample identifier")
    job_id = _new_job("public", f"{req.source}:{req.sample}")

    def task():
        try:
            _set(job_id, status="running", stage="0_fetch")
            regions = json.loads((ROOT / "data/references/gene_regions.json").read_text())
            samples_dir = ROOT / "data/samples"
            if req.source == "giab":
                import requests
                vcf_url, bed_url = giab_urls(req.sample)
                vcf = extract_regions(vcf_url, regions, samples_dir / f"{req.sample}_giab_pgx.vcf.gz")
                bed = ROOT / f"data/references/{req.sample}_GRCh38_v4.2.1_benchmark.bed"
                if not bed.exists():
                    r = requests.get(bed_url, timeout=300, verify=os.getenv("CURL_CA_BUNDLE", True))
                    r.raise_for_status()
                    bed.write_bytes(r.content)
            else:
                vcf = extract_regions(KGP_RAW, regions, samples_dir / f"{req.sample}_1kgp_raw_pgx.vcf.gz",
                                      sample=req.sample)
                bed = None
        except Exception:
            _fail(job_id, "Could not fetch the public genome (network or unknown sample)")
            return
        _execute(job_id, RunOptions(input_vcf=vcf, output_dir=OUTPUTS, callable_bed=bed,
                                    annotate=req.annotate, pharmcat=req.pharmcat,
                                    qc_profile="truth_set" if req.source == "giab" else None))

    _submit(job_id, task)
    return _jobs[job_id]


@app.get("/api/runs/{job_id}")
def get_run(job_id: str) -> dict:
    if job_id not in _jobs:
        raise HTTPException(404, "Unknown job")
    return _jobs[job_id]


@app.get("/api/runs")
def list_runs() -> list[dict]:
    return list(_jobs.values())


if FRONTEND.exists():
    app.mount("/", StaticFiles(directory=FRONTEND, html=True), name="frontend")

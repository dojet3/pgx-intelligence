"""Orchestration: runs stages 1-9 in order, writes every intermediate file and a
manifest.json, and stops early when a stage FAILs (bad build, REF mismatch...).

Every run gets its own directory; the LATEST pointer is switched atomically only
after a successful run (see runs.py):

outputs/<storage_id>/LATEST         -> run_id of the newest successful run
outputs/<storage_id>/runs/<run_id>/
  manifest.json            stage, status, duration, outputs
  01_ingestion.json        stage 1
  01b_pgx_regions.vcf.gz   stage 1b (+ 01b_subset.json): only the padded PGx regions
  normalized.vcf.gz        stage 2  (+ 02_normalization.json)
  qc.vcf.gz                stage 3  (+ 03_quality.json, rejected_calls.tsv)
  pgx_targets.vcf.gz       stage 4  (+ 04_targets.json)
  05_annotations.json      stage 5
  06_diplotypes.json       stage 6  (+ pharmcat/ reference run)
  findings.json            stage 7  (single source of truth)
  native/                  stage 7b (optional): PharmCAT's own preprocessor + jar on the original VCF
  report.html              stage 9
  pipeline.log
"""
from __future__ import annotations

import json
import logging
import resource
import sys
import time
from pathlib import Path

import yaml
from pydantic import BaseModel, Field

from . import __version__
from .ai_explainer import llm_explanations, template_explanation
from .annotation import Cache, EnsemblVEP, collect_variants
from .evidence import Findings, integrate
from .ingestion import validate_vcf
from .interpretation.matcher import GeneDefinition, match_gene
from .interpretation.pharmcat import PharmcatError, PharmcatResult, run_pharmcat
from .interpretation.pharmcat_native import crosscheck
from .interpretation.recommendations import lookup
from .models import Status
from .normalization import normalize_vcf
from .quality import QCConfig, run_qc
from .reporting import render_html, write_json
from .runs import RunLayout
from .subset import SubsetError, subset_to_regions
from .targets import extract_targets

ROOT = Path(__file__).resolve().parents[2]


class RunOptions(BaseModel):
    input_vcf: Path
    sample: str | None = None
    output_dir: Path = Path("outputs")
    callable_bed: Path | None = None
    genes_config: Path = ROOT / "config/genes.yaml"
    quality_config: Path = ROOT / "config/quality.yaml"
    pipeline_config: Path = ROOT / "config/pipeline.yaml"
    knowledge_dir: Path = ROOT / "data/references/pharmcat"
    gene_regions: Path = ROOT / "data/references/gene_regions.json"
    annotate: bool = True
    pharmcat: bool = True
    explain: str = "template"            # template | llm | none
    max_missing_fraction: float = 0.5
    qc_profile: str | None = None        # None = default_profile from quality.yaml; "truth_set" for GIAB
    pharmcat_native: bool = False        # stage 7b: independent PharmCAT preprocessor + jar run
    reference_fasta: Path | None = None  # local GRCh38 FASTA for stage 7b (the remote one is not enough)
    native_absent_to_ref: bool = False   # stage 7b sensitivity run: PharmCAT assumes 0/0 at absent sites


class StageRecord(BaseModel):
    stage: str
    status: str
    seconds: float
    max_rss_mb: float | None = None      # ru_maxrss: CUMULATIVE peak RSS of this Python process from start
                                         # to the end of this stage (not a per-stage figure; excludes children)
    outputs: list[str] = Field(default_factory=list)
    detail: str | None = None


class Manifest(BaseModel):
    sample: str | None                   # storage ID (folder name)
    display_sample: str | None = None    # sample ID as written in the VCF
    run_id: str | None = None
    run_dir: str | None = None
    pipeline_version: str = __version__
    options: dict
    stages: list[StageRecord] = Field(default_factory=list)
    finished: bool = False


def _max_rss_mb() -> float:
    kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss          # KiB on Linux, bytes on macOS
    return round(kb / (1024 * 1024 if sys.platform == "darwin" else 1024), 1)


def _logger(path: Path) -> logging.Logger:
    log = logging.getLogger(f"pgx.{path}")
    log.setLevel(logging.INFO)
    log.handlers.clear()
    for h in (logging.FileHandler(path, mode="w"), logging.StreamHandler()):
        h.setFormatter(logging.Formatter("%(asctime)s  %(levelname)-7s %(message)s", "%H:%M:%S"))
        log.addHandler(h)
    return log


def run(opts: RunOptions, progress=None) -> tuple[Manifest, Findings | None]:
    """`progress(stage_name)` is an optional callback (used by the web API)."""
    genes = [g["symbol"] for g in yaml.safe_load(opts.genes_config.read_text())["genes"]]
    reference = yaml.safe_load(opts.pipeline_config.read_text())["reference"]["fasta"]

    ing = validate_vcf(opts.input_vcf, opts.sample)
    sample = ing.sample_id or opts.sample or "unknown_sample"   # name inside the VCF
    layout = RunLayout(opts.output_dir, sample)                  # collision-free storage ID
    out = layout.create()
    log = _logger(out / "pipeline.log")
    manifest = Manifest(sample=layout.sample, display_sample=sample, run_id=layout.run_id, run_dir=str(out),
                        options=json.loads(opts.model_dump_json()))

    def stage(name, status, t0, outputs=(), detail=None):
        manifest.stages.append(StageRecord(stage=name, status=status, seconds=round(time.time() - t0, 2),
                                           max_rss_mb=_max_rss_mb(),
                                           outputs=[str(o) for o in outputs], detail=detail))
        (out / "manifest.json").write_text(manifest.model_dump_json(indent=2))
        log.info("%-28s %-5s %.1fs %s", name, status, time.time() - t0, detail or "")
        if progress:
            progress(name)

    # 1 ---------------------------------------------------------------------
    t0 = time.time()
    (out / "01_ingestion.json").write_text(ing.model_dump_json(indent=2))
    stage("1_ingestion", ing.validation_status.value, t0, [out / "01_ingestion.json"],
          "; ".join(i.code for i in ing.issues))
    if ing.validation_status == Status.FAIL:
        return manifest, None

    # 1b --------------------------------------------------------------------
    t0 = time.time()
    regions = json.loads(opts.gene_regions.read_text())
    try:
        sub = subset_to_regions(opts.input_vcf, regions, out / "01b_pgx_regions.vcf.gz", sample)
    except SubsetError as exc:
        stage("1b_region_subset", "FAIL", t0, detail=str(exc))
        return manifest, None
    (out / "01b_subset.json").write_text(sub.model_dump_json(indent=2))
    stage("1b_region_subset", "PASS" if sub.records_kept else "FAIL", t0,
          [out / "01b_pgx_regions.vcf.gz", out / "01b_subset.json"],
          f"kept={sub.records_kept} mode={sub.mode}" + ("" if sub.records_kept else
                                                         " - no records in the PGx regions"))
    if not sub.records_kept:
        return manifest, None

    # 2 ---------------------------------------------------------------------
    t0 = time.time()
    norm = normalize_vcf(out / "01b_pgx_regions.vcf.gz", reference, out / "normalized.vcf.gz", sample)
    (out / "02_normalization.json").write_text(norm.model_dump_json(indent=2))
    stage("2_normalization", norm.validation_status.value, t0,
          [out / "normalized.vcf.gz", out / "02_normalization.json"],
          f"split={norm.split_records} realigned={norm.realigned_records} ref_mismatch={norm.ref_mismatches}")
    if norm.validation_status == Status.FAIL:
        return manifest, None

    # 3 ---------------------------------------------------------------------
    t0 = time.time()
    qc = run_qc(out / "normalized.vcf.gz", out / "qc.vcf.gz", sample,
                QCConfig.from_yaml(opts.quality_config, opts.qc_profile), out / "rejected_calls.tsv")
    (out / "03_quality.json").write_text(qc.model_dump_json(indent=2))
    stage("3_quality_control", qc.validation_status.value, t0,
          [out / "qc.vcf.gz", out / "03_quality.json", out / "rejected_calls.tsv"],
          f"status_counts={qc.status_counts}")

    # 4 ---------------------------------------------------------------------
    t0 = time.time()
    targets = extract_targets(out / "qc.vcf.gz", sample, opts.knowledge_dir / "alleles", genes,
                              opts.callable_bed, out / "pgx_targets.vcf.gz")
    (out / "04_targets.json").write_text(targets.model_dump_json(indent=2))
    stage("4_pgx_targets", "PASS", t0, [out / "pgx_targets.vcf.gz", out / "04_targets.json"],
          " ".join(f"{g}:{t.counts.get('MISSING', 0)}missing" for g, t in targets.genes.items()))

    # 5 ---------------------------------------------------------------------
    t0 = time.time()
    annotations = {}
    if opts.annotate:
        pos = {(c.chrom, c.position) for t in targets.genes.values() for c in t.calls}
        variants = collect_variants(out / "qc.vcf.gz", sample, regions, pos)
        annotations = EnsemblVEP(Cache(ROOT / "data/cache/vep.sqlite")).annotate(variants)
        errors = sum(1 for a in annotations.values() if a.error)
        (out / "05_annotations.json").write_text(json.dumps(
            {k: a.model_dump() for k, a in annotations.items()}, indent=1))
        stage("5_annotation", "WARN" if errors else "PASS", t0, [out / "05_annotations.json"],
              f"{len(annotations)} variants, {errors} errors")
    else:
        stage("5_annotation", "SKIPPED", t0)

    # 6 ---------------------------------------------------------------------
    t0 = time.time()
    results = {}
    for gene in genes:
        tr = json.loads((opts.knowledge_dir / "alleles" / f"{gene}_translation.json").read_text())
        pf = opts.knowledge_dir / "phenotypes" / f"{gene}.json"
        defn = GeneDefinition(tr, json.loads(pf.read_text()) if pf.exists() else None)
        results[gene] = match_gene(defn, targets.genes[gene], opts.max_missing_fraction)
    (out / "06_diplotypes.json").write_text(json.dumps(
        {g: r.model_dump() for g, r in results.items()}, indent=1))
    guidance = lookup(opts.knowledge_dir / "cpic_guidance.json", results)
    pc = None
    if opts.pharmcat:
        try:
            pc = run_pharmcat(out / "pgx_targets.vcf.gz", out / "pharmcat", genes)
        except (PharmcatError, FileNotFoundError) as e:
            # the cross-check is optional: a report this pipeline cannot read is recorded as a
            # failed comparison, not allowed to discard results that are already correct
            pc = PharmcatResult(available=True, error=f"report unusable: {e}")
    stage("6_interpretation", "PASS", t0, [out / "06_diplotypes.json", out / "pharmcat"],
          " ".join(f"{g}={'/'.join(d.name for d in r.diplotypes) or r.status}" for g, r in results.items())
          + (f" | pharmcat: {pc.error or 'ok'}" if pc else " | pharmcat skipped"))

    # 7 ---------------------------------------------------------------------
    t0 = time.time()
    kv = json.loads((opts.knowledge_dir / "VERSION.json").read_text())
    regions_meta = regions
    provenance = {
        "genome_build": ing.genome_build, "reference_fasta": reference,
        "input_vcf": Path(opts.input_vcf).name, "run_id": layout.run_id,
        "callable_bed": Path(opts.callable_bed).name if opts.callable_bed else "none",
        "pharmcat_knowledge": f"{kv['tag']} ({kv['commit'][:10]})",
        "pharmcat_data_version": kv["data_version"],
        "pharmcat_jar": (pc.version if pc and pc.available else "not run"),
        "ensembl_release": str(regions_meta.get("ensembl_release")),
        "bcftools": norm.tool_version,
        "qc_config": QCConfig.from_yaml(opts.quality_config, opts.qc_profile).model_dump(),
    }
    # findings.json is shareable: keep metrics, drop local file-system paths
    paths = {"input_path", "output_path"}
    quality = {"ingestion": ing.model_dump(exclude={"issues"} | paths),
               "normalization": norm.model_dump(exclude={"issues", "reference"} | paths),
               "qc": qc.model_dump(exclude={"issues", "config"} | paths)}
    findings = integrate(sample, targets, results, annotations, pc, guidance, quality, provenance)
    findings.storage_id = layout.sample
    stage("7_evidence_integration", "WARN" if findings.conflicts else "PASS", t0,
          [out / "findings.json"], f"{len(findings.conflicts)} conflicts with PharmCAT")

    # 7b (optional) ------------------------------------------------------------
    if opts.pharmcat_native:
        t0 = time.time()
        # crosscheck() never raises; an execution failure is a WARN, never a failed run
        cc = crosscheck(opts.input_vcf, out / "native", opts.reference_fasta, genes, sample, findings,
                        absent_to_ref=opts.native_absent_to_ref)
        findings.native_crosscheck = cc
        verdicts = " ".join(f"{c.gene}={c.diplotype_verdict}" for c in cc.genes)
        stage("7b_pharmcat_native", {"OK": "PASS", "SKIPPED": "SKIPPED", "FAILED": "WARN"}[cc.status], t0,
              [out / "native"] if (out / "native").exists() else [],
              f"{cc.status} ({cc.error_kind}): {cc.error}" if cc.error
              else f"{verdicts} | peak child RSS {cc.peak_child_rss_mb} MB")

    # 8 ---------------------------------------------------------------------
    t0 = time.time()
    if opts.explain == "llm":
        findings.explanations = llm_explanations(findings)
    elif opts.explain == "template":
        findings.explanations = {g.gene: template_explanation(g) for g in findings.genes}
    stage("8_explanations", "PASS" if opts.explain != "none" else "SKIPPED", t0, detail=opts.explain)

    # 9 ---------------------------------------------------------------------
    t0 = time.time()
    write_json(findings, out / "findings.json")
    render_html(findings, out / "report.html")
    stage("9_report", "PASS", t0, [out / "findings.json", out / "report.html"])
    manifest.finished = True
    (out / "manifest.json").write_text(manifest.model_dump_json(indent=2))
    t0 = time.time()
    try:
        layout.publish()                  # atomic LATEST switch; previous result stays valid on failure
    except OSError as exc:
        manifest.finished = False
        stage("10_publish", "FAIL", t0, detail=f"could not update LATEST: {exc}")
        return manifest, None
    return manifest, findings

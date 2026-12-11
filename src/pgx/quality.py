"""Stage 3 - quality control.

A deterministic rule engine assigns every genotype a QC status. Nothing is
deleted: failed calls stay in the VCF (INFO/QC_STATUS, INFO/QC_REASONS) and are
listed in rejected_calls.tsv, so every decision can be traced to a rule.

Status precedence (first match wins as the headline status, all reasons kept):
UNSUPPORTED > NO_CALL > FILTERED > LOW_QUALITY > LOW_GQ > INSUFFICIENT_DEPTH
> ALLELE_IMBALANCE > PASS
"""
from __future__ import annotations

import csv
import tempfile
from collections import Counter
from pathlib import Path

import pysam
import yaml
from pydantic import BaseModel, Field

from .models import Issue, Status, _add_issue

PRECEDENCE = ["UNSUPPORTED", "NO_CALL", "FILTERED", "LOW_QUALITY", "LOW_GQ",
              "INSUFFICIENT_DEPTH", "ALLELE_IMBALANCE"]
TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}


class QCConfig(BaseModel):
    require_pass_filter: bool = True
    min_qual: float = 30
    min_depth: int = 10
    min_genotype_quality: int = 20
    ab_min: float = 0.25
    ab_max: float = 0.75

    @classmethod
    def from_yaml(cls, path: str | Path) -> QCConfig:
        q = yaml.safe_load(Path(path).read_text())["quality_control"]
        ab = q.pop("heterozygous_allele_balance", {})
        return cls(**q, ab_min=ab.get("min", 0.25), ab_max=ab.get("max", 0.75))


class QualityReport(BaseModel):
    input_path: str
    output_path: str
    config: QCConfig
    records: int = 0
    status_counts: dict[str, int] = Field(default_factory=dict)
    reason_counts: dict[str, int] = Field(default_factory=dict)
    # sample-level metrics over PASS, non-reference genotypes
    pass_variant_genotypes: int = 0
    snv_transitions: int = 0
    snv_transversions: int = 0
    ti_tv: float | None = None
    het: int = 0
    hom_alt: int = 0
    het_hom_ratio: float | None = None
    call_rate: float | None = None
    notes: list[str] = Field(default_factory=list)
    issues: list[Issue] = Field(default_factory=list)
    validation_status: Status = Status.PASS

    def add(self, level: Status, code: str, message: str) -> None:
        _add_issue(self, level, code, message)


def evaluate(rec: pysam.VariantRecord, sample: str, cfg: QCConfig) -> list[str]:
    """Return the list of failed rules for one (biallelic, normalised) record."""
    reasons: list[str] = []
    alt = rec.alts[0] if rec.alts else None
    if alt is None or alt == "*" or alt.startswith("<"):
        return ["UNSUPPORTED"]

    call = rec.samples[sample]
    gt = call.get("GT")
    if gt is None or any(a is None for a in gt):
        return ["NO_CALL"]
    non_ref = any(a > 0 for a in gt)

    filters = list(rec.filter.keys())
    if cfg.require_pass_filter and filters and filters != ["PASS"]:
        reasons.append("FILTERED")
    if non_ref and rec.qual is not None and rec.qual < cfg.min_qual:
        reasons.append("LOW_QUALITY")
    gq = call.get("GQ")
    if gq is not None and gq < cfg.min_genotype_quality:
        reasons.append("LOW_GQ")
    dp = call.get("DP")
    if dp is not None and dp < cfg.min_depth:
        reasons.append("INSUFFICIENT_DEPTH")

    # allele balance: het REF/ALT calls only. In a HET_ALT record (sample is 1/2)
    # the "0" is another ALT, so REF-vs-ALT balance is meaningless.
    if len(set(gt)) == 2 and 0 in gt and "HET_ALT" not in rec.info:
        ad = call.get("AD")
        if ad and len(ad) >= 2 and None not in ad[:2] and (ad[0] + ad[1]) > 0:
            ab = ad[1] / (ad[0] + ad[1])
            if not cfg.ab_min <= ab <= cfg.ab_max:
                reasons.append("ALLELE_IMBALANCE")
    return reasons


def headline(reasons: list[str]) -> str:
    for status in PRECEDENCE:
        if status in reasons:
            return status
    return "PASS"


def run_qc(input_vcf: str | Path, output_vcf: str | Path, sample: str,
           cfg: QCConfig, rejected_tsv: str | Path | None = None) -> QualityReport:
    input_vcf, output_vcf = Path(input_vcf), Path(output_vcf)
    report = QualityReport(input_path=str(input_vcf), output_path=str(output_vcf), config=cfg)
    statuses: Counter[str] = Counter()
    reasons_all: Counter[str] = Counter()
    called = 0
    rejected_rows: list[list] = []

    with pysam.VariantFile(str(input_vcf)) as src, tempfile.TemporaryDirectory() as tmp:
        hdr = src.header
        hdr.add_line('##INFO=<ID=QC_STATUS,Number=1,Type=String,Description="Stage 3 QC status">')
        hdr.add_line('##INFO=<ID=QC_REASONS,Number=.,Type=String,Description="All failed QC rules">')
        plain = Path(tmp) / "qc.vcf"
        with pysam.VariantFile(str(plain), "w", header=hdr) as out:
            for rec in src:
                report.records += 1
                rec.translate(out.header)
                reasons = evaluate(rec, sample, cfg)
                status = headline(reasons)
                statuses[status] += 1
                reasons_all.update(reasons)
                rec.info["QC_STATUS"] = status
                if reasons:
                    rec.info["QC_REASONS"] = reasons

                gt = rec.samples[sample].get("GT")
                if status not in ("NO_CALL", "UNSUPPORTED"):
                    called += 1
                if status == "PASS" and gt and any(a and a > 0 for a in gt):
                    report.pass_variant_genotypes += 1
                    alt, ref = (rec.alts or ("",))[0], rec.ref or ""
                    if len(ref) == 1 and len(alt) == 1:
                        if (ref, alt) in TRANSITIONS:
                            report.snv_transitions += 1
                        else:
                            report.snv_transversions += 1
                    if "HET_ALT" not in rec.info:
                        if len(set(gt)) == 1:
                            report.hom_alt += 1
                        else:
                            report.het += 1
                elif status != "PASS" and gt and any(a and a > 0 for a in gt):
                    call = rec.samples[sample]
                    rejected_rows.append([rec.chrom, rec.pos, rec.ref, (rec.alts or ("",))[0],
                                          "/".join(str(a) for a in gt), status, ";".join(reasons),
                                          ";".join(str(k) for k in rec.filter), rec.qual,
                                          call.get("DP"), call.get("GQ"),
                                          ",".join(map(str, call.get("AD") or []))])
                out.write(rec)
        pysam.tabix_compress(str(plain), str(output_vcf), force=True)
        pysam.tabix_index(str(output_vcf), preset="vcf", force=True)

    report.status_counts = dict(statuses)
    report.reason_counts = dict(reasons_all)
    if report.snv_transversions:
        report.ti_tv = round(report.snv_transitions / report.snv_transversions, 3)
    if report.hom_alt:
        report.het_hom_ratio = round(report.het / report.hom_alt, 3)
    if report.records:
        report.call_rate = round(called / report.records, 4)
    report.notes.append("Ti/Tv and het/hom are computed on a few hundred kb of targeted genes; "
                        "genome-wide expectations (Ti/Tv ~2.0-2.1 for WGS) do not apply directly.")

    if rejected_tsv:
        with open(rejected_tsv, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["chrom", "pos", "ref", "alt", "gt", "status", "reasons", "filter",
                        "qual", "dp", "gq", "ad"])
            w.writerows(rejected_rows)

    if report.call_rate is not None and report.call_rate < 0.95:
        report.add(Status.WARN, "LOW_CALL_RATE", f"Call rate {report.call_rate:.1%} < 95%")
    if rejected_rows:
        report.add(Status.WARN, "REJECTED_VARIANT_CALLS",
                   f"{len(rejected_rows)} non-reference genotypes failed QC (see rejected_calls.tsv)")
    return report

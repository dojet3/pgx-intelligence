"""Call-set benchmarking: compare a query VCF (e.g. raw 1000 Genomes calls for
NA12878) against a GIAB truth set (HG001) inside the GIAB confident regions.

Matching is on normalised (chrom, pos, ref, alt) after stage 2 + 3 - a simple
allele-level comparison. Production benchmarking uses haplotype-aware tools
(hap.py / vcfeval) that also reconcile different representations of complex
variants; this module is a transparent approximation for the targeted genes.
"""
from __future__ import annotations

from pathlib import Path

import pysam
from pydantic import BaseModel

from .targets import CallableRegions


class BenchmarkResult(BaseModel):
    truth: str
    query: str
    region_bed: str
    tp: int
    fp: int
    fn: int
    precision: float | None
    recall: float | None
    f1: float | None
    genotype_concordance: float | None
    by_type: dict[str, dict[str, int]]
    examples_fp: list[str]
    examples_fn: list[str]


def _calls(vcf: Path, sample: str | None, bed: CallableRegions, pass_only: bool) -> dict:
    out = {}
    with pysam.VariantFile(str(vcf)) as v:
        s = sample or list(v.header.samples)[0]
        for rec in v:
            alt = rec.alts[0] if rec.alts else None
            if not alt or alt == "*" or alt.startswith("<"):
                continue
            if pass_only and rec.info.get("QC_STATUS", "PASS") != "PASS":
                continue
            gt = rec.samples[s].get("GT")
            if not gt or None in gt or not any(a > 0 for a in gt):
                continue
            if not bed.contains(rec.chrom, rec.pos):
                continue
            kind = "SNV" if len(rec.ref or "") == len(alt) == 1 else "indel"
            out[(rec.chrom, rec.pos, rec.ref, alt)] = (sum(1 for a in gt if a > 0), kind)
    return out


def benchmark(truth_vcf: Path, query_vcf: Path, bed: Path, query_sample: str | None = None) -> BenchmarkResult:
    chroms = {f"chr{i}" for i in range(1, 23)}
    regions = CallableRegions(bed, chroms)
    truth = _calls(truth_vcf, None, regions, pass_only=False)
    query = _calls(query_vcf, query_sample, regions, pass_only=True)
    tp = truth.keys() & query.keys()
    fp, fn = query.keys() - truth.keys(), truth.keys() - query.keys()
    by_type = {k: {"tp": 0, "fp": 0, "fn": 0} for k in ("SNV", "indel")}
    for keys, label, src in ((tp, "tp", truth), (fp, "fp", query), (fn, "fn", truth)):
        for k in keys:
            by_type[src[k][1]][label] += 1
    p = len(tp) / (len(tp) + len(fp)) if tp or fp else None
    r = len(tp) / (len(tp) + len(fn)) if tp or fn else None
    f1 = 2 * p * r / (p + r) if p and r else None
    gtc = sum(truth[k][0] == query[k][0] for k in tp) / len(tp) if tp else None

    def fmt(k: tuple) -> str:
        return f"{k[0]}:{k[1]} {k[2]}>{k[3]}"

    return BenchmarkResult(truth=str(truth_vcf), query=str(query_vcf), region_bed=str(bed),
                           tp=len(tp), fp=len(fp), fn=len(fn),
                           precision=round(p, 4) if p is not None else None,
                           recall=round(r, 4) if r is not None else None,
                           f1=round(f1, 4) if f1 else None,
                           genotype_concordance=round(gtc, 4) if gtc is not None else None,
                           by_type=by_type, examples_fp=[fmt(k) for k in sorted(fp)[:15]],
                           examples_fn=[fmt(k) for k in sorted(fn)[:15]])

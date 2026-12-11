"""Stage 1 - ingestion and validation.

Answers one question before any processing: "is this file what we think it is,
and does it contain what later stages need?"  Nothing is modified here.

Design notes
- Streaming: records are iterated, never loaded into memory (WGS = millions of rows).
- Genome build is inferred from contig lengths, not from free-text headers:
  chr1 is 248,956,422 bp in GRCh38 and 249,250,621 bp in GRCh37. A build mismatch
  silently shifts every coordinate, so it is a hard failure.
"""
from __future__ import annotations

from collections import Counter
from pathlib import Path

import pysam

from .models import IngestionReport, Status

# chr1 length is the most reliable build fingerprint in a VCF header
CHR1_LENGTH_TO_BUILD = {248_956_422: "GRCh38", 249_250_621: "GRCh37"}
REQUIRED_FORMAT_FIELDS = ["GT"]
RECOMMENDED_FORMAT_FIELDS = ["DP", "GQ", "AD"]


def _infer_build(header: pysam.VariantHeader) -> tuple[str | None, str | None, str | None]:
    """Return (build, evidence, chrom_style)."""
    contigs = header.contigs
    chrom_style = None
    if "chr1" in contigs:
        chrom_style = "chr"
    elif "1" in contigs:
        chrom_style = "plain"

    for name in ("chr1", "1"):
        length = contigs[name].length if name in contigs else None
        if length:
            build = CHR1_LENGTH_TO_BUILD.get(length)
            if build:
                return build, f"contig {name} length = {length:,}", chrom_style
            return None, f"contig {name} length {length:,} matches no known build", chrom_style

    # Fallback: free-text ##reference line (weak evidence)
    for rec in header.records:
        if rec.key == "reference" and rec.value:
            text = rec.value.lower()
            if any(t in text for t in ("grch38", "hg38", "gca_000001405.15")):
                return "GRCh38", f"##reference text: {rec.value}", chrom_style
            if any(t in text for t in ("grch37", "hg19", "hs37d5", "b37")):
                return "GRCh37", f"##reference text: {rec.value}", chrom_style
    return None, None, chrom_style


def _variant_type(ref: str, alt: str) -> str:
    if alt.startswith("<"):
        return "symbolic"           # <DEL>, <NON_REF>, <*> ...
    if alt == "*":
        return "spanning_deletion"
    if len(ref) == 1 and len(alt) == 1:
        return "SNV"
    if len(ref) == len(alt):
        return "MNV"
    return "indel"


def _genotype_label(gt: tuple | None) -> str:
    if gt is None or any(a is None for a in gt):
        return "no_call"
    if all(a == 0 for a in gt):
        return "hom_ref"
    if len(set(gt)) == 1:
        return "hom_alt"
    return "het"


def validate_vcf(
    path: str | Path,
    sample_id: str | None = None,
    expected_build: str = "GRCh38",
    max_records: int | None = 200_000,
) -> IngestionReport:
    path = Path(path)
    report = IngestionReport(input_path=str(path))

    if not path.exists():
        report.add(Status.FAIL, "FILE_NOT_FOUND", f"{path} does not exist")
        return report

    try:
        vcf = pysam.VariantFile(str(path))
    except (OSError, ValueError) as exc:
        report.add(Status.FAIL, "UNREADABLE", f"pysam could not open the file: {exc}")
        return report

    with vcf:
        header = vcf.header

        # ---- samples -------------------------------------------------------
        report.samples_in_file = list(header.samples)
        if not report.samples_in_file:
            report.add(Status.FAIL, "NO_SAMPLES", "File has no genotype columns (sites-only VCF)")
            return report
        if sample_id is None:
            if len(report.samples_in_file) > 1:
                report.add(Status.FAIL, "SAMPLE_AMBIGUOUS",
                           f"{len(report.samples_in_file)} samples in file; pass --sample")
                return report
            sample_id = report.samples_in_file[0]
        elif sample_id not in report.samples_in_file:
            report.add(Status.FAIL, "SAMPLE_NOT_FOUND", f"Sample {sample_id!r} not in file")
            return report
        report.sample_id = sample_id

        # ---- header fields -------------------------------------------------
        report.format_fields = list(header.formats)
        report.info_fields = list(header.info)
        report.filters_defined = list(header.filters)
        for f in REQUIRED_FORMAT_FIELDS:
            if f not in report.format_fields:
                report.add(Status.FAIL, "MISSING_FORMAT_FIELD", f"Required FORMAT/{f} not declared")
        missing_rec = [f for f in RECOMMENDED_FORMAT_FIELDS if f not in report.format_fields]
        if missing_rec:
            report.add(Status.WARN, "MISSING_QC_FIELDS",
                       f"FORMAT fields {missing_rec} absent; the matching QC rules cannot run")

        # ---- build ---------------------------------------------------------
        build, evidence, style = _infer_build(header)
        report.genome_build, report.build_evidence, report.chrom_style = build, evidence, style
        if build is None:
            report.add(Status.FAIL, "BUILD_UNKNOWN", "Could not determine the reference genome build")
        elif build != expected_build:
            report.add(Status.FAIL, "BUILD_MISMATCH",
                       f"File is {build}, pipeline expects {expected_build} ({evidence})")
        elif evidence and evidence.startswith("##reference"):
            report.add(Status.WARN, "BUILD_WEAK_EVIDENCE", "Build inferred from header text only")

        # ---- gVCF / index --------------------------------------------------
        alts = set(header.alts) if header.alts else set()
        report.is_gvcf = bool(alts & {"NON_REF", "*"}) or "END" in header.info
        try:
            next(vcf.fetch(str(next(iter(header.contigs)))), None)
            report.is_indexed = True
        except (ValueError, StopIteration):
            report.is_indexed = False
            report.add(Status.WARN, "NOT_INDEXED",
                       "No .tbi/.csi index: region queries (stage 4) will need a full scan")
        if not report.is_gvcf:
            report.add(Status.WARN, "VARIANT_ONLY_VCF",
                       "Variant-only VCF: an absent position is NOT evidence of a reference "
                       "genotype. Confident-region BED or gVCF required for hom-ref calls.")

        # ---- streaming scan of records -------------------------------------
        vtypes: Counter[str] = Counter()
        filters: Counter[str] = Counter()
        gts: Counter[str] = Counter()
        phased = n = 0
        vcf.reset()
        for rec in vcf:                             # plain iteration, works with or without index
            n += 1
            for alt in rec.alts or ():
                vtypes[_variant_type(rec.ref or "", alt)] += 1
            filters.update([str(k) for k in rec.filter] or ["."])
            call = rec.samples[sample_id]
            gts[_genotype_label(call.get("GT"))] += 1
            phased += int(call.phased)
            if max_records and n >= max_records:
                break
        else:
            report.scan_complete = True

        report.records_scanned = n
        report.variant_types = dict(vtypes)
        report.filter_counts = dict(filters)
        report.genotype_counts = dict(gts)
        report.phased_genotypes = phased
        if n == 0:
            report.add(Status.FAIL, "EMPTY", "No variant records")

    return report

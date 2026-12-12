"""Stage 2 - variant normalisation.

Problem: one biological change can be written several ways in a VCF (an indel in
a repeat can sit anywhere along the repeat; two ALTs can share one line).
Database look-ups (stage 5) and allele definitions (stage 6) only match if every
variant has one canonical form.

What this stage does
1. bcftools norm (bundled with pysam):
   -f <ref>      left-align and trim indels against GRCh38
   -m -any       split multiallelic records into biallelic ones
   -c w          warn (not die) on REF mismatches - we count them ourselves
   --old-rec-tag keep the original record in INFO/OLD_REC (traceability)
2. A Python pass that fixes the information bcftools loses:
   when a sample is 1/2 (two different ALTs, no REF copy) bcftools writes the
   split records as 1/0 and 0/1. That "0" does NOT mean reference. We store the
   original genotype in INFO/ORIG_GT and flag INFO/HET_ALT so later stages never
   read it as a reference allele.
3. An independent REF check against the reference FASTA.
The input file is never modified.
"""
from __future__ import annotations

import tempfile
from pathlib import Path

import pysam
import pysam.bcftools as bcftools

from .models import NormalizationReport, Status


def _gt_string(call) -> str:
    gt = call.get("GT")
    if gt is None:
        return "."
    sep = "|" if call.phased else "/"
    return sep.join("." if a is None else str(a) for a in gt)


def _parse_old_rec(value) -> tuple[str, int, str, list[str]]:
    """OLD_REC = CHR|POS|REF|ALT[|USED_ALT_IDX]; pysam may split it on commas."""
    text = ",".join(value) if isinstance(value, (tuple, list)) else str(value)
    chrom, pos, ref, alts = text.split("|")[:4]
    return chrom, int(pos), ref, alts.split(",")


def normalize_vcf(
    input_vcf: str | Path,
    reference: str,
    output_vcf: str | Path,
    sample_id: str | None = None,
    max_examples: int = 20,
) -> NormalizationReport:
    input_vcf, output_vcf = Path(input_vcf), Path(output_vcf)
    output_vcf.parent.mkdir(parents=True, exist_ok=True)
    report = NormalizationReport(input_path=str(input_vcf), output_path=str(output_vcf),
                                 reference=reference)

    # --- input census -------------------------------------------------------
    with pysam.VariantFile(str(input_vcf)) as src:
        sample_id = sample_id or list(src.header.samples)[0]
        input_keys = set()
        for rec in src:
            report.records_in += 1
            if len(rec.alts or ()) > 1:
                report.multiallelic_sites += 1
            for alt in rec.alts or ():
                input_keys.add((rec.chrom, rec.pos, rec.ref, alt))

    # --- bcftools norm --------------------------------------------------------
    with tempfile.TemporaryDirectory() as tmp:
        raw = Path(tmp) / "norm_raw.vcf.gz"
        try:
            bcftools.norm("-f", reference, "-m", "-any", "-c", "w",
                          "--old-rec-tag", "OLD_REC", "-Oz", "-o", str(raw), str(input_vcf),
                          catch_stdout=False)
        except pysam.SamtoolsError as exc:
            report.add(Status.FAIL, "BCFTOOLS_FAILED", str(exc)[:1000])
            return report
        pysam.tabix_index(str(raw), preset="vcf", force=True)

        # --- Python post-pass ----------------------------------------------
        fasta = pysam.FastaFile(reference)
        original = pysam.VariantFile(str(input_vcf))       # for original genotypes
        with pysam.VariantFile(str(raw)) as norm:
            hdr = norm.header
            hdr.add_line('##INFO=<ID=ORIG_GT,Number=1,Type=String,'
                         'Description="Sample genotype before multiallelic split">')
            hdr.add_line('##INFO=<ID=HET_ALT,Number=0,Type=Flag,Description="Sample carries two '
                         'different ALT alleles at the original site; a 0 in GT is NOT REF">')
            report.tool_version = next((r.value for r in hdr.records
                                        if r.key == "bcftools_normVersion"), None)
            plain = Path(tmp) / "norm.vcf"
            seen_hetalt = set()
            with pysam.VariantFile(str(plain), "w", header=hdr) as out:
                for rec in norm:
                    report.records_out += 1
                    rec = _copy(out, rec)

                    if "OLD_REC" in rec.info:
                        o_chrom, o_pos, o_ref, o_alts = _parse_old_rec(rec.info["OLD_REC"])
                        if len(o_alts) > 1:
                            report.split_records += 1
                            orig = _find(original, o_chrom, o_pos, o_ref)
                            if orig is not None:
                                call = orig.samples[sample_id]
                                rec.info["ORIG_GT"] = _gt_string(call)
                                alleles = {a for a in (call.get("GT") or ()) if a not in (None, 0)}
                                if len(alleles) >= 2 and 0 not in (call.get("GT") or ()):
                                    rec.info["HET_ALT"] = True
                                    seen_hetalt.add((o_chrom, o_pos))
                        else:
                            report.realigned_records += 1
                    elif (rec.chrom, rec.pos, rec.ref, rec.alts[0] if rec.alts else None) \
                            not in input_keys and rec.alts:
                        report.realigned_records += 1

                    # independent REF check (bcftools only warned)
                    # REF length, not rec.stop: gVCF blocks have END far beyond the REF base
                    expected = fasta.fetch(rec.chrom, rec.start, rec.start + len(rec.ref or "")).upper()
                    if expected != (rec.ref or "").upper():
                        report.ref_mismatches += 1
                        if len(report.ref_mismatch_examples) < max_examples:
                            report.ref_mismatch_examples.append(
                                f"{rec.chrom}:{rec.pos} VCF REF={rec.ref} genome={expected}")
                    out.write(rec)
            report.het_alt_sites = len(seen_hetalt)
        original.close()
        fasta.close()

        pysam.tabix_compress(str(plain), str(output_vcf), force=True)
        pysam.tabix_index(str(output_vcf), preset="vcf", force=True)

    # --- verdict -------------------------------------------------------------
    if report.ref_mismatches:
        report.add(Status.FAIL, "REF_MISMATCH",
                   f"{report.ref_mismatches} records disagree with the reference genome - "
                   "wrong build or corrupted file")
    if report.het_alt_sites:
        report.add(Status.WARN, "HET_ALT_SITES",
                   f"{report.het_alt_sites} sites where the sample carries two different ALTs; "
                   "split records are flagged INFO/HET_ALT")
    return report


def _copy(out: pysam.VariantFile, rec: pysam.VariantRecord) -> pysam.VariantRecord:
    """Re-bind a record to the output header (which has the extra INFO lines)."""
    rec.translate(out.header)
    return rec


def _find(vcf: pysam.VariantFile, chrom: str, pos: int, ref: str):
    for r in vcf.fetch(chrom, pos - 1, pos):
        if r.pos == pos and r.ref == ref:
            return r
    return None

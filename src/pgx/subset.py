"""Stage 1b - restrict the input to the PGx regions before any heavy processing.

A whole-genome VCF has millions of records; the six target genes need a few
thousand. Extracting the padded gene regions first means normalisation, QC and
annotation never touch the rest of the genome, and memory stays bounded.

The padded regions (gene +/- `flank_bp` from config/genes.yaml) cover every
allele-definition position; tests/unit/test_subset.py enforces that invariant.
Indexed input is range-queried; unindexed input is streamed once.
"""
from __future__ import annotations

import tempfile
from pathlib import Path

import pysam
from pydantic import BaseModel


class SubsetReport(BaseModel):
    input_path: str
    output_path: str
    used_index: bool
    regions: int
    records_scanned: int | None      # None when the index was used (no full scan)
    records_kept: int


def _regions(gene_regions: dict) -> list[tuple[str, int, int]]:
    """0-based half-open (chrom, start, end) from gene_regions.json."""
    return [(r["chrom"], r["padded_start"] - 1, r["padded_end"]) for r in gene_regions["genes"].values()]


def subset_to_regions(input_vcf: str | Path, gene_regions: dict, out_vcf: str | Path,
                      sample: str | None = None) -> SubsetReport:
    regions = _regions(gene_regions)
    out_vcf = Path(out_vcf)
    src = pysam.VariantFile(str(input_vcf))
    if sample and len(src.header.samples) > 1:
        src.subset_samples([sample])
    order = {c: i for i, c in enumerate(src.header.contigs)}
    present: list[tuple[str, int, int]] = []
    for c, st, en in sorted((r for r in regions if r[0] in order), key=lambda r: (order[r[0]], r[1])):
        if present and present[-1][0] == c and st <= present[-1][2]:      # merge overlaps -> no duplicates
            present[-1] = (c, present[-1][1], max(present[-1][2], en))
        else:
            present.append((c, st, en))

    used_index, scanned, kept = True, None, 0
    with tempfile.TemporaryDirectory() as tmp:
        plain = Path(tmp) / "subset.vcf"
        with pysam.VariantFile(str(plain), "w", header=src.header) as dst:
            try:
                for chrom, start, end in present:
                    for rec in src.fetch(chrom, start, end):
                        dst.write(rec)
                        kept += 1
            except ValueError:                       # no .tbi/.csi: stream the file once
                used_index, scanned, kept = False, 0, 0
                src.close()
                src = pysam.VariantFile(str(input_vcf))
                if sample and len(src.header.samples) > 1:
                    src.subset_samples([sample])
                by_chrom: dict[str, list[tuple[int, int]]] = {}
                for c, s, e in present:
                    by_chrom.setdefault(c, []).append((s, e))
                for rec in src:
                    scanned += 1
                    if any(s < rec.stop and rec.start < e for s, e in by_chrom.get(rec.chrom, ())):
                        dst.write(rec)
                        kept += 1
        src.close()
        pysam.tabix_compress(str(plain), str(out_vcf), force=True)
        pysam.tabix_index(str(out_vcf), preset="vcf", force=True)
    return SubsetReport(input_path=str(input_vcf), output_path=str(out_vcf), used_index=used_index,
                        regions=len(present), records_scanned=scanned, records_kept=kept)

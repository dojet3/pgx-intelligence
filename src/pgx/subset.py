"""Stage 1b - restrict the input to the PGx regions before any heavy processing.

A whole-genome VCF has millions of records; the six target genes need a few
thousand. Extracting the padded gene regions first means normalisation, QC and
annotation never touch the rest of the genome, and memory stays bounded.

The padded regions (gene +/- `flank_bp` from config/genes.yaml) cover every
allele-definition position; tests/unit/test_runs_subset.py enforces that invariant.

Mode is chosen explicitly, once, before anything is written:
    indexed   bgzipped file with a .tbi/.csi index -> tabix range queries
    streamed  anything else -> one pass over the file, which must be sorted
The output is written to a temporary file and moved into place only on success,
so a failure can never leave a partial or appended subset behind.

Explicit errors (SubsetError) for inputs the pipeline does not support:
    contig names without the "chr" prefix (GRCh38 as used here is chr-prefixed)
    unsorted input in streamed mode
    an index that is requested but missing
"""
from __future__ import annotations

import os
import tempfile
from pathlib import Path
from typing import Literal

import pysam
from pydantic import BaseModel

Mode = Literal["auto", "indexed", "streamed"]


class SubsetError(ValueError):
    """Input cannot be subset safely; the message says how to fix it."""


class SubsetReport(BaseModel):
    input_path: str
    output_path: str
    mode: str                         # indexed | streamed
    regions: int
    records_scanned: int | None       # None in indexed mode (no full scan)
    records_kept: int


def _regions(gene_regions: dict) -> list[tuple[str, int, int]]:
    """0-based half-open (chrom, start, end) from gene_regions.json."""
    return [(r["chrom"], r["padded_start"] - 1, r["padded_end"]) for r in gene_regions["genes"].values()]


def _has_index(path: Path) -> bool:
    return any(Path(f"{path}{ext}").exists() for ext in (".tbi", ".csi"))


def _merged(regions: list[tuple[str, int, int]], order: dict[str, int]) -> list[tuple[str, int, int]]:
    out: list[tuple[str, int, int]] = []
    for c, st, en in sorted(regions, key=lambda r: (order.get(r[0], 10**6), r[0], r[1])):
        if out and out[-1][0] == c and st <= out[-1][2]:       # overlapping -> one region
            out[-1] = (c, out[-1][1], max(out[-1][2], en))
        else:
            out.append((c, st, en))
    return out


def _check_contig_naming(names: set[str], wanted: set[str]) -> None:
    plain = {c.removeprefix("chr") for c in wanted}
    if names and not names & wanted and names & plain:
        raise SubsetError("Contigs are named without the 'chr' prefix (e.g. '10' instead of 'chr10'). "
                          "This pipeline expects GRCh38 with chr-prefixed names; rename with "
                          "`bcftools annotate --rename-chrs`.")


def _open(path: Path, sample: str | None) -> pysam.VariantFile:
    vcf = pysam.VariantFile(str(path))
    if sample and len(vcf.header.samples) > 1:
        vcf.subset_samples([sample])
    return vcf


def subset_to_regions(input_vcf: str | Path, gene_regions: dict, out_vcf: str | Path,
                      sample: str | None = None, mode: Mode = "auto") -> SubsetReport:
    input_vcf, out_vcf = Path(input_vcf), Path(out_vcf)
    if mode == "auto":
        mode = "indexed" if _has_index(input_vcf) else "streamed"
    if mode == "indexed" and not _has_index(input_vcf):
        raise SubsetError(f"Indexed mode requested but {input_vcf.name} has no .tbi/.csi index")

    regions = _regions(gene_regions)
    wanted = {c for c, _, _ in regions}
    scanned: int | None = None
    kept = 0
    out_vcf.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out_vcf.parent) as tmp:
        plain = Path(tmp) / "subset.vcf"
        with _open(input_vcf, sample) as src:
            contigs = [str(c) for c in src.header.contigs]
            _check_contig_naming(set(contigs), wanted)
            order = {str(c): i for i, c in enumerate(contigs)}
            with pysam.VariantFile(str(plain), "w", header=src.header) as dst:
                if mode == "indexed":
                    for chrom, start, end in _merged([r for r in regions if r[0] in order], order):
                        for rec in src.fetch(chrom, start, end):
                            dst.write(rec)
                            kept += 1
                else:
                    scanned = 0
                    by_chrom: dict[str, list[tuple[int, int]]] = {}
                    for c, s, e in _merged(regions, order):
                        by_chrom.setdefault(c, []).append((s, e))
                    seen_order: dict[str, int] = {}
                    last: tuple[int, int] = (-1, -1)
                    for rec in src:
                        scanned += 1
                        if rec.chrom not in seen_order:
                            seen_order[rec.chrom] = len(seen_order)
                            _check_contig_naming(set(seen_order), wanted)
                        key = (seen_order[rec.chrom], rec.start)
                        if key < last:
                            raise SubsetError(f"Input is not sorted ({rec.chrom}:{rec.pos} appears after a "
                                              "later position). Sort it with `bcftools sort`.")
                        last = key
                        if any(s < rec.stop and rec.start < e for s, e in by_chrom.get(rec.chrom, ())):
                            dst.write(rec)
                            kept += 1
        staged = Path(tmp) / "subset.vcf.gz"
        pysam.tabix_compress(str(plain), str(staged), force=True)
        pysam.tabix_index(str(staged), preset="vcf", force=True)
        os.replace(f"{staged}.tbi", f"{out_vcf}.tbi")       # move into place only on success
        os.replace(staged, out_vcf)
    return SubsetReport(input_path=str(input_vcf), output_path=str(out_vcf), mode=mode,
                        regions=len(_merged(regions, {})), records_scanned=scanned, records_kept=kept)

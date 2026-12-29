#!/usr/bin/env python3
"""Build a small, region-masked GRCh38 FASTA for the optional native PharmCAT cross-check.

PharmCAT's preprocessor needs a *local* reference FASTA, normally a ~3 GB download.
Its bcftools steps only read sequence around PharmCAT's own positions, so this
script writes full-length chromosomes that carry the real GRCh38 sequence in a
window (default +/-100 kb) around every PharmCAT position and N elsewhere.
The result is bgzip-compressed and indexed (~10 MB) and is read remotely from the
same 1000 Genomes GRCh38 analysis set that the main pipeline uses.

EXPERIMENTAL convenience, not a validated replacement for GRCh38. It is meant only for
the optional native PharmCAT cross-check. Sequence identity with the source was spot-checked,
not exhaustively verified. Use the full reference whenever you have it, and never use this
file for anything else (alignment, variant calling, other regions).

    python3 scripts/build_masked_reference.py \
        tools/preprocessor/pharmcat_positions.vcf.bgz data/references/grch38_pgx_masked.fa.bgz
"""
from __future__ import annotations

import argparse
import gzip
from pathlib import Path

import pysam

DEFAULT_SOURCE = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/"
                  "GRCh38_full_analysis_set_plus_decoy_hla.fa")
LINE = 60
N_CHUNK = 10_000_000


def positions_by_chrom(vcf: Path) -> dict[str, list[int]]:
    out: dict[str, list[int]] = {}
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if not line.startswith("#"):
                chrom, pos = line.split("\t", 2)[:2]
                out.setdefault(chrom, []).append(int(pos))
    return out


def read_bed(bed: Path) -> dict[str, list[tuple[int, int]]]:
    """Target regions as whole intervals, 0-based half-open as BED defines them.

    Keeping only the endpoints leaves the interior of a long region masked: a 900 kb region padded
    by 100 kb yields two windows with 700 kb of N between them. A VCF fetched over a gene carries
    every variant in it, including ones far from any defining position, and normalization reads a
    masked base as a REF mismatch, so the whole interval has to be kept.
    """
    out: dict[str, list[tuple[int, int]]] = {}
    for n, line in enumerate(bed.read_text().splitlines(), 1):
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        fields = line.split("\t")
        if len(fields) < 3:
            raise SystemExit(f"{bed}:{n}: fewer than three columns")
        chrom, start, end = fields[0], int(fields[1]), int(fields[2])
        if start < 0 or end <= start:
            raise SystemExit(f"{bed}:{n}: empty or inverted interval {start}-{end}")
        out.setdefault(chrom, []).append((start, end))
    return out


def merged_windows(positions: list[int], pad: int, length: int,
                   regions: list[tuple[int, int]] | None = None) -> list[tuple[int, int]]:
    """Padded windows around each 1-based position, unioned with whole 0-based half-open regions.

    Both are reduced to 0-based half-open intervals before merging, so a region is kept entire
    however long it is, and a pad of zero still keeps the single base at each position.
    """
    spans = [(max(0, p - 1 - pad), min(length, p + pad)) for p in positions]
    spans += [(max(0, s), min(length, e)) for s, e in regions or []]
    merged: list[list[int]] = []
    for s, e in sorted(span for span in spans if span[0] < span[1]):
        if merged and s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return [(s, e) for s, e in merged]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("positions_vcf", type=Path)
    ap.add_argument("output", type=Path, help="output .fa.bgz (indexed with .fai/.gzi)")
    ap.add_argument("--source", default=DEFAULT_SOURCE, help="GRCh38 FASTA (local or URL with .fai)")
    ap.add_argument("--pad", type=int, default=100_000)
    ap.add_argument("--regions-bed", type=Path, default=None,
                    help="also keep whole regions from this BED (e.g. data/references/pgx_targets.bed)")
    args = ap.parse_args()

    source = pysam.FastaFile(args.source)
    wanted = positions_by_chrom(args.positions_vcf)
    regions = read_bed(args.regions_bed) if args.regions_bed else {}
    for chrom in regions:
        wanted.setdefault(chrom, [])
    tmp = args.output.with_suffix(args.output.suffix + ".part")
    with pysam.BGZFile(str(tmp), "wb") as out:
        for chrom in sorted(wanted, key=lambda c: (len(c), c)):
            length = source.get_reference_length(chrom)
            out.write(f">{chrom}\n".encode())
            pending = bytearray()

            def emit(chunk: bytes, pending: bytearray = pending) -> None:
                pending += chunk
                n = len(pending) // LINE * LINE
                if n:
                    out.write(b"".join(bytes(pending[i:i + LINE]) + b"\n" for i in range(0, n, LINE)))
                    del pending[:n]

            cursor = 0
            windows = merged_windows(wanted[chrom], args.pad, length, regions.get(chrom))
            for start, end in [*windows, (length, length)]:
                for i in range(cursor, start, N_CHUNK):
                    emit(b"N" * min(N_CHUNK, start - i))
                if end > start:
                    emit(source.fetch(chrom, start, end).upper().encode())
                cursor = end
            if pending:
                out.write(bytes(pending) + b"\n")
            print(f"{chrom}: {length:,} bp, {len(windows)} window(s)", flush=True)
    tmp.replace(args.output)
    pysam.faidx(str(args.output))
    print(f"-> {args.output}")


if __name__ == "__main__":
    main()

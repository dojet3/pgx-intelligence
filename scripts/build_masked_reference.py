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


def add_bed(wanted: dict[str, list[int]], bed: Path) -> None:
    """Also keep real sequence across whole target regions, not only near defining positions.

    A VCF fetched over a gene region carries every variant in it, including ones far from any
    defining position; normalization checks each REF against the reference, so a masked base there
    is a spurious mismatch. DPYD spans 918 kb, well beyond the +/-100 kb pad around its positions.
    """
    for line in bed.read_text().splitlines():
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        chrom, start, end = line.split("\t")[:3]
        wanted.setdefault(chrom, []).extend((int(start) + 1, int(end)))


def merged_windows(positions: list[int], pad: int, length: int) -> list[tuple[int, int]]:
    merged: list[list[int]] = []
    for s, e in sorted((max(0, p - pad), min(length, p + pad)) for p in positions):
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
    if args.regions_bed:
        add_bed(wanted, args.regions_bed)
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
            windows = merged_windows(wanted[chrom], args.pad, length)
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

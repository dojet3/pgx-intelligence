"""Callable regions from an alignment: turning a VCF's silence into evidence.

A variant-only VCF lists only positions that differ from the reference, so an absent
position is ambiguous: either it was assessed and matches the reference, or it was never
assessed at all. The pipeline refuses to guess between the two, which is why a gene with
too many uncalled defining positions is reported as NO_CALL rather than `*1/*1`.

This module answers the question from the alignment the VCF was called from. It reports
the regions where read depth clears a stated threshold, as a BED that `pgx analyze -b`
consumes, plus a JSON sidecar recording the thresholds and the source file.

The thresholds are a policy, not a fact. They are recorded in the sidecar so a run that
used the BED can be reproduced and argued with; they are never inferred from the data.
Coverage is evidence of assessment, not of correctness: a well-covered position can still
be mis-genotyped, and this module says nothing about that.
"""
from __future__ import annotations

import bisect
import os
from collections.abc import Iterable, Iterator
from pathlib import Path
from typing import NamedTuple

import pysam
from pydantic import BaseModel, Field

Depth = tuple[str, int, int]            # (contig, 1-based position, depth)
Interval = tuple[str, int, int]         # (contig, 0-based start, end) - BED half-open


class CoverageError(Exception):
    """A precondition of reading depth was not met: bad input, not a bug."""


class DepthThresholds(BaseModel):
    """What this run counted as assessed. Recorded with every result."""
    min_depth: int = 10                 # reads covering the position
    min_mapq: int = 20                  # reads below this are not counted
    min_baseq: int = 20                 # bases below this are not counted


class GeneCoverage(NamedTuple):
    positions: int
    callable: int


class CallableReport(BaseModel):
    source: str = ""                    # file name only: the sidecar is portable
    thresholds: DepthThresholds
    regions_bp: int                     # bases requested
    callable_bp: int                    # bases that cleared min_depth
    mean_depth: float                   # over the requested bases, 0.0 when none were seen
    intervals: int
    genes: dict[str, dict] = Field(default_factory=dict)


class _Intervals:
    """Merges a stream of callable positions into half-open intervals.

    Only consecutive positions on the same contig extend an interval, so a gap in the
    stream (a position that was never reported) always closes one.
    """

    def __init__(self) -> None:
        self._out: list[Interval] = []
        self._chrom: str | None = None
        self._start = 0
        self._end = 0

    def add(self, chrom: str, pos: int) -> None:
        if chrom == self._chrom and pos == self._end + 1:
            self._end = pos
            return
        self.close()
        self._chrom, self._start, self._end = chrom, pos, pos

    def close(self) -> None:
        if self._chrom is not None:
            self._out.append((self._chrom, self._start - 1, self._end))
        self._chrom = None

    def finish(self) -> list[Interval]:
        self.close()
        return self._out


def callable_intervals(depths: Iterable[Depth], min_depth: int) -> list[Interval]:
    """BED intervals covering every position whose depth reaches `min_depth`."""
    builder = _Intervals()
    for chrom, pos, depth in depths:
        if depth >= min_depth:
            builder.add(chrom, pos)
    return builder.finish()


class _GeneIndex:
    """Which gene, if any, a position belongs to. Regions may not overlap within a gene."""

    def __init__(self, genes: dict[str, list[Interval]]):
        self._by_contig: dict[str, list[tuple[int, int, str]]] = {}
        for gene, regions in genes.items():
            for chrom, start, end in regions:
                self._by_contig.setdefault(chrom, []).append((start, end, gene))
        for spans in self._by_contig.values():
            spans.sort()
        self._starts = {c: [s for s, _, _ in spans] for c, spans in self._by_contig.items()}

    def of(self, chrom: str, pos: int) -> str | None:
        spans = self._by_contig.get(chrom)
        if not spans:
            return None
        i = bisect.bisect_right(self._starts[chrom], pos - 1) - 1
        if i < 0:
            return None
        start, end, gene = spans[i]
        return gene if start < pos <= end else None


def summarise(depths: Iterable[Depth], thresholds: DepthThresholds, regions_bp: int,
              source: str = "", genes: dict[str, list[Interval]] | None = None) -> CallableReport:
    """Consume a depth stream once and report intervals, totals and per-gene coverage."""
    builder = _Intervals()
    index = _GeneIndex(genes) if genes else None
    per_gene: dict[str, list[int]] = {g: [0, 0] for g in (genes or {})}
    total_depth = seen = callable_bp = 0
    for chrom, pos, depth in depths:
        seen += 1
        total_depth += depth
        is_callable = depth >= thresholds.min_depth
        if is_callable:
            callable_bp += 1
            builder.add(chrom, pos)
        if index is not None:
            gene = index.of(chrom, pos)
            if gene is not None:
                per_gene[gene][0] += 1
                per_gene[gene][1] += int(is_callable)
    intervals = builder.finish()
    return CallableReport(
        source=source, thresholds=thresholds, regions_bp=regions_bp, callable_bp=callable_bp,
        mean_depth=round(total_depth / seen, 2) if seen else 0.0, intervals=len(intervals),
        genes={g: {"positions": n, "callable": c, "fraction": round(c / n, 4) if n else 0.0}
               for g, (n, c) in sorted(per_gene.items())})


def write_bed(intervals: Iterable[Interval], path) -> int:
    """Write BED records and return how many were written."""
    n = 0
    with open(path, "w") as fh:
        for chrom, start, end in intervals:
            fh.write(f"{chrom}\t{start}\t{end}\n")
            n += 1
    return n


def read_bed(path) -> Iterator[Interval]:
    """Read a BED file, ignoring track/comment lines."""
    with open(path) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            chrom, start, end = line.split("\t")[:3]
            yield chrom, int(start), int(end)


def _keep(thresholds: DepthThresholds):
    """pysam read filter: the defaults of `read_callback="all"`, plus a mapping-quality floor."""
    def keep(read) -> bool:
        return not (read.is_unmapped or read.is_secondary or read.is_qcfail or read.is_duplicate) \
            and read.mapping_quality >= thresholds.min_mapq
    return keep


def depth_profile(alignment: str | Path, regions: Iterable[Interval], thresholds: DepthThresholds,
                  reference: Path | None = None, index: Path | None = None) -> Iterator[Depth]:
    """Per-base depth over `regions`, including positions with no reads (depth 0).

    `regions` are half-open and 0-based, as in BED; positions are emitted 1-based, as in VCF.
    Every problem with the inputs is raised as CoverageError rather than a pysam error.
    """
    source = str(alignment)
    remote = "://" in source
    if remote and source.endswith(".cram") and reference is None:
        raise CoverageError("a remote CRAM cannot be decoded without a local reference: "
                            "pass --reference <GRCh38 FASTA>")
    # htslib otherwise resolves missing CRAM reference sequences through the EBI registry, which
    # hangs instead of failing when the network does not allow it.
    os.environ.setdefault("REF_PATH", "")
    try:
        handle = pysam.AlignmentFile(source, reference_filename=str(reference) if reference else None,
                                     index_filename=str(index) if index else None)
    except (OSError, ValueError) as e:
        raise CoverageError(f"cannot open {Path(source).name}: {e}") from e
    with handle:
        known = set(handle.references)
        wanted = list(regions)
        unknown = sorted({c for c, _, _ in wanted if c not in known})
        if unknown:
            raise CoverageError(f"{Path(source).name} has no contig(s) named {', '.join(unknown)}; "
                                f"it uses names like {', '.join(sorted(known)[:3])}. "
                                "A GRCh38 alignment with 'chr'-prefixed names is required.")
        keep = _keep(thresholds)
        for chrom, start, end in wanted:
            try:
                counts = handle.count_coverage(chrom, start, end, quality_threshold=thresholds.min_baseq,
                                               read_callback=keep)
            except (OSError, ValueError) as e:
                raise CoverageError(f"cannot read {chrom}:{start + 1}-{end}: {e}") from e
            for offset in range(end - start):
                yield chrom, start + offset + 1, sum(int(base[offset]) for base in counts)

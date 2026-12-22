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
from contextlib import contextmanager
from pathlib import Path
from typing import NamedTuple
from urllib.parse import urlsplit

import pysam
from pydantic import BaseModel, Field

from .ingestion import CHR1_LENGTH_TO_BUILD

Depth = tuple[str, int, int]            # (contig, 1-based position, depth)
Interval = tuple[str, int, int]         # (contig, 0-based start, end) - BED half-open


class CoverageError(Exception):
    """A precondition of reading depth was not met: bad input, not a bug."""


class DepthThresholds(BaseModel):
    """What this run counted as assessed. Recorded with every result."""
    min_depth: int = 10                 # reads covering the position
    min_mapq: int = 20                  # reads below this are not counted
    min_baseq: int = 20                 # bases below this are not counted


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
    """Which gene, if any, a position belongs to.

    Gene regions may overlap or nest - CYP2C19 and CYP2C9 are 12 kb apart on chr10, and a region
    defined by its defining positions can reach into a neighbour. Overlapping spans are swept into
    disjoint segments, so a nested span never hides the one containing it; where two genes do
    cover a position, the first by sorted order owns it, deterministically.
    """

    def __init__(self, genes: dict[str, list[Interval]]):
        owned: dict[str, list[tuple[str, int, int]]] = {}                  # contig -> (gene, start, end)
        for gene, regions in genes.items():
            for chrom, start, end in regions:
                if end > start:
                    owned.setdefault(chrom, []).append((gene, start, end))
        self._segments: dict[str, list[tuple[int, int, str]]] = {}
        for chrom, items in owned.items():
            ordered = sorted(items, key=lambda x: (x[1], x[2], x[0]))
            edges = sorted({e for _, start, end in ordered for e in (start, end)})
            segments = []
            for a, b in zip(edges, edges[1:], strict=False):
                owner = next((g for g, start, end in ordered if start <= a and b <= end), None)
                if owner is not None:
                    segments.append((a, b, owner))
            self._segments[chrom] = segments
        self._starts = {c: [a for a, _, _ in seg] for c, seg in self._segments.items()}

    def of(self, chrom: str, pos: int) -> str | None:
        segments = self._segments.get(chrom)
        if not segments:
            return None
        i = bisect.bisect_right(self._starts[chrom], pos - 1) - 1
        if i < 0:
            return None
        start, end, gene = segments[i]
        return gene if start < pos <= end else None


def merge_regions(regions: Iterable[Interval]) -> list[Interval]:
    """Sort and merge overlapping or touching regions, so no base is assessed twice."""
    out: list[Interval] = []
    for chrom, start, end in sorted(regions):
        if out and out[-1][0] == chrom and start <= out[-1][2]:
            out[-1] = (chrom, out[-1][1], max(out[-1][2], end))
        else:
            out.append((chrom, start, end))
    return out


class CallableSummary(NamedTuple):
    """One pass over the depth stream yields both outputs: the alignment is read only once,
    which matters when it is a multi-gigabyte remote CRAM."""
    report: CallableReport
    intervals: list[Interval]


def summarise(depths: Iterable[Depth], thresholds: DepthThresholds, regions_bp: int,
              source: str = "", genes: dict[str, list[Interval]] | None = None) -> CallableSummary:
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
    report = CallableReport(
        source=source, thresholds=thresholds, regions_bp=regions_bp, callable_bp=callable_bp,
        mean_depth=round(total_depth / seen, 2) if seen else 0.0, intervals=len(intervals),
        genes={g: {"positions": n, "callable": c, "fraction": round(c / n, 4) if n else 0.0}
               for g, (n, c) in sorted(per_gene.items())})
    return CallableSummary(report, intervals)


def write_bed(intervals: Iterable[Interval], path: str | Path) -> int:
    """Write BED records and return how many were written."""
    n = 0
    with open(path, "w") as fh:
        for chrom, start, end in intervals:
            fh.write(f"{chrom}\t{start}\t{end}\n")
            n += 1
    return n


def _keep(thresholds: DepthThresholds):
    """pysam read filter: the defaults of `read_callback="all"`, plus a mapping-quality floor."""
    def keep(read) -> bool:
        return not (read.is_unmapped or read.is_secondary or read.is_qcfail or read.is_duplicate) \
            and read.mapping_quality >= thresholds.min_mapq
    return keep


def _is_cram(source: str) -> bool:
    """True for a CRAM, ignoring case and any URL query string."""
    return urlsplit(source).path.lower().endswith(".cram")


@contextmanager
def _no_remote_reference_registry():
    """Stop htslib resolving CRAM reference sequences through the EBI registry.

    Left to itself it reaches out over the network, which hangs rather than fails where that is
    not allowed. An explicit --reference is required for CRAM, so the registry is never wanted;
    a value the caller had set is restored afterwards, because this is process-global state.
    """
    previous = os.environ.get("REF_PATH")
    os.environ["REF_PATH"] = ""
    try:
        yield
    finally:
        if previous is None:
            os.environ.pop("REF_PATH", None)
        else:
            os.environ["REF_PATH"] = previous


def _check_build(handle, name: str) -> None:
    """Reject an alignment that is not GRCh38, by chr1's length.

    Names alone are not enough: a chr-prefixed GRCh37 alignment would pass every other check and
    produce a BED of GRCh37 coordinates, which `analyze -b` would then read as evidence of a
    reference genotype at the wrong positions - the exact failure this project exists to avoid.
    """
    lengths = dict(zip(handle.references, handle.lengths, strict=True))
    chr1 = lengths.get("chr1") or lengths.get("1")
    build = CHR1_LENGTH_TO_BUILD.get(chr1) if chr1 else None
    if chr1 is None:
        raise CoverageError(f"{name} has no chr1, so its genome build cannot be confirmed; "
                            "a GRCh38 alignment is required")
    if build != "GRCh38":
        raise CoverageError(f"{name} is {build or f'an unknown build (chr1 = {chr1:,} bp)'}, "
                            "not GRCh38; its coordinates would not match the gene regions")


def depth_profile(alignment: str | Path, regions: Iterable[Interval], thresholds: DepthThresholds,
                  reference: Path | None = None, index: Path | None = None) -> Iterator[Depth]:
    """Per-base depth over `regions`, including positions with no reads (depth 0).

    `regions` are half-open and 0-based, as in BED; positions are emitted 1-based, as in VCF.
    Every problem with the inputs is raised as CoverageError rather than a pysam error.

    What counts as depth, measured rather than assumed: a base is counted when its read clears
    `min_mapq` and the base itself clears `min_baseq` (both inclusive), and the read is not
    unmapped, secondary, duplicate or QC-fail. Supplementary alignments ARE counted, and the
    overlap of a read pair is counted twice, so depth here is base observations rather than
    independent fragments. Deleted and ref-skipped bases count as 0, so a homozygous deletion
    over a defining position stays uncallable - the conservative answer.
    """
    source = str(alignment)
    reference = Path(reference).expanduser() if reference else None      # a shell did not necessarily
    index = Path(index).expanduser() if index else None                  # expand a leading ~ for us
    if _is_cram(source) and reference is None:
        raise CoverageError("a CRAM cannot be decoded without a local reference: "
                            "pass --reference <GRCh38 FASTA>")
    with _no_remote_reference_registry():
        try:
            handle = pysam.AlignmentFile(source, reference_filename=str(reference) if reference else None,
                                         index_filename=str(index) if index else None)
        except (OSError, ValueError) as e:
            raise CoverageError(f"cannot open {Path(source).name}: {e}") from e
        yield from _depths(handle, list(regions), thresholds, Path(source).name)


def _depths(handle, wanted: list[Interval], thresholds: DepthThresholds, name: str) -> Iterator[Depth]:
    with handle:
        known = set(handle.references)
        unknown = sorted({c for c, _, _ in wanted if c not in known})
        if unknown:
            raise CoverageError(f"{name} has no contig(s) named {', '.join(unknown)}; "
                                f"it uses names like {', '.join(sorted(known)[:3])}. "
                                "A GRCh38 alignment with 'chr'-prefixed names is required.")
        _check_build(handle, name)
        keep = _keep(thresholds)
        for chrom, start, end in wanted:
            try:
                counts = handle.count_coverage(chrom, start, end, quality_threshold=thresholds.min_baseq,
                                               read_callback=keep)
            except (OSError, ValueError) as e:
                hint = (" - the alignment index was not found beside it; pass --index"
                        if "index" in str(e).lower() else "")
                raise CoverageError(f"cannot read {chrom}:{start + 1}-{end} of {name}: {e}{hint}") from e
            for offset in range(end - start):
                yield chrom, start + offset + 1, sum(int(base[offset]) for base in counts)

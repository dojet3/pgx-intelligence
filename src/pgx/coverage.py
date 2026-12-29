"""Callable regions from an alignment: turning a VCF's silence into evidence.

A variant-only VCF lists only positions that differ from the reference, so an absent
position is ambiguous: either it was assessed and matches the reference, or it was never
assessed at all. The pipeline refuses to guess between the two, which is why a gene with
too many uncalled defining positions is reported as NO_CALL rather than `*1/*1`.

This module answers the question from the alignment the VCF was called from. It reports
the regions where read depth clears a stated threshold, as a BED that `pgx analyze -b`
consumes, plus a JSON sidecar recording the thresholds and the source file.

What coverage does and does not establish, since this is the crux:

- Depth says a position was *assessed*. It does not say the sample is homozygous reference
  there. A well-covered position can carry an alternate allele that the caller missed, or that
  a filter removed before the VCF was written.
- So INFERRED_REF derived this way is an inference under an assumption, weaker than an explicit
  passing 0/0 genotype and weaker than a gVCF reference block, both of which carry the caller's
  own evidence for that position.
- The assumption is that the alignment and the VCF are the same sample and come from a
  compatible calling workflow. Nothing here can check that; a BED from the wrong sample would
  manufacture confidence. The genome build is checked, which is not the same thing.
- The thresholds are a policy, not a fact. They are recorded in the sidecar so a run can be
  reproduced and argued with; they are never inferred from the data.
"""
from __future__ import annotations

import bisect
import os
import time
from collections.abc import Iterable, Iterator
from contextlib import contextmanager, suppress
from pathlib import Path, PurePath, PurePosixPath
from typing import NamedTuple
from urllib.parse import urlsplit

import pysam
from pydantic import BaseModel, Field

from .ingestion import CHR1_LENGTH_TO_BUILD

REMOTE_ATTEMPTS = 4                 # a remote read that returns nothing is retried this many times
OPEN_ATTEMPTS = 3
REMOTE_SCHEMES = ("http://", "https://", "ftp://", "s3://", "gs://")


def _is_remote(source: str) -> bool:
    return source.lower().startswith(REMOTE_SCHEMES)

BACKOFF = (5, 20, 60)               # htslib gives up on an open after three tries of its own
Depth = tuple[str, int, int]            # (contig, 1-based position, depth)
Interval = tuple[str, int, int]         # (contig, 0-based start, end) - BED half-open


class CoverageError(Exception):
    """A precondition of reading depth was not met: bad input, not a bug."""


class DepthThresholds(BaseModel):
    """What this run counted as assessed. Recorded with every result.

    `min_depth` is at least 1: at 0 every position would be "callable", including ones no read
    covers, and the pipeline would then infer a reference genotype from nothing at all.
    """
    min_depth: int = Field(10, ge=1)    # reads covering the position
    min_mapq: int = Field(20, ge=0)     # reads below this are not counted
    min_baseq: int = Field(20, ge=0)    # bases below this are not counted


class CallableReport(BaseModel):
    source: str = ""                    # file name only: the sidecar is portable
    thresholds: DepthThresholds
    regions_bp: int                     # bases requested
    callable_bp: int                    # bases that cleared min_depth
    mean_depth: float                   # over the requested bases, 0.0 when none were seen
    intervals: int
    genes: dict[str, dict] = Field(default_factory=dict)
    regions_without_a_single_read: list[str] = Field(default_factory=list)   # "chr13:48,035,514-48,056,196"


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
    """BED intervals covering every position whose depth reaches `min_depth` (at least 1)."""
    if min_depth < 1:
        raise CoverageError(f"min_depth must be at least 1, not {min_depth}: "
                            "at 0 a position no read covers would count as assessed")
    builder = _Intervals()
    for chrom, pos, depth in depths:
        if depth >= min_depth:
            builder.add(chrom, pos)
    return builder.finish()


class _GeneIndex:
    """Which genes cover a position - all of them, not one.

    Global coverage counts a position once; per-gene coverage counts it for every gene whose
    region contains it, so a gene nested inside another is not hidden by it. Regions belonging to
    the same gene are merged first, so a gene never counts one of its own positions twice.
    Overlapping spans are swept into disjoint segments, each carrying the genes that cover it.
    """

    def __init__(self, genes: dict[str, list[Interval]]):
        owned: dict[str, list[tuple[str, int, int]]] = {}              # contig -> (gene, start, end)
        for gene, regions in genes.items():
            for chrom, start, end in merge_regions(r for r in regions if r[2] > r[1]):
                owned.setdefault(chrom, []).append((gene, start, end))
        self._segments: dict[str, list[tuple[int, int, tuple[str, ...]]]] = {}
        for chrom, items in owned.items():
            edges = sorted({e for _, start, end in items for e in (start, end)})
            segments = []
            for a, b in zip(edges, edges[1:], strict=False):
                covering = tuple(sorted(g for g, start, end in items if start <= a and b <= end))
                if covering:
                    segments.append((a, b, covering))
            self._segments[chrom] = segments
        self._starts = {c: [a for a, _, _ in seg] for c, seg in self._segments.items()}

    def at(self, chrom: str, pos: int) -> tuple[str, ...]:
        """Every gene covering this 1-based position."""
        segments = self._segments.get(chrom)
        if not segments:
            return ()
        i = bisect.bisect_right(self._starts[chrom], pos - 1) - 1
        if i < 0:
            return ()
        start, end, genes = segments[i]
        return genes if start < pos <= end else ()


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
    if thresholds.min_depth < 1:
        raise CoverageError(f"min_depth must be at least 1, not {thresholds.min_depth}")
    builder = _Intervals()
    index = _GeneIndex(genes) if genes else None
    runs: list[list] = []                       # one per contiguous stretch, i.e. per region read
    per_gene: dict[str, list[int]] = {g: [0, 0] for g in (genes or {})}
    total_depth = seen = callable_bp = 0
    for chrom, pos, depth in depths:
        seen += 1
        total_depth += depth
        if runs and runs[-1][0] == chrom and pos == runs[-1][2] + 1:
            runs[-1][2], runs[-1][3] = pos, runs[-1][3] or bool(depth)
        else:
            runs.append([chrom, pos, pos, bool(depth)])
        is_callable = depth >= thresholds.min_depth
        if is_callable:
            callable_bp += 1
            builder.add(chrom, pos)
        if index is not None:
            for gene in index.at(chrom, pos):
                per_gene[gene][0] += 1
                per_gene[gene][1] += int(is_callable)
    intervals = builder.finish()
    report = CallableReport(
        source=source, thresholds=thresholds, regions_bp=regions_bp, callable_bp=callable_bp,
        mean_depth=round(total_depth / seen, 2) if seen else 0.0, intervals=len(intervals),
        genes={g: {"positions": n, "callable": c, "fraction": round(c / n, 4) if n else 0.0}
               for g, (n, c) in sorted(per_gene.items())})
    report.regions_without_a_single_read = [f"{c}:{s:,}-{e:,}" for c, s, e, any_read in runs if not any_read]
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


def source_name(source: str) -> str:
    """A provenance label safe to put in a shareable artifact or an error message.

    A remote alignment is often reached through a signed URL whose query string carries a
    temporary credential, and `Path(url).name` keeps it. Only the final path component survives
    here: no host, no query, no fragment, no userinfo. The URL actually used is untouched.
    """
    split = urlsplit(source)
    if split.scheme in ("http", "https", "ftp", "ftps", "s3", "gs"):
        return PurePosixPath(split.path).name or "alignment"
    return PurePath(source).name or PurePosixPath(source).name or "alignment"


def redact(text: str, source: str) -> str:
    """Strip a credential-bearing URL out of a message written by someone else.

    htslib and pysam put the URL they were given into their errors, query string and all, so an
    error repeated verbatim can leak a signed URL into a log or a report.
    """
    if "://" not in source:
        return text
    split = urlsplit(source)
    safe = source_name(source)
    for secret in (source, split.query, f"{split.username}:{split.password}"):
        if secret and secret not in ("", "None:None"):
            text = text.replace(secret, safe if secret == source else "<redacted>")
    return text


def validate_regions(regions: Iterable[Interval]) -> list[Interval]:
    """Reject malformed intervals before merging can hide them. Raises CoverageError."""
    checked = []
    for chrom, start, end in regions:
        where = f"{chrom}:{start}-{end}"
        if start < 0:
            raise CoverageError(f"region {where} starts before the contig")
        if end <= start:
            raise CoverageError(f"region {where} is empty or inverted; BED is half-open, so end > start")
        checked.append((chrom, start, end))
    if not checked:
        raise CoverageError("no regions to assess")
    return checked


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

    Each region is read through its own handle. A remote server that closes the connection after
    a large transfer otherwise leaves the handle returning no reads at all, and every region after
    the first then looks uncovered rather than failing - a silent wrong answer.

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
    name = source_name(source)
    with _no_remote_reference_registry():
        wanted = validate_regions(regions)
        with _open(source, reference, index, name) as first:
            _check_regions(first, wanted, name)
        attempts = REMOTE_ATTEMPTS if "://" in source else 1
        for region in wanted:
            yield from _read_region(source, reference, index, name, region, thresholds, attempts)


def _read_region(source: str, reference: Path | None, index: Path | None, name: str,
                 region: Interval, thresholds: DepthThresholds, attempts: int) -> list[Depth]:
    """Read one region, retrying while it comes back with no reads at all.

    A throttled or dropped HTTP response is indistinguishable from genuinely uncovered sequence:
    both are "no reads". Retrying costs a little on a truly empty region and saves a silently
    wrong answer on a flaky one. A region still empty after the last attempt is reported by
    `summarise` in `regions_without_a_single_read`, by region rather than by contig: two regions
    on one chromosome fail independently, and CYP2C19 and CYP2C9 are both on chr10.
    """
    values: list[Depth] = []
    for attempt in range(1, attempts + 1):
        with _open(source, reference, index, name) as handle:
            values = list(_depths(handle, [region], thresholds, name, source))
        if any(depth for _, _, depth in values) or attempt == attempts:
            break
        time.sleep(BACKOFF[min(attempt, len(BACKOFF)) - 1])
    return values


@contextmanager
def _open(source: str, reference: Path | None, index: Path | None, name: str):
    handle = None
    last: Exception | None = None
    # Opening a *remote* alignment fails transiently - the public hosts refuse a connection now and
    # then - so that open is retried here, where the failure happens. Nothing else is: a local file
    # that is missing or unreadable is deterministic, and a wrong genome build or an unknown contig
    # is raised while reading, by the caller's own loop. Retrying either would turn a clear error
    # into a minute of silence.
    attempts = OPEN_ATTEMPTS if _is_remote(source) else 1
    for attempt in range(1, attempts + 1):
        try:
            handle = pysam.AlignmentFile(
                source,
                reference_filename=str(reference) if reference else None,
                index_filename=str(index) if index else None,
            )
            break
        except (OSError, ValueError) as e:
            last = e
            if attempt < attempts:
                time.sleep(BACKOFF[min(attempt, len(BACKOFF)) - 1])
    if handle is None:
        tried = f" after {attempts} attempts" if attempts > 1 else ""
        raise CoverageError(redact(f"cannot open {name}{tried}: {last}", source)) from last
    try:
        yield handle
    finally:
        # htslib raises "Illegal seek" when closing an HTTP stream. Every byte we needed has
        # already been read, so a failure to close cleanly is not a failure of the measurement.
        with suppress(OSError):
            handle.close()


def _check_regions(handle, wanted: list[Interval], name: str) -> None:
    known = set(handle.references)
    unknown = sorted({c for c, _, _ in wanted if c not in known})
    if unknown:
        raise CoverageError(f"{name} has no contig(s) named {', '.join(unknown)}; "
                            f"it uses names like {', '.join(sorted(known)[:3])}. "
                            "A GRCh38 alignment with 'chr'-prefixed names is required.")
    _check_build(handle, name)
    lengths = dict(zip(handle.references, handle.lengths, strict=True))
    for chrom, start, end in wanted:
        if end > lengths[chrom]:
            raise CoverageError(f"region {chrom}:{start}-{end} runs past the end of {chrom} "
                                f"in {name} ({lengths[chrom]:,} bp)")


def _depths(handle, wanted: list[Interval], thresholds: DepthThresholds, name: str,
            source: str) -> Iterator[Depth]:
    keep = _keep(thresholds)
    for chrom, start, end in wanted:
        try:
            counts = handle.count_coverage(chrom, start, end, quality_threshold=thresholds.min_baseq,
                                           read_callback=keep)
        except (OSError, ValueError) as e:
            hint = (" - the alignment index was not found beside it; pass --index"
                    if "index" in str(e).lower() else "")
            raise CoverageError(redact(f"cannot read {chrom}:{start + 1}-{end} of {name}: {e}{hint}",
                                       source)) from e
        for offset in range(end - start):
            yield chrom, start + offset + 1, sum(int(base[offset]) for base in counts)

"""Callable regions derived from read depth (stage 0b, `pgx callable`)."""
import json
import os
from contextlib import contextmanager
from pathlib import Path

import pysam
import pytest
from pydantic import ValidationError
from typer.testing import CliRunner

import pgx.coverage as coverage_module
from pgx.cli import app
from pgx.coverage import (
    CoverageError,
    DepthThresholds,
    callable_intervals,
    depth_profile,
    redact,
    source_name,
    summarise,
    validate_regions,
)
from pgx.targets import CallableRegions


def test_runs_above_threshold_become_half_open_intervals():
    d = [("chr1", 10, 30), ("chr1", 11, 30), ("chr1", 12, 2), ("chr1", 13, 30)]
    assert callable_intervals(d, 10) == [("chr1", 9, 11), ("chr1", 12, 13)]


def test_intervals_do_not_span_contigs():
    d = [("chr1", 10, 30), ("chr2", 11, 30)]
    assert callable_intervals(d, 10) == [("chr1", 9, 10), ("chr2", 10, 11)]


def test_a_gap_in_positions_breaks_the_interval():
    # positions 10 and 20 both pass, but 11-19 were never reported: not one interval
    assert callable_intervals([("chr1", 10, 30), ("chr1", 20, 30)], 10) == [("chr1", 9, 10), ("chr1", 19, 20)]


def test_depth_exactly_at_the_threshold_is_callable():
    assert callable_intervals([("chr1", 10, 10)], 10) == [("chr1", 9, 10)]


def test_zero_coverage_region_yields_no_intervals_and_no_division_by_zero():
    r, intervals = summarise([("chr1", p, 0) for p in range(1, 101)], DepthThresholds(), regions_bp=100)
    assert r.intervals == 0 and r.callable_bp == 0 and r.mean_depth == 0.0 and intervals == []


def test_summary_counts_callable_bases_and_mean_depth():
    depths = [("chr1", p, 30) for p in range(1, 51)] + [("chr1", p, 0) for p in range(51, 101)]
    r, intervals = summarise(depths, DepthThresholds(), regions_bp=100, source="x.bam")
    assert (r.callable_bp, r.regions_bp, r.intervals, r.mean_depth, r.source) == (50, 100, 1, 15.0, "x.bam")
    assert r.thresholds.min_depth == 10 and intervals == [("chr1", 0, 50)]


def test_summary_breaks_coverage_down_per_gene():
    depths = [("chr1", p, 30) for p in range(1, 11)] + [("chr2", p, 1) for p in range(1, 11)]
    r, _ = summarise(depths, DepthThresholds(), regions_bp=20,
                  genes={"GOOD": [("chr1", 0, 10)], "BAD": [("chr2", 0, 10)]})
    assert r.genes["GOOD"] == {"positions": 10, "callable": 10, "fraction": 1.0}
    assert r.genes["BAD"] == {"positions": 10, "callable": 0, "fraction": 0.0}


def test_positions_outside_every_gene_are_not_attributed_to_one():
    r, _ = summarise([("chr1", p, 30) for p in range(1, 21)], DepthThresholds(), regions_bp=20,
                  genes={"G": [("chr1", 0, 10)]})
    assert r.genes["G"]["positions"] == 10 and r.callable_bp == 20


# ---- reading depth from an alignment -------------------------------------------------


GRCH38_CHR1 = 248_956_422          # the build check reads chr1's length, so fixtures declare the real one


def _bam(path, contig="chr1", reads=((100, 60, 30),), length=GRCH38_CHR1):
    """reads = (start, mapq, base_quality) each 10 bases long, all matching."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": length}]}
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for i, (start, mapq, bq) in enumerate(reads):
            a = pysam.AlignedSegment()
            a.query_name = f"r{i}"
            a.query_sequence = "A" * 10
            a.query_qualities = pysam.qualitystring_to_array(chr(33 + bq) * 10)
            a.reference_id = 0
            a.reference_start = start
            a.cigarstring = "10M"
            a.mapping_quality = mapq
            out.write(a)
    pysam.index(str(path))
    return path


GRCH38_CHR6 = 170_805_979


@pytest.fixture
def two_contig_bam(tmp_path):
    """chr1 carries reads, chr6 is declared in the header and holds none."""
    path = tmp_path / "two_contigs.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": GRCH38_CHR1}, {"SN": "chr6", "LN": GRCH38_CHR6}]}
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for i in range(12):
            a = pysam.AlignedSegment()
            a.query_name, a.query_sequence = f"r{i}", "A" * 10
            a.query_qualities = pysam.qualitystring_to_array(chr(33 + 30) * 10)
            a.reference_id, a.reference_start, a.cigarstring, a.mapping_quality = 0, 100, "10M", 60
            out.write(a)
    pysam.index(str(path))
    return path


@pytest.fixture
def tiny_bam(tmp_path):
    return _bam(tmp_path / "tiny.bam", reads=[(100, 60, 30), (100, 60, 30), (100, 5, 30), (100, 60, 2)])


def test_quality_thresholds_are_inclusive(tmp_path):
    at = _bam(tmp_path / "at.bam", reads=[(100, 20, 20)])
    below = _bam(tmp_path / "below.bam", reads=[(100, 19, 20), (100, 20, 19)])
    assert {p: n for _, p, n in depth_profile(at, [("chr1", 100, 110)], DepthThresholds())}[101] == 1
    assert {p: n for _, p, n in depth_profile(below, [("chr1", 100, 110)], DepthThresholds())}[101] == 0


def test_deleted_bases_count_as_zero(tmp_path):
    path = tmp_path / "del.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": GRCH38_CHR1}]}
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        a = pysam.AlignedSegment()
        a.query_name, a.query_sequence = "r", "A" * 10
        a.query_qualities = pysam.qualitystring_to_array(chr(33 + 30) * 10)
        a.reference_id, a.reference_start, a.cigarstring, a.mapping_quality = 0, 100, "5M5D5M", 60
        out.write(a)
    pysam.index(str(path))
    d = {p: n for _, p, n in depth_profile(path, [("chr1", 100, 120)], DepthThresholds())}
    assert d[101] == 1 and d[106] == 0 and d[111] == 1          # the deletion is not assessed


def test_a_non_grch38_alignment_is_rejected(tmp_path):
    h37 = _bam(tmp_path / "h37.bam", length=249_250_621)                      # chr-prefixed GRCh37
    with pytest.raises(CoverageError, match="GRCh37"):
        list(depth_profile(h37, [("chr1", 100, 110)], DepthThresholds()))


def test_an_unrecognised_chr1_length_is_rejected(tmp_path):
    odd = _bam(tmp_path / "odd.bam", length=123_456)
    with pytest.raises(CoverageError, match="unknown build"):
        list(depth_profile(odd, [("chr1", 100, 110)], DepthThresholds()))


def test_a_cram_without_a_reference_fails_whether_local_or_remote(tmp_path):
    for source in ("https://example.invalid/x.cram?X-Amz-Signature=abc", str(tmp_path / "local.CRAM")):
        with pytest.raises(CoverageError, match="--reference"):
            list(depth_profile(source, [("chr1", 0, 10)], DepthThresholds()))


def test_the_reference_registry_guard_restores_the_environment(tiny_bam, monkeypatch):
    monkeypatch.setenv("REF_PATH", "/my/cache/%s")
    list(depth_profile(tiny_bam, [("chr1", 100, 101)], DepthThresholds()))
    assert os.environ["REF_PATH"] == "/my/cache/%s"


def test_a_nested_gene_is_counted_in_full_and_so_is_the_one_around_it():
    """Per-gene coverage answers "how much of this gene is callable", so a shared position counts
    for both genes; the global totals still count it once."""
    r, _ = summarise([("chr1", p, 30) for p in range(1, 101)], DepthThresholds(), regions_bp=100,
                     genes={"BIG": [("chr1", 0, 100)], "SMALL": [("chr1", 10, 20)]})
    assert r.genes["BIG"] == {"positions": 100, "callable": 100, "fraction": 1.0}
    assert r.genes["SMALL"] == {"positions": 10, "callable": 10, "fraction": 1.0}
    assert r.callable_bp == 100                                   # global counts each base once


def test_partly_overlapping_genes_each_count_the_shared_bases():
    depths = [("chr1", p, 30) for p in range(1, 16)] + [("chr1", p, 0) for p in range(16, 21)]
    r, _ = summarise(depths, DepthThresholds(), regions_bp=20,
                     genes={"LEFT": [("chr1", 0, 12)], "RIGHT": [("chr1", 8, 20)]})
    assert r.genes["LEFT"] == {"positions": 12, "callable": 12, "fraction": 1.0}
    assert r.genes["RIGHT"] == {"positions": 12, "callable": 7, "fraction": 0.5833}
    assert r.callable_bp == 15


def test_an_uncovered_shared_region_lowers_both_genes():
    depths = [("chr1", p, 0) for p in range(1, 11)] + [("chr1", p, 30) for p in range(11, 21)]
    r, _ = summarise(depths, DepthThresholds(), regions_bp=20,
                     genes={"A": [("chr1", 0, 20)], "B": [("chr1", 0, 20)]})
    assert r.genes["A"] == r.genes["B"] == {"positions": 20, "callable": 10, "fraction": 0.5}


def test_a_gene_never_counts_its_own_position_twice():
    r, _ = summarise([("chr1", p, 30) for p in range(1, 21)], DepthThresholds(), regions_bp=20,
                     genes={"G": [("chr1", 0, 15), ("chr1", 10, 20)]})      # its own regions overlap
    assert r.genes["G"] == {"positions": 20, "callable": 20, "fraction": 1.0}


# ---- thresholds that would make nothing mean something ------------------------------
@pytest.mark.parametrize("field,value", [("min_depth", 0), ("min_depth", -1),
                                         ("min_mapq", -1), ("min_baseq", -5)])
def test_invalid_thresholds_are_rejected_by_the_model(field, value):
    with pytest.raises(ValidationError):
        DepthThresholds(**{field: value})


def test_zero_coverage_is_never_callable_even_when_asked_directly():
    zeros = [("chr1", p, 0) for p in range(1, 11)]
    with pytest.raises(CoverageError, match="at least 1"):
        callable_intervals(zeros, 0)
    with pytest.raises(CoverageError, match="at least 1"):
        summarise(zeros, DepthThresholds.model_construct(min_depth=0, min_mapq=0, min_baseq=0),
                  regions_bp=10)
    assert callable_intervals(zeros, 1) == []


@pytest.mark.parametrize("flag,value", [("--min-depth", "0"), ("--min-depth", "-3"),
                                        ("--min-mapq", "-1"), ("--min-baseq", "-1")])
def test_the_cli_rejects_invalid_thresholds(tmp_path, tiny_bam, flag, value):
    r = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(tmp_path / "c.bed"),
                                 "--regions", str(_regions(tmp_path)), flag, value],
                           catch_exceptions=False)
    assert r.exit_code == 1 and "invalid threshold" in r.output


# ---- provenance labels must not carry credentials -----------------------------------
@pytest.mark.parametrize("source,expected", [
    ("https://host.invalid/path/sample.cram?token=DEMO_ONLY&sig=DEMO", "sample.cram"),
    ("https://user:DEMO_ONLY@host.invalid/sample.cram#frag", "sample.cram"),
    ("https://host.invalid/public/NA12878.final.cram", "NA12878.final.cram"),
    ("s3://bucket/key/sample.bam?X-Amz-Signature=DEMO_ONLY", "sample.bam"),
    ("/home/someone/private/sample.bam", "sample.bam"),
    ("sample.bam", "sample.bam"),
])
def test_source_name_keeps_only_the_file_name(source, expected):
    assert source_name(source) == expected
    assert "DEMO_ONLY" not in source_name(source)


def test_an_opening_failure_does_not_echo_the_credential(monkeypatch):
    """htslib puts the URL it was given into its own error, query string and all."""
    url = "https://host.invalid/sample.cram?token=DEMO_ONLY"

    def boom(*a, **k):
        raise OSError(f"failed to open {url}: connection refused")
    monkeypatch.setattr(pysam, "AlignmentFile", boom)
    # A remote open is retried with backoff; this test is about the message, not the waiting.
    monkeypatch.setattr(coverage_module.time, "sleep", lambda _s: None)
    with pytest.raises(CoverageError) as e:
        list(depth_profile(url, [("chr1", 0, 10)], DepthThresholds(), reference=Path("/nope.fa")))
    assert "DEMO_ONLY" not in str(e.value) and "sample.cram" in str(e.value)


def test_redact_removes_credentials_from_someone_elses_message():
    url = "https://user:DEMO_ONLY@host.invalid/x.cram?sig=DEMO_ONLY"
    assert "DEMO_ONLY" not in redact(f"htslib: cannot read {url} (sig=DEMO_ONLY)", url)
    assert redact("a local message", "/data/x.bam") == "a local message"


def test_the_sidecar_of_a_remote_alignment_carries_no_credential(tmp_path, tiny_bam, monkeypatch):
    import pgx.coverage as cov
    url = "https://host.invalid/sample.bam?token=DEMO_ONLY"
    real = cov.depth_profile
    monkeypatch.setattr(cov, "depth_profile", lambda src, *a, **k: real(tiny_bam, *a, **k))
    out = tmp_path / "c.bed"
    r = CliRunner().invoke(app, ["callable", "-i", url, "-o", str(out),
                                 "--regions", str(_regions(tmp_path))], catch_exceptions=False)
    assert r.exit_code == 0, r.output
    text = (tmp_path / "c.json").read_text() + r.output
    assert "DEMO_ONLY" not in text and '"source": "sample.bam"' in (tmp_path / "c.json").read_text()


# ---- outputs must never destroy inputs ----------------------------------------------
def test_an_output_that_would_overwrite_an_input_is_refused(tmp_path, tiny_bam):
    regions_bed = _regions(tmp_path)
    before = tiny_bam.read_bytes()
    for target in (tiny_bam, regions_bed):
        r = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(target),
                                     "--regions", str(regions_bed)], catch_exceptions=False)
        assert r.exit_code == 1 and ("overwrite" in r.output or "must end in .bed" in r.output)
    assert tiny_bam.read_bytes() == before                       # the inputs are untouched
    assert regions_bed.read_text() == "chr1\t95\t115\tTESTGENE\n"


def test_the_same_file_under_another_name_is_still_an_input(tmp_path, tiny_bam):
    regions_bed = _regions(tmp_path)
    link = tmp_path / "alias.bed"
    link.symlink_to(regions_bed)
    r = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(link),
                                 "--regions", str(regions_bed)], catch_exceptions=False)
    assert r.exit_code == 1 and "overwrite" in r.output


def test_the_sidecar_may_not_overwrite_an_input_either(tmp_path, tiny_bam):
    (tmp_path / "callable.json").write_text("{}")
    r = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(tmp_path / "callable.bed"),
                                 "--regions", str(tmp_path / "callable.json")], catch_exceptions=False)
    assert r.exit_code == 1 and "overwrite" in r.output


def test_the_output_must_be_named_bed(tmp_path, tiny_bam):
    r = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(tmp_path / "c.txt"),
                                 "--regions", str(_regions(tmp_path))], catch_exceptions=False)
    assert r.exit_code == 1 and "must end in .bed" in r.output


# ---- malformed regions ---------------------------------------------------------------
@pytest.mark.parametrize("region,message", [
    (("chr1", -5, 100), "before the contig"),
    (("chr1", 200, 100), "empty or inverted"),
    (("chr1", 100, 100), "empty or inverted"),
])
def test_malformed_regions_are_rejected_before_merging(region, message):
    with pytest.raises(CoverageError, match=message):
        validate_regions([("chr1", 0, 10), region])


def test_a_region_past_the_end_of_its_contig_is_rejected(tiny_bam):
    with pytest.raises(CoverageError, match="runs past the end"):
        list(depth_profile(tiny_bam, [("chr1", 0, 248_956_423)], DepthThresholds()))


def test_depth_counts_only_reads_above_mapq_and_baseq(tiny_bam):
    d = {p: n for _, p, n in depth_profile(tiny_bam, [("chr1", 100, 110)], DepthThresholds())}
    assert d[101] == 2                      # the MAPQ-5 read and the base-quality-2 read are excluded
    d_open = {p: n for _, p, n in depth_profile(tiny_bam, [("chr1", 100, 110)],
                                                DepthThresholds(min_mapq=0, min_baseq=0))}
    assert d_open[101] == 4


def test_every_requested_position_is_reported_including_uncovered_ones(tiny_bam):
    out = list(depth_profile(tiny_bam, [("chr1", 0, 20)], DepthThresholds()))
    assert len(out) == 20 and out[0] == ("chr1", 1, 0)


def test_remote_cram_without_reference_fails_fast():
    with pytest.raises(CoverageError, match="--reference"):
        list(depth_profile("https://example.invalid/x.cram", [("chr1", 0, 10)], DepthThresholds()))


def test_contigs_without_chr_prefix_are_rejected(tmp_path):
    plain = _bam(tmp_path / "plain.bam", contig="1")
    with pytest.raises(CoverageError, match="chr1"):
        list(depth_profile(plain, [("chr1", 0, 10)], DepthThresholds()))


def test_a_missing_alignment_file_is_a_coverage_error(tmp_path):
    with pytest.raises(CoverageError):
        list(depth_profile(tmp_path / "nope.bam", [("chr1", 0, 10)], DepthThresholds()))


# ---- the `pgx callable` command ------------------------------------------------------


def _regions(tmp_path):
    p = tmp_path / "regions.bed"
    p.write_text("chr1\t95\t115\tTESTGENE\n")
    return p


def test_cli_writes_bed_and_sidecar_without_absolute_paths(tmp_path, tiny_bam):
    out = tmp_path / "callable.bed"
    r = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(out),
                                 "--regions", str(_regions(tmp_path))])
    assert r.exit_code == 0, r.output
    sidecar = (tmp_path / "callable.json").read_text()
    assert out.exists() and json.loads(sidecar)["source"] == tiny_bam.name
    assert str(tmp_path) not in sidecar and str(tmp_path) not in out.read_text()


def test_cli_bed_covers_the_covered_bases_only(tmp_path, tiny_bam):
    out = tmp_path / "c.bed"
    CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(out),
                             "--regions", str(_regions(tmp_path)), "--min-depth", "2"])
    assert out.read_text() == "chr1\t100\t110\n"                 # the two MAPQ-60 reads
    s = json.loads((tmp_path / "c.json").read_text())
    assert s["callable_bp"] == 10 and s["regions_bp"] == 20
    assert s["genes"]["TESTGENE"] == {"positions": 20, "callable": 10, "fraction": 0.5}
    assert s["thresholds"]["min_depth"] == 2


@pytest.mark.parametrize("bad_bed", ["chr1\t100\n", "chr1\tx\ty\n", "\n"])
def test_cli_reports_a_bad_regions_bed_as_a_message(tmp_path, tiny_bam, bad_bed):
    (tmp_path / "bad.bed").write_text(bad_bed)
    r = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(tmp_path / "c.bed"),
                                 "--regions", str(tmp_path / "bad.bed")], catch_exceptions=False)
    assert r.exit_code == 1 and "bad.bed" in r.output


def test_cli_reports_a_missing_alignment_as_a_message(tmp_path):
    r = CliRunner().invoke(app, ["callable", "-i", str(tmp_path / "nope.bam"), "-o", str(tmp_path / "c.bed"),
                                 "--regions", str(_regions(tmp_path))], catch_exceptions=False)
    assert r.exit_code == 1 and "nope.bam" in r.output


def test_cli_refuses_an_output_name_its_own_summary_would_overwrite(tmp_path, tiny_bam):
    """A .json output would be replaced by its own sidecar; requiring .bed rules that out."""
    r = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(tmp_path / "c.json"),
                                 "--regions", str(_regions(tmp_path))], catch_exceptions=False)
    assert r.exit_code == 1 and "must end in .bed" in r.output


def test_cli_accepts_a_whitespace_separated_regions_bed(tmp_path, tiny_bam):
    (tmp_path / "sp.bed").write_text("chr1 95 115 TESTGENE\n")
    out = tmp_path / "c.bed"
    r = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(out),
                                 "--regions", str(tmp_path / "sp.bed"), "--min-depth", "2"],
                           catch_exceptions=False)
    assert r.exit_code == 0 and out.read_text() == "chr1\t100\t110\n"


def test_cli_counts_overlapping_input_regions_once(tmp_path, tiny_bam):
    (tmp_path / "ov.bed").write_text("chr1\t95\t115\tA\nchr1\t100\t120\tB\n")
    CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(tmp_path / "c.bed"),
                             "--regions", str(tmp_path / "ov.bed")], catch_exceptions=False)
    assert json.loads((tmp_path / "c.json").read_text())["regions_bp"] == 25      # 95-120, not 20 + 20


def test_the_bed_means_the_same_thing_to_its_consumer(tmp_path, tiny_bam):
    """The BED is only useful if targets.CallableRegions reads back exactly the assessed bases.

    Guards the 1-based/0-based contract across the module boundary: the two MAPQ-60 reads cover
    1-based 101..110, so CallableRegions must accept those and reject 100 and 111.
    """
    out = tmp_path / "c.bed"
    CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(out),
                             "--regions", str(_regions(tmp_path)), "--min-depth", "2"],
                       catch_exceptions=False)
    regions = CallableRegions(out, {"chr1"})
    assert [regions.contains("chr1", p) for p in (100, 101, 110, 111)] == [False, True, True, False]
    assert regions.contains_span("chr1", 100, 110) and not regions.contains_span("chr1", 100, 111)


def test_a_tilde_in_a_path_is_expanded(tmp_path, tiny_bam, monkeypatch):
    """A path from a config file or a CI env var has not been through a shell."""
    monkeypatch.setenv("HOME", str(tmp_path))
    (tmp_path / "idx.bai").write_bytes(Path(str(tiny_bam) + ".bai").read_bytes())
    d = dict((p, n) for _, p, n in depth_profile(tiny_bam, [("chr1", 100, 102)], DepthThresholds(),
                                                 index=Path("~/idx.bai")))
    assert d[101] == 2


def test_a_failure_to_close_a_remote_stream_does_not_fail_the_measurement(tiny_bam, monkeypatch):
    """htslib raises "Illegal seek" when closing an HTTP stream; the data is already read."""
    import pysam as _pysam
    real = _pysam.AlignmentFile

    class ClosesBadly:
        def __init__(self, *a, **k):
            self._inner = real(*a, **k)

        def __getattr__(self, name):
            return getattr(self._inner, name)

        def close(self):
            self._inner.close()
            raise OSError(29, "Closing failed: Illegal seek")

    monkeypatch.setattr(pysam, "AlignmentFile", ClosesBadly)
    out = list(depth_profile(tiny_bam, [("chr1", 100, 110)], DepthThresholds()))
    assert len(out) == 10 and out[1][2] == 2


def test_a_region_that_returns_no_reads_at_all_is_reported(tiny_bam, tmp_path):
    """A remote server that stops answering leaves regions looking uncovered rather than failing,
    so a region with not one read anywhere is recorded instead of passing unnoticed."""
    one = _bam(tmp_path / "two.bam", reads=[(100, 60, 30)])
    r, _ = summarise(depth_profile(one, [("chr1", 100, 110), ("chr1", 500, 510)],
                                   DepthThresholds()), DepthThresholds(), regions_bp=20)
    assert r.regions_without_a_single_read == ["chr1:501-510"]     # the second one, not the first
    r2, _ = summarise([("chr1", p, 30) for p in range(1, 11)] + [("chr6", p, 0) for p in range(1, 11)],
                      DepthThresholds(), regions_bp=20)
    assert r2.regions_without_a_single_read == ["chr6:1-10"]


def test_two_regions_on_one_chromosome_fail_independently():
    """CYP2C19 and CYP2C9 are both on chr10, so a per-contig flag would hide one behind the other."""
    read = [("chr10", p, 30) for p in range(94_762_537, 94_762_547)]
    unread = [("chr10", p, 0) for p in range(94_938_545, 94_938_555)]
    r, _ = summarise(read + unread, DepthThresholds(), regions_bp=20)
    assert r.regions_without_a_single_read == ["chr10:94,938,545-94,938,554"]


def test_a_region_that_comes_back_empty_is_retried(tiny_bam, monkeypatch):
    """A throttled HTTP response and genuinely uncovered sequence both look like "no reads"."""
    import pgx.coverage as cov
    calls = {"n": 0}
    real = cov._depths

    def flaky(handle, wanted, thresholds, name, source):
        calls["n"] += 1
        values = list(real(handle, wanted, thresholds, name, source))
        return iter(values if calls["n"] > 2 else [(c, p, 0) for c, p, _ in values])

    monkeypatch.setattr(cov, "_depths", flaky)
    monkeypatch.setattr(cov, "REMOTE_ATTEMPTS", 3)
    monkeypatch.setattr(cov.time, "sleep", lambda _: None)
    url = f"https://host.invalid/x.bam#{tiny_bam}"
    monkeypatch.setattr(cov, "_open", lambda *a, **k: _real_open(tiny_bam))
    out = list(cov.depth_profile(url, [("chr1", 100, 110)], DepthThresholds()))
    assert calls["n"] == 3 and out[1][2] == 2          # two empty answers, then the real one


@contextmanager
def _real_open(path):
    handle = pysam.AlignmentFile(str(path))
    try:
        yield handle
    finally:
        handle.close()


def test_a_bed_is_not_written_when_a_region_returned_nothing(tmp_path, two_contig_bam):
    """A BED missing a gene removes the evidence for it; better to fail than to write it."""
    out = tmp_path / "callable.bed"
    regions = tmp_path / "regions.bed"
    regions.write_text("chr1\t100\t110\tGENE\nchr6\t100\t110\tOTHER\n")
    result = CliRunner().invoke(app, ["callable", "-i", str(two_contig_bam), "-o", str(out),
                                      "--regions", str(regions)], catch_exceptions=False)
    assert result.exit_code == 1 and "no reads at all in chr6:101-110" in result.output
    assert not out.exists()                                   # the half-answer is not offered
    assert not out.with_suffix(".json").exists()               # nothing a later reader takes for a result
    failed = json.loads(out.with_suffix(".failed.json").read_text())
    assert failed["regions_without_a_single_read"] == ["chr6:101-110"]


def test_the_bed_can_still_be_written_when_the_caller_insists(tmp_path, two_contig_bam):
    out = tmp_path / "callable.bed"
    regions = tmp_path / "regions.bed"
    regions.write_text("chr1\t100\t110\tGENE\nchr6\t100\t110\tOTHER\n")
    result = CliRunner().invoke(app, ["callable", "-i", str(two_contig_bam), "-o", str(out),
                                      "--regions", str(regions), "--allow-unread-regions"],
                                catch_exceptions=False)
    assert result.exit_code == 0 and out.exists()


def test_a_failed_rerun_does_not_leave_the_previous_bed_in_place(tmp_path, two_contig_bam, tiny_bam):
    """A stale BED beside a fresh summary would attribute one sample's evidence to another."""
    out = tmp_path / "callable.bed"
    good = tmp_path / "good.bed"
    good.write_text("chr1\t100\t110\tGENE\n")
    run = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(out),
                                   "--regions", str(good)], catch_exceptions=False)
    assert run.exit_code == 0 and out.exists() and out.with_suffix(".json").exists()

    both = tmp_path / "both.bed"
    both.write_text("chr1\t100\t110\tGENE\nchr6\t100\t110\tOTHER\n")
    again = CliRunner().invoke(app, ["callable", "-i", str(two_contig_bam), "-o", str(out),
                                     "--regions", str(both), "--force"], catch_exceptions=False)
    assert again.exit_code == 1
    assert not out.exists() and not out.with_suffix(".json").exists()
    assert "from an earlier run were removed" in again.output


def test_existing_output_is_kept_unless_the_caller_insists(tmp_path, tiny_bam):
    out = tmp_path / "callable.bed"
    regions = tmp_path / "regions.bed"
    regions.write_text("chr1\t100\t110\tGENE\n")
    first = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(out),
                                     "--regions", str(regions)], catch_exceptions=False)
    assert first.exit_code == 0
    again = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(out),
                                     "--regions", str(regions)], catch_exceptions=False)
    assert again.exit_code == 1 and "already exist" in again.output
    forced = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(out),
                                      "--regions", str(regions), "--force"], catch_exceptions=False)
    assert forced.exit_code == 0


def test_the_bed_and_the_summary_cannot_be_the_same_file(tmp_path, tiny_bam):
    """A hard link defeats a comparison of names, and the summary would overwrite the BED."""
    out = tmp_path / "callable.bed"
    out.write_text("")
    os.link(out, tmp_path / "callable.json")
    regions = tmp_path / "regions.bed"
    regions.write_text("chr1\t100\t110\tGENE\n")
    result = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(out),
                                      "--regions", str(regions), "--force"], catch_exceptions=False)
    assert result.exit_code == 1 and "are the same file" in result.output


def test_an_inverted_region_is_rejected_before_merging_can_hide_it(tmp_path, tiny_bam):
    """merge_regions sorts and merges, so an inverted span is swallowed by the one beside it."""
    out = tmp_path / "callable.bed"
    regions = tmp_path / "regions.bed"
    regions.write_text("chr1\t100\t110\tA\nchr1\t108\t102\tB\n")
    result = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(out),
                                      "--regions", str(regions)], catch_exceptions=False)
    assert result.exit_code == 1 and "empty or inverted" in result.output
    assert not out.exists()


def test_a_signed_url_is_not_echoed_when_a_read_fails(tmp_path, monkeypatch):
    """htslib quotes the URL it was given; a read failure must not put a token in the message."""
    import pgx.coverage as cov
    url = "https://host.invalid/sample.bam?token=DEMO_ONLY"

    class _Broken:
        references, lengths = ("chr1",), (GRCH38_CHR1,)
        def count_coverage(self, *a, **k):
            raise OSError(f"could not read {url}")

    with pytest.raises(cov.CoverageError) as e:
        list(cov._depths(_Broken(), [("chr1", 100, 110)], DepthThresholds(), "sample.bam", url))
    assert "DEMO_ONLY" not in str(e.value) and "host.invalid" not in str(e.value)


def test_the_failure_report_cannot_overwrite_an_input(tmp_path, two_contig_bam):
    """`<output>.failed.json` is as predictable as the output itself, so it is checked too."""
    out = tmp_path / "callable.bed"
    regions = tmp_path / "callable.failed.json"
    regions.write_text("chr1\t100\t110\tGENE\nchr6\t100\t110\tOTHER\n")
    before = regions.read_bytes()
    result = CliRunner().invoke(app, ["callable", "-i", str(two_contig_bam), "-o", str(out),
                                      "--regions", str(regions)], catch_exceptions=False)
    assert result.exit_code == 1 and "would overwrite the input" in result.output
    assert regions.read_bytes() == before


def test_staging_does_not_touch_a_predictably_named_input(tmp_path, tiny_bam):
    """An input sitting where a derived `.part` name would land must come through untouched."""
    out = tmp_path / "callable.bed"
    regions = tmp_path / "callable.bed.part"
    regions.write_text("chr1\t100\t110\tGENE\n")
    before = regions.read_bytes()
    result = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(out),
                                      "--regions", str(regions)], catch_exceptions=False)
    assert result.exit_code == 0
    assert regions.read_bytes() == before and out.exists()
    assert not list(tmp_path.glob("*.part.part"))                 # and nothing was left behind


def test_a_failure_putting_the_summary_in_place_is_undone(tmp_path, tiny_bam, monkeypatch):
    """The two renames are not atomic as a pair, so the first one is rolled back if the second
    fails; a new BED beside an older summary would misattribute the evidence."""
    out, sidecar = tmp_path / "callable.bed", tmp_path / "callable.json"
    regions = tmp_path / "regions.bed"
    regions.write_text("chr1\t100\t110\tGENE\n")
    assert CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(out),
                                    "--regions", str(regions)], catch_exceptions=False).exit_code == 0
    out.write_text("chr1\t1\t2\tFROM_THE_EARLIER_RUN\n")       # markers, so the assertion below
    sidecar.write_text('{"from": "the earlier run"}')            # cannot pass without a rollback
    first_bed, first_json = out.read_bytes(), sidecar.read_bytes()

    import pgx.cli as cli
    real, calls = os.replace, {"n": 0}

    def flaky(src, dst, *a, **k):
        calls["n"] += 1
        if Path(dst) == sidecar:
            raise OSError("no space left on device")
        return real(src, dst, *a, **k)

    monkeypatch.setattr(cli.os, "replace", flaky)
    result = CliRunner().invoke(app, ["callable", "-i", str(tiny_bam), "-o", str(out),
                                      "--regions", str(regions), "--force"])
    assert result.exit_code == 1 and "cannot write the output" in result.output
    assert out.read_bytes() == first_bed and sidecar.read_bytes() == first_json
    assert not list(tmp_path.glob(".*.part"))                     # staging cleaned up either way


class FakeHandle:
    """Enough of an AlignmentFile for the open path: it only gets closed."""

    def close(self):
        pass


def test_a_transient_open_failure_is_retried(monkeypatch):
    """A refused connection to a public host must not end the run on the first attempt."""
    from pgx import coverage

    opens = {"n": 0}

    def flaky(*_a, **_k):
        opens["n"] += 1
        if opens["n"] < 3:
            raise OSError("Connection refused")
        return FakeHandle()

    monkeypatch.setattr(coverage.pysam, "AlignmentFile", flaky)
    monkeypatch.setattr(coverage.time, "sleep", lambda _s: None)
    with coverage._open("https://x/y.cram", None, None, "y.cram") as handle:
        assert handle is not None
    assert opens["n"] == 3


def test_an_open_that_never_succeeds_still_raises(monkeypatch):
    from pgx import coverage

    def dead(*_a, **_k):
        raise OSError("Connection refused")

    monkeypatch.setattr(coverage.pysam, "AlignmentFile", dead)
    monkeypatch.setattr(coverage.time, "sleep", lambda _s: None)
    with (
        pytest.raises(coverage.CoverageError, match="after 3 attempts"),
        coverage._open("https://x/y.cram", None, None, "y.cram"),
    ):
        pass


def test_a_missing_local_file_is_not_retried(monkeypatch):
    """A local path that does not exist is deterministic: it must fail at once, not after a minute."""
    from pgx import coverage

    calls = {"n": 0}

    def dead(*_a, **_k):
        calls["n"] += 1
        raise OSError("No such file or directory")

    monkeypatch.setattr(coverage.pysam, "AlignmentFile", dead)
    slept = []
    monkeypatch.setattr(coverage.time, "sleep", slept.append)
    with (
        pytest.raises(coverage.CoverageError),
        coverage._open("/tmp/absent.cram", None, None, "absent.cram"),
    ):
        pass
    assert calls["n"] == 1
    assert slept == []


def test_a_read_error_is_not_retried_as_though_it_were_transient(monkeypatch):
    """A wrong genome build is deterministic; retrying it would delay a clear error by a minute."""
    from pgx import coverage

    calls = {"n": 0}

    def once(*_a, **_k):
        calls["n"] += 1
        return FakeHandle()

    monkeypatch.setattr(coverage.pysam, "AlignmentFile", once)
    monkeypatch.setattr(coverage.time, "sleep", lambda _s: None)

    def wrong_build(*_a, **_k):
        raise coverage.CoverageError("y.cram is aligned to GRCh37, not GRCh38")

    monkeypatch.setattr(coverage, "_depths", wrong_build)
    with pytest.raises(coverage.CoverageError, match="GRCh37"):
        coverage._read_region("https://x/y.cram", None, None, "y.cram", ("chr10", 1, 200), {}, 3)
    assert calls["n"] == 1

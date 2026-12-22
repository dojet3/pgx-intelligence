"""Callable regions derived from read depth (stage 0b, `pgx callable`)."""
from pgx.coverage import DepthThresholds, callable_intervals, summarise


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
import pysam  # noqa: E402
import pytest  # noqa: E402

from pgx.coverage import CoverageError, depth_profile  # noqa: E402


def _bam(path, contig="chr1", reads=((100, 60, 30),)):
    """reads = (start, mapq, base_quality) each 10 bases long, all matching."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": 1000}]}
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


@pytest.fixture
def tiny_bam(tmp_path):
    return _bam(tmp_path / "tiny.bam", reads=[(100, 60, 30), (100, 60, 30), (100, 5, 30), (100, 60, 2)])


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
import json  # noqa: E402

from typer.testing import CliRunner  # noqa: E402

from pgx.cli import app  # noqa: E402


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


def test_cli_reports_a_bad_input_without_a_traceback(tmp_path):
    r = CliRunner().invoke(app, ["callable", "-i", str(tmp_path / "nope.bam"), "-o", str(tmp_path / "c.bed"),
                                 "--regions", str(_regions(tmp_path))])
    assert r.exit_code == 1 and "nope.bam" in r.output and "Traceback" not in r.output

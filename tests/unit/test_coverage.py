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
    r = summarise([("chr1", p, 0) for p in range(1, 101)], DepthThresholds(), regions_bp=100)
    assert r.intervals == 0 and r.callable_bp == 0 and r.mean_depth == 0.0


def test_summary_counts_callable_bases_and_mean_depth():
    depths = [("chr1", p, 30) for p in range(1, 51)] + [("chr1", p, 0) for p in range(51, 101)]
    r = summarise(depths, DepthThresholds(), regions_bp=100, source="x.bam")
    assert (r.callable_bp, r.regions_bp, r.intervals, r.mean_depth, r.source) == (50, 100, 1, 15.0, "x.bam")
    assert r.thresholds.min_depth == 10


def test_summary_breaks_coverage_down_per_gene():
    depths = [("chr1", p, 30) for p in range(1, 11)] + [("chr2", p, 1) for p in range(1, 11)]
    r = summarise(depths, DepthThresholds(), regions_bp=20,
                  genes={"GOOD": [("chr1", 0, 10)], "BAD": [("chr2", 0, 10)]})
    assert r.genes["GOOD"] == {"positions": 10, "callable": 10, "fraction": 1.0}
    assert r.genes["BAD"] == {"positions": 10, "callable": 0, "fraction": 0.0}


def test_positions_outside_every_gene_are_not_attributed_to_one():
    r = summarise([("chr1", p, 30) for p in range(1, 21)], DepthThresholds(), regions_bp=20,
                  genes={"G": [("chr1", 0, 10)]})
    assert r.genes["G"]["positions"] == 10 and r.callable_bp == 20

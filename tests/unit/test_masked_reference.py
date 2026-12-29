"""The masked reference must keep every base of a requested region, not just its edges."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from build_masked_reference import merged_windows, read_bed  # noqa: E402

CHR1 = 248_956_422


def test_a_region_longer_than_twice_the_pad_keeps_its_interior():
    """Endpoints alone left 700 kb of N inside a 900 kb region."""
    windows = merged_windows([], pad=100_000, length=CHR1, regions=[(100_000, 1_000_000)])
    assert windows == [(100_000, 1_000_000)]
    assert sum(e - s for s, e in windows) == 900_000


def test_regions_and_padded_positions_are_unioned():
    windows = merged_windows([2_000_000], pad=1_000, length=CHR1, regions=[(100, 500)])
    assert windows == [(100, 500), (1_998_999, 2_001_000)]      # [p-1-pad, p+pad)


def test_overlapping_regions_and_windows_merge_into_one():
    windows = merged_windows([1_500], pad=1_000, length=CHR1, regions=[(0, 800), (700, 900)])
    assert windows == [(0, 2_500)]


def test_zero_pad_keeps_the_single_base_at_each_position():
    """A 1-based position p is the half-open interval [p-1, p)."""
    assert merged_windows([10, 11], pad=0, length=CHR1) == [(9, 11)]
    assert merged_windows([10], pad=0, length=CHR1, regions=[]) == [(9, 10)]


def test_windows_are_clamped_to_the_contig():
    assert merged_windows([5], pad=100, length=50) == [(0, 50)]
    assert merged_windows([], pad=0, length=50, regions=[(40, 10_000)]) == [(40, 50)]


def test_a_position_window_is_half_open_around_the_base():
    """The old code used (p - pad, p + pad), which is off by one at the start."""
    assert merged_windows([1_000], pad=10, length=CHR1) == [(989, 1_010)]


def test_bed_intervals_are_read_as_half_open(tmp_path):
    bed = tmp_path / "t.bed"
    bed.write_text("# comment\nchr1\t100\t200\tGENE\n\nchr2\t0\t5\n")
    assert read_bed(bed) == {"chr1": [(100, 200)], "chr2": [(0, 5)]}


@pytest.mark.parametrize("line", ["chr1\t200\t100\n", "chr1\t-5\t100\n", "chr1\t100\t100\n"])
def test_a_malformed_bed_interval_is_refused(tmp_path, line):
    bed = tmp_path / "t.bed"
    bed.write_text(line)
    with pytest.raises(SystemExit):
        read_bed(bed)


def test_a_bed_line_with_too_few_columns_is_refused(tmp_path):
    bed = tmp_path / "t.bed"
    bed.write_text("chr1\t100\n")
    with pytest.raises(SystemExit):
        read_bed(bed)

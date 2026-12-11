"""Run isolation, safe identifiers and stage 1b region subsetting."""
import json
from pathlib import Path

import pysam
import pytest

from pgx.runs import RunLayout, ensure_inside, safe_id
from pgx.subset import subset_to_regions

ROOT = Path(__file__).resolve().parents[2]
FIX = ROOT / "tests/fixtures"
REGIONS = json.loads((ROOT / "data/references/gene_regions.json").read_text())


# ---- identifiers and paths -------------------------------------------------
@pytest.mark.parametrize("raw,expected", [
    ("HG001", "HG001"), ("NA12878", "NA12878"), ("../../etc/passwd", "etc_passwd"),
    ("a/b\\c", "a_b_c"), ("..", "sample"), ("", "sample"), ("x" * 200, "x" * 64),
])
def test_safe_id(raw, expected):
    assert safe_id(raw) == expected


def test_ensure_inside(tmp_path):
    assert ensure_inside(tmp_path, tmp_path / "a" / "b")
    with pytest.raises(ValueError):
        ensure_inside(tmp_path, tmp_path / ".." / "elsewhere")


def test_publish_replaces_latest_only_on_success(tmp_path):
    first = RunLayout(tmp_path, "S1")
    first.create()
    (first.dir / "report.html").write_text("run 1")
    first.publish()
    failed = RunLayout(tmp_path, "S1")                  # a run that never publishes
    failed.create()
    (failed.dir / "report.html").write_text("half-written")
    assert (tmp_path / "S1/latest/report.html").read_text() == "run 1"
    second = RunLayout(tmp_path, "S1")
    second.create()
    (second.dir / "report.html").write_text("run 2")
    second.publish()
    assert (tmp_path / "S1/latest/report.html").read_text() == "run 2"
    assert len(list((tmp_path / "S1/runs").iterdir())) == 3            # every run is kept
    assert not list((tmp_path / "S1").glob(".latest*"))               # no staging leftovers


def test_malicious_sample_name_stays_inside_outputs(tmp_path):
    lay = RunLayout(tmp_path / "out", "../../evil")
    lay.create()
    assert (tmp_path / "out") in lay.dir.parents


# ---- stage 1b ----------------------------------------------------------------
def test_padded_regions_cover_every_definition_position():
    for gene, r in REGIONS["genes"].items():
        d = json.loads((ROOT / f"data/references/pharmcat/alleles/{gene}_translation.json").read_text())
        for v in d["variants"]:
            end = v["position"] + len(v["ref"]) - 1
            assert r["padded_start"] <= v["position"] and end <= r["padded_end"], (gene, v["position"])


def _with_offtarget(tmp_path):
    """HG001 fixture plus one off-target record on chr1."""
    src = pysam.VariantFile(str(FIX / "HG001_pgx_normalized.vcf.gz"))
    plain = tmp_path / "in.vcf"
    with pysam.VariantFile(str(plain), "w", header=src.header) as out:
        recs = list(src)
        extra = out.new_record(contig="chr1", start=999, alleles=("A", "G"))
        extra.samples[0]["GT"] = (0, 1)
        out.write(extra)
        for r in recs:
            out.write(r)
    return plain, len(recs)


def test_subset_indexed_and_streamed_agree(tmp_path):
    plain, n_target = _with_offtarget(tmp_path)
    streamed = subset_to_regions(plain, REGIONS, tmp_path / "s.vcf.gz")
    gz = tmp_path / "in.vcf.gz"
    pysam.tabix_compress(str(plain), str(gz))
    pysam.tabix_index(str(gz), preset="vcf")
    indexed = subset_to_regions(gz, REGIONS, tmp_path / "i.vcf.gz")
    assert not streamed.used_index and indexed.used_index
    assert streamed.records_scanned == n_target + 1
    assert streamed.records_kept == indexed.records_kept == n_target      # off-target dropped
    keys = lambda p: [(r.chrom, r.pos, r.ref, r.alts) for r in pysam.VariantFile(str(p))]  # noqa: E731
    assert keys(tmp_path / "s.vcf.gz") == keys(tmp_path / "i.vcf.gz")

"""Run isolation, sample identity, atomic publication and stage 1b subsetting."""
import json
import os
import threading
from pathlib import Path

import pysam
import pytest

import pgx.runs as runs
from pgx.runs import RunLayout, display_id, ensure_inside, read_pointer, safe_id, storage_id_for
from pgx.subset import SubsetError, subset_to_regions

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


def test_malicious_sample_name_stays_inside_outputs(tmp_path):
    lay = RunLayout(tmp_path / "out", "../../evil")
    lay.create()
    assert (tmp_path / "out") in lay.dir.parents


# ---- sample identity ---------------------------------------------------------
def test_clean_ids_keep_their_name(tmp_path):
    assert storage_id_for(tmp_path, "HG001") == "HG001"
    assert storage_id_for(tmp_path, "HG001") == "HG001"            # same original -> same folder


def test_colliding_ids_get_distinct_folders(tmp_path):
    ids = {o: storage_id_for(tmp_path, o) for o in ("A_B", "A/B", "A B", "A\\B", "A_B")}
    assert len(set(ids.values())) == 4                              # 4 distinct originals
    assert ids["A_B"] == "A_B"
    for original, sid in ids.items():
        assert display_id(tmp_path / sid) == original
    assert storage_id_for(tmp_path, "A/B") == ids["A/B"]            # stable on re-run


def test_preexisting_folder_of_another_sample_is_not_reused(tmp_path):
    squatter = tmp_path / "S1"
    squatter.mkdir()
    (squatter / "sample.json").write_text(json.dumps({"original_id": "someone-else"}))
    sid = storage_id_for(tmp_path, "S1")
    assert sid != "S1" and display_id(tmp_path / sid) == "S1"


# ---- atomic publication ----------------------------------------------------
def _run(root, name, content):
    lay = RunLayout(root, name)
    lay.create()
    (lay.dir / "findings.json").write_text(json.dumps({"content": content}))
    return lay


def _latest_content(root, sid):
    return json.loads((read_pointer(root / sid) / "findings.json").read_text())["content"]


def test_unpublished_run_never_becomes_latest(tmp_path):
    first = _run(tmp_path, "S1", "run 1")
    first.publish()
    _run(tmp_path, "S1", "half-written")                            # crashed before publish
    assert _latest_content(tmp_path, "S1") == "run 1"
    second = _run(tmp_path, "S1", "run 2")
    second.publish()
    assert _latest_content(tmp_path, "S1") == "run 2"
    assert len(list((tmp_path / "S1/runs").iterdir())) == 3          # every run kept, none moved


def test_failed_publication_keeps_previous_result(tmp_path, monkeypatch):
    _run(tmp_path, "S1", "good").publish()
    nxt = _run(tmp_path, "S1", "new")

    def boom(*_a, **_k):
        raise OSError("disk full")
    monkeypatch.setattr(runs.os, "replace", boom)
    with pytest.raises(OSError):
        nxt.publish()
    monkeypatch.undo()
    assert _latest_content(tmp_path, "S1") == "good"
    assert not [p for p in (tmp_path / "S1").iterdir() if p.name.startswith(".LATEST")]  # temp removed


def test_corrupt_pointer_is_ignored(tmp_path):
    _run(tmp_path, "S1", "x")
    (tmp_path / "S1/LATEST").write_text("../../etc\n")
    assert read_pointer(tmp_path / "S1") is None


def test_concurrent_readers_always_see_a_complete_run(tmp_path):
    layouts = [_run(tmp_path, "S1", f"run {i}") for i in range(20)]
    layouts[0].publish()
    errors, stop = [], threading.Event()

    def reader():
        while not stop.is_set():
            try:
                run_dir = read_pointer(tmp_path / "S1")
                assert run_dir is not None
                json.loads((run_dir / "findings.json").read_text())
            except Exception as exc:          # any failure is a bug
                errors.append(exc)

    threads = [threading.Thread(target=reader) for _ in range(4)]
    for t in threads:
        t.start()
    for _ in range(10):
        for lay in layouts:
            lay.publish()
    stop.set()
    for t in threads:
        t.join()
    assert not errors


# ---- stage 1b ----------------------------------------------------------------
def test_padded_regions_cover_every_definition_position():
    for gene, r in REGIONS["genes"].items():
        d = json.loads((ROOT / f"data/references/pharmcat/alleles/{gene}_translation.json").read_text())
        for v in d["variants"]:
            end = v["position"] + len(v["ref"]) - 1
            assert r["padded_start"] <= v["position"] and end <= r["padded_end"], (gene, v["position"])


def _write(tmp_path, name, records, header_src=FIX / "HG001_pgx_normalized.vcf.gz"):
    src = pysam.VariantFile(str(header_src))
    plain = tmp_path / name
    with pysam.VariantFile(str(plain), "w", header=src.header) as out:
        for contig, start, alleles in records:
            rec = out.new_record(contig=contig, start=start, alleles=alleles)
            rec.samples[0]["GT"] = (0, 1)
            out.write(rec)
    return plain


def _with_offtarget(tmp_path):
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
    assert (streamed.mode, indexed.mode) == ("streamed", "indexed")
    assert streamed.records_scanned == n_target + 1
    assert streamed.records_kept == indexed.records_kept == n_target      # off-target dropped

    def keys(p):
        return [(r.chrom, r.pos, r.ref, r.alts) for r in pysam.VariantFile(str(p))]
    assert keys(tmp_path / "s.vcf.gz") == keys(tmp_path / "i.vcf.gz")


def test_indexed_mode_without_index_is_an_error(tmp_path):
    plain, _ = _with_offtarget(tmp_path)
    with pytest.raises(SubsetError, match="no .tbi/.csi"):
        subset_to_regions(plain, REGIONS, tmp_path / "o.vcf.gz", mode="indexed")


def test_unsorted_input_is_rejected_without_partial_output(tmp_path):
    plain = _write(tmp_path, "unsorted.vcf", [("chr10", 94781858, ("G", "A")),
                                               ("chr10", 94761899, ("C", "T"))])
    out = tmp_path / "o.vcf.gz"
    with pytest.raises(SubsetError, match="not sorted"):
        subset_to_regions(plain, REGIONS, out)
    assert not out.exists() and not Path(f"{out}.tbi").exists()


def test_plain_contig_names_are_rejected(tmp_path):
    p = tmp_path / "plain.vcf"
    p.write_text("##fileformat=VCFv4.2\n##contig=<ID=10,length=133797422>\n"
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
                 "10\t94781859\t.\tG\tA\t50\tPASS\t.\tGT\t0/1\n")
    with pytest.raises(SubsetError, match="chr"):
        subset_to_regions(p, REGIONS, tmp_path / "o.vcf.gz")


def test_failed_rerun_does_not_touch_existing_subset(tmp_path):
    plain, _ = _with_offtarget(tmp_path)
    out = tmp_path / "o.vcf.gz"
    first = subset_to_regions(plain, REGIONS, out)
    before = out.read_bytes()
    bad = _write(tmp_path, "bad.vcf", [("chr10", 94781858, ("G", "A")), ("chr10", 10, ("C", "T"))])
    with pytest.raises(SubsetError):
        subset_to_regions(bad, REGIONS, out)
    assert out.read_bytes() == before and first.records_kept > 0
    assert not [p for p in tmp_path.iterdir() if p.is_dir() and p.name.startswith("tmp")]
    assert os.path.exists(f"{out}.tbi")

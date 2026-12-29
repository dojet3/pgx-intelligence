"""Gene regions must cover every defining position by construction, not by a lucky flank."""
import json
from pathlib import Path

import pytest
import requests
import yaml

from pgx.references import resolve_gene_regions

ROOT = Path(__file__).resolve().parents[2]
ALLELES = ROOT / "data/references/pharmcat/alleles"
# Coordinates taken from data/references/gene_regions.json and the translation files, not invented.
CYP2C19_STAR17 = 94761900      # 636 bp before the gene start (94762536)
VKORC1_RS9923231 = 31096368    # 388 bp past the gene end (31095980)


@pytest.fixture
def ensembl(monkeypatch):
    """Pin the Ensembl answers so these tests do not depend on a live server.

    One real-server test is kept below, marked `network`, so a change in the API is still caught.
    """
    import pgx.references as refs
    served = {"releases": [116]}
    records = {
        "CYP2C19": {"id": "ENSG00000165841", "seq_region_name": "10", "start": 94762681,
                    "end": 94855547, "strand": 1, "assembly_name": "GRCh38"},
        "VKORC1": {"id": "ENSG00000167397", "seq_region_name": "16", "start": 31090842,
                   "end": 31094011, "strand": -1, "assembly_name": "GRCh38"},
    }

    class _Response:
        def __init__(self, body): self._body = body
        def raise_for_status(self): return None
        def json(self): return self._body

    def post(path, payload):
        missing = [s for s in payload["symbols"] if s not in records]
        if missing:
            pytest.skip(f"no pinned Ensembl record for {missing}")
        return {s: records[s] for s in payload["symbols"]}

    monkeypatch.setattr(refs, "_post", post)
    monkeypatch.setattr(refs.requests, "get", lambda *a, **k: _Response(served))
    return served, records


@pytest.fixture
def config(tmp_path):
    def write(symbols, flank_bp):
        path = tmp_path / "genes.yaml"
        path.write_text(yaml.safe_dump({
            "genome_build": "GRCh38", "flank_bp": flank_bp,
            "genes": [{"symbol": s, "drugs": ["x"]} for s in symbols]}))
        return path
    return write


def regions_for(config, tmp_path, symbols, flank_bp):      # noqa: ARG001 - ensembl via fixture
    out = resolve_gene_regions(config(symbols, flank_bp), tmp_path / "regions.json", alleles=ALLELES)
    return out["genes"]


def test_region_covers_promoter_defining_positions_with_zero_flank(ensembl, config, tmp_path):
    """With no flank at all, the region must still reach a position outside the gene bounds."""
    r = regions_for(config, tmp_path, ["CYP2C19", "VKORC1"], 0)
    assert r["CYP2C19"]["padded_start"] <= CYP2C19_STAR17
    assert r["VKORC1"]["padded_end"] >= VKORC1_RS9923231


def test_flank_is_added_outside_the_union(ensembl, config, tmp_path):
    bare = regions_for(config, tmp_path, ["VKORC1"], 0)["VKORC1"]
    padded = regions_for(config, tmp_path, ["VKORC1"], 2000)["VKORC1"]
    assert padded["padded_start"] == max(1, bare["padded_start"] - 2000)
    assert padded["padded_end"] == bare["padded_end"] + 2000
    assert bare["padded_end"] >= VKORC1_RS9923231          # the union, before any flank


@pytest.mark.network
def test_every_defining_position_of_every_gene_is_covered(config, tmp_path):
    symbols = [g["symbol"] for g in yaml.safe_load((ROOT / "config/genes.yaml").read_text())["genes"]]
    r = regions_for(config, tmp_path, symbols, 0)
    for symbol in symbols:
        positions = [v["position"] for v in
                     json.loads((ALLELES / f"{symbol}_translation.json").read_text())["variants"]]
        assert r[symbol]["padded_start"] <= min(positions), symbol
        assert r[symbol]["padded_end"] >= max(positions), symbol


def test_the_cache_records_that_coverage_is_guaranteed(ensembl, config, tmp_path):
    out = resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "regions.json", alleles=ALLELES)
    assert out["covers_defining_positions"] is True
    assert json.loads((tmp_path / "regions.json").read_text())["covers_defining_positions"] is True


def test_a_gene_with_no_translation_file_is_rejected(ensembl, config, tmp_path):
    """Silently falling back to the gene bounds would reintroduce the gap this guards against."""
    with pytest.raises(ValueError, match="no allele definitions"):
        resolve_gene_regions(config(["CYP2C19"], 0), tmp_path / "regions.json", alleles=tmp_path)


# --- Task 3.2: the Ensembl release is recorded, and can be pinned ------------------------------

def test_the_recorded_release_is_echoed_into_the_cache(ensembl, config, tmp_path):
    out = resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "regions.json", alleles=ALLELES)
    assert out["ensembl_release"] and all(isinstance(r, str | int) for r in out["ensembl_release"])
    assert json.loads((tmp_path / "regions.json").read_text())["ensembl_release"] == out["ensembl_release"]


def test_a_release_mismatch_is_refused_rather_than_silently_accepted(ensembl, config, tmp_path):
    """Coordinates move between releases, so a run pinned to one must not use another."""
    with pytest.raises(ValueError, match="Ensembl release"):
        resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "regions.json",
                             alleles=ALLELES, release=1)


def test_a_matching_pin_is_accepted(ensembl, config, tmp_path):
    actual = resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "a.json", alleles=ALLELES)
    pinned = int(actual["ensembl_release"][0])
    out = resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "b.json",
                               alleles=ALLELES, release=pinned)
    assert out["requested_release"] == pinned
    assert out["genes"]["VKORC1"] == actual["genes"]["VKORC1"]


def test_fetching_over_a_path_removes_an_index_left_by_an_earlier_fetch(tmp_path, monkeypatch):
    """htslib prefers an existing .csi over a freshly written .tbi; a stale one for a file whose
    regions have widened fails with "truncated file", which is what re-fetching used to do."""
    import pysam

    import pgx.references as refs
    src = tmp_path / "src.vcf"
    src.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr16,length=90338345>\n"
                   '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                   "chr16\t31096368\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n")
    pysam.tabix_index(str(src), preset="vcf", force=True)
    handle = pysam.VariantFile(str(src) + ".gz")      # one handle: records keep their own header
    monkeypatch.setattr(refs, "_remote", lambda url: handle)

    out = tmp_path / "sample.vcf.gz"
    stale = tmp_path / "sample.vcf.gz.csi"
    stale.write_bytes(b"not an index")
    regions = {"genes": {"VKORC1": {"chrom": "chr16", "padded_start": 31096000,
                                    "padded_end": 31097000}}}
    refs.extract_regions("https://example.invalid/x.vcf.gz", regions, out, sample=None)

    assert not stale.exists(), "a stale .csi would be preferred over the .tbi just written"
    assert (tmp_path / "sample.vcf.gz.tbi").exists()
    assert sum(1 for _ in pysam.VariantFile(out)) == 1


# --- rejecting inputs that would make covers_defining_positions a false claim ------------------

def test_a_negative_flank_is_refused(ensembl, config, tmp_path):
    with pytest.raises(ValueError, match="negative flank"):
        resolve_gene_regions(config(["VKORC1"], -100), tmp_path / "r.json", alleles=ALLELES)


def test_definitions_on_another_build_are_refused(ensembl, config, tmp_path, monkeypatch):
    bad = tmp_path / "alleles"
    bad.mkdir()
    (bad / "VKORC1_translation.json").write_text(json.dumps(
        {"genomeBuild": "GRCh37", "variants": [{"position": 31107689, "ref": "C"}]}))
    with pytest.raises(ValueError, match="GRCh37"):
        resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "r.json", alleles=bad)


def test_a_patch_level_build_is_accepted(ensembl, config, tmp_path):
    """PharmCAT declares GRCh38.p14; the patch does not move these coordinates."""
    out = resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "r.json", alleles=ALLELES)
    assert out["covers_defining_positions"] is True


def test_a_translation_file_with_no_variants_is_refused(ensembl, config, tmp_path):
    bad = tmp_path / "alleles"
    bad.mkdir()
    (bad / "VKORC1_translation.json").write_text(json.dumps({"variants": []}))
    with pytest.raises(ValueError, match="no defining positions"):
        resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "r.json", alleles=bad)


def test_a_variant_on_another_chromosome_is_refused(ensembl, config, tmp_path):
    bad = tmp_path / "alleles"
    bad.mkdir()
    (bad / "VKORC1_translation.json").write_text(json.dumps(
        {"variants": [{"position": 31096368, "ref": "C", "chromosome": "chr7"}]}))
    with pytest.raises(ValueError, match="chr7"):
        resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "r.json", alleles=bad)


def test_the_whole_ref_span_of_an_indel_is_inside_the_region(ensembl, config, tmp_path):
    """A deletion's REF covers several bases; the last of them must be in the region too."""
    long_ref = tmp_path / "alleles"
    long_ref.mkdir()
    (long_ref / "VKORC1_translation.json").write_text(json.dumps(
        {"variants": [{"position": 31094011, "ref": "ACGTACGTAC"}]}))     # ends past the gene end
    out = resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "r.json", alleles=long_ref)
    assert out["genes"]["VKORC1"]["padded_end"] >= 31094011 + 9
    assert out["genes"]["VKORC1"]["defining_end"] == 31094011 + 9


def test_a_server_that_reports_no_release_is_refused(ensembl, config, tmp_path, monkeypatch):
    import pgx.references as refs
    monkeypatch.setattr(refs.requests, "get", lambda *a, **k: type(
        "R", (), {"raise_for_status": lambda self: None, "json": lambda self: {}})())
    with pytest.raises(ValueError, match="which release"):
        resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "r.json", alleles=ALLELES)


def test_an_http_error_from_ensembl_is_not_swallowed(ensembl, config, tmp_path, monkeypatch):
    import pgx.references as refs

    class _Boom:
        def raise_for_status(self): raise requests.HTTPError("503 Service Unavailable")
        def json(self): return {"releases": [116]}

    monkeypatch.setattr(refs.requests, "get", lambda *a, **k: _Boom())
    with pytest.raises(requests.HTTPError):
        resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "r.json", alleles=ALLELES)


def test_the_cache_says_the_release_was_the_one_served(ensembl, config, tmp_path):
    out = resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "r.json", alleles=ALLELES)
    assert out["ensembl_release_served"] == [116] and out["requested_release"] is None


# --- transient remote reads ----------------------------------------------------------------------

def test_a_region_is_retried_and_returned_whole(monkeypatch):
    """The public hosts drop a read mid-stream; two failures then a success must still yield all
    the records, and none from the failed attempts."""
    from pgx import references

    attempts = {"n": 0}

    class FakeSource:
        def subset_samples(self, _samples): pass
        def close(self): pass

        def fetch(self, *_args):
            attempts["n"] += 1
            if attempts["n"] < 3:
                yield "partial"                      # consumed, then the stream dies
                raise OSError("truncated file")
            yield from ("a", "b")

    monkeypatch.setattr(references, "_remote", lambda _url: FakeSource())
    monkeypatch.setattr(references.time, "sleep", lambda _s: None)
    region = {"chrom": "chr10", "padded_start": 10, "padded_end": 20}
    assert references._fetch_region("https://example.invalid/x.vcf.gz", region, "NA1") == ["a", "b"]
    assert attempts["n"] == 3


def test_a_region_that_never_reads_raises_rather_than_returning_a_short_list(monkeypatch):
    """A region read as empty would be analysed as though its variants were absent."""
    from pgx import references

    class DeadSource:
        def subset_samples(self, _samples): pass
        def close(self): pass
        def fetch(self, *_args):
            raise OSError("truncated file")
            yield  # pragma: no cover

    monkeypatch.setattr(references, "_remote", lambda _url: DeadSource())
    monkeypatch.setattr(references.time, "sleep", lambda _s: None)
    with pytest.raises(RuntimeError, match="after 3 attempts"):
        references._fetch_region("https://example.invalid/x.vcf.gz",
                                 {"chrom": "chr10", "padded_start": 1, "padded_end": 2}, None)

"""Gene regions must cover every defining position by construction, not by a lucky flank."""
import json
from pathlib import Path

import pytest
import yaml

from pgx.references import resolve_gene_regions

ROOT = Path(__file__).resolve().parents[2]
ALLELES = ROOT / "data/references/pharmcat/alleles"
# Coordinates taken from data/references/gene_regions.json and the translation files, not invented.
CYP2C19_STAR17 = 94761900      # 636 bp before the gene start (94762536)
VKORC1_RS9923231 = 31096368    # 388 bp past the gene end (31095980)


@pytest.fixture
def config(tmp_path):
    def write(symbols, flank_bp):
        path = tmp_path / "genes.yaml"
        path.write_text(yaml.safe_dump({
            "genome_build": "GRCh38", "flank_bp": flank_bp,
            "genes": [{"symbol": s, "drugs": ["x"]} for s in symbols]}))
        return path
    return write


def regions_for(config, tmp_path, symbols, flank_bp):
    out = resolve_gene_regions(config(symbols, flank_bp), tmp_path / "regions.json", alleles=ALLELES)
    return out["genes"]


def test_region_covers_promoter_defining_positions_with_zero_flank(config, tmp_path):
    """With no flank at all, the region must still reach a position outside the gene bounds."""
    r = regions_for(config, tmp_path, ["CYP2C19", "VKORC1"], 0)
    assert r["CYP2C19"]["padded_start"] <= CYP2C19_STAR17
    assert r["VKORC1"]["padded_end"] >= VKORC1_RS9923231


def test_flank_is_added_outside_the_union(config, tmp_path):
    bare = regions_for(config, tmp_path, ["VKORC1"], 0)["VKORC1"]
    padded = regions_for(config, tmp_path, ["VKORC1"], 2000)["VKORC1"]
    assert padded["padded_start"] == max(1, bare["padded_start"] - 2000)
    assert padded["padded_end"] == bare["padded_end"] + 2000
    assert bare["padded_end"] >= VKORC1_RS9923231          # the union, before any flank


def test_every_defining_position_of_every_gene_is_covered(config, tmp_path):
    symbols = [g["symbol"] for g in yaml.safe_load((ROOT / "config/genes.yaml").read_text())["genes"]]
    r = regions_for(config, tmp_path, symbols, 0)
    for symbol in symbols:
        positions = [v["position"] for v in
                     json.loads((ALLELES / f"{symbol}_translation.json").read_text())["variants"]]
        assert r[symbol]["padded_start"] <= min(positions), symbol
        assert r[symbol]["padded_end"] >= max(positions), symbol


def test_the_cache_records_that_coverage_is_guaranteed(config, tmp_path):
    out = resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "regions.json", alleles=ALLELES)
    assert out["covers_defining_positions"] is True
    assert json.loads((tmp_path / "regions.json").read_text())["covers_defining_positions"] is True


def test_a_gene_with_no_translation_file_is_rejected(config, tmp_path):
    """Silently falling back to the gene bounds would reintroduce the gap this guards against."""
    with pytest.raises(ValueError, match="no allele definitions"):
        resolve_gene_regions(config(["CYP2C19"], 0), tmp_path / "regions.json", alleles=tmp_path)


# --- Task 3.2: the Ensembl release is recorded, and can be pinned ------------------------------

def test_the_recorded_release_is_echoed_into_the_cache(config, tmp_path):
    out = resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "regions.json", alleles=ALLELES)
    assert out["ensembl_release"] and all(isinstance(r, str | int) for r in out["ensembl_release"])
    assert json.loads((tmp_path / "regions.json").read_text())["ensembl_release"] == out["ensembl_release"]


def test_a_release_mismatch_is_refused_rather_than_silently_accepted(config, tmp_path):
    """Coordinates move between releases, so a run pinned to one must not use another."""
    with pytest.raises(ValueError, match="Ensembl release"):
        resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "regions.json",
                             alleles=ALLELES, release=1)


def test_a_matching_pin_is_accepted(config, tmp_path):
    actual = resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "a.json", alleles=ALLELES)
    pinned = int(actual["ensembl_release"][0])
    out = resolve_gene_regions(config(["VKORC1"], 0), tmp_path / "b.json",
                               alleles=ALLELES, release=pinned)
    assert out["requested_release"] == pinned
    assert out["genes"]["VKORC1"] == actual["genes"]["VKORC1"]

"""Comparing our calls against the GeT-RM consensus.

GeT-RM is a laboratory consensus, not absolute truth, and it is reported at the resolution the
contributing assays had: parentheses mark an allele the methods did not all confirm, and some
genes carry legacy nomenclature. The comparison keeps those cases apart from plain agreement
rather than resolving them silently in either direction.
"""
from pathlib import Path

import pytest
import yaml

from pgx.getrm import (
    GetrmError,
    TruthValue,
    compare_call,
    load_truth,
    normalise_diplotype,
    normalise_variant_genotype,
)

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / "data/references/getrm/consolidated.xlsx"
CONFIG = ROOT / "config/getrm.yaml"
OURS = ["CYP2C19", "CYP2C9", "VKORC1", "SLCO1B1", "TPMT", "NUDT15", "CYP2B6", "CYP3A5",
        "CYP4F2"]


# --- normalisation -----------------------------------------------------------------------------

@pytest.mark.parametrize(("a", "b"), [("*1/*2", "*2/*1"), (" *1/*2 ", "*1/*2"),
                                      ("*1/*16    ", "*16/*1"), ("*1/*1", "*1/*1")])
def test_allele_order_and_whitespace_do_not_make_a_disagreement(a, b):
    assert normalise_diplotype(a) == normalise_diplotype(b)


def test_different_alleles_stay_different():
    assert normalise_diplotype("*1/*2") != normalise_diplotype("*1/*3")
    assert normalise_diplotype("*1/*1") != normalise_diplotype("*1/*2")


def test_legacy_names_are_not_quietly_equated():
    """*1B is SLCO1B1's older name for a haplotype we call something else. Mapping it here would
    be an unvalidated equivalence; the comparison reports the difference and the docs explain it."""
    assert normalise_diplotype("*1B/*1B") != normalise_diplotype("*1/*1")


# --- verdicts ----------------------------------------------------------------------------------

def test_a_single_matching_call_agrees():
    assert compare_call(["*1/*2"], "*2/*1") == "AGREE"


def test_a_single_differing_call_disagrees():
    assert compare_call(["*1/*2"], "*1/*3") == "DISAGREE"


def test_no_call_of_ours_abstains_rather_than_disagreeing():
    """Declining to call is the behaviour this pipeline is built around; counting it as a miss
    would punish exactly the conservatism it exists to provide."""
    assert compare_call([], "*1/*2") == "ABSTAIN"


def test_several_candidates_containing_the_truth_are_ambiguous_not_agreement():
    """We did not exclude the right answer, but we did not pick it either."""
    assert compare_call(["*1/*15", "*1/*45"], "*1/*15") == "AMBIGUOUS"


def test_several_candidates_missing_the_truth_disagree():
    assert compare_call(["*1/*2", "*1/*3"], "*1/*17") == "DISAGREE"


def test_a_gene_the_table_does_not_cover_has_no_truth():
    assert compare_call(["*1/*2"], None) == "NO_TRUTH"
    for empty in ("", "ND", "N/A", "   "):
        assert compare_call(["*1/*2"], empty) == "NO_TRUTH"


def test_a_parenthesised_truth_allele_is_reported_as_uncertain():
    """GeT-RM writes (*4) where its methods did not all confirm the allele. Scoring that as
    agreement or as a miss would both read more into the consensus than it says."""
    assert compare_call(["*2/*4"], "*2/(*4)") == "UNCERTAIN_TRUTH"
    assert compare_call(["*1/*3"], "(*2)/*3") == "UNCERTAIN_TRUTH"
    assert compare_call([], "*2/(*4)") == "UNCERTAIN_TRUTH"


# --- the real table ------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def truth():
    return load_truth(TABLE, OURS, yaml.safe_load(CONFIG.read_text()))


def test_the_vendored_table_loads_every_sample(truth):
    assert len(truth) == 363


def test_the_samples_recorded_for_the_run_are_all_present(truth):
    for sample in yaml.safe_load(CONFIG.read_text())["samples"]:
        assert sample in truth, sample
        assert truth[sample], f"{sample} has no genotype for any gene in the panel"


def test_known_values_are_read_from_the_right_cells(truth):
    """Spot checks against the published table, so a shifted column is caught."""
    assert truth["NA18564"]["CYP2C19"].raw == "*2/*3"
    assert truth["NA18564"]["NUDT15"].raw == "*1/*3"
    assert truth["NA18992"]["CYP2B6"].raw == "*1/*6"
    assert truth["HG00276"]["TPMT"].raw == "*1/*16"        # trailing spaces in the sheet
    assert truth["NA19819"]["CYP4F2"].raw == "(*2)/*3"     # kept verbatim, flagged at comparison


def test_vkorc1_is_found_by_rsid_not_by_gene_name(truth):
    """The VKORC1 column is headed with the full HGVS name, not the bare gene name.

    An exact match on "VKORC1" finds nothing, and this comparison was once published as "VKORC1 is
    not in the table" on the strength of that. The column is real and carries rs9923231.
    """
    for sample in yaml.safe_load(CONFIG.read_text())["samples"]:
        value = truth[sample]["VKORC1"]
        assert value.kind == "variant"
        assert value.rsid == "rs9923231"


def test_vkorc1_genotypes_are_normalised_to_the_genomic_representation(truth):
    """GeT-RM publishes the transcript representation (G>A); we and the VCF use genomic (C>T)."""
    assert truth["NA18564"]["VKORC1"].raw == "AA"
    assert truth["NA18564"]["VKORC1"].comparable == "T/T"
    assert truth["NA07000"]["VKORC1"].raw == "GA"
    assert truth["NA07000"]["VKORC1"].comparable == "C/T"


def test_no_result_markers_do_not_become_genotypes(truth):
    for genes in truth.values():
        for value in genes.values():
            assert value.raw and value.raw.strip() not in ("ND", "N/A", "NA", "-")


# --- the variant-genotype path, locus by locus ---------------------------------------------------

VKORC1_MAP = {"G": "C", "A": "T"}


@pytest.mark.parametrize(
    ("raw", "expected"),
    [("GG", "C/C"), ("GA", "C/T"), ("AG", "C/T"), ("AA", "T/T"), (" ga ", "C/T"), ("G/A", "C/T")],
)
def test_variant_genotypes_map_through_the_declared_allele_map(raw, expected):
    assert normalise_variant_genotype(raw, VKORC1_MAP, "VKORC1", "rs9923231") == expected


@pytest.mark.parametrize("raw", ["A", "AAA", "", "CT", "NN"])
def test_an_unexpected_genotype_stops_the_run(raw):
    """A base outside the declared map means the column is not what the config claims.

    Raising keeps a configuration error from being recorded as a missing comparison - the failure
    mode that put "VKORC1 is not in the table" into a published result.
    """
    with pytest.raises(GetrmError):
        normalise_variant_genotype(raw, VKORC1_MAP, "VKORC1", "rs9923231")


def test_a_variant_gene_is_compared_on_the_normalised_form():
    homozygous_variant = TruthValue(
        gene="VKORC1", kind="variant", raw="AA", comparable="T/T", rsid="rs9923231"
    )
    assert compare_call(["T/T"], homozygous_variant) == "AGREE"
    assert compare_call(["C/T"], homozygous_variant) == "DISAGREE"
    assert compare_call([], homozygous_variant) == "ABSTAIN"
    # the raw text is what carries GeT-RM's uncertainty markers
    qualified = TruthValue(
        gene="VKORC1", kind="variant", raw="(A)A", comparable="(A)A", rsid="rs9923231"
    )
    assert compare_call(["T/T"], qualified) == "UNCERTAIN_TRUTH"


def test_a_missing_variant_column_is_not_silently_tolerated(tmp_path):
    """If the published table is revised so the rsID no longer appears, the run stops."""
    config = yaml.safe_load(CONFIG.read_text())
    config["variant_genes"]["VKORC1"]["header_contains"] = "rs00000000"
    with pytest.raises(GetrmError, match="exactly one column"):
        load_truth(TABLE, ["VKORC1"], config)

"""v0.2.0 Task 2.2: grade provisional guidance by whether the open question changes the advice."""
import json

from pgx.interpretation.matcher import Diplotype, GeneResult
from pgx.interpretation.recommendations import lookup


def _result(gene, key, competing, *, partial=True, truncated=False):
    return GeneResult(
        gene=gene, status="CALLED_WITH_MISSING" if partial else "CALLED",
        diplotype_resolution="UNIQUE", phenotype_resolution="PARTIAL" if partial else "UNIQUE",
        diplotypes=[Diplotype(name="*1/*2", allele1="*1", allele2="*2", score=1, lookup_key=key)],
        competing_keys=competing, candidates_truncated=truncated,
        messages=["Phenotype only partially resolved: test"] if partial else [])


def _guidance(tmp_path, recs, drug="toyamide"):
    rows = [{"lookupKey": [key], "text": {"html": text}, "population": population,
             "classification": {"term": "Strong"}} for key, text, population in recs]
    genes = sorted({g for key, _, _ in recs for g in key})
    path = tmp_path / "guidance.json"
    path.write_text(json.dumps({"guidelines": [{
        "guideline": {"name": "Toy guideline", "relatedGenes": [{"symbol": g} for g in genes],
                      "relatedChemicals": [{"name": drug}]},
        "url": None, "citations": [], "recommendations": rows}]}))
    return path


def _only(tmp_path, recs, results):
    matched = lookup(_guidance(tmp_path, recs), results).matched
    assert len(matched) == 1, matched
    return matched[0]


def test_same_advice_when_every_competing_key_gives_identical_text(tmp_path):
    rec = _only(tmp_path, [({"TOY": "IM"}, "Use less.", "general"), ({"TOY": "PM"}, "Use less.", "general")],
                {"TOY": _result("TOY", "IM", ["PM"])})
    assert rec.provisional and rec.provisional_impact == "same_advice"
    assert rec.alternative_text is None and rec.alternative_outcome is None


def test_different_advice_reports_the_alternative_text(tmp_path):
    rec = _only(tmp_path, [({"TOY": "IM"}, "Use less.", "general"), ({"TOY": "PM"}, "Avoid.", "general")],
                {"TOY": _result("TOY", "IM", ["PM"])})
    assert rec.provisional_impact == "different_advice"
    assert rec.alternative_text == "Avoid." and rec.alternative_outcome == "TOY: PM"


def test_competing_key_with_no_applicable_row_is_different_advice_not_same(tmp_path):
    """Absence of a recommendation must not compare as agreement - but only after looking."""
    rec = _only(tmp_path, [({"TOY": "IM"}, "Use less.", "general")], {"TOY": _result("TOY", "IM", ["PM"])})
    assert rec.provisional_impact == "different_advice"
    assert rec.alternative_text is None and rec.alternative_outcome == "TOY: PM"


def test_a_missing_key_reaches_the_no_result_fallback_row(tmp_path):
    """CPIC's own multi-gene tables carry `No Result` rows; a None key must reach them."""
    recs = [({"TOY": "IM", "TWO": "NF"}, "Standard dose.", "general"),
            ({"TOY": "No Result", "TWO": "NF"}, "Based on TWO alone, standard dose.", "general")]
    two = GeneResult(gene="TWO", status="CALLED", diplotype_resolution="UNIQUE",
                     phenotype_resolution="UNIQUE",
                     diplotypes=[Diplotype(name="*1/*1", allele1="*1", allele2="*1", score=2,
                                           lookup_key="NF")])
    matched = lookup(_guidance(tmp_path, recs), {"TOY": _result("TOY", "IM", [None]), "TWO": two}).matched
    rec = next(m for m in matched if m.text == "Standard dose.")
    assert rec.provisional_impact == "different_advice"
    assert rec.alternative_text == "Based on TWO alone, standard dose."
    assert rec.alternative_outcome == "TOY: no CPIC phenotype"


def test_identical_text_with_a_different_strength_is_same_advice_but_flagged(tmp_path):
    """Inflating a strength change into different advice overstates it; hiding it overstates equivalence."""
    rows = [{"lookupKey": [{"TOY": "IM"}], "text": {"html": "Standard dose."}, "population": "general",
             "classification": {"term": "Strong"}},
            {"lookupKey": [{"TOY": "PM"}], "text": {"html": "Standard dose."}, "population": "general",
             "classification": {"term": "Moderate"}}]
    path = tmp_path / "g.json"
    path.write_text(json.dumps({"guidelines": [{
        "guideline": {"name": "Toy", "relatedGenes": [{"symbol": "TOY"}],
                      "relatedChemicals": [{"name": "toyamide"}]}, "url": None, "citations": [],
        "recommendations": rows}]}))
    rec = next(m for m in lookup(path, {"TOY": _result("TOY", "IM", ["PM"])}).matched
               if m.strength == "Strong")
    assert rec.provisional_impact == "same_advice" and rec.strength_differs
    assert rec.alternative_strength == "Moderate" and rec.alternative_text is None


def test_a_partial_gene_with_no_competing_keys_is_unknown_not_same(tmp_path):
    """An empty set of alternatives is not proof that the advice is unchanged."""
    rec = _only(tmp_path, [({"TOY": "IM"}, "Use less.", "general")], {"TOY": _result("TOY", "IM", [])})
    assert rec.provisional and rec.provisional_impact == "unknown"


def test_several_differing_alternatives_are_marked_as_an_example(tmp_path):
    recs = [({"TOY": "IM"}, "a", "general"), ({"TOY": "PM"}, "b", "general"), ({"TOY": "UM"}, "c", "general")]
    rec = _only(tmp_path, recs, {"TOY": _result("TOY", "IM", ["PM", "UM"])})
    assert rec.provisional_impact == "different_advice" and rec.more_alternatives


def test_truncated_candidate_search_is_unknown_not_same(tmp_path):
    """An incomplete list of competing keys cannot show that every alternative agrees."""
    rec = _only(tmp_path, [({"TOY": "IM"}, "Use less.", "general"), ({"TOY": "PM"}, "Use less.", "general")],
                {"TOY": _result("TOY", "IM", ["PM"], truncated=True)})
    assert rec.provisional_impact == "unknown" and rec.alternative_text is None


def test_non_provisional_recommendation_has_impact_unknown_and_no_alternative(tmp_path):
    rec = _only(tmp_path, [({"TOY": "IM"}, "Use less.", "general")],
                {"TOY": _result("TOY", "IM", [], partial=False)})
    assert not rec.provisional
    assert rec.provisional_impact == "unknown" and rec.alternative_text is None


def test_alternatives_are_compared_within_the_same_population(tmp_path):
    rec = _only(tmp_path, [({"TOY": "IM"}, "Use less.", "general"), ({"TOY": "PM"}, "Use less.", "general"),
                           ({"TOY": "PM"}, "Weight-based dosing.", "pediatrics")],
                {"TOY": _result("TOY", "IM", ["PM"])})
    assert rec.provisional_impact == "same_advice"


def test_two_provisional_genes_are_compared_jointly(tmp_path):
    """Each gene's alternative alone gives the same text; only the combination differs."""
    recs = [({"TOY": "IM", "TWO": "NM"}, "a", "general"), ({"TOY": "PM", "TWO": "NM"}, "a", "general"),
            ({"TOY": "IM", "TWO": "IM"}, "a", "general"), ({"TOY": "PM", "TWO": "IM"}, "b", "general")]
    rec = _only(tmp_path, recs, {"TOY": _result("TOY", "IM", ["PM"]), "TWO": _result("TWO", "NM", ["IM"])})
    assert rec.provisional_impact == "different_advice"
    assert rec.alternative_text == "b" and rec.alternative_outcome == "TOY: PM, TWO: IM"


# --- against the vendored CPIC data, not a toy guideline -------------------------------------
from pathlib import Path  # noqa: E402

CPIC = Path(__file__).resolve().parents[2] / "data/references/pharmcat/cpic_guidance.json"


def _cyp2c19_im_or_pm():
    return GeneResult(gene="CYP2C19", status="CALLED_WITH_MISSING", diplotype_resolution="UNIQUE",
                      phenotype_resolution="PARTIAL", competing_keys=["Poor Metabolizer"],
                      diplotypes=[Diplotype(name="*1/*2", allele1="*1", allele2="*2", score=1,
                                            lookup_key="Intermediate Metabolizer")],
                      messages=["Phenotype only partially resolved: test"])


def test_cpic_ppis_give_the_same_advice_for_cyp2c19_im_and_pm():
    matched = {m.drug: m for m in lookup(CPIC, {"CYP2C19": _cyp2c19_im_or_pm()}).matched}
    for drug in ("omeprazole", "lansoprazole", "pantoprazole", "dexlansoprazole"):
        assert matched[drug].provisional_impact == "same_advice", drug


def test_cpic_clopidogrel_advice_depends_on_cyp2c19_im_or_pm():
    clopidogrel = [m for m in lookup(CPIC, {"CYP2C19": _cyp2c19_im_or_pm()}).matched if m.drug == "clopidogrel"]
    assert clopidogrel and all(m.provisional_impact == "different_advice" for m in clopidogrel)
    assert all("Avoid clopidogrel" in (m.alternative_text or "") for m in clopidogrel)


def test_the_real_fluvastatin_no_result_fallback_is_found():
    """CYP2C9 2.0 or no key, with SLCO1B1 Normal Function: CPIC does give advice for the fallback,
    so claiming it gives none was wrong."""
    c9 = GeneResult(gene="CYP2C9", status="CALLED_WITH_MISSING", diplotype_resolution="UNIQUE",
                    phenotype_resolution="PARTIAL", competing_keys=[None],
                    diplotypes=[Diplotype(name="*1/*2", allele1="*1", allele2="*2", score=1,
                                          lookup_key="2.0")],
                    messages=["Phenotype only partially resolved: test"])
    sl = GeneResult(gene="SLCO1B1", status="CALLED", diplotype_resolution="UNIQUE",
                    phenotype_resolution="UNIQUE",
                    diplotypes=[Diplotype(name="*1/*1", allele1="*1", allele2="*1", score=2,
                                          lookup_key="Normal Function")])
    rec = next(m for m in lookup(CPIC, {"CYP2C9": c9, "SLCO1B1": sl}).matched if m.drug == "fluvastatin")
    assert rec.provisional_impact == "different_advice"
    assert rec.alternative_text and "Based on SLCO1B1 status" in rec.alternative_text


def test_the_real_voriconazole_strength_change_is_surfaced():
    """Normal and Intermediate Metabolizer carry the same text with Strong and Moderate strength."""
    c19 = GeneResult(gene="CYP2C19", status="CALLED_WITH_MISSING", diplotype_resolution="UNIQUE",
                     phenotype_resolution="PARTIAL", competing_keys=["Intermediate Metabolizer"],
                     diplotypes=[Diplotype(name="*1/*1", allele1="*1", allele2="*1", score=2,
                                           lookup_key="Normal Metabolizer")],
                     messages=["Phenotype only partially resolved: test"])
    rec = next(m for m in lookup(CPIC, {"CYP2C19": c19}).matched
               if m.drug == "voriconazole" and m.population == "adults")
    assert rec.provisional_impact == "same_advice" and rec.strength_differs
    assert (rec.strength, rec.alternative_strength) == ("Strong", "Moderate")


def test_a_gene_with_no_usable_result_cannot_drive_a_match(tmp_path):
    """The restriction that one of our own called genes must drive the match is preserved."""
    recs = [({"TOY": "No Result", "TWO": "No Result"}, "Nothing known.", "general")]
    assert lookup(_guidance(tmp_path, recs), {"TOY": _result("TOY", "IM", [])}).matched == []

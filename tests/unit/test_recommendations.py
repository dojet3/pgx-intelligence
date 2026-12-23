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


def test_competing_key_with_no_recommendation_is_different_advice_not_same(tmp_path):
    """Two missing recommendations are not equal advice; absence must not compare as agreement."""
    rec = _only(tmp_path, [({"TOY": "IM"}, "Use less.", "general")], {"TOY": _result("TOY", "IM", ["PM"])})
    assert rec.provisional_impact == "different_advice"
    assert rec.alternative_text is None and rec.alternative_outcome == "TOY: PM"


def test_competing_outcome_without_a_cpic_key_is_different_advice(tmp_path):
    rec = _only(tmp_path, [({"TOY": "IM"}, "Use less.", "general")], {"TOY": _result("TOY", "IM", [None])})
    assert rec.provisional_impact == "different_advice"
    assert rec.alternative_outcome == "TOY: no CPIC phenotype"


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

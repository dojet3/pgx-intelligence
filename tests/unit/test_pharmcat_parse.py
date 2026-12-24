"""Which PharmCAT field is comparable with our diplotype call."""
import json

from pgx.interpretation.pharmcat import parse_report


def _report(tmp_path, gene, source, recommendation=None):
    body = {"pharmcatVersion": "3.4.0", "genes": {gene: {
        "callSource": "MATCHER",
        "sourceDiplotypes": [{"label": x, "phenotypes": ["Indeterminate"]} for x in source]}}}
    if recommendation is not None:
        body["genes"][gene]["recommendationDiplotypes"] = [
            {"label": x, "phenotypes": ["Normal Metabolizer"], "activityScore": "2.0"}
            for x in recommendation]
    path = tmp_path / "report.json"
    path.write_text(json.dumps(body))
    return path


def test_component_haplotypes_are_not_mistaken_for_a_diplotype(tmp_path):
    """PharmCAT reports DPYD's matcher output as two haplotypes and the diplotype CPIC keys on
    separately. Comparing the former against our call reports a disagreement that is not one."""
    path = _report(tmp_path, "DPYD", ["c.1601G>A (*4)", "c.1627A>G (*5)"],
                   ["c.1601G>A (*4)/c.1627A>G (*5)"])
    call = parse_report(path, ["DPYD"]).calls["DPYD"]
    assert call.diplotypes == ["c.1601G>A (*4)/c.1627A>G (*5)"]
    assert call.phenotypes == ["Normal Metabolizer"] and call.activity_scores == ["2.0"]


def test_a_report_without_recommendation_diplotypes_still_parses(tmp_path):
    """Older reports carry only sourceDiplotypes; dropping them would break the cross-check."""
    call = parse_report(_report(tmp_path, "CYP2C19", ["*1/*2"]), ["CYP2C19"]).calls["CYP2C19"]
    assert call.diplotypes == ["*1/*2"] and not call.uncallable


def test_several_recommendation_diplotypes_are_all_kept(tmp_path):
    """SLCO1B1 can stay ambiguous in PharmCAT too, and both candidates must survive."""
    path = _report(tmp_path, "SLCO1B1", ["*1/*15", "*1/*45"], ["*1/*15", "*1/*45"])
    assert parse_report(path, ["SLCO1B1"]).calls["SLCO1B1"].diplotypes == ["*1/*15", "*1/*45"]

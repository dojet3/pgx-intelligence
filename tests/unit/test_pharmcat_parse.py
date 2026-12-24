"""Which PharmCAT field is comparable with our diplotype call."""
import json

import pytest

from pgx.interpretation.pharmcat import PharmcatError, parse_report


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


def test_both_representations_are_preserved(tmp_path):
    """A gene whose CPIC model scores component variants reports them as its matcher output, and
    the diplotype guidance keys on separately. Both are kept: they answer different questions."""
    path = _report(tmp_path, "GENE", ["variant A", "variant B"], ["variant A/variant B"])
    call = parse_report(path, ["GENE"]).calls["GENE"]
    assert call.diplotypes == ["variant A/variant B"]           # comparable with ours
    assert call.source_diplotypes == ["variant A", "variant B"]  # the matcher's own output
    assert call.diplotype_field == "recommendationDiplotypes"
    assert call.phenotypes == ["Normal Metabolizer"] and call.activity_scores == ["2.0"]


def test_an_explicitly_empty_recommendation_list_is_not_filled_from_source(tmp_path):
    """`recommendationDiplotypes: []` says there is no recommendation-level call. Falling back to
    the matcher's component variants would answer a different question and call it agreement."""
    path = _report(tmp_path, "GENE", ["variant A", "variant B"], [])
    call = parse_report(path, ["GENE"]).calls["GENE"]
    assert call.diplotypes == [] and call.diplotype_field == "recommendationDiplotypes"
    assert call.source_diplotypes == ["variant A", "variant B"]
    assert call.uncallable                                       # no comparable call, and said so


def test_a_report_with_no_diplotype_field_at_all_is_rejected(tmp_path):
    """A missing structure is a malformed report, not a biological no-call."""
    path = tmp_path / "report.json"
    path.write_text(json.dumps({"pharmcatVersion": "3.4.0",
                                "genes": {"GENE": {"callSource": "MATCHER"}}}))
    with pytest.raises(PharmcatError, match="neither recommendationDiplotypes"):
        parse_report(path, ["GENE"])


def test_a_diplotype_entry_without_a_label_is_rejected(tmp_path):
    path = tmp_path / "report.json"
    path.write_text(json.dumps({"pharmcatVersion": "3.4.0", "genes": {"GENE": {
        "callSource": "MATCHER", "recommendationDiplotypes": [{"phenotypes": ["x"]}]}}}))
    with pytest.raises(PharmcatError, match="no label"):
        parse_report(path, ["GENE"])


def test_a_diplotype_field_that_is_not_a_list_is_rejected(tmp_path):
    path = tmp_path / "report.json"
    path.write_text(json.dumps({"pharmcatVersion": "3.4.0", "genes": {"GENE": {
        "callSource": "MATCHER", "recommendationDiplotypes": "*1/*2"}}}))
    with pytest.raises(PharmcatError, match="not a list"):
        parse_report(path, ["GENE"])


def test_a_report_without_recommendation_diplotypes_still_parses(tmp_path):
    """Older reports carry only sourceDiplotypes; dropping them would break the cross-check."""
    call = parse_report(_report(tmp_path, "CYP2C19", ["*1/*2"]), ["CYP2C19"]).calls["CYP2C19"]
    assert call.diplotypes == ["*1/*2"] and not call.uncallable
    assert call.diplotype_field == "sourceDiplotypes" and call.source_diplotypes == ["*1/*2"]


def test_several_recommendation_diplotypes_are_all_kept(tmp_path):
    """SLCO1B1 can stay ambiguous in PharmCAT too, and both candidates must survive."""
    path = _report(tmp_path, "SLCO1B1", ["*1/*15", "*1/*45"], ["*1/*15", "*1/*45"])
    assert parse_report(path, ["SLCO1B1"]).calls["SLCO1B1"].diplotypes == ["*1/*15", "*1/*45"]

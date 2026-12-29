"""Which PharmCAT field is comparable with our diplotype call."""
import json
from pathlib import Path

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


def test_a_requested_gene_missing_from_the_report_is_rejected(tmp_path):
    """An empty-but-successful result would let a comparison record "PharmCAT made no call" when
    PharmCAT was never asked, or never answered."""
    path = tmp_path / "report.json"
    path.write_text(json.dumps({"pharmcatVersion": "3.4.0", "genes": {}}))
    with pytest.raises(PharmcatError, match="lacks requested gene"):
        parse_report(path, ["CYP2C9"])


def test_a_report_with_no_genes_object_is_rejected(tmp_path):
    path = tmp_path / "report.json"
    for body in ("[]", json.dumps({"genes": []}), json.dumps({"pharmcatVersion": "3.4.0"})):
        path.write_text(body)
        with pytest.raises(PharmcatError, match="no 'genes' object"):
            parse_report(path, ["CYP2C9"])


def test_a_gene_entry_that_is_not_an_object_is_rejected(tmp_path):
    path = tmp_path / "report.json"
    path.write_text(json.dumps({"pharmcatVersion": "3.4.0", "genes": {"CYP2C9": "*1/*2"}}))
    with pytest.raises(PharmcatError, match="not an object"):
        parse_report(path, ["CYP2C9"])


def test_a_malformed_source_field_is_rejected_even_when_the_recommendation_field_is_valid(tmp_path):
    """Discarding it silently would hide that the report is not what it claims to be."""
    path = tmp_path / "report.json"
    path.write_text(json.dumps({"pharmcatVersion": "3.4.0", "genes": {"CYP2C9": {
        "recommendationDiplotypes": [{"label": "*1/*2"}], "sourceDiplotypes": "not a list"}}}))
    with pytest.raises(PharmcatError, match="sourceDiplotypes is str"):
        parse_report(path, ["CYP2C9"])
    path.write_text(json.dumps({"pharmcatVersion": "3.4.0", "genes": {"CYP2C9": {
        "recommendationDiplotypes": [{"label": "*1/*2"}], "sourceDiplotypes": [{"phenotypes": []}]}}}))
    with pytest.raises(PharmcatError, match="sourceDiplotypes has no label"):
        parse_report(path, ["CYP2C9"])


def test_a_gene_the_caller_did_not_request_is_ignored(tmp_path):
    """Extra genes in the report are not an error; only requested ones are validated."""
    path = tmp_path / "report.json"
    path.write_text(json.dumps({"pharmcatVersion": "3.4.0", "genes": {
        "CYP2C9": {"recommendationDiplotypes": [{"label": "*1/*2"}]},
        "CYP2D6": "whatever PharmCAT put here"}}))
    assert parse_report(path, ["CYP2C9"]).calls["CYP2C9"].diplotypes == ["*1/*2"]


def test_a_malformed_report_becomes_a_technical_failure_on_the_native_path(tmp_path):
    """PharmcatError must be classified, so the optional stage is skipped rather than compared."""
    from pgx.interpretation.pharmcat_native import NativeError, load_native_report
    (tmp_path / "native.report.json").write_text(
        json.dumps({"pharmcatVersion": "3.4.0", "genes": {}}))
    with pytest.raises(NativeError) as e:
        load_native_report(tmp_path, ["CYP2C9"])
    assert e.value.kind == "malformed_output" and "CYP2C9" in str(e.value)


def test_a_numeric_zero_activity_score_survives_parsing_and_comparison(tmp_path):
    """0 is a real CPIC activity score and a falsy value. The parser dropped it before the
    comparison's normaliser could see it, so a true agreement read as NOT_COMPARABLE."""
    import sys

    from pgx.interpretation.pharmcat import PharmcatResult

    path = tmp_path / "report.json"
    path.write_text(json.dumps({"pharmcatVersion": "3.4.0", "genes": {"CYP2C9": {
        "callSource": "MATCHER",
        "recommendationDiplotypes": [{"label": "*2/*3", "phenotypes": ["Poor Metabolizer"],
                                      "activityScore": 0}]}}}))
    call = parse_report(path, ["CYP2C9"]).calls["CYP2C9"]
    assert call.activity_scores == ["0"]
    assert call.per_diplotype["*2/*3"]["activity_score"] == "0"

    sys.path.insert(0, str(Path(__file__).parent))
    from test_native_crosscheck import compare, findings, gene
    ours = gene("CYP2C9", ["*2/*3"], "Poor Metabolizer")
    ours.activity_scores = ["0.0"]
    native = PharmcatResult(available=True, version="3.4.0", calls={"CYP2C9": call})
    item = compare(findings([ours]), native, {}).genes[0]
    assert item.activity_score_agreement == "AGREE"
    assert item.ours_activity_score == "0.0" and item.native_activity_scores == ["0"]


def test_a_missing_activity_score_is_still_absent(tmp_path):
    """Testing for presence must not turn an absent score into a present one."""
    path = tmp_path / "report.json"
    path.write_text(json.dumps({"pharmcatVersion": "3.4.0", "genes": {"TPMT": {
        "callSource": "MATCHER",
        "recommendationDiplotypes": [{"label": "*1/*1", "phenotypes": ["Normal Metabolizer"]}]}}}))
    call = parse_report(path, ["TPMT"]).calls["TPMT"]
    assert call.activity_scores == [] and call.per_diplotype["*1/*1"]["activity_score"] is None

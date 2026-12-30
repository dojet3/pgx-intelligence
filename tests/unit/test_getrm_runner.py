"""The GeT-RM runner's own guards.

Every test here defends one boundary: a technical failure must never be recorded as a biological
statement. Unusable findings, findings for another sample, an unpublished run and a failed sample
all have to stay out of the verdicts rather than appear as this pipeline declining to call.
"""
from __future__ import annotations

import copy
import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
_spec = importlib.util.spec_from_file_location("run_getrm", ROOT / "scripts/run_getrm.py")
assert _spec and _spec.loader
run_getrm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(run_getrm)

FindingsError = run_getrm.FindingsError
GENES = run_getrm.GENES


def findings_for(sample: str = "NA18564", **overrides) -> dict:
    """A minimally complete findings document: every panel gene with a status."""
    genes = [{"gene": g, "status": "NO_CALL", "diplotypes": []} for g in GENES]
    return {"sample": sample, "genes": genes, **overrides}


def test_a_complete_record_passes():
    body = findings_for()
    assert run_getrm.validate_findings(body, "NA18564") is body


@pytest.mark.parametrize(
    ("body", "match"),
    [
        ({}, "no sample field"),
        ([], "not an object"),
        ({"sample": "NA18992", "genes": [{"gene": g, "status": "NO_CALL"} for g in GENES]},
         "expected findings for NA18564"),
        ({"sample": "NA18564"}, "no gene records"),
        ({"sample": "NA18564", "genes": []}, "no gene records"),
    ],
)
def test_unusable_findings_are_rejected(body, match):
    with pytest.raises(FindingsError, match=match):
        run_getrm.validate_findings(body, "NA18564")


def test_findings_for_another_sample_are_rejected():
    """Reproduces the case the review found: a run of one sample compared as another."""
    with pytest.raises(FindingsError, match="expected findings for NA18564"):
        run_getrm.validate_findings(findings_for("NA19819"), "NA18564")


def test_a_duplicated_gene_record_is_rejected():
    body = findings_for()
    body["genes"].append({"gene": "CYP2C9", "status": "CALLED", "diplotypes": ["*1/*1"]})
    with pytest.raises(FindingsError, match="duplicate gene records"):
        run_getrm.validate_findings(body, "NA18564")


def test_a_missing_gene_record_is_rejected():
    body = findings_for()
    body["genes"] = [g for g in body["genes"] if g["gene"] != "TPMT"]
    with pytest.raises(FindingsError, match="no record for"):
        run_getrm.validate_findings(body, "NA18564")


@pytest.mark.parametrize(
    "record",
    [
        {"gene": "CYP2C9", "status": None, "diplotypes": []},
        {"gene": "CYP2C9", "status": "", "diplotypes": []},
        {"gene": "CYP2C9", "status": "CALLED", "diplotypes": []},       # called with nothing
        {"gene": "CYP2C9", "status": "NO_CALL", "diplotypes": "*1/*1"},  # not a list
    ],
)
def test_an_inconsistent_call_is_rejected(record):
    body = findings_for()
    body["genes"] = [record if g["gene"] == "CYP2C9" else g for g in body["genes"]]
    with pytest.raises(FindingsError):
        run_getrm.validate_findings(body, "NA18564")


def test_an_empty_report_cannot_become_an_abstention():
    """`verdicts_for({}, ...)` previously returned ABSTAIN with status None for every gene."""
    truth = {"CYP2C9": run_getrm.TruthValue(
        gene="CYP2C9", kind="star", raw="*1/*1", comparable="*1/*1")}
    with pytest.raises(FindingsError):
        run_getrm.verdicts_for({}, truth, "NA18564")


def test_a_genuine_no_call_is_still_an_abstention():
    """The distinction only works if a real run that declined to call still reports ABSTAIN."""
    truth = {"CYP2C9": run_getrm.TruthValue(
        gene="CYP2C9", kind="star", raw="*1/*1", comparable="*1/*1")}
    out = run_getrm.verdicts_for(findings_for(), truth, "NA18564")
    assert out["CYP2C9"]["verdict"] == "ABSTAIN"
    assert out["CYP2C9"]["status"] == "NO_CALL"


def test_tally_excludes_a_failed_sample():
    """Direct regression cover: a failed run contributes no counts at all."""
    ran = {"sample": "A", "verdicts": {g: {"verdict": "AGREE"} for g in GENES}}
    failed = {"sample": "B", "error": "could not fetch the PGx subset",
              "verdicts": {g: {"verdict": "ABSTAIN"} for g in GENES}}
    counts = run_getrm.tally([ran, failed])
    for gene in GENES:
        assert counts[gene]["AGREE"] == 1
        assert counts[gene]["ABSTAIN"] == 0


def test_reuse_requires_a_published_run(tmp_path):
    """No LATEST pointer means no completed run; a stray findings.json must not stand in for one."""
    work = tmp_path / "NA18564"
    stray = work / "runs" / "NA18564" / "runs" / "20260101T000000Z-aaaaaa"
    stray.mkdir(parents=True)
    (stray / "findings.json").write_text('{"sample": "NA18564", "genes": []}')
    record = run_getrm.reuse("NA18564", "https://example.invalid/NA18564.final.cram", work)
    assert "error" in record
    assert "findings" not in record


# --- per-position genotypes for a variant gene ---------------------------------------------------
#
# Every case below runs against real pipeline output (tests/fixtures/NA18564_04_targets.json, the
# 04_targets.json of an actual run reduced to three genes), not a hand-written structure, because
# the defect these cover was a mismatch between what the pipeline writes and what the comparison
# read.

TARGETS = json.loads((ROOT / "tests/fixtures/NA18564_04_targets.json").read_text())


def a_call(gene: str, rsid: str) -> dict:
    return next(c for c in TARGETS["genes"][gene]["calls"] if c["rsid"] == rsid)


def test_an_observed_variant_is_read_from_the_target_calls():
    assert run_getrm.our_variant_genotype(TARGETS, "VKORC1", "rs9923231") == (["T/T"], "OBSERVED")


def test_an_observed_reference_call_is_a_call_not_an_abstention():
    """REF_CALL is filtered out of evidence_variants, which is why reading that list reported a
    homozygous reference genotype as no call. A hundred of the table's 363 samples are exactly
    this case for VKORC1."""
    call = a_call("CYP2C19", "rs12248560")
    assert call["source"] == "REF_CALL"
    assert run_getrm.our_variant_genotype(TARGETS, "CYP2C19", "rs12248560") == (["C/C"], "REF_CALL")


def test_a_policy_inferred_reference_is_a_call_and_says_so():
    """INFERRED_REF is this pipeline's own policy - absent from the VCF, inside a callable region.
    It counts as a call, and the source travels with it so a reader can tell it from an observed
    reference."""
    call = a_call("CYP2C19", "rs55752064")
    assert call["source"] == "INFERRED_REF" and call["ref"] == "T"
    genotype, source = run_getrm.our_variant_genotype(TARGETS, "CYP2C19", "rs55752064")
    assert (genotype, source) == (["T/T"], "INFERRED_REF")
    assert "policy" in run_getrm.CALLED_SOURCES[source]


def test_a_qc_failed_position_yields_no_call():
    call = a_call("SLCO1B1", "rs71581941")
    assert call["source"] == "FAILED_QC"
    assert run_getrm.our_variant_genotype(TARGETS, "SLCO1B1", "rs71581941") == ([], "FAILED_QC")


def test_an_absent_position_is_never_assumed_to_be_reference():
    """The failure this whole comparison is built to avoid: no record is not a reference genotype."""
    assert run_getrm.our_variant_genotype(TARGETS, "VKORC1", "rs00000000") == ([], None)
    assert run_getrm.our_variant_genotype(TARGETS, "TPMT", "rs9923231") == ([], None)


@pytest.mark.parametrize(
    ("source", "alleles", "expected"),
    [
        ("REF_CALL", ["C", "C"], ["C/C"]),          # the 100-sample case
        ("OBSERVED", ["C", "T"], ["C/T"]),          # heterozygous
        ("OBSERVED", ["T", "C"], ["C/T"]),          # unordered
        ("OBSERVED", ["T", "T"], ["T/T"]),          # homozygous alternate
        ("INFERRED_REF", ["C", "C"], ["C/C"]),
        ("MISSING", ["C", "C"], []),
        ("FAILED_QC", ["C", "T"], []),
        ("UNVERIFIED", ["C", "T"], []),
        ("AMBIGUOUS", ["C", "T"], []),
    ],
)
def test_each_source_and_genotype_combination(source, alleles, expected):
    targets = copy.deepcopy(TARGETS)
    for call in targets["genes"]["VKORC1"]["calls"]:
        if call["rsid"] == "rs9923231":
            call.update(source=source, alleles=alleles)
    assert run_getrm.our_variant_genotype(targets, "VKORC1", "rs9923231")[0] == expected


def test_a_homozygous_reference_sample_agrees_with_a_gg_consensus():
    """End to end for the missed case: consensus GG normalises to C/C and our REF_CALL matches."""
    targets = copy.deepcopy(TARGETS)
    for call in targets["genes"]["VKORC1"]["calls"]:
        if call["rsid"] == "rs9923231":
            call.update(source="REF_CALL", alleles=["C", "C"])
    truth = {"VKORC1": run_getrm.TruthValue(
        gene="VKORC1", kind="variant", raw="GG", comparable="C/C", rsid="rs9923231")}
    out = run_getrm.verdicts_for(findings_for(), truth, "NA18564", targets=targets)["VKORC1"]
    assert out["verdict"] == "AGREE"
    assert out["ours"] == ["C/C"]
    assert out["our_evidence_source"] == "REF_CALL"


def test_comparing_a_variant_gene_without_target_calls_is_a_failure_not_an_abstention():
    """Rather than silently reporting no call because the per-position data was not supplied."""
    truth = {"VKORC1": run_getrm.TruthValue(
        gene="VKORC1", kind="variant", raw="GG", comparable="C/C", rsid="rs9923231")}
    with pytest.raises(FindingsError, match="per-position target calls"):
        run_getrm.verdicts_for(findings_for(), truth, "NA18564", targets=None)


# --- malformed findings at the sample boundary ---------------------------------------------------

@pytest.mark.parametrize(
    ("status", "extra", "match"),
    [
        ("CALLED_WITH_MISSING", {}, "no diplotypes field"),
        ("NO_CALL", {}, "no diplotypes field"),
        ("AMBIGUOUS", {}, "no diplotypes field"),
        ("NO_CALL", {"diplotypes": ["*1/*1"]}, "NO_CALL yet carries"),
        ("TOTALLY_BOGUS", {"diplotypes": ["*1/*1"]}, "matcher does not produce"),
        ("CALLED", {"diplotypes": [{"not": "a name"}]}, "not a name"),
        ("CALLED", {"diplotypes": ["  "]}, "not a name"),
        ("CALLED", {"diplotypes": "*1/*1"}, "not a list"),
        ("CALLED", {"diplotypes": []}, "CALLED with no diplotype"),
        ("AMBIGUOUS", {"diplotypes": []}, "AMBIGUOUS with no diplotype"),
    ],
)
def test_an_inconsistent_status_and_diplotype_pair_is_rejected(status, extra, match):
    """Each of these was reproduced by the review as a verdict - ABSTAIN or, worse, AGREE."""
    body = findings_for()
    body["genes"] = [{"gene": "CYP2C9", "status": status, **extra} if g["gene"] == "CYP2C9" else g
                     for g in body["genes"]]
    with pytest.raises(FindingsError, match=match):
        run_getrm.validate_findings(body, "NA18564")


@pytest.mark.parametrize("status", sorted(run_getrm.MATCHER_STATUSES))
def test_every_status_the_matcher_produces_is_accepted(status):
    diplotypes = [] if status == "NO_CALL" else ["*1/*1"]
    body = findings_for()
    body["genes"] = [{"gene": "CYP2C9", "status": status, "diplotypes": diplotypes}
                     if g["gene"] == "CYP2C9" else g for g in body["genes"]]
    assert run_getrm.validate_findings(body, "NA18564") is body


def test_malformed_json_is_recorded_against_one_sample(tmp_path):
    """A bad file must fail its own sample, not abort the samples that ran correctly."""
    run_dir = tmp_path / "20260101T000000Z-aaaaaa"
    run_dir.mkdir(parents=True)
    (run_dir / "findings.json").write_text("{not json")
    (run_dir / "04_targets.json").write_text("{}")
    with pytest.raises(FindingsError, match="not valid JSON"):
        run_getrm.load_run(run_dir, "NA18564")


def test_a_run_missing_its_target_calls_is_a_failure(tmp_path):
    run_dir = tmp_path / "20260101T000000Z-aaaaaa"
    run_dir.mkdir(parents=True)
    (run_dir / "findings.json").write_text('{"sample": "NA18564", "genes": []}')
    with pytest.raises(FindingsError, match="no 04_targets.json"):
        run_getrm.load_run(run_dir, "NA18564")


# --- the targets report as a second data boundary -------------------------------------------------
#
# The per-position comparison introduced a second report to trust. These cover its validation; each
# case below was reproduced as a verdict before the check existed.

VKORC1_TRUTH = {"VKORC1": run_getrm.TruthValue(
    gene="VKORC1", kind="variant", raw="GG", comparable="C/C", rsid="rs9923231")}


def targets_with(source: str, alleles: list | None = None, sample: str = "NA18564") -> dict:
    out = copy.deepcopy(TARGETS)
    out["sample"] = sample
    for call in out["genes"]["VKORC1"]["calls"]:
        if call["rsid"] == "rs9923231":
            call["source"] = source
            if alleles is not None:
                call["alleles"] = alleles
    return out


def test_targets_for_another_sample_are_rejected():
    """The worst of the reproduced cases: one sample's findings against another's positions
    produced AGREE whenever the genotypes happened to coincide."""
    with pytest.raises(FindingsError, match="expected target calls for NA18564, found NA19819"):
        run_getrm.verdicts_for(findings_for(), VKORC1_TRUTH, "NA18564",
                               targets=targets_with("REF_CALL", ["C", "C"], sample="NA19819"))


@pytest.mark.parametrize(
    ("targets", "match"),
    [
        ({}, "no sample field"),
        ([], "not an object"),
        ({"sample": "NA18564"}, "no genes object"),
        ({"sample": "NA18564", "genes": []}, "no genes object"),
        ({"sample": "NA18564", "genes": {}}, "no record for VKORC1"),
        ({"sample": "NA18564", "genes": {"VKORC1": {}}}, "not a list"),
        ({"sample": "NA18564", "genes": {"VKORC1": {"calls": "x"}}}, "not a list"),
    ],
)
def test_a_malformed_targets_report_is_rejected(targets, match):
    with pytest.raises(FindingsError, match=match):
        run_getrm.validate_targets(targets, "NA18564", {"VKORC1": "rs9923231"})


def test_a_missing_required_position_is_a_report_failure_not_an_abstention():
    """An empty calls list is a broken report; reporting ABSTAIN would read it as a no-call."""
    targets = copy.deepcopy(TARGETS)
    targets["genes"]["VKORC1"]["calls"] = []
    with pytest.raises(FindingsError, match="name rs9923231 0 times"):
        run_getrm.validate_targets(targets, "NA18564", {"VKORC1": "rs9923231"})


def test_a_duplicated_required_position_is_rejected():
    """Previously the first match was taken silently, with no way to know the two disagreed."""
    targets = copy.deepcopy(TARGETS)
    targets["genes"]["VKORC1"]["calls"].append(
        dict(targets["genes"]["VKORC1"]["calls"][0], alleles=["C", "C"]))
    with pytest.raises(FindingsError, match="name rs9923231 2 times"):
        run_getrm.validate_targets(targets, "NA18564", {"VKORC1": "rs9923231"})


def test_positions_without_an_rsid_may_repeat():
    """Real reports carry several calls with rsid null; only the needed rsID must be unique."""
    targets = copy.deepcopy(TARGETS)
    targets["genes"]["VKORC1"]["calls"] += [
        {"rsid": None, "source": "REF_CALL", "alleles": ["A", "A"]},
        {"rsid": None, "source": "REF_CALL", "alleles": ["G", "G"]},
    ]
    assert run_getrm.validate_targets(targets, "NA18564", {"VKORC1": "rs9923231"}) is targets


@pytest.mark.parametrize(
    ("source", "alleles", "match"),
    [
        ("OBSERVED", ["T"], "not a pair of bases"),
        ("REF_CALL", ["C", "C", "C"], "not a pair of bases"),
        ("INFERRED_REF", "CC", "not a pair of bases"),
        ("OBSERVED", ["C", ""], "not a pair of bases"),
        ("OBSERVED", ["C", None], "not a pair of bases"),
    ],
)
def test_a_call_claiming_a_genotype_must_carry_one(source, alleles, match):
    with pytest.raises(FindingsError, match=match):
        run_getrm.validate_targets(targets_with(source, alleles), "NA18564",
                                   {"VKORC1": "rs9923231"})


@pytest.mark.parametrize("source", ["MISSING", "FAILED_QC", "UNVERIFIED", "AMBIGUOUS"])
def test_an_examined_position_with_no_genotype_is_valid_and_abstains(source):
    """These are results, not malformed reports: the position was examined and yielded nothing."""
    targets = targets_with(source, ["C", "C"])
    assert run_getrm.validate_targets(targets, "NA18564", {"VKORC1": "rs9923231"}) is targets
    out = run_getrm.verdicts_for(findings_for(), VKORC1_TRUTH, "NA18564", targets=targets)["VKORC1"]
    assert out["verdict"] == "ABSTAIN"
    assert out["ours"] == []
    assert out["our_evidence_source"] == source


@pytest.mark.parametrize("source", [None, "", 7, []])
def test_a_call_without_a_usable_source_is_rejected(source):
    targets = copy.deepcopy(TARGETS)
    for call in targets["genes"]["VKORC1"]["calls"]:
        if call["rsid"] == "rs9923231":
            call["source"] = source
    with pytest.raises(FindingsError, match="does not produce"):
        run_getrm.validate_targets(targets, "NA18564", {"VKORC1": "rs9923231"})


@pytest.mark.parametrize(("source", "alleles", "verdict"), [
    ("OBSERVED", ["T", "T"], "DISAGREE"),
    ("REF_CALL", ["C", "C"], "AGREE"),
    ("INFERRED_REF", ["C", "C"], "AGREE"),
])
def test_valid_sources_keep_their_existing_behaviour(source, alleles, verdict):
    out = run_getrm.verdicts_for(findings_for(), VKORC1_TRUTH, "NA18564",
                                 targets=targets_with(source, alleles))["VKORC1"]
    assert out["verdict"] == verdict
    assert out["our_evidence_source"] == source


@pytest.mark.parametrize("status", [[], {}, 7, None])
def test_a_status_of_the_wrong_type_is_rejected_not_raised(status):
    """`status: []` raised TypeError out of the membership test, ending the whole run."""
    body = findings_for()
    body["genes"] = [{"gene": "CYP2C9", "status": status, "diplotypes": []}
                     if g["gene"] == "CYP2C9" else g for g in body["genes"]]
    with pytest.raises(FindingsError, match="matcher does not produce"):
        run_getrm.validate_findings(body, "NA18564")


# --- the reader's assumptions, pinned at the boundary ---------------------------------------------


def test_the_called_sources_are_real_pipeline_sources():
    """CALLED_SOURCES is a subset of what pgx.targets defines, so the two cannot drift apart."""
    from pgx.targets import SOURCES

    assert set(run_getrm.CALLED_SOURCES) <= set(SOURCES)
    assert set(SOURCES) == run_getrm.KNOWN_SOURCES


@pytest.mark.parametrize("source", ["REF_CAL", "ref_call", "   ", "OBSERVED ", "REFERENCE", "null"])
def test_a_source_the_pipeline_does_not_produce_is_rejected(source):
    """A near-miss such as REF_CAL fell through to no-call, reading a corrupt report as an
    abstention rather than as the broken report it is."""
    with pytest.raises(FindingsError, match="does not produce"):
        run_getrm.validate_targets(targets_with(source, ["C", "C"]), "NA18564",
                                   {"VKORC1": "rs9923231"})


@pytest.mark.parametrize("entry", [None, "rs9923231", 7, ["rs9923231"]])
def test_a_target_entry_that_is_not_an_object_is_rejected(entry):
    """The reader reads fields off each entry; a null before the required call raised
    AttributeError out of it."""
    targets = copy.deepcopy(TARGETS)
    targets["genes"]["VKORC1"]["calls"].insert(0, entry)
    with pytest.raises(FindingsError, match="not an object"):
        run_getrm.validate_targets(targets, "NA18564", {"VKORC1": "rs9923231"})


@pytest.mark.parametrize("gene", [["CYP2C19"], {"gene": "CYP2C19"}, 7, None, "", "  "])
def test_a_gene_name_that_is_not_a_string_is_rejected(gene):
    """`["CYP2C19"]` is unhashable and raised TypeError when used as a dictionary key."""
    body = findings_for()
    body["genes"] = [{"gene": gene, "status": "NO_CALL", "diplotypes": []}, *body["genes"][1:]]
    with pytest.raises(FindingsError, match="not a gene name|not an object"):
        run_getrm.validate_findings(body, "NA18564")


@pytest.mark.parametrize("alleles", [["C/", "C"], ["C ", "C"], ["C,", "C"], ["/", "C"],
                                     ["C/C", "C"], ["c", "C"], ["C*", "C"], ["-", "C"]])
def test_an_allele_that_is_not_a_run_of_bases_is_rejected(alleles):
    """`["C/", "C"]` was joined into "C/C/", which the diplotype comparison then read as a match
    for "C/C" because it splits on "/" and drops the empty component. A malformed report produced
    agreement, which is the worst way for any of this to fail."""
    with pytest.raises(FindingsError, match="not a pair of bases"):
        run_getrm.validate_targets(targets_with("REF_CALL", alleles), "NA18564",
                                   {"VKORC1": "rs9923231"})


def test_the_malformed_allele_no_longer_reaches_a_verdict():
    """End to end for the case above: it must fail, not agree."""
    with pytest.raises(FindingsError):
        run_getrm.verdicts_for(findings_for(), VKORC1_TRUTH, "NA18564",
                               targets=targets_with("REF_CALL", ["C/", "C"]))


@pytest.mark.parametrize("alleles", [["C", "C"], ["C", "T"], ["CTT", "C"], ["C", "CTT"], ["N", "C"]])
def test_real_allele_representations_are_accepted(alleles):
    """Including multi-base alleles: an indel is a run of bases, not a single one."""
    targets = targets_with("OBSERVED", alleles)
    assert run_getrm.validate_targets(targets, "NA18564", {"VKORC1": "rs9923231"}) is targets
    genotype, _ = run_getrm.our_variant_genotype(targets, "VKORC1", "rs9923231")
    assert genotype == ["/".join(sorted(alleles))]


# --- syntax, where a malformed value could still compare equal ------------------------------------


@pytest.mark.parametrize("allele", ["C\n", "C\r", "C\t", "C\n\n", "\nC"])
def test_whitespace_in_an_allele_is_rejected(allele):
    """`re.match` with `$` also matches before a trailing newline, so "C\\n" passed and was joined
    into "C/C\\n" - which compared equal to "C/C" once the comparison split on "/"."""
    with pytest.raises(FindingsError, match="not a pair of bases"):
        run_getrm.validate_targets(targets_with("REF_CALL", [allele, "C"]), "NA18564",
                                   {"VKORC1": "rs9923231"})


def test_a_newline_allele_no_longer_reaches_a_verdict():
    with pytest.raises(FindingsError):
        run_getrm.verdicts_for(findings_for(), VKORC1_TRUTH, "NA18564",
                               targets=targets_with("REF_CALL", ["C\n", "C"]))


@pytest.mark.parametrize("diplotype", ["*2/*3/", "*2//*3", "/*2/*3", "*2/*3/ ", "*2", "*2/",
                                       "/*2", "*1/*2/*3", "*2 / *3 /", "/"])
def test_a_malformed_diplotype_is_rejected(diplotype):
    """"*2/*3/" and "*2//*3" both compared equal to "*2/*3", because the comparison splits on "/"
    and drops empty parts. The same hazard as the allele case, on the star path."""
    body = findings_for()
    body["genes"] = [{"gene": "CYP2C9", "status": "CALLED", "diplotypes": [diplotype]}
                     if g["gene"] == "CYP2C9" else g for g in body["genes"]]
    with pytest.raises(FindingsError, match="not two allele names"):
        run_getrm.validate_findings(body, "NA18564")


@pytest.mark.parametrize("diplotype", [
    "*1/*1", "*1/*15", "*3/*4", "*1/*45.001",
    "rs9923231 reference (C)/rs9923231 variant (T)",   # a genotype-only gene's description
])
def test_every_diplotype_the_matcher_produces_is_accepted(diplotype):
    """Taken from real findings, the genotype-only representation included."""
    body = findings_for()
    body["genes"] = [{"gene": "CYP2C9", "status": "CALLED", "diplotypes": [diplotype]}
                     if g["gene"] == "CYP2C9" else g for g in body["genes"]]
    assert run_getrm.validate_findings(body, "NA18564") is body


def test_the_consensus_parser_is_not_subject_to_our_diplotype_rule():
    """GeT-RM publishes forms of its own - parenthesised alleles, legacy names - and those are
    parsed from the table, not produced by our matcher. Validating them against our rule would
    reject the reference this comparison exists to use."""
    from pgx.getrm import compare_call, normalise_diplotype

    assert normalise_diplotype("(*2)/*3") == ("(*2)", "*3")
    qualified = run_getrm.TruthValue(
        gene="CYP4F2", kind="star", raw="(*2)/*3", comparable="(*2)/*3")
    assert compare_call(["*2/*3"], qualified) == "UNCERTAIN_TRUTH"
    legacy = run_getrm.TruthValue(gene="SLCO1B1", kind="star", raw="*1B/*1B", comparable="*1B/*1B")
    assert compare_call(["*37/*37"], legacy) == "DISAGREE"

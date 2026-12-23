"""Stage 6 matcher on a toy gene with three defining positions.

TOY gene definition (ref genome = *1):
    pos    100  200  300
    *1     A    C    G      (reference)
    *2     T    .    .      ('.' = reference base)
    *3     T    T    .
    *4     .    .    S      (IUPAC S = C or G -> matches G and C)
"""
import json

from pgx.interpretation.matcher import GeneDefinition, match_gene, short_name
from pgx.targets import GeneTargets, PositionCall

TRANSLATION = {
    "gene": "TOY", "suballelesMap": {"*3.002": "*3"},
    "variants": [{"position": 100, "ref": "A", "alts": ["T"]},
                 {"position": 200, "ref": "C", "alts": ["T"]},
                 {"position": 300, "ref": "G", "alts": ["C"]}],
    "namedAlleles": [
        {"name": "*1", "alleles": ["A", "C", "G"], "reference": True, "score": 3},
        {"name": "*2", "alleles": ["T", None, None], "reference": False, "score": 1},
        {"name": "*3", "alleles": ["T", "T", None], "reference": False, "score": 2},
        {"name": "*4", "alleles": [None, None, "C"], "reference": False, "score": 1},
    ],
}
PHENO = {"haplotypes": {"*1": "Normal function", "*2": "No function", "*3": "No function",
                        "*4": "Decreased function"},
         "diplotypes": [
             {"diplotypekey": {"*1": 2}, "phenotype": "Normal Metabolizer", "lookupkey": "NM"},
             {"diplotypekey": {"*1": 1, "*2": 1}, "phenotype": "Intermediate Metabolizer", "lookupkey": "IM"},
             {"diplotypekey": {"*1": 1, "*3": 1}, "phenotype": "Intermediate Metabolizer", "lookupkey": "IM"},
             {"diplotypekey": {"*2": 2}, "phenotype": "Poor Metabolizer", "lookupkey": "PM"}]}


def _targets(g100, g200, g300):
    calls = []
    for pos, ref, alt, g in ((100, "A", "T", g100), (200, "C", "T", g200), (300, "G", "C", g300)):
        if g is None:
            calls.append(PositionCall(gene="TOY", chrom="chr1", position=pos, rsid=None, ref=ref,
                                      alts=[alt], source="MISSING"))
        else:
            calls.append(PositionCall(gene="TOY", chrom="chr1", position=pos, rsid=None, ref=ref,
                                      alts=[alt], source="OBSERVED", alleles=list(g)))
    return GeneTargets(gene="TOY", positions=3, counts={}, calls=calls)


DEFN = GeneDefinition(TRANSLATION, PHENO)


def test_reference():
    r = match_gene(DEFN, _targets("AA", "CC", "GG"))
    assert [d.name for d in r.diplotypes] == ["*1/*1"] and r.status == "CALLED"
    assert r.diplotypes[0].phenotype == "Normal Metabolizer"


def test_single_het():
    r = match_gene(DEFN, _targets("AT", "CC", "GG"))
    assert [d.name for d in r.diplotypes] == ["*1/*2"]
    assert r.diplotypes[0].function2 == "No function"


def test_phasing_prefers_more_specific_allele():
    # two hets: cis = *1/*3 (score 3+2), trans = *2 + (200T alone matches nothing) -> invalid
    r = match_gene(DEFN, _targets("AT", "CT", "GG"))
    assert [d.name for d in r.diplotypes] == ["*1/*3"]
    assert r.heterozygous_positions == 2


def test_missing_positions_are_wildcards_but_reported():
    r = match_gene(DEFN, _targets("AT", None, "GG"), max_missing_fraction=0.5)
    assert r.status in ("CALLED_WITH_MISSING", "AMBIGUOUS")
    assert 200 in r.missing_positions
    assert "*3" in r.alleles_not_excluded or "*1/*3" in [d.name for d in r.diplotypes]


def test_too_many_missing_is_no_call():
    r = match_gene(DEFN, _targets("AT", None, None), max_missing_fraction=0.5)
    assert r.status == "NO_CALL" and not r.diplotypes


def test_novel_allele_is_no_call():
    # 200T without 100T is not in any definition
    r = match_gene(DEFN, _targets("AA", "TT", "GG"))
    assert r.status == "NO_CALL"


def test_short_name():
    assert short_name("rs9923231 reference (C)/rs9923231 variant (T)") == "rs9923231 C/T"
    assert short_name("*1/*2") == "*1/*2"


# ---- uncertainty semantics (PR #3 follow-up) -------------------------------------
from pgx.evidence import integrate  # noqa: E402
from pgx.interpretation.recommendations import DrugGuidance, gene_keys  # noqa: E402


def _defn(pheno):
    return GeneDefinition(TRANSLATION, pheno)


def test_missing_phenotype_is_unknown_not_unique():
    pheno = {"haplotypes": PHENO["haplotypes"], "diplotypes": []}          # nothing assigned
    r = match_gene(_defn(pheno), _targets("AT", "CC", "GG"))
    assert [d.name for d in r.diplotypes] == ["*1/*2"]
    assert r.phenotype_resolution == "UNKNOWN"
    assert gene_keys({"TOY": r})["TOY"] is None                           # no guidance


def test_compatible_candidate_with_other_outcome_makes_phenotype_partial():
    # position 300 missing: *4 cannot be excluded on the *1 haplotype; *2/*4 has a different outcome
    r = match_gene(DEFN, _targets("AT", "CC", None), max_missing_fraction=0.5)
    assert [d.name for d in r.diplotypes] == ["*1/*2"]                  # preferred diplotype kept
    assert r.phenotype_resolution == "PARTIAL"
    assert any(c.startswith("*2/*4") for c in r.competing_outcomes)
    assert gene_keys({"TOY": r})["TOY"] == "IM"                           # usable, but provisional


def test_activity_scores_are_preserved_not_picked():
    pheno = {"haplotypes": PHENO["haplotypes"], "diplotypes": [
        {"diplotypekey": {"*1": 1, "*3": 1}, "phenotype": "Intermediate Metabolizer", "lookupkey": "1.0",
         "activityScore": "1.0"},
        {"diplotypekey": {"*1": 1, "*2": 1}, "phenotype": "Intermediate Metabolizer", "lookupkey": "1.5",
         "activityScore": "1.5"}]}
    defn = _defn(pheno)
    r = match_gene(defn, _targets("AT", "CC", "GG"))
    r.diplotypes = r.diplotypes + match_gene(defn, _targets("AT", "CT", "GG")).diplotypes   # two candidates
    r.activity_scores = sorted({d.activity_score for d in r.diplotypes})
    assert r.activity_scores == ["1.0", "1.5"]
    assert gene_keys({"TOY": r})["TOY"] is None                           # ambiguous lookup key
    t = _targets("AT", "CC", "GG")
    f = integrate("S", type("T", (), {"genes": {"TOY": t}})(), {"TOY": r}, {}, None, DrugGuidance(), {}, {})
    assert f.genes[0].activity_score is None and f.genes[0].activity_scores == ["1.0", "1.5"]


def test_partial_phenotype_gives_provisional_guidance(tmp_path):
    from pgx.interpretation.recommendations import lookup
    g = {"guidelines": [{"guideline": {"name": "Toy guideline", "source": "CPIC",
                                       "relatedGenes": [{"symbol": "TOY"}],
                                       "relatedChemicals": [{"name": "toyamide"}]},
                         "url": None, "citations": [],
                         "recommendations": [{"lookupKey": [{"TOY": "IM"}], "text": {"html": "Use less."},
                                              "population": "general", "classification": {"term": "Strong"}}]}]}
    p = tmp_path / "g.json"
    p.write_text(json.dumps(g))
    partial = match_gene(DEFN, _targets("AT", "CC", None), max_missing_fraction=0.5)
    full = match_gene(DEFN, _targets("AT", "CC", "GG"))
    assert lookup(p, {"TOY": partial}).matched[0].provisional is True
    assert lookup(p, {"TOY": full}).matched[0].provisional is False


# --- v0.2.0 Task 2.1: positions that would resolve an open result ------------------------------

def test_missing_position_that_separates_outcomes_is_listed():
    """*1/*2 (IM) and *2/*4 (no CPIC phenotype) differ only at the missing position 300."""
    r = match_gene(DEFN, _targets("AT", "CC", None), max_missing_fraction=0.5)
    assert [p.position for p in r.resolving_positions] == [300]
    pos = r.resolving_positions[0]
    assert pos.source == "MISSING"
    assert pos.outcomes_by_genotype == {"C/C": ["no known diplotype fits"],
                                        "C/G": ["no CPIC phenotype"],
                                        "G/G": ["Intermediate Metabolizer"]}
    assert pos.resolves_fully


def test_missing_position_that_separates_only_same_outcome_diplotypes_is_not_listed():
    """*1/*2 and *1/*3 differ at 200 but are both IM, so observing 200 resolves nothing."""
    r = match_gene(DEFN, _targets("AT", None, "GG"), max_missing_fraction=0.5)
    assert len(r.diplotypes) + len(r.alternatives) >= 1 and r.phenotype_resolution == "UNIQUE"
    assert r.resolving_positions == []


def test_fully_resolved_gene_has_no_resolving_positions():
    r = match_gene(DEFN, _targets("AT", "CC", "GG"))
    assert r.resolving_positions == []


def test_truncated_search_lists_no_positions_and_says_why(monkeypatch):
    """An incomplete candidate set cannot support a claim about what would resolve it."""
    import pgx.interpretation.matcher as m
    monkeypatch.setattr(m, "MAX_PAIRS", 0)
    r = match_gene(DEFN, _targets("AT", "CC", None), max_missing_fraction=0.5)
    assert r.candidates_truncated and r.resolving_positions == []
    assert any("could not be listed" in msg for msg in r.messages)


# --- v0.2.0 Task 2.3: a policy no-call carries its arithmetic ----------------------------------

def test_policy_no_call_records_counts_and_threshold():
    r = match_gene(DEFN, _targets("AT", None, None), max_missing_fraction=0.5)
    d = r.no_call_detail
    assert r.status == "NO_CALL" and d is not None
    assert (d.missing, d.total, d.threshold) == (2, 3, 0.5)
    assert d.missing_by_source == {"MISSING": 2}


def test_policy_no_call_reports_the_assume_reference_result_as_hypothetical():
    """With 200 and 300 assumed reference, AT/CC/GG is *1/*2, an Intermediate Metabolizer."""
    r = match_gene(DEFN, _targets("AT", None, None), max_missing_fraction=0.5)
    assert r.no_call_detail.hypothetical_diplotype == "*1/*2"
    assert r.no_call_detail.hypothetical_phenotype == "Intermediate Metabolizer"


def test_hypothetical_does_not_appear_in_diplotypes_or_phenotype():
    r = match_gene(DEFN, _targets(None, None, None), max_missing_fraction=0.1)
    assert r.status == "NO_CALL" and r.diplotypes == [] and r.phenotype_resolution == "NONE"
    assert r.competing_outcomes == [] and r.resolving_positions == []
    assert r.no_call_detail.hypothetical_diplotype == "*1/*1"


def test_hypothetical_is_absent_when_assuming_reference_still_explains_nothing():
    r = match_gene(DEFN, _targets("AA", "TT", None), max_missing_fraction=0.1)
    assert r.no_call_detail is not None and r.no_call_detail.hypothetical_diplotype is None


def test_other_no_calls_carry_no_policy_detail():
    """A novel allele is not a policy choice about missing data."""
    r = match_gene(DEFN, _targets("AA", "TT", "GG"))
    assert r.status == "NO_CALL" and r.no_call_detail is None


def test_cli_summary_lines_for_an_open_and_a_declined_gene():
    from pgx.cli import uncertainty_lines
    open_gene = match_gene(DEFN, _targets("AT", "CC", None), max_missing_fraction=0.5)
    declined = match_gene(DEFN, _targets("AT", None, None), max_missing_fraction=0.5)
    assert uncertainty_lines(open_gene) == [
        "would resolve: 300 (MISSING, may settle it) - C/C no known diplotype fits; "
        "C/G no CPIC phenotype; G/G Intermediate Metabolizer"]
    assert uncertainty_lines(declined) == [
        "no call by policy: 2/3 positions uncalled, limit 50%; "
        "if assumed reference: *1/*2 (hypothetical, not a result)"]


def test_next_steps_match_the_evidence_that_is_actually_missing():
    """A record that failed QC has been assessed; a BED would not change it."""
    t = _targets("AT", None, None)
    t.calls[1].source = "FAILED_QC"
    r = match_gene(DEFN, t, max_missing_fraction=0.5)
    steps = r.no_call_detail.next_steps
    assert r.no_call_detail.missing_by_source == {"FAILED_QC": 1, "MISSING": 1}
    assert len(steps) == 2
    assert any("failed QC" in s and "will not change" in s for s in steps)
    assert any("callable-regions BED" in s for s in steps)


def test_only_missing_records_are_told_to_supply_a_bed():
    t = _targets("AT", None, None)
    for c in t.calls:
        if c.source == "MISSING":
            c.source = "AMBIGUOUS"
    r = match_gene(DEFN, t, max_missing_fraction=0.5)
    steps = r.no_call_detail.next_steps
    assert steps and not any("BED" in s or "gVCF" in s for s in steps)
    assert all("records conflict" in s for s in steps)


def test_an_unfinished_hypothetical_search_is_not_reported_as_no_match():
    """Hitting the phase limit says nothing about whether a diplotype exists."""
    import pgx.interpretation.matcher as m
    r_ok = match_gene(DEFN, _targets("AT", None, None), max_missing_fraction=0.5)
    assert r_ok.no_call_detail.hypothetical_status == "resolved"
    m_hets = m.MAX_HETS
    try:
        m.MAX_HETS = 0
        r = match_gene(DEFN, _targets("AT", None, None), max_missing_fraction=0.5)
    finally:
        m.MAX_HETS = m_hets
    assert r.no_call_detail.hypothetical_status == "incomplete"
    assert r.no_call_detail.hypothetical_diplotype is None


def test_a_genuinely_unexplainable_hypothetical_is_reported_as_no_match():
    r = match_gene(DEFN, _targets("AA", "TT", None), max_missing_fraction=0.1)
    assert r.no_call_detail.hypothetical_status == "no_match"


# --- a probe that could not finish says so, and proves nothing --------------------------------

def test_a_probe_that_hits_the_phase_limit_is_not_reported_as_no_match(monkeypatch):
    """An empty result from an unfinished search is not evidence that nothing fits. With the real
    limit this same genotype yields an outcome."""
    import pgx.interpretation.matcher as m
    monkeypatch.setattr(m, "MAX_HETS", 1)          # baseline has one phase block; a het probe makes two
    r = match_gene(DEFN, _targets("AT", "CC", None), max_missing_fraction=0.5)
    row = r.resolving_positions[0].outcomes_by_genotype
    assert row["C/G"] == ["could not be evaluated"]
    monkeypatch.setattr(m, "MAX_HETS", 14)
    again = match_gene(DEFN, _targets("AT", "CC", None), max_missing_fraction=0.5)
    assert again.resolving_positions[0].outcomes_by_genotype["C/G"] == ["no CPIC phenotype"]


def test_an_unevaluated_probe_never_supports_listing_a_position(monkeypatch):
    """A listed position must rest on a row whose own search finished, and an unevaluated row can
    never be what settles it. A hom probe is always evaluable, so no position can consist only of
    unevaluated rows; this pins the rule the code applies rather than a case it cannot reach."""
    import pgx.interpretation.matcher as m
    monkeypatch.setattr(m, "MAX_HETS", 1)
    r = match_gene(DEFN, _targets("AT", "CC", None), max_missing_fraction=0.5)
    baseline = set(r.compatible_outcomes)
    for p in r.resolving_positions:
        rows = p.outcomes_by_genotype.values()
        finished = [set(o) for o in rows if o != [m.UNEVALUATED]]
        assert any(set() == o or o < baseline for o in finished), p.position
        if p.resolves_fully:
            assert any(len(o) == 1 and o[0] not in (m.NO_FIT, m.UNEVALUATED) for o in rows)


def test_a_finished_search_with_no_fit_is_still_reported_as_such():
    r = match_gene(DEFN, _targets("AT", "CC", None), max_missing_fraction=0.5)
    assert r.search_complete
    assert r.resolving_positions[0].outcomes_by_genotype["C/C"] == ["no known diplotype fits"]


def test_search_complete_is_false_when_the_phase_search_is_too_large(monkeypatch):
    import pgx.interpretation.matcher as m
    monkeypatch.setattr(m, "MAX_HETS", 0)
    r = match_gene(DEFN, _targets("AT", "CC", "GG"))
    assert not r.search_complete and r.status == "NO_CALL"


def test_search_complete_is_false_when_the_candidate_set_is_truncated(monkeypatch):
    import pgx.interpretation.matcher as m
    monkeypatch.setattr(m, "MAX_PAIRS", 0)
    r = match_gene(DEFN, _targets("AT", "CC", None), max_missing_fraction=0.5)
    assert not r.search_complete and r.candidates_truncated

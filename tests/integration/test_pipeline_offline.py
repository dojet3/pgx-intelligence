"""Offline integration test: stages 3-9 on real (committed) HG001 data.

Starts from the normalised HG001 PGx subset so no network is needed. Expected
calls were cross-checked against PharmCAT 3.4.0 on the same input.
"""
import json
import shutil
from pathlib import Path

import pytest

from pgx.evidence import integrate
from pgx.interpretation.matcher import GeneDefinition, match_gene
from pgx.interpretation.pharmcat import find_jar, run_pharmcat
from pgx.interpretation.recommendations import lookup
from pgx.quality import QCConfig, run_qc
from pgx.reporting import render_html
from pgx.targets import extract_targets

ROOT = Path(__file__).resolve().parents[2]
FIX = ROOT / "tests/fixtures"
KB = ROOT / "data/references/pharmcat"
GENES = ["CYP2C19", "CYP2C9", "VKORC1", "SLCO1B1", "TPMT", "NUDT15",
         "CYP2B6", "CYP3A5", "CYP4F2"]
EXPECTED = {"CYP2C19": {"*1/*2"}, "CYP2C9": {"*1/*2"}, "TPMT": {"*1/*1"}, "NUDT15": {"*1/*1"},
            "SLCO1B1": {"*1/*15", "*1/*45"},
            "VKORC1": {"rs9923231 reference (C)/rs9923231 variant (T)"}}


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    out = tmp_path_factory.mktemp("hg001")
    run_qc(FIX / "HG001_pgx_normalized.vcf.gz", out / "qc.vcf.gz", "HG001", QCConfig())
    targets = extract_targets(out / "qc.vcf.gz", "HG001", KB / "alleles", GENES,
                              FIX / "HG001_confident_pgx_regions.bed", out / "pgx_targets.vcf.gz")
    results = {}
    for g in GENES:
        pf = KB / "phenotypes" / f"{g}.json"
        defn = GeneDefinition(json.loads((KB / "alleles" / f"{g}_translation.json").read_text()),
                              json.loads(pf.read_text()) if pf.exists() else None)
        results[g] = match_gene(defn, targets.genes[g])
    return out, targets, results


def test_diplotypes(run):
    _, _, results = run
    for g, exp in EXPECTED.items():
        assert {d.name for d in results[g].diplotypes} == exp, g


def test_phenotypes(run):
    _, _, r = run
    assert r["CYP2C19"].diplotypes[0].phenotype == "Intermediate Metabolizer"
    assert r["CYP2C9"].diplotypes[0].activity_score == "1.5"
    assert {d.phenotype for d in r["SLCO1B1"].diplotypes} == {"Decreased Function"}


def test_no_silent_reference_assumption(run):
    _, targets, _ = run
    for g in targets.genes.values():
        for c in g.calls:
            if c.alleles and c.source == "INFERRED_REF":
                assert c.note and "callable" in c.note


def test_guidance_and_report(run):
    out, targets, results = run
    gd = lookup(KB / "cpic_guidance.json", results)
    drugs = {m.drug for m in gd.matched}
    assert {"clopidogrel", "simvastatin", "celecoxib", "azathioprine"} <= drugs
    f = integrate("HG001", targets, results, {}, None, gd, {}, {"genome_build": "GRCh38"})
    html = render_html(f, out / "report.html").read_text()
    assert "RESEARCH USE ONLY" in html and "*1/*2" in html


@pytest.mark.skipif(find_jar() is None or shutil.which("java") is None, reason="PharmCAT not installed")
def test_concordance_with_pharmcat(run):
    out, targets, results = run
    pc = run_pharmcat(out / "pgx_targets.vcf.gz", out / "pharmcat", GENES)
    assert pc.error is None
    for g in GENES:
        assert set(pc.calls[g].diplotypes) == {d.name for d in results[g].diplotypes}, g
    # beyond diplotypes: phenotypes, activity scores and the CPIC drug list must agree too
    gd = lookup(KB / "cpic_guidance.json", results)
    f = integrate("HG001", targets, results, {}, pc, gd, {}, {})
    assert not f.conflicts
    assert all(g.phenotype_concordant_with_pharmcat in (True, None) for g in f.genes)
    assert f.guidance_comparison["concordant"] and f.guidance_comparison["both"] >= 30


def test_every_provisional_statin_recommendation_depends_on_the_open_slco1b1_question(run):
    """HG001's SLCO1B1 is Decreased or Poor Function. The full CPIC texts differ for all seven
    statins - simvastatin and lovastatin only in their second sentence, which Decreased keeps and
    Poor drops - so none of them is same_advice."""
    _, _, results = run
    gd = lookup(KB / "cpic_guidance.json", results)
    statins = {m.drug: m for m in gd.matched if m.provisional}
    assert set(statins) == {"atorvastatin", "fluvastatin", "lovastatin", "pitavastatin",
                            "pravastatin", "rosuvastatin", "simvastatin"}
    for drug, m in statins.items():
        assert m.provisional_impact == "different_advice", drug
        assert m.alternative_outcome == "SLCO1B1: Poor Function", drug
    for drug in ("simvastatin", "lovastatin"):
        assert "therapy is warranted" in statins[drug].text
        assert "therapy is warranted" not in statins[drug].alternative_text


def test_findings_and_report_say_what_would_resolve_slco1b1(run):
    out, targets, results = run
    f = integrate("HG001", targets, results, {}, None, lookup(KB / "cpic_guidance.json", results), {},
                  {"genome_build": "GRCh38"})
    slco = next(g for g in f.genes if g.gene == "SLCO1B1")
    assert [(p.position, p.rsid) for p in slco.resolving_positions] == [(21222355, "rs71581941")]
    data = json.loads(f.model_dump_json())
    assert data["genes"][[g["gene"] for g in data["genes"]].index("SLCO1B1")]["resolving_positions"]
    html = render_html(f, out / "report_resolve.html").read_text()
    assert "would resolve" in html and "rs71581941" in html
    assert "Poor Function" in html and "different advice" in html.lower()


def test_the_assume_reference_hypothetical_never_reaches_a_result(run):
    """Force a policy no-call on SLCO1B1 (one uncalled position, a 0% limit) and check the emitted
    findings: the hypothetical lives in no_call_detail and nowhere a result is read from."""
    out, targets, results = run
    defn = GeneDefinition(json.loads((KB / "alleles" / "SLCO1B1_translation.json").read_text()),
                          json.loads((KB / "phenotypes" / "SLCO1B1.json").read_text()))
    forced = {**results, "SLCO1B1": match_gene(defn, targets.genes["SLCO1B1"], max_missing_fraction=0.0)}
    f = integrate("HG001", targets, forced, {}, None, lookup(KB / "cpic_guidance.json", forced), {}, {})
    data = json.loads(f.model_dump_json())
    slco = next(g for g in data["genes"] if g["gene"] == "SLCO1B1")
    hypo = slco["no_call_detail"]["hypothetical_diplotype"]
    assert hypo and slco["no_call_detail"]["hypothetical_phenotype"]
    assert slco["status"] == "NO_CALL" and slco["diplotypes"] == [] and slco["phenotype"] is None
    assert slco["phenotype_resolution"] == "NONE"
    assert not any("SLCO1B1" in m["genes"] and m["genes"]["SLCO1B1"] not in ("No Result",)
                   for m in data["drug_guidance"]["matched"])
    html = render_html(f, out / "report_nocall.html").read_text()
    assert "Hypothetical &mdash; not a result." in html or "Hypothetical — not a result." in html


def test_the_report_explains_a_no_call_by_the_evidence_that_is_missing(run):
    """A FAILED_QC position must not be told to supply a BED, and an unfinished hypothetical
    search must not be reported as "no known diplotype"."""
    out, targets, results = run
    defn = GeneDefinition(json.loads((KB / "alleles" / "SLCO1B1_translation.json").read_text()),
                          json.loads((KB / "phenotypes" / "SLCO1B1.json").read_text()))
    forced = {**results, "SLCO1B1": match_gene(defn, targets.genes["SLCO1B1"], max_missing_fraction=0.0)}
    f = integrate("HG001", targets, forced, {}, None, lookup(KB / "cpic_guidance.json", forced), {}, {})
    detail = next(g for g in f.genes if g.gene == "SLCO1B1").no_call_detail
    assert detail.next_steps and detail.hypothetical_status == "resolved"
    html = render_html(f, out / "report_steps.html").read_text()
    assert "What would resolve it" in html
    for step in detail.next_steps:
        assert step[:40] in html
    assert "no known diplotype explains" not in html      # the search did resolve here


def test_the_report_does_not_promise_a_call_from_relaxing_the_threshold(run):
    """Raising --max-missing relaxes a policy; it neither guarantees a call nor reads absence as
    reference, and the report must not conflate the two."""
    out, targets, results = run
    defn = GeneDefinition(json.loads((KB / "alleles" / "SLCO1B1_translation.json").read_text()),
                          json.loads((KB / "phenotypes" / "SLCO1B1.json").read_text()))
    forced = {**results, "SLCO1B1": match_gene(defn, targets.genes["SLCO1B1"], max_missing_fraction=0.0)}
    f = integrate("HG001", targets, forced, {}, None, lookup(KB / "cpic_guidance.json", forced), {}, {})
    html = render_html(f, out / "report_threshold.html").read_text()
    assert "relaxes this threshold" in html and "may or may not identify a diplotype" in html
    assert "an assumption the data does not support" not in html
    assert "not a lack of sequencing" not in html
    assert "separate question" in html                     # about whether sequencing covered them


def test_all_nine_genes_are_called_and_agree_with_pharmcat(run):
    """The three genes added in v0.2.0 run through the existing matcher unchanged. DPYD was the
    fourth candidate and is deferred: CPIC scores it by the two lowest-activity variants found,
    which a pair of exact named alleles cannot express (see config/genes.yaml)."""
    _, _, results = run
    assert len(results) == 9
    assert "DPYD" not in results
    for gene in ("CYP2B6", "CYP3A5", "CYP4F2"):
        assert results[gene].status in ("CALLED", "CALLED_WITH_MISSING"), (gene, results[gene].status)
        assert results[gene].diplotypes, gene


def test_the_new_genes_bring_their_cpic_drugs(run):
    _, _, results = run
    drugs = {r.drug for r in lookup(KB / "cpic_guidance.json", results).matched}
    assert {"efavirenz", "tacrolimus"} <= drugs
    # the fluoropyrimidines came with DPYD and go with it
    assert not ({"fluorouracil", "capecitabine", "tegafur"} & drugs)


def test_genes_without_a_cpic_phenotype_table_are_not_given_a_phenotype(run):
    """CYP4F2 and VKORC1 have no phenotype table, so their `phenotype` field holds the diplotype.
    Presenting that as a phenotype claims a classification CPIC does not publish."""
    out, targets, results = run
    f = integrate("HG001", targets, results, {}, None, lookup(KB / "cpic_guidance.json", results), {},
                  {"genome_build": "GRCh38"})
    by_gene = {g.gene: g for g in f.genes}
    assert by_gene["CYP4F2"].genotype_only and by_gene["VKORC1"].genotype_only
    assert not by_gene["CYP2C19"].genotype_only and not by_gene["CYP2C9"].genotype_only

    html = render_html(f, out / "report_genotype_only.html").read_text()
    assert "genotype only" in html
    from pgx.ai_explainer import template_explanation
    explanation = template_explanation(by_gene["CYP4F2"])["summary"]
    assert "publishes no phenotype table" in explanation
    assert "classifies this as: *1/*1" not in explanation


def test_the_cpic_guideline_lookup_still_works_for_a_genotype_only_gene(run):
    """Labelling must not change what CPIC guidance is found: VKORC1 drives warfarin."""
    _, _, results = run
    warfarin = [r for r in lookup(KB / "cpic_guidance.json", results).matched if r.drug == "warfarin"]
    assert warfarin and any("VKORC1" in r.genes for r in warfarin)

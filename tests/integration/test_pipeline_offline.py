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
GENES = ["CYP2C19", "CYP2C9", "VKORC1", "SLCO1B1", "TPMT", "NUDT15"]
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

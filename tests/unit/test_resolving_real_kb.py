"""Resolving positions against the real vendored definitions, which contain IUPAC codes and
alternative sequences. The reviewed commit treated those as literal genotype components and
produced labels like A/R, while omitting outcomes the matcher still found compatible."""
import itertools
import json
from collections import Counter
from pathlib import Path

import pytest

from pgx.interpretation.matcher import GeneDefinition, match_gene
from pgx.targets import GeneTargets, PositionCall

KB = Path(__file__).resolve().parents[2] / "data/references/pharmcat"
IUPAC_CODES = set("RYSWKMBDHVN")


def definition(gene):
    phenotypes = KB / "phenotypes" / f"{gene}.json"
    return GeneDefinition(json.loads((KB / "alleles" / f"{gene}_translation.json").read_text()),
                          json.loads(phenotypes.read_text()) if phenotypes.exists() else None)


def targets_for(defn, gene, chrom, first, second, missing):
    """A sample looking like first/second, with `missing` positions withheld."""
    calls = []
    for position in sorted(defn.positions):
        ref = defn.ref.get(position, "A")
        if position in missing:
            calls.append(PositionCall(gene=gene, chrom=chrom, position=position, ref=ref, alts=[],
                                      alleles=[], source="MISSING", rsid=None, phased=False, phase_set=None))
            continue
        a, b = (defn.expected[first].get(position, ref).split(" or ")[0],
                defn.expected[second].get(position, ref).split(" or ")[0])
        alleles = sorted([a, b])
        calls.append(PositionCall(gene=gene, chrom=chrom, position=position, ref=ref,
                                  alts=sorted(set(alleles) - {ref}), alleles=alleles,
                                  source="OBSERVED", rsid=None, phased=False, phase_set=None))
    return GeneTargets(gene=gene, calls=calls, positions=len(calls),
                       counts=dict(Counter(c.source for c in calls)))


def rerun(defn, targets, position, genotype):
    """The primary matcher's own answer once that genotype is supplied."""
    calls = [c.model_copy(update={"source": "OBSERVED", "alleles": list(genotype), "phased": False,
                                  "alts": sorted(set(genotype) - {c.ref})})
             if c.position == position else c for c in targets.calls]
    return match_gene(defn, targets.model_copy(update={"calls": calls}), max_missing_fraction=0.9)


@pytest.fixture(scope="module")
def cyp2c19_open():
    """CYP2C19 *1/*2 with rs58973490 (an IUPAC `R` in the *2 definition) withheld."""
    defn = definition("CYP2C19")
    missing = {94775367, 94775507, 94781859}
    return defn, targets_for(defn, "CYP2C19", "chr10", "*1", "*2", missing)


def test_no_iupac_code_is_ever_offered_as_a_genotype(cyp2c19_open):
    defn, targets = cyp2c19_open
    result = match_gene(defn, targets, max_missing_fraction=0.9)
    assert result.resolving_positions
    for p in result.resolving_positions:
        for genotype in p.outcomes_by_genotype:
            assert not (set(genotype) & IUPAC_CODES), (p.position, genotype)


def test_the_table_agrees_with_rerunning_the_matcher(cyp2c19_open):
    """The contract the reviewed commit broke: no listed genotype may omit a compatible outcome."""
    defn, targets = cyp2c19_open
    result = match_gene(defn, targets, max_missing_fraction=0.9)
    for p in result.resolving_positions:
        for genotype, listed in p.outcomes_by_genotype.items():
            again = rerun(defn, targets, p.position, tuple(genotype.split("/")))
            expected = again.compatible_outcomes or ["no known diplotype fits"]
            assert sorted(listed) == sorted(expected), (p.position, genotype)


def test_a_position_behind_an_iupac_code_is_not_called_resolving(cyp2c19_open):
    """rs58973490 narrows nothing: every genotype there leaves all three metabolizer outcomes.
    The reviewed commit listed it, claiming A/A gave Normal Metabolizer alone."""
    defn, targets = cyp2c19_open
    result = match_gene(defn, targets, max_missing_fraction=0.9)
    assert 94775507 not in [p.position for p in result.resolving_positions]
    for genotype in (("A", "A"), ("A", "G"), ("G", "G")):
        again = rerun(defn, targets, 94775507, genotype)
        assert len(again.compatible_outcomes) == 3, genotype


def test_alternative_sequences_are_expanded_for_nudt15(cyp2c19_open):
    """NUDT15 *3 expects "AGGAGTC or AGGAGTCGGAGTC"; both must be offered, neither joined."""
    from pgx.interpretation.matcher import _concrete_alleles
    defn = definition("NUDT15")
    alleles = _concrete_alleles(defn, 48037782)
    assert "AGGAGTC" in alleles and "AGGAGTCGGAGTC" in alleles
    assert not any(" or " in a for a in alleles)


def test_several_diplotypes_may_remain_compatible_with_one_genotype(cyp2c19_open):
    """Narrowing is not the same as resolving, and the table must show which it is."""
    defn, targets = cyp2c19_open
    result = match_gene(defn, targets, max_missing_fraction=0.9)
    rows = [o for p in result.resolving_positions for o in p.outcomes_by_genotype.values()]
    assert any(len(o) > 1 for o in rows) and any(len(o) == 1 for o in rows)
    assert any(p.resolves_fully for p in result.resolving_positions)


def test_a_fully_observed_gene_offers_nothing_to_resolve():
    defn = definition("CYP2C19")
    result = match_gene(defn, targets_for(defn, "CYP2C19", "chr10", "*1", "*2", set()))
    assert result.resolving_positions == [] and result.phenotype_resolution == "UNIQUE"


def test_too_many_genotype_combinations_are_declined_rather_than_guessed(monkeypatch):
    import pgx.interpretation.matcher as m
    monkeypatch.setattr(m, "MAX_PROBES", 1)
    defn, missing = definition("CYP2C19"), {94775367, 94775507, 94781859}
    result = match_gene(defn, targets_for(defn, "CYP2C19", "chr10", "*1", "*2", missing),
                        max_missing_fraction=0.9)
    assert result.resolving_positions == []
    assert any("above the limit" in msg for msg in result.messages)


def test_every_offered_genotype_is_a_pair_of_concrete_alleles(cyp2c19_open):
    defn, targets = cyp2c19_open
    result = match_gene(defn, targets, max_missing_fraction=0.9)
    for p in result.resolving_positions:
        alleles = set(itertools.chain.from_iterable(g.split("/") for g in p.outcomes_by_genotype))
        assert alleles <= set(_concrete(defn, p.position)), p.position
        assert list(p.outcomes_by_genotype) == sorted(p.outcomes_by_genotype)   # deduped and ordered


def _concrete(defn, position):
    from pgx.interpretation.matcher import _concrete_alleles
    return _concrete_alleles(defn, position)


def test_the_real_panel_never_reports_an_unevaluated_probe_as_a_no_match(cyp2c19_open):
    """On the shipped panel every probe finishes, so no row may read "could not be evaluated"
    and every "no known diplotype fits" row is the verdict of a search that ran to completion."""
    from pgx.interpretation.matcher import NO_FIT, UNEVALUATED
    defn, targets = cyp2c19_open
    result = match_gene(defn, targets, max_missing_fraction=0.9)
    rows = [o for p in result.resolving_positions for o in p.outcomes_by_genotype.values()]
    assert rows and all(o != [UNEVALUATED] for o in rows)
    for p in result.resolving_positions:
        for genotype, listed in p.outcomes_by_genotype.items():
            again = rerun(defn, targets, p.position, tuple(genotype.split("/")))
            assert again.search_complete
            assert (listed == [NO_FIT]) == (not again.compatible_outcomes), (p.position, genotype)


def test_raising_the_threshold_does_not_promise_a_call():
    """The report must not claim that relaxing --max-missing produces a call: with two homozygous
    positions and the rest missing, CYP2C19 is NO_CALL at 0.5 and still NO_CALL at 1.0."""
    defn = definition("CYP2C19")
    calls = []
    for position in sorted(defn.positions):
        ref = defn.ref.get(position, "A")
        observed = position in (94761900, 94762712)
        calls.append(PositionCall(gene="CYP2C19", chrom="chr10", position=position, ref=ref,
                                  alts=["T"] if observed else [],
                                  alleles=["T", "T"] if observed else [],
                                  source="OBSERVED" if observed else "MISSING",
                                  rsid=None, phased=False, phase_set=None))
    targets = GeneTargets(gene="CYP2C19", calls=calls, positions=len(calls),
                          counts=dict(Counter(c.source for c in calls)))
    for fraction in (0.5, 1.0):
        assert match_gene(defn, targets, max_missing_fraction=fraction).status == "NO_CALL"

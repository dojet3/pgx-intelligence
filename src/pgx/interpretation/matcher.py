"""Stage 6a - our own star-allele matcher (a transparent, simplified re-implementation
of the idea behind PharmCAT's Named Allele Matcher).

Algorithm
1. Build the sample's genotype at every definition position (stage 4 calls).
2. Group heterozygous positions into phase blocks: positions phased together (same
   FORMAT/PS, or phased without PS = one chromosome-wide block) keep their known
   relative orientation; every unphased het is its own block. Enumerate only the
   2^(b-1) orientations of the b blocks (first block fixed to avoid mirror
   duplicates). Fully phased input therefore yields exactly one phasing, and a
   diplotype that contradicts the known phase is never produced.
3. Match each haplotype against every named allele. Allele semantics follow the
   PharmVar/CPIC tables: a blank (null) cell means "reference genome base".
   Missing positions act as wildcards but are recorded.
4. Score = number of specified, *observed* definition positions of each allele
   (missing positions are dropped from all definitions, as in PharmCAT). Highest-scoring
   diplotypes win; other valid phasings are kept as alternatives so phase uncertainty
   is visible. The score is a ranking HEURISTIC (prefer the most specific explanation),
   not a probability: it says nothing about how likely each diplotype is.
5. Phenotype from the CPIC diplotype table (function or activity score).
"""
from __future__ import annotations

import itertools
import re
from collections import Counter
from typing import Literal

from pydantic import BaseModel, Field

from ..targets import CALLED, GeneTargets

IUPAC = {"R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
         "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}
MAX_HETS = 14
MAX_MISSING_FRACTION = 0.5   # stricter than PharmCAT on purpose: no call when most positions are unknown
MAX_PAIRS = 200_000          # compatible diplotypes evaluated exhaustively before the search is truncated
MAX_PROBES = 90              # (position, genotype) re-runs allowed when listing what would resolve a result
NO_FIT = "no known diplotype fits"          # the probe finished and nothing known explains that genotype
UNEVALUATED = "could not be evaluated"      # the probe hit a limit of its own, so nothing follows


class Diplotype(BaseModel):
    name: str
    allele1: str
    allele2: str
    score: int
    function1: str | None = None
    function2: str | None = None
    phenotype: str | None = None
    activity_score: str | None = None
    lookup_key: str | None = None


class ResolvingPosition(BaseModel):
    """A defining position whose genotype would narrow an open result.

    Listed only when observing it would rule out at least one outcome (phenotype, activity score,
    CPIC key): a position that separates two diplotypes with the same phenotype resolves nothing
    the reader acts on. `outcomes_by_genotype` maps each concrete genotype that could be seen there
    to the outcomes that would remain, obtained by re-running the matcher with that genotype
    supplied - so the table cannot claim an outcome the matcher would not.
    """
    position: int
    rsid: str | None
    source: str                                   # current evidence: MISSING, FAILED_QC, AMBIGUOUS...
    outcomes_by_genotype: dict[str, list[str]]
    # True when at least one genotype here would leave a single outcome - not that every genotype
    # would, so this reads "may settle it" rather than "settles it".
    resolves_fully: bool = False


HypotheticalStatus = Literal["resolved", "no_match", "incomplete"]

# What actually resolves each kind of uncalled position. BED or gVCF evidence only answers the
# first: a position whose record failed QC, or whose evidence conflicts, has been assessed already,
# and more callability information would not change it.
NEXT_STEPS = {
    "MISSING": "no record at all: supply a callable-regions BED (pgx callable, then analyze -b) or "
               "a gVCF, so a position the reads cover becomes evidence instead of a gap",
    "FAILED_QC": "a record exists but failed QC: review the QC thresholds for this run, or "
                 "re-sequence - callability information will not change these",
    "UNVERIFIED": "a record exists but the metrics needed to judge it are absent: re-call with "
                  "those fields populated, or accept it deliberately with a looser QC profile",
    "AMBIGUOUS": "the records conflict, or carry an allele the definition does not know here: "
                 "inspect the source records; phasing or a definition update may be needed",
}


class NoCallDetail(BaseModel):
    """Why a gene was declined under the missing-data policy, and what assuming reference would give.

    The hypothetical is the call this pipeline refuses to make: every uncalled position read as
    homozygous reference. It is context for the reader, never a result, and it never appears in
    `diplotypes`, `phenotype_resolution`, `status` or any drug guidance.
    """
    missing: int
    total: int
    threshold: float                              # max_missing_fraction in force
    missing_by_source: dict[str, int]             # MISSING, FAILED_QC, AMBIGUOUS, ...
    next_steps: list[str] = Field(default_factory=list)   # one per source kind actually present
    hypothetical_diplotype: str | None = None     # " or "-joined when several tie
    hypothetical_phenotype: str | None = None     # only when every tied candidate agrees
    # resolved: a diplotype was found. no_match: the search finished and nothing known fits.
    # incomplete: the search could not be finished (a computational limit), so nothing is implied.
    hypothetical_status: HypotheticalStatus = "no_match"


class GeneResult(BaseModel):
    gene: str
    status: str                     # CALLED | CALLED_WITH_MISSING | AMBIGUOUS | NO_CALL
    # Resolution is reported at two levels, because several diplotypes can share one phenotype.
    # diplotype_resolution: UNIQUE | MULTIPLE | NONE (top-ranked candidates; ranking is heuristic,
    #   so UNIQUE means "one best explanation", not proof of biological uniqueness)
    # phenotype_resolution:
    # Candidate identification is separate from ranking: every diplotype COMPATIBLE with the
    # genotypes (any phasing, any allele consistent with missing data) is evaluated, while the
    # heuristic ranking only chooses the preferred diplotype(s).
    #   UNIQUE   every compatible diplotype has the same phenotype, activity score and lookup key
    #   PARTIAL  the preferred diplotypes agree, but some compatible (lower-ranked) diplotype
    #            implies a different outcome, or a preferred one has no CPIC phenotype
    #   MULTIPLE the preferred (top-ranked) diplotypes themselves imply different outcomes
    #   UNKNOWN  no candidate has a CPIC phenotype
    #   NONE     no call
    diplotype_resolution: str = "NONE"
    phenotype_resolution: str = "NONE"
    ranking: str = "highest number of observed defining positions (heuristic, not a probability)"
    activity_scores: list[str] = Field(default_factory=list)       # every score among preferred
    compatible_diplotypes: int = 0                                  # all, before ranking
    competing_outcomes: list[str] = Field(default_factory=list)     # compatible, different outcome
    competing_keys: list[str | None] = Field(default_factory=list)  # CPIC keys of those outcomes
    compatible_outcomes: list[str] = Field(default_factory=list)    # every compatible outcome, preferred included
    candidates_truncated: bool = False                              # compatible set is incomplete
    # False when a computational limit stopped the search (phase enumeration or candidate pairs),
    # so an empty result says nothing about whether a diplotype exists. Checked instead of reading
    # `messages`, which is prose for the reader rather than a status.
    search_complete: bool = True
    resolving_positions: list[ResolvingPosition] = Field(default_factory=list)
    no_call_detail: NoCallDetail | None = None                      # set only for a policy no-call
    diplotypes: list[Diplotype] = Field(default_factory=list)
    alternatives: list[str] = Field(default_factory=list)
    heterozygous_positions: int = 0
    phase_blocks: int = 0           # independent orientation choices that were enumerated
    missing_positions: list[int] = Field(default_factory=list)
    alleles_not_excluded: list[str] = Field(default_factory=list)
    messages: list[str] = Field(default_factory=list)


def short_name(diplotype: str) -> str:
    """'rs9923231 reference (C)/rs9923231 variant (T)' -> 'rs9923231 C/T'; star alleles unchanged."""
    head = re.findall(r"^(rs\d+) \w+ \((\w+)\)$", diplotype.split("/")[0])
    bases = [re.search(r"\((\w+)\)", x) for x in diplotype.split("/")]
    if head and all(bases):
        return f"{head[0][0]} {'/'.join(b.group(1) for b in bases if b)}"
    return diplotype


def allele_matches(observed: str, expected: str) -> bool:
    options = [e.strip() for e in expected.split(" or ")]
    for e in options:
        if observed == e:
            return True
        if len(e) == 1 and e in IUPAC and observed in IUPAC[e]:
            return True
    return False


class GeneDefinition:
    def __init__(self, translation: dict, phenotype: dict | None):
        self.gene = translation["gene"]
        self.positions = [v["position"] for v in translation["variants"]]
        self.ref = {v["position"]: v["ref"] for v in translation["variants"]}
        self.alleles = []
        self.expected: dict[str, dict[int, str]] = {}
        for a in translation["namedAlleles"]:
            expected = {p: (x if x is not None else self.ref[p])
                        for p, x in zip(self.positions, a["alleles"], strict=True)}
            defining = {p for p, x in zip(self.positions, a["alleles"], strict=True) if x is not None}
            self.alleles.append((a["name"], expected, a.get("score") or len(defining), defining,
                                 a.get("reference", False)))
            self.expected[a["name"]] = expected
        self.phenotype = phenotype
        self.suballeles = translation.get("suballelesMap") or {}   # e.g. *45.002 -> *45
        self.order = {a["name"]: i for i, a in enumerate(translation["namedAlleles"])}

    def best_matches(self, hap: dict[int, str | None]) -> list[tuple[str, int]]:
        """The highest-scoring compatible alleles (the heuristic RANKING)."""
        hits = self.matches(hap)
        if not hits:
            return []
        top = max(s for _, s in hits)
        return [(n, s) for n, s in hits if s == top]

    def matches(self, hap: dict[int, str | None]) -> list[tuple[str, int]]:
        """Every allele COMPATIBLE with the haplotype, with its score (no ranking applied)."""
        hits = []
        observed = {p for p, obs in hap.items() if obs is not None}
        for name, expected, _, defining, is_ref in self.alleles:
            if all(obs is None or allele_matches(obs, expected[p]) for p, obs in hap.items()):
                # PharmCAT-style: missing positions are removed from every definition,
                # so they neither help nor hurt the score.
                score = len((set(self.positions) if is_ref else defining) & observed)
                hits.append((name, score))
        return hits

    def outcome(self, a: str, b: str) -> tuple[str | None, str | None, str | None]:
        """(phenotype, activity score, CPIC lookup key) of a diplotype."""
        if self.phenotype is None:                   # single-SNP gene (VKORC1): genotype is the outcome
            name = f"{a}/{b}"
            return short_name(name), None, name
        row = self.lookup(a, b)
        if not row:
            return None, None, None
        return row.get("phenotype"), row.get("activityScore"), row.get("lookupkey")

    def function(self, allele: str) -> str | None:
        return (self.phenotype or {}).get("haplotypes", {}).get(allele)

    def lookup(self, a1: str, a2: str) -> dict | None:
        if not self.phenotype:
            return None
        key = Counter([a1, a2])
        for d in self.phenotype["diplotypes"]:
            if Counter(d["diplotypekey"]) == key:
                return d
        return None


def _label(outcome: tuple[str | None, str | None, str | None]) -> str:
    ph, act, _ = outcome
    return (ph or "no CPIC phenotype") + (f" (AS {act})" if act else "")


def _concrete_alleles(defn: GeneDefinition, position: int) -> list[str]:
    """Every concrete base or sequence that could be seen at a position.

    The definitions are not literal: an expectation may be an IUPAC ambiguity code (CYP2C19 *2
    carries `R` at rs58973490) or alternative sequences joined by " or " (NUDT15 *3). Both are
    expanded here with the same meaning `allele_matches` gives them, so the genotypes offered to
    the reader are ones a VCF could actually report.
    """
    found = {defn.ref[position]} if position in defn.ref else set()
    for expected in defn.expected.values():
        value = expected.get(position)
        if value is None:
            continue
        for option in (o.strip() for o in value.split(" or ")):
            if len(option) == 1 and option in IUPAC:
                found.update(IUPAC[option])
            else:
                found.add(option)
    return sorted(found)


def _with_genotype(targets: GeneTargets, position: int, genotype: tuple[str, str]) -> GeneTargets:
    calls = [c.model_copy(update={"source": "OBSERVED", "alleles": list(genotype), "phased": False,
                                 "phase_set": None, "alts": sorted(set(genotype) - {c.ref})})
             if c.position == position else c for c in targets.calls]
    return targets.model_copy(update={"calls": calls})


def _resolving_positions(defn: GeneDefinition, targets: GeneTargets, res: GeneResult,
                         max_missing_fraction: float) -> tuple[list[ResolvingPosition], list[str]]:
    """Uncalled positions whose genotype would rule out at least one compatible outcome.

    Each candidate genotype is evaluated by re-running the matcher with that position supplied,
    rather than by reasoning about the definitions separately. That costs one match per genotype
    and makes the table agree with the matcher by construction: it cannot offer a genotype the
    matcher would read differently, nor omit an outcome the matcher would still find compatible.
    """
    baseline = set(res.compatible_outcomes)
    if len(baseline) < 2:
        return [], []
    options = {p: _concrete_alleles(defn, p) for p in res.missing_positions}
    probes = sum(len(a) * (len(a) + 1) // 2 for a in options.values())
    if probes > MAX_PROBES:
        return [], [f"Positions that would resolve this could not be listed: {probes} genotype "
                    f"combinations to evaluate, above the limit of {MAX_PROBES}"]
    sources = {c.position: (c.source, c.rsid) for c in targets.calls}
    found = []
    for position, alleles in options.items():
        remaining: dict[str, list[str]] = {}
        narrowed: list[set[str]] = []          # only rows whose own search finished
        for genotype in itertools.combinations_with_replacement(alleles, 2):
            probe = match_gene(defn, _with_genotype(targets, position, genotype),
                               max_missing_fraction, _inner=True)
            label = "/".join(genotype)
            if not probe.search_complete:
                # the probe hit a limit of its own; an empty answer here means nothing either way,
                # so it is shown as unevaluated and cannot make the position look informative
                remaining[label] = [UNEVALUATED]
            elif not probe.compatible_outcomes:
                remaining[label] = [NO_FIT]    # a finished search: that genotype implies a novel allele
                narrowed.append(set())
            else:
                remaining[label] = probe.compatible_outcomes
                narrowed.append(set(probe.compatible_outcomes))
        if any(outcomes < baseline for outcomes in narrowed):
            source, rsid = sources.get(position, ("MISSING", None))
            found.append(ResolvingPosition(
                position=position, rsid=rsid, source=source, outcomes_by_genotype=remaining,
                resolves_fully=any(len(o) == 1 and o[0] not in (NO_FIT, UNEVALUATED)
                                   for o in remaining.values())))
    return found, []


def _sort_pair(defn: GeneDefinition, a: str, b: str) -> tuple[str, str]:
    first, second = sorted((a, b), key=lambda x: (defn.order.get(x, 999), x))
    return first, second


def _assume_reference(defn: GeneDefinition,
                      targets: GeneTargets) -> tuple[str | None, str | None, HypotheticalStatus]:
    """(diplotype, phenotype, status) with every uncalled position read as homozygous reference."""
    calls = [c if c.source in CALLED else
             c.model_copy(update={"source": "INFERRED_REF", "alleles": [c.ref, c.ref],
                                  "phased": False, "phase_set": None})
             for c in targets.calls]
    r = match_gene(defn, targets.model_copy(update={"calls": calls}), max_missing_fraction=1.0,
                   _inner=True)
    if not r.diplotypes:
        # "no known diplotype fits" and "the search could not be finished" are different claims
        status: Literal["no_match", "incomplete"] = (
            "no_match" if r.search_complete else "incomplete")
        return None, None, status
    phenotypes = {d.phenotype for d in r.diplotypes}
    return (" or ".join(d.name for d in r.diplotypes),
            phenotypes.pop() if len(phenotypes) == 1 else None, "resolved")


def match_gene(defn: GeneDefinition, targets: GeneTargets,
               max_missing_fraction: float = MAX_MISSING_FRACTION, *, _inner: bool = False) -> GeneResult:
    res = GeneResult(gene=defn.gene, status="NO_CALL")
    genotype: dict[int, list[str] | None] = {}
    block_of: dict[int, str] = {}
    for c in targets.calls:
        genotype[c.position] = c.alleles if c.source in CALLED and c.alleles else None
        if c.source not in CALLED:
            res.missing_positions.append(c.position)
        elif c.alleles and c.alleles[0] != c.alleles[1]:
            # same block = known relative orientation; unphased hets are their own block
            block_of[c.position] = (f"ps:{c.phase_set}" if c.phased and c.phase_set is not None
                                    else "ps:chromosome" if c.phased else f"unphased:{c.position}")

    hets = [p for p, g in genotype.items() if g and g[0] != g[1]]
    res.heterozygous_positions = len(hets)
    blocks = list(dict.fromkeys(block_of[p] for p in hets))
    res.phase_blocks = len(blocks)
    if len(res.missing_positions) > max_missing_fraction * len(defn.positions):
        res.messages.append(f"{len(res.missing_positions)}/{len(defn.positions)} positions "
                            "missing - too little data to call this gene")
        if not _inner:                           # the recursion below cannot nest
            uncalled = [c.source for c in targets.calls if c.source not in CALLED]
            diplotype, phenotype, status = _assume_reference(defn, targets)
            res.no_call_detail = NoCallDetail(
                missing=len(res.missing_positions), total=len(defn.positions),
                threshold=max_missing_fraction, missing_by_source=dict(sorted(Counter(uncalled).items())),
                next_steps=[NEXT_STEPS[k] for k in sorted(set(uncalled)) if k in NEXT_STEPS],
                hypothetical_diplotype=diplotype, hypothetical_phenotype=phenotype,
                hypothetical_status=status)
        return res
    if len(blocks) > MAX_HETS:
        res.messages.append(f"{len(blocks)} independent phase blocks - phasing search too large")
        res.search_complete = False
        return res

    candidates: dict[tuple[str, str], int] = {}          # ranked: best allele per haplotype
    compatible: dict[tuple[str, str], int] = {}          # every allele pair consistent with the data
    truncated = False
    flips = [()] if not blocks else [(0,) + rest for rest in itertools.product((0, 1), repeat=len(blocks) - 1)]
    for flip in flips:
        h1: dict[int, str | None] = {}
        h2: dict[int, str | None] = {}
        for p, g in genotype.items():
            if g is None:
                h1[p] = h2[p] = None
            elif p in hets:
                i = flip[blocks.index(block_of[p])]      # whole block flips together
                h1[p], h2[p] = g[i], g[1 - i]
            else:
                h1[p] = h2[p] = g[0]
        all1, all2 = defn.matches(h1), defn.matches(h2)
        if not all1 or not all2:
            continue
        top1, top2 = max(s for _, s in all1), max(s for _, s in all2)
        if len(compatible) + len(all1) * len(all2) > MAX_PAIRS:
            truncated = True
        for (a, s1), (b, s2) in itertools.product(all1, all2):
            pair = _sort_pair(defn, defn.suballeles.get(a, a), defn.suballeles.get(b, b))
            if not truncated:
                compatible[pair] = max(compatible.get(pair, 0), s1 + s2)
            if s1 == top1 and s2 == top2:
                candidates[pair] = max(candidates.get(pair, 0), s1 + s2)

    if not candidates:
        res.messages.append("No combination of known alleles explains the observed genotypes "
                            "(possible novel allele)")
        return res

    top = max(candidates.values())
    for (a, b), score in sorted(candidates.items(), key=lambda kv: -kv[1]):
        name = f"{a}/{b}"
        if score != top:
            res.alternatives.append(f"{name} (score {score})")
            continue
        d = Diplotype(name=name, allele1=a, allele2=b, score=score,
                      function1=defn.function(a), function2=defn.function(b))
        row = defn.lookup(a, b)
        if row:
            d.phenotype, d.activity_score, d.lookup_key = (row.get("phenotype"),
                                                           row.get("activityScore"),
                                                           row.get("lookupkey"))
        elif defn.phenotype is None:                 # single-SNP gene such as VKORC1
            d.lookup_key = name
            d.phenotype = short_name(name)
        res.diplotypes.append(d)

    # alleles whose defining positions were not observed could still be present
    missing = set(res.missing_positions)
    called = {x for d in res.diplotypes for x in (d.allele1, d.allele2)}
    res.alleles_not_excluded = sorted({defn.suballeles.get(n, n) for n, _, _, defining, is_ref
                                       in defn.alleles
                                       if not is_ref and defining & missing} - called)

    phenotypes = {d.phenotype for d in res.diplotypes}
    known = {p for p in phenotypes if p}
    res.activity_scores = sorted({d.activity_score for d in res.diplotypes if d.activity_score})
    preferred = {(d.phenotype, d.activity_score, d.lookup_key) for d in res.diplotypes}

    # diplotype-level uncertainty: outcomes of every compatible candidate, not only the preferred
    res.compatible_diplotypes = len(compatible)
    competing: dict[tuple, str] = {}
    for (a, b), _score in sorted(compatible.items(), key=lambda kv: -kv[1]):
        oc = defn.outcome(a, b)
        if oc not in preferred and oc not in competing:
            competing[oc] = f"{a}/{b} -> {_label(oc)}"
    res.competing_outcomes = list(competing.values())
    res.competing_keys = [key for _, _, key in competing]
    res.compatible_outcomes = sorted({_label(defn.outcome(a, b)) for a, b in compatible})
    res.candidates_truncated = truncated
    res.search_complete = not truncated
    if truncated:
        res.messages.append("Positions that would resolve this could not be listed: too many compatible "
                            "diplotypes to evaluate exhaustively")
    elif not _inner:
        res.resolving_positions, note = _resolving_positions(defn, targets, res, max_missing_fraction)
        res.messages.extend(note)

    res.diplotype_resolution = "UNIQUE" if len(res.diplotypes) == 1 else "MULTIPLE"
    if not known:
        res.phenotype_resolution = "UNKNOWN"
    elif len(preferred) > 1:
        res.phenotype_resolution = "MULTIPLE"
    elif None in phenotypes or competing or truncated:
        res.phenotype_resolution = "PARTIAL"
    else:
        res.phenotype_resolution = "UNIQUE"
    if res.phenotype_resolution == "PARTIAL":
        if None in phenotypes:
            why = "some preferred diplotypes have no CPIC phenotype"
        elif truncated:
            why = "too many compatible diplotypes to evaluate exhaustively"
        else:
            why = (f"{len(competing)} compatible lower-ranked diplotype(s) imply a different outcome: "
                   + "; ".join(res.competing_outcomes[:4]))
        res.messages.append(f"Phenotype only partially resolved: {why}")
    elif res.phenotype_resolution == "UNKNOWN":
        res.messages.append("No CPIC phenotype is assigned to the candidate diplotype(s)")
    if len(res.activity_scores) > 1:
        res.messages.append(f"Candidates differ in activity score: {', '.join(res.activity_scores)}")
    if len(phenotypes) > 1:
        res.status = "AMBIGUOUS"
        res.messages.append("Top-scoring diplotypes imply different phenotypes")
    elif res.missing_positions:
        res.status = "CALLED_WITH_MISSING"
        res.messages.append(f"{len(res.missing_positions)} definition positions not called; "
                            f"{len(res.alleles_not_excluded)} alleles could not be excluded")
    else:
        res.status = "CALLED"
    if res.diplotype_resolution == "MULTIPLE" and res.phenotype_resolution == "UNIQUE":
        res.messages.append(f"{len(res.diplotypes)} diplotypes remain; they all imply the same phenotype")
    if res.alternatives:
        res.messages.append("Phase not fully known: other orientations give lower-scoring diplotypes "
                            "(listed as alternatives)")
    return res

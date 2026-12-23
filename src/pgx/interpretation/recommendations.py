"""Stage 6c - CPIC drug guidance lookup.

CPIC recommendations are keyed by gene "lookup keys" (a phenotype such as
"Intermediate Metabolizer" or an activity score such as "1.5"). A recommendation
applies when EVERY gene in its key matches:
    exact value  -> our lookup key for that gene must be equal
    "Any Result" -> gene was called
    "No Result"  -> gene was not called / not tested (e.g. CYP4F2 here)
Text is CPIC's own wording (via PharmCAT's vendored data), never generated.
"""
from __future__ import annotations

import html
import itertools
import json
import re
from pathlib import Path
from typing import Literal, NamedTuple

from pydantic import BaseModel, Field

from .matcher import GeneResult

CALLED_STATES = {"CALLED", "CALLED_WITH_MISSING"}
Impact = Literal["same_advice", "different_advice", "unknown"]


class Recommendation(BaseModel):
    drug: str
    guideline: str
    guideline_url: str | None
    genes: dict[str, str]                # gene -> lookup value that matched
    population: str | None
    strength: str | None
    implications: list[str]
    text: str
    citations: list[dict] = Field(default_factory=list)
    provisional: bool = False            # relies on a PARTIALLY resolved phenotype
    provisional_reason: str | None = None
    # Whether the open question changes the advice: every competing outcome resolved to the same
    # CPIC text (same_advice), or at least one gives other text or none at all (different_advice).
    # unknown when not provisional, or when the competing outcomes are not known to be complete.
    provisional_impact: Impact = "unknown"
    alternative_text: str | None = None      # CPIC's own wording for the first differing outcome
    alternative_outcome: str | None = None   # which competing result gives it, e.g. "SLCO1B1: Poor Function"
    alternative_strength: str | None = None  # CPIC's classification for that alternative
    strength_differs: bool = False           # identical text, different evidence strength
    more_alternatives: bool = False          # the one shown is an example; others differ too


class DrugGuidance(BaseModel):
    matched: list[Recommendation] = Field(default_factory=list)
    not_evaluable: list[dict] = Field(default_factory=list)   # guideline + missing genes


def _strip_html(s: str) -> str:
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", s or ""))).strip()


def gene_keys(results: dict[str, GeneResult]) -> dict[str, str | None]:
    """One lookup key per gene, or None when it is not justified.

    A key is used only when the phenotype is resolved (UNIQUE or PARTIAL), all candidates
    share ONE lookup key, and - for activity-score genes - ONE activity score."""
    keys: dict[str, str | None] = {}
    for gene, r in results.items():
        lk = {d.lookup_key for d in r.diplotypes}
        ok = (r.status in CALLED_STATES and len(lk) == 1 and None not in lk
              and r.phenotype_resolution in ("UNIQUE", "PARTIAL") and len(r.activity_scores) <= 1)
        keys[gene] = lk.pop() if ok else None
    return keys


def provisional_reasons(results: dict[str, GeneResult]) -> dict[str, str]:
    return {g: next((m for m in r.messages if m.startswith("Phenotype only partially")),
                    "phenotype partially resolved")
            for g, r in results.items() if r.phenotype_resolution == "PARTIAL"}


def _value_matches(expected: str, gene: str, keys: dict[str, str | None]) -> bool:
    have = keys.get(gene)
    if expected == "No Result":
        return have is None
    if expected == "Any Result":
        return have is not None
    return have is not None and expected == have


def row_matches(key: dict[str, str], keys: dict[str, str | None]) -> bool:
    """Whether one CPIC lookup row applies to a set of gene keys.

    The single definition used both when matching a recommendation and when resolving an
    alternative, so the two cannot drift apart. `No Result` rows are real CPIC fallbacks and match
    a gene with no key; at least one of our own called genes must still drive the match, or a
    guideline would appear to apply to a sample we know nothing about.
    """
    return (all(_value_matches(v, gene, keys) for gene, v in key.items())
            and any(keys.get(gene) for gene in key))


def _advice(guideline: dict, drug: str, population: str | None,
            keys: dict[str, str | None]) -> list[tuple[str, str | None]]:
    """The (text, strength) CPIC gives `drug` in `population` under a hypothetical set of keys.

    Uses the same row matching as the primary lookup, so a `None` key reaches the `No Result`
    fallback rows the vendored tables actually contain rather than being declined in advance.
    """
    gl = guideline["guideline"]
    found = []
    for rec in guideline.get("recommendations", []):
        chems = rec.get("relatedChemicals") or gl.get("relatedChemicals", [])
        if rec.get("population") != population or drug not in {c["name"] for c in chems}:
            continue
        if any(row_matches(key, keys) for key in rec.get("lookupKey") or []):
            found.append((_strip_html((rec.get("text") or {}).get("html", "")),
                          (rec.get("classification") or {}).get("term")))
    return found


class Grade(NamedTuple):
    impact: Impact
    alternative_text: str | None = None
    alternative_outcome: str | None = None
    alternative_strength: str | None = None   # CPIC's classification for the alternative
    strength_differs: bool = False            # same text, different evidence strength
    more_alternatives: bool = False           # other competing outcomes also differ


def grade(guideline: dict, drug: str, population: str | None, text: str, strength: str | None,
          key: dict[str, str], keys: dict[str, str | None], results: dict[str, GeneResult],
          partial: dict[str, str]) -> Grade:
    """How the open question bears on one matched recommendation.

    Every combination of the provisional genes' competing keys is resolved against the same
    guideline, drug and population through the same row matching as the primary lookup - including
    combinations where a gene has no key, which reach CPIC's own `No Result` fallback rows. A
    combination with no applicable row at all counts as different advice, because the reader would
    otherwise be told the advice holds when CPIC says nothing about that case.

    Identical text with a different evidence strength is reported as the same advice with
    `strength_differs` set, rather than being inflated into different advice or presented as full
    equivalence. Text is only ever CPIC's own.
    """
    open_genes = [g for g in key if g in partial]
    if not open_genes or any(results[g].candidates_truncated for g in open_genes):
        return Grade("unknown")
    choices = [[keys[g], *results[g].competing_keys] for g in open_genes]
    differing: list[tuple[str, str | None, str | None]] = []    # (outcome, text, strength)
    weaker: tuple[str, str | None] | None = None                # same text, other strength
    evaluated = 0
    for combo in itertools.product(*choices):
        changed = {g: v for g, v in zip(open_genes, combo, strict=True) if v != keys[g]}
        if not changed:
            continue
        evaluated += 1
        outcome = ", ".join(f"{g}: {v or 'no CPIC phenotype'}" for g, v in changed.items())
        rows = _advice(guideline, drug, population, {**keys, **changed})
        if not rows:
            differing.append((outcome, None, None))
            continue
        other = next((r for r in rows if r[0] != text), None)
        if other is not None:
            differing.append((outcome, other[0], other[1]))
        elif weaker is None and any(r[1] != strength for r in rows):
            weaker = (outcome, next(r[1] for r in rows if r[1] != strength))
    if not evaluated:
        return Grade("unknown")                 # a PARTIAL gene with nothing to compare against
    if differing:
        outcome, alt_text, alt_strength = differing[0]
        return Grade("different_advice", alt_text, outcome, alt_strength,
                     more_alternatives=len(differing) > 1)
    if weaker is not None:
        return Grade("same_advice", None, weaker[0], weaker[1], strength_differs=True)
    return Grade("same_advice")


def lookup(guidance_file: Path, results: dict[str, GeneResult]) -> DrugGuidance:
    keys = gene_keys(results)
    partial = provisional_reasons(results)
    data = json.loads(guidance_file.read_text())["guidelines"]
    out = DrugGuidance()
    for g in data:
        gl = g["guideline"]
        genes = [x["symbol"] for x in gl.get("relatedGenes", [])]
        hits = 0
        for rec in g.get("recommendations", []):
            for key in rec.get("lookupKey") or []:
                if row_matches(key, keys):
                    hits += 1
                    text = _strip_html((rec.get("text") or {}).get("html", ""))
                    strength = (rec.get("classification") or {}).get("term")
                    for chem in rec.get("relatedChemicals") or gl.get("relatedChemicals", []):
                        graded = grade(g, chem["name"], rec.get("population"), text, strength,
                                       key, keys, results, partial)
                        out.matched.append(Recommendation(
                            drug=chem["name"], guideline=gl["name"].replace("Annotation of ", ""),
                            guideline_url=g.get("url"),
                            genes={k: v for k, v in key.items()},
                            population=rec.get("population"),
                            strength=strength,
                            implications=rec.get("implications") or [],
                            text=text,
                            citations=[{"pmid": c.get("pmid"), "title": c.get("title"),
                                        "year": c.get("year")} for c in g.get("citations", [])][:3],
                            provisional=any(gn in partial for gn in key),
                            provisional_reason="; ".join(f"{gn}: {partial[gn]}" for gn in key if gn in partial)
                            or None,
                            provisional_impact=graded.impact,
                            alternative_text=graded.alternative_text,
                            alternative_outcome=graded.alternative_outcome,
                            alternative_strength=graded.alternative_strength,
                            strength_differs=graded.strength_differs,
                            more_alternatives=graded.more_alternatives))
        if not hits:
            missing = [x for x in genes if not keys.get(x)]
            out.not_evaluable.append({"guideline": gl["name"].replace("Annotation of ", ""),
                                      "genes_without_result": missing})
    return out

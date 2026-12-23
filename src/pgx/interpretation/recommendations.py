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
from typing import Literal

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


def _texts(guideline: dict, drug: str, population: str | None, keys: dict[str, str | None]) -> list[str]:
    """CPIC texts this guideline gives `drug` in `population` under a hypothetical set of keys."""
    gl = guideline["guideline"]
    found = []
    for rec in guideline.get("recommendations", []):
        chems = rec.get("relatedChemicals") or gl.get("relatedChemicals", [])
        if rec.get("population") != population or drug not in {c["name"] for c in chems}:
            continue
        if any(all(_value_matches(v, gene, keys) for gene, v in key.items()) for key in rec.get("lookupKey") or []):
            found.append(_strip_html((rec.get("text") or {}).get("html", "")))
    return found


def grade(guideline: dict, drug: str, population: str | None, text: str, key: dict[str, str],
          keys: dict[str, str | None], results: dict[str, GeneResult],
          partial: dict[str, str]) -> tuple[Impact, str | None, str | None]:
    """(provisional_impact, alternative_text, alternative_outcome) for one matched recommendation.

    Every combination of the provisional genes' competing keys is resolved against the same
    guideline, drug and population. A combination with no CPIC key, or no matching recommendation,
    counts as different advice: two absences are not agreement. Text is only ever CPIC's own.
    """
    open_genes = [g for g in key if g in partial]
    if not open_genes or any(results[g].candidates_truncated for g in open_genes):
        return "unknown", None, None
    choices = [[keys[g], *results[g].competing_keys] for g in open_genes]
    for combo in itertools.product(*choices):
        changed = {g: v for g, v in zip(open_genes, combo, strict=True) if v != keys[g]}
        if not changed:
            continue
        outcome = ", ".join(f"{g}: {v or 'no CPIC phenotype'}" for g, v in changed.items())
        if None in changed.values():
            return "different_advice", None, outcome
        texts = _texts(guideline, drug, population, {**keys, **changed})
        if not texts:
            return "different_advice", None, outcome
        other = next((t for t in texts if t != text), None)
        if other is not None:
            return "different_advice", other, outcome
    return "same_advice", None, None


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
                if all(_value_matches(v, gene, keys) for gene, v in key.items()):
                    # require at least one of OUR called genes to drive the match
                    if not any(keys.get(gene) for gene in key):
                        continue
                    hits += 1
                    text = _strip_html((rec.get("text") or {}).get("html", ""))
                    for chem in rec.get("relatedChemicals") or gl.get("relatedChemicals", []):
                        impact, alt_text, alt_outcome = grade(g, chem["name"], rec.get("population"), text,
                                                              key, keys, results, partial)
                        out.matched.append(Recommendation(
                            drug=chem["name"], guideline=gl["name"].replace("Annotation of ", ""),
                            guideline_url=g.get("url"),
                            genes={k: v for k, v in key.items()},
                            population=rec.get("population"),
                            strength=(rec.get("classification") or {}).get("term"),
                            implications=rec.get("implications") or [],
                            text=text,
                            citations=[{"pmid": c.get("pmid"), "title": c.get("title"),
                                        "year": c.get("year")} for c in g.get("citations", [])][:3],
                            provisional=any(gn in partial for gn in key),
                            provisional_reason="; ".join(f"{gn}: {partial[gn]}" for gn in key if gn in partial)
                            or None,
                            provisional_impact=impact, alternative_text=alt_text,
                            alternative_outcome=alt_outcome))
        if not hits:
            missing = [x for x in genes if not keys.get(x)]
            out.not_evaluable.append({"guideline": gl["name"].replace("Annotation of ", ""),
                                      "genes_without_result": missing})
    return out

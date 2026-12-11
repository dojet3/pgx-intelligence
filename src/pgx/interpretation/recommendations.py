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
import json
import re
from pathlib import Path

from pydantic import BaseModel, Field

from .matcher import GeneResult

CALLED_STATES = {"CALLED", "CALLED_WITH_MISSING"}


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
                    for chem in rec.get("relatedChemicals") or gl.get("relatedChemicals", []):
                        out.matched.append(Recommendation(
                            drug=chem["name"], guideline=gl["name"].replace("Annotation of ", ""),
                            guideline_url=g.get("url"),
                            genes={k: v for k, v in key.items()},
                            population=rec.get("population"),
                            strength=(rec.get("classification") or {}).get("term"),
                            implications=rec.get("implications") or [],
                            text=_strip_html((rec.get("text") or {}).get("html", "")),
                            citations=[{"pmid": c.get("pmid"), "title": c.get("title"),
                                        "year": c.get("year")} for c in g.get("citations", [])][:3],
                            provisional=any(gn in partial for gn in key),
                            provisional_reason="; ".join(f"{gn}: {partial[gn]}" for gn in key if gn in partial)
                            or None))
        if not hits:
            missing = [x for x in genes if not keys.get(x)]
            out.not_evaluable.append({"guideline": gl["name"].replace("Annotation of ", ""),
                                      "genes_without_result": missing})
    return out

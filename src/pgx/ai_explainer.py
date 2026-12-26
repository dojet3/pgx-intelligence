"""Stage 8 - optional AI explanation layer.

The LLM may EXPLAIN computed findings; it may never compute or change them.

    findings (immutable) ──► LLM (structured JSON) ──► validator ──► report
                                                         │ fail
                                                         └──► deterministic template

Validator rules - a targeted consistency check, NOT proof that every statement is
correct (e.g. a wrong description of enzyme activity would pass). Any failure ->
the template explanation is used for that gene:
* only genes present in the findings,
* every star allele mentioned must belong to that gene's diplotypes/alternatives,
* every metabolizer/function phenotype mentioned must equal the computed phenotype,
* no doses (mg, mg/kg, mg/m2): dosing belongs to CPIC text, not to the model.
"""
from __future__ import annotations

import json
import os
import re

import requests

from .evidence import Findings, GeneFinding

PHENOTYPE_RE = re.compile(r"(?:ultra\s?rapid|rapid|normal|intermediate|poor|likely \w+)\s+metabolizer|"
                          r"(?:normal|decreased|increased|poor|possible decreased)\s+function", re.I)
STAR_RE = re.compile(r"\*\d+(?:\.\d+)?")
DOSE_RE = re.compile(r"\d+(?:\.\d+)?\s*(?:mg|mcg|µg|g)(?:/\w+)?\b", re.I)
API_URL = "https://api.anthropic.com/v1/messages"


def template_explanation(g: GeneFinding) -> dict:
    if not g.diplotypes:
        return {"summary": f"{g.gene} could not be called from this data: "
                           + "; ".join(g.messages or ["insufficient information"]) + ".",
                "uncertainty": "No genotype-based interpretation is possible for this gene.",
                "source": "template"}
    funcs = ", ".join(f"{a} = {fn or 'function not assigned'}" for a, fn in g.allele_functions.items())
    s = f"The sample's {g.gene} diplotype is {' or '.join(g.diplotypes)} ({funcs}). "
    if getattr(g, "genotype_only", False):
        # saying "CPIC classifies this as *1/*1" would dress a diplotype up as a phenotype
        s += (f"CPIC publishes no phenotype table for {g.gene}, so the result is the diplotype "
              "itself; any guideline below is keyed on the genotype.")
    else:
        s += f"CPIC classifies this as: {g.phenotype or 'no phenotype assigned'}."
    unc = []
    if g.alternatives:
        unc.append("genotypes are unphased, other lower-scoring phasings exist: "
                   + ", ".join(g.alternatives[:3]))
    if g.alleles_not_excluded:
        unc.append(f"{len(g.alleles_not_excluded)} alleles could not be excluded because some "
                   "defining positions were not called")
    if g.concordant_with_pharmcat is False:
        unc.append("PharmCAT reached a different result - see conflicts")
    return {"summary": s, "uncertainty": "; ".join(unc).capitalize() + "." if unc else
            "All defining positions were called; no phase ambiguity affects the result.",
            "source": "template"}


def validate(gene: GeneFinding, text: str) -> list[str]:
    errors = []
    allowed = set(STAR_RE.findall(" ".join(gene.diplotypes + gene.alternatives)))
    for star in set(STAR_RE.findall(text)):
        if star not in allowed:
            errors.append(f"mentions {star}, not in computed diplotypes")
    computed = (gene.phenotype or "").lower()
    for ph in set(m.group(0).lower() for m in PHENOTYPE_RE.finditer(text)):
        if ph not in computed:
            errors.append(f"mentions phenotype '{ph}' but computed is '{gene.phenotype}'")
    if DOSE_RE.search(text):
        errors.append("contains a dose")
    return errors


def _prompt(f: Findings) -> str:
    facts = [{"gene": g.gene, "status": g.status, "diplotypes": g.diplotypes,
              "phenotype": g.phenotype, "allele_functions": g.allele_functions,
              "alternatives": g.alternatives[:3], "alleles_not_excluded": len(g.alleles_not_excluded),
              "messages": g.messages} for g in f.genes]
    return ("You explain pharmacogenomic research results to a scientifically literate reader.\n"
            "Use ONLY the facts below. Do not add alleles, phenotypes, drugs or doses that are not "
            "in the facts. Do not give medical advice.\n"
            'Return JSON only: {"<GENE>": {"summary": "...", "uncertainty": "..."}} '
            "with 2-3 sentences per summary.\n\nFACTS:\n" + json.dumps(facts, indent=1))


def llm_explanations(f: Findings, model: str | None = None, api_key: str | None = None,
                     timeout: int = 60) -> dict[str, dict]:
    api_key = api_key or os.getenv("ANTHROPIC_API_KEY")
    model = model or os.getenv("PGX_LLM_MODEL") or "claude-sonnet-5-5"
    out = {g.gene: template_explanation(g) for g in f.genes}
    if not api_key:
        for v in out.values():
            v["note"] = "LLM disabled (no ANTHROPIC_API_KEY); deterministic template used"
        return out
    try:
        r = requests.post(API_URL, timeout=timeout, headers={
            "x-api-key": api_key, "anthropic-version": "2023-06-01", "content-type": "application/json"},
            json={"model": model, "max_tokens": 1500, "temperature": 0,
                  "messages": [{"role": "user", "content": _prompt(f)}]})
        r.raise_for_status()
        text = "".join(b.get("text", "") for b in r.json().get("content", []))
        data = json.loads(text[text.index("{"): text.rindex("}") + 1])
    except Exception as exc:                                   # network, JSON, API errors
        for v in out.values():
            v["note"] = f"LLM call failed ({type(exc).__name__}); template used"
        return out
    return apply_llm_output(f, data, model, out)


def apply_llm_output(f: Findings, data: dict, model: str, fallback: dict) -> dict[str, dict]:
    by_gene = {g.gene: g for g in f.genes}
    out = dict(fallback)
    for gene, exp in (data or {}).items():
        if gene not in by_gene or not isinstance(exp, dict):
            continue                                            # unknown gene: ignored
        text = f"{exp.get('summary', '')} {exp.get('uncertainty', '')}"
        errors = validate(by_gene[gene], text)
        if errors:
            out[gene] = {**fallback[gene], "note": "LLM text rejected: " + "; ".join(errors)}
        else:
            out[gene] = {"summary": exp.get("summary", ""), "uncertainty": exp.get("uncertainty", ""),
                         "source": f"llm:{model}",
                         "note": "checked for selected inconsistencies (alleles, phenotypes, doses)"}
    return out

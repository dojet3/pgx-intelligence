"""The GeT-RM consensus as an external reference for validation.

GeT-RM is a laboratory consensus across methods and sites, not absolute truth. It can be wrong, and
it is published at the resolution the contributing assays had. Two consequences shape this module:

* A disagreement is a finding to investigate in either direction, never automatically our error.
* Where the consensus itself is qualified - GeT-RM parenthesises an allele its methods did not all
  confirm - the comparison says so instead of resolving it. Scoring `(*4)` as agreement or as a
  miss would both read more into the table than it states.

Nothing here maps one nomenclature onto another. SLCO1B1 `*1B` is an older name for a haplotype
called differently today, and an equivalence invented here would be an unvalidated claim dressed up
as data processing; the verdict records the difference and the documentation explains it.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Literal

import openpyxl

Verdict = Literal["AGREE", "AMBIGUOUS", "DISAGREE", "ABSTAIN", "NO_TRUTH", "UNCERTAIN_TRUTH"]
NO_RESULT = {"nd", "n/a", "na", "-", "", "not tested", "no consensus"}
_UNCERTAIN = re.compile(r"[()\[\]?]")      # GeT-RM's markers for an unconfirmed allele


def normalise_diplotype(value: str) -> tuple[str, ...]:
    """A diplotype as an unordered pair, so `*1/*2` and `*2/*1` are the same call.

    Whitespace is stripped because the published sheet carries some. Nothing else is rewritten:
    allele names are compared as they are written.
    """
    alleles = [a.strip() for a in value.strip().split("/") if a.strip()]
    return tuple(sorted(alleles))


def is_no_result(value: str | None) -> bool:
    return value is None or value.strip().lower() in NO_RESULT


def compare_call(ours: list[str], truth: str | None) -> Verdict:
    """How our candidate diplotypes stand against one GeT-RM consensus value.

    `ABSTAIN` is kept apart from `DISAGREE` deliberately: declining to call is the behaviour this
    pipeline is built around, and counting it as a miss would punish the conservatism it exists to
    provide. `AMBIGUOUS` is kept apart from `AGREE` for the same reason in reverse - leaving the
    right answer among several candidates is not picking it.
    """
    if is_no_result(truth):
        return "NO_TRUTH"
    assert truth is not None
    if _UNCERTAIN.search(truth):
        return "UNCERTAIN_TRUTH"
    if not ours:
        return "ABSTAIN"
    wanted = normalise_diplotype(truth)
    candidates = [normalise_diplotype(o) for o in ours]
    if wanted not in candidates:
        return "DISAGREE"
    return "AGREE" if len(candidates) == 1 else "AMBIGUOUS"


def load_truth(table: Path, genes: list[str], config: dict) -> dict[str, dict[str, str]]:
    """sample -> gene -> consensus diplotype, verbatim from the published sheet.

    Genes absent from the table are absent from the result rather than being given a placeholder: a
    gene nobody characterised has no consensus, which is not the same as one that came back empty.
    """
    source = config["source"]
    book = openpyxl.load_workbook(table, read_only=True, data_only=True)
    rows = list(book[source["sheet"]].iter_rows(values_only=True))
    header = [str(c).strip() if c is not None else "" for c in rows[source["header_row"] - 1]]
    columns = {g: header.index(g) for g in genes if g in header}
    sample_at = source["sample_column"] - 1
    truth: dict[str, dict[str, str]] = {}
    for row in rows[source["header_row"]:]:
        sample = str(row[sample_at]).strip() if row[sample_at] is not None else ""
        if not sample:
            continue
        found = {}
        for gene, at in columns.items():
            value = row[at]
            text = str(value).strip() if value is not None else None
            if not is_no_result(text):
                assert text is not None
                found[gene] = text
        truth[sample] = found
    return truth

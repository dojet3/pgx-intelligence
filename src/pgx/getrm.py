"""The GeT-RM consensus as an external reference for validation.

GeT-RM is a laboratory consensus across methods and sites, not absolute truth. It can be wrong, and
it is published at the resolution the contributing assays had. Two consequences shape this module:

* A disagreement is a finding to investigate in either direction, never automatically our error.
* Where the consensus itself is qualified - GeT-RM parenthesises an allele its methods did not all
  confirm - the comparison says so instead of resolving it. Scoring `(*4)` as agreement or as a
  miss would both read more into the table than it states.

The table reports two kinds of value. Most genes get a star diplotype. Some, VKORC1 among them, get
the genotype of one named variant, under the representation that variant's reference transcript
uses, which for rs9923231 is the opposite strand to the genomic representation in the definitions
and in a VCF. Those genes are declared one at a time in `config/getrm.yaml`, each with its rsID, both
HGVS representations, an explicit allele map and a citation. No strand rule is inferred and no
complement is applied to a locus that has not been checked: a generic transformation would silently
corrupt any locus whose two representations happen to agree.

Nothing here maps one nomenclature onto another. SLCO1B1 `*1B` and `*17` are older names, and a
mapping invented here would be an unvalidated claim dressed up as data processing; the verdict
records the difference verbatim and the documentation sets out what is known about the cause.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

import openpyxl

Verdict = Literal["AGREE", "AMBIGUOUS", "DISAGREE", "ABSTAIN", "NO_TRUTH", "UNCERTAIN_TRUTH"]
NO_RESULT = {"nd", "n/a", "na", "-", "", "not tested", "no consensus"}
_UNCERTAIN = re.compile(r"[()\[\]?]")      # GeT-RM's markers for an unconfirmed allele


class GetrmError(RuntimeError):
    """The table does not match what the configuration says about it."""


@dataclass(frozen=True)
class TruthValue:
    """One consensus value, with the published text kept beside the comparable form.

    `raw` is always what the sheet says. `comparable` is what the verdict is computed from, which
    for a variant gene is the same genotype written in the genomic representation. Keeping both
    means a reader can check the translation instead of trusting it.
    """

    gene: str
    kind: Literal["star", "variant"]
    raw: str
    comparable: str
    rsid: str | None = None
    representations: dict[str, str] = field(default_factory=dict)

    def as_dict(self) -> dict:
        body: dict = {"raw": self.raw, "kind": self.kind}
        if self.comparable != self.raw:
            body["normalised"] = self.comparable
        if self.rsid:
            body["rsid"] = self.rsid
        if self.representations:
            body["representations"] = dict(self.representations)
        return body


def normalise_diplotype(value: str) -> tuple[str, ...]:
    """A diplotype as an unordered pair, so `*1/*2` and `*2/*1` are the same call.

    Whitespace is stripped because the published sheet carries some. Nothing else is rewritten:
    allele names are compared as they are written.
    """
    alleles = [a.strip() for a in value.strip().split("/") if a.strip()]
    return tuple(sorted(alleles))


def is_no_result(value: str | None) -> bool:
    return value is None or value.strip().lower() in NO_RESULT


def normalise_variant_genotype(raw: str, allele_map: dict[str, str], gene: str, rsid: str) -> str:
    """`AA` under the consensus representation -> `T/T` under the genomic one.

    Every base must be declared in the locus's own allele map. An unexpected base means the column
    does not hold what the configuration claims, so it raises rather than guessing: quietly dropping
    it would turn a configuration error into a missing comparison.
    """
    text = raw.strip().replace("/", "").replace("|", "")
    if len(text) != 2:
        raise GetrmError(f"{gene} {rsid}: expected two bases in {raw!r}")
    try:
        mapped = [allele_map[b.upper()] for b in text]
    except KeyError as exc:
        raise GetrmError(f"{gene} {rsid}: base {exc.args[0]!r} in {raw!r} is not in the allele map")\
            from exc
    return "/".join(sorted(mapped))


def compare_call(ours: list[str], truth: TruthValue | str | None) -> Verdict:
    """How our candidate calls stand against one GeT-RM consensus value.

    `ABSTAIN` is kept apart from `DISAGREE` deliberately: declining to call is the behaviour this
    pipeline is built around, and counting it as a miss would punish the conservatism it exists to
    provide. `AMBIGUOUS` is kept apart from `AGREE` for the same reason in reverse - leaving the
    right answer among several candidates is not picking it.

    A bare string is accepted so the star-gene path reads the same as before; a `TruthValue` is
    compared on its `comparable` form, with the uncertainty markers read from the published text.
    """
    raw = truth.raw if isinstance(truth, TruthValue) else truth
    if is_no_result(raw):
        return "NO_TRUTH"
    assert raw is not None
    if _UNCERTAIN.search(raw):
        return "UNCERTAIN_TRUTH"
    if not ours:
        return "ABSTAIN"
    wanted_text = truth.comparable if isinstance(truth, TruthValue) else raw
    wanted = normalise_diplotype(wanted_text)
    candidates = [normalise_diplotype(o) for o in ours]
    if wanted not in candidates:
        return "DISAGREE"
    return "AGREE" if len(candidates) == 1 else "AMBIGUOUS"


def _column_for_variant_gene(header: list[str], gene: str, spec: dict) -> int:
    """The one column whose header names this variant, identified by its rsID.

    The published headers carry line breaks and the full HGVS name, so an exact match on the gene
    name finds nothing - the bug this function exists to prevent. Matching the rsID instead, and
    requiring exactly one non-reference column, means a silent miss is impossible: either the column
    is found or the run stops.
    """
    rsid = spec["rsid"]
    needle = str(spec.get("header_contains", rsid)).lower()
    hits = [
        i for i, h in enumerate(header)
        if needle in h.lower() and "reference" not in h.lower()
    ]
    if len(hits) != 1:
        raise GetrmError(
            f"{gene}: expected exactly one column naming {rsid}, found {len(hits)}. "
            "The published table may have been revised; check config/getrm.yaml."
        )
    return hits[0]


def load_truth(table: Path, genes: list[str], config: dict) -> dict[str, dict[str, TruthValue]]:
    """sample -> gene -> consensus value, with the published text preserved on each.

    A gene the table does not cover is absent from the result rather than given a placeholder: a
    gene nobody characterised has no consensus, which is not the same as one that came back empty.
    A gene the configuration expects and the table does not have stops the run, because the last
    time that went unnoticed it was recorded as "not in the table" and published as a fact.
    """
    source = config["source"]
    variant_genes = config.get("variant_genes") or {}
    book = openpyxl.load_workbook(table, read_only=True, data_only=True)
    rows = list(book[source["sheet"]].iter_rows(values_only=True))
    header = [str(c).strip() if c is not None else "" for c in rows[source["header_row"] - 1]]

    columns: dict[str, tuple[int, Literal["star", "variant"]]] = {}
    for gene in genes:
        if gene in variant_genes:
            columns[gene] = (_column_for_variant_gene(header, gene, variant_genes[gene]), "variant")
        elif gene in header:
            columns[gene] = (header.index(gene), "star")

    missing = [g for g in variant_genes if g not in columns]
    if missing:
        raise GetrmError(f"configured variant genes not found in the table: {missing}")

    sample_at = source["sample_column"] - 1
    truth: dict[str, dict[str, TruthValue]] = {}
    for row in rows[source["header_row"]:]:
        sample = str(row[sample_at]).strip() if row[sample_at] is not None else ""
        if not sample:
            continue
        found: dict[str, TruthValue] = {}
        for gene, (at, kind) in columns.items():
            value = row[at]
            text = str(value).strip() if value is not None else None
            if is_no_result(text):
                continue
            assert text is not None
            if kind == "star":
                found[gene] = TruthValue(gene=gene, kind="star", raw=text, comparable=text)
                continue
            spec = variant_genes[gene]
            comparable = text if _UNCERTAIN.search(text) else normalise_variant_genotype(
                text, spec["allele_map"], gene, spec["rsid"]
            )
            found[gene] = TruthValue(
                gene=gene,
                kind="variant",
                raw=text,
                comparable=comparable,
                rsid=spec["rsid"],
                representations={
                    "consensus": str(spec.get("consensus_hgvs", "")),
                    "genomic": str(spec.get("genomic_hgvs", "")),
                },
            )
        truth[sample] = found
    return truth

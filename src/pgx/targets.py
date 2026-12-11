"""Stage 4 - PGx target extraction.

For every position that defines a star allele (PharmCAT/PharmVar definitions),
decide what the sample carries AND how we know it:

    OBSERVED      variant record present, QC PASS
    REF_CALL      explicit 0/0 for this site (joint-called VCF) or a passing gVCF
                  reference block covering it
    INFERRED_REF  no record at all, and the position is inside a callable/confident BED
    FAILED_QC     a record at or overlapping the position failed QC
    UNVERIFIED    such a record has QUALITY_UNKNOWN (required metrics absent)
    AMBIGUOUS     the sample carries an allele the definition does not know here, or the
                  position is overlapped by a deletion (upstream deletion or `*` allele)
    MISSING       no record and no evidence of a reference call

Core rule: an absent position is never silently converted into a reference allele,
and ANY evidence of an unresolved or unreliable variant overlapping the position -
whatever its QC status, wherever it starts - blocks a reference call.

Phase is preserved: alleles are stored in genotype order (haplotype 1, haplotype 2)
together with the phased flag and the phase set (FORMAT/PS), so the matcher can use
them as constraints.

Outputs: per-position calls (JSON) and a PharmCAT-ready VCF containing exactly
the definition positions, so our caller and PharmCAT see identical input.
"""
from __future__ import annotations

import bisect
import json
import tempfile
from collections import defaultdict
from pathlib import Path

import pysam
from pydantic import BaseModel, Field

SOURCES = ["OBSERVED", "REF_CALL", "INFERRED_REF", "FAILED_QC", "UNVERIFIED", "AMBIGUOUS", "MISSING"]
CALLED = {"OBSERVED", "REF_CALL", "INFERRED_REF"}


class PositionCall(BaseModel):
    gene: str
    chrom: str
    position: int
    rsid: str | None
    ref: str
    alts: list[str]
    source: str                         # one of SOURCES
    alleles: list[str] | None = None    # two VCF alleles in genotype order, e.g. ["G", "A"]
    phased: bool = False                # genotype written with '|'
    phase_set: int | None = None        # FORMAT/PS (None + phased = whole-chromosome phasing)
    note: str | None = None


class GeneTargets(BaseModel):
    gene: str
    positions: int
    counts: dict[str, int]
    calls: list[PositionCall]


class TargetsReport(BaseModel):
    sample: str
    callable_bed: str | None
    definitions_version: str
    genes: dict[str, GeneTargets] = Field(default_factory=dict)


# ---------------------------------------------------------------------------
def trim(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Minimal representation: drop shared suffix, then shared prefix (keep 1 anchor)."""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


class CallableRegions:
    """Fast point-in-interval lookup for a (GIAB-style) confident-region BED."""

    def __init__(self, bed: str | Path, chroms: set[str]):
        self.starts: dict[str, list[int]] = defaultdict(list)
        self.ends: dict[str, list[int]] = defaultdict(list)
        with open(bed) as fh:
            for line in fh:
                if line.startswith(("#", "track", "browser")):
                    continue
                c, s, e = line.split("\t")[:3]
                if c in chroms:
                    self.starts[c].append(int(s))
                    self.ends[c].append(int(e))
        for c in self.starts:                      # BED should be sorted; make sure
            pairs = sorted(zip(self.starts[c], self.ends[c], strict=True))
            self.starts[c] = [p[0] for p in pairs]
            self.ends[c] = [p[1] for p in pairs]

    def contains(self, chrom: str, pos: int) -> bool:
        """pos is 1-based; BED is 0-based half-open."""
        i = bisect.bisect_right(self.starts.get(chrom, []), pos - 1) - 1
        return i >= 0 and self.ends[chrom][i] >= pos


def load_definitions(defs_dir: Path, genes: list[str]) -> dict[str, dict]:
    return {g: json.loads((defs_dir / f"{g}_translation.json").read_text()) for g in genes}


def _is_symbolic(alt: str | None) -> bool:
    return alt is None or alt == "*" or alt.startswith("<")


def _gt(rec, sample: str) -> tuple | None:
    gt = rec.samples[sample].get("GT")
    return None if gt is None or any(a is None for a in gt) else tuple(gt)


def _carries(rec, sample: str) -> bool:
    gt = _gt(rec, sample)
    return gt is not None and any(a > 0 for a in gt)


def _qc(rec) -> str:
    return str(rec.info.get("QC_STATUS", "PASS"))


def _non_pass_source(statuses: list[str]) -> str:
    return "UNVERIFIED" if statuses and all(s == "QUALITY_UNKNOWN" for s in statuses) else "FAILED_QC"


def call_position(var: dict, gene: str, sample: str, records: list, gene_keys: set,
                  regions: CallableRegions | None) -> PositionCall:
    """Decide genotype + evidence for one definition position from all overlapping records."""
    pos, ref, alts = var["position"], var["ref"], list(var["alts"])
    base = dict(gene=gene, chrom=var["chromosome"], position=pos, rsid=var.get("rsid"),
                ref=ref, alts=alts)
    start0, end0 = pos - 1, pos - 1 + len(ref)                 # 0-based half-open span of REF
    own_keys = {trim(pos, ref, a): a for a in alts}

    hap = [ref, ref]
    phased, phase_set = False, None
    observed = False
    defined_seen = False                                       # a record for a defined allele exists
    failed: list[str] = []                                     # "<what>:<status>"
    blocking: list[str] = []                                   # notes for AMBIGUOUS
    ref_evidence: list[str] = []
    block_failed: list[str] = []

    for rec in records:
        if not (rec.start < end0 and rec.stop > start0):       # does not overlap the REF span
            continue
        alt = rec.alts[0] if rec.alts else None
        status = _qc(rec)

        if "REF_BLOCK" in rec.header.info and rec.info.get("REF_BLOCK"):   # gVCF reference block
            covers = rec.start <= start0 and rec.stop >= end0
            if status == "PASS" and covers:
                ref_evidence.append("gVCF reference block")
            elif covers or status != "PASS":
                block_failed.append(status if status != "PASS" else "PARTIAL_BLOCK")
            continue

        key = None if alt is None or _is_symbolic(alt) else trim(rec.pos, rec.ref or "", alt)
        if key in own_keys:                                    # a defined allele of THIS position
            defined_seen = True
            if status != "PASS":
                failed.append(f"{own_keys[key]}:{status}")
                continue
            gt = _gt(rec, sample)
            if gt is None:
                failed.append(f"{own_keys[key]}:NO_CALL")
                continue
            for i, a in enumerate(gt[:2]):
                if a == 1:
                    hap[i] = own_keys[key]
                    observed = True
            call = rec.samples[sample]
            if call.phased and any(a == 1 for a in gt):
                phased = True
                ps = call.get("PS") if "PS" in rec.format else None
                phase_set = int(ps) if ps is not None else None
            continue
        if key in gene_keys:                                   # allele of another definition position
            continue

        if alt == "*":                                         # deleted by an upstream deletion
            if _carries(rec, sample):
                blocking.append("position overlapped by an upstream deletion (*)")
            continue
        if _is_symbolic(alt):                                  # <NON_REF> split off a variant site etc.
            continue
        if _carries(rec, sample):
            if status != "PASS":
                failed.append(f"overlapping {rec.pos}{rec.ref}>{alt}:{status}")
            elif rec.start < start0:
                blocking.append(f"deletion starting at {rec.pos} spans this position")
            else:
                blocking.append("sample carries an allele not in the allele definitions")
        elif (status == "PASS" and rec.pos == pos and "HET_ALT" not in rec.info
              and _gt(rec, sample) is not None):
            ref_evidence.append("explicit 0/0 for this site")

    if failed:
        statuses = [f.rsplit(":", 1)[1] for f in failed]
        return PositionCall(**base, source=_non_pass_source(statuses), note=", ".join(failed))
    if blocking:
        return PositionCall(**base, source="AMBIGUOUS", note="; ".join(dict.fromkeys(blocking)))
    if observed:
        return PositionCall(**base, source="OBSERVED", alleles=hap, phased=phased, phase_set=phase_set)
    if defined_seen or ref_evidence:
        note = "; ".join(dict.fromkeys(ref_evidence)) or "explicit 0/0 for this site"
        return PositionCall(**base, source="REF_CALL", alleles=[ref, ref], note=note)
    if block_failed:
        return PositionCall(**base, source=_non_pass_source(block_failed),
                            note="gVCF reference block failed QC: " + ", ".join(block_failed))
    if regions is not None and regions.contains(var["chromosome"], pos):
        return PositionCall(**base, source="INFERRED_REF", alleles=[ref, ref],
                            note="absent from VCF, inside callable region")
    return PositionCall(**base, source="MISSING", note="absent from VCF, no callable-region evidence")


def extract_targets(qc_vcf: str | Path, sample: str, defs_dir: Path, genes: list[str],
                    callable_bed: str | Path | None, out_vcf: str | Path) -> TargetsReport:
    defs = load_definitions(defs_dir, genes)
    chroms = {d["chromosome"] for d in defs.values()}
    regions = CallableRegions(callable_bed, chroms) if callable_bed else None
    report = TargetsReport(sample=sample, callable_bed=str(callable_bed) if callable_bed else None,
                           definitions_version=next(iter(defs.values()))["version"])

    with pysam.VariantFile(str(qc_vcf)) as vcf:
        contig_lengths = {c: vcf.header.contigs[c].length for c in vcf.header.contigs}
        for gene, d in defs.items():
            gene_keys = {trim(v["position"], v["ref"], a) for v in d["variants"] for a in v["alts"]}
            calls = []
            for v in d["variants"]:
                # tabix returns every record OVERLAPPING the REF span, incl. upstream deletions
                records = list(vcf.fetch(d["chromosome"], v["position"] - 1,
                                         v["position"] - 1 + len(v["ref"])))
                calls.append(call_position(v, gene, sample, records, gene_keys, regions))
            counts = {s: sum(c.source == s for c in calls) for s in SOURCES}
            report.genes[gene] = GeneTargets(gene=gene, positions=len(calls),
                                             counts=counts, calls=calls)

    write_pharmcat_vcf(report, sample, contig_lengths, out_vcf)
    return report


def write_pharmcat_vcf(report: TargetsReport, sample: str, contig_lengths: dict,
                       out_vcf: str | Path) -> None:
    """One record per definition position; GT ./. unless the call is trustworthy."""
    hdr = pysam.VariantHeader()
    calls = [c for g in report.genes.values() for c in g.calls]
    for chrom in dict.fromkeys(sorted({c.chrom for c in calls},
                                      key=lambda x: int(x[3:]) if x[3:].isdigit() else 99)):
        hdr.contigs.add(chrom, length=contig_lengths.get(chrom))
    hdr.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    hdr.add_line('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">')
    hdr.add_line('##INFO=<ID=PX,Number=.,Type=String,Description="Gene">')
    hdr.add_line('##INFO=<ID=EVIDENCE,Number=1,Type=String,Description="Stage 4 call source">')
    hdr.add_sample(sample)
    order = {c: i for i, c in enumerate(hdr.contigs)}
    calls.sort(key=lambda c: (order[c.chrom], c.position))

    with tempfile.TemporaryDirectory() as tmp:
        plain = Path(tmp) / "t.vcf"
        with pysam.VariantFile(str(plain), "w", header=hdr) as out:
            for c in calls:
                rec = out.new_record(contig=c.chrom, start=c.position - 1,
                                     alleles=[c.ref, *c.alts], id=c.rsid or None)
                rec.info["PX"] = c.gene
                rec.info["EVIDENCE"] = c.source
                if c.source in CALLED and c.alleles:
                    allele_list = [c.ref, *c.alts]
                    rec.samples[sample]["GT"] = tuple(allele_list.index(a) for a in c.alleles)
                    if c.phased:
                        rec.samples[sample].phased = True
                        if c.phase_set is not None:
                            rec.samples[sample]["PS"] = c.phase_set
                else:
                    rec.samples[sample]["GT"] = (None, None)
                out.write(rec)
        pysam.tabix_compress(str(plain), str(out_vcf), force=True)
        pysam.tabix_index(str(out_vcf), preset="vcf", force=True)

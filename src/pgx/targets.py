"""Stage 4 - PGx target extraction.

For every position that defines a star allele (PharmCAT/PharmVar definitions),
decide what the sample carries AND how we know it:

    OBSERVED      variant record present, QC PASS
    REF_CALL      explicit 0/0 genotype in the VCF, QC PASS (joint-called VCFs)
    INFERRED_REF  no record, but the position is inside a callable/confident BED
    FAILED_QC     record present but QC failed       -> treated as missing
    AMBIGUOUS     sample carries an allele the definition does not know,
                  or the position is deleted by an upstream deletion (*)
    MISSING       no record and no evidence of a reference call

The core rule: an absent position is never silently converted into a reference
allele. Only INFERRED_REF (with a BED that says the region was callable) or an
explicit REF_CALL can produce a reference genotype.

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

SOURCES = ["OBSERVED", "REF_CALL", "INFERRED_REF", "FAILED_QC", "AMBIGUOUS", "MISSING"]
CALLED = {"OBSERVED", "REF_CALL", "INFERRED_REF"}


class PositionCall(BaseModel):
    gene: str
    chrom: str
    position: int
    rsid: str | None
    ref: str
    alts: list[str]
    source: str                         # one of SOURCES
    alleles: list[str] | None = None    # two VCF alleles, e.g. ["G", "A"]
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


def _records_by_key(vcf: pysam.VariantFile, chrom: str, start: int, end: int):
    """Index the QC'd records of a region by trimmed (pos, ref, alt)."""
    by_key, by_pos = {}, defaultdict(list)
    for rec in vcf.fetch(chrom, max(0, start - 1), end):
        alt = rec.alts[0] if rec.alts else None
        if alt is None:
            continue
        if alt == "*" or alt.startswith("<"):
            by_pos[rec.pos].append(rec)
            continue
        by_key[trim(rec.pos, rec.ref or "", alt)] = rec
        by_pos[rec.pos].append(rec)
    return by_key, by_pos


def _copies(rec, sample: str) -> int | None:
    gt = rec.samples[sample].get("GT")
    if gt is None or any(a is None for a in gt):
        return None
    return sum(1 for a in gt if a == 1)


def call_position(var: dict, gene: str, sample: str, by_key: dict, by_pos: dict,
                  regions: CallableRegions | None) -> PositionCall:
    pos, ref, alts = var["position"], var["ref"], list(var["alts"])
    base = dict(gene=gene, chrom=var["chromosome"], position=pos, rsid=var.get("rsid"),
                ref=ref, alts=alts)

    alt_copies: dict[str, int] = {}
    qc_failed, seen_any = [], False
    for alt in alts:
        rec = by_key.get(trim(pos, ref, alt))
        if rec is None:
            continue
        seen_any = True
        status = rec.info.get("QC_STATUS", "PASS")
        if status != "PASS":
            qc_failed.append(f"{alt}:{status}")
            continue
        n = _copies(rec, sample)
        if n is None:
            qc_failed.append(f"{alt}:NO_CALL")
        elif n:
            alt_copies[alt] = n

    # Other records starting at this position: spanning deletions, undefined alleles,
    # explicit reference calls from joint genotyping.
    other_alt_copies, ref_call_ok, star = 0, False, False
    for rec in by_pos.get(pos, []):
        alt = rec.alts[0]
        key = trim(rec.pos, rec.ref, alt) if not (alt == "*" or alt.startswith("<")) else None
        if key is not None and key in {trim(pos, ref, a) for a in alts}:
            continue
        n = _copies(rec, sample)
        if alt == "*" and n:
            star = True
        elif n and rec.info.get("QC_STATUS") == "PASS" and rec.ref[0] == ref[0]:
            other_alt_copies = max(other_alt_copies, n)
        elif n == 0 and rec.info.get("QC_STATUS") == "PASS" and "HET_ALT" not in rec.info:
            ref_call_ok = True

    if qc_failed:
        return PositionCall(**base, source="FAILED_QC", note=", ".join(qc_failed))
    if star:
        return PositionCall(**base, source="AMBIGUOUS",
                            note="position overlapped by an upstream deletion (*)")
    if other_alt_copies:
        return PositionCall(**base, source="AMBIGUOUS",
                            note="sample carries an allele not in the allele definitions")

    total = sum(alt_copies.values())
    if total:
        alleles = [ref] * (2 - total)              # REF first, then ALTs
        alleles += [a for a, n in alt_copies.items() for _ in range(n)]
        return PositionCall(**base, source="OBSERVED", alleles=alleles[:2])
    if seen_any or ref_call_ok:
        return PositionCall(**base, source="REF_CALL", alleles=[ref, ref])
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
            ps = [v["position"] for v in d["variants"]]
            by_key, by_pos = _records_by_key(vcf, d["chromosome"], min(ps), max(ps) + 50)
            calls = [call_position(v, gene, sample, by_key, by_pos, regions) for v in d["variants"]]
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
                else:
                    rec.samples[sample]["GT"] = (None, None)
                out.write(rec)
        pysam.tabix_compress(str(plain), str(out_vcf), force=True)
        pysam.tabix_index(str(out_vcf), preset="vcf", force=True)

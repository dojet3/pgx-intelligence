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
    """Callable / confident-region BED with merged intervals and full-span containment."""

    def __init__(self, bed: str | Path, chroms: set[str]):
        raw: dict[str, list[tuple[int, int]]] = defaultdict(list)
        with open(bed) as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                c, s, e = line.split()[:3]
                if c in chroms:
                    raw[c].append((int(s), int(e)))
        self.starts: dict[str, list[int]] = {}
        self.ends: dict[str, list[int]] = {}
        for c, ivs in raw.items():                 # sort and merge overlapping / touching intervals
            merged: list[list[int]] = []
            for s0, e0 in sorted(ivs):
                if merged and s0 <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e0)
                else:
                    merged.append([s0, e0])
            self.starts[c] = [m[0] for m in merged]
            self.ends[c] = [m[1] for m in merged]

    def contains_span(self, chrom: str, start0: int, end0: int) -> bool:
        """True if the 0-based half-open span [start0, end0) lies entirely inside ONE merged interval."""
        starts = self.starts.get(chrom, [])
        i = bisect.bisect_right(starts, start0) - 1
        return i >= 0 and self.ends[chrom][i] >= end0

    def contains(self, chrom: str, pos: int) -> bool:
        """Single 1-based position."""
        return self.contains_span(chrom, pos - 1, pos)


def load_definitions(defs_dir: Path, genes: list[str]) -> dict[str, dict]:
    return {g: json.loads((defs_dir / f"{g}_translation.json").read_text()) for g in genes}


def _is_symbolic(alt: str | None) -> bool:
    return alt is None or alt == "*" or alt.startswith("<")


def _gt_status(rec, sample: str) -> tuple[tuple | None, str | None]:
    """(genotype, problem). problem: None | 'PARTIAL_GENOTYPE' | 'UNSUPPORTED_PLOIDY' | 'NO_CALL'."""
    gt = rec.samples[sample].get("GT")
    if gt is None or all(a is None for a in gt):
        return None, "NO_CALL"
    if len(gt) != 2:
        return None, "UNSUPPORTED_PLOIDY"
    if any(a is None for a in gt):
        return None, "PARTIAL_GENOTYPE"
    return tuple(gt), None


def _qc(rec) -> str:
    return str(rec.info.get("QC_STATUS", "PASS"))


def _non_pass_source(statuses: list[str]) -> str:
    return "UNVERIFIED" if statuses and all(s == "QUALITY_UNKNOWN" for s in statuses) else "FAILED_QC"


def _effect(rec) -> tuple[tuple[int, int], int | None]:
    """Reference bases a record changes, as a 0-based half-open span, plus the
    0-based boundary where an insertion adds bases (None if not an insertion).
    Anchor bases of indels are unchanged and therefore excluded."""
    alt = rec.alts[0] if rec.alts else None
    if alt is None or _is_symbolic(alt):
        return (rec.start, rec.stop), None                       # unknown effect: whole span
    p, r, a = trim(rec.pos, rec.ref or "", alt)
    anchored = len(r) != len(a) and r[0] == a[0]
    if anchored and len(r) == 1:                                 # pure insertion after base p
        return (p, p), p
    if anchored:                                                 # deletion: bases p+1 .. p+len(r)-1
        return (p, p - 1 + len(r)), None
    return (p - 1, p - 1 + len(r)), None                         # SNV / MNV / complex


def _interacts(rec, start0: int, end0: int, own_insertion_points: set[int]) -> bool:
    (s0, e0), ins = _effect(rec)
    if ins is not None:
        return start0 < ins < end0 or ins in own_insertion_points
    return s0 < end0 and e0 > start0


def _covered(intervals: list[tuple[int, int]], start0: int, end0: int) -> bool:
    pos = start0
    for s0, e0 in sorted(intervals):
        if s0 > pos:
            break
        pos = max(pos, e0)
        if pos >= end0:
            return True
    return pos >= end0


def _reconcile(ref: str, own_ev: dict, conflicts: list[str], confirmed: list[str]):
    """Combine all records of the defined alleles into one diploid genotype.

    * Equivalent records (same allele, same dosage) are de-duplicated: 0/1 and 1/0 without
      phase are the SAME heterozygous genotype, never a homozygote.
    * Records that disagree on an allele's dosage (e.g. 0/0 vs 1/1) are a contradiction.
    * Unphased ordering is never treated as phase. Phase is used only when every carried
      allele has phased records that agree (same PS, same orientation); records that put
      two alleles on the same haplotype, or one allele on both orientations within a
      phase set, are a contradiction. Otherwise the genotype is reported unphased.
    * Split multiallelic records (1/2 -> 1/0 + 0/1) reconstruct to the two ALTs.
    Returns (haplotypes, phased, phase_set, note, observed).
    """
    dosage: dict[str, int] = {}
    claims: dict[str, set[tuple[int | None, tuple]]] = {}
    unphased_carrier: set[str] = set()
    for allele, evs in own_ev.items():
        doses = {e[0] for e in evs}
        if len(doses) > 1:
            conflicts.append(f"records disagree on the dosage of {allele} ({sorted(doses)} copies)")
            continue
        dosage[allele] = doses.pop()
        if not dosage[allele]:
            if any(not e[4] for e in evs):              # a real 0/0 (not 'not this ALT' of a split)
                confirmed.append("explicit 0/0 for this site")
            continue
        for _dose, gt, is_phased, ps, _het_alt in evs:
            if is_phased:
                claims.setdefault(allele, set()).add((ps, tuple(gt)))
            else:
                unphased_carrier.add(allele)
        for ps in {c[0] for c in claims.get(allele, set())}:
            orients = {gt for p, gt in claims[allele] if p == ps}
            if len(orients) > 1:
                conflicts.append(f"phased records place {allele} on different haplotypes in phase set {ps}")

    carried = {a: d for a, d in dosage.items() if d}
    total = sum(carried.values())
    if total > 2:
        conflicts.append(f"{total} allele copies for a diploid genotype")
    if conflicts or not carried:
        return [ref, ref], False, None, None, False

    phase_sets = {c[0] for a in carried for c in claims.get(a, set())}
    fully_phased = (not unphased_carrier & set(carried) and all(a in claims for a in carried)
                    and len(phase_sets) == 1 and all(len(claims[a]) == 1 for a in carried))
    if fully_phased:
        hap = [ref, ref]
        for a in carried:
            (_ps, gt), = claims[a]
            for i, x in enumerate(gt):
                if x == 1:
                    if hap[i] != ref:
                        conflicts.append(f"phased records put {hap[i]} and {a} on haplotype {i + 1}")
                    hap[i] = a
        if conflicts:
            return [ref, ref], False, None, None, False
        return hap, True, next(iter(phase_sets)), None, True

    hap = [ref] * (2 - total) + [a for a, d in carried.items() for _ in range(d)]
    note = ("phase information incomplete or inconsistent across records; treated as unphased"
            if any(a in claims for a in carried) else None)
    return hap, False, None, note, True


def call_position(var: dict, gene: str, sample: str, records: list, gene_keys: set,
                  regions: CallableRegions | None) -> PositionCall:
    """Decide genotype + evidence for one definition position from all overlapping records.

    Evidence classes, in order of precedence:
      unreliable  - a relevant record failed QC, lacks metrics, or has a partial / non-diploid
                    genotype -> FAILED_QC / UNVERIFIED (never a reference call)
      conflicting - records disagree about the alleles on a haplotype -> AMBIGUOUS
      blocking    - the sample carries a (passing) change here that the definition does not
                    describe: unknown allele, deletion, '*', symbolic allele, or an allele of
                    another definition position that alters these bases -> AMBIGUOUS
      observed    - defined allele(s) carried -> OBSERVED
      confirmed   - passing 0/0 for this site, or passing gVCF blocks covering the whole REF
                    span -> REF_CALL
      inferred    - no record at all and the WHOLE REF span is inside the callable BED
                    -> INFERRED_REF; otherwise MISSING
    """
    pos, ref, alts = var["position"], var["ref"], list(var["alts"])
    base = dict(gene=gene, chrom=var["chromosome"], position=pos, rsid=var.get("rsid"),
                ref=ref, alts=alts)
    start0, end0 = pos - 1, pos - 1 + len(ref)                 # 0-based half-open REF span
    own_keys = {trim(pos, ref, a): a for a in alts}
    own_ins = {k[0] for k in own_keys if len(k[1]) == 1 and len(k[2]) > 1 and k[1][0] == k[2][0]}

    # per defined allele: (dosage, GT, phased, PS, from het-alt split) for every record
    own_ev: dict[str, list[tuple[int, tuple, bool, int | None, bool]]] = {}
    unreliable: list[str] = []                                 # "<what>:<status>"
    conflicts: list[str] = []
    blocking: list[str] = []
    confirmed: list[str] = []
    passing_blocks: list[tuple[int, int]] = []

    for rec in records:
        if not (rec.start < end0 and rec.stop > start0):       # does not touch the REF span
            continue
        alt = rec.alts[0] if rec.alts else None
        status = _qc(rec)

        if "REF_BLOCK" in rec.header.info and rec.info.get("REF_BLOCK"):
            if status == "PASS":
                passing_blocks.append((rec.start, rec.stop))
            else:
                unreliable.append(f"gVCF reference block:{status}")
            continue

        key = None if _is_symbolic(alt) else trim(rec.pos, rec.ref or "", alt or "")
        gt, problem = _gt_status(rec, sample)

        if key in own_keys:                                    # a defined allele of THIS position
            allele = own_keys[key]
            if status != "PASS":
                unreliable.append(f"{allele}:{status}")
                continue
            if gt is None:
                unreliable.append(f"{allele}:{problem}")
                continue
            call = rec.samples[sample]
            ps = call.get("PS") if "PS" in rec.format else None
            own_ev.setdefault(allele, []).append(
                (sum(1 for a in gt if a == 1), gt, bool(call.phased), int(ps) if ps is not None else None,
                 "HET_ALT" in rec.info))
            continue

        if not _interacts(rec, start0, end0, own_ins):         # overlaps, but changes nothing here
            continue
        what = "overlapping *" if alt == "*" else f"overlapping {rec.pos} {rec.ref}>{alt}"
        if status != "PASS":
            if gt is not None and not any(gt) and _is_symbolic(alt):
                continue        # '*' / symbolic placeholder (always UNSUPPORTED) the sample does not carry
            # carried, unknown, or non-carriage that QC could not confirm: not a reference call
            unreliable.append(f"{what}:{'UNSUPPORTED_ALLELE' if status == 'UNSUPPORTED' else status}")
            continue
        if gt is None:
            unreliable.append(f"{what}:{problem}")
            continue
        if not any(gt):                                        # confirmed non-carriage of that variant
            if rec.pos == pos and "HET_ALT" not in rec.info and key is not None:
                confirmed.append("explicit 0/0 for this site")
            continue
        if alt == "*":
            blocking.append("position overlapped by an upstream deletion (*)")
        elif _is_symbolic(alt):
            blocking.append(f"symbolic allele {alt} overlaps this position")
        elif key in gene_keys:
            blocking.append(f"allele of another definition position ({rec.pos} {rec.ref}>{alt}) "
                            "changes these bases")
        elif rec.start < start0:
            blocking.append(f"deletion starting at {rec.pos} spans this position")
        else:
            blocking.append("sample carries an allele not in the allele definitions")

    hap, phased, phase_set, phase_note, observed = _reconcile(ref, own_ev, conflicts, confirmed)
    if unreliable:
        statuses = [u.rsplit(":", 1)[1] for u in unreliable]
        return PositionCall(**base, source=_non_pass_source(statuses), note=", ".join(unreliable))
    if conflicts:
        return PositionCall(**base, source="AMBIGUOUS", note="conflicting genotype records: "
                            + "; ".join(conflicts))
    if blocking:
        return PositionCall(**base, source="AMBIGUOUS", note="; ".join(dict.fromkeys(blocking)))
    if observed:
        return PositionCall(**base, source="OBSERVED", alleles=hap, phased=phased,
                            phase_set=phase_set, note=phase_note)
    if confirmed:
        return PositionCall(**base, source="REF_CALL", alleles=[ref, ref],
                            note="; ".join(dict.fromkeys(confirmed)))
    if passing_blocks and _covered(passing_blocks, start0, end0):
        return PositionCall(**base, source="REF_CALL", alleles=[ref, ref], note="gVCF reference block")
    if passing_blocks:                                         # blocks cover only part of the REF span
        return PositionCall(**base, source="MISSING", note="gVCF reference blocks cover only part of "
                            "this position")
    if regions is not None and regions.contains_span(var["chromosome"], start0, end0):
        return PositionCall(**base, source="INFERRED_REF", alleles=[ref, ref],
                            note="absent from VCF; whole REF span inside callable region")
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

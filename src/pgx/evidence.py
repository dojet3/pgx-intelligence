"""Stage 7 - evidence integration.

Merges every stage into one immutable `Findings` object (findings.json): the
single source of truth the report, the API, the frontend and the optional LLM
layer all read from. Disagreements between our matcher and PharmCAT are kept
and surfaced, never silently resolved.
"""
from __future__ import annotations

from datetime import UTC, datetime

from pydantic import BaseModel, Field

from . import __version__
from .annotation import Annotation
from .interpretation.matcher import GeneResult, NoCallDetail, ResolvingPosition, short_name
from .interpretation.pharmcat import PharmcatResult
from .interpretation.pharmcat_native import NativeCrossCheck
from .interpretation.recommendations import DrugGuidance
from .targets import TargetsReport, trim

STATIC_LIMITATIONS = [
    "Research use only. Not clinically validated; must not be used for treatment decisions.",
    "CYP2D6 is not analysed: its structural variants, copy-number changes and CYP2D7 hybrids "
    "cannot be called from a SNV/indel VCF.",
    "Only star alleles in the PharmVar/CPIC definitions (via PharmCAT) can be identified; "
    "novel alleles appear as no-call or ambiguous.",
    "Guidance that also depends on genes outside this panel (e.g. CYP2D6, CYP4F2, HLA-B, "
    "ABCG2, CYP2B6) is evaluated with those genes as 'No Result', as CPIC specifies.",
]


class EvidenceVariant(BaseModel):
    position: int
    rsid: str | None
    genotype: list[str] | None
    alt: str | None = None                       # the carried ALT this row annotates
    source: str
    consequence: str | None = None
    hgvsp: str | None = None
    gnomad_af: float | None = None
    clinvar: str | None = None


class GeneFinding(BaseModel):
    gene: str
    status: str
    diplotypes: list[str]
    phenotype: str | None
    activity_score: str | None = None            # only when every candidate agrees
    activity_scores: list[str] = Field(default_factory=list)
    competing_outcomes: list[str] = Field(default_factory=list)
    compatible_diplotypes: int = 0
    allele_functions: dict[str, str | None] = Field(default_factory=dict)
    alternatives: list[str] = Field(default_factory=list)
    evidence_variants: list[EvidenceVariant] = Field(default_factory=list)
    positions_total: int = 0
    position_sources: dict[str, int] = Field(default_factory=dict)
    alleles_not_excluded: list[str] = Field(default_factory=list)
    # CPIC publishes no phenotype table for some genes (VKORC1, CYP4F2). Their `phenotype` field
    # holds the diplotype, so every surface must say so rather than presenting it as a phenotype.
    genotype_only: bool = False
    resolving_positions: list[ResolvingPosition] = Field(default_factory=list)   # what would settle it
    no_call_detail: NoCallDetail | None = None   # policy no-call: counts, threshold, labelled hypothetical
    messages: list[str] = Field(default_factory=list)
    diplotype_resolution: str = "NONE"
    phenotype_resolution: str = "NONE"
    pharmcat_diplotypes: list[str] | None = None
    pharmcat_phenotypes: list[str] | None = None
    pharmcat_activity_scores: list[str] | None = None
    concordant_with_pharmcat: bool | None = None          # diplotypes (algorithm-level)
    phenotype_concordant_with_pharmcat: bool | None = None


class Findings(BaseModel):
    sample: str                          # sample ID as written in the VCF (display only)
    storage_id: str | None = None        # safe folder name under outputs/
    generated_at: str
    pipeline_version: str
    research_only: bool = True
    provenance: dict = Field(default_factory=dict)
    quality: dict = Field(default_factory=dict)
    genes: list[GeneFinding] = Field(default_factory=list)
    drug_guidance: DrugGuidance = Field(default_factory=DrugGuidance)
    conflicts: list[str] = Field(default_factory=list)
    native_crosscheck: NativeCrossCheck | None = None    # optional stage 7b (PharmCAT's own pipeline)
    guidance_comparison: dict = Field(default_factory=dict)  # CPIC drugs: pipeline vs PharmCAT
    limitations: list[str] = Field(default_factory=list)
    explanations: dict[str, dict] = Field(default_factory=dict)


def defn_has_phenotypes(r: GeneResult) -> bool:
    """Single-SNP genes (VKORC1) have no CPIC phenotype table: compare diplotypes only."""
    return any(d.activity_score or (d.phenotype and d.phenotype != short_name(d.name)) for d in r.diplotypes)


def integrate(sample: str, targets: TargetsReport, gene_results: dict[str, GeneResult],
              annotations: dict[str, Annotation], pharmcat: PharmcatResult | None,
              guidance: DrugGuidance, quality: dict, provenance: dict) -> Findings:
    f = Findings(sample=sample, generated_at=datetime.now(UTC).isoformat(timespec="seconds"),
                 pipeline_version=__version__, provenance=provenance, quality=quality,
                 drug_guidance=guidance, limitations=list(STATIC_LIMITATIONS))
    # Annotations are joined on the FULL allele (chrom, trimmed pos/ref/alt), never on the
    # position alone: at a multiallelic site each ALT has its own consequence.
    ann_by_allele: dict[tuple[str, int, str, str], Annotation] = {}
    for a in annotations.values():
        chrom, pos, ref, alt = a.key.split(":")
        ann_by_allele[(chrom, *trim(int(pos), ref, alt))] = a

    for gene, r in gene_results.items():
        t = targets.genes[gene]
        known = sorted({d.phenotype for d in r.diplotypes if d.phenotype})
        gf = GeneFinding(
            gene=gene, status=r.status, diplotypes=[d.name for d in r.diplotypes],
            # one phenotype / activity score only when every candidate agrees; otherwise all are listed
            phenotype=(known[0] if len(known) == 1 else " | ".join(known) or None),
            activity_score=(r.activity_scores[0] if len(r.activity_scores) == 1
                            and all(d.activity_score for d in r.diplotypes) else None),
            activity_scores=r.activity_scores,
            allele_functions={a: fn for d in r.diplotypes
                              for a, fn in ((d.allele1, d.function1), (d.allele2, d.function2))},
            alternatives=r.alternatives, positions_total=t.positions, position_sources=t.counts,
            alleles_not_excluded=r.alleles_not_excluded, messages=r.messages,
            resolving_positions=r.resolving_positions, no_call_detail=r.no_call_detail,
            genotype_only=bool(r.diplotypes) and not defn_has_phenotypes(r),
            competing_outcomes=r.competing_outcomes, compatible_diplotypes=r.compatible_diplotypes,
            diplotype_resolution=r.diplotype_resolution, phenotype_resolution=r.phenotype_resolution)
        for c in t.calls:
            if c.source not in ("OBSERVED", "AMBIGUOUS", "FAILED_QC", "UNVERIFIED"):
                continue
            carried: list[str | None] = list(dict.fromkeys(a for a in (c.alleles or []) if a != c.ref))
            carried = carried or [None]
            for carried_alt in carried:              # one row per carried ALT (multiallelic sites)
                ann = ann_by_allele.get((c.chrom, *trim(c.position, c.ref, carried_alt))) if carried_alt else None
                gf.evidence_variants.append(EvidenceVariant(
                    position=c.position, rsid=c.rsid or (ann.rsid if ann else None), genotype=c.alleles,
                    alt=carried_alt, source=c.source, consequence=ann.consequence if ann else None,
                    hgvsp=ann.hgvsp if ann else None, gnomad_af=ann.gnomad_genomes_af if ann else None,
                    clinvar=ann.clinvar if ann else None))
        if pharmcat and pharmcat.available and gene in pharmcat.calls:
            pc = pharmcat.calls[gene]
            gf.pharmcat_diplotypes = [] if pc.uncallable else pc.diplotypes
            gf.pharmcat_phenotypes = [] if pc.uncallable else sorted(
                {v["phenotype"] for v in pc.per_diplotype.values() if v["phenotype"]})
            gf.pharmcat_activity_scores = [] if pc.uncallable else sorted(set(pc.activity_scores))
            gf.concordant_with_pharmcat = set(gf.diplotypes) == set(gf.pharmcat_diplotypes)
            # phenotype + activity score compared PER DIPLOTYPE, for diplotypes both tools report
            if defn_has_phenotypes(r) and not pc.uncallable:
                diffs = []
                for d in r.diplotypes:
                    theirs = pc.per_diplotype.get(d.name)
                    if theirs is None:
                        continue
                    if (d.phenotype, d.activity_score) != (theirs["phenotype"], theirs["activity_score"]):
                        diffs.append(f"{d.name}: pipeline {d.phenotype}/{d.activity_score} vs "
                                     f"PharmCAT {theirs['phenotype']}/{theirs['activity_score']}")
                shared = [d for d in r.diplotypes if d.name in pc.per_diplotype]
                gf.phenotype_concordant_with_pharmcat = (not diffs) if shared else None
                if diffs:
                    f.conflicts.append(f"{gene}: phenotype/activity score differs - " + "; ".join(diffs))
            if not gf.concordant_with_pharmcat:
                f.conflicts.append(
                    f"{gene}: pipeline={gf.diplotypes or 'no call'} vs PharmCAT="
                    f"{gf.pharmcat_diplotypes or 'no call'} ({r.status})")
        f.genes.append(gf)

    if pharmcat and pharmcat.available and pharmcat.error is None:
        ours = sorted({m.drug.lower() for m in guidance.matched})
        pc_drugs = pharmcat.cpic_drugs
        unresolved = [g.gene for g in f.genes
                      if g.status in ("NO_CALL", "AMBIGUOUS") or g.phenotype_resolution in ("UNKNOWN", "NONE")]
        f.guidance_comparison = {"pipeline_only": sorted(set(ours) - set(pc_drugs)),
                                 "pharmcat_only": sorted(set(pc_drugs) - set(ours)),
                                 "both": len(set(ours) & set(pc_drugs)),
                                 "concordant": set(ours) == set(pc_drugs),
                                 "genes_not_resolved_by_pipeline": unresolved,
                                 "note": "a difference may be explained by unresolved genes; "
                                         "causality is not established"}
        if not f.guidance_comparison["concordant"]:
            why = (f" - possibly related to genes the pipeline did not resolve ({', '.join(unresolved)}); "
                   "it gives no guidance for unresolved genes") if unresolved else ""
            f.conflicts.append("CPIC drug guidance differs from PharmCAT: "
                               f"pipeline only {f.guidance_comparison['pipeline_only']}, "
                               f"PharmCAT only {f.guidance_comparison['pharmcat_only']}{why}")

    if quality.get("ingestion", {}).get("is_gvcf"):
        f.limitations.append("Input is a gVCF: passing reference blocks were used as evidence for "
                             "reference genotypes; positions not covered by a block or variant record "
                             "were inferred only where a callable-region BED was supplied.")
    else:
        f.limitations.append("Input is a variant-only VCF: reference genotypes at absent positions "
                             "were inferred only where a callable-region BED was supplied.")
    if not quality.get("ingestion", {}).get("phased_genotypes"):
        f.limitations.append("Genotypes are unphased: when several heterozygous variants occur in a "
                             "gene, the reported diplotype is the highest-scoring phasing.")
    return f

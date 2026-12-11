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
from .interpretation.matcher import GeneResult, short_name
from .interpretation.pharmcat import PharmcatResult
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
    activity_score: str | None = None
    allele_functions: dict[str, str | None] = Field(default_factory=dict)
    alternatives: list[str] = Field(default_factory=list)
    evidence_variants: list[EvidenceVariant] = Field(default_factory=list)
    positions_total: int = 0
    position_sources: dict[str, int] = Field(default_factory=dict)
    alleles_not_excluded: list[str] = Field(default_factory=list)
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
        phen = {d.phenotype for d in r.diplotypes}
        gf = GeneFinding(
            gene=gene, status=r.status, diplotypes=[d.name for d in r.diplotypes],
            phenotype=phen.pop() if len(phen) == 1 else (" | ".join(sorted(p for p in phen if p)) or None),
            activity_score=next((d.activity_score for d in r.diplotypes if d.activity_score), None),
            allele_functions={a: fn for d in r.diplotypes
                              for a, fn in ((d.allele1, d.function1), (d.allele2, d.function2))},
            alternatives=r.alternatives, positions_total=t.positions, position_sources=t.counts,
            alleles_not_excluded=r.alleles_not_excluded, messages=r.messages,
            diplotype_resolution=r.diplotype_resolution, phenotype_resolution=r.phenotype_resolution)
        for c in t.calls:
            if c.source in ("OBSERVED", "AMBIGUOUS", "FAILED_QC", "UNVERIFIED"):
                carried = [a for a in (c.alleles or []) if a != c.ref]
                ann = next((ann_by_allele.get((c.chrom, *trim(c.position, c.ref, alt)))
                            for alt in carried if (c.chrom, *trim(c.position, c.ref, alt)) in ann_by_allele),
                           None)
                gf.evidence_variants.append(EvidenceVariant(
                    position=c.position, rsid=c.rsid or (ann.rsid if ann else None), genotype=c.alleles,
                    source=c.source, consequence=ann.consequence if ann else None,
                    hgvsp=ann.hgvsp if ann else None, gnomad_af=ann.gnomad_genomes_af if ann else None,
                    clinvar=ann.clinvar if ann else None))
        if pharmcat and pharmcat.available and gene in pharmcat.calls:
            pc = pharmcat.calls[gene]
            gf.pharmcat_diplotypes = [] if pc.uncallable else pc.diplotypes
            # PharmCAT writes "n/a" where CPIC assigns no phenotype; we store None - same meaning
            gf.pharmcat_phenotypes = [] if pc.uncallable else sorted(set(pc.phenotypes) - {"n/a"})
            gf.pharmcat_activity_scores = [] if pc.uncallable else sorted(set(pc.activity_scores))
            gf.concordant_with_pharmcat = set(gf.diplotypes) == set(gf.pharmcat_diplotypes)
            ours_ph = sorted({d.phenotype for d in r.diplotypes if d.phenotype})
            ours_as = sorted({d.activity_score for d in r.diplotypes if d.activity_score})
            if defn_has_phenotypes(r):
                gf.phenotype_concordant_with_pharmcat = (ours_ph == gf.pharmcat_phenotypes
                                                         and ours_as == gf.pharmcat_activity_scores)
            if not gf.concordant_with_pharmcat:
                f.conflicts.append(
                    f"{gene}: pipeline={gf.diplotypes or 'no call'} vs PharmCAT="
                    f"{gf.pharmcat_diplotypes or 'no call'} ({r.status})")
            elif gf.phenotype_concordant_with_pharmcat is False:
                f.conflicts.append(f"{gene}: same diplotypes but phenotype/activity score differs - "
                                   f"pipeline={ours_ph} {ours_as} vs PharmCAT="
                                   f"{gf.pharmcat_phenotypes} {gf.pharmcat_activity_scores}")
        f.genes.append(gf)

    if pharmcat and pharmcat.available and pharmcat.error is None:
        ours = sorted({m.drug.lower() for m in guidance.matched})
        theirs = pharmcat.cpic_drugs
        unresolved = [g.gene for g in f.genes if g.status in ("NO_CALL", "AMBIGUOUS")]
        f.guidance_comparison = {"pipeline_only": sorted(set(ours) - set(theirs)),
                                 "pharmcat_only": sorted(set(theirs) - set(ours)),
                                 "both": len(set(ours) & set(theirs)),
                                 "concordant": set(ours) == set(theirs),
                                 "genes_not_resolved_by_pipeline": unresolved}
        if not f.guidance_comparison["concordant"]:
            why = (f" - expected, because the pipeline did not resolve {', '.join(unresolved)} "
                   "and gives no guidance for unresolved genes") if unresolved else ""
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

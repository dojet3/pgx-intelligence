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
from .interpretation.matcher import GeneResult
from .interpretation.pharmcat import PharmcatResult
from .interpretation.recommendations import DrugGuidance
from .targets import TargetsReport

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
    pharmcat_diplotypes: list[str] | None = None
    concordant_with_pharmcat: bool | None = None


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
    limitations: list[str] = Field(default_factory=list)
    explanations: dict[str, dict] = Field(default_factory=dict)


def integrate(sample: str, targets: TargetsReport, gene_results: dict[str, GeneResult],
              annotations: dict[str, Annotation], pharmcat: PharmcatResult | None,
              guidance: DrugGuidance, quality: dict, provenance: dict) -> Findings:
    f = Findings(sample=sample, generated_at=datetime.now(UTC).isoformat(timespec="seconds"),
                 pipeline_version=__version__, provenance=provenance, quality=quality,
                 drug_guidance=guidance, limitations=list(STATIC_LIMITATIONS))
    ann_by_pos: dict[tuple[str, int], Annotation] = {}
    for a in annotations.values():
        chrom, pos, *_ = a.key.split(":")
        ann_by_pos.setdefault((chrom, int(pos)), a)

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
            alleles_not_excluded=r.alleles_not_excluded, messages=r.messages)
        for c in t.calls:
            if c.source in ("OBSERVED", "AMBIGUOUS", "FAILED_QC"):
                ann = ann_by_pos.get((c.chrom, c.position))
                gf.evidence_variants.append(EvidenceVariant(
                    position=c.position, rsid=c.rsid or (ann.rsid if ann else None), genotype=c.alleles,
                    source=c.source, consequence=ann.consequence if ann else None,
                    hgvsp=ann.hgvsp if ann else None, gnomad_af=ann.gnomad_genomes_af if ann else None,
                    clinvar=ann.clinvar if ann else None))
        if pharmcat and pharmcat.available and gene in pharmcat.calls:
            pc = pharmcat.calls[gene]
            gf.pharmcat_diplotypes = [] if pc.uncallable else pc.diplotypes
            gf.concordant_with_pharmcat = set(gf.diplotypes) == set(gf.pharmcat_diplotypes)
            if not gf.concordant_with_pharmcat:
                f.conflicts.append(
                    f"{gene}: pipeline={gf.diplotypes or 'no call'} vs PharmCAT="
                    f"{gf.pharmcat_diplotypes or 'no call'} ({r.status})")
        f.genes.append(gf)

    if not quality.get("ingestion", {}).get("is_gvcf"):
        f.limitations.append("Input is a variant-only VCF: reference genotypes at absent positions "
                             "were inferred only where a callable-region BED was supplied.")
    if not quality.get("ingestion", {}).get("phased_genotypes"):
        f.limitations.append("Genotypes are unphased: when several heterozygous variants occur in a "
                             "gene, the reported diplotype is the highest-scoring phasing.")
    return f

"""Public genome registry for `pgx fetch` - lets anyone re-run the pipeline on other
genomes without downloading whole WGS files (only the PGx regions are range-queried).

GIAB v4.2.1 benchmark sets (GRCh38): high-confidence truth calls + confident-region BED.
1000 Genomes 30x NYGC call set: raw joint-called GATK genotypes (VQSR filters intact)
for any of the 3,202 samples.
"""
from __future__ import annotations

GIAB = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release"
GIAB_SAMPLES = {
    # sample: (directory, bed filename suffix)
    "HG001": (f"{GIAB}/NA12878_HG001/latest/GRCh38", "_benchmark.bed"),
    "HG002": (f"{GIAB}/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38", "_benchmark_noinconsistent.bed"),
    "HG003": (f"{GIAB}/AshkenazimTrio/HG003_NA24149_father/latest/GRCh38", "_benchmark_noinconsistent.bed"),
    "HG004": (f"{GIAB}/AshkenazimTrio/HG004_NA24143_mother/latest/GRCh38", "_benchmark_noinconsistent.bed"),
    "HG005": (f"{GIAB}/ChineseTrio/HG005_NA24631_son/latest/GRCh38", "_benchmark.bed"),
}
GIAB_CORIELL = {"HG001": "NA12878", "HG002": "NA24385", "HG003": "NA24149",
                "HG004": "NA24143", "HG005": "NA24631"}

KGP_RAW = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
           "working/20201028_3202_raw_GT_with_annot/"
           "20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_{chrom}.recalibrated_variants.vcf.gz")
KGP_PEDIGREE = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
                "working/1kGP.3202_samples.pedigree_info.txt")


def giab_urls(sample: str) -> tuple[str, str]:
    if sample not in GIAB_SAMPLES:
        raise KeyError(f"Unknown GIAB sample {sample}; choose from {sorted(GIAB_SAMPLES)}")
    base, bed_suffix = GIAB_SAMPLES[sample]
    stem = f"{sample}_GRCh38_1_22_v4.2.1"
    return f"{base}/{stem}_benchmark.vcf.gz", f"{base}/{stem}{bed_suffix}"

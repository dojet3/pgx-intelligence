# Changelog

## v0.1.0 (first public release)

A research-only pharmacogenomics pipeline (VCF → QC → annotation → star alleles → CPIC guidance → report) for six genes: CYP2C19, CYP2C9, VKORC1, SLCO1B1, TPMT and NUDT15, on GRCh38.

- **Inputs:** VCF, gVCF and multi-sample VCF files, local or remote and indexed. Whole-genome files are cut to the PGx regions first (stage 1b).
- **Normalisation:** left-align and multiallelic split via pysam/bcftools, with an independent REF check against GRCh38.
- **QC:** configurable QC with `default` and `truth_set` profiles. Missing metrics are never treated as a pass, and gVCF reference blocks have dedicated QC.
- **Evidence model:** each position is OBSERVED, REF_CALL, INFERRED_REF (confident BED), FAILED_QC, AMBIGUOUS or MISSING. An absent position is never silently treated as reference, and duplicate or contradictory records are reconciled.
- **Own star-allele matcher:**
  - phase-aware;
  - uncertainty is assessed over all compatible diplotypes (`diplotype_resolution`, `phenotype_resolution`, `competing_outcomes`);
  - CPIC guidance becomes provisional when competing candidates disagree.
- **PharmCAT 3.4.0** (checksum-pinned) as a reference on the same input (stage 6). An optional **independent run of PharmCAT's own preprocessor on the original VCF** (stage 7b, `--pharmcat-native`) gives a gene-by-gene comparison with explanations.
- **Ensembl VEP annotation** with a local cache.
- **Outputs:** `findings.json` as the single source of truth, an HTML report, and per-run directories with an atomic `LATEST` pointer.
- **Interfaces and tooling:**
  - CLI, FastAPI local demo and TypeScript UI;
  - Docker image (non-root);
  - CI: tests, lint and types, frontend, secret scanning and dependency audit, Docker smoke test.
- **Validation and performance:** documented in `docs/VALIDATION.md`. A whole-genome VCF runs in about 15 s with under 1 GB of RAM.

**Not included (next release):** independent validation against CDC GeT-RM reference materials; CYP2D6.

Research use only; not for clinical decisions.

# Changelog

## v0.1.0 (first public release, research use only)

A research-only pharmacogenomics pipeline for six genes on GRCh38: CYP2C19, CYP2C9, VKORC1, SLCO1B1, TPMT and NUDT15. It takes a VCF through QC, annotation and star-allele calling to CPIC guidance and an HTML report.

**Inputs and preprocessing**
- VCF, gVCF and multi-sample VCF files, local or remote and indexed. Whole-genome files are first cut down to the PGx regions (stage 1b).
- Normalisation (left-align, multiallelic split) with an independent REF check against GRCh38.
- QC profiles (`default`, `truth_set`). A missing metric is never treated as a pass, and gVCF reference blocks have their own QC.

**Calling and interpretation**
- Per-position evidence: OBSERVED, REF_CALL, INFERRED_REF (from a confident BED), FAILED_QC, AMBIGUOUS or MISSING. An absent position is never silently treated as reference.
- Duplicate and contradictory genotype records are reconciled before calling.
- Our own phase-aware star-allele matcher:
  - uncertainty is assessed over all compatible diplotypes (`diplotype_resolution`, `phenotype_resolution`, `competing_outcomes`);
  - CPIC guidance is marked provisional when compatible candidates disagree.
- PharmCAT 3.4.0 (checksum-pinned) runs on the same input as a reference matcher (stage 6).
- Ensembl VEP annotation with a local cache.

**Optional native cross-check (stage 7b, `--pharmcat-native`)**
- Runs PharmCAT's own preprocessor (SHA-256 pinned) and matcher on the original VCF.
- Reports diplotype agreement, preferred-phenotype agreement (set-based), our own uncertainty and drug-list agreement separately, each with *possible contributing factors*.
- The stage is fully isolated: typed SKIPPED or FAILED status, path-free errors, and the report is always produced.
- Checks before running: bcftools and bgzip >= 1.18, and a valid FASTA index.
- Optional Python dependencies are pinned in `requirements-native.lock` and audited.

**Outputs and interfaces**
- `findings.json` is the single source of truth. It is rendered as an HTML report.
- Each run gets its own directory, and an atomic `LATEST` pointer names the newest successful run.
- `manifest.json` records duration and cumulative peak RSS for each stage.
- CLI, FastAPI local demo and TypeScript UI. Docker image (non-root).

**Validation**
- `scripts/run_validation.py` with `config/validation.yaml` reruns five public genomes in three modes. It records:
  - input and configuration checksums;
  - the reference type;
  - tool versions;
  - path-free manifests;
  - wall time and peak memory.

  The script exits non-zero if any required run fails, or if a native cross-check is skipped or fails. Missing inputs, BEDs included, are fetched or reported by name.
- Results are in `docs/validation/` and are interpreted in `docs/VALIDATION.md`. They are consistency checks between tools, measured on one 2-vCPU VM. They are not accuracy estimates.
- `scripts/build_masked_reference.py` is an *experimental* PGx-only reference builder for the cross-check. It is not a GRCh38 replacement.

**CI**
- Fast CI: tests, lint and types, frontend, secrets and dependency audit, Docker smoke test.
- `release-validation` workflow: runs the real native end-to-end test, which fails if it is skipped, and optionally the full validation set.

**Planned for v0.2.0:** acting on uncertainty (impact-graded provisional guidance, "what would resolve this", separating policy no-calls from missing data) and validation against CDC GeT-RM reference materials. See [BACKLOG.md](BACKLOG.md).
**Out of scope:** CYP2D6 (structural variants and copy number).

Not for clinical decisions.

# Changelog

## Unreleased (v0.2.0 in progress)

**Four more pharmacogenes**
- CYP2B6, CYP3A5, CYP4F2 and DPYD, vendored from the same pinned PharmCAT v3.4.0 commit. Ten genes, 31 CPIC guidelines, and efavirenz, tacrolimus, fluorouracil, capecitabine and tegafur added to the guidance. UGT1A1 is deferred: its principal allele `*28` is a promoter TA repeat, not callable from an SNV VCF.
- DPYD needed no change to the matcher - its activity-score model has the same shape as CYP2C9's. It did need a fix to the cross-check: PharmCAT reports DPYD's matcher output as component haplotypes and the diplotype CPIC keys on separately, so comparing the former reported a disagreement where PharmCAT's own recommendation diplotype matches ours exactly.
- Gene regions are now the union of the Ensembl bounds and the gene's defining positions, so a promoter or 3' variant cannot fall outside the targets whatever the flank is; the flank is a margin, not what makes the targets correct. `pgx setup --ensembl-release N` pins the release.
- Fixed: `pgx fetch` left an index from an earlier fetch in place, so re-fetching after adding a gene failed with "truncated file".

**Callable regions from an alignment**
- `pgx callable` derives a callable-regions BED from a BAM or CRAM, with a JSON summary of the thresholds, per-gene coverage and any region that returned no reads. It refuses to write a BED whose regions include one that returned nothing, since a BED missing a gene silently removes the evidence for it.

**Acting on uncertainty**
- An unresolved gene lists the uncalled defining positions whose genotype would rule out an outcome (`resolving_positions`), each with its rsID, current evidence source, whether some genotype may settle the question or every genotype merely narrows it, and what every concrete genotype would leave — obtained by re-running the matcher with that genotype supplied, so the table agrees with the matcher by construction. A probe that hits a limit of its own reports `could not be evaluated` instead of claiming nothing fits, and cannot make a position look informative. IUPAC ambiguity codes and alternative sequences in the definitions are expanded, so every genotype offered is one a VCF could report. On HG001's SLCO1B1 this is rs71581941 alone.
- Provisional CPIC guidance is graded by whether the open question changes the advice (`provisional_impact`): `same_advice`, or `different_advice` with CPIC's own wording for the alternative and the competing outcome that gives it. Alternatives are resolved through the same row matching as the primary lookup, so a competing outcome with no phenotype key reaches CPIC's own `No Result` fallback rows; identical text with a different evidence strength is reported as same advice with `strength_differs` rather than as full equivalence; and a truncated or empty candidate set is undetermined.
- A gene declined under `--max-missing` reports the counts, the threshold, the uncalled positions by evidence source, the next step for each kind of missing evidence (a callable-regions BED answers `MISSING`, not a record that failed QC or conflicts; raising `--max-missing` relaxes the threshold and neither guarantees a call nor reads absence as reference), and the call an assume-reference policy would have made (`no_call_detail`). That hypothetical is labelled as such, distinguishes an unfinished search from a genuine no-match, and never reaches `diplotypes`, `phenotype`, `status` or any drug guidance.
- All three are shown in the HTML report, the CLI summary and the web UI, with a reader-facing section in README and USE_CASES on what to do when a gene is `PARTIAL` or `NO_CALL`.
- Corrects BACKLOG.md: simvastatin and lovastatin do *not* give the same advice for SLCO1B1 Decreased versus Poor Function. Their CPIC texts share a first sentence but differ in the second, so all seven provisional statin recommendations in HG001 depend on the open question.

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

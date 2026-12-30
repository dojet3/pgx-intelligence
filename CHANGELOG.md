# Changelog

## v0.2.0 — 2026-12-29

**Validated against an external reference for the first time**
- `scripts/run_getrm.py` compares calls against the CDC GeT-RM consensus genotypes: fetch the sample's variants, derive its callable regions from its own 30x CRAM, analyse, compare. Five samples, recorded in `docs/validation/getrm-v0.2.0.{json,md}` with input checksums and tool versions, and an opt-in `getrm` job in the release workflow that also re-checks the vendored table against the publisher's copy.
- CYP2C19, CYP2C9, VKORC1, TPMT and CYP3A5 agreed on all five; NUDT15 on all three the table covers; CYP2B6 on three, with one left ambiguous and one where the consensus is itself qualified.
- VKORC1 is published as the genotype of rs9923231 under its transcript representation, the opposite strand to the genomic one in the definitions and in a VCF. The two are mapped for that locus alone, declared in `config/getrm.yaml` with both representations and a citation, and verified against the vendored definition and ClinVar; no strand rule is inferred and no complement is applied elsewhere. Both forms are kept in the output.
- The differences are set out in `docs/VALIDATION.md`, separating what the sources confirm from what is open. Confirmed: SLCO1B1 `*1B` and `*17` are documented PharmVar renamings of `*37` and `*15`, so those two cases are the same haplotype under its current name; three more are this pipeline declining to separate candidates. Open: three cases where we call a variant the consensus does not name. **No claim is made that none of the differences contradict a variant** — whether those three are a real discrepancy or an untested position cannot be decided from the published materials, which do not record per-sample assay coverage.
- No phenotype agreement is claimed: GeT-RM publishes genotypes, and deriving a phenotype from the consensus diplotype through our own CPIC tables would compare our interpretation with itself.
- No nomenclature is translated anywhere in the comparison, so SLCO1B1 and CYP4F2 name-level agreement is reported as not measurable without a curated mapping between nomenclature versions.
- Each sample's record carries the provenance of the run its verdicts came from (run id, analysing pipeline version, inputs, knowledge-base versions, QC configuration), and the summary environment is labelled as such rather than as the analysis environment. Runs are resolved through the pipeline's own `LATEST` pointer, so an abandoned run cannot be read as the result.
- A per-variant comparison reads the run's per-position target calls, not the report's `evidence_variants`, which carries only positions departing from the reference. An observed reference call and a policy-inferred one both count as calls and are labelled as such in the output; a QC-failed, missing or absent position still yields no call, because absence is not reference.
- Findings are validated before comparison: a report for another sample, a truncated or empty report, a duplicated or missing gene record, or a status the matcher does not produce, a missing or non-list diplotypes field, a diplotype that is not a name, or a status and diplotype list that contradict each other (`NO_CALL` carrying candidates, or a calling status with none) is a technical failure and contributes no verdicts, rather than appearing as this pipeline declining to call - or, worse, as agreement. Malformed JSON fails its own sample without aborting the rest of the run.
- Verdicts are reported per gene and **never summed into an accuracy figure**: `AGREE`, `AMBIGUOUS`, `DISAGREE`, `ABSTAIN`, plus `UNCERTAIN_TRUTH` where GeT-RM qualifies its own consensus and `NO_TRUTH` where the table has no value. A sample whose run fails contributes no verdicts rather than a column of `ABSTAIN`.

**Three more pharmacogenes**
- CYP2B6, CYP3A5 and CYP4F2, vendored from the same pinned PharmCAT v3.4.0 commit. Nine genes, 29 CPIC guidelines, and efavirenz and tacrolimus added to the guidance. VKORC1 and CYP4F2 have no CPIC phenotype table, so their results are labelled genotype-only.
- DPYD was a fourth candidate and is **deferred**, with its reason recorded. CPIC scores DPYD by the two lowest-activity variants found and one chromosome may carry several; a matcher that represents a sample as a pair of exact named alleles cannot express that. With two normal-function variants observed and a 0-activity variant uncalled it reported Normal Metabolizer with no uncertainty and non-provisional guidance, three heterozygous variants gave a no-call, and two variants phased in cis gave a no-call. It needs a dedicated caller and its own validation.
- UGT1A1 stays deferred, with the reason corrected: `*28` is a promoter TA repeat that callers represent inconsistently and this pipeline has no validated repeat interpretation, rather than something a VCF cannot represent at all.
- The PharmCAT cross-check keeps the matcher's own diplotypes and the diplotype CPIC guidance keys on as separate fields, distinguishes an absent field from an explicitly empty one, rejects a malformed report instead of reading it as a biological no-call, and compares activity scores separately from phenotype bands.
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

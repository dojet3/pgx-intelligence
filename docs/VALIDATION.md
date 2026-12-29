# Validation and performance

This page explains what was checked for v0.1.0, how it was checked, and what the checks **do not** show.
All numbers come from one reproducible run on commit `80aae5d` (clean working tree):

```bash
python3 scripts/run_validation.py --reference data/references/grch38_pgx_masked.fa.bgz --include-wgs
```

The machine-readable record is [`validation/results-v0.1.0.json`](validation/results-v0.1.0.json), and a generated summary is in [`validation/summary-v0.1.0.md`](validation/summary-v0.1.0.md). The record contains:

- environment and tool versions (PharmCAT jar SHA-256, preprocessor 3.4.0, bcftools/bgzip 1.19, OpenJDK 21);
- the reference FASTA's SHA-256 and type;
- configuration checksums and QC profiles;
- input sources and SHA-256 checksums;
- for every sample and mode: calls, uncertainty, agreement fields and path-free stage manifests.

No genomic files are committed. The samples and modes are defined in [`config/validation.yaml`](../config/validation.yaml).

> **Scope of every statement below.** The validation set is five public genomes (four individuals; HG001 and
> NA12878 are the same person), the six genes of that release, GRCh38 and PharmCAT 3.4.0. The panel
> grew to nine genes in v0.2.0 (CYP2B6, CYP3A5, CYP4F2); the figures below are the recorded
> v0.1.0 run and are not restated for the wider panel until the v0.2.0 validation re-run. Agreement between two tools is a
> **consistency** check. It is not a measure of accuracy. Accuracy against independently characterised PGx genotypes
> (CDC GeT-RM) is **planned for v0.2.0** and has not been done.

## 1. Our matcher vs PharmCAT on the same input (stage 6, every run)

Stage 6 runs PharmCAT on the pipeline's own stage-4 VCF.

- **GIAB genomes (HG001–HG003):**
  - Diplotypes are identical for 18 of 18 gene calls.
  - Phenotypes are identical for all 15 gene calls that have one (VKORC1 has no CPIC phenotype).
  - CPIC drug lists are identical.
- **Raw 1000G calls without a BED (NA12878, NA19240):**
  - Diplotypes are identical for 3 of 6 gene calls per genome.
  - The other three (CYP2C9, TPMT, NUDT15) are our no-calls under the `max_missing_fraction` policy, while PharmCAT reports a call. This is a design decision, explained in [use case 2](USE_CASES.md#2-same-person-two-call-sets-why-missing-is-not-reference).

This tests only the **allele-matching algorithm**: both tools receive the same normalised, QC-filtered,
BED-inferred input. A preprocessing error would therefore be invisible here.

## 2. Optional cross-check: PharmCAT's own pipeline on the original VCF (stage 7b)

Setup and usage are in [tutorial section 9](TUTORIAL.md#9-optional-cross-check-with-pharmcats-own-pipeline).

In this stage the **original** input VCF goes through PharmCAT's official preprocessor and then the PharmCAT jar. None of this pipeline's normalisation, QC or BED logic is applied. The comparison is reported only, and it never changes our calls. For each gene it reports four separate things:

| Field | Meaning |
|---|---|
| `diplotype_verdict` | `MATCH`, `OURS_MORE_SPECIFIC` (our candidate set is a strict subset of PharmCAT's), `NATIVE_MORE_SPECIFIC`, `DIFFERENT`, or a no-call on one or both sides |
| `phenotype_agreement` | **Preferred-phenotype agreement.** Compares the phenotype(s) of *our preferred (reported) diplotypes* with the phenotypes of *all* diplotypes that PharmCAT reports. `AGREE` means identical sets. `OVERLAP` means the sets share a value, but one side is less specific. `DISAGREE` means no value in common. `NOT_COMPARABLE` means one side has no phenotype. Our lower-ranked compatible alternatives are not part of this comparison. They are reported by `ours_phenotype_resolution` and `competing_outcomes` |
| `ours_phenotype_resolution` | Our own uncertainty (`UNIQUE` / `PARTIAL` / `MULTIPLE` / `UNKNOWN`) |
| `drug_lists_identical` | Whether the CPIC drugs with a matched recommendation are the same, per sample |

`possible_factors` lists data-level differences that **may contribute** to a discrepancy, such as absent positions, BED
inference, QC rejections or the missing-fraction policy. These factors are generated automatically, and **causality has not been
demonstrated** for any of them.

The cross-check is run in two configurations:

- **default** (PharmCAT's own default): positions absent from the VCF are treated as *missing*.
- **`--native-absent-to-ref`**: a **sensitivity-analysis configuration**. PharmCAT assumes 0/0 at *every*
  absent position. PharmCAT itself calls this option dangerous unless the data are known to be reference.
  It is **not equivalent** to this pipeline's BED-aware inference, for two reasons:
  - our pipeline infers reference only inside the callable BED, leaves everything outside it missing, and applies QC first;
  - PharmCAT's assumption applies everywhere, including regions that were never assessed.

  The configuration is useful because it removes one known source of disagreement, not because it is correct.

### Results

Diplotype verdicts across the six genes of each sample. Per-gene values are in the summary file.

| Genome | Input | Default configuration | `--absent-to-ref` configuration |
|---|---|---|---|
| HG001 | GIAB truth set + BED | 2 MATCH, 2 OURS_MORE_SPECIFIC, 2 NATIVE_NO_CALL | 5 MATCH, 1 NATIVE_MORE_SPECIFIC (SLCO1B1) |
| HG002 | GIAB truth set + BED | 1 MATCH, 1 OURS_MORE_SPECIFIC (CYP2C19: 528 native candidates), 4 NATIVE_NO_CALL | 6 MATCH |
| HG003 | GIAB truth set + BED | 1 MATCH, 1 OURS_MORE_SPECIFIC, 4 NATIVE_NO_CALL | 6 MATCH |
| NA12878 | raw 1000G calls, no BED | 3 MATCH, 3 OURS_NO_CALL | 3 MATCH, 3 OURS_NO_CALL |
| NA19240 | raw 1000G calls, no BED | 3 MATCH, 3 OURS_NO_CALL | 2 MATCH, 1 NATIVE_MORE_SPECIFIC (SLCO1B1), 3 OURS_NO_CALL |

The four kinds of agreement, summarised separately for the three GIAB genomes in the `--absent-to-ref` configuration:

- **Diplotypes:** 17 of 18 gene calls are identical.
- **Preferred phenotypes:** all 15 comparable gene calls `AGREE`. VKORC1 has no CPIC phenotype, so it is not comparable.
- **Our uncertainty:** SLCO1B1 is `PARTIAL` for all three genomes. For HG002 and HG003 the diplotypes and phenotypes agree with PharmCAT anyway. Agreement between tools therefore does not remove the uncertainty that our pipeline reports. That uncertainty comes from a defining position outside the confident BED, which neither tool can resolve from this VCF.
- **Drug lists:** identical for all three genomes.

These are concordance figures under a sensitivity configuration. They are not accuracy estimates.

In the default configuration the GIAB drug lists differ, and where both tools call a gene the preferred-phenotype agreement is `AGREE` or `OVERLAP`. In both configurations the drug lists of the two raw call sets differ, which follows from our no-calls.

### Observations and possible contributing factors

1. **GIAB truth sets in the default configuration.**
   - These VCFs list variants only. The preprocessor reports 21–92 defining positions per gene as absent (0 for VKORC1), and PharmCAT treats them as missing.
   - The absent positions are the obvious candidate factor.
   - Consistent with this, the GIAB differences disappear in the `--absent-to-ref` configuration, apart from HG001 SLCO1B1. This is consistency evidence only. It does not show that assuming reference is correct at those positions.
2. **HG001 SLCO1B1** (`NATIVE_MORE_SPECIFIC`). One SLCO1B1 defining position lies outside HG001's confident BED.
   - Our pipeline leaves that position uncalled. It reports *1/*15 or *1/*45 with a `PARTIAL` phenotype resolution and provisional statin guidance.
   - PharmCAT, assuming reference there, reports *1/*15 only.
   - Both preferred-phenotype sets are {Decreased Function} (`AGREE`), so in this configuration the diplotype difference does not change the reported phenotype or the drug list.
   - The VCF and BED cannot settle whether *1/*45 is excluded.
3. **Raw 1000G calls without a BED** (`OURS_NO_CALL` for CYP2C9, TPMT and NUDT15 in both configurations).
   - Many defining positions of these genes are absent from the VCF (the preprocessor reports 13–65 per gene).
   - Our matcher makes no call when more than `max_missing_fraction` (50 %) of a gene's defining positions are uncalled after our own QC and target extraction. It does not assume reference. PharmCAT makes a call anyway.
   - See [use case 2](USE_CASES.md#2-same-person-two-call-sets-why-missing-is-not-reference).
   - For NA12878 CYP2C9, PharmCAT's *1/*2 agrees with the GIAB HG001 truth-set result for the same person.
   - That is a single example of a plausible call that the conservative policy withholds. It is not an error rate in either direction.
4. **NA19240 SLCO1B1 under `--absent-to-ref`** (`NATIVE_MORE_SPECIFIC`, preferred phenotype `OVERLAP`).
   - PharmCAT returns *37/*37.
   - Our pipeline keeps six candidates, whose possible phenotypes include Indeterminate.
   - Positions that PharmCAT assumes to be reference and we leave missing are a possible contributing factor. This has not been verified.

## 3. Input call-set benchmark

`pgx benchmark` compares raw 1000G NA12878 PASS calls with the GIAB HG001 truth set. Inside the confident regions of
the six genes it gives:

- precision 0.9986;
- recall 0.9693;
- genotype concordance 1.000.

These are allele-level matches. They measure the *input variant calls*, not the star-allele matcher. hap.py or vcfeval remains the standard for full benchmarking.

## 4. Runtime and memory

These figures were measured on **one machine**: a 2-vCPU cloud VM with 7.8 GB RAM, Linux, Python 3.13, OpenJDK 21 and network access to
Ensembl REST. They apply to this dataset and environment only. Per-run values are in the summary file.

| Input | Mode | Wall time | Peak RSS of largest process | Python process peak |
|---|---|---|---|---|
| PGx-region subsets (5 genomes) | `pipeline` | 14–22 s | 0.72–0.82 GB (PharmCAT JVM) | 87–92 MB |
| PGx-region subsets (5 genomes) | `native_*` | 17–26 s | 0.68–1.06 GB | 111–270 MB |
| HG002 whole-genome VCF (156 MB) + BED | `pipeline` | 15 s | 0.78 GB | 95 MB |
| HG002 whole-genome VCF (156 MB) + BED | `native_*` | 26–33 s | 0.72–0.84 GB | 114–276 MB |

How the measurements were taken:

- **Wall time and peak RSS** come from `os.wait4` on the `pgx analyze` process. The peak RSS is that of the largest single process in the
  run's process tree, which is the PharmCAT JVM with its default heap.
- **`max_rss_mb` in `manifest.json`** is `getrusage(RUSAGE_SELF).ru_maxrss`. It is the **cumulative** peak RSS of the Python process from start to the
  end of that stage. It is not a per-stage figure, and it excludes child processes. `native_crosscheck.peak_child_rss_mb`
  is the largest finished child process so far, which also includes stage 6's JVM.
- **Wall time varies.** On these small inputs it is dominated by network access: Ensembl VEP, and the remote reference reads during normalisation.
  Earlier runs on the same machine differed by up to about 2×.
- **Whole-genome input.** Stage 1b reads only the indexed PGx regions. The whole-genome HG002 input gave the same calls as its PGx subset.

## 5. External validation against the CDC GeT-RM consensus (v0.2.0)

Sections 1 and 2 compare this pipeline against PharmCAT on the same input. That is agreement
between two tools reading the same VCF, which says nothing about whether either is right. This
section compares against an **external** reference: the consensus genotypes published by the CDC's
Genetic Testing Reference Materials program, produced by multiple laboratories using several
methods on the same cell lines.

**What it is not.** GeT-RM is a laboratory *consensus*, not absolute truth. A consensus can be
wrong, it is published at the resolution the contributing assays had, and the samples are
immortalised cell lines rather than patients. Nor is agreement here evidence about clinical
performance.

Run: `scripts/run_getrm.py`, five samples, full record in
[`getrm-v0.2.0.json`](validation/getrm-v0.2.0.json) and
[`getrm-v0.2.0.md`](validation/getrm-v0.2.0.md). Each sample is fetched from the joint-called
1000 Genomes VCF, given a callable-regions BED derived from its own 30x CRAM, and analysed. The
table is vendored with its SHA-256 recorded in `config/getrm.yaml`.

### Verdicts, reported separately

They are **never summed into an accuracy figure**, because they do not mean the same kind of thing.

| Verdict | Meaning |
|---|---|
| `AGREE` | one call of ours, matching the consensus |
| `AMBIGUOUS` | the consensus is among our candidates, but we did not pick it |
| `DISAGREE` | the consensus is not among our candidates |
| `ABSTAIN` | we made no call; the behaviour this pipeline is built around |
| `UNCERTAIN_TRUTH` | the consensus itself is qualified — GeT-RM parenthesises an allele its methods did not all confirm |
| `NO_TRUTH` | the table does not cover that gene for that sample |

| Gene | AGREE | AMBIGUOUS | DISAGREE | ABSTAIN | UNCERTAIN_TRUTH | NO_TRUTH |
|---|---|---|---|---|---|---|
| CYP2C19 | 5 | 0 | 0 | 0 | 0 | 0 |
| CYP2C9 | 5 | 0 | 0 | 0 | 0 | 0 |
| VKORC1 | 0 | 0 | 0 | 0 | 0 | 5 |
| SLCO1B1 | 0 | 2 | 3 | 0 | 0 | 0 |
| TPMT | 5 | 0 | 0 | 0 | 0 | 0 |
| NUDT15 | 3 | 0 | 0 | 0 | 0 | 2 |
| CYP2B6 | 3 | 1 | 0 | 0 | 1 | 0 |
| CYP3A5 | 5 | 0 | 0 | 0 | 0 | 0 |
| CYP4F2 | 1 | 0 | 2 | 0 | 1 | 1 |

VKORC1 is in the panel and not in this table, so there is nothing to compare for it.

### Every difference, and what caused it

No allele name is translated anywhere in this comparison: an invented equivalence would be an
unvalidated claim dressed up as data processing. Instead each difference carries two facts read
from the same definitions both tools use — whether our call *refines* the consensus (every variant
defining a consensus allele also defines ours), and whether the consensus uses an allele name the
current definitions do not carry at all.

| Sample | Gene | Ours | GeT-RM | Cause |
|---|---|---|---|---|
| NA18564 | SLCO1B1 | `*1/*37` | `*1/*1` | **refinement** — `*37` is rs2306283, which the consensus assay did not test. Normal Function either way |
| NA18564 | CYP4F2 | `*3/*4` | `*3/*3` | **refinement** — `*4` is `*3` plus rs3093105 |
| HG00276 | CYP4F2 | `*1/*5` | `*1/*1` | **refinement** — `*5` is rs3093200, untested by that assay |
| NA19819 | SLCO1B1 | `*37/*37` | `*1B/*1B` | **nomenclature** — `*1B` is not a name in the current definitions. Normal Function either way |
| NA18992 | SLCO1B1 | `*1/*15` or `*1/*45` | `*1/*17` | **nomenclature** — `*17` is not in the current definitions either. Decreased Function on our side |
| NA07000, HG00276 | SLCO1B1 | `*1/*15` or `*1/*45` | `*1/*15` | **our ambiguity** — we do not separate `*15` from `*45`. Decreased Function either way |
| NA18992 | CYP2B6 | `*1/*6` or `*1/*9` | `*1/*6` | **our ambiguity** — Intermediate Metabolizer either way |

So SLCO1B1's zero in the `AGREE` column is not five wrong calls: three are name-level differences
between a 2016-era characterisation and 2024 definitions, and two are this pipeline declining to
choose between candidates it cannot separate. Reporting it as "0% concordance" would be as
misleading as hiding it. **In none of the eight differences do the two sources contradict each
other about a variant**, and in every one where a phenotype exists on both sides, the phenotype is
the same.

What this does leave unresolved: comparing against a reference published under older nomenclature
needs a curated mapping between allele-name versions to go further, and this project does not have
one. Until it does, SLCO1B1 and CYP4F2 agreement with GeT-RM cannot be measured at the name level.

### Reproducing it

```bash
python3 scripts/run_getrm.py --reference data/references/grch38_pgx_masked.fa.bgz
```

About ten minutes per sample, most of it reading the remote CRAM. `--samples` and `--limit` shorten
a run; `--from-work` rebuilds the summary from runs already on disk. The public hosts drop a read
now and then, so the fetch is retried three times before a sample is recorded as failed — and a
failed sample contributes **no** verdicts, since counting it as `ABSTAIN` would read a technical
failure as a conservative call.

## 6. Known limitations relevant to these results

- **Native candidate lists:** each gene's native candidate list is truncated to 20 entries in `findings.json` and the report. `native_count` keeps the full number.
- **Diplotype enumeration in our matcher:** compatible diplotypes are capped at 200,000 pairs. If the cap is reached, the phenotype is reported as `PARTIAL`, never as resolved.
- **Masked reference.** These figures were produced with a **region-masked GRCh38** FASTA, because the 3 GB reference
  could not be downloaded in the test environment.
  - [`scripts/build_masked_reference.py`](../scripts/build_masked_reference.py) builds it, keeping the real sequence within ±100 kb of every PharmCAT position, plus whole target regions given with `--regions-bed`, and N elsewhere. The regions matter because a VCF fetched over a gene carries variants far from any defining position — DPYD spans 918 kb — and normalization reads a masked base as a REF mismatch.
  - It is an **experimental convenience** for this cross-check only. It is not a validated replacement for GRCh38.
  - Sequence identity was spot-checked against the source FASTA, not exhaustively verified.
  - Its SHA-256 and type are recorded in the results file. Use the full GRCh38 FASTA whenever it is available.
- **GeT-RM:** validation against GeT-RM reference materials is **planned for v0.2.0**. CYP2D6 is out of scope for v0.1.0.
- **Acting on uncertainty:** `PARTIAL` results and provisional guidance are reported, but the report does not yet say whether a competing candidate would change the advice, or which position would resolve it. Planned for v0.2.0: [BACKLOG.md](../BACKLOG.md).

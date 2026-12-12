# Validation and performance (v0.1.0)

This page collects what has been checked, how, and what the checks do **not** show.
Every number comes from the commands below, run on the public genomes listed in the README.

## 1. Matcher vs PharmCAT on the same input (stage 6, every run)

Stage 6 runs PharmCAT 3.4.0 on the pipeline's own stage-4 VCF. On all five public genomes the
diplotypes, phenotypes, activity scores and (for genomes with a callable BED) the 34-drug CPIC
list match. This validates the **allele-matching algorithm** only: both tools see the same
normalised, QC-filtered, BED-inferred input, so a preprocessing error would affect both equally.

## 2. Independent cross-check: PharmCAT's own pipeline on the original VCF (stage 7b, optional)

```bash
./scripts/install_pharmcat_preprocessor.sh          # PharmCAT 3.4.0 preprocessor, SHA-256 pinned
pip install -c requirements.lock -e ".[native]"     # pandas, colorama (preprocessor dependencies)
# needs bcftools >= 1.18 and bgzip (Ubuntu: sudo apt install bcftools tabix)
pgx analyze -i <original.vcf.gz> [-b <callable.bed>] \
            --pharmcat-native --reference-fasta <GRCh38.fa>      # [--native-absent-to-ref]
```

The **original** input VCF goes through PharmCAT's official preprocessor (bcftools
normalisation, PharmCAT position extraction) and then the PharmCAT jar, with none of this
pipeline's normalisation, QC or BED logic. Results are in `native/` and in
`findings.json → native_crosscheck`, and the report has a table with an explanation for every
difference. Differences are reported, never forced into agreement.

Two modes are run:

- **default**: PharmCAT's own default. Positions absent from the VCF are *missing*.
- **`--native-absent-to-ref`**: a sensitivity analysis. PharmCAT assumes 0/0 at absent positions, which is
  what a confident-region BED lets *this* pipeline do inside the BED (PharmCAT calls the option
  "DANGEROUS" for data not known to be reference).

### Results (diplotype verdict per gene: this pipeline vs native PharmCAT)

| Genome | Input | Default mode | `--absent-to-ref` mode |
|---|---|---|---|
| HG001 | GIAB truth + BED | CYP2C19, VKORC1 match. CYP2C9, SLCO1B1: ours more specific. TPMT, NUDT15: native no-call | **all match except SLCO1B1**: native *1/*15, ours *1/*15 or *1/*45 |
| HG002 | GIAB truth + BED | VKORC1 match. CYP2C19: native lists 528 candidates. 4 genes native no-call | **all 6 match**, drug lists identical |
| HG003 | GIAB truth + BED | VKORC1 match. CYP2C19: native *1/*4, *1/*17 or *4/*17, ours *1/*17. 4 genes native no-call | **all 6 match**, drug lists identical |
| NA12878 | raw 1000G calls, no BED | CYP2C19, VKORC1, SLCO1B1 match. CYP2C9, TPMT, NUDT15: we no-call | same 3 genes: we no-call |
| NA19240 | raw 1000G calls, no BED | CYP2C19, VKORC1, SLCO1B1 match. CYP2C9, TPMT, NUDT15: we no-call | SLCO1B1: native *37/*37, ours 6 candidates. Same 3 no-calls |

### What explains every difference

1. **Absent positions in variant-only VCFs.** GIAB truth sets list only variants. In default mode
   PharmCAT treats the 20–90 absent defining positions per gene as missing, so it either cannot
   call the gene or keeps many candidates. This pipeline uses the confident-region BED to infer
   reference there. With `--absent-to-ref`, which is the same assumption without a BED, PharmCAT
   agrees on **17 of 18** gene calls for the three GIAB genomes.
2. **HG001 SLCO1B1.** One SLCO1B1 defining position lies *outside* HG001's confident BED. This
   pipeline leaves it uncalled, keeps *1/*45 as a possibility and reports the phenotype as
   partially resolved. PharmCAT, told to assume reference everywhere, reports *1/*15. The
   difference is the intended conservative behaviour.
3. **Raw 1000G calls without a BED (NA12878, NA19240).** This pipeline no-calls a gene when more
   than `max_missing_fraction` (50 %) of its defining positions are uncalled, instead of assuming
   reference. PharmCAT calls those genes anyway. Two independent facts support PharmCAT's
   NA12878 CYP2C9 call of *1/*2:
   - NA12878 is the same person as HG001, whose GIAB truth set gives CYP2C9 *1/*2;
   - with `--absent-to-ref` it is the only candidate.

   This shows what the conservative policy costs: correct calls are withheld when coverage evidence is missing.

### How this run was produced (reproducibility note)

The cloud test environment could not download the 3 GB reference, so the cross-check used
`scripts/build_masked_reference.py`. That script writes a 10 MB GRCh38 FASTA containing the real 1000 Genomes GRCh38
sequence within ±100 kb of every PharmCAT position and N elsewhere. Sequence identity with the
remote reference was spot-checked. Users with the full GRCh38 FASTA should pass that instead.
The full reference must not be replaced by the masked one for anything except this PGx cross-check.

## 3. Input call-set benchmark

`pgx benchmark` compared raw 1000G NA12878 PASS calls with the GIAB HG001 truth set, inside the confident regions of
the six genes:

- precision 0.9986;
- recall 0.9693;
- genotype concordance 1.000.

This measures the *input variant calls*, not the star-allele matcher. hap.py or vcfeval remains the standard for full benchmarking.

## 4. Runtime and memory

Measured on a 2-core cloud VM with 7.8 GB RAM, using `/usr/bin/time -v` and the per-stage `max_rss_mb` in
`manifest.json`.

| Input | Mode | Wall time | Peak RSS |
|---|---|---|---|
| HG002 **whole-genome** GIAB VCF (156 MB, chr1–22) + BED | no PharmCAT | 12 s | 97 MB |
| same | + PharmCAT (stage 6) | 15 s | 840 MB |
| same | + PharmCAT + native cross-check (stage 7b) | 28 s | 796 MB |
| PGx-region subsets (5 genomes) | + PharmCAT + native cross-check | 17–31 s each | 110–270 MB Python, 0.7–1.1 GB Java |

- The Python pipeline stays below about 120 MB at every stage. Memory peaks come from the PharmCAT JVM (default
  heap).
- Stage 1b reads only the indexed PGx regions, so whole-genome and subset inputs give identical calls. This was checked on HG002.
- Most of the remaining time is spent on network access: remote reference FASTA reads during normalisation (about 10 s) and Ensembl VEP on a cold cache.

## 5. Not yet done

- Validation against independently characterised PGx genotypes (CDC GeT-RM reference
  materials) is planned for the next release.
- CYP2D6 (structural variants, copy number) is out of scope for v0.1.0.

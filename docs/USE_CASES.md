# Use cases

All results below were produced by this repository (PharmCAT knowledge v3.4.0, Ensembl release 116). Example reports are in [`docs/examples/`](examples/).

## 1. Reference genome with a truth set: HG001 / NA12878

**Goal:** show that the pipeline reproduces an established tool on a well-characterised genome.

```bash
pgx fetch giab HG001
pgx analyze -i data/samples/HG001_giab_pgx.vcf.gz -b data/references/HG001_GRCh38_v4.2.1_benchmark.bed \
            --qc-profile truth_set
```

| Gene | Diplotype | Phenotype | PharmCAT |
|---|---|---|---|
| CYP2C19 | \*1/\*2 | Intermediate Metabolizer | agrees |
| CYP2C9 | \*1/\*2 | Intermediate Metabolizer (AS 1.5) | agrees |
| VKORC1 | rs9923231 C/T | - | agrees |
| SLCO1B1 | \*1/\*15 or \*1/\*45 | Decreased Function | agrees |
| TPMT | \*1/\*1 | Normal Metabolizer | agrees |
| NUDT15 | \*1/\*1 | Normal Metabolizer | agrees |

The run matched 39 CPIC recommendations. For clopidogrel in the ACS/PCI population, CPIC advises avoiding the standard dose where possible, and for simvastatin it advises an alternative statin.

**Things worth noticing:**
- **CYP2C19 reference allele:** the GRCh38 reference sequence carries CYP2C19\*38, not \*1. HG001 is homozygous for the non-reference base at rs3758581, which is part of the \*1 definition.
- **VEP versus PGx function:** rs4244285 (\*2) is *synonymous* in VEP, yet it is a no-function allele because it creates a cryptic splice site.
- **SLCO1B1 ambiguity:** one defining position lies outside the GIAB confident regions, so \*45 can't be excluded. Both tools report the same two diplotypes, and both map to the same phenotype.

## 2. Same person, two call sets: why "missing" is not "reference"

**Goal:** show the effect of input type on the result. This is the central data-quality argument of the project.

```bash
pgx fetch 1kgp NA12878                                     # raw GATK joint calls, VQSR kept
pgx analyze -i data/samples/NA12878_1kgp_raw_pgx.vcf.gz    # no callable BED
pgx analyze -i data/samples/NA12878_1kgp_raw_pgx.vcf.gz \
            -b data/references/HG001_GRCh38_v4.2.1_benchmark.bed -o outputs_with_bed
```

| Gene | Raw calls, no BED | Raw calls + BED | PharmCAT (no BED) |
|---|---|---|---|
| CYP2C19 | \*1/\*2 (19/35 positions) | \*1/\*2 (35/35) | \*1/\*2 |
| CYP2C9 | **no call** (28/88) | \*1/\*2 | \*1/\*2, \*1/\*92 |
| TPMT | **no call** (12/45) | \*1/\*1 | \*1/\*1 |
| NUDT15 | **no call** (6/20) | \*1/\*1 | \*1/\*1 |

Without a BED, a variant-only VCF can't tell "reference" from "not sequenced". Our matcher refuses to call a gene when more than half of its defining positions are unknown. PharmCAT, by default, assumes the reference allele and reports `*1`, which can be wrong when coverage is missing. Both results are shown in the report as an explicit **conflict**, not hidden.

**Call-set quality** (`pgx benchmark`): within the GIAB confident regions of the six genes, the raw call set reaches **precision 0.9986, recall 0.9693, F1 0.9837 and genotype concordance 1.000** against the truth set. There were 23 false negatives (16 SNVs, 7 indels) and 1 false-positive indel.

## 3. A new genome nobody prepared for: HG002 (Ashkenazi trio son)

```bash
pgx fetch giab HG002 && pgx analyze -i data/samples/HG002_giab_pgx.vcf.gz \
  -b data/references/HG002_GRCh38_v4.2.1_benchmark.bed --qc-profile truth_set
```
The results are CYP2C19 \*1/\*1, CYP2C9 \*1/\*1, **VKORC1 T/T**, SLCO1B1 \*1/\*1, TPMT \*1/\*1, NUDT15 \*1/\*1, CYP2B6 \*2/\*5, CYP3A5 \*3/\*3 and CYP4F2 \*4/\*5, with **9/9 agreeing with PharmCAT**. This run was started from the web UI ("Public genome", GIAB, HG002).
For both HG002 and HG003, SLCO1B1 is \*1/\*1 but its phenotype is reported as **partially resolved**: one defining position lies outside the GIAB confident regions, so \*45, an allele with a different function, cannot be excluded. The statin recommendations are therefore marked *provisional* in the report, although the CPIC drug list still matches PharmCAT's.
His father **HG003** gives CYP2C19 \*1/\*17 (**Rapid Metabolizer**), CYP2C9 \*1/\*1, VKORC1 T/T, SLCO1B1 \*1/\*1, TPMT \*1/\*1 and NUDT15 \*1/\*1, again **6/6 agreeing with PharmCAT**. The two results are consistent with Mendelian inheritance: VKORC1 T/T in both, and \*17 not passed on.

## 4. Population diversity: NA19240 (Yoruba, 1000 Genomes)

```bash
pgx fetch 1kgp NA19240 && pgx analyze -i data/samples/NA19240_1kgp_raw_pgx.vcf.gz
```

| Gene | Result | PharmCAT |
|---|---|---|
| CYP2C19 | \*1/\*17, **Rapid Metabolizer** | agrees |
| VKORC1 | rs9923231 C/C | agrees |
| SLCO1B1 | **AMBIGUOUS**: 6 diplotypes from \*37, \*42 and \*52 (Normal Function or Indeterminate) | same 6 diplotypes |
| CYP2C9, TPMT, NUDT15 | no call (no callable BED) | \*1/\*1 |

The report states the two levels separately: *diplotype resolution: multiple*, *phenotype resolution: multiple*. PharmCAT returns the same six diplotypes with the same phenotypes. The SLCO1B1 result shows honest uncertainty. The data are unphased and several alleles share defining variants, so the pipeline reports every top-scoring diplotype and labels the gene `AMBIGUOUS`, because the candidate phenotypes differ. It does not pick one.

## 4b. Acting on an unresolved result

Measuring uncertainty is only half of it; these three fields say what to do about it. On HG001:

| Gene | State | What the report adds |
|---|---|---|
| SLCO1B1 | `PARTIAL` (Decreased or Poor Function) | rs71581941 is the single uncalled defining position that separates them — `C/C` → Decreased, `T/T` → Poor, heterozygote → still open, so the row is marked *settles it*. All seven dependent statin recommendations are graded *different advice*, each with CPIC's wording for the Poor Function alternative. |
| CYP2C9, TPMT, NUDT15 (NA12878 raw calls, no BED) | `NO_CALL` by policy | the counts, the 50% threshold, the breakdown by evidence source and the next step for *each* kind of missing evidence (a BED answers `MISSING`, not a record that failed QC), plus the assume-reference call as an explicitly labelled hypothetical that no guidance uses. |

The grading is what makes the distinction actionable. A flag that reads the same for every drug tells
a reader nothing about which advice is actually in question; resolving each competing outcome against
CPIC does. Measured against the vendored CPIC tables, a CYP2C19 intermediate-versus-poor split changes
the advice for clopidogrel, the SSRIs, the tricyclics and voriconazole, and leaves the four PPIs
identical — so with that gene unresolved, PPI guidance can be read as settled and clopidogrel guidance
cannot.

Full reader-facing guidance: [What to do when a gene is PARTIAL or NO_CALL](../README.md#what-to-do-when-a-gene-is-partial-or-no_call).

## 5. Bring your own VCF (UI or API)

- **Web UI:** run `pgx serve` and use the **Upload VCF** tab. Plain or bgzipped VCFs are accepted; the server compresses and indexes them.
- **API:**

```bash
curl -F vcf=@my.vcf.gz -F bed=@callable.bed -F sample=SAMPLE1 localhost:8000/api/runs
curl localhost:8000/api/runs/<job_id>                       # status + current stage
curl localhost:8000/api/samples/SAMPLE1/findings            # integrated JSON
```

## 6. Grounded LLM explanations

```bash
ANTHROPIC_API_KEY=... pgx analyze -i ... --explain llm
```
The LLM sees only `findings.json`, and its answer is checked for selected inconsistencies before it is used (a targeted check, not proof of correctness). Unknown star alleles, a phenotype that differs from the computed one, or any dose all lead to rejection, and the deterministic template is used for that gene instead. The validator is covered by unit tests: `tests/unit/test_targets_annotation_ai.py`.

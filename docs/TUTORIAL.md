# Tutorial: from a public genome to a PGx report, stage by stage

This walkthrough takes about 15 minutes. You will run every stage on **HG001 (NA12878)**, look at what each stage produced, and then repeat the analysis on a genome of your choice.

## 0. Install

**Requirements.** Linux or macOS. On Windows, use **WSL2 (Ubuntu)**: `pysam` has no native Windows wheels.

| Tool | Version | Notes |
|---|---|---|
| Python | **3.12** (tested; 3.11 and 3.13 are expected to work) | `requirements.lock` is pinned for 3.12; newer interpreters such as 3.14 may lack wheels for the pinned packages |
| Java | **21** (17+ works) | PharmCAT; the same version is used by CI and Docker |
| Node | 22 | only to rebuild the UI |

The simplest way to get the right Python without system packages or `sudo` is [uv](https://docs.astral.sh/uv/):

```bash
git clone https://github.com/dojet3/pgx-intelligence && cd pgx-intelligence
curl -LsSf https://astral.sh/uv/install.sh | sh        # once; installs uv into your home folder
uv venv --python 3.12 .venv && source .venv/bin/activate
uv pip install -c requirements.lock -e ".[dev,api]"    # runtime deps pinned as in CI
sudo apt install -y openjdk-21-jre-headless            # Ubuntu/WSL; macOS: brew install openjdk@21
bash scripts/install_pharmcat.sh                       # downloads and verifies the PharmCAT jar
pytest -q                                              # "133 passed, 8 skipped" (the 8 need section 9)
```

With a system Python 3.12 instead: `python3.12 -m venv .venv` (on Ubuntu this needs the `python3.12-venv` package), then `pip install -c requirements.lock -e ".[dev,api]"`. Without Java, everything runs except the PharmCAT comparison, and its test is skipped.

Network access is needed for: Ensembl REST (`rest.ensembl.org`), GIAB (`ftp-trace.ncbi.nlm.nih.gov`), 1000 Genomes (`ftp.1000genomes.ebi.ac.uk`) and GitHub (PharmCAT jar).
If you are behind a TLS-inspecting proxy, export `CURL_CA_BUNDLE=/path/to/ca.pem` so htslib can read remote files.

## 1. Reference data (stage 0)

```bash
pgx setup
```
This resolves GRCh38 coordinates of the six genes from Ensembl in one batched REST call and writes `data/references/gene_regions.json` and `pgx_targets.bed`. Check the Ensembl release that is printed: it is stored in every report's provenance.

```bash
pgx fetch giab HG001
```
This range-queries only the PGx regions (a few hundred kb) of the 4 GB GIAB VCF via its tabix index, and downloads the confident-region BED.

## 2. Validate the input (stage 1)

```bash
pgx validate -i data/samples/HG001_giab_pgx.vcf.gz
cat outputs/HG001/01_ingestion.json        # single-stage commands write to outputs/<sample>/
```

What to look at:
- **`genome_build` / `build_evidence`**: the build is detected from the chr1 length (248,956,422 = GRCh38), not from free text.
- **`VARIANT_ONLY_VCF` warning**: this is the most important warning in the whole pipeline (see stage 4).
- **`phased_genotypes: 0`**: diplotypes will need phase inference.

Try breaking it: run `pgx validate` on a GRCh37 file. You get `BUILD_MISMATCH` and exit code 1.

## 3. Normalise (stage 2)

```bash
pgx normalize -i data/samples/HG001_giab_pgx.vcf.gz -s HG001
```

What to look at in `02_normalization.json`:
- **`split_records` / `het_alt_sites`**: HG001 has 7 sites where the person carries two different ALT alleles. Inspect one:

```bash
python - <<'EOF'
import pysam
for r in pysam.VariantFile("outputs/HG001/normalized.vcf.gz"):
    if "HET_ALT" in r.info:
        print(r.pos, r.ref, r.alts, r.samples[0]["GT"], "ORIG_GT =", r.info["ORIG_GT"]); break
EOF
```
- **`ref_mismatches: 0`**: every REF base was checked against GRCh38. A non-zero count would mean the wrong build or a corrupt file, and the pipeline would stop.

## 4. Run everything

```bash
pgx analyze -i data/samples/HG001_giab_pgx.vcf.gz -b data/references/HG001_GRCh38_v4.2.1_benchmark.bed \
            --qc-profile truth_set
```

Every full run gets its own folder, `outputs/HG001/runs/<run_id>/`. The file `outputs/HG001/LATEST` names the newest successful run, and `pgx latest HG001` prints its folder. It contains one file per stage:

| File | Open it to see |
|---|---|
| `manifest.json` | status and duration of each stage |
| `01b_subset.json` | how many records were kept from the PGx regions, and whether the index was used |
| `03_quality.json`, `rejected_calls.tsv` | QC status counts, Ti/Tv, het/hom, every rejected genotype and why |
| `04_targets.json` | for each defining position: genotype **and evidence source** |
| `05_annotations.json` | VEP consequence, HGVS, gnomAD AF, ClinVar per variant |
| `06_diplotypes.json` | matcher output incl. alternatives and alleles not excluded |
| `pharmcat/pharmcat.report.html` | PharmCAT's own report on the same input |
| `findings.json` | the integrated result (single source of truth) |
| `report.html` | the human-readable report |

Checks to make in the run's `report.html` (`pgx latest HG001`):
1. **CYP2C19 `*1/*2`**: rs4244285 is listed as `synonymous_variant` by VEP, yet `*2` is a no-function allele. Annotation and PGx function are different layers.
2. **SLCO1B1 `*1/*15 or *1/*45`**: one defining position lies outside the GIAB confident regions, so `*45` cannot be excluded. PharmCAT reports the same two.
3. **Drug guidance**: CPIC text, strength and population for clopidogrel, statins, NSAIDs, thiopurines and others.

## 5. The QC stage on real caller output

The GIAB truth set is pre-filtered (all PASS). To see QC at work, use raw GATK calls for the same person:

```bash
pgx fetch 1kgp NA12878                  # ~8 min: the source VCF has 3,202 samples
pgx analyze -i data/samples/NA12878_1kgp_raw_pgx.vcf.gz
```
In `03_quality.json`, look for `FILTERED` (VQSR), `LOW_GQ`, `INSUFFICIENT_DEPTH`, `ALLELE_IMBALANCE`, `QUALITY_UNKNOWN` (a required metric is missing) and `UNSUPPORTED` (spanning deletions `*`). This run uses the `default` QC profile, because these are raw caller output; the GIAB runs use `--qc-profile truth_set`, because benchmark calls are curated.

Three genes come back as **NO_CALL** and are flagged as conflicts with PharmCAT. Re-run with the confident BED of the same person and all six genes match PharmCAT:

```bash
pgx analyze -i data/samples/NA12878_1kgp_raw_pgx.vcf.gz \
            -b data/references/HG001_GRCh38_v4.2.1_benchmark.bed -o outputs_with_bed
```

Then benchmark the raw call set against the truth set:

```bash
pgx benchmark --truth "$(pgx latest HG001)/normalized.vcf.gz" --query "$(pgx latest NA12878)/qc.vcf.gz" \
              --bed data/references/HG001_GRCh38_v4.2.1_benchmark.bed
```

## 6. Callable regions from an alignment (stage 0b)

Section 5 showed the cost of a variant-only VCF: three genes no-called, because an absent
position is not evidence of a reference genotype. If you have the BAM or CRAM the VCF was called
from, `pgx callable` recovers that evidence. It reads per-base depth over the PGx regions only and
writes the regions that clear a depth threshold, as a BED that `analyze -b` consumes.

```bash
pgx callable -i <sample>.cram -o callable.bed --reference <GRCh38.fa>   # local or https:// URL
pgx analyze  -i data/samples/NA12878_1kgp_raw_pgx.vcf.gz -b callable.bed
```

A remote CRAM needs `--reference`; without it the command stops rather than trying to fetch
reference sequence over the network. Only the PGx regions are read, a few megabytes of a 15.8 GB CRAM rather than the whole file.

Beside the BED, `callable.json` records the thresholds, the source file name, the mean depth and
the per-gene callable fraction. The thresholds are a policy choice, so they travel with the result.

If any region returns no reads at all, the command names that region, writes its summary to
`<output>.failed.json` and exits without writing the BED: a region that was never read and a
region with no coverage look identical to a depth measurement, and a BED quietly missing a gene
would remove the evidence for it. Re-running usually fixes it, since the common cause is a remote
alignment that stopped answering; `--allow-unread-regions` writes the BED anyway when the regions
really are empty. The BED and its summary are written together or not at all, and an existing
pair is kept unless you pass `--force`, so a failed re-run cannot leave one run's BED standing
beside another run's summary.

### What this establishes, and what it does not

Read depth says a position was **assessed**. It does not say the sample matches the reference
there, so a reference genotype inferred this way (`INFERRED_REF`) is weaker evidence than an
explicit passing `0/0` call or a gVCF reference block, both of which carry the caller's own
evidence for that position. Specifically:

- The alignment must be the **same sample** as the VCF, from a compatible calling workflow.
  Nothing in the pipeline can verify that; only the genome build is checked. A BED built from
  the wrong alignment would manufacture confidence.
- An alternate allele the caller missed, or that a filter removed before the VCF was written,
  is invisible to a depth measurement.
- Depth here counts base observations, not independent fragments: supplementary alignments are
  counted, and the overlap of a read pair is counted twice.
- The thresholds are a choice. A different `--min-depth` gives a different BED, which is why the
  values used are written into the JSON summary.

On NA12878 the command reports 98.7% of the regions callable at a mean depth of 31x, and the
analysis goes from 3 of 6 genes called to 6 of 6, with no conflicts against PharmCAT. Note what
that agreement is and is not: PharmCAT receives the same preprocessed input, so it checks the
allele-matching algorithm, not the evidence behind it. And NA12878 is the same person as GIAB's
HG001 — reproducing the HG001 calls is a check on the chain, not an independent sample. Where coverage does fall
short, the BED simply does not cover those bases and the pipeline goes on saying so rather than
assuming a reference genotype, which is the point of deriving the regions from the reads at all.

## 7. Your own genome

### Supported inputs

| Input | Status |
|---|---|
| GRCh38 VCF with `chr`-prefixed contigs, single- or multi-sample, plain or bgzipped, sorted | **Supported** |
| Indexed (`.tbi`/`.csi`) vs unindexed | Both supported; indexed files are range-queried, unindexed files are streamed once |
| Variant-only VCF + callable/confident BED | **Supported**; the BED turns absent positions into `INFERRED_REF` |
| Variant-only VCF without a BED | Supported, but absent positions stay `MISSING` (genes may be no-called) |
| gVCF (GATK / DeepVariant style, `<NON_REF>` or `<*>`) | **Supported.** A reference block that covers a defining position and passes QC (`GQ`, `DP` or `MIN_DP`) is evidence for `0/0` (`REF_CALL`); a failing block gives `FAILED_QC`. Variant sites written as `A,<NON_REF>` are split and analysed normally. A callable BED is not needed for positions covered by blocks. |
| Phased VCF (`0\|1`, optional `FORMAT/PS`) | **Supported.** Phased genotypes constrain the diplotype search; genotypes phased without `PS` are treated as one chromosome-wide phase block. |
| GRCh37 / hg19, contigs without `chr` (e.g. `10`), unsorted files | **Rejected** with an explanatory error (build mismatch, rename contigs with `bcftools annotate --rename-chrs`, sort with `bcftools sort`) |
| BAM/CRAM as the genotype source | Not supported. The pipeline reads genotypes only from a VCF; an alignment is used solely to derive callable regions (section 6) |
| Structural variants, copy number (needed for CYP2D6) | Not supported |

Any supported VCF can be analysed like this:

```bash
bgzip -c my.vcf > my.vcf.gz && tabix -p vcf my.vcf.gz      # or let the web UI do it
pgx analyze -i my.vcf.gz -s MY_SAMPLE [-b my_callable_regions.bed]
```
- **gVCF input** gives real evidence for `0/0` through its reference blocks. For a variant-only VCF, a callable BED does the same job.
- **`--qc-profile truth_set`** is for curated benchmark VCFs such as GIAB, where per-call metrics may be absent by design. Use the default profile for your own caller output.
- **A callable BED** from your caller or coverage analysis (e.g. `mosdepth --quantize`) turns `MISSING` positions into `INFERRED_REF`.
- **`--max-missing 0.8`** relaxes the no-call threshold if you accept more uncertainty.

## 8. Web UI and API

```bash
pgx serve        # http://127.0.0.1:8000  ·  API docs at /docs
```
- **Public genome:** choose a GIAB sample (HG001 to HG005) or any 1000 Genomes ID (e.g. `HG00096`, `NA19240`) and watch the job move through the stages.
- **Upload VCF:** upload a VCF and optional BED.
- **Inspect results:** click a gene to see its evidence variants, and filter the drug guidance by drug or gene.

```bash
curl -X POST localhost:8000/api/runs/public -H 'Content-Type: application/json' \
     -d '{"source":"giab","sample":"HG003"}'
curl localhost:8000/api/runs/<job_id>
curl localhost:8000/api/samples/HG003/findings | jq '.genes[] | {gene, diplotypes, phenotype}'
```

## 9. Optional: LLM explanations

```bash
export ANTHROPIC_API_KEY=...            # PGX_LLM_MODEL to override the model
pgx analyze -i ... --explain llm
```
The model receives only the computed findings. Its JSON answer is checked before use for selected inconsistencies: it must not name unknown star alleles, phenotypes that differ from the computed ones, or doses. This is a targeted check, not a proof that every sentence is correct. A gene whose explanation fails validation gets the deterministic template, and the reason is shown in the report.

## 10. Optional: cross-check with PharmCAT's own pipeline

Stage 6 compares the two matchers on the *same* preprocessed input. Stage 7b gives the **original** VCF to
PharmCAT's official preprocessor and matcher, bypassing this pipeline's normalisation, QC and BED
inference, and reports each difference with possible contributing factors. It is optional. If anything is
missing or fails, the stage is marked SKIPPED or FAILED and the report is still written.

```bash
sudo apt install -y bcftools tabix                  # bcftools and bgzip >= 1.18 (checked at run time)
bash scripts/install_pharmcat_preprocessor.sh       # SHA-256-pinned PharmCAT 3.4.0 preprocessor
uv pip install -c requirements.lock -c requirements-native.lock -e ".[native]"   # or pip install ...

# A local GRCh38 FASTA with a .fai index (and .gzi if bgzip-compressed) is required.
# Preferably use the full GRCh38 reference. If you cannot download it, an EXPERIMENTAL
# 10 MB copy that is real sequence only near PharmCAT positions (N elsewhere, ~1 min):
python3 scripts/build_masked_reference.py tools/preprocessor/pharmcat_positions.vcf.bgz \
    --regions-bed data/references/pgx_targets.bed \
        data/references/grch38_pgx_masked.fa.bgz

pytest -q -m native                                 # 8 end-to-end tests: preprocessor + jar + report

pgx analyze -i data/samples/HG001_pgx.vcf.gz -b tests/fixtures/HG001_confident_pgx_regions.bed \
            --qc-profile truth_set --pharmcat-native --reference-fasta data/references/grch38_pgx_masked.fa.bgz
# add --native-absent-to-ref for the sensitivity configuration (PharmCAT assumes 0/0 at every absent site)
```

For each gene the CLI and `report.html` show:

- the diplotype verdict (MATCH, OURS_MORE_SPECIFIC, NATIVE_NO_CALL, ...);
- the preferred-phenotype agreement (AGREE, OVERLAP, DISAGREE, NOT_COMPARABLE), which compares the phenotypes of our reported diplotypes with those of PharmCAT's;
- the possible contributing factors.

Agreement between the two tools is a consistency check, not a measure of accuracy.

To reproduce the full validation set (five public genomes × three modes, about 7 minutes plus downloads):

```bash
python3 scripts/run_validation.py --reference data/references/grch38_pgx_masked.fa.bgz   # [--include-wgs]
```

Missing inputs, including the GIAB benchmark BEDs, are fetched automatically, or reported by name if they
cannot be fetched. The script exits non-zero if any required run fails or a native cross-check is
skipped or fails (`--allow-failures` overrides this). It writes `docs/validation/results-v0.1.0.json` and `summary-v0.1.0.md`. The expected results and their
interpretation are in [VALIDATION.md](VALIDATION.md).

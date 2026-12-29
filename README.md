# PGx Intelligence

**From genomic variants to pharmacogenomic insights: a research pipeline that takes a public VCF, filters variants by quality, annotates them and produces a CPIC-based pharmacogenomic report.**

> **Research use only.** The pipeline isn't clinically validated, and its output must not be used to make treatment decisions.

![Web UI](docs/img/frontend_sample.png)

## What it does

| Stage | Module | What happens |
|---|---|---|
| 0 | `references.py`, `sources.py` | Resolves GRCh38 gene coordinates from the **Ensembl REST API**, taking each region as the union of the gene's bounds and its defining positions, so a promoter or 3' variant (CYP2C19 `*17`, VKORC1 rs9923231) cannot fall outside the targets whatever the flank is. The release is recorded and can be pinned with `--ensembl-release`. It then range-queries only the PGx regions of a public genome (GIAB or 1000 Genomes), so no whole-genome download is needed. |
| 1 | `ingestion.py` | Validates the VCF. It checks the genome build from the contig lengths, the sample, the required FORMAT fields, whether the file is indexed, and gVCF versus variant-only input. |
| 1b | `subset.py` | Keeps only the padded PGx regions (gene ± 2 kb, which covers every allele-definition position) **before** any heavy processing, so a whole-genome VCF is never normalised or QC'd in full. Indexed files are range-queried; unindexed files are streamed once. |
| 2 | `normalization.py` | Runs `bcftools norm` to left-align indels and split multiallelic records. It then flags **het-alt genotypes**, where a `0` no longer means REF, and checks every REF base independently. |
| 3 | `quality.py` | A deterministic QC rule engine (`FILTER`, `QUAL`, `DP`, `GQ`, allele balance). Every call gets a status, and nothing is deleted. A missing metric gives `QUALITY_UNKNOWN`, never `PASS`; profiles separate caller output (`default`) from curated truth sets (`truth_set`). gVCF reference blocks are QC'd on `GQ` and `MIN_DP`. |
| 4 | `targets.py` | Determines the genotype at every star-allele-defining position and records *how we know it*: `OBSERVED`, `REF_CALL` (explicit `0/0` or a passing gVCF reference block), `INFERRED_REF`, `FAILED_QC`, `UNVERIFIED`, `AMBIGUOUS` or `MISSING`. Any overlapping record that is unresolved or unreliable, including deletions that start upstream, blocks a reference call. Phase (`|`, `PS`) is preserved. |
| 5 | `annotation.py` | **Ensembl VEP REST** in batches of 200, with a SQLite cache, retry and back-off. It returns consequence, HGVS, MANE transcript, gnomAD AF and ClinVar. |
| 6 | `interpretation/` | Our own star-allele **matcher**, which enumerates the orientations of unphased phase blocks (phased genotypes are constraints) and ranks candidates with a documented heuristic, reporting diplotype and phenotype resolution separately. It then looks up the CPIC phenotype and the CPIC drug guidance. **PharmCAT** runs on the identical input as a reference implementation. |
| 7 | `evidence.py` | Merges everything into `findings.json`, the single source of truth. Conflicts with PharmCAT are kept, not resolved. |
| 8 | `ai_explainer.py` | An optional LLM explanation layer. Its output is checked for selected inconsistencies with the computed findings (unknown star alleles, mismatched phenotypes, doses), and the pipeline falls back to a deterministic template if a check fails. The check does not prove every sentence correct. |
| 9 | `reporting/` | A self-contained HTML report plus JSON. |
| 10 | `api/`, `frontend/` | A FastAPI REST API and a dependency-free TypeScript UI. |

The panel covers CYP2C19, CYP2C9, VKORC1, SLCO1B1, TPMT, NUDT15, CYP2B6, CYP3A5 and CYP4F2. VKORC1 and CYP4F2 have no CPIC phenotype table, so their results are **genotype only** — the report shows the diplotype and the guideline lookup, and no phenotype is claimed.

Three genes are **deliberately excluded**, each with its reason recorded in [`config/genes.yaml`](config/genes.yaml):

| Gene | Why not |
|---|---|
| CYP2D6 | structural variants, copy number and CYP2D7 hybrids are not callable from a SNV VCF |
| UGT1A1 | the principal allele `*28` is a promoter TA repeat; callers represent it inconsistently and this pipeline has no validated interpretation for repeat alleles, so it is unsupported here rather than impossible in principle |
| DPYD | CPIC scores DPYD by the **two lowest-activity variants found**, and one chromosome may carry several. This matcher represents a sample as a pair of exact named alleles, which cannot express that: with two normal-function variants observed and a 0-activity variant uncalled, it would report Normal Metabolizer with no uncertainty. Needs a dedicated caller (PharmCAT has `LowestFunctionGeneCaller` and `DpydHapB3Matcher`) with its own validation |

## Results on public genomes

| Genome | Input | CYP2C19 | CYP2C9 | VKORC1 § | SLCO1B1 | TPMT | NUDT15 | CYP2B6 | CYP3A5 | CYP4F2 § | Matches PharmCAT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| HG001 (= NA12878) | GIAB truth set + confident BED | \*1/\*2 IM | \*1/\*2 IM (AS 1.5) | C/T | \*1/\*15 or \*1/\*45, Decreased | \*1/\*1 | \*1/\*1 | \*1/\*1 | \*3/\*3 PM | \*1/\*1 | **9/9** |
| HG002 / NA24385 | GIAB truth set + confident BED | \*1/\*1 NM | \*1/\*1 NM | T/T | \*1/\*1 Normal | \*1/\*1 | \*1/\*1 | \*2/\*5 | \*3/\*3 PM | \*4/\*5 | **9/9** |
| HG003 / NA24149 | GIAB truth set + confident BED | \*1/\*17 RM | \*1/\*1 NM | T/T | \*1/\*1 Normal | \*1/\*1 | \*1/\*1 | \*1/\*7 | \*3/\*3 PM | \*1/\*5 | **9/9** |
| NA19240 (Yoruba) | 1000G raw GATK calls, no BED | \*1/\*17 RM | no call | C/C | ambiguous (6 diplotypes) | no call | no call | \*1/\*1 | no call | \*1/\*5 | 5/9 † |
| NA12878 (= HG001) | 1000G raw GATK calls, no BED | \*1/\*2 IM | no call | C/T | \*1/\*15 Decreased | no call | no call | \*1/\*1 | no call | \*1/\*1 | 5/9 † |

§ Genotype only — CPIC publishes no phenotype table for these two, so the report shows the diplotype and the guideline lookup and claims no phenotype.

† This difference is a design decision, not an error. Without a callable-region BED, a variant-only VCF can't distinguish "reference" from "not sequenced". When more than 50% of a gene's defining positions are unknown, our matcher returns a no-call (`--max-missing`), whereas PharmCAT still reports `*1`. See [use case 2](docs/USE_CASES.md#2-same-person-two-call-sets-why-missing-is-not-reference).

### What the numbers above do and do not show

- **Beyond diplotypes:** for every genome with a callable BED, phenotypes and activity scores (compared per diplotype) and the full list of CPIC drugs with a matched recommendation (34 drugs) are also identical to PharmCAT's. For the two raw call sets without a BED, the drug lists differ only for drugs of genes the pipeline leaves unresolved, which is a likely explanation.
- **Honest uncertainty:** where missing data leaves an allele with a different function unexcluded, the phenotype is reported as *partially resolved* and the dependent CPIC recommendations as *provisional* (e.g. statins for HG002/HG003, whose SLCO1B1 has one defining position outside the confident regions).

- **Diplotype concordance with PharmCAT** compares two *algorithms* on the *same* preprocessed input (stage 4 output) and the same knowledge snapshot. It is not independent validation: an error in preprocessing would affect both tools equally.
- **Optional cross-check with PharmCAT's own pipeline (stage 7b):** PharmCAT's preprocessor and matcher run on the *original* VCF, without our normalisation, QC or BED logic. Diplotype agreement, preferred-phenotype agreement, our own uncertainty and drug-list agreement are reported separately. Under a sensitivity configuration in which PharmCAT assumes reference at every absent position, 17 of 18 GIAB gene calls have identical diplotypes. That configuration is **not** equivalent to our BED-aware inference, and the result is a consistency figure, not an accuracy estimate. Details, possible contributing factors for each difference, and runtime and memory figures (measured on one 2-vCPU VM) are in **[docs/VALIDATION.md](docs/VALIDATION.md)**.
- **Independent genomes:** HG001 and NA12878 are the **same person**; the table contains four distinct individuals (HG001/NA12878, HG002, HG003, NA19240).
- **Call-set benchmark** (`pgx benchmark`) measures the quality of the *input variant calls*, not of the star-allele matcher: raw 1000G NA12878 PASS calls against the GIAB HG001 truth set, inside confident regions of the original six genes, give precision 0.9986, recall 0.9693 and genotype concordance 1.000 (allele-level matching; hap.py/vcfeval is the standard for full benchmarking).
- **External validation against the CDC GeT-RM consensus** (`scripts/run_getrm.py`, five cell lines): CYP2C19, CYP2C9, VKORC1, TPMT and CYP3A5 agree on 5/5, NUDT15 on 3/3 where the table has a value, CYP2B6 on 3 with 1 ambiguous and 1 where the consensus is itself qualified. Of the differences, two are documented PharmVar renamings (`*1B`→`*37`, `*17`→`*15`) and three are this pipeline declining to separate candidate alleles; three remain **open** — we call a variant the consensus does not name, and the published materials do not record per-sample assay coverage, so whether that is a real discrepancy or an untested position cannot be decided from them. Verdicts are reported per gene and never summed into an accuracy figure; GeT-RM is a laboratory consensus, not absolute truth. Full account in **[docs/VALIDATION.md](docs/VALIDATION.md#5-external-validation-against-the-cdc-get-rm-consensus-v020)**.
- **Callable regions from an alignment** (`pgx callable`): a BAM or CRAM turns "absent from the VCF" into evidence of a reference genotype where read depth supports it, and leaves it uncalled where it does not. On NA12878's raw 1000G calls this takes the run from 6 of 9 genes called to 9 of 9. Coverage establishes that a position was *assessed*, not that it matches the reference, and it assumes the alignment is the same sample as the VCF — [what this does and does not establish](docs/TUTORIAL.md#what-this-establishes-and-what-it-does-not).
- **Acting on uncertainty:** an unresolved gene names the positions whose genotype would settle it, with its rsID and current evidence source; a provisional recommendation says whether the open question actually changes the advice, and shows CPIC's wording for the alternative when it does; a gene declined for missing data reports the arithmetic behind that decision. See [What to do when a gene is PARTIAL or NO_CALL](#what-to-do-when-a-gene-is-partial-or-no_call).

## What to do when a gene is PARTIAL or NO_CALL

Both mean the data did not settle the question. They do not mean the same thing, and they are acted
on differently.

**`PARTIAL` phenotype resolution** — a call was made, but a lower-ranked diplotype consistent with the
same data implies a different outcome. The report then answers two questions directly:

1. *Does it matter?* Every dependent CPIC recommendation is resolved again for the competing outcome.
   **same advice** means CPIC says the same thing either way, so the open question does not change
   that recommendation. **different advice** means it does, and the alternative text is shown beneath
   it. In HG001, all seven provisional statin recommendations are *different advice*; a CYP2C19
   intermediate-versus-poor split would leave the four PPI recommendations untouched.
2. *What would close it?* The **What would resolve this** table lists each uncalled defining position
   that would rule something out, with its rsID, its current evidence source, whether some genotype
   there *may settle* the question or every genotype merely narrows it, and what each possible
   genotype would leave. Each row is what the matcher returns when that genotype is supplied, so the
   table cannot promise more than the matcher would deliver; a row whose own search could not be
   completed says so rather than claiming nothing fits. For HG001's SLCO1B1 that is one position, rs71581941: `C/C` gives Decreased
   Function, `T/T` gives Poor Function, and a heterozygote leaves both open. A targeted assay of that
   one position settles the gene.

**`NO_CALL` from missing data** — more than `--max-missing` (default 50%) of the defining positions
had no usable evidence, so the pipeline declined to call the gene rather than read absence as
reference. Whether the sequencing itself covered those positions is a separate question that a
variant-only VCF cannot answer; what the policy decides is only what to do when the evidence is
absent. The report gives the counts, the threshold and
the breakdown by evidence source, and states what the call *would* have been if every uncalled
position were assumed reference — labelled a hypothetical, kept out of `diplotypes`, `phenotype` and
`status`, and never used for drug guidance.

What resolves it depends on *why* each position is uncalled, and the report says so per kind rather
than recommending one remedy for all of them:

| Evidence | What it means | What would resolve it |
|---|---|---|
| `MISSING` | no record at all | a callable-regions BED (`pgx callable`, then `analyze -b`) or a gVCF |
| `FAILED_QC` | a record exists and failed QC | review this run's QC thresholds, or re-sequence — callability information will not change it |
| `UNVERIFIED` | a record exists but the metrics needed to judge it are absent | re-call with those fields populated, or accept it deliberately with a looser QC profile |
| `AMBIGUOUS` | records conflict, or carry an allele the definition does not know | inspect the source records; phasing or a definition update may be needed |

Raising `--max-missing` relaxes the threshold rather than supplying evidence: it lets the matcher
proceed on what is present, which may or may not identify a diplotype — with two homozygous
positions and the rest missing, CYP2C19 stays `NO_CALL` even at 1.0 — and it does **not** turn a
missing genotype into a reference one. Reading absence as reference is the separate, labelled
hypothetical the report shows. The table above is how you add evidence; the threshold is how you
change what counts as enough.

A `NO_CALL` can also come from a novel allele or a phasing search too large to enumerate. Those carry
no missing-data arithmetic, because more evidence at the same positions would not change them.

**Acting on a provisional recommendation in research work:** treat *same advice* as settled for that
drug — the open question cannot change it. Treat *different advice* as genuinely open, and prefer
resolving the position over choosing between the two texts.

## Quick start

```bash
# Python 3.12 (tested), Java 21 (17+) for PharmCAT, Node 22 only to rebuild the UI.
# Windows: use WSL2. Full setup, including uv for Python 3.12: docs/TUTORIAL.md section 0
pip install -c requirements.lock -e ".[dev,api]"
./scripts/install_pharmcat.sh          # optional but recommended
pytest -q                              # offline; 8 native end-to-end tests skip unless the optional toolchain is installed

pgx setup                              # gene coordinates from Ensembl
# pgx setup --ensembl-release 116      # pin the release: coordinates move between them, and a
#                                      # mismatch fails loudly instead of resolving different ones
pgx fetch giab HG002                   # PGx regions + confident BED of a GIAB genome
pgx analyze -i data/samples/HG002_giab_pgx.vcf.gz \
            -b data/references/HG002_GRCh38_v4.2.1_benchmark.bed \
            --qc-profile truth_set            # GIAB = curated truth set (see config/quality.yaml)
open "$(pgx latest HG002)/report.html"     # newest successful run

pgx serve                              # UI + API on http://127.0.0.1:8000
```

Optional cross-check with PharmCAT's own pipeline (needs bcftools >= 1.18 and a local GRCh38 FASTA): [tutorial section 9](docs/TUTORIAL.md#9-optional-cross-check-with-pharmcats-own-pipeline). Reproducing the validation set: `python3 scripts/run_validation.py --reference <GRCh38.fa>`; the GeT-RM comparison: `python3 scripts/run_getrm.py --reference <GRCh38.fa>`.

Docker (non-root, pinned dependencies, checksum-verified PharmCAT): `docker build -t pgx-intelligence . && docker run -p 127.0.0.1:8000:8000 pgx-intelligence`

For reproducible installs, `pip install -r requirements.lock && pip install --no-deps -e .` uses the pinned dependency set that CI and Docker use.

To test it on your own genome, see the **[tutorial](docs/TUTORIAL.md)**, the **[use cases](docs/USE_CASES.md)** and the **[architecture and design decisions](docs/ARCHITECTURE.md)**.

## Repository layout

```
src/pgx/
  cli.py              Typer CLI (setup, fetch, analyze, validate, normalize, benchmark, serve)
  pipeline.py         orchestration + manifest.json
  models.py           shared data contracts (Pydantic)
  ingestion.py        stage 1        normalization.py   stage 2
  quality.py          stage 3        targets.py         stage 4
  annotation.py       stage 5        interpretation/    stage 6 (matcher, pharmcat, recommendations)
  evidence.py         stage 7        interpretation/pharmcat_native.py  stage 7b (optional)
  ai_explainer.py     stage 8
  reporting/          stage 9        api/               stage 10 (FastAPI)
  references.py, sources.py, benchmark.py
config/               genes.yaml, quality.yaml, pipeline.yaml
data/references/      pinned PharmCAT knowledge snapshot, gene regions
data/samples/         HG001 PGx subset (28 KB) for demos
frontend/             TypeScript UI (src/ -> dist/)
scripts/              PharmCAT jar + preprocessor installers (SHA-256 pinned), validation runner,
                      experimental masked-reference builder
docs/                 TUTORIAL, USE_CASES, ARCHITECTURE, VALIDATION, validation/ (results), examples/
tests/                unit + offline integration (incl. PharmCAT concordance)
```

Each run writes every intermediate file to its own directory, `outputs/<sample>/runs/<run_id>/`, together with a `manifest.json` (stage, status, duration and peak memory) and a `pipeline.log`, so any stage can be inspected. A small pointer file, `outputs/<sample>/LATEST`, names the newest successful run. It is switched with a single atomic file replace only after a run finishes, so a failed or interrupted run never affects the previous result; `pgx latest <sample>` prints that run's directory. Sample IDs from the VCF are kept for display, while folder names are sanitised and never shared by two different IDs.

> **The web server is a local demo.** It has no authentication and binds to `127.0.0.1` by default. Don't expose it to a network, and don't upload genomes of real people you are not authorised to process. See [the security model](docs/ARCHITECTURE.md#security-model).

## Data sources and licences

| Component | Source | Licence / terms |
|---|---|---|
| This project's code | this repository | MIT (`LICENSE`) |
| Allele definitions, phenotype tables, guideline recommendations | [PharmCAT](https://github.com/PharmGKB/PharmCAT) v3.4.0 snapshot in `data/references/pharmcat/` | MPL-2.0 (file-level; definitions copied unmodified, guidance file filtered to CPIC + target genes; licence copy included) |
| Underlying PGx knowledge | [CPIC](https://cpicpgx.org) / [ClinPGx](https://www.clinpgx.org) (PharmGKB) | CPIC content CC0 1.0 (attribution requested); PharmGKB content CC BY-SA 4.0 |
| Variant annotation | [Ensembl VEP REST](https://rest.ensembl.org) | queried at runtime, not redistributed |
| HG001 demo subset (`data/samples/`) and example reports | [Genome in a Bottle](https://www.nist.gov/programs-projects/genome-bottle) (NIST), [1000 Genomes](https://www.internationalgenome.org/) | public reference data, consented for open release |
| PharmCAT jar | downloaded by `scripts/install_pharmcat.sh` | MPL-2.0, not committed |

CPIC guidelines are updated over time, so check [cpicpgx.org](https://cpicpgx.org) for the current version. This project is independent and is not affiliated with or endorsed by ClinPGx, PharmGKB, CPIC, PharmCAT, PharmVar, NIST or Ensembl. PharmGKB and CPIC are registered marks of the U.S. Department of Health & Human Services.

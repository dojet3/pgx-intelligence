# Architecture and design decisions

## Shape: a modular monolith

```mermaid
flowchart TD
  A[Public VCF / upload] --> S1[1 Ingestion & validation]
  S1 --> S2[2 Normalisation<br/>bcftools norm + het-alt flags]
  S2 --> S3[3 QC rule engine]
  S3 --> S4[4 PGx target extraction<br/>evidence per position]
  S4 --> S5[5 Annotation<br/>Ensembl VEP REST + SQLite cache]
  S4 --> S6a[6a Own star-allele matcher]
  S4 --> S6b[6b PharmCAT reference run]
  S6a --> S6c[6c CPIC phenotype + drug guidance]
  S5 --> S7[7 Evidence integration<br/>findings.json]
  S6b --> S7
  S6c --> S7
  S7 --> S8[8 Explanations<br/>LLM validated or template]
  S8 --> S9[9 HTML + JSON report]
  S7 --> API[10 FastAPI + TypeScript UI]
  KB[(Pinned knowledge<br/>PharmCAT v3.4.0 snapshot)] --> S4 & S6a & S6c
```

Each stage is a plain function with typed (Pydantic) inputs and outputs. All stages run in one process with a synchronous orchestrator (`pipeline.py`). Every intermediate file is written to a per-run directory and listed in `manifest.json` together with its duration and peak memory (`seconds`, `max_rss_mb`); the `LATEST` pointer is switched atomically only after success (`runs.py`). Stage 1b (`subset.py`) cuts the input down to the PGx regions before any heavy work.

- **Why not microservices or a queue?** One sample takes under a minute, and the bottleneck is remote I/O, not CPU. Distributing it would add operational cost without solving a real problem.
- **How would it scale?** The stage boundaries are already the seams. You would shard by sample (or chromosome), move the job runner to a queue (Celery or a workflow engine such as Nextflow), replace remote FASTA reads with a local cached reference and replace VEP REST with a local VEP cache. For cohorts, per-sample `findings.json` files can be flattened into Parquet or DuckDB.

## Key decisions

### 1. Separate computation, interpretation and explanation
Three kinds of logic are kept apart on purpose:

- **Data processing** (stages 1–4) is deterministic and rule-based.
- **Scientific interpretation** (stage 6) is driven only by curated knowledge: PharmVar/CPIC through PharmCAT.
- **Explanation** (stage 8) is the only place an LLM may appear. It receives the immutable findings, and its text is checked for selected inconsistencies with them (unknown alleles, mismatched phenotypes, doses). It never computes or changes a genotype, diplotype, phenotype or dose. The check is targeted; it cannot prove every statement in the text correct.

### 2. A missing position is not a reference genotype
A variant-only VCF lists only differences from the reference. An absent position can mean "reference" or "not sequenced / filtered". Stage 4 records the evidence for every defining position:

| Source | Meaning | Used as genotype? |
|---|---|---|
| `OBSERVED` | variant record, QC PASS | yes |
| `REF_CALL` | explicit `0/0` (joint-called VCF), QC PASS | yes |
| `INFERRED_REF` | absent, but inside a callable/confident BED | yes (with a note) |
| `FAILED_QC` | record present but failed QC | no → missing |
| `AMBIGUOUS` | undefined allele, or overlapped by an upstream deletion (`*`) | no |
| `MISSING` | absent and no evidence | no |

Unresolved results carry what would change them. Three fields on every gene, all derived from data
already in `findings.json`, never from new inference:

| Field | Set when | Holds |
|---|---|---|
| `resolving_positions` | the compatible candidates imply more than one outcome | each uncalled defining position whose genotype would rule out at least one outcome: `position`, `rsid`, current evidence `source`, `resolves_fully` (at least one genotype here would settle it, not every one — hence "may settle it" in the report), and `outcomes_by_genotype` — what each concrete genotype would leave, or `could not be evaluated` when that probe hit a limit of its own, which never counts as evidence that the position is informative. Each entry is obtained by **re-running the matcher** with that genotype supplied, so the table cannot offer a genotype the matcher would read differently or omit an outcome it would still find compatible. Empty, with a message, when the candidate search was truncated or the genotype combinations exceed `MAX_PROBES`. |
| `no_call_detail` | and only when the `max_missing_fraction` policy declined the gene | `missing`, `total`, `threshold`, `missing_by_source`, `next_steps` (one per source kind actually present — BED or gVCF evidence answers `MISSING` only; raising `--max-missing` relaxes the threshold and is not equivalent to supplying evidence, nor to assuming reference), and the assume-reference `hypothetical_diplotype` / `hypothetical_phenotype` with a `hypothetical_status` of `resolved`, `no_match` or `incomplete`. `incomplete` means the hypothetical search hit a computational limit, which implies nothing about whether a diplotype would fit. Both this and the probe rows read `GeneResult.search_complete`, an explicit status, rather than inspecting `messages`. The hypothetical is the call this pipeline refuses to make, so it never appears in `diplotypes`, `phenotype`, `status` or drug guidance, which read only those. |
| `Recommendation.provisional_impact` | a matched recommendation depends on a `PARTIAL` gene | `same_advice` when every competing outcome resolves to the same CPIC text for the same drug and population — with `strength_differs` and `alternative_strength` when the text matches but the classification does not; `different_advice` with `alternative_text` (CPIC's own wording), `alternative_outcome` and `more_alternatives` otherwise, including when no CPIC row applies to the combination; `unknown` when the candidate set was truncated or there is nothing to compare against. Alternatives are resolved through the same `row_matches` as the primary lookup, so a competing outcome with no key reaches CPIC's own `No Result` fallback rows instead of being declined unexamined. |

A position is resolving only if it separates *outcomes* (phenotype, activity score, CPIC key), not
merely diplotypes: one that distinguishes two diplotypes with the same phenotype changes nothing the
reader acts on. The genotypes offered are concrete — IUPAC ambiguity codes (CYP2C19 `*2` carries `R`
at rs58973490) and alternative sequences (NUDT15 `*3`) are expanded with the meaning
`allele_matches` gives them, so every genotype shown is one a VCF could actually report.

### 2b. Any unreliable overlapping evidence blocks a reference call
A definition position is checked against **every record that overlaps its REF span**, wherever it starts and whatever its QC status. A record counts only if it actually changes bases in that span: the anchor base of an indel is unchanged, and an insertion counts only inside the span or at the same insertion point as a defined insertion. Evidence is then classified in this order:

| Evidence | Examples | Result |
|---|---|---|
| **Unreliable** | defined allele or overlapping record that failed QC; missing metrics; partial genotype (`./1`); non-diploid genotype; a QC-failed `0/0` (non-carriage not confirmed); a failing gVCF block | `FAILED_QC` / `UNVERIFIED` - never reference |
| **Conflicting** | two records put different alleles on the same haplotype; more than two allele copies | `AMBIGUOUS` |
| **Blocking** | the sample carries an unknown allele, a deletion that starts upstream, a `*` or symbolic allele, or an allele of *another* definition position that alters these bases | `AMBIGUOUS` |
| **Observed** | a defined allele is carried | `OBSERVED` (phase kept; records that disagree on phase are treated as unphased) |
| **Confirmed reference** | a passing `0/0` for this site; passing gVCF blocks that **together cover the whole REF span** | `REF_CALL` |
| **Inferred reference** | no record at all, and the **whole REF span** lies inside one merged callable-BED interval | `INFERRED_REF` |
| otherwise | e.g. blocks covering only part of the span, an indel crossing a BED boundary | `MISSING` |

gVCF reference blocks have their own QC rules (`quality.evaluate_ref_block`): `FILTER '.'` is normal for blocks and accepted (a named filter fails), `QUAL` is ignored, `GQ` is required, and depth uses `MIN_DP` in preference to `DP`.

### 2c. Missing quality metrics are not a pass
QC distinguishes three outcomes: `PASS`, a concrete failure (`LOW_GQ`, `FILTERED`, ...), and `QUALITY_UNKNOWN`, used when a metric the active profile requires is absent (`DP`, `GQ`, `QUAL '.'`, `FILTER '.'`). Unknown is never treated as pass. The `truth_set` profile relaxes these requirements for curated benchmark calls (GIAB), where per-call metrics may be absent by design.

### 3. After a multiallelic split, `0` means "not this ALT"
`bcftools norm -m -any` turns a `1/2` genotype into `1/0` and `0/1`. Sibling ALTs at the same site become `0/0`, even though the person carries no reference copy. Stage 2 stores `INFO/ORIG_GT` and `INFO/HET_ALT` so later stages never read that `0` as REF. QC also skips the allele-balance check for these records.

### 4. Our own matcher *and* PharmCAT
- **The matcher** (`interpretation/matcher.py`) is a transparent re-implementation of the core idea. Heterozygous positions are grouped into **phase blocks**: positions phased together (same `PS`, or phased without `PS`) keep their known orientation, and each unphased het is its own block. It enumerates the 2^(b−1) orientations of the b blocks and matches each haplotype against every named allele, where a null cell means the reference base. Fully phased input therefore gives exactly one phasing, and a diplotype that contradicts known phase is never produced.
- **Ranking, not probability:** candidates are ranked by the number of *observed* defining positions (the most specific explanation wins). This is a heuristic; it says nothing about how likely each diplotype is. Other orientations are listed as alternatives.
- **Two resolution levels:** `diplotype_resolution` (`UNIQUE` / `MULTIPLE` / `NONE`) and `phenotype_resolution` are reported separately, because several diplotypes can imply the same phenotype (e.g. HG001 SLCO1B1 \*1/\*15 or \*1/\*45, both Decreased Function). `UNIQUE` means one best-ranked explanation, not proof of biological uniqueness. Phenotype resolution is:
  - `UNIQUE`: every candidate maps to one phenotype, and no allele left unexcluded by missing data has a different function;
  - `PARTIAL`: one preferred outcome, but either some preferred candidate has no CPIC phenotype, or a *compatible* lower-ranked diplotype implies a different (phenotype, activity score, CPIC lookup key). Ranking (score = number of observed defining positions) only chooses which diplotype is *reported*; uncertainty is assessed over **all** compatible diplotypes (`compatible_diplotypes`, capped at 200,000 pairs — truncation also yields `PARTIAL`), and the competing ones are listed in `competing_outcomes`. Drug guidance for a `PARTIAL` gene is always marked provisional.
  - `MULTIPLE`: candidates imply different phenotypes;
  - `UNKNOWN`: no candidate has a CPIC phenotype;
  - `NONE`: no call.
- **Activity scores are never picked:** all scores among the candidates are kept (`activity_scores`); a single `activity_score` is reported only when every candidate agrees.
- **Guidance follows the resolution:** a CPIC lookup key is used only for `UNIQUE` or `PARTIAL` phenotypes with one lookup key and at most one activity score. Recommendations that depend on a `PARTIAL` phenotype are marked **provisional**, with the reason.
- **PharmCAT 3.4.0** runs on the *identical* PharmCAT-ready VCF produced by stage 4, including phase. Any disagreement therefore comes from the algorithms, not the input, and it is written to `findings.conflicts`. Three things are compared: diplotypes; phenotype and activity score **per diplotype** reported by both tools; and the list of CPIC drugs with a matched recommendation. A difference in drug lists is reported together with the genes the pipeline left unresolved, as a *possible* explanation; causality is not claimed.
- **Deliberate difference:** above `--max-missing` (50%) unknown positions, our matcher returns a no-call, whereas PharmCAT reports `*1`. This is the conservative choice for research data without a callable BED.

### 4b. An independent run of PharmCAT's own pipeline (optional)

Agreement in stage 6 cannot catch errors in normalisation, QC or reference inference, because
PharmCAT receives our stage-4 VCF. Stage 7b (`--pharmcat-native`) therefore runs PharmCAT's own
preprocessor on the original input VCF and compares the result gene by gene. Diplotype agreement,
preferred-phenotype agreement (set-based), our own uncertainty and drug-list agreement are reported separately.
Differences come with *possible contributing factors* derived from the data (absent positions, BED
inference, QC rejections, the missing-fraction policy). These are not demonstrated causes. The comparison is
reported only and never changes our calls.

The stage is isolated. Every problem becomes `status` SKIPPED (requirements not met) or FAILED with a
typed `error_kind` (`reference_index`, `startup`, `timeout`, `tool_error`, `missing_output`,
`malformed_output`, `internal`), and the run and its report continue. An execution failure carries no
gene results, so it can never look like a biological no-call. Error text is stripped of absolute paths. The
preprocessor and positions file are SHA-256 pinned like the jar. bcftools and bgzip >= 1.18 and a valid
FASTA index (`.fai`, plus `.gzi` for bgzip, with all required contigs) are checked before running.
Results: [VALIDATION.md](VALIDATION.md).

### 5. VEP consequence ≠ pharmacogenomic function
rs4244285 (CYP2C19\*2) is a *synonymous* variant (p.Pro227=) according to VEP. It is nevertheless a no-function allele, because it creates a cryptic splice site. The report shows both views side by side, and allele function always comes from the allele definitions.

### 6. Reproducibility and provenance
- **Pinned knowledge:** the PharmCAT knowledge snapshot is pinned (tag, commit and data version in `VERSION.json`).
- **Recorded versions:** the Ensembl release, bcftools version, reference FASTA, QC thresholds and input paths are all recorded in `findings.provenance`.
- **Cached annotation:** VEP results are cached by input plus parameter hash, so re-runs are offline and identical.

### 7. External API hygiene (Ensembl REST)
- **Batching:** requests are sent in batches of 200 (the endpoint limit).
- **Retries:** `Retry-After` is honoured on HTTP 429, with exponential back-off on 5xx errors.
- **Failure isolation:** a VEP failure marks those variants with an error but does not stop the pipeline. Annotation is informative, not decisive.

## Security model

The web server (`pgx serve`) is a **local, single-user demo**, not a multi-user service.

- **Network exposure:** there is no authentication. The server binds to `127.0.0.1` by default and prints a warning for any other host. The Docker image must be published as `-p 127.0.0.1:8000:8000`.
- **Untrusted identifiers:** sample names from VCF headers and forms are reduced to `[A-Za-z0-9._-]` (`runs.safe_id`), and every output path is checked to stay inside `outputs/` (`runs.ensure_inside`).
- **Uploads:** files are streamed to disk in 1 MB chunks with a size limit (`PGX_MAX_UPLOAD_MB`, default 500), deleted after the run (`PGX_KEEP_UPLOADS=1` keeps them), and the job queue is bounded (`PGX_MAX_PENDING_JOBS`, default 3).
- **Error hygiene:** clients receive short error messages; tracebacks go only to the server log.
- **Supply chain:** dependencies are pinned in `requirements.lock`, the PharmCAT jar is verified against a pinned SHA-256 before use, and the container runs as a non-root user. CI runs gitleaks over the full history and `pip-audit`.
- **External services:** variant coordinates are sent to Ensembl VEP for annotation, and, only with `--explain llm`, the computed findings are sent to the Anthropic API. For a real person's genome, both count as sharing genetic data; disable them (`--no-annotation`, default `--explain template`) unless you have consent.
- **Portable, not public:** `findings.json` and `report.html` contain no local file-system paths, so they can be moved between machines; `manifest.json` and `pipeline.log` do contain paths and stay local. Path-free does **not** mean safe to share: both files hold a person's genotypes and pharmacogenomic phenotypes, which are personal genetic data. Share them only with consent, unless they come from public reference genomes such as GIAB or 1000 Genomes.
- **Run integrity:** each run writes only to its own directory; `LATEST` is replaced with one atomic `os.replace`. Readers therefore always see a complete run, and a failed publication leaves the previous result in place (failure-injection and concurrent-reader tests in `tests/unit/test_runs_subset.py`).
- **Sample identity:** the VCF sample ID is display-only. Storage folders are claimed atomically through `sample.json`, and an ID that would collide after sanitising (e.g. `A/B` vs `A_B`) gets a hash-suffixed folder.
- **Job lifecycle:** every API failure after a job is created, including I/O errors, cancelled requests and a worker that cannot start, marks the job `failed` and deletes its upload, so failures cannot fill the job queue.

## Known limitations

- **Candidate caps.** Our matcher enumerates at most 200,000 compatible diplotype pairs per gene. Reaching the cap marks the phenotype `PARTIAL`, never resolved. The native cross-check lists at most 20 PharmCAT candidates per gene (`native_count` keeps the total).
- **Memory figures.** `manifest.json → max_rss_mb` is the process's *cumulative* peak (`ru_maxrss`) up to the end of each stage, not a per-stage value, and it excludes child processes such as the PharmCAT JVM.
- **No CYP2D6.** Supporting it would need copy-number and structural-variant calling from BAM/CRAM (e.g. Cyrius, StellarPGx, Aldy).
- **Unphased input** is resolved by scoring, so phase ambiguity is reported rather than solved. Read-backed phasing (WhatsHap) or long reads would resolve it.
- **Simple benchmarking.** `pgx benchmark` compares alleles after normalisation. Haplotype-aware tools (hap.py, vcfeval) are the standard for full benchmarking.
- **Untuned QC thresholds.** The thresholds are teaching defaults, not tuned per platform or caller.

### Duplicate and contradictory genotype records (target extraction)

Several VCF records can describe the same target position (duplicated lines, split multiallelic sites, overlapping callers). Before deciding the evidence source, `targets._reconcile` merges them:

| Situation | Result |
|---|---|
| Equivalent records (e.g. `0/1` and `1/0`, unphased) | de-duplicated; one heterozygote |
| Same allele, different dosage (e.g. `0/0` vs `1/1`) | `AMBIGUOUS` |
| Unphased records | allele order is **never** used as phase |
| Phased records with different PS or opposite orientation | `AMBIGUOUS` |
| Two different ALTs claimed on the same haplotype | `AMBIGUOUS` |
| Legitimate split multiallelic `1/2` (`1\|2`) | reconstructed as ALT1/ALT2 (phase kept when consistent) |


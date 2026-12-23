# Backlog — v0.2.0 and later

Research use only. Items are ordered by value, not by effort. Anything not listed here is out of scope
until it is.

## v0.2.0 — acting on uncertainty

v0.1.0 *measures* uncertainty (`diplotype_resolution`, `phenotype_resolution`, `competing_outcomes`,
provisional guidance) but does not tell the reader what to do about it. External review put it plainly:
"how you handle the uncertain calls in practice, that part feels underexplored." These four items close
that gap. All of them build on data already present in `findings.json`.

### 1. Grade provisional guidance by its actual clinical impact
`provisional` currently means the same thing for every drug, although the competing candidates often lead
to identical advice. Measured against the vendored CPIC tables:

| Gene, competing phenotypes | Drug | Does the recommendation differ? |
|---|---|---|
| CYP2C19 IM vs PM | clopidogrel | **Yes** — "consider an alternative" vs "avoid if possible" |
| CYP2C19 IM vs PM | citalopram, escitalopram, voriconazole | **Yes** — PM advises a different agent |
| CYP2C19 IM vs PM | omeprazole and the other PPIs | No — identical text |
| SLCO1B1 Decreased vs Poor | atorvastatin | **Yes** — ≤40 mg vs ≤20 mg starting dose |
| SLCO1B1 Decreased vs Poor | pravastatin | **Yes** — no cap vs ≤40 mg |
| SLCO1B1 Decreased vs Poor | simvastatin, lovastatin | **Yes** — both say to switch statin, but Decreased still allows a capped dose "if therapy is warranted" (<20 mg/day, ≤20 mg/day); Poor does not |

> Corrected 2026-12-23, while implementing this item: the simvastatin and lovastatin rows originally
> read "No — both say to switch statin". The comparison had stopped at the opening sentence; the full
> CPIC texts differ in the second. In HG001 all seven provisional statin recommendations therefore
> depend on the open SLCO1B1 question. The CYP2C19 rows were rechecked and stand: the four PPIs give
> identical text for IM and PM.

So the flag alone cannot tell a reader which provisional advice depends on the open question: in
HG001 every one does, while a CYP2C19 IM/PM split would leave the PPI advice untouched.

Proposal: for every matched recommendation, resolve the CPIC text for each competing outcome as well and
classify it as `provisional_no_impact` (all candidate outcomes give the same text) or
`provisional_divergent` (they differ), listing the alternative recommendation in the second case. Surface
the distinction in `findings.json`, the HTML report and the web UI.

### 2. "What would resolve this"
For each gene whose resolution is not `UNIQUE`, list the specific defining positions whose genotype would
discriminate between the competing diplotypes, with their rsIDs and current evidence source. In HG001
SLCO1B1 this is a single position outside the confident BED, so the report would say exactly which assay
closes the gap instead of leaving the reader with "partial".

### 3. Distinguish "no data" from "policy"
`NO_CALL` currently reads as an absence of information. In NA12878 it is a deliberate choice: more than
`max_missing_fraction` of the defining positions were uncalled, so the pipeline declined to assume
reference. Report the counts, the threshold, and what the call would have been under an
assume-reference policy — the NA12878 vs HG001 pair (same person, two call sets) already demonstrates
both the value and the cost of that policy.

### 4. Document the reader-facing workflow
One section in README and USE_CASES answering directly: what to do when a gene comes back `PARTIAL`, what
to do when it comes back `NO_CALL`, and when a provisional recommendation is safe to act on in a research
context.

### 5. Independent validation against CDC GeT-RM
Carried over from v0.1.0: GeT-RM reference materials are characterised independently of PharmCAT, so they
test accuracy rather than tool-to-tool consistency. This is the only item here that can change the
project's validation claims.

## Later

- **Gene region definition.** Replace the fixed `flank_bp: 2000` with "gene bounds ∪ all defining
  positions + margin", so promoter variants (CYP2C19\*17 at 636 bp before the gene, VKORC1 rs9923231 at
  388 bp past it) cannot depend on a guessed padding size.
- **Pin the Ensembl release.** `pgx setup` always resolves against the current release; record and
  optionally pin it so coordinates cannot drift between runs.
- **CYP2D6.** Out of scope while the input is an SNV VCF: structural variants, copy number and CYP2D7
  hybrids are not callable from one.

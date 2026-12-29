# Backlog — v0.3.0 and later

Research use only. Items are ordered by value, not by effort. Anything not listed here is out of scope
until it is.

## Shipped in v0.2.0

All six items of the v0.2.0 backlog are released: `pgx callable`, impact-graded provisional guidance,
resolving positions, policy no-calls separated from missing data, the reader-facing workflow
documentation, three more pharmacogenes, and GeT-RM validation. See `CHANGELOG.md` for what each became
and `docs/VALIDATION.md` for what the validation showed.

## v0.3.0

### 1. Nomenclature versions
GeT-RM validation surfaced this and could not resolve it: the consensus is published under allele names
(`SLCO1B1 *1B`, `*17`) that the current PharmCAT definitions do not carry, so name-level agreement for
SLCO1B1 and CYP4F2 cannot be measured. A curated, sourced mapping between nomenclature versions would
close it. It must be curated — inventing equivalences to raise a concordance figure would be the exact
failure this project is built to avoid.

### 2. CYP2D6
Carried from v0.2.0. Out of scope while the input is an SNV VCF: structural variants, copy number and
CYP2D7 hybrids are not callable from one. Needs either a different input type or an explicit refusal in
the tool rather than silence.

### 3. UGT1A1
Carried from v0.2.0. `*28` is a promoter TA repeat that callers represent inconsistently; needs a
validated repeat interpretation.

### 4. DPYD
Deferred in v0.2.0 with its reasoning recorded in the changelog: CPIC scores DPYD by the two
lowest-activity variants found and one chromosome may carry several, which a pair of exact named alleles
cannot express. Needs a dedicated caller and its own validation.

### 5. More GeT-RM samples
Five samples is enough to find systematic differences, not enough to estimate a rate. The table has 363
samples and 173 have a 30x CRAM; the runner takes `--samples` and the CI job is already opt-in.

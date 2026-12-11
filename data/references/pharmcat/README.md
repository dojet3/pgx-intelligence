# Vendored PharmCAT knowledge snapshot

Files taken from https://github.com/PharmGKB/PharmCAT at the tag/commit in `VERSION.json`
by `scripts/vendor_pharmcat_data.py`:

- `alleles/*_translation.json` - named-allele definitions per gene (**unmodified copies**)
- `phenotypes/*.json` - allele function and diplotype -> phenotype tables (**unmodified copies**)
- `cpic_guidance.json` - **modified file**: a filtered subset of PharmCAT's
  `src/main/resources/org/pharmgkb/pharmcat/reporter/prescribing_guidance.json`, keeping only
  guidelines whose source is CPIC and that involve at least one target gene. Entries are kept
  verbatim; nothing is edited or added. The filter is reproducible with the vendor script.

## Licensing

- These files, including the filtered `cpic_guidance.json` (a modification under MPL-2.0
  section 3.1), are distributed here under the **Mozilla Public License 2.0** (copy in `LICENSE-PharmCAT-MPL-2.0.txt`). The source form is available at
  the PharmCAT repository linked above.
- The underlying knowledge is curated by ClinPGx:
  - CPIC content is released under **CC0 1.0** (public domain dedication). CPIC asks for
    attribution to cpicpgx.org, citation of the relevant guideline publications, and a note
    that guidelines are updated over time - always check cpicpgx.org for the current version.
  - PharmGKB-curated content (e.g. guideline annotations) is licensed under **CC BY-SA 4.0**.
- PharmGKB and CPIC are registered marks of the U.S. Department of Health & Human Services.
  This project is independent and is not affiliated with or endorsed by ClinPGx, PharmGKB,
  CPIC, PharmCAT or PharmVar.

Refresh with a newer PharmCAT release by re-running the vendor script and the test suite.

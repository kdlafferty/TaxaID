# TaxaMatch 1.0.0

* First public release.
* Stores and standardizes raw match data from external tools that compare
  biological observations -- eDNA sequences, images, acoustic recordings --
  against reference databases, reading sequence tables and the outputs of
  image and acoustic classifiers.
* Outputs a canonical match object, one row per observation and reference
  match with standard column names, for TaxaLikely.
* Screens reference accessions for taxonomic mislabeling by independent
  BLAST-based congruence checking before the reference set is used, with an
  optional LLM second look at the accessions that fail.
* Applies reviewer overrides to the screening verdicts, and verifies the
  candidates before any reference is removed.
* `standardize_match_data(registry = )`: given a frozen taxon registry, adds a
  `taxon_id` column and the registry's stamp to the match object, leaving the
  match names exactly as supplied. An unregistered name, or an input that
  already has its own `taxon_id` column, is an error.

## Changes since the first 1.0.0 build (19 November 2026)

* `trim_query_to_amplicon()` counts only primer hits that lie wholly inside
  the sequence. With `max.mismatch > 0`, `Biostrings::matchPattern()` also
  reports partial sites that overhang a sequence end; such a hit could
  previously be taken as the primer site, stopping the trim or masking a
  full site further along. `TaxaLikely::trim_to_amplicon()` now calls the
  same matcher, so references and queries are cut by one rule. Affected:
  queries that begin or end inside a primer site.
* The primer-exclusive `amplicon_range` fix in TaxaTools changes the span
  `trim_query_to_amplicon()` and `evaluate_reference_accessions()` accept
  for `coi-folmer`, `coi-leray`, `cytb-kocher`, `16s-palumbi`, `rbcla`,
  `matk-kim` and `trnl-taberlet` (and the default `max_query_len`, 10 times
  the range's upper bound); see TaxaTools' NEWS.
* New example data and workflow for hybridization-capture contigs:
  `inst/workflows/capture_contigs_workflow.R` and `inst/extdata/capture_*`
  (built from four public GenBank mitogenomes; see
  `inst/extdata/capture_contigs_example_README.md`).

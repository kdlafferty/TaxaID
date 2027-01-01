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

* A confusion-pairs store for expected confusion between two taxa ("items of
  `taxon_a` are expected to score as `taxon_b`": a Batesian or song mimic, a
  cryptic pair, a marker that cannot separate them). New exports
  `as_confusion_pairs()` (validate the schema and fill default columns),
  `read_confusion_pairs()`, `write_confusion_pairs()`,
  `confusion_pairs_from_review()` (adjudicated "systematic confusion" reviews
  to store rows) and `confusion_summary()` (which clades each species'
  references hit in the sequence screen: systematic or one-off).
  `TaxaLikely::add_mimic_candidates()` reads the store.
* `review_flagged_accessions()` gains `data_type` (`"sequence"` default,
  unchanged; `"image"`, `"acoustic"`) as its last argument: for an image or
  sound validation table the prompt judges a flagged item against its
  species' measured confusion profile, with categories `"genuine_mislabel"`,
  `"systematic_confusion"`, `"poor_item_quality"` and `"uncertain"`. The cache
  key carries the data type. `resolve_review_overrides()` keeps the new
  categories. The help of `evaluate_reference_accessions()` states that its
  screen is for sequences.

* Image likelihoods no longer carry iNaturalist's geographic prior by
  default. `score_image_inat()` gains `score_source` (default `"vision"`):
  `score_original` is iNaturalist's image-only `vision_score`, and the image is
  sent without location, so iNaturalist neither weights nor chooses the
  candidates by place. Location (arguments or EXIF) is still returned in the
  output for TaxaExpect. Previously `score_original` was `combined_score`,
  which already includes iNaturalist's geographic prior and its geography-based
  choice of candidates, so joining a TaxaExpect prior counted geography twice.
  `score_source = "combined"` gives the old behaviour; use it only when no
  TaxaExpect prior is joined.
* `read_inaturalist_cv_output()`: `score_type` now defaults to `"vision"`
  (`vision_score`, or `score` in older responses; never `combined_score`), with
  `"combined"` as the alternative. The former values `"score"` and
  `"combined_score"` are still accepted, with a message. The previous default
  read `combined_score`, and the live v1 endpoint returns no `score` field. A
  file with no score of the chosen kind now gives a warning naming it instead
  of silently returning no rows. Save iNaturalist responses without location.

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

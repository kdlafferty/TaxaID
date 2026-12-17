# TaxaFlag 1.0.0

* First public release.
* `review_spatial_context()` maps a synonym's ACCEPTED taxon
  (`TaxaTools::taxaid_gbif_accepted_key()`). A synonym's own key retrieves only the records filed under the synonym (Sardinops caeruleus: 519 of 201,197 occurrence records), so taxa matched through a synonym were under-represented before this change.
* `review_spatial_context()` resolves a typed name against the session GBIF
  taxonomy (GBIF's v2 name match under the Catalogue of Life).
* `check_gbif_tile_range()` and the `review_spatial_context()` map name the
  session GBIF taxonomy (`checklistKey`) in every tile request: GBIF's maps read
  a key against the Backbone otherwise, and a Catalogue of Life key alone
  returns an empty tile. `taxon_key` may be character; the tile cache key
  includes the taxonomy, and each cached verdict records its provenance
  (`TaxaTools::taxaid_key_provenance()`); under the Catalogue of Life a
  verdict from an earlier release is reused with a warning.
* Flags anomalous detections in assignment results: laboratory and field
  contamination, by comparing read proportions against control samples.
* Detects index hopping between samples, failed libraries, and control
  samples that do not behave as controls.
* Provides LLM expert review of habitat fit, geographic plausibility,
  contaminant risk and taxonomic scope, reporting a probability for each and,
  for habitat and scope, the bounds the model gave with it.
* Appends categorical flag columns to consensus data frames, leaving the
  assignment itself unchanged.
* `screen_assignments(resolve = TRUE)` (the default) reads three axes -- the
  sequence match, occurrence and habitat -- and appends `flag_resolution`,
  `flag_resolution_basis` and `flag_consistency_score`. A row whose evidence
  cannot vote independently of the reviewer's own verdicts reads
  `not_assessed`. `resolve = FALSE` returns the screen's columns alone.
* `compute_local_occurrence_distance(registry = )` (off by default): with a
  frozen taxon registry, occurrence records match the called taxa by registry
  identifier, so records filed under a synonym are counted.
* Every `registry =` argument refuses a registry edited after
  `freeze_taxon_registry()`, as `attach_taxon_ids()` does, through the shared
  check `TaxaTools::registry_ids_for_names()` (error class
  `taxon_registry_invalid`).

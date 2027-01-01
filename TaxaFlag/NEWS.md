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

## Changes since 1.0.0-rc1 (30 December 2026)

Expert review of any method's output, for the paper-3 evaluation of expert
review as a stand-alone method and as an add-on (handoff proposal of
15 December 2026). Every addition is off by default: with the new arguments
at their defaults, `review_assignments()` sends rc1's prompt, writes rc1's
cache keys and returns rc1's columns (pinned against rc1's own fixture).

* `review_assignments(action_set = TRUE)` asks for an action per reported
  name -- `keep`, `remove`, `coarsen` (to a named coarser taxon) or `replace`
  (with a named taxon and rank, which may come from the expert's local
  knowledge) -- with a reason and a confidence. New columns `expert_action`,
  `expert_taxon`, `expert_rank`, `expert_replacement_source` (the model's
  claim), `expert_in_evidence` (the code's own check), `expert_confidence`,
  `expert_reason`, `expert_verdict` (the verdict as given: keep, remove,
  coarsen or replace, never lumped into plausible / implausible; Kevin,
  30 Dec 2026), `expert_original_taxon` and `expert_original_rank` (the call
  as reviewed) and reproducibility columns (`expert_model`,
  `expert_model_label`, `expert_temperature`, `expert_prompt_hash`,
  `expert_template_version`, `expert_package_version`, `expert_cache_key`,
  `expert_cached`, `expert_mode`). `evidence =` shows each row its
  observation's top hits (`observation_col`, `evidence_cols`, `top_n`).
* `review_assignments(mode = "list")` reviews each site's whole list of
  reported names in one call, with counts from `count_col`, and returns the
  same action set (plus `expert_list`).
* `review_assignments(method_blind = TRUE)` prompts from the required columns
  only, so no pipeline column can reach the probability review whatever its
  name; the input's columns are returned unchanged.
* `review_assignments(data_details = )` adds a fixed `DATA DETAILS` block
  (marker, amplicon length, platform; call type; view or life stage) to the
  prompt, and to the cache key only when supplied.
* New `expert_assign()`: the expert as the assigner, from each observation's
  top hits and raw scores plus the context, never a posterior, prior or
  flag. It may name a taxon not among the hits (`expert_replacement_source =
  "local_knowledge"`).
* New `review_prompt_template()`: the exact, versioned template per mode and
  data type, with the hash every output row carries, for publication.
* LLM output from these modes is parsed as data and checked field by field;
  an unusable answer is re-asked, never cached, and reported. Caches end
  `_expert_review.rds` and are managed by `taxaflag_clear_cache()`.

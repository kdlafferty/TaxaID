# TaxaWizard (development version)

* The workflow template describes habitat with
  `TaxaHabitat::default_habitat_tree` at the realm level by default
  (`HABITAT_TREE`, `HABITAT_LEVEL = 1`: one level-1 prompt per chunk, as the
  flat default). New knobs: `SITE_NODES` (the site's tree nodes, by default
  `tolower(SITE_HABITAT)`, checked against the tree) and `SITE_MIX`
  (habitat weighting of the prior; `NULL`, the default, leaves it off). The
  habitat lookup, point assignment, calibration and kernel fits take the
  tree, and the checklist and every posterior step label the site with
  `SITE_KEY` (the `TaxaExpect::habitat_site_key()` label the kernel priors
  carry). Setting `HABITAT_TREE <- NULL` gives the flat run of the previous
  template exactly.
* Two new workflow steps, in the template and as graph edges. `taxa_to_pool_keys`
  (before the occurrence fetch): `TaxaFetch::pool_family_keys()` gives GBIF's own
  family key of every candidate genus (kingdom/phylum context, lineage family for a
  homonym retry, up to 3 binomials; placed statuses `ok`, `ok_genus_key`,
  `ok_via_species`, `ok_via_species_genus_changed`), an unplaced genus stops the run
  unless listed in `POOL_UNRESOLVED_ALLOW`, the full unplaced list is kept as
  `pool_family_unresolved`, and `check_pool_family_coverage()` stops on a family gap;
  `taxa_to_occ` then requests placed genera by family key. `tables_to_name_links`
  (after the priors, before the registry and `join_priors()`):
  `TaxaTools::taxaid_name_links()` over the candidates, references, pool and survey
  list, `taxaid_split_prior_mass()` on the priors (rows it cannot pool reported as
  `prior_rows_not_pooled`) and `taxaid_link_names()` on the likelihoods: the
  supported route in 1.0, as `join_priors()` takes no name groups.
  `posterior_consensus()` and `evaluate_likelihoods()` receive the links as
  `name_groups`. New Section-0 constants `POOL_UNRESOLVED_ALLOW`,
  `NAME_REFERENCE_AUTHORITY`, `NAME_DECISIONS`. `GBIF_LIMIT` (50,000, per key, so per
  family under the pool step) no longer truncates silently: a key that returned the limit
  and holds more records raises a `taxaid_gbif_limit_capped` warning naming the keys and
  their GBIF totals (`gbif_capped_keys`; `report_params$capped_keys`). Section 0 points
  production and durable outputs to `TaxaFetch::download_gbif_occurrences()`. The registry step's text names the
  session taxonomy, not the GBIF Backbone.

# TaxaWizard 1.0.0

* First public release.
* Interviews the user about a taxonomic identification task and generates a
  self-contained R script, methods text or Shiny application for it.
* Reads the installed TaxaID packages to build its own context, and validates
  its building-block snippets against that registry, so a renamed function or
  a stale argument is flagged and that step falls back to the documentation
  rather than to a stale call.
* Checks the local setup -- R, packages, keys, network, caches and external
  binaries -- and repairs a script from an error the user pastes back.
* Supports a CLI (readline) and a Shiny chat interface over a stateless LLM
  engine.
* The workflow snippets build one frozen taxon registry per run
  (`USE_TAXON_REGISTRY`, default `TRUE`) through GBIF's name match in the
  session taxonomy (the Catalogue of Life by default; the GBIF Backbone under
  `TaxaTools::taxaid_gbif_taxonomy("backbone")`) once the
  priors are built, registering the finished prior table's names, stamp the
  likelihoods and priors, and pass it to `join_priors()` and
  `posterior_consensus()`, so taxa are matched by identifier and outputs carry
  that taxonomy's accepted names. This applies whatever `backbone_id` the match data
  use: with `USE_TAXON_REGISTRY = TRUE` the template makes GBIF
  lookups and reports accepted names for NCBI-based (`backbone_id = 4`)
  data too. `FALSE` keeps the names as given and matches tables by name.
* The single-site posterior step names the site by the kernel fit's own site
  id (`kernel_priors_fit$params$site_id`) or, without a kernel fit, by the one
  site id in the prior table's `grid_id`, and stops when that table holds
  several (use the multi-site step for several sites).
* The consensus step stops, before computing any consensus, when the session
  holds no `lik_unresolved` (the likelihood step's `$unresolved`). A script
  with its own likelihood step sets
  `lik_unresolved <- <its evaluate_likelihoods() result>$unresolved`.
* Each template step's output is the object its snippet produces, so the
  review step reads the final consensus: the one with `add_slash_taxon()`'s
  columns and the no-call rows.
* The template and snippets no longer offer the second pass
  (`TaxaAssign::update_prior_from_consensus()`, removed in TaxaAssign 1.0.0).
  It raised a species' prior from TaxaID's own calls, which are not
  independent evidence. The final consensus is the first consensus plus
  `add_slash_taxon()`.
* Every observation gets a consensus row. One whose matches all name a
  reference only above the rank system (only "Eukaryota", say), which
  `TaxaLikely::evaluate_likelihoods()` returns in `$unresolved`, gets a no-call
  row with `consensus_reason = "no_usable_likelihood"` and
  `coarsest_reference_lineage`, the lineage its matched references share.
* The likelihood step evaluates likelihoods, and keeps top hypotheses, on the
  ranks the model was fitted on (`model_params$Rank_System`), not on every
  rank column the match table carries. A reference identified only above
  those ranks (only "Eukaryota", say) then returns its observation in
  `$unresolved`, which gets the no-call row. A model that records no rank
  system falls back to the match table's columns.
* The workflow template clears, before its first step, every object a step
  looks up with `exists()` (the run's taxon registry, the kernel fit, the
  likelihood step's unresolved set), so a second run in one R session uses
  only what that run built. The prior step passes no registry: the registry
  is built after it.

## Changes since the first 1.0.0 build (19 November 2026)

* New workflow-graph step for hybridization-capture (bait-set) data: a
  `capture_contigs` node and a `contigs_to_seq` edge (snippet
  `inst/graph/snippets/contigs_to_seq.R`) that cut each assembled contig to
  the amplicon region with `TaxaLikely::match_reference_region()`. Contigs
  that do not cover the region are counted and kept apart, not scored.
* The workflow template and the `taxa_to_refs` snippet build the reference
  fetch list with `TaxaLikely::reference_fetch_scope()`, set by four new
  knobs: `FETCH_SCOPE` (`"hits"`, the default, fetches the families the
  matches hit, as before; `"pool"` adds the family of every species in a
  prior table), `FETCH_SCOPE_PRIORS`, `FETCH_SCOPE_TAXONOMY` and
  `FETCH_SCOPE_IN_STRATUM`. With the defaults the generated script fetches
  the same families as before.
* New workflow-graph step `consensus_to_target_report` (output node
  `target_report`, snippet `inst/graph/snippets/consensus_to_target_report.R`)
  that reports a target-taxon list, such as a bait design, through
  `TaxaAssign::summarize_target_detections()`.
* The Great Lakes fast-workflow fixtures (`greatlakes_fast_match_obj.rds`,
  `greatlakes_fast_lik_model_calibrated.rds`) and their smoke test
  `run_greatlakes_fast_smoketest.R` are removed from
  `inst/fast_workflows/`; `run_fast_smoketest.R` and the Mugu and Point
  Conception 18S smoke tests remain.

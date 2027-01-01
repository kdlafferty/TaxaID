# TaxaAssign 1.0.0

* First public release.
* Estimates the posterior probability that an observation was produced by a
  given taxon, combining likelihoods from TaxaLikely with priors from
  TaxaExpect by Monte Carlo simulation.
* Assigns consensus taxonomy at the rank the evidence supports, up to kingdom
  where the lineage columns carry it, and reports the candidate set behind
  each call.
* Combines priors across sites for multi-site studies.
* Supports updating assignments after new reference data without a full
  rerun: a documented sequence of existing calls, not a single function. The
  taxonomic-assignment vignette gives the steps, including when the likelihood
  model must be retrained, and `posterior_consensus(reference_snapshot = )`
  labels each row with the reference state it was computed against.
* `add_unreferenced_prior_mass()` counts a local unreferenced species toward
  a placeholder hypothesis only at the finest rank where its lineage has a
  referenced taxon for the marker (`withhold = "finest"`, the default);
  `withhold = "genus"` applies that test at genus only.
* `add_unreferenced_prior_mass()` is optional and off by default in 1.0: no
  TaxaID template, wizard snippet or other package function calls it. A
  workflow that wants the placeholder hypothesis calls it explicitly on
  `join_priors()` output, before `compute_posterior()`.
* `join_priors(taxonomy_cache_dir = )` passes a name cache to the taxonomy
  fallback's lookups, so a rerun with a filled cache makes no name requests.
* `join_priors(group_dark_diversity = FALSE)`, the new last argument: group
  dark-diversity pricing is off by default in 1.0. Every unmodelled candidate
  gets the flat global-floor prior, even when `singleton_taxonomy` is
  supplied (its three diagnostic columns are then `NA`). On held-out Mugu
  12S hidden-reference sets (hidden n1 and sisters-withheld s99.5; log
  score), group pricing scored below the flat floor, CIs wholly below zero,
  so the flat floor is the released rule for every dataset. `group_dark_diversity = TRUE` turns
  group pricing on; it now works when the priors table carries its own rank
  columns (previously a merge renamed them and every candidate silently kept
  the flat floor) and warns when candidates and singleton rows share no rank.
* `join_priors()`: a column carried by both `likelihoods` and
  `taxaexpect_priors` (other than the join keys), such as the lineage columns
  of a rank-bearing priors table, keeps the likelihoods' value, with its
  `NA`s filled from the prior, and a message names the shared columns.
  Before, the join renamed both copies (`genus.x` / `genus.y`), so likelihoods
  carrying their lineage with rank-bearing priors and no `taxonomy_lookup`
  stopped with "needs lineage columns". Likelihoods carrying a column read
  as the prior (`alpha`, `beta`, `model_tier`, `prior_branch`,
  `undetected_type`, `observed_in_habitat`) are refused, naming it.
* Provides a score-based consensus for comparison, and generates a report of
  the assignment run.
* `update_prior_from_consensus()`, the second pass of development versions,
  is removed. It raised a species' prior from TaxaAssign's own calls,
  including calls on other sequences of the same marker, and those calls are
  not independent evidence. Only verified, independent records should raise a
  prior. To use such records, add them to the occurrence table with
  `TaxaFetch::stack_occurrences()`, run `TaxaFetch::dedupe_occurrences()`, and
  re-estimate the priors. Linking markers within one water sample is planned
  as a separate, optional step.
* With a frozen taxon registry, `join_priors()`, `add_unreferenced_prior_mass()`
  and `posterior_consensus()` (`registry =`, off by default) match taxa by
  registry identifier instead of by name: a call under a synonym finds the
  prior filed under the accepted name, one taxon under two names is one
  hypothesis, lineage comes from the registry's tree (no backbone lookup), and
  output names are the registry's accepted names, with each row's own name kept
  in `taxon_name_verbatim`. `posterior_consensus()` keys `group_priors` and
  `species_reference` by registry identifier as well, and refuses a name in
  either that the registry does not hold.
* Every `registry =` argument refuses a registry edited after
  `freeze_taxon_registry()`, as `attach_taxon_ids()` does, through the shared
  check `TaxaTools::registry_ids_for_names()` (error class
  `taxon_registry_invalid`).
* A ring row with `ring_member_clades` set gets, in
  `add_unreferenced_prior_mass()`, the prior mass of the union of its member
  clades at the ring's own rank, not of everything under the rank it is named
  at; with `registry =`, a member clade with no single registry id, or with an
  id at another rank, is withheld and listed in
  `attr(, "ring_member_clades_withheld")`. In `join_priors(registry =)` such a
  ring is keyed at the registry's lowest common ancestor of the observation's
  candidates in its member clades, which can be finer or coarser than the
  likelihood table's label, and its `ring_lca_status` becomes
  `"lca_registry"`; it is listed in `attr(, "ring_rows_rekeyed")` with outcome
  `"lca_registry"` (or `"lca_registry_none"` where no ancestor is shared). Both
  apply to a ring that kept its anchor's label (`"anchor_fallback"`) as well.
  A candidate the registry could not place (a run-local id with no ancestor at
  the ring's rank or above, or no id at all) is missing data in that search,
  not a lineage of its own, and its member clade is never dropped, so the
  ring is never named finer than its members; a member clade whose candidates are all unplaced is represented by
  the registry's own taxon of that name (one id, at the ring's own rank), and
  one with neither is not guessed. `attr(, "ring_rows_rekeyed")` lists
  `n_unplaced_candidates` and `member_clades_from_registry` for each such ring.
* `add_unreferenced_prior_mass()` always attaches
  `attr(, "ring_member_clades_withheld")`; without a registry it is an empty
  table, except that a tied-anchor ring whose own rank is not a column of
  `taxonomy` keeps the floor prior, with a message, and its member clades are
  listed there with reason `"scope_rank_not_in_taxonomy"`.
* Without a registry (`registry = NULL`), `join_priors()` matches likelihoods
  and priors by name, so both must use one naming: a call under a name the
  priors file under another (an NCBI name against the GBIF accepted name, say)
  takes the global floor, and only `join_priors()`'s message reports it. With
  `registry =` such names meet by identifier.
* Ring hypotheses are typed by any rank of the caller's rank system
  (`unreferenced_infraorder`, `unreferenced_subclass`, ...): `join_priors()`
  keeps them, and a ring's own rank is the rank above its type in that rank
  system.
* `join_priors()` stops with a message when the likelihoods have no lineage
  columns (`family`, and `genus` without a registry) and `taxonomy_lookup`
  does not supply them; fill them with `TaxaTools::fill_higher_ranks()`, or
  from the registry with `TaxaTools::parent_at()`.
* `add_unreferenced_prior_mass(rank_system = )` (`NULL` by default: the
  standard ranks) reads the run's rank system: a ring at an intermediate rank
  (an `unreferenced_family` ring at infraorder, an `unreferenced_order` ring at
  subclass) gets its scope and the unreferenced mass of its local relatives.
  A ring row whose type the ranks in use cannot place keeps the floor prior,
  and a message counts such rows.
* `posterior_consensus()` documents the `consensus_reason`
  `"no_usable_likelihood"`, which the workflow template writes on its no-call
  row for an observation with no usable likelihood.
* `posterior_consensus()`'s `consensus_scope_n_named` is `NA` when the call
  lands on a tied-anchor ring row, whose `unreferenced_scope` is its member
  clades; it counts only the named rows in the call's own scope, never a ring
  row.

## Changes since the first 1.0.0 build (19 November 2026)

* `posterior_consensus()` gains `name_groups` as its last argument (default
  `NULL`, output unchanged). Given `TaxaTools::taxaid_name_links()` groups,
  `consensus_scope_n_named` counts the named rows of one name group in one
  scope once, so two names of one taxon are one candidate. It is recorded in
  `attr(, "consensus_settings")` only when given.
* When the posterior table carries `rings_mode` (written by
  `TaxaLikely::unreferenced_candidates()`), `posterior_consensus()` copies it
  and adds `fallback_ring_call`: `TRUE` when the mode is `"all_ranks"` (rings
  at every rank) and the call landed on a ring at order or coarser, which the
  prior decided. A message counts them and `attr(, "rings_fallback")` holds
  the counts. `generate_report()` adds one Methods sentence naming the ring
  mode. Without the column, output and report are unchanged.
* New `summarize_target_detections()`: one answer per listed target taxon
  (for example a bait design) per group and replicate set, read from the
  consensus -- detected in k of n replicates, supported only at a coarser
  rank, evaluated with nothing found, or not evaluable with the reason -- with
  off-target calls as rows. A species call on a named unreferenced row counts
  as a detection, labelled `support_kind = "elimination"`. Reporting only: the
  target list never enters a likelihood, prior, posterior or call.
* `posterior_consensus()` gains `bar_restored_species` (default `FALSE`, no
  change). With `TRUE`, a candidate added by
  `TaxaLikely::restore_suppressed_candidates()` can inform the back-off to
  genus but is never the called species, including a dropped-hit replacement
  scored by the query's own alignment, which can otherwise win on that
  alignment. Restored rows are found by the `is_restored` column, which
  `join_priors()` and `add_unreferenced_prior_mass()` set to `FALSE` on the
  rows they create. New column `restored_call_barred`.
* `generate_report()`: the methods sentence for `rings_mode = "all_ranks"` says rings were built at every rank, one per
  clade, and how many calls the prior decided at order or coarser; it no longer says the classifier's label set was
  unavailable, because `TaxaLikely::unreferenced_candidates(rings = "auto")` now chooses `"all_ranks"` when the label set
  IS supplied (and `"anchor"` when it is not).

## Changes since 1.0.0-rc1 (30 December 2026)

* New `posterior_reliability()`: given which calls were right, the share
  correct in each posterior band beside the band's mean posterior, with a
  (cluster) bootstrap interval and the gap between them. Correctness is
  supplied by the caller, so it works for any method and data type. It
  changes no other function's output.

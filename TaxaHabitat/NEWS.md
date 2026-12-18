# TaxaHabitat (development version)

## Habitat trees

Habitat can now be described by a tree of nodes (realm, then zone, then
substrate) instead of a flat list of categories. Every new argument comes
last and defaults to `NULL`; without a tree every function behaves exactly as
in 1.0.0.

* New `habitat_tree()` and `as_habitat_tree()` (converts a flat scheme), with
  helpers `tree_tips()`, `tree_ancestors()` and `habitat_matches()`. Node ids
  are hierarchical (`"marine"` -> `"marine.shallow"` ->
  `"marine.shallow.hard"`), so a point's deepest node names its whole path,
  and `habitat_matches(path, nodes)` is TRUE when a point lies at or under one
  of `nodes` (it also reads `" > "` paths). A coarser node, `"Uncertain"` and
  `NA` do not match.
* New `default_habitat_tree`: four realms at level 1 (marine, estuarine,
  freshwater, terrestrial; estuarine nodes carry realm marine), marine and
  estuarine zones and substrates, lotic and lentic freshwater, and the eight
  IUCN level-1 terrestrial habitats (22 tips). Only `marine.deep` carries a
  geography rule (`"zone:marine_deep"`), and `estuarine` is admissible only
  in the coastal band.
* New `habitat_point_zones()`: the per-point geography that
  `flag_habitat_inconsistencies()` used internally (land, coastal band,
  distance to coast, GEBCO elevation, `physical_zone`), computed once per
  unique coordinate. The flagger now calls it, takes a precomputed table as
  `zones`, and returns `physical_zone` and `in_coastal_buffer`.
* `habitat_point_zones()` and `flag_habitat_inconsistencies()` take
  `bathy` (a one-layer longitude/latitude `terra` raster, or the path of a
  raster file such as a GEBCO or ETOPO GeoTIFF, used instead of the NOAA
  download) and `bathy_cache_dir` (a directory where a download is kept and
  reused; a cached raster covering the points' box serves later calls). The
  flagger refuses either together with `zones`.
* A sea point without a depth (a failed download, no raster value there, or
  outside the given raster) now has `physical_zone` `"marine_depth_unknown"`,
  not `"marine_shallow"`, and `habitat_point_zones()` reports the count as
  attribute `n_depth_unknown`. Without a tree no flag changes: no flag rule
  reads the depth zone. With a tree, `"zone:marine_deep"` does not match such
  a point, and the depth check skips it and counts it.
* `build_habitat_prompt()` takes `habitat_tree`, `parent` and `r_min`. With a
  tree and no `parent` it builds the level-1 prompt; with `parent` it builds a
  conditional prompt ("Given that" the species occurs in the parent) over the
  parent's children only, with no `Other_weight`. The flat prompt is
  unchanged. `parse_hierarchical_habitat_response()` takes `parent_rating`
  and turns conditional answers into absolute weights.
* With a tree, `build_habitat_lookup()` handles taxa the model leaves out.
  A returned name that is a variant of exactly one requested taxon (case,
  spacing, an author or year) is recovered
  (`parse_hierarchical_habitat_response(match_variants = TRUE)`, default
  `FALSE`); other unrequested names are named in the warning. A taxon still
  missing is asked once more on its own, through the same `llm_fn`. If it is
  still missing from a valid answer, it is cached as `"no_answer"` with the
  model and the date (a failed or unreadable re-ask caches nothing, so the
  taxon is asked again next run)
  (the same model is not asked again; another model is), its ratings stay `NA`
  as before, and `rated_at` records `"no_answer:<level1 or parent>"`. A
  level-1 answer that matches no requested taxon no longer stops the lookup.
  The flat path is unchanged.
* `build_habitat_lookup(habitat_tree =)` rates level by level: every taxon is
  asked the level-1 prompt, then, for each internal node, the taxa rated at
  least `r_min` (0.10) there are asked the conditional prompt over its
  children. A taxon below `r_min` gets an equal split of the parent's
  rating. The result has one column per node and `rated_at` (`"model"`,
  `"other_only"` or the `"uniform:<node>"` entries). The cache key carries
  `"v3"` and the parent, so a flat cache in the same directory is never read
  as a tree cache, and a changed parent rating rescales a cached answer
  without a new call.
* `assign_habitat_biological()` and `consensus_habitat()` take `habitat_tree`
  and `zones`. With a tree each point gets the DEEPEST node its assemblage
  resolves, with one `threshold` at every level: the realm first, restricted
  to the realms the point's zone admits (an inadmissible realm keeps its share
  in the denominator, so a minority never labels a point); then a child taken
  by geography where its rule names the point's zone, else the child whose
  conditional share reaches `threshold`, else the point stops at the parent.
  Below `threshold` at level 1 the point is `"Uncertain"`. New columns:
  `habitat_path`, `habitat_level`, `habitat_source` (`"geography"`,
  `"consensus"`, `"single_species"` or `"single_species+geography"`),
  `habitat_conflict` and `n_species_at_point`.
* `flag_habitat_inconsistencies(habitat_tree =)` takes each point's realm from
  the tree (no name matching). Two conservative checks are added: a depth
  check that only ever flags `"questionable"` (a deep-water node at a coastal
  or shelf point, or an intertidal or estuarine node at a deep point), and a
  report of freshwater points in ocean zones in the verification message,
  flagged `"likely"`.
* `resolve_habitat_by_geography(habitat_tree =)` returns its input unchanged,
  with a message: with a tree, `assign_habitat_biological()` already applies
  geography.
* `habitat_site_weights()` takes `site_mix`, a data frame of tree nodes and
  shares summing to 1: the site score is the share-weighted sum of the
  taxon's absolute node ratings, and `site_habitat` may name several nodes.
  An internal node with share 1 gives exactly the old sum over its tips.
  `apply_habitat_overrides()` on a tree lookup overrides tips only and
  re-derives every ancestor as the sum of its tips.

## Bug fixes

* `flag_habitat_inconsistencies()` joins its flags back to the records by
  longitude, latitude and habitat. A location carrying two habitat labels
  used to multiply rows and could give a record the other label's flag.

## Other changes

* New `habitat_site_weights()`: per-record weights for a site prior, a taxon's
  summed score over the site's habitat parts, floored at
  `min(0.05, smallest positive score)`, with the median used for a taxon the
  lookup does not score. With `local_radius_km` and `site_coords`, a record
  within that radius of any site location keeps weight 1 (coordinate
  uncertainty at most the radius, or missing).
* New `apply_habitat_overrides()`: applies analyst overrides to a habitat
  lookup after the LLM. Listed parts take the override weights, the taxon's
  other parts are rescaled to fill the remainder, compound labels are
  re-derived, and every change is logged on the result.

# TaxaHabitat 1.0.0

* First public release.
* Assigns habitat classifications to occurrence records against a scheme the
  caller supplies, using LLM prompts, with an on-disk cache keyed to the
  question asked rather than to the name alone.
* Performs spatial quality control against a coastline layer and GEBCO
  bathymetry, and fills habitats the consensus left unresolved from point
  geography.
* Flags records whose coordinates fall on museums, universities and other
  institutions, and supports interactive review of flagged points.
* Produces habitat-annotated, spatially screened records for TaxaExpect.

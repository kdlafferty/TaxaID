# TaxaTools 1.0.0

* First public release.
* The session taxonomy now defaults to the Catalogue of Life Extended Release
  (`taxaid_gbif_taxonomy()`; set `options(TaxaID.gbif_taxonomy =
  taxaid_gbif_taxonomy("backbone"))` to reproduce GBIF Backbone keys). The
  name-source defaults follow it: `verify_taxon_names()`,
  `fill_higher_ranks()` and `escalate_taxonomic_rank()`
  (`fallback_backbone_id`), `assign_sampling_group()` and
  `common_to_scientific()` (`backbone_id`) and `build_taxon_registry()`
  (`key_backbone_id`) use 1 (COL) under COL and 11 (GBIF) under the Backbone.
  `scientific_to_common(backbone_id = 11)` still selects GBIF's vernacular
  names, which read the session checklist.
* `default_sampling_scheme()`: the COL classes Myxozoa and Branchiura (fish
  lice) are `"parasites"`; 17 unicellular Ochrophyta classes (Chrysophyceae,
  Dictyochophyceae, Raphidophyceae, ...) are `"phytoplankton"`, and
  Xanthophyceae and Schizocladiophyceae are `"macroalgae"`. These Ochrophyta
  classes previously had no group under either taxonomy.
* New export `taxaid_col_classification()`: a Catalogue of Life id's own name
  and rank and its kingdom..genus, read from ChecklistBank in the release GBIF
  serves.
* `default_sampling_scheme()`'s "fishes" group includes every Catalogue of
  Life fish class (Teleostei, Chondrostei, Holostei, Cladistii, ...): under COL
  ray-finned fishes carry a class, which the GBIF Backbone does not give them.
* `build_taxon_registry(pool_keys = )` accepts the occurrence pool's keys under
  the Catalogue of Life too (`key_backbone_id = 1` in a COL session); the keys
  are checked for that taxonomy's shape.
* `build_taxon_registry()` records where its names were matched
  (`meta$name_source`) and which GBIF taxonomy, and Catalogue of Life release,
  its ids are keys of (`meta$key_provenance`). The functions that read a
  registry refuse one built under another taxonomy than the session's (class
  `taxaid_gbif_key_wrong_taxonomy`), with a message to rebuild it. A registry
  built before this release is read by its key authority (11, the GBIF
  Backbone, the default of earlier builds), so under the Catalogue of Life it
  must be rebuilt.
  `build_taxon_registry()` itself stops, before any request, when
  `key_backbone_id` (11 or 1) names another taxonomy than the session's.
* New export `taxaid_gbif_accepted_key()`: the GBIF key to use for a matched
  name, the accepted key for a synonym (`SYNONYM`, any `*_SYNONYM`,
  `MISAPPLIED`, or a missing status with a different accepted key) and the
  own key otherwise. A synonym with no accepted key, or an unknown status,
  keeps its own key with a classed warning. A synonym's own key retrieves only the records filed under the synonym (Sardinops caeruleus: 519 of 201,197 occurrence records), so taxa matched through a synonym were under-represented before this change.
  `scientific_to_common()` reads a synonym's vernacular names from its accepted
  taxon.
* GBIF taxon keys carry their provenance across files. New exports
  `taxaid_key_provenance()`, `taxaid_check_key_provenance()`,
  `taxaid_save_keys()` and `taxaid_read_keys()`: every TaxaID writer of keys
  records the taxonomy (and, under the Catalogue of Life, the release GBIF
  serves), and every reader checks it. Keys from another taxonomy stop (class
  `taxaid_gbif_key_wrong_taxonomy`); keys from another Catalogue of Life
  release warn (class `taxaid_gbif_key_release_changed`). Stored GBIF answers
  a rerun must reuse (name matches, downloads, verdicts, map tiles) are
  "snapshots": another taxonomy is a miss, but another Catalogue of Life
  release warns once per session and the stored copy is used, so a rerun after
  GBIF's monthly COL update reuses its downloads. Other caches miss on either.
  When the release cannot be looked up (offline), keys and snapshots are used
  with a warning (class `taxaid_col_release_unverified`). A file with no record (written before this release, e.g. by
  `saveRDS(valid_keys)`) is read as GBIF Backbone keys, so under the Catalogue
  of Life it stops: a four-digit Backbone family key looks like a Catalogue of
  Life id, and only the record tells them apart. Keys typed by hand are checked
  for shape only; under the Catalogue of Life they are the user's own
  assertion. `census_genus_species()` output carries `attr(, "key_provenance")`.
* Under the Catalogue of Life taxonomy (`options(TaxaID.gbif_taxonomy =
  taxaid_gbif_taxonomy("col"))`), child taxa (`census_genus_species()`) and
  common names (`scientific_to_common()`) are read from ChecklistBank, from the
  COL release GBIF currently serves (resolved from the DOI on GBIF's COL
  record); rgbif's name functions answer only for the GBIF Backbone. New
  exports `taxaid_col_search()` and `taxaid_col_release()`. Under the Backbone
  (`taxaid_gbif_taxonomy("backbone")`) nothing changes.
* Under the Catalogue of Life, `census_genus_species()` reads all species below a
  taxon with one paged ChecklistBank search (synonyms are never counted;
  "provisionally accepted" is reported as DOUBTFUL), and falls back to walking
  the taxonomic tree, through intermediate ranks, when the search fails or
  returns fewer rows than it reports. `attr(, "col_census_path")` records which
  path produced each genus.
* `census_genus_species()` keeps GBIF keys as character (it no longer coerces
  them to numbers) and refuses a key that is not a GBIF Backbone key.
* `taxaid_gbif_taxonomy()` is the one source of the GBIF checklist keys TaxaID
  uses (the Catalogue of Life Extended Release by default; option
  `TaxaID.gbif_taxonomy`). TaxaFetch
  and TaxaExpect read the key from it instead of keeping their own copies.
* Cleans, verifies and standardizes taxonomic names, including spell-checking
  and correcting species names, and building standardized labels at any rank.
* Translates names between taxonomic backbones (GBIF, NCBI, WoRMS) and
  retrieves classification hierarchies through their APIs.
* Provides the LLM provider functions the rest of the ecosystem calls
  (Anthropic, OpenAI, Azure OpenAI, Gemini and Ollama), with chunking, a model
  registry with capability tiers, and token accounting.
* Drafts methods and results text, and assembles run reports, for the other
  packages to extend.
* A taxon registry, so that tables are joined on a taxon identifier rather
  than on a name: `build_taxon_registry()` resolves every name a run uses once,
  under one key authority (by default the session taxonomy's: the Catalogue of
  Life, or the GBIF Backbone under `taxaid_gbif_taxonomy("backbone")`), and records how each
  name got its identifier; `freeze_taxon_registry()`, `attach_taxon_ids()`,
  `join_by_taxon()`, `taxon_in()` and `parent_at()` stamp tables with those
  identifiers and join and test membership on them; `check_taxon_registry()`
  is the guard, listing every identifier reached by two or more names with the
  relationship its backend declared, and reporting an undeclared merge, a
  name with two or more pool keys, the same taxon twice in one observation, or
  a table lineage that contradicts the registry.
* `registry_ids_for_names()` is the one check every `registry =` argument in
  the ecosystem runs before reading a registry: it must be a frozen
  `taxon_registry` whose content still matches its digest (the check
  `attach_taxon_ids()` makes), and each table passed must carry its stamp. A
  failure is an error of class `taxon_registry_invalid`. It also resolves names
  to the registry's ids under one of three stated rules (the name table only;
  the name table, then accepted names, narrowed by rank; or one id across
  both), returning `NA` for a name with no single id and listing those names.
* `build_taxon_registry(tiebreak = )` decides between two or more GBIF
  candidate identifiers for one name: the lookup's own answer (the key
  backbone's match) when it is one of the candidates, then the lineage of each
  listed authority (e.g. NCBI, then WoRMS). This covers a conflict between the
  pool's key and the lookup's as well as a name the pool holds under several
  keys: with `gbif_first`, the key backbone decides (the maintainer's rule), and
  every pool key it overrules is listed by `check_taxon_registry()`. Off by
  default; candidates with identical lineages are never decided.
  `gbif_first` names the key authority's own match, whatever `key_backbone_id` is.
* `build_taxon_registry()` treats the rank a table asked a name at as a hint:
  one name in one lineage is one taxon. Above genus the key backbone's own
  classification decides between candidates; at genus and species the name's
  lineage breaks a tie; an undecided name is `lineage_unresolved`
  (error-class), never a guess. A placeholder "<Taxon> gen." is a run-local
  genus under <Taxon>, and a reference label "<binomial>_cluster<n>" answered as
  that binomial is a declared merge (`cluster_label`).
* Every registry node of the key authority has a rank. A name whose accepted
  usage is below species (a synonym of a subspecies, variety or form) takes
  the species its own classification ends at, and the lookup's own id is
  listed. A pool key no lookup described is a species under the one genus its
  genus word names, or under none (a warning) when that word names two or more
  genera or none; a `genus_key` column in `pool_keys` checks that placement
  (`pool_key_parent_mismatch`, error-class). `check_taxon_registry()` lists one
  accepted name at one rank under two or more ids in one kingdom
  (`accepted_name_multiple_ids`, a warning). With
  `tiebreak$merge_species_duplicates = TRUE`, such a name at species rank whose
  ids the run's names both use is merged, as a declared merge, onto the id the
  pool-key tie-break chose or, where it chose none, the id the key authority's
  own lookup gives the bare name, when that is one of the ids; otherwise the
  ids stay apart and the reason is listed. Genus and higher ranks are never
  merged.
* A genus answered only by a fuzzy or variant match is taken by the registry
  only where the names under it agree with it at kingdom and phylum, since a
  misspelt genus can match a genus in another kingdom.
* A binomial that GBIF answers as an orthographic variant of its genus, with
  the epithet unchanged, takes GBIF's species under the same kingdom-and-phylum
  check; elsewhere it stays unresolved and is listed.
* `verify_taxon_names(return_ids = TRUE)` adds the record identifiers the
  Global Names Verifier returns (`record_id`, `current_record_id`,
  `classification_ids`, `data_source_id`, `entry_date`, `match_type`).
* `check_taxon_registry(export = TRUE)` holds output tables to the export
  rules: no taxon under two display names and no display name on two taxa,
  both error-class.
* `pool_keys` are GBIF keys of the session taxonomy: under the GBIF Backbone
  `build_taxon_registry()` accepts them only with `key_backbone_id = 11`, under
  the Catalogue of Life only with `key_backbone_id = 1`, and stops otherwise.
* `attach_taxon_ids()` refuses a table whose `taxon_id` column it did not
  stamp; a table that carries another source's ids there (OBIS AphiaIDs, say)
  must rename that column before stamping.
* The registry tree holds the ranks on the key authority's own classification
  paths: under the GBIF Backbone its seven major ranks (kingdom to
  species); under an authority whose paths carry intermediate ranks (WoRMS, for
  example) those too. A rank the authority's path does not carry gives `NA`
  from `parent_at()`; such ranks come only from the caller's own lineage
  columns, which pass through unchanged.
* `check_taxon_registry()` reports a node whose parent is not a node of the
  tree (`parent_not_in_tree`, error-class). A run-local node for a name
  answered at a rank its own classification path does not carry sits under
  that path's last node.
* A name asked above genus that the lookup answers only at genus or below is
  taken only with lineage `context`: without it the name is run-local, status
  `rank_mismatch_no_context`, listed by `check_taxon_registry()`, since a
  one-word name can match a genus homonym in another kingdom. Supply `context`
  for names above genus.
* `scientific_to_common(backbone_id = 11)` looks up GBIF common names on a GBIF
  Backbone key (`checklistKey`), under any rgbif version, including rgbif
  3.9.0 and later, whose default checklist is the Catalogue of Life Extended
  Release. A key that is not a Backbone integer, or an rgbif older than 3.8.4,
  stops the call rather than being reported per taxon as no common name and
  passed to the LLM.
## Changes since the first 1.0.0 build (19 November 2026)

* Name links: six new exports for one taxon that carries different names in
  the reference library, the occurrence pool and survey lists.
  `taxaid_name_links()` groups names from the Catalogue of Life release GBIF
  serves (synonym to accepted), the reference authority (`reference_authority`:
  NCBI, iNaturalist, eBird/Clements, or a user `crosswalk`), specialist
  checklists asked only when the Catalogue of Life's answer is weak
  (`taxaid_specialist_sources()`: WoRMS, ChecklistBank datasets for fungi and
  birds), and a `decisions` table. Misapplied, pro parte, homonym and fuzzy
  answers are not followed; a cross-family link is not followed either (a
  warning of class `taxaid_cross_family_link` and a `conflicts` row, unless a
  lump decision links the pair); a group larger than `max_group`, a conflict
  chain or a violated `separate` decision stops the run. Every link records its
  source and version and every cached answer its retrieval date (no expiry);
  offline runs say which sources were missing. `taxaid_name_label()` and
  `taxaid_link_names()` route a join through the groups;
  `taxaid_split_prior_mass()` pools a group's prior mass per cell and splits
  it among the group's candidates (`split = "even"` by default, or
  `"own_records"` in the decision row); rows with no name, no cell or no valid share pass through
  unpooled. `taxaid_split_detector()` reports possible splits that no link
  source records (report only). `taxatools_clear_cache()` lists the
  name-link cache. The groups reach TaxaLikely and TaxaAssign through a new
  last argument `name_groups` (default `NULL`, output unchanged).
* `barcode_primer_defaults`: `amplicon_range` is now the insert between the
  primers, primers excluded, for every entry, as `trim_to_amplicon()`,
  `TaxaMatch::trim_query_to_amplicon()` and
  `TaxaMatch::evaluate_reference_accessions()` assume: they add both primers'
  lengths to it to get the primer-to-primer span they accept. Seven entries
  were stored primer-inclusive, so the primers were counted twice and the
  accepted span was too long by the pair's combined primer length (39-52 bp).
  Each is now its old window less that length: `coi-folmer` 649-659,
  `coi-leray` 298-318, `cytb-kocher` 289-319, `16s-palumbi` 458-548,
  `rbcla` 514-604, `matk-kim` 768-848, `trnl-taberlet` 10-143. Under the old
  values every product of the published length was rejected for
  `coi-folmer`, `coi-leray` and `cytb-kocher`, and the shorter part of the
  published range for the other four. Affected: trimming with one of these
  seven primer sets without explicit length bounds; a reference set rebuilt
  from the same records now keeps records the old window dropped.
  `mifish-u`, `mifish-e`, `18s-v9` and the `wilder-*` entries were already
  primer-exclusive and are unchanged.
* `barcode_primer_defaults[["coi-leray"]]` uses the reverse primer published
  with mlCOIintF by Leray et al. (2013), jgHCO2198 (Geller et al. 2013),
  stored as `TANACYTCNGGRTGNCCRAARAAYCA` with each inosine as `N`. Meyer's
  `dgHCO2198`, which binds the same site, missed the reverse site on public
  COI records that jgHCO2198 finds.
* `taxaid_name_links()` cross-family guard: the two families of an edge are read
  from ONE classification (the Catalogue of Life's when it places both names,
  else the edge source's own placement of each). Before, a COL family on one
  side could be compared with the source's family on the other, and
  classifications that name families differently (NCBI Gobiidae vs COL
  Oxudercidae; Cystoseiraceae vs Sargassaceae) made a same-family synonym pair
  look cross-family, so it was kept as two candidates with a warning. A
  cross-family edge whose names are linked anyway through another followed
  edge is listed in `conflicts` ("linked through another edge") and is no
  longer warned about as "kept SEPARATE". Inputs: the lookups already made; no
  extra lookups or cost.
* `taxaid_split_prior_mass()`: a pooled or created row no longer inherits
  another row's provenance. Where present, `theta_mean` is the row's new share
  and `theta_sd` the Beta sd of its new `alpha`/`beta`; `effective_records` and
  `records_col` are the group's counts in that cell, apportioned with the same
  weights as the mass (conserved per cell x group). Before, a candidate created
  for a decided lump copied the other candidate's `theta_mean` and
  `effective_records`, so it could pass `posterior_consensus(min_effective_records
  =)` on records that were not its own. Rows passed through unchanged are
  untouched; a prior without these columns gains none. No extra cost.
* `taxaid_split_prior_mass()`: in a cell x group left unpooled because it holds
  an invalid row (`NA`, negative or both-0 `alpha`/`beta`, `NA` name or cell),
  each valid row now takes its candidate label, as in every pooled cell, so a
  join at the candidate label finds the taxon in every cell. Invalid rows keep
  their verbatim names; a valid row whose label would put two rows of one cell
  under one name keeps its verbatim name too (documented; `<name>_verbatim`
  always holds the original). Before, every row of such a cell kept its
  verbatim name. No extra cost.
* `taxaid_name_links()`, two new guards. (1) A placeholder name that is not a real Latin name (e.g. NCBI's
  "Actiniidae gen. n. sp. c EB-2024", "Aus sp. 2", cf., aff., nr., voucher codes or digits in the epithet, uncultured or
  environmental names; `is_plausible_binomial()` plus a Latin-epithet check) never makes a link edge (the edge is
  reported as not followed, reason "placeholder name: ...") and is never a group label. (2) An edge whose two names sit
  in different phyla or kingdoms (COL's "Agarum fimbriatum" is a red alga; the kelp's sources file it in Ochrophyta) is
  not followed: it is listed in `conflicts` as `kind = "cross_phylum"` and warned about (class
  `taxaid_cross_phylum_link`); a "lump" decision links it. Every source's placement of each name is compared, but only
  phylum or kingdom names that both sources use somewhere in the run, so classifications that name a group differently
  (NCBI Bacillariophyta vs COL Ochrophyta; Metazoa vs Animalia) are never compared. Inputs: the lineages the lookups
  already return; without lineages nothing is compared. No extra lookups.

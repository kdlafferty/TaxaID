# TaxaFetch 1.0.0

* First public release.
* `get_keys_from_context(return_keys = TRUE)`: `gbif_synonym` is filled from `gbif_status` when the match record has
  no `synonym` field, which is every Catalogue of Life record. Before, it was `NA` for every COL row, so code reading the
  flag found no synonyms (a CI pool's synonym table had 0 rows where 905 binomials had a synonym status). A synonym
  status includes `AMBIGUOUS_SYNONYM` and `MISAPPLIED`; a record's own flag is kept as given; cached rows are filled
  the same way, with no new request. `lookup_gbif_taxa()` already read the status and is unchanged, except that an
  ambiguous synonym with no accepted key is now reported as a synonym.
* `pool_family_keys()` checks the rank of the ACCEPTED usage of a genus match, not only the matched usage. A genus
  synonym can be accepted as another rank (COL XR: Tedania, an ambiguous synonym, is accepted as the subgenus
  Tedania (Tedania)). Its `genus_key` is then the genus in the match's classification, the key occurrences carry as
  `genusKey`; with no genus there, the genus is not placed (`"higher_rank"`). Before, the subgenus key was taken, so
  `check_pool_genus_presence()` reported a genus missing that was in the download, and a genus requested by its own key
  would have downloaded the subgenus only. Cached answers from before the fix are not read again.
* Documented: how verified, independent records raise a prior. `stack_occurrences()` and the vignette
  ("Adding verified records to the prior") say which records belong (expert-verified, not classifier-only, not eDNA, not
  an LLM plausibility review), that new records go through `filter_gbif_quality()` first because stacking does not
  filter, and the cautions (verified records show presence, not share; computer-vision-assisted `HUMAN_OBSERVATION`
  records cannot be separated). `dedupe_occurrences()` states what one record is: same species, same calendar day,
  same place (to `coord_precision`), presence and absence apart.
* `dedupe_occurrences()` keys an occasion by CALENDAR DAY: the ISO date part (YYYY-MM-DD) of `date_col`, so same-day
  reports at different times of day collapse (before, the date key was `date_col` as written). A `Date` or `POSIXct`
  column is keyed by its day. A value that is not an ISO calendar date (a range, a month, free text, an impossible date)
  is matched as written, never cut to a guessed day, and such records are counted in a message.
* GBIF `MACHINE_OBSERVATION` records are excluded from the occurrence pool by default (PI decision 12-29): a record
  identified only by a machine (an acoustic classifier, a camera-trap model) is not verified independent evidence and must
  not raise a species' prior. `filter_gbif_quality()`'s default `basis_keep` is now `HUMAN_OBSERVATION`,
  `LIVING_SPECIMEN`, `PRESERVED_SPECIMEN`; removed machine records are counted in a message and listed in
  `removed_records` under their own `filter_reason = "machine_observation"`. `fetch_gbif_occurrence_counts()` (the count
  path to kernel priors) defaults `basis_of_record` to the same keep-list (was `NULL`, every basis) and reports what it
  left out (message; attributes `n_machine_observation_excluded`, `n_machine_observation_species_excluded`; one extra
  request per key batch). The shipped fetch workflow's download branch uses the same list (was `HUMAN_OBSERVATION`,
  `MACHINE_OBSERVATION`). To keep machine records, name `"MACHINE_OBSERVATION"` in `basis_keep` / `basis_of_record`.
  The fetchers (`fetch_gbif_occurrences()`, `download_gbif_occurrences()`, `get_gbif_occurrences()`) still return every
  basis; the rule is applied by `filter_gbif_quality()`. Non-GBIF sources are unchanged: their readers do not call
  `filter_gbif_quality()`, so the rule does not reach them. DataONE, BioTIME and PDF-extracted rows carry
  `basisOfRecord = "HumanObservation"` (DataONE keeps a source basis/record-type column when the table has one); a table
  with no `basisOfRecord` column skips the basis filter with a message if it is passed through `filter_gbif_quality()`.
* `basisOfRecord` matching in `filter_gbif_quality()` ignores case, whitespace and underscores: camelCase Darwin Core
  (`"HumanObservation"`, as the DataONE, BioTIME and PDF readers write it) previously failed to match `HUMAN_OBSERVATION`
  and such rows were removed as an excluded basis; `"MachineObservation"` is now excluded like `MACHINE_OBSERVATION`.
  `fetch_gbif_occurrence_counts()` sends such forms as GBIF's enum.
* Occurrence pools under the Catalogue of Life: new `pool_family_keys()` derives each genus's family key from GBIF's own
  classification in the session taxonomy (the one its occurrence index files records under), and new
  `check_pool_family_coverage()` stops (class `taxaid_pool_family_gap`) when a genus with records in the pool's geometry sits
  under a family the request does not cover. Requesting by family NAMES from the match lineage or Global Names missed every
  record of genera the Catalogue of Life re-places (groupers in Epinephelidae, not Serranidae; Girella and Kyphosus in
  Kyphosidae; 17 genera at Mugu).
* `pool_family_keys()` reads an optional `species` column: a genus with no genus-rank match (under COL, Micropterus with kingdom/phylum
  context falls to the phylum) is placed from its matched binomial's classification (`ok_via_species`; a renamed species placed
  under its new genus is `ok_via_species_genus_changed`, with the new genus's key).
* `pool_family_keys()` context handling (CI COL keys, 12-30: 177 of 7,985 genera unplaced). The genus rank is sent as `taxonRank`, the
  parameter GBIF's v2 match reads (it ignored `rank`, and Epiactis matched only HIGHERRANK). A HIGHERRANK genus is retried once with an
  optional `lineage_family` column added to the context (a homonym inside the phylum: Grateloupia in Rhodophyta). An EXACT genus with no
  FAMILY entry in its classification is requested by its own genus key (new status `ok_genus_key`; Amphisamytha, Albinaria). The
  species fallback tries up to 3 binomials (`;`-separated, in the order given). The cache key names the corrected request, and a cached
  answer is reused only when it was an EXACT or FUZZY match at GENUS rank. The unresolved warning gives the count and at most 10 names;
  the full list is `attr(<result>, "pool_family_unresolved")`.
* The pool guards' GBIF counts are paced (>= 1 s apart) and an HTTP 429 is retried (Retry-After, else 5/15/45 s; at most 4 attempts;
  a final failure stops). The occurrence-search GET signals a 429 as class `taxaid_gbif_http_429`.
* New `check_pool_genus_presence()`: the end-to-end pool guard, on the pool as downloaded. Every placed match genus with no row in
  the raw pool is counted in the pool's geometry and years; a count > 0 stops (class `taxaid_pool_genus_missing`). It catches a
  lost genus whatever the cause. Known limit: partial loss (a genus present with far fewer rows than GBIF's count) passes.
* `get_keys_from_context()` gains `accepted_rank` (before `verbatim_usageKey`, still last): the rank of the usage `usageKey`
  points to. `gbif_rank` is the matched usage's rank, so a FAMILY filter on it let a synonym family's SUBFAMILY key through
  (Oxudercidae -> Oxudercinae); filter on `accepted_rank`.
* DataONE downloads decode the response body from its bytes: a table that is not valid UTF-8 (PISCO's swath, upc and fish
  tables carry Windows-1252 bytes in free-text fields, served as charset-less text/csv) previously came back as NA and was
  left out silently; such lines are now decoded as Windows-1252, with a message. A relational fetch reads only the tables it
  needs (the observation tables asked for, plus the location and code tables).
* Security hardening of DataONE reads: a redirect is followed only to an https URL on a trusted host (PASTA, the
  coordinating node, or a node in its registry), checked on every hop, at most 5 hops; any other redirect is refused with
  a message and the host is never requested. The preview reader and the PASTA catalog, search and EML reads check the
  final URL the same way. A full response is capped at 1 GiB (option `TaxaFetch.d1_max_bytes`; curl stops the transfer,
  and the Content-Length and the bytes received are checked); a larger table is skipped with a message. A one-line table
  body is parsed as data, never read as a local file path.
* A DataONE table refused as larger than the download cap is reported loudly: a message and a warning of class
  `taxaid_dataone_table_too_large` (entity, URL, bytes, cap), the reason in the skip line whatever `verbose` says, one
  summary line, and attribute `"skipped_too_large"` on the result of `fetch_dataone_occurrences()` (one row per refused
  table, 0 rows when none), on both the relational and the per-entity path.
* GBIF credentials are redacted from error text that TaxaFetch shows or stores: the values of `GBIF_PWD`, `GBIF_USER` and
  `GBIF_EMAIL` (and the credentials passed as arguments) become `***REDACTED***` in messages, warnings and errors from
  the download, poll and fetch steps and the other GBIF requests. An empty value redacts nothing.
* Under the Catalogue of Life (or any non-Backbone session taxonomy), the per-key occurrence fetch
  (`fetch_gbif_occurrences()`, and `get_gbif_occurrences()` for key sets below `key_threshold`) reads GBIF's
  occurrence-search JSON itself and takes keys AND names from the session checklist's classification. GBIF's search
  results carry Backbone integers and Backbone names at the top level (the checklist's are only in a nested block that
  rgbif drops), so this path previously returned Backbone-keyed records and its hierarchy check discarded all of them:
  `check_geographic_outliers()`' global fetch and the regional-proximity evidence came back empty under COL. Backbone
  sessions are unchanged (rgbif).
* `check_geographic_outliers()`: a global fetch that returns no records for any rare species now warns (class
  `taxaid_outlier_global_empty`); those verdicts were already not cached.
* `download_gbif_occurrences()` no longer refuses the Catalogue of Life: the
  download is read against the session taxonomy (the Catalogue of Life by
  default, `TaxaTools::taxaid_gbif_taxonomy()`), which is written at the
  request root and on every taxon predicate; keys of the other taxonomy stop
  before any request (class `taxaid_gbif_key_wrong_taxonomy`). The class
  `taxaid_gbif_taxonomy_unsupported` is gone.
* `fetch_dataone_occurrences()` reads every package through DataONE's
  coordinating node: EML from `cn.dataone.org` (PASTA remains a fallback for
  PASTA-form ids), and data URLs of the `cn.dataone.org/cn/v2/resolve/` form
  are followed to the member node that holds the data. Downloads are limited to
  https hosts that are PASTA, the coordinating node, or a node in DataONE's
  node registry. Packages that already resolved give the same output; packages
  hosted on other member nodes (e.g. PISCO) are no longer skipped.
* `fetch_dataone_occurrences(relational =, join_map =, observation_entities =, cache_dir =)` (new, last arguments;
  defaults leave behaviour unchanged) reads a package as related tables: observation tables are joined to their location
  and code (taxonomy) tables by keys found from the data, taxa come through the code table (species groups as their
  genus, WoRMS ids only when unambiguous), per-size rows are summed, a count of 0 is "absent", and unresolved codes,
  unlocated rows, empty samples and id conflicts are reported in attribute `relational_report`. A location
  table that repeats a key (PISCO's site table: 1,544 keys, at most 0.40 km apart) is collapsed to each key's
  centroid, with a classed message when points of one key lie more than 1 km apart. New export
  `describe_dataone_package()` shows the roles and joins without converting anything.
* `filter_gbif_quality(exclude_datasets =)` (new, last argument) removes named
  GBIF datasets, or named sampling protocols within them (e.g. the PISCO kelp
  forest fish protocols, whose GBIF copy carries checklist rows), with every
  removal audited and counted per dataset/protocol.
* `dedupe_occurrences()` keeps presence and absence apart: with an
  `occurrenceStatus` column, an `ABSENT`/`NOT_DETECTED` row is no longer
  collapsed into (or kept instead of) a present record at the same species ×
  date × location.
* Under the Catalogue of Life, `fetch_gbif_occurrence_counts()` names and
  classifies the counted species from ChecklistBank
  (`TaxaTools::taxaid_col_classification()`): GBIF's species API answers only
  GBIF Backbone keys. The classification cache is kept per taxonomy
  (`gbif_species_classification_col.rds` under COL) and records its provenance;
  `plan_gbif_fetch()` reads the same file.
* `get_keys_from_context()`: `usageKey` is the ACCEPTED key for a synonym or
  misapplied name (`TaxaTools::taxaid_gbif_accepted_key()`); the key GBIF
  matched is kept in a new last column, `verbatim_usageKey`. A synonym's own key retrieves only the records filed under the synonym (Sardinops caeruleus: 519 of 201,197 occurrence records), so taxa matched through a synonym were under-represented before this change.
  Cached rows from before this change are re-resolved once. `lookup_gbif_taxa()`
  is unchanged (it reads the matched record's own key from `verbatim_usageKey`).
* Caches holding GBIF keys record their provenance (`TaxaTools::taxaid_key_provenance()`):
  the `get_keys_from_context()` name-match cache, the `fetch_gbif_occurrences()`
  checkpoint, the `fetch_gbif_occurrence_counts()` cache and the
  `download_gbif_occurrences()` cache record, and the
  `check_geographic_outliers()` verdict cache. One written under another
  taxonomy is a miss, and one with no record (written before this release) is
  read as GBIF Backbone. Under the Catalogue of Life, a name match, download or
  verdict saved under an earlier release is reused with a warning (so a rerun
  reuses its download); a checkpoint or count cache from an earlier release is
  a miss. The
  `download_gbif_occurrences()` `report_params` attribute gains `col_release`.
  The fetch workflow saves and reads `valid_keys` with
  `TaxaTools::taxaid_save_keys()` / `taxaid_read_keys()`.
* `get_keys_from_context()` matches names against the session taxonomy
  (`TaxaTools::taxaid_gbif_taxonomy()`); under the Catalogue of Life its
  rank-recovery step searches ChecklistBank (`TaxaTools::taxaid_col_search()`)
  instead of `rgbif::name_lookup()`, with the same kingdom-narrowed vote.
* GBIF taxon keys are character end to end (Backbone keys are integer-shaped strings),
  checked against `TaxaTools::taxaid_gbif_taxonomy()` (class
  `taxaid_gbif_key_wrong_taxonomy`); no function casts a key to a number, so a
  Catalogue of Life key can never silently become `NA`. `usageKey` and the
  `gbif_*Key` columns of `get_keys_from_context()`, and every `capped_keys`
  attribute, are character. Rows cached with integer keys are converted on read.
* `fetch_gbif_occurrences()` uses `rgbif::occ_search()` instead of `occ_data()`,
  because `occ_data()` cannot name a checklist (rgbif 3.8.5 and 3.9.0); every
  request names the session taxonomy (`checklistKey`). The returned records are
  the same; occ_search adds some columns (e.g. `gadm`, `recordedByIDs`, `X.eDNA.`)
  and omits `datasetCategory` and `dnaSequenceID`. Its `nucleotideSequence.*`
  columns (raw DNA) are dropped.
* GBIF now labels `occurrenceStatus` `DETECTED` / `NOT_DETECTED` (older records
  say `PRESENT` / `ABSENT`). `filter_gbif_quality(exclude_absent = TRUE)` drops
  both `ABSENT` and `NOT_DETECTED` (case-insensitive, whitespace trimmed) and
  keeps `PRESENT`, `DETECTED` and `NA`; before, `NOT_DETECTED` absences were
  kept as presences. `fetch_gbif_occurrences()` gains `exclude_absent`
  (last argument, default `TRUE`), which sends `occurrenceStatus = "PRESENT"`
  to `rgbif::occ_search()` (GBIF matches both `PRESENT` and `DETECTED`), as
  `download_gbif_occurrences()` already did; `get_gbif_occurrences()` now
  forwards its `exclude_absent` to the fetch path too.
* `fetch_gbif_occurrence_counts()` and `plan_gbif_fetch()` name the session
  taxonomy (`checklistKey`) in every occurrence-search request.
* `download_gbif_occurrences()` names its GBIF checklist (the Backbone, from
  `TaxaTools::taxaid_gbif_taxonomy()`) at the request root and on every taxon
  predicate, building the request itself so this holds on any rgbif version.
  rgbif 3.9.0 otherwise reads the keys against the Catalogue of Life, and GBIF
  returns an empty download without an error. The request is checked before it
  is sent, and a prepared download whose record count is 0 or differs from an
  occurrence-search count of the same query by more than `count_ratio`
  (default `c(0.9, 1.1)`) stops before any bytes are fetched (`allow_empty`
  for a query that truly has no records). The checklist and the format are
  part of the cache key, so existing cached downloads are not reused.
* `download_gbif_occurrences()` downloads DWCA by default (`format`), reads
  only its interpreted table, and returns `samplingProtocol`, `eventID`,
  `eventDate`, `individualCount`, `organismQuantity`, `organismQuantityType`,
  `collectionCode`, `familyKey` and `genusKey`. `format = "SIMPLE_CSV"` gives
  the smaller, faster download without the event and effort columns.
* Acquires and combines taxonomic occurrence data from GBIF and DataONE for a
  spatial area and taxonomic group the caller specifies.
* Aligns column naming to DarwinCore conventions and applies record-quality
  filtering, deduplication and geographic outlier checks.
* Searches the literature, retrieves PDFs and extracts species-locality
  records from them, for taxa whose records are not in the aggregators.
* Returns a data frame of occurrences across locations and times, for
  TaxaHabitat and then TaxaExpect.
* `lookup_gbif_taxa()` matches names against GBIF's backbone taxonomy and
  returns each record's own key, accepted key and the key of every rank in its
  classification, in the shape `TaxaTools::build_taxon_registry()` takes as
  its `lookup`. A record is a synonym when any of its synonym flag, a
  synonym-type status or an accepted key different from its own says so.
* `get_keys_from_context(return_keys = TRUE)` adds GBIF's identifier columns
  from the same backbone record; `cache_dir` keeps a per-row cache keyed on the
  whole request, and a failed request is never cached.
* GBIF name matching names the GBIF Backbone Taxonomy as its checklist
  (`checklistKey`), so `get_keys_from_context()` and `lookup_gbif_taxa()`
  return Backbone keys under any rgbif version, including rgbif 3.9.0 and
  later, whose default checklist is the Catalogue of Life Extended Release.
  A key that is not a Backbone integer is an error (class
  `taxaid_gbif_key_not_backbone`), never an `NA` reported as a match, and the
  keys passed to `fetch_gbif_occurrences()`, `download_gbif_occurrences()` and
  `fetch_gbif_occurrence_counts()` are checked the same way. Name matching
  needs rgbif 3.8.4 or later. The `get_keys_from_context()` cache key carries
  the checklist, so a row cached by a lookup that did not name it is not read.

## Changes since the first 1.0.0 build (19 November 2026)

* `taxafetch_clear_cache()` recognises every file TaxaFetch writes to its
  default cache directory, so it clears that directory without
  `force = TRUE`. Behaviour change: besides the GBIF download zips, checkpoint
  files, range polygons and literature results, it also clears the verdicts of
  `check_geographic_outliers()` (`gbif_outlier_verdicts_*.rds`), the occurrence
  counts of `fetch_gbif_occurrence_counts()` (`gbif_counts_*.rds`) and the
  species classification of `fetch_gbif_occurrence_counts()` and
  `plan_gbif_fetch()` (`gbif_species_classification.rds`); each is rebuilt on
  the next call that needs it. It checks its arguments before reading the
  directory.
* `pool_family_keys()`: a genus GBIF matches only FUZZY (a different spelling) is no longer placed silently as `"ok"`. By
  default it is NOT placed (status `"fuzzy_match"`, no keys, in the unresolved warning and attribute), unless an EXACT
  binomial in `species` places it; new argument `accept_fuzzy = FALSE` (last) places it by the fuzzy match instead
  (`"ok_fuzzy"`). Every fuzzy answer is counted in a message and listed in `attr(, "pool_family_fuzzy")` (genus, matched
  name, family, family key, final status). Why not placed by default: a fuzzy genus can be a near-homonym in another family
  ("Sebastas" -> Sebastapistes, Scorpaenidae), whose family request misses every record of the genus meant while the
  coverage and presence checks vouch for the wrong genus. A cached FUZZY answer is read the same way. Workflows that list
  the placed statuses (`.PF_OK`) need `"ok_fuzzy"` only if they set `accept_fuzzy = TRUE`. No extra requests.
* `dedupe_occurrences()`: a `POSIXct` / `POSIXlt` date column is keyed by its calendar day in the column's own time zone
  (its `tzone` attribute), or in UTC when it has none; before, a column with no time zone was read in the session's, so the
  same table could give different occasions on machines in different zones (a 23:30 UTC record fell on the previous
  Pacific day). Character and `Date` columns are unchanged. No extra cost.

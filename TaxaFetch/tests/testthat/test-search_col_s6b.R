# S6b search-path fix (12-16, Mugu-on-COL arm A): under the Catalogue of Life, GBIF's occurrence-SEARCH JSON keeps Backbone
# integers in taxonKey/speciesKey/... and Backbone names in species/scientificName; the session checklist's keys and names
# are only in classifications[<checklist>] -- which rgbif 3.8.5's occ_search drops. So the per-key fetch path returned
# Backbone-keyed records, and its hierarchy check (query key among the record's key columns) dropped every one: the outlier
# step's global fetch and TaxaExpect's regional Stage 2 came back empty under COL, silently. Now, under a non-Backbone
# session, .fetch_chunk reads the search JSON itself (.gbif_search_get, one mockable GET) and takes keys AND names from the
# session checklist's classification; the Backbone path (rgbif) is unchanged. REAL fixture: one public search page for
# 44J4Q (Mugil curema, COL) with checklistKey = COL, person/DNA fields removed (fixtures/gbif_search/README.md). Offline.
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
.page <- function() jsonlite::fromJSON(testthat::test_path("fixtures", "gbif_search", "occ_search_44J4Q_col.json"), simplifyVector = FALSE)

test_that("REAL page under COL: keys and names come from the COL classification; no Backbone integer survives", {
  local_mocked_bindings(.gbif_search_get = function(url, ...) .page())
  r <- TaxaFetch:::.gbif_search_checklist("44J4Q", geometry = NULL, year_range = NULL, limit = 5L, exclude_absent = TRUE, taxonomy = COL)
  d <- r$data
  expect_identical(nrow(d), 5L)
  expect_identical(r$meta$count, 31609L)
  expect_true(all(d$taxonKey == "44J4Q")); expect_true(all(d$speciesKey == "44J4Q")); expect_true(all(d$acceptedTaxonKey == "44J4Q"))
  expect_true(all(d$species == "Mugil curema")); expect_true(all(d$genus == "Mugil")); expect_true(all(d$family == "Mugilidae"))
  expect_true(all(d$familyKey == "KVH3R")); expect_true(all(d$genusKey == "KVKFM")); expect_true(all(d$kingdomKey == "N"))
  expect_true(all(d$class == "Teleostei")); expect_true(all(d$taxonRank == "SPECIES"))
  keycols <- grep("Key$", names(d), value = TRUE)
  bb_ints <- c("2400641", "7822511", "8473", "1067", "44")
  expect_false(any(vapply(d[intersect(keycols, c("taxonKey", "speciesKey", "acceptedTaxonKey", "genusKey", "familyKey", "orderKey",
                                                    "classKey", "phylumKey", "kingdomKey"))], function(v) any(as.character(v) %in% bb_ints), logical(1))))
  expect_true(all(grepl("COORDINATE_ROUNDED", d$issues[1], fixed = TRUE)))   # full GBIF issue codes, ";"-joined (as DWCA)
  expect_false(any(grepl("recordedBy|identifiedBy|rightsHolder|nucleotideSequence", names(d))))
  expect_false(any(grepl("[:/]", names(d))))                                  # no verbatim URI-named fields
  expect_true(all(c("gbifID", "decimalLatitude", "decimalLongitude", "basisOfRecord", "occurrenceStatus", "datasetKey") %in% names(d)))
})

test_that("the request names the checklist, the key, presence and coordinates; pages by offset until endOfRecords", {
  urls <- character(0)
  local_mocked_bindings(.gbif_search_get = function(url, ...) {
    urls <<- c(urls, url); p <- .page()
    if (length(urls) == 1L) { p$endOfRecords <- FALSE; p$results <- p$results[1:3] } else { p$endOfRecords <- TRUE; p$results <- p$results[4:5] }
    p })
  r <- TaxaFetch:::.gbif_search_checklist("44J4Q", geometry = "POLYGON((0 0,1 0,1 1,0 0))", year_range = "1990,2026", limit = 1000L,
                                          exclude_absent = TRUE, taxonomy = COL, page_size = 3L)
  expect_identical(nrow(r$data), 5L)
  expect_length(urls, 2L)
  expect_match(urls[1], "taxonKey=44J4Q"); expect_match(urls[1], paste0("checklistKey=", COL)); expect_match(urls[1], "occurrenceStatus=PRESENT")
  expect_match(urls[1], "hasCoordinate=true"); expect_match(urls[1], "year=1990%2C2026"); expect_match(urls[1], "geometry=POLYGON")
  expect_match(urls[1], "offset=0"); expect_match(urls[2], "offset=3")
})

test_that("PLANTED: a record the COL block files under ANOTHER taxon is dropped by the hierarchy check (the check can fail)", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  p <- .page()
  p$results[[2]]$classifications[[COL]]$usage$key <- "ZZZZ"
  p$results[[2]]$classifications[[COL]]$acceptedUsage$key <- "ZZZZ"
  p$results[[2]]$classifications[[COL]]$classification <- lapply(p$results[[2]]$classifications[[COL]]$classification,
                                                                  function(e) { e$key <- paste0("Z", e$key); e })
  local_mocked_bindings(.gbif_search_get = function(url, ...) p)
  local_mocked_bindings(occ_search = function(...) stop("rgbif occ_search must not be used under COL"), .package = "rgbif")
  out <- suppressMessages(fetch_gbif_occurrences(keys = "44J4Q", geometry = NULL, limit = 5L, cache_dir = NULL))
  expect_identical(nrow(out), 4L)
  expect_true(all(out$taxonKey == "44J4Q"))
})

test_that("get_gbif_occurrences' SMALL-set path under COL returns COL species keys and names (the prior's pool shape)", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  local_mocked_bindings(.gbif_search_get = function(url, ...) .page())
  local_mocked_bindings(occ_search = function(...) stop("rgbif occ_search must not be used under COL"), .package = "rgbif")
  out <- suppressMessages(suppressWarnings(get_gbif_occurrences(keys = "44J4Q", geometry = NULL, limit = 5L, cache_dir = NULL)))
  expect_identical(nrow(out), 5L)
  expect_true(all(out$speciesKey == "44J4Q")); expect_true(all(out$species == "Mugil curema"))
})

test_that("Backbone session: the rgbif path is unchanged and the JSON reader is never called", {
  op <- options(TaxaID.gbif_taxonomy = BB); on.exit(options(op), add = TRUE, after = FALSE)
  called <- new.env()
  local_mocked_bindings(.gbif_search_get = function(...) stop(".gbif_search_get must not be used under the Backbone"))
  local_mocked_bindings(occ_search = function(...) { called$n <- (called$n %||% 0L) + 1L
    list(meta = list(count = 1L), data = data.frame(key = "1", gbifID = "1", taxonKey = 2400641L, speciesKey = 2400641L,
                                                    species = "Mugil curema", decimalLatitude = 34, decimalLongitude = -119)) }, .package = "rgbif")
  out <- suppressMessages(fetch_gbif_occurrences(keys = 2400641L, geometry = NULL, limit = 5L, cache_dir = NULL))
  expect_identical(called$n, 1L)
  expect_identical(nrow(out), 1L)
})

test_that("GUARD: an all-empty global fetch in the outlier step is a classed warning, and no verdict is cached", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  cd <- tempfile("cgo_empty_"); dir.create(cd)
  loc <- data.frame(gbifID = as.character(1:3), species = c("Mugil curema", "Mugil curema", "Atherinops affinis"),
                    speciesKey = c("44J4Q", "44J4Q", "6XXJT"), decimalLatitude = c(34, 34.1, 34.2), decimalLongitude = c(-119, -119.1, -119.2),
                    stringsAsFactors = FALSE)
  local_mocked_bindings(get_gbif_occurrences = function(...) data.frame(gbifID = character(0)))
  w <- expect_warning(out <- suppressMessages(check_geographic_outliers(loc, cache_dir = cd, candidate_taxa = c("Mugil curema", "Atherinops affinis"),
                                                                        candidate_scope = "species")),
                      class = "taxaid_outlier_global_empty")
  expect_match(conditionMessage(w), "2 rare species")
  expect_true(all(out$outlier_status == "insufficient_global_data"))
  expect_length(list.files(cd, pattern = "^gbif_outlier_verdicts_"), 0L)
})

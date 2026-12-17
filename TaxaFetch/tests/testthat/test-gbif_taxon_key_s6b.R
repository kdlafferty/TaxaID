# test-gbif_taxon_key_s6b.R -- S6b step 2 (12-16): GBIF taxon keys are CHARACTER end to end, checked against the
# session taxonomy; every GBIF search/fetch request names that taxonomy (checklistKey); no integer cast can turn a
# Catalogue of Life (COL) key into NA; old integer-keyed caches convert on read or miss. Offline: all network mocked.
library(testthat)
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
WKT <- "POLYGON((0 0,1 0,1 1,0 1,0 0))"
k <- function(x, what = "t", tax = BB) TaxaFetch:::.gbif_taxon_key(x, what, tax)

# ---- the key checker ------------------------------------------------------------------------------------------
.op_bb <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c") # S6b 6.5: this file's fixtures are GBIF Backbone keys/ids; restored on the
# LAST line (test-zzz_taxonomy_option_unset.R fails if it leaks). Unset, the session taxonomy is the Catalogue of Life.

test_that("Backbone: integers, numerics and digit strings become character; NA and '' stay NA", {
  expect_identical(k(c(1L, NA)), c("1", NA))
  expect_identical(k(c(2333923, NA)), c("2333923", NA))
  expect_identical(k(100000), "100000") # never "1e+05"
  expect_identical(k(c("12", " 7 ", "", NA)), c("12", "7", NA, NA))
  expect_identical(k(NULL), character(0))
  expect_identical(k(factor("42")), "42")
})

test_that("Backbone: a COL id is refused (classed), never NA", {
  expect_error(k("3TMSV"), class = "taxaid_gbif_key_wrong_taxonomy")
  expect_error(k("3TMSV"), class = "taxaid_gbif_key_not_backbone")
  expect_error(k(1.5), class = "taxaid_gbif_key_wrong_taxonomy")
})

test_that("COL: alphanumeric ids pass; a NUMERIC key (a Backbone integer, e.g. an old cache) stops", {
  expect_identical(k(c("3TMSV", "KV2G7", NA), tax = COL), c("3TMSV", "KV2G7", NA))
  expect_error(k(2333923L, tax = COL), class = "taxaid_gbif_key_wrong_taxonomy")
  expect_error(k(c(2333923, NA), tax = COL), "numeric GBIF taxon key")
  expect_identical(k(NA_integer_, tax = COL), NA_character_) # an all-NA numeric is just missing
  expect_error(k("3tmsv-x", tax = COL), class = "taxaid_gbif_key_wrong_taxonomy")
})

test_that("PLANTED COL: a Backbone key that arrives as TEXT with 6+ digits is refused; short all-digit COL ids pass", {
  expect_error(k("2333923", tax = COL), class = "taxaid_gbif_key_wrong_taxonomy") # e.g. read from a CSV or old cache
  expect_error(k(c("3TMSV", "100000"), tax = COL), class = "taxaid_gbif_key_wrong_taxonomy")
  expect_identical(k(c("35", "163", "12345"), tax = COL), c("35", "163", "12345")) # COL issues all-digit ids up to 5 chars
  # KNOWN GAP (closed by provenance in step 4, not by shape): a 4-digit Backbone family key as text passes under COL
  expect_identical(k("4269", tax = COL), "4269")
})

test_that("the default taxonomy is the session one (option)", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  expect_identical(TaxaFetch:::.gbif_taxon_key("3TMSV", "t"), "3TMSV")
  expect_error(TaxaFetch:::.gbif_taxon_key(5L, "t"), class = "taxaid_gbif_key_wrong_taxonomy")
})

# S6b search-path fix: under COL the per-key fetch reads GBIF's search JSON (.gbif_search_get), not rgbif::occ_search; this
# fake answers one record per requested key, filed under that key in the COL classification
.fake_col_search <- function(seen = NULL) function(url, ...) {
  q <- utils::URLdecode(url); key <- sub(".*[?&]taxonKey=([^&]+).*", "\\1", q); ck <- sub(".*[?&]checklistKey=([^&]+).*", "\\1", q)
  if (!is.null(seen)) { seen$key <- key; seen$ck <- ck; seen$keys <- c(seen$keys, key) }
  rec <- list(key = 1, gbifID = "1", decimalLatitude = 0.5, decimalLongitude = 0.5, taxonKey = 2333923L,
              classifications = stats::setNames(list(list(usage = list(key = key, name = "X y", rank = "SPECIES"),
                                                           classification = list(list(key = key, name = "X y", rank = "SPECIES")))), ck))
  list(count = 1L, endOfRecords = TRUE, results = list(rec))
}

# ---- PLANTED: the silent-NA casts of d97d3335 ------------------------------------------------------------------
test_that("PLANTED get_gbif_occurrences: a COL key under COL reaches the request intact (was as.integer -> NA)", {
  seen <- new.env()
  local_mocked_bindings(.gbif_search_get = .fake_col_search(seen))   # search-path fix: COL reads the search JSON
  local_mocked_bindings(occ_search = function(...) stop("rgbif occ_search must not be used under COL"), .package = "rgbif")
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  out <- suppressMessages(suppressWarnings(get_gbif_occurrences(keys = "3TMSV", geometry = WKT, cache_dir = NULL,
                                                                rank_filter = NULL, columns = "all")))
  expect_identical(seen$key, "3TMSV")
  expect_identical(seen$ck, COL)
  expect_equal(nrow(out), 1L) # the lineage check compared as character, so the record is kept
})

test_that("PLANTED plan_gbif_fetch: a COL key under COL is in the URL, with checklistKey (was as.numeric -> NA)", {
  urls <- NULL
  local_mocked_bindings(.gbif_get_json_parallel = function(u, ...) {
    urls <<- u; list(list(count = 10, facets = list(list(counts = list(list(name = "3TMSV", count = 10))))))
  })
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  suppressMessages(plan_gbif_fetch(keys = "3TMSV", lambda_km = 50, cache_dir = NULL, ram_gb = 64))
  expect_true(length(urls) >= 1L)
  expect_true(all(grepl("taxonKey=3TMSV", urls, fixed = TRUE)))
  expect_true(all(grepl(paste0("checklistKey=", COL), urls, fixed = TRUE)))
})

# ---- every request names the taxonomy -------------------------------------------------------------------------
test_that("ARRIVAL fetch_gbif_occurrences: occ_search gets taxonKey as character and checklistKey = session taxonomy", {
  seen <- new.env(); seen$a <- list()
  local_mocked_bindings(occ_search = function(...) {
    a <- list(...); seen$a[[length(seen$a) + 1L]] <- a
    list(data = data.frame(taxonKey = as.integer(a$taxonKey), decimalLatitude = 0.5, decimalLongitude = 0.5))
  }, .package = "rgbif")
  out <- suppressMessages(fetch_gbif_occurrences(keys = c(2333923L, 5204019L), geometry = WKT, pause_seconds = 0))
  expect_length(seen$a, 2L)
  expect_identical(vapply(seen$a, function(a) a$taxonKey, ""), c("2333923", "5204019"))
  expect_true(all(vapply(seen$a, function(a) identical(a$checklistKey, BB), TRUE)))
  expect_equal(nrow(out), 2L)
})

test_that("fetch_gbif_occurrences never calls occ_data (it cannot name a checklist)", {
  local_mocked_bindings(
    occ_data = function(...) stop("occ_data must not be used"),
    occ_search = function(taxonKey, ...) list(data = data.frame(taxonKey = as.integer(taxonKey), decimalLatitude = 0, decimalLongitude = 0)),
    .package = "rgbif"
  )
  expect_no_error(suppressMessages(fetch_gbif_occurrences(keys = 1L, geometry = WKT, pause_seconds = 0)))
})

test_that("PLANTED sequences: nucleotideSequence.* columns in occ_search $data never reach the output", {
  local_mocked_bindings(occ_search = function(taxonKey, ...) list(data = data.frame(
    taxonKey = as.integer(taxonKey), decimalLatitude = 0.5, decimalLongitude = 0.5,
    nucleotideSequence.sequence = "ACGTACGTACGTACGTACGTACGT", nucleotideSequence.targetGene = "12S",
    nucleotideSequence.sequenceLength = 24L, X.eDNA. = TRUE, stringsAsFactors = FALSE
  )), .package = "rgbif")
  out <- suppressMessages(fetch_gbif_occurrences(keys = 1L, geometry = WKT, pause_seconds = 0))
  expect_false(any(grepl("^nucleotideSequence\\.", names(out))))
  expect_true("X.eDNA." %in% names(out)) # the other extras pass through
  r <- TaxaFetch:::.drop_sequence_columns(list(data = data.frame(nucleotideSequence.sequence = "ACGT", a = 1)))
  expect_identical(names(r$data), "a")
  expect_identical(TaxaFetch:::.drop_sequence_columns(list(data = NULL)), list(data = NULL))
})

test_that("fetch_gbif_occurrence_counts: every request URL carries checklistKey and character keys", {
  urls <- NULL
  local_mocked_bindings(.gbif_get_json_parallel = function(u, ...) {
    urls <<- c(urls, u)
    lapply(u, function(x) list(count = 5, facets = list(list(counts = list(list(name = "2333923", count = 5))))))
  })
  suppressMessages(fetch_gbif_occurrence_counts(keys = c(2333923L, 100000L), site_lat = 34, site_lon = -119,
                                                breaks_km = c(10, 50), resolve_names = FALSE, cache_dir = NULL))
  occ <- urls[grepl("/occurrence/search", urls, fixed = TRUE)]
  expect_true(length(occ) >= 2L)
  expect_true(all(grepl(paste0("checklistKey=", BB), occ, fixed = TRUE)))
  expect_true(all(grepl("taxonKey=100000", occ, fixed = TRUE))) # not 1e+05
})

# ---- old caches written with integer keys ------------------------------------------------------------------------
test_that("OLD CACHE name-match: a row cached with integer keys is served with character keys", {
  d <- tempfile("gkfc_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  calls <- 0L
  local_mocked_bindings(name_backbone = function(...) {
    calls <<- calls + 1L
    data.frame(usageKey = 2333923L, matchType = "EXACT", rank = "SPECIES", stringsAsFactors = FALSE)
  }, .package = "rgbif")
  tx <- data.frame(kingdom = "Animalia", phylum = "Chordata", class = "Teleostei", order = "Perciformes",
                   family = "Cottidae", genus = "Leptocottus", species = "Leptocottus armatus", stringsAsFactors = FALSE)
  first <- suppressMessages(get_keys_from_context(tx, cache_dir = d))
  f <- list.files(d, pattern = "_gbif_keys\\.rds$", full.names = TRUE)
  expect_length(f, 1L)
  old <- readRDS(f); old$row$usageKey <- as.integer(old$row$usageKey); saveRDS(old, f) # as written before S6b
  expect_type(readRDS(f)$row$usageKey, "integer")
  local_mocked_bindings(name_backbone = function(...) stop("must be served from the cache"), .package = "rgbif")
  again <- suppressMessages(get_keys_from_context(tx, cache_dir = d))
  expect_identical(again$usageKey, "2333923")
  expect_equal(calls, 1L)
})

test_that("OLD CACHE counts: a query cached with integer keys misses (keys are character before the query is built)", {
  qi <- list(keys = c(100L, 2333923L), site_lat = 34); qc <- list(keys = c("100", "2333923"), site_lat = 34)
  expect_false(identical(TaxaFetch:::.cache_hash(qi), TaxaFetch:::.cache_hash(qc)))
  expect_false(identical(qi, qc)) # the counts cache also checks identical(attr(hit, "query"), query)
})

test_that("download meta / fetch checkpoint paths are type-independent; a download's taxonomy is part of its path", {
  d <- tempfile("dl_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  expect_identical(
    TaxaFetch:::.gbif_dl_meta_path(d, c(100L, 2333923L), WKT, "2000,2024", checklist = BB, format = "DWCA"),
    TaxaFetch:::.gbif_dl_meta_path(d, c("100", "2333923"), WKT, "2000,2024", checklist = BB, format = "DWCA"))
  expect_identical(
    TaxaFetch:::.gbif_checkpoint_path(d, c(100L, 2333923L), WKT, "2000,2024", 100),
    TaxaFetch:::.gbif_checkpoint_path(d, c("100", "2333923"), WKT, "2000,2024", 100))
  expect_false(identical( # the same text keys under another taxonomy are another download
    TaxaFetch:::.gbif_dl_meta_path(d, c("100", "2333923"), WKT, "2000,2024", checklist = BB, format = "DWCA"),
    TaxaFetch:::.gbif_dl_meta_path(d, c("100", "2333923"), WKT, "2000,2024", checklist = COL, format = "DWCA")))
  expect_identical(TaxaFetch:::.gbif_key_text(c(100000, NA)), c("100000", NA))
})

test_that("an integer valid_keys vector saved by an old workflow still works under the Backbone (as character)", {
  saved <- c(2333923L, 5204019L) # readRDS("..._valid_keys.rds") from a run before S6b
  expect_identical(k(saved), c("2333923", "5204019"))
})

test_that("capped_keys is character(0) when nothing is capped (type pin)", {
  local_mocked_bindings(occ_search = function(taxonKey, ...) list(data = data.frame(
    taxonKey = as.integer(taxonKey), decimalLatitude = 0.5, decimalLongitude = 0.5)), .package = "rgbif")
  out <- suppressMessages(get_gbif_occurrences(keys = 1L, geometry = WKT, cache_dir = NULL, rank_filter = NULL, columns = "all"))
  expect_identical(attr(out, "capped_keys"), character(0))
})

options(.op_bb) # S6b 6.5: restore (see the top of this file)

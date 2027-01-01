# S6b step 4a (12-16): every TaxaFetch writer of GBIF keys stores a provenance record (taxonomy + COL release), and
# every reader compares it with the session: another taxonomy or COL release is a cache MISS; no record = Backbone.
# Offline: GBIF and the COL release are mocked.
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
WKT <- "POLYGON((0 0,1 0,1 1,0 1,0 0))"
R8 <- list(key = "316165", alias = "COL26.8 XR", version = "2026-08-26", doi = "10.48580/dgyy9")
R11 <- list(key = "317037", alias = "COL26.11 XR", version = "2026-11-26", doi = "10.48580/xxxxx")
.tx <- function() data.frame(kingdom = "Animalia", phylum = "Chordata", class = "Teleostei", order = "Perciformes",
                             family = "Cottidae", genus = NA_character_, species = NA_character_, stringsAsFactors = FALSE)
.strip <- function(path, field) { x <- readRDS(path); x[[field]] <- NULL; saveRDS(x, path) }

.reset_warned <- function() { e <- TaxaTools:::.key_prov_state; rm(list = ls(e), envir = e) }

test_that("name-match cache (snapshot): another COL release is USED with a warning; no record is a miss under COL", {
  d <- tempfile("gkfc_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  .reset_warned(); on.exit(.reset_warned(), add = TRUE)
  rel <- new.env(); rel$r <- R8
  local_mocked_bindings(taxaid_col_release = function() rel$r, .package = "TaxaTools")
  n <- new.env(); n$calls <- 0L
  local_mocked_bindings(name_backbone = function(...) {
    n$calls <- n$calls + 1L
    ck <- list(...)$checklistKey
    data.frame(usageKey = if (identical(ck, BB)) 4269L else "KV2G7", matchType = "EXACT", rank = "FAMILY", stringsAsFactors = FALSE)
  }, .package = "rgbif")
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  suppressMessages(get_keys_from_context(.tx(), cache_dir = d))
  f <- list.files(d, pattern = "_gbif_keys\\.rds$", full.names = TRUE)
  expect_length(f, 1L)
  expect_identical(readRDS(f)$provenance, list(key_taxonomy = COL, col_release = R8))
  suppressMessages(get_keys_from_context(.tx(), cache_dir = d)); expect_identical(n$calls, 1L) # hit
  rel$r <- R11 # PLANTED: GBIF moved to another COL release -> the stored match is REUSED, with a classed warning
  expect_warning(suppressMessages(get_keys_from_context(.tx(), cache_dir = d)), class = "taxaid_gbif_key_release_changed")
  expect_identical(n$calls, 1L)
  .strip(f, "provenance") # PLANTED: no record = Backbone, so under COL a miss
  suppressMessages(get_keys_from_context(.tx(), cache_dir = d)); expect_identical(n$calls, 2L)
  # under the Backbone a row with no record (every cache written before 4a) is still a hit
  options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c")
  suppressMessages(get_keys_from_context(.tx(), cache_dir = d)); expect_identical(n$calls, 3L)
  fb <- setdiff(list.files(d, pattern = "_gbif_keys\\.rds$", full.names = TRUE), f)
  expect_identical(readRDS(fb)$provenance, list(key_taxonomy = BB))
  .strip(fb, "provenance")
  out <- suppressMessages(get_keys_from_context(.tx(), cache_dir = d)); expect_identical(n$calls, 3L)
  expect_identical(out$usageKey, "4269")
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

test_that("fetch checkpoint: written with provenance; a checkpoint from another taxonomy (or none, under COL) is ignored", {
  d <- tempfile("ckpt_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  local_mocked_bindings(taxaid_col_release = function() R8, .package = "TaxaTools")
  seen <- new.env(); seen$keys <- character(0)
  local_mocked_bindings(.gbif_search_get = .fake_col_search(seen))   # search-path fix: COL reads the search JSON
  local_mocked_bindings(occ_search = function(...) stop("rgbif occ_search must not be used under COL"), .package = "rgbif")
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  keys <- c("4269", "KV2G7")
  path <- TaxaFetch:::.gbif_checkpoint_path(d, keys, WKT, TaxaFetch:::.gbif_default_year_range(), 10000L)
  plant <- function(prov) {
    x <- list(partial_records = data.frame(taxonKey = "4269", decimalLatitude = 9, decimalLongitude = 9),
              remaining_keys = "KV2G7", keys_total = keys, timestamp = Sys.time())
    if (!is.null(prov)) x$provenance <- prov
    saveRDS(x, path)
  }
  # PLANTED: a checkpoint with no record (a Backbone-era file whose key text collides) is ignored under COL
  plant(NULL)
  msgs <- testthat::capture_messages(fetch_gbif_occurrences(keys = keys, geometry = WKT, pause_seconds = 0, cache_dir = d))
  expect_true(any(grepl("ignoring a checkpoint", msgs)))
  expect_setequal(seen$keys, keys) # both keys fetched afresh, nothing resumed
  # the same planted checkpoint WITH the COL record resumes
  seen$keys <- character(0); plant(list(key_taxonomy = COL, col_release = R8))
  msgs <- testthat::capture_messages(fetch_gbif_occurrences(keys = keys, geometry = WKT, pause_seconds = 0, cache_dir = d))
  expect_true(any(grepl("resuming from checkpoint", msgs)))
  expect_identical(seen$keys, "KV2G7")
})

test_that("counts cache: carries key_provenance; a cache with none is served under the Backbone, refetched under COL", {
  d <- tempfile("cnt_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  local_mocked_bindings(taxaid_col_release = function() R8, .package = "TaxaTools")
  seen <- new.env()
  local_mocked_bindings(
    .cache_hash = function(x) { seen$q <- x; "H" },
    .gbif_get_json_parallel = function(...) stop("FETCHED"))
  run <- function(key) fetch_gbif_occurrence_counts(key, 34, -120, breaks_km = c(10, 20), cache_dir = d, resolve_names = FALSE)
  for (tax in list(BB, COL)) { # 6.5: NULL now means COL, so the Backbone arm names BB
    op <- options(TaxaID.gbif_taxonomy = tax)
    key <- if (identical(tax, BB)) "2333923" else "4269"
    unlink(file.path(d, "gbif_counts_H.rds"))
    expect_error(suppressMessages(run(key)), "FETCHED") # captures the query
    hit <- structure(data.frame(speciesKey = key, n = 1L), query = seen$q, fetched_at = Sys.time()) # PLANTED: no record
    saveRDS(hit, file.path(d, "gbif_counts_H.rds"))
    if (identical(tax, BB)) {
      expect_identical(suppressMessages(run(key))$speciesKey, key)
    } else {
      expect_error(suppressMessages(run(key)), "FETCHED") # read as Backbone -> miss under COL
      attr(hit, "key_provenance") <- list(key_taxonomy = COL, col_release = R8)
      saveRDS(hit, file.path(d, "gbif_counts_H.rds"))
      expect_identical(suppressMessages(run(key))$speciesKey, key)
    }
    options(op)
  }
})

test_that("download: the pending record and the completed meta carry key_provenance; report_params names the COL release", {
  d <- tempfile("dl_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  mp <- file.path(d, "meta.rds")
  TaxaFetch:::.gbif_record_pending_key(mp, "0000001-000000000000000", d, geometry = WKT, key_provenance = list(key_taxonomy = BB))
  expect_identical(readRDS(mp)$key_provenance, list(key_taxonomy = BB))
  expect_identical(utils::tail(names(formals(TaxaFetch:::.gbif_record_pending_key)), 1L), "key_provenance")
  src <- deparse(body(download_gbif_occurrences), width.cutoff = 500L)
  expect_true(any(grepl("col_release = TaxaTools::taxaid_key_provenance(checklist)$col_release", src, fixed = TRUE)))
  expect_true(any(grepl("key_provenance = TaxaTools::taxaid_key_provenance(checklist)", src, fixed = TRUE)))
})

test_that("geographic-outlier verdict cache: written with key_provenance and checked on read (source pin)", {
  src <- paste(deparse(body(check_geographic_outliers), width.cutoff = 500L), collapse = "\n")
  expect_match(src, 'attr(cached_verdicts, "key_provenance") <- TaxaTools::taxaid_key_provenance()', fixed = TRUE)
  expect_match(src, 'TaxaTools::taxaid_check_key_provenance(attr(loaded_verdicts, "key_provenance")', fixed = TRUE)
})

test_that("the fetch workflow saves and reads valid_keys with provenance (no bare saveRDS(valid_keys))", {
  wf <- readLines(system.file("workflows", "fetch_occurrences_workflow.R", package = "TaxaFetch"))
  expect_true(any(grepl("TaxaTools::taxaid_save_keys(valid_keys, valid_keys_path)", wf, fixed = TRUE)))
  expect_false(any(grepl("saveRDS(valid_keys", wf, fixed = TRUE)))
  expect_true(any(grepl("TaxaTools::taxaid_read_keys(", wf, fixed = TRUE)))
})

test_that("checkpoint and counts cache stay kind 'cache' (a COL release change is a miss); snapshot readers use 'snapshot' (source pins)", {
  pin <- function(f, kind, what) expect_match(paste(deparse(body(f), width.cutoff = 500L), collapse = "\n"),
                                             sprintf('"%s", "%s"', what, kind), fixed = TRUE)
  pin(fetch_gbif_occurrences, "cache", "fetch_gbif_occurrences checkpoint")
  pin(fetch_gbif_occurrence_counts, "cache", "fetch_gbif_occurrence_counts cache")
  pin(download_gbif_occurrences, "snapshot", "download_gbif_occurrences cache")
  pin(check_geographic_outliers, "snapshot", "check_geographic_outliers verdict cache")
})

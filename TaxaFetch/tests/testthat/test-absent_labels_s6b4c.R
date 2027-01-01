# S6b step 4c (12-16): GBIF now labels occurrenceStatus DETECTED / NOT_DETECTED (older records PRESENT / ABSENT).
# filter_gbif_quality() must drop ABSENT and NOT_DETECTED (case-insensitive, trimmed) and keep PRESENT, DETECTED, NA;
# the fetch path must ask GBIF for occurrenceStatus = PRESENT (the server matches PRESENT and DETECTED) when absences
# are excluded, and send no status filter when they are not. Offline: all network mocked.
library(testthat)
WKT4C <- "POLYGON((0 0,1 0,1 1,0 1,0 0))"

# ---- filter: PLANTED labels ------------------------------------------------------------------------------------
# The old rule (toupper(trimws(x)) != "ABSENT") keeps the three NOT_DETECTED rows, so this fails on the old code.
.status_fixture <- function() {
  data.frame(
    id = 1:8,
    occurrenceStatus = c("PRESENT", "DETECTED", "ABSENT", "NOT_DETECTED", "not_detected", NA,
                         " Not_Detected ", "absent"),
    decimalLatitude = 34 + (1:8) / 100, decimalLongitude = -120 - (1:8) / 100,
    stringsAsFactors = FALSE
  )
}
.filter_status_only <- function(d, exclude_absent = TRUE) {
  # every other filter off or skipped (its column is missing), so only the status rule removes rows
  suppressMessages(filter_gbif_quality(
    d, exclude_absent = exclude_absent, exclude_edna = FALSE, max_coord_uncertainty = Inf,
    exclude_equal_coords = FALSE, exclude_near_zero = FALSE, exclude_near_gbif_hq = FALSE,
    exclude_country_centroid = FALSE, exclude_capital = FALSE, flag_institution = FALSE
  ))
}

test_that("PLANTED: ABSENT and NOT_DETECTED (any case, padded) are dropped; PRESENT, DETECTED and NA are kept", {
  out <- .filter_status_only(.status_fixture())
  expect_identical(out$id, c(1L, 2L, 6L))
  expect_identical(out$occurrenceStatus, c("PRESENT", "DETECTED", NA))
  rm_rec <- attr(out, "removed_records")
  expect_identical(sort(rm_rec$id), c(3L, 4L, 5L, 7L, 8L))
  expect_true(all(rm_rec$filter_reason == "absent_occurrence"))
})

test_that("the removal message names both absence labels", {
  expect_message(
    filter_gbif_quality(.status_fixture(), exclude_edna = FALSE, max_coord_uncertainty = Inf,
                        exclude_equal_coords = FALSE, exclude_near_zero = FALSE, exclude_near_gbif_hq = FALSE,
                        exclude_country_centroid = FALSE, exclude_capital = FALSE, flag_institution = FALSE),
    "Removed 5 absent-occurrence records (occurrenceStatus = ABSENT or NOT_DETECTED).", fixed = TRUE
  )
})

test_that("exclude_absent = FALSE keeps every row, absences included", {
  out <- .filter_status_only(.status_fixture(), exclude_absent = FALSE)
  expect_identical(out$id, 1:8)
})

# ---- fetch: ARRIVAL of occurrenceStatus at rgbif::occ_search ----------------------------------------------------
.capture_occ_search <- function(seen) {
  function(...) {
    a <- list(...)
    seen$a[[length(seen$a) + 1L]] <- a
    # empty, well-formed occ_search result: .fetch_chunk reads $data and skips a 0-row frame
    list(meta = list(offset = 0L, limit = 0L, endOfRecords = TRUE, count = 0L), data = data.frame())
  }
}

test_that("ARRIVAL: exclude_absent = TRUE (the default) sends occurrenceStatus = 'PRESENT' on every request", {
  op <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op), add = TRUE, after = FALSE)
  seen <- new.env(); seen$a <- list()
  local_mocked_bindings(occ_search = .capture_occ_search(seen), .package = "rgbif")
  expect_warning(
    out <- suppressMessages(fetch_gbif_occurrences(keys = c(2333923L, 5204019L), geometry = WKT4C,
                                                   pause_seconds = 0, pause_between_keys = 0, cache_dir = NULL)),
    "no records"
  )
  expect_length(seen$a, 2L)
  expect_true(all(vapply(seen$a, function(a) identical(a$occurrenceStatus, "PRESENT"), TRUE)))
  expect_equal(nrow(out), 0L)
})

test_that("ARRIVAL: exclude_absent = FALSE sends no status filter (occurrenceStatus is NULL)", {
  op <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op), add = TRUE, after = FALSE)
  seen <- new.env(); seen$a <- list()
  local_mocked_bindings(occ_search = .capture_occ_search(seen), .package = "rgbif")
  expect_warning(
    suppressMessages(fetch_gbif_occurrences(keys = 2333923L, geometry = WKT4C, pause_seconds = 0,
                                            pause_between_keys = 0, cache_dir = NULL, exclude_absent = FALSE)),
    "no records"
  )
  expect_length(seen$a, 1L)
  expect_null(seen$a[[1L]]$occurrenceStatus)
})

test_that("exclude_absent is the LAST formal of fetch_gbif_occurrences before sec2-5's keep_person_fields, default TRUE", {
  # sec-fixes-2 (sec2-5) added keep_person_fields after it, as the new LAST formal (pinned in test-person_fields_dropped.R)
  f <- formals(fetch_gbif_occurrences)
  expect_identical(utils::tail(names(f), 2L), c("exclude_absent", "keep_person_fields"))
  expect_true(isTRUE(f$exclude_absent))
})

test_that("ARRIVAL: get_gbif_occurrences forwards exclude_absent to the fetch path", {
  op_bb <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op_bb), add = TRUE, after = FALSE) # 6.5: integer fixture keys
  seen <- new.env()
  local_mocked_bindings(fetch_gbif_occurrences = function(...) {
    seen$ea <- list(...)$exclude_absent
    data.frame(taxonKey = c(1L, 2L), taxonRank = "SPECIES", species = c("Aa aa", "Bb bb"),
               decimalLatitude = 34, decimalLongitude = -120, stringsAsFactors = FALSE)
  }, .package = "TaxaFetch")
  for (ea in c(TRUE, FALSE)) {
    seen$ea <- "unset"
    suppressMessages(get_gbif_occurrences(
      keys = c(1, 2), geometry = WKT4C, limit = 10L, key_threshold = 100L,
      rank_filter = FALSE, columns = "all", cache_dir = NULL, exclude_absent = ea
    ))
    expect_identical(seen$ea, ea)
  }
})

test_that("PLANTED: the checkpoint path separates exclude_absent TRUE and FALSE (a resume never mixes them)", {
  d <- tempfile("ckpt_"); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  wkt <- "POLYGON((0 0,1 0,1 1,0 1,0 0))"
  p_t <- TaxaFetch:::.gbif_checkpoint_path(d, c("100", "2333923"), wkt, "2000,2024", 100, TRUE)
  p_f <- TaxaFetch:::.gbif_checkpoint_path(d, c("100", "2333923"), wkt, "2000,2024", 100, FALSE)
  expect_false(identical(p_t, p_f))
  expect_identical(TaxaFetch:::.gbif_checkpoint_path(d, c("100", "2333923"), wkt, "2000,2024", 100), p_t) # default = TRUE
  expect_identical(utils::tail(names(formals(TaxaFetch:::.gbif_checkpoint_path)), 1L), "exclude_absent")
})

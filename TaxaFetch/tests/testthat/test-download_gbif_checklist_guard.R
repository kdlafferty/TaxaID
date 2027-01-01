# test-download_gbif_checklist_guard.R
# S6 (12-16): the download request names its checklist everywhere, is checked before it is sent,
# and a prepared download whose record count disagrees with an occurrence search stops the call.
# Motivating failure (live, rgbif 3.9.0, 12-16): occ_download(<Backbone keys>, checklistKey = Backbone)
# -> rgbif wrote the Catalogue of Life checklist into each of the 4 taxon predicates -> two downloads
# SUCCEEDED with 0 records, while occ_search counted 626,707. No error from GBIF or rgbif.
# Every guard below has a planted case that must FAIL (empty, wrong checklist, missing checklist).
# No network: rgbif calls are mocked; no test reads the GBIF_* environment.

library(testthat)
skip_if_not_installed("rgbif")
skip_if_not_installed("jsonlite")
skip_if_not_installed("zip")


BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
WKT <- "POLYGON((0 0,1 0,1 1,0 1,0 0))"
TAXON_KEYS4 <- c("TAXON_KEY", "FAMILY_KEY", "GENUS_KEY", "SPECIES_KEY")

.body <- function(keys = c(100L, 2033L), geometry = WKT, basis_keep = NULL, format = "DWCA", checklist = BB) {
  TaxaFetch:::.gbif_download_body(
    keys = keys, year_parts = c(1990L, 2026L), geometry = geometry, exclude_absent = TRUE,
    basis_keep = basis_keep, format = format, checklist = checklist, creator = "u"
  )
}
.json <- function(b) as.character(jsonlite::toJSON(b, auto_unbox = TRUE))
.taxon_rows <- function(b) {
  wk <- TaxaFetch:::.gbif_walk_predicates(jsonlite::fromJSON(.json(b), simplifyVector = FALSE)$predicate)
  wk[!is.na(wk$key) & wk$key %in% TaxaFetch:::.GBIF_TAXON_PREDICATE_KEYS, , drop = FALSE]
}

# ---- the shared checklist (TaxaTools) ---------------------------------------
test_that("the checklist comes from TaxaTools, defaults to the Catalogue of Life (6.5), and refuses unknown keys", {
  op1 <- options(TaxaID.gbif_taxonomy = NULL); on.exit(options(op1), add = TRUE, after = FALSE)
  expect_identical(TaxaTools::taxaid_gbif_taxonomy(), COL)
  expect_identical(TaxaTools::taxaid_gbif_taxonomy("col"), COL)
  expect_identical(TaxaFetch:::.gbif_backbone_checklist(), BB)
  op2 <- options(TaxaID.gbif_taxonomy = "not-a-checklist"); on.exit(options(op2), add = TRUE, after = FALSE)
  expect_error(TaxaTools::taxaid_gbif_taxonomy(), class = "taxaid_gbif_unknown_taxonomy")
})

# ---- the request body --------------------------------------------------------
test_that("the body names the checklist at the root and on all 4 taxon predicates, after JSON", {
  tx <- .taxon_rows(.body())
  expect_setequal(tx$key, TAXON_KEYS4)
  expect_true(all(tx$checklistKey == BB))
  rb <- jsonlite::fromJSON(.json(.body()), simplifyVector = FALSE)
  expect_identical(rb$checklistKey, BB)
  expect_identical(rb$format, "DWCA")
  expect_identical(.body(format = "SIMPLE_CSV")$format, "SIMPLE_CSV")
})

test_that("ONE key still serialises as a JSON array, as a string", {
  js <- .json(.body(keys = 2033L))
  expect_match(js, '"values":["2033"]', fixed = TRUE)
  expect_false(grepl('"values":"2033"', js, fixed = TRUE))
})

test_that("large keys are written in full, never in scientific notation", {
  js <- .json(.body(keys = 100000000))
  expect_match(js, '"100000000"', fixed = TRUE)
  expect_false(grepl("e+", js, fixed = TRUE))
})

test_that("the body carries no e-mail address and no notification address", {
  js <- .json(.body())
  expect_false(grepl("@", js, fixed = TRUE))
  # no address field of either spelling GBIF/rgbif use ("sendNotification":false itself is expected)
  expect_false(grepl("notification_?address", js, ignore.case = TRUE))
  expect_match(js, '"sendNotification":false', fixed = TRUE)
})

test_that("geometry NULL drops the spatial predicate; basis_keep adds one", {
  types <- function(b) TaxaFetch:::.gbif_walk_predicates(b$predicate)$type
  expect_true("within" %in% types(.body()))
  expect_false("within" %in% types(.body(geometry = NULL)))
  wk <- TaxaFetch:::.gbif_walk_predicates(.body(basis_keep = c("HUMAN_OBSERVATION", "MATERIAL_SAMPLE"))$predicate)
  expect_true("BASIS_OF_RECORD" %in% wk$key)
})

# ---- the walk guard: planted failures ---------------------------------------
test_that("the walk guard passes a correct body, as a list and as JSON", {
  expect_true(TaxaFetch:::.gbif_check_request_checklist(.body(), BB))
  expect_true(TaxaFetch:::.gbif_check_request_checklist(.json(.body()), BB))
})

test_that("PLANTED: one taxon predicate on the Catalogue of Life (the 12-16 failure) is refused", {
  b <- .body()
  b$predicate$predicates[[1]]$predicates[[3]]$checklistKey <- COL
  expect_error(TaxaFetch:::.gbif_check_request_checklist(b, BB),
    class = "taxaid_gbif_request_checklist_mismatch")
  expect_error(TaxaFetch:::.gbif_check_request_checklist(b, BB), "GENUS_KEY=7ddf754f")
})

test_that("PLANTED: a taxon predicate with NO checklist is refused", {
  b <- .body()
  b$predicate$predicates[[1]]$predicates[[1]]$checklistKey <- NULL
  expect_error(TaxaFetch:::.gbif_check_request_checklist(b, BB),
    class = "taxaid_gbif_request_checklist_mismatch")
})

test_that("PLANTED: the root checklist missing or different is refused (predicates alone are not enough)", {
  b <- .body(); b$checklistKey <- NULL
  expect_error(TaxaFetch:::.gbif_check_request_checklist(b, BB), class = "taxaid_gbif_request_checklist_mismatch")
  b <- .body(); b$checklistKey <- COL
  expect_error(TaxaFetch:::.gbif_check_request_checklist(b, BB), class = "taxaid_gbif_request_checklist_mismatch")
})

test_that("PLANTED EMPTY: a body with no taxon predicate is refused", {
  b <- .body()
  b$predicate$predicates[[1]] <- NULL
  expect_error(TaxaFetch:::.gbif_check_request_checklist(b, BB), class = "taxaid_gbif_request_checklist_mismatch")
})

test_that("a whole body under the wrong checklist is refused against the run's checklist", {
  expect_error(TaxaFetch:::.gbif_check_request_checklist(.body(checklist = COL), BB),
    class = "taxaid_gbif_request_checklist_mismatch")
})

# ---- arrival: what reaches rgbif::occ_download ------------------------------
test_that("ARRIVAL: occ_download receives the checked body (no pred_* helpers, no e-mail inside it)", {
  seen <- new.env()
  local_mocked_bindings(
    pred_in = function(...) stop("pred_in must not be used"),
    pred_or = function(...) stop("pred_or must not be used"),
    pred = function(...) stop("pred must not be used"),
    occ_download = function(..., body = NULL, format = NULL, user = NULL, pwd = NULL, email = NULL) {
      seen$dots <- list(...); seen$body <- body; seen$format <- format; seen$email <- email
      stop("STOP_AFTER_SUBMIT")
    },
    .package = "rgbif"
  )
  op3 <- options(TaxaID.gbif_taxonomy = BB); on.exit(options(op3), add = TRUE, after = FALSE)  # 6.5: unset now means COL
  expect_error(suppressMessages(download_gbif_occurrences(
    keys = c(100L, 2033L), geometry = WKT, year_range = "1990,2026", cache_dir = NULL,
    gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.org"
  )), "STOP_AFTER_SUBMIT")
  expect_length(seen$dots, 0L)
  expect_type(seen$body, "character")
  rb <- jsonlite::fromJSON(seen$body, simplifyVector = FALSE)
  expect_identical(rb$checklistKey, BB)
  tx <- TaxaFetch:::.gbif_walk_predicates(rb$predicate)
  tx <- tx[!is.na(tx$key) & tx$key %in% TAXON_KEYS4, ]
  expect_equal(nrow(tx), 4L)
  expect_true(all(tx$checklistKey == BB))
  expect_identical(seen$format, "DWCA")
  expect_false(grepl("e@example.org", seen$body, fixed = TRUE))
  expect_identical(seen$email, "e@example.org") # rgbif requires it as an argument; not in the body
})

test_that("6.5: under COL (the default) numeric Backbone keys stop before any request", {
  local_mocked_bindings(occ_download = function(...) stop("A REQUEST WAS SUBMITTED"), .package = "rgbif")
  op4 <- options(TaxaID.gbif_taxonomy = NULL); on.exit(options(op4), add = TRUE, after = FALSE)
  expect_error(suppressMessages(download_gbif_occurrences(
    keys = 100L, geometry = WKT, year_range = "1990,2026", cache_dir = NULL,
    gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.org"
  )), class = "taxaid_gbif_key_wrong_taxonomy")
})

test_that("6.5 ARRIVAL: under COL (the default, no refusal) COL keys reach occ_download with COL at the root and on all 4 taxon predicates", {
  seen <- new.env()
  local_mocked_bindings(
    occ_download = function(..., body = NULL, format = NULL, user = NULL, pwd = NULL, email = NULL) {
      seen$body <- body; stop("STOP_AFTER_SUBMIT")
    },
    .package = "rgbif"
  )
  op5 <- options(TaxaID.gbif_taxonomy = NULL); on.exit(options(op5), add = TRUE, after = FALSE)
  expect_error(suppressMessages(download_gbif_occurrences(
    keys = c("3TMSV", "4QHKG"), geometry = WKT, year_range = "1990,2026", cache_dir = NULL,
    gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.org"
  )), "STOP_AFTER_SUBMIT")
  rb <- jsonlite::fromJSON(seen$body, simplifyVector = FALSE)
  expect_identical(rb$checklistKey, COL)
  tx <- TaxaFetch:::.gbif_walk_predicates(rb$predicate)
  tx <- tx[!is.na(tx$key) & tx$key %in% TAXON_KEYS4, ]
  expect_equal(nrow(tx), 4L)
  expect_true(all(tx$checklistKey == COL))
})

# ---- the count guard ----------------------------------------------------------
.cc <- function(total, expected, allow_empty = FALSE, ratio = c(0.9, 1.1)) {
  local_mocked_bindings(.gbif_prepared_total = function(...) total)
  TaxaFetch:::.gbif_check_prepared_count("K", expected = expected, count_ratio = ratio,
    allow_empty = allow_empty, checklist = BB, keys = c(100L, 2033L))
}

test_that("PLANTED EMPTY: 0 records against a positive search count stops (the 12-16 numbers)", {
  expect_error(.cc(0, 626707), class = "taxaid_gbif_empty_download")
  expect_error(.cc(0, 626707), "626,707")
})

test_that("0 records stops even when the search count is also 0 or unknown, unless allow_empty", {
  expect_error(.cc(0, 0), class = "taxaid_gbif_empty_download")
  expect_error(.cc(0, NA_real_), class = "taxaid_gbif_empty_download")
  r <- suppressMessages(.cc(0, 0, allow_empty = TRUE))
  expect_identical(r$status, "empty_allowed")
})

test_that("ratio inside [0.9, 1.1] passes, including both bounds; outside stops", {
  expect_identical(.cc(626707, 626707)$status, "checked")
  expect_equal(.cc(626707, 626707)$ratio_lower, 1)
  expect_identical(.cc(90, 100)$status, "checked")
  expect_identical(.cc(110, 100)$status, "checked")
  expect_error(.cc(89, 100), class = "taxaid_gbif_count_mismatch")
  expect_error(.cc(111, 100), class = "taxaid_gbif_count_mismatch")
  expect_error(.cc(5, 0), class = "taxaid_gbif_count_mismatch") # records the search says do not exist
})

test_that("an unreadable count warns that the check did not run (never silent)", {
  expect_warning(r <- .cc(NA_real_, 100), class = "taxaid_gbif_count_unchecked")
  expect_identical(r$status, "unchecked")
  expect_warning(r <- .cc(100, NA_real_), class = "taxaid_gbif_count_unchecked")
  expect_identical(r$status, "unchecked")
})

test_that("count_ratio and allow_empty are validated", {
  bad <- function(...) download_gbif_occurrences(keys = 1L, geometry = WKT, cache_dir = NULL,
    gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.org", ...)
  expect_error(bad(count_ratio = c(1.2, 1.5)), "count_ratio")
  expect_error(bad(count_ratio = 0.9), "count_ratio")
  expect_error(bad(allow_empty = NA), "allow_empty")
})

test_that("the expected count asks occ_search for the same query, under the same checklist", {
  seen <- new.env()
  local_mocked_bindings(occ_search = function(...) { seen$a <- list(...); list(meta = list(count = 42)) }, .package = "rgbif")
  n <- TaxaFetch:::.gbif_expected_count(keys = c(100L, 2033L), checklist = BB, geometry = WKT,
    year_parts = c(1990L, 2026L), exclude_absent = TRUE, basis_keep = "HUMAN_OBSERVATION")
  expect_equal(n, c(42, 42)) # one search: both bounds are the exact count
  expect_identical(seen$a$checklistKey, BB)
  expect_identical(seen$a$taxonKey, "100;2033")
  expect_identical(seen$a$year, "1990,2026")
  expect_identical(seen$a$occurrenceStatus, "PRESENT")
  expect_identical(seen$a$geometry, WKT)
  expect_equal(seen$a$limit, 0)
  local_mocked_bindings(occ_search = function(...) stop("offline"), .package = "rgbif")
  expect_true(all(is.na(TaxaFetch:::.gbif_expected_count(keys = 1L, checklist = BB, geometry = NULL,
    year_parts = c(1990L, 2026L), exclude_absent = FALSE, basis_keep = NULL))))
})

test_that("924 keys (the largest real call) are counted in chunks of 100; bounds are max and sum", {
  calls <- new.env(); calls$n <- integer(0)
  local_mocked_bindings(occ_search = function(taxonKey, ...) {
    k <- length(strsplit(taxonKey, ";", fixed = TRUE)[[1]])
    calls$n <- c(calls$n, k)
    list(meta = list(count = 10 * k))
  }, .package = "rgbif")
  b <- TaxaFetch:::.gbif_expected_count(keys = 1:924, checklist = BB, geometry = WKT,
    year_parts = c(1990L, 2026L), exclude_absent = TRUE, basis_keep = NULL)
  expect_equal(length(calls$n), 10L)
  expect_true(all(calls$n <= 100L))
  expect_equal(sum(calls$n), 924L)
  expect_equal(b, c(1000, 9240))
})

test_that("ONE failed chunk makes the whole count unknown (never a partial sum)", {
  i <- 0L
  local_mocked_bindings(occ_search = function(...) {
    i <<- i + 1L
    if (i == 2L) stop("HTTP 414 URI Too Long")
    list(meta = list(count = 5))
  }, .package = "rgbif")
  b <- TaxaFetch:::.gbif_expected_count(keys = 1:250, checklist = BB, geometry = NULL,
    year_parts = c(1990L, 2026L), exclude_absent = TRUE, basis_keep = NULL)
  expect_true(all(is.na(b)))
})

test_that("nested keys split across chunks: the true count passes; a gross shortfall stops", {
  # family key in chunk 1 counts 1000 (incl. its species); the species key in chunk 2 counts 400 of
  # the SAME records. True union 1000; sum 1400 double-counts; max 1000.
  expect_identical(.cc(1000, c(1000, 1400))$status, "checked_bounds")
  expect_identical(.cc(1300, c(1000, 1400))$status, "checked_bounds")
  expect_error(.cc(899, c(1000, 1400)), class = "taxaid_gbif_count_mismatch") # below 0.9 * max
  expect_error(.cc(1541, c(1000, 1400)), class = "taxaid_gbif_count_mismatch") # above 1.1 * sum
  expect_error(.cc(0, c(1000, 1400)), class = "taxaid_gbif_empty_download")
})

test_that("END TO END, PLANTED EMPTY with the search count FAILING: 0 records still stops", {
  got <- FALSE
  local_mocked_bindings(
    occ_download = function(...) "0005496-261214114630708",
    occ_download_wait = function(...) invisible(NULL),
    occ_download_meta = function(...) list(totalRecords = 0, size = 300),
    occ_search = function(...) stop("HTTP 414 URI Too Long"),
    occ_download_get = function(...) { got <<- TRUE; stop("FETCHED") },
    .package = "rgbif"
  )
  op7 <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op7), add = TRUE, after = FALSE)
  expect_error(suppressMessages(download_gbif_occurrences(
    keys = c(100L, 2033L), geometry = WKT, year_range = "1990,2026", cache_dir = NULL,
    gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.org"
  )), class = "taxaid_gbif_empty_download")
  expect_false(got)
})

test_that("END TO END, PLANTED EMPTY: a prepared 0-record download is never fetched", {
  got <- FALSE
  local_mocked_bindings(
    occ_download = function(...) "0005495-261214114630708",
    occ_download_wait = function(...) invisible(NULL),
    occ_download_meta = function(...) list(totalRecords = 0, size = 300),
    occ_search = function(...) list(meta = list(count = 626707)),
    occ_download_get = function(...) { got <<- TRUE; stop("FETCHED") },
    .package = "rgbif"
  )
  op5 <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op5), add = TRUE, after = FALSE)
  expect_error(suppressMessages(download_gbif_occurrences(
    keys = c(100L, 2033L), geometry = WKT, year_range = "1990,2026", cache_dir = NULL,
    gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.org"
  )), class = "taxaid_gbif_empty_download")
  expect_false(got)
})

# ---- the cache key ------------------------------------------------------------
test_that("the cache key carries the checklist and the format", {
  d <- tempfile("s6_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  p <- function(...) basename(TaxaFetch:::.gbif_dl_meta_path(d, c(1L, 2L), WKT, "1990,2026", ...))
  expect_identical(p(checklist = BB, format = "DWCA"), p(checklist = BB, format = "DWCA"))
  expect_false(identical(p(checklist = BB, format = "DWCA"), p(checklist = COL, format = "DWCA")))
  expect_false(identical(p(checklist = BB, format = "DWCA"), p(checklist = BB, format = "SIMPLE_CSV")))
  expect_match(p(checklist = BB, format = "DWCA"), "_cl[0-9a-f]{8}_dwca_meta\\.rds$")
  op6 <- options(TaxaID.gbif_taxonomy = NULL); on.exit(options(op6), add = TRUE, after = FALSE)
  expect_identical(p(), p(checklist = COL, format = "DWCA")) # defaults = download_gbif_occurrences() defaults (COL since 6.5)
})

# ---- DWCA import ----------------------------------------------------------------
.make_fake_dwca <- function(dir) {
  occ <- c(
    paste(c("gbifID", "datasetKey", "taxonKey", "speciesKey", "familyKey", "species", "decimalLatitude",
      "decimalLongitude", "year", "eventDate", "eventID", "samplingProtocol", "individualCount",
      "organismQuantity", "organismQuantityType", "issue", "occurrenceStatus"), collapse = "\t"),
    paste(c("1", "ds1", "100", "100", "200", "Gadus morhua", "60.0", "2.0", "2020", "2020-01-01", "ev1",
      "swath", "", "12", "individuals", "", "PRESENT"), collapse = "\t")
  )
  writeLines(occ, file.path(dir, "occurrence.txt"))
  writeLines(c("gbifID\tverbatimOnly", "1\tVERBATIM_SHOULD_NOT_BE_READ"), file.path(dir, "verbatim.txt"))
  writeLines("<archive/>", file.path(dir, "meta.xml"))
  z <- file.path(dir, "0005505-261214114630708.zip")
  zip::zip(z, c("occurrence.txt", "verbatim.txt", "meta.xml"), root = dir)
  z
}

test_that("a DWCA zip is read from occurrence.txt only, with the effort and event columns", {
  d <- tempfile("s6_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  z <- .make_fake_dwca(d)
  sel <- eval(formals(download_gbif_occurrences)$select_cols)
  for (cc in c("eventID", "samplingProtocol", "individualCount", "organismQuantity",
    "organismQuantityType", "eventDate", "familyKey")) expect_true(cc %in% sel, info = cc)
  out <- TaxaFetch:::.read_gbif_zip(z, select_cols = sel)
  expect_equal(nrow(out), 1L)
  expect_false("verbatimOnly" %in% names(out))
  expect_identical(as.character(out$eventID), "ev1")
  expect_identical(as.character(out$samplingProtocol), "swath")
  expect_equal(as.numeric(out$organismQuantity), 12)
})

test_that("DWCA is the default format and the new arguments are LAST (before sec2-5's keep_person_fields)", {
  # sec-fixes-2 (sec2-5) added keep_person_fields after them, as the new LAST formal
  f <- names(formals(download_gbif_occurrences))
  expect_identical(utils::tail(f, 4L), c("format", "count_ratio", "allow_empty", "keep_person_fields"))
  expect_identical(eval(formals(download_gbif_occurrences)$format)[1], "DWCA")
  expect_equal(eval(formals(download_gbif_occurrences)$count_ratio), c(0.9, 1.1))
  expect_false(eval(formals(download_gbif_occurrences)$allow_empty))
})

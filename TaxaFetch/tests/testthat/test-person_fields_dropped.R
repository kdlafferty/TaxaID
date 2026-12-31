# sec-fixes-2 item 5 (Kevin "3y", 30 Dec 2026; audit r2 item 20): the GBIF and DataONE readers drop person-name columns
# (recordedBy, identifiedBy, rightsHolder, their ID forms, observer-like columns, e-mail) and free-text *Remarks columns
# (occurrenceRemarks, eventRemarks, ...) from the table they RETURN, by default, after their own filtering. A new LAST
# argument keep_person_fields = TRUE keeps them. Before a remarks column is dropped, whether it names eDNA is kept as the
# logical column remarks_edna, so filter_gbif_quality(exclude_edna = TRUE) removes the same records as before. No value of
# a dropped column is ever printed (messages name the columns only). Offline: cached zips and mocked internals.
# Planted-red at the tests-only commit: keep_person_fields does not exist and the readers return every column.

skip_if_not_installed("rgbif")
skip_if_not_installed("zip")
.op_bb <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c") # Backbone fixture keys; restored on the LAST line

PLANT_NAMES <- c("Planted Observer A", "Planted Observer B", "Planted Verifier", "Planted Holder", "planted.person@example.org")
PERSON_COLS <- c("recordedBy", "identifiedBy", "rightsHolder", "recordedByID", "observer_2", "contact_email",
                 "occurrenceRemarks", "eventRemarks", "notes", "Comments")
.planted <- function(n = 2L) {
  i <- seq_len(n)
  data.frame(
    gbifID = as.character(i), taxonKey = "100", species = "Gadus morhua", scientificName = "Gadus morhua L.",
    taxonRank = "SPECIES", decimalLatitude = 60, decimalLongitude = 2, basisOfRecord = "HUMAN_OBSERVATION",
    occurrenceStatus = "PRESENT",
    recordedBy = rep_len(PLANT_NAMES[1:2], n), identifiedBy = rep_len(PLANT_NAMES[3], n),
    rightsHolder = rep_len(PLANT_NAMES[4], n), recordedByID = rep_len("https://orcid.org/0000-0000-0000-0000", n),
    observer_2 = rep_len(PLANT_NAMES[2], n), contact_email = rep_len(PLANT_NAMES[5], n),
    occurrenceRemarks = rep_len(c("eDNA metabarcoding survey; Planted Observer A", "seen by Planted Observer B"), n),
    eventRemarks = rep_len("led by Planted Verifier", n),
    # free-text DataONE-style columns (coordinator 12-30): dropped too; an eDNA word here or in eventRemarks does NOT set
    # remarks_edna, because filter_gbif_quality() never read these columns
    notes = rep_len(c("diver Planted Observer B", "eDNA sample taken"), n),
    Comments = rep_len("entered by Planted Holder", n),
    stringsAsFactors = FALSE
  )[i, , drop = FALSE]
}
# every message and printed line of f(), and its value
.capture <- function(f) {
  msgs <- character(0); val <- NULL
  out <- utils::capture.output(val <- withCallingHandlers(f(), message = function(m) {
    msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")
  }, warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") }))
  list(value = val, text = c(msgs, out))
}
.no_names_printed <- function(text) {
  for (p in PLANT_NAMES) expect_false(any(grepl(p, text, fixed = TRUE)), label = paste("printed:", p))
}

# ---- the shared helper ---------------------------------------------------------------------------------------------
test_that("PLANTED sec2-5: .drop_person_fields() drops person and remarks columns, keeps the rest and the attributes, flags eDNA", {
  d <- .planted(); attr(d, "report_params") <- list(source = "x")
  r <- .capture(function() TaxaFetch:::.drop_person_fields(d, keep = FALSE, what = "test"))
  o <- r$value
  expect_false(any(PERSON_COLS %in% names(o)))
  expect_true(all(c("gbifID", "taxonKey", "species", "decimalLatitude", "basisOfRecord") %in% names(o)))
  expect_identical(o$remarks_edna, c(TRUE, FALSE))
  expect_identical(attr(o, "report_params"), list(source = "x"))
  expect_identical(nrow(o), 2L)
  .no_names_printed(r$text)
  expect_true(any(grepl("recordedBy", r$text, fixed = TRUE)))   # the message names the dropped COLUMNS
})

test_that("sec2-5: keep = TRUE returns the table unchanged; a table with no person column is unchanged", {
  d <- .planted()
  expect_identical(TaxaFetch:::.drop_person_fields(d, keep = TRUE), d)
  clean <- d[, c("gbifID", "species", "decimalLatitude"), drop = FALSE]
  expect_identical(TaxaFetch:::.drop_person_fields(clean, keep = FALSE), clean)
  expect_null(TaxaFetch:::.drop_person_fields(NULL, keep = FALSE))
})

test_that("PLANTED sec2-5 empty case: a 0-row table loses its person columns and gets a 0-length remarks_edna", {
  d <- .planted()[0, , drop = FALSE]
  o <- TaxaFetch:::.drop_person_fields(d, keep = FALSE)
  expect_identical(nrow(o), 0L)
  expect_false(any(PERSON_COLS %in% names(o)))
  expect_identical(o$remarks_edna, logical(0))
})

test_that("sec2-5: the output schema helper matches what the drop does", {
  cols <- c("gbifID", "recordedBy", "occurrenceRemarks", "species")
  expect_identical(TaxaFetch:::.person_fields_schema(cols, keep = FALSE), c("gbifID", "species", "remarks_edna"))
  expect_identical(TaxaFetch:::.person_fields_schema(cols, keep = TRUE), cols)
  expect_identical(TaxaFetch:::.person_fields_schema(c("gbifID", "species"), keep = FALSE), c("gbifID", "species"))
  expect_identical(TaxaFetch:::.person_fields_schema(c("gbifID", "notes", "eventRemarks"), keep = FALSE), "gbifID")
})

test_that("PLANTED sec2-5: notes/comments are dropped; only occurrenceRemarks feeds remarks_edna (the filter's old input)", {
  d <- data.frame(id = 1:2, notes = c("eDNA", "x"), comment = "y", eventRemarks = c("metabarcoding", NA),
                  stringsAsFactors = FALSE)
  o <- TaxaFetch:::.drop_person_fields(d, keep = FALSE)
  expect_identical(names(o), "id")
  o$decimalLatitude <- 60; o$decimalLongitude <- 2
  f <- suppressMessages(TaxaFetch::filter_gbif_quality(o, basis_keep = character(0), bad_issues = character(0),
    max_coord_uncertainty = Inf, exclude_equal_coords = FALSE, exclude_near_zero = FALSE, exclude_near_gbif_hq = FALSE,
    exclude_country_centroid = FALSE, exclude_capital = FALSE, flag_institution = FALSE))
  expect_identical(nrow(f), 2L)   # nothing newly removed
  expect_false("remarks_edna" %in% names(o))
})

# ---- filter_gbif_quality keeps removing the same eDNA records ------------------------------------------------------
# basis_keep names the fixture's basis: basis_keep = character(0) keeps NO basis and removed both planted rows (gate integ-rc2)
.filter <- function(d, ...) suppressMessages(TaxaFetch::filter_gbif_quality(d, basis_keep = "HUMAN_OBSERVATION", bad_issues = character(0),
  max_coord_uncertainty = Inf, exclude_equal_coords = FALSE, exclude_near_zero = FALSE, exclude_near_gbif_hq = FALSE,
  exclude_country_centroid = FALSE, exclude_capital = FALSE, flag_institution = FALSE, ...))

test_that("PLANTED sec2-5: filter_gbif_quality() removes the eDNA record through remarks_edna, as it did through the remark text", {
  d <- .planted()
  with_text <- .filter(d)
  without_text <- .filter(TaxaFetch:::.drop_person_fields(d, keep = FALSE))
  expect_identical(with_text$gbifID, "2")
  expect_identical(without_text$gbifID, "2")
  expect_identical(nrow(.filter(TaxaFetch:::.drop_person_fields(d, keep = FALSE), exclude_edna = FALSE)), 2L)
  na_flag <- data.frame(decimalLatitude = c(60, 61), decimalLongitude = c(2, 3), remarks_edna = c(NA, TRUE))
  expect_identical(nrow(.filter(na_flag)), 1L)   # NA = not eDNA
})

# ---- GBIF download path (cached zip, as test-get_gbif_occurrences.R) -------------------------------------------------
.make_person_zip <- function(dir) {
  csv_name <- "0000000-000000000000000.csv"
  d <- .planted()
  utils::write.table(d, file.path(dir, csv_name), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  zip_path <- file.path(dir, "0000000-000000000000000.zip")
  zip::zip(zip_path, csv_name, root = dir)
  zip_path
}
.cached_dl <- function() {
  cache_dir <- tempfile("gbif_person_")
  dir.create(cache_dir, recursive = TRUE)
  zip_path <- .make_person_zip(cache_dir)
  meta_path <- TaxaFetch:::.gbif_dl_meta_path(cache_dir, 100L, "POLYGON((0 0,0 1,1 1,1 0,0 0))", "2000,2024")
  saveRDS(list(dl_key = "0000000-000000000000000", zip_path = zip_path, timestamp = Sys.time()), meta_path)
  cache_dir
}
.dl <- function(cache_dir, ...) TaxaFetch::download_gbif_occurrences(keys = 100L, geometry = "POLYGON((0 0,0 1,1 1,1 0,0 0))",
  year_range = "2000,2024", cache_dir = cache_dir, select_cols = NULL, gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com", ...)
.get <- function(cache_dir, ...) TaxaFetch::get_gbif_occurrences(keys = 100L, geometry = "POLYGON((0 0,0 1,1 1,1 0,0 0))",
  year_range = "2000,2024", key_threshold = 1L, cache_dir = cache_dir, gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com", ...)

test_that("PLANTED sec2-5: download_gbif_occurrences() returns no person column by default; keep_person_fields = TRUE keeps them", {
  cache_dir <- .cached_dl(); on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  r <- .capture(function() .dl(cache_dir))
  expect_identical(nrow(r$value), 2L)
  expect_false(any(PERSON_COLS %in% names(r$value)))
  expect_identical(r$value$remarks_edna, c(TRUE, FALSE))
  .no_names_printed(r$text)
  k <- .capture(function() .dl(cache_dir, keep_person_fields = TRUE))
  expect_true(all(PERSON_COLS %in% names(k$value)))
  .no_names_printed(k$text)
})

test_that("PLANTED sec2-5: get_gbif_occurrences() (download path) drops them for columns 'all' and 'standard'; keep = TRUE keeps them", {
  cache_dir <- .cached_dl(); on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  a <- .capture(function() .get(cache_dir, columns = "all"))
  expect_false(any(PERSON_COLS %in% names(a$value)))
  expect_identical(a$value$remarks_edna, c(TRUE, FALSE))
  .no_names_printed(a$text)
  s <- suppressWarnings(suppressMessages(.get(cache_dir)))
  expect_setequal(names(s), TaxaFetch:::.person_fields_schema(TaxaFetch:::.gbif_standard_columns(), keep = FALSE))
  expect_false("occurrenceRemarks" %in% names(s))
  ka <- suppressWarnings(suppressMessages(.get(cache_dir, columns = "all", keep_person_fields = TRUE)))
  expect_true(all(PERSON_COLS %in% names(ka)))
  ks <- suppressWarnings(suppressMessages(.get(cache_dir, keep_person_fields = TRUE)))
  expect_setequal(names(ks), TaxaFetch:::.gbif_standard_columns())
})

# ---- GBIF fetch path (rgbif search; the chunk fetch mocked) ----------------------------------------------------------
test_that("PLANTED sec2-5: fetch_gbif_occurrences() returns no person column by default; keep_person_fields = TRUE keeps them", {
  local_mocked_bindings(.fetch_chunk = function(...) list(records = .planted(), aborted = FALSE), .package = "TaxaFetch")
  f <- function(...) TaxaFetch::fetch_gbif_occurrences(keys = 100L, geometry = "POLYGON((0 0,0 1,1 1,1 0,0 0))",
                                                       year_range = "2000,2024", cache_dir = NULL, pause_seconds = 0, ...)
  r <- .capture(function() f())
  expect_identical(nrow(r$value), 2L)
  expect_false(any(PERSON_COLS %in% names(r$value)))
  expect_identical(r$value$remarks_edna, c(TRUE, FALSE))
  .no_names_printed(r$text)
  k <- suppressWarnings(suppressMessages(f(keep_person_fields = TRUE)))
  expect_true(all(PERSON_COLS %in% names(k)))
})

# ---- DataONE (the per-dataset reader mocked) ---------------------------------------------------------------------------
.d1_planted <- function(n = 2L) {
  d <- .planted(n)
  d$datasetID <- rep_len("edi.1.1", n); d$occurrenceID <- paste0("edi.1.1_row", seq_len(n))
  d
}

test_that("PLANTED sec2-5: fetch_dataone_occurrences() returns no person column by default; keep_person_fields = TRUE keeps them", {
  local_mocked_bindings(.process_one_dataset = function(...) .d1_planted(), .package = "TaxaFetch")
  f <- function(...) TaxaFetch::fetch_dataone_occurrences("edi.1.1", c(-121, -118, 33, 35), verbose = FALSE, ...)
  r <- .capture(function() f())
  expect_identical(nrow(r$value), 2L)
  expect_false(any(PERSON_COLS %in% names(r$value)))
  expect_identical(r$value$remarks_edna, c(TRUE, FALSE))
  expect_s3_class(attr(r$value, "skipped_too_large"), "data.frame")   # attributes survive the drop
  .no_names_printed(r$text)
  k <- suppressWarnings(suppressMessages(f(keep_person_fields = TRUE)))
  expect_true(all(PERSON_COLS %in% names(k)))
})

test_that("PLANTED sec2-5 empty case: fetch_dataone_occurrences() with 0 rows returns 0 rows and no person column", {
  local_mocked_bindings(.process_one_dataset = function(...) .d1_planted()[0, , drop = FALSE], .package = "TaxaFetch")
  o <- suppressWarnings(suppressMessages(TaxaFetch::fetch_dataone_occurrences("edi.1.1", c(-121, -118, 33, 35), verbose = FALSE)))
  expect_identical(nrow(o), 0L)
  expect_false(any(PERSON_COLS %in% names(o)))
})

test_that("PLANTED sec2-5: preview_dataone_occurrences() sample tables carry no person column by default; keep = TRUE keeps them", {
  local_mocked_bindings(.preview_one_dataset = function(...) tibble::tibble(dataset_id = "edi.1.1", entity_name = "t", status = "ready",
                                                                            sample = list(tibble::as_tibble(.d1_planted()))),
                        .package = "TaxaFetch")
  f <- function(...) TaxaFetch::preview_dataone_occurrences("edi.1.1", c(-121, -118, 33, 35), verbose = FALSE, ...)
  p <- suppressWarnings(suppressMessages(f()))
  expect_false(any(PERSON_COLS %in% names(p$sample[[1]])))
  expect_true("species" %in% names(p$sample[[1]]))
  pk <- suppressWarnings(suppressMessages(f(keep_person_fields = TRUE)))
  expect_true(all(PERSON_COLS %in% names(pk$sample[[1]])))
})

test_that("sec2-5: keep_person_fields is the LAST argument, default FALSE, on each reader", {
  for (fn in c("download_gbif_occurrences", "fetch_gbif_occurrences", "get_gbif_occurrences", "fetch_dataone_occurrences",
               "preview_dataone_occurrences")) {
    fm <- formals(getExportedValue("TaxaFetch", fn))
    expect_identical(utils::tail(names(fm), 1L), "keep_person_fields", label = fn)
    expect_false(eval(fm$keep_person_fields), label = fn)
  }
})

options(.op_bb) # restore (see the top of this file)

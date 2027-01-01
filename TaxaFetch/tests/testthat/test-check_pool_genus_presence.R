# check_pool_genus_presence() (col-pool-families v2, 12-17): the END-TO-END guard. check_pool_family_coverage() cannot fail when the
# request is built from the same family keys it checks; this one reads the DOWNLOADED pool. Every placed match genus with no row in
# the raw pool (matched on the raw table's genus key column, `genusKey` in a DWCA download, under the session taxonomy) is asked
# for its record count in the pool's geometry and year range (GBIF occurrence search, limit 0, the download's own PRESENT +
# coordinate filters); a count > 0 STOPS with class "taxaid_pool_genus_missing", listing the genera. It catches Girella whatever
# the cause (family placement, a key that indexes nothing, a filter). Counts read through .gbif_search_get() (mockable). Offline.
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
GEOM <- "POLYGON((-121.104 32.126,-116.910 32.126,-116.910 35.515,-121.104 35.515,-121.104 32.126))"
.pk <- function(genus, genus_key, status = "ok")
  data.frame(genus = genus, genus_key = genus_key, family = NA_character_, family_key = NA_character_, pool_family_status = status, stringsAsFactors = FALSE)
.raw <- function(gk) data.frame(gbifID = seq_along(gk), genusKey = gk, stringsAsFactors = FALSE)
.fake_count <- function(counts, seen = NULL) function(url, ...) {
  if (!is.null(seen)) assign("urls", c(get("urls", envir = seen), url), envir = seen)
  k <- httr2::url_parse(url)$query$taxonKey; list(count = counts[[k]], results = list(), endOfRecords = TRUE) }

test_that("PLANTED: a raw pool with Girella's rows removed, while GBIF holds Girella records in the polygon -> classed STOP naming it", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  pk <- .pk(c("Girella", "Mugil", "Epinephelus"), c("6WD7", "KVKFM", "6TV5"))
  raw <- .raw(c("KVKFM", "KVKFM", "6TV5"))                                    # Girella (6WD7) absent from the download
  local_mocked_bindings(.gbif_search_get = .fake_count(list("6WD7" = 15309L)))
  e <- expect_error(check_pool_genus_presence(pk, raw, geometry = GEOM, year_range = "1990,2026"), class = "taxaid_pool_genus_missing")
  expect_match(conditionMessage(e), "Girella"); expect_match(conditionMessage(e), "6WD7"); expect_match(conditionMessage(e), "15,309")
  expect_false(grepl("Mugil", conditionMessage(e), fixed = TRUE))
  expect_identical(e$missing$genus, "Girella")
})

test_that("PLANTED PASS: every genus has raw rows -> no count request at all; a per-genus report is returned", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_search_get = function(...) stop("present genera need no count"))
  r <- check_pool_genus_presence(.pk(c("Girella", "Mugil"), c("6WD7", "KVKFM")), .raw(c("6WD7", "KVKFM", "KVKFM")), geometry = GEOM)
  expect_identical(r$presence, c("in_raw", "in_raw")); expect_identical(r$n_raw, c(1L, 2L))
})

test_that("PLANTED PASS: absent from raw and 0 records in the polygon/years -> passes as 'none_in_geometry'; the count mirrors the download's filters", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_search_get = .fake_count(list("6WD7" = 0L), seen))
  r <- check_pool_genus_presence(.pk("Girella", "6WD7"), .raw("KVKFM"), geometry = GEOM, year_range = "1990,2026")
  expect_identical(r$presence, "none_in_geometry"); expect_identical(r$n_in_geometry, 0L)
  u <- seen$urls
  expect_length(u, 1L)
  for (p in c("taxonKey=6WD7", paste0("checklistKey=", COL), "limit=0", "geometry=POLYGON", "occurrenceStatus=PRESENT", "hasCoordinate=true", "year=1990%2C2026"))
    expect_match(u, p, fixed = TRUE)
})

test_that("an unplaced genus (no key) is reported 'unresolved' with a classed warning, never counted, never passed silently", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_search_get = function(...) stop("no count without a key"))
  expect_warning(r <- check_pool_genus_presence(.pk(c("Mugil", "Higheria"), c("KVKFM", NA), status = c("ok", "higher_rank")), .raw("KVKFM"), geometry = GEOM),
                 class = "taxaid_pool_family_unresolved")
  expect_identical(r$presence, c("in_raw", "unresolved"))
})

test_that("a missing genus-key column in the raw table stops (never reads as 'every genus absent' or 'all present')", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  expect_error(check_pool_genus_presence(.pk("Mugil", "KVKFM"), data.frame(gbifID = 1L)), "genusKey")
  expect_error(check_pool_genus_presence(.pk("Mugil", "KVKFM"), data.frame(gbifID = 1L, gk = "KVKFM"), genus_key_col = "gk"), NA)
})

test_that("Backbone: integer genus keys in the raw table match character pool keys; a count failure stops", {
  op <- options(TaxaID.gbif_taxonomy = BB); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_search_get = function(...) stop("present: no count"))
  r <- check_pool_genus_presence(.pk("Girella", "2394331"), data.frame(gbifID = 1L, genusKey = 2394331L), geometry = GEOM)
  expect_identical(r$presence, "in_raw")
  local_mocked_bindings(.gbif_search_get = function(...) stop("GBIF occurrence search returned HTTP 503"))
  expect_error(check_pool_genus_presence(.pk("Girella", "2394331"), data.frame(gbifID = 1L, genusKey = 1L), geometry = GEOM), "503")
})

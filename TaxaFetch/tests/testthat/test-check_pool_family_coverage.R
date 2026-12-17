# check_pool_family_coverage() (col-pool-families, 12-17): after the family keys are requested, every genus with a key must sit
# under a requested key, or have NO record in the pool's geometry under the session taxonomy (a count GBIF itself reports);
# otherwise stop() with class "taxaid_pool_family_gap". The count is GBIF's occurrence search (limit 0), read through
# .gbif_search_get() (mockable). The FIXTURE THAT BREAKS TODAY'S CODE: Epinephelus, whose Global Names family (Serranidae,
# KVS3P) is what Mugu COL-A requested, while GBIF's COL index files it under Epinephelidae (D56XK, 278,945 records globally).
# Today's coverage CHECK compared Global Names families with the requested names and passed; this guard must stop. Offline.
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
GEOM <- "POLYGON((-121.104 32.126,-116.910 32.126,-116.910 35.515,-121.104 35.515,-121.104 32.126))"
.keys <- function(genus, genus_key, family, family_key, status = "ok")
  data.frame(genus = genus, genus_key = genus_key, family = family, family_key = family_key, pool_family_status = status, stringsAsFactors = FALSE)
.fake_count <- function(counts, seen = NULL) function(url, ...) {
  if (!is.null(seen)) assign("urls", c(get("urls", envir = seen), url), envir = seen)
  k <- httr2::url_parse(url)$query$taxonKey; list(count = counts[[k]], results = list(), endOfRecords = TRUE) }

test_that("BREAKS TODAY: Epinephelus requested via Global Names' Serranidae (KVS3P), indexed under Epinephelidae with records -> classed STOP", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  # today's request set: the Global Names family names resolved to keys (Mugu COL-A requested_keys_colA.txt holds KVS3P, not D56XK)
  requested_today <- c("KVS3P", "KVH3R", "KV2FZ")
  pk <- .keys(c("Epinephelus", "Mugil"), c("6TV5", "KVKFM"), c("Epinephelidae", "Mugilidae"), c("D56XK", "KVH3R"))
  local_mocked_bindings(.gbif_search_get = .fake_count(list("6TV5" = 412L)))
  e <- expect_error(check_pool_family_coverage(pk, requested_today, geometry = GEOM), class = "taxaid_pool_family_gap")
  expect_match(conditionMessage(e), "Epinephelus")
  expect_match(conditionMessage(e), "Epinephelidae")
  expect_match(conditionMessage(e), "D56XK")
  expect_match(conditionMessage(e), "412")
  expect_false(grepl("Mugil ", conditionMessage(e), fixed = TRUE))            # a covered genus is not listed
  expect_identical(e$gaps$genus, "Epinephelus")                               # the offending rows travel with the condition
})

test_that("PLANTED PASS: the genus's own index family requested -> no stop, no count request; returns a per-genus report", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_search_get = function(...) stop("a covered genus needs no count"))
  pk <- .keys(c("Epinephelus", "Mugil"), c("6TV5", "KVKFM"), c("Epinephelidae", "Mugilidae"), c("D56XK", "KVH3R"))
  r <- check_pool_family_coverage(pk, c("D56XK", "KVH3R"), geometry = GEOM)
  expect_identical(r$coverage, c("family_requested", "family_requested"))
  expect_identical(r$genus, c("Epinephelus", "Mugil"))
})

test_that("PLANTED PASS: not requested, but GBIF holds 0 records in the geometry -> passes, reported as 'none_in_geometry'", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_search_get = .fake_count(list("6TV5" = 0L), seen))
  pk <- .keys("Epinephelus", "6TV5", "Epinephelidae", "D56XK")
  r <- check_pool_family_coverage(pk, c("KVS3P"), geometry = GEOM)
  expect_identical(r$coverage, "none_in_geometry"); expect_identical(r$n_in_geometry, 0L)
  # the count asks the session checklist, the genus key, the geometry, and no records (limit 0)
  expect_length(seen$urls, 1L)
  expect_match(seen$urls, "taxonKey=6TV5", fixed = TRUE); expect_match(seen$urls, paste0("checklistKey=", COL), fixed = TRUE)
  expect_match(seen$urls, "limit=0", fixed = TRUE); expect_match(seen$urls, "geometry=POLYGON", fixed = TRUE)
  expect_match(seen$urls, "occurrenceStatus=PRESENT", fixed = TRUE); expect_match(seen$urls, "hasCoordinate=true", fixed = TRUE)
})

test_that("a genus key itself requested counts as covered (a genus-level request)", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_search_get = function(...) stop("covered: no count"))
  r <- check_pool_family_coverage(.keys("Epinephelus", "6TV5", "Epinephelidae", "D56XK"), c("6TV5"), geometry = GEOM)
  expect_identical(r$coverage, "genus_requested")
})

test_that("an unresolved genus (no key) is REPORTED as 'unresolved', never counted and never silently passed as covered", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_search_get = function(...) stop("no count for a genus without a key"))
  pk <- .keys(c("Mugil", "Higheria"), c("KVKFM", NA), c("Mugilidae", NA), c("KVH3R", NA), status = c("ok", "higher_rank"))
  expect_warning(r <- check_pool_family_coverage(pk, c("KVH3R"), geometry = GEOM), class = "taxaid_pool_family_unresolved")   # expect_warning returns the CONDITION
  expect_identical(r$coverage, c("family_requested", "unresolved"))
})

test_that("several gaps are all listed in one stop (not the first only); a count failure stops, never passes", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_search_get = .fake_count(list("6TV5" = 412L, "6WD7" = 15309L)))
  pk <- .keys(c("Epinephelus", "Girella"), c("6TV5", "6WD7"), c("Epinephelidae", "Kyphosidae"), c("D56XK", "KVFSZ"))
  e <- expect_error(check_pool_family_coverage(pk, c("KVS3P", "D5BRP"), geometry = GEOM), class = "taxaid_pool_family_gap")
  expect_identical(sort(e$gaps$genus), c("Epinephelus", "Girella"))
  local_mocked_bindings(.gbif_search_get = function(...) stop("GBIF occurrence search returned HTTP 503"))
  expect_error(check_pool_family_coverage(pk, c("KVS3P"), geometry = GEOM), "503")
})

test_that("Backbone session: the count names the Backbone checklist; the same rule applies", {
  op <- options(TaxaID.gbif_taxonomy = BB); on.exit(options(op), add = TRUE)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_search_get = .fake_count(list("2388728" = 0L), seen))
  r <- check_pool_family_coverage(.keys("Epinephelus", "2388728", "Serranidae", "8597"), c("4279"), geometry = GEOM)
  expect_identical(r$coverage, "none_in_geometry")
  expect_match(seen$urls, paste0("checklistKey=", BB), fixed = TRUE)                    # the session taxonomy is always named
})

test_that("input checks: the pool_family_keys() columns are required; requested keys are character", {
  expect_error(check_pool_family_coverage(data.frame(genus = "Mugil"), "KVH3R"), "genus_key")
  expect_error(check_pool_family_coverage(.keys("Mugil", "KVKFM", "Mugilidae", "KVH3R"), 123), "character")
})

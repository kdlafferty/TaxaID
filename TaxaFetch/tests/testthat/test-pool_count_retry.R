# Pool-guard counts under GBIF rate limits (col-pool-families v4, 12-17). Mugu COL-A r2 (download 0007328-261214114630708 saved)
# stopped in check_pool_genus_presence(): its back-to-back occurrence-search counts drew HTTP 429. Now: (1) .gbif_search_get() turns an
# HTTP 429 into a classed condition "taxaid_gbif_http_429" carrying Retry-After (seconds) when GBIF sends it; (2) .pool_count() retries
# a 429 -- waiting Retry-After, else 5 / 15 / 45 s -- at most 4 attempts, and a final failure STOPS (a guard never passes on a failed
# count); a Retry-After above 120 s is capped at 120 s (said in a message); any other error is not retried; (3) prevention: >= 1 s between successive counts within one guard call. All waits go through
# .pool_sleep() (mocked here: no real waits). Offline.
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
.pk <- function(genus, genus_key)
  data.frame(genus = genus, genus_key = genus_key, family = NA_character_, family_key = NA_character_, pool_family_status = "ok", stringsAsFactors = FALSE)
.raw <- function(gk) data.frame(gbifID = seq_along(gk), genusKey = gk, stringsAsFactors = FALSE)
.c429 <- function(retry_after = NA_real_) structure(class = c("taxaid_gbif_http_429", "error", "condition"),
                                                   list(message = "GBIF occurrence search returned HTTP 429 (test)", call = NULL, retry_after = retry_after))
.script <- function(steps) { i <- 0L; function(url, ...) { i <<- i + 1L; s <- steps[[min(i, length(steps))]]; if (inherits(s, "condition")) stop(s) else s } }

test_that("429 then 200: the count is retried after 5 s and the guard passes", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  sl <- numeric(0)
  local_mocked_bindings(.pool_sleep = function(s) sl <<- c(sl, s),
                        .gbif_search_get = .script(list(.c429(), list(count = 0L))))
  r <- check_pool_genus_presence(.pk("Girella", "6WD7"), .raw("KVKFM"))
  expect_identical(r$presence, "none_in_geometry")
  expect_identical(sl, 5)
})

test_that("Retry-After is honoured when GBIF sends it", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  sl <- numeric(0)
  local_mocked_bindings(.pool_sleep = function(s) sl <<- c(sl, s),
                        .gbif_search_get = .script(list(.c429(7), list(count = 0L))))
  check_pool_genus_presence(.pk("Girella", "6WD7"), .raw("KVKFM"))
  expect_identical(sl, 7)
})

test_that("a Retry-After above 120 s is capped at 120 s, and the cap is said in a message", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  sl <- numeric(0)
  local_mocked_bindings(.pool_sleep = function(s) sl <<- c(sl, s),
                        .gbif_search_get = .script(list(.c429(3600), list(count = 0L))))
  expect_message(check_pool_genus_presence(.pk("Girella", "6WD7"), .raw("KVKFM")), "120")
  expect_identical(sl, 120)
})

test_that("429 four times: STOPS (never passes), after waiting 5, 15, 45 s; the error names HTTP 429", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  sl <- numeric(0); n <- 0L
  local_mocked_bindings(.pool_sleep = function(s) sl <<- c(sl, s),
                        .gbif_search_get = function(url, ...) { n <<- n + 1L; stop(.c429()) })
  expect_error(check_pool_genus_presence(.pk("Girella", "6WD7"), .raw("KVKFM")), "429")
  expect_identical(n, 4L); expect_identical(sl, c(5, 15, 45))
  # the same path serves check_pool_family_coverage
  sl <- numeric(0); n <- 0L
  pk <- data.frame(genus = "Girella", genus_key = "6WD7", family = "Kyphosidae", family_key = "KVFSZ", stringsAsFactors = FALSE)
  expect_error(check_pool_family_coverage(pk, "D5BRP"), "429")
  expect_identical(n, 4L)
})

test_that("a non-429 error is NOT retried and stops at once", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  sl <- numeric(0); n <- 0L
  local_mocked_bindings(.pool_sleep = function(s) sl <<- c(sl, s),
                        .gbif_search_get = function(url, ...) { n <<- n + 1L; stop("GBIF occurrence search returned HTTP 503 (test)") })
  expect_error(check_pool_genus_presence(.pk("Girella", "6WD7"), .raw("KVKFM")), "503")
  expect_identical(n, 1L); expect_length(sl, 0L)
})

test_that("pacing: >= 1 s between successive counts within one guard call (none before the first, none for genera needing no count)", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  sl <- numeric(0)
  local_mocked_bindings(.pool_sleep = function(s) sl <<- c(sl, s),
                        .gbif_search_get = function(url, ...) list(count = 0L))
  r <- check_pool_genus_presence(.pk(c("Girella", "Mugil", "Epinephelus", "Kyphosus"), c("6WD7", "KVKFM", "6TV5", "KYP1")), .raw("KVKFM"))
  expect_identical(r$presence, c("none_in_geometry", "in_raw", "none_in_geometry", "none_in_geometry"))
  expect_identical(sl, c(1, 1))                                   # 3 counts -> 2 pauses
  sl <- numeric(0)
  pk <- data.frame(genus = c("Girella", "Epinephelus"), genus_key = c("6WD7", "6TV5"), family = NA_character_, family_key = c("KVFSZ", "D56XK"),
                   stringsAsFactors = FALSE)
  check_pool_family_coverage(pk, "KVH3R")
  expect_identical(sl, 1)
})

test_that(".gbif_search_get turns an HTTP 429 response into the classed condition, with Retry-After in seconds", {
  local_mocked_bindings(req_perform = function(req, ...) httr2::response(status_code = 429L, headers = list(`Retry-After` = "7")), .package = "httr2")
  e <- expect_error(TaxaFetch:::.gbif_search_get("https://api.gbif.org/v1/occurrence/search?taxonKey=X&limit=0"), class = "taxaid_gbif_http_429")
  expect_identical(e$retry_after, 7)
  expect_match(conditionMessage(e), "429")
  local_mocked_bindings(req_perform = function(req, ...) httr2::response(status_code = 429L), .package = "httr2")
  e2 <- expect_error(TaxaFetch:::.gbif_search_get("https://api.gbif.org/v1/occurrence/search?taxonKey=X&limit=0"), class = "taxaid_gbif_http_429")
  expect_true(is.na(e2$retry_after))
  local_mocked_bindings(req_perform = function(req, ...) httr2::response(status_code = 503L), .package = "httr2")
  e3 <- expect_error(TaxaFetch:::.gbif_search_get("https://api.gbif.org/v1/occurrence/search?taxonKey=X&limit=0"), "503")
  expect_false(inherits(e3, "taxaid_gbif_http_429"))
})

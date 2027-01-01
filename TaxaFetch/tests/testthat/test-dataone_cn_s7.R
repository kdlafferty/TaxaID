# S7 reader piece 1 (12-16, Q1): DataONE through the coordinating node (CN) by default. EML from CN /object (PASTA only as a
# fallback for PASTA-form ids); CN resolve URLs followed to their member-node locations; trusted hosts = PASTA + CN + the
# CN node registry's baseURL hosts. Every request goes through .d1_get(), mocked here with REAL trimmed/redacted responses
# (fixtures/dataone/README.md). Offline.
.fx <- function(f) paste(readLines(testthat::test_path("fixtures", "dataone", f), warn = FALSE), collapse = "\n")
.reset <- function() rm(list = ls(TaxaFetch:::.d1_state), envir = TaxaFetch:::.d1_state)
PID <- "doi:10.6085/AA/PISCO_kelpforest.1.11"
.api <- function(log = NULL) function(url, follow = TRUE, ...) {
  if (!is.null(log)) assign("u", c(get0("u", log, ifnotfound = character(0)), url), log)
  if (grepl("cn.dataone.org/cn/v2/object/", url, fixed = TRUE)) return(list(status = 200L, body = .fx("pisco_eml_trimmed.xml")))
  if (grepl("cn.dataone.org/cn/v2/resolve/", url, fixed = TRUE)) return(list(status = 303L, body = .fx("pisco_fish_resolve.xml")))
  if (grepl("cn.dataone.org/cn/v2/node$", url)) return(list(status = 200L, body = .fx("cn_nodes_subset.xml")))
  if (grepl("data.piscoweb.org/metacat/d1/mn/v2/object/", url, fixed = TRUE)) return(list(status = 200L, body = "a,b\n1,2\n"))
  list(status = 404L, body = "")
}

test_that("EML is read from CN /object for a DOI id; PASTA is never tried for a non-PASTA id", {
  .reset(); on.exit(.reset(), add = TRUE)
  e <- new.env(); local_mocked_bindings(.d1_get = .api(e))
  meta <- suppressMessages(TaxaFetch:::.parse_eml_metadata(PID))
  expect_false(is.null(meta))
  expect_identical(meta$eml_source, "cn")
  expect_false(any(grepl("pasta", get("u", e))))
  expect_true(any(grepl("fish", vapply(meta$entities, function(x) x$entity_name %||% "", ""), ignore.case = TRUE)))
})

test_that("a PASTA-form id falls back to PASTA when the CN has no object", {
  .reset(); on.exit(.reset(), add = TRUE)
  seen <- new.env()
  local_mocked_bindings(.d1_get = function(url, ...) { assign("u", c(get0("u", seen, ifnotfound = character(0)), url), seen)
    if (grepl("pasta", url)) list(status = 200L, body = .fx("pisco_eml_trimmed.xml")) else list(status = 404L, body = "") })
  meta <- suppressMessages(TaxaFetch:::.parse_eml_metadata("knb-lter-sbc.17.42"))
  expect_identical(meta$eml_source, "pasta")
  expect_true(grepl("cn.dataone.org", get("u", seen)[1]))  # CN first
})

test_that("trusted hosts = PASTA + CN + the node registry's baseURL hosts; http and other hosts are refused", {
  .reset(); on.exit(.reset(), add = TRUE)
  local_mocked_bindings(.d1_get = .api())
  h <- suppressMessages(TaxaFetch:::.d1_trusted_hosts())
  expect_true(all(c("pasta.lternet.edu", "pasta.edirepository.org", "cn.dataone.org", "data.piscoweb.org") %in% h))
  expect_true(TaxaFetch:::.is_trusted_d1_url("https://data.piscoweb.org/metacat/d1/mn/v2/object/x"))
  expect_false(TaxaFetch:::.is_trusted_d1_url("http://data.piscoweb.org/metacat/d1/mn/v2/object/x"))  # not https
  expect_false(TaxaFetch:::.is_trusted_d1_url("https://evil.example.org/x"))
})

test_that("PLANTED: a CN resolve data URL is followed to the member node (it was skipped as untrusted before S7)", {
  .reset(); on.exit(.reset(), add = TRUE)
  e <- new.env(); local_mocked_bindings(.d1_get = .api(e))
  df <- suppressMessages(TaxaFetch:::.download_data_table("https://cn.dataone.org/cn/v2/resolve/doi:10.6085/AA/PISCO_kelpforest_fish.1.11"))
  expect_identical(nrow(df), 1L)
  expect_true(any(grepl("data.piscoweb.org", get("u", e))))
})

test_that("the node registry is read once per session; on failure only PASTA + CN are trusted, with a message", {
  .reset(); on.exit(.reset(), add = TRUE)
  n <- new.env(); n$k <- 0L
  local_mocked_bindings(.d1_get = function(url, ...) { n$k <- n$k + 1L; list(status = 500L, body = "") })
  expect_message(h <- TaxaFetch:::.d1_trusted_hosts(), "node registry")
  expect_setequal(h, c("pasta.lternet.edu", "pasta.edirepository.org", "cn.dataone.org"))
  TaxaFetch:::.d1_trusted_hosts(); expect_identical(n$k, 1L)
})

test_that("PLANTED preview: a PISCO resolve URL is previewable (one trust rule); an http or untrusted host is skipped", {
  .reset(); on.exit(.reset(), add = TRUE)
  streamed <- new.env()
  local_mocked_bindings(.d1_get = .api(), .get_content_length = function(url) 1,
                        .stream_n_rows = function(url, n) { assign("u", url, streamed)
                          list(lines = c("scientificName", "Sebastes mystinus"), bytes = 8L, seconds = 0.1) })
  # a species mapping, so the preview reaches the trust check (an unmapped entity is skipped earlier, for another reason)
  pv <- function(u) suppressMessages(TaxaFetch:::.preview_one_entity(
    entity = list(entity_name = "PISCO kelp forest fish data", data_url = u), mapping = c(scientificName = "scientificName"),
    meta = list(id = PID, title = "PISCO"), eml_sites = data.frame(), bbox = NULL, n_rows = 5L, large_mb = 50, assume_mbps = 10,
    dwc_map = TaxaFetch:::.default_dwc_map))
  trust <- "data_url host is not a trusted DataONE/PASTA host"
  ok <- pv("https://cn.dataone.org/cn/v2/resolve/doi:10.6085/AA/PISCO_kelpforest_fish.1.11")
  expect_false(identical(ok$skip_reason[1], trust))
  expect_match(get("u", streamed), "^https://data.piscoweb.org/metacat/d1/mn/v2/object/")  # the member node was streamed
  expect_identical(pv("http://data.piscoweb.org/metacat/d1/mn/v2/object/x")$skip_reason[1], trust)
  expect_identical(pv("https://evil.example.org/data.csv")$skip_reason[1], trust)
})

# ---- 1.0 security hardening, fix 1 (Kevin 12-29 "1a"): every REDIRECT hop must pass the same trusted-host rule ----------
# Before: .d1_get() let curl follow redirects (httr2 default) and only the URL TaxaID asked for was checked, so a trusted host
# could hand the request on to any host. Now redirects are followed by hand, one hop at a time, and each Location must be
# https on a trusted host (.is_trusted_d1_url); the preview reader and the fixed-PASTA requests check the FINAL url.
# Offline: httr2's req_perform / req_perform_stream are mocked; the trusted set is planted (no registry read).
.plant_hosts <- function() assign("hosts", c("pasta.lternet.edu", "pasta.edirepository.org", "cn.dataone.org", "data.piscoweb.org"),
                                  envir = TaxaFetch:::.d1_state)
MN <- "https://data.piscoweb.org/metacat/d1/mn/v2/object/x"
.redirector <- function(seen, to) function(req, ...) {
  seen$u <- c(seen$u, req$url); seen$follow <- c(seen$follow, list(req$options$followlocation))
  if (identical(req$url, MN)) return(httr2::response(302L, url = req$url, headers = list(Location = to), body = raw(0)))
  httr2::response(200L, url = req$url, headers = list(`Content-Type` = "text/csv"), body = charToRaw("a,b\n1,2\n"))
}

test_that("PLANTED sec-1: a redirect to an untrusted host (or to http) is refused, and that host is never requested", {
  .reset(); on.exit(.reset(), add = TRUE); .plant_hosts()
  for (to in c("https://evil.example.org/stolen.csv", "http://data.piscoweb.org/metacat/d1/mn/v2/object/y")) {
    seen <- new.env(); seen$u <- character(0); seen$follow <- list()
    local_mocked_bindings(req_perform = .redirector(seen, to), .package = "httr2")
    expect_message(r <- TaxaFetch:::.d1_get(MN), "redirected to .*not https on a trusted DataONE/PASTA host")
    expect_null(r)
    expect_identical(seen$u, MN)                                   # the Location was never requested
    expect_identical(as.integer(seen$follow[[1]]), 0L)            # curl itself never follows
    expect_null(suppressMessages(TaxaFetch:::.download_data_table(MN)))
  }
})

test_that("PLANTED sec-1: a redirect to a trusted host (absolute or relative Location) is followed and the table read", {
  .reset(); on.exit(.reset(), add = TRUE); .plant_hosts()
  for (case in list(c("https://pasta.lternet.edu/package/data/eml/a/1/1/abc", "https://pasta.lternet.edu/package/data/eml/a/1/1/abc"),
                    c("/metacat/d1/mn/v2/object/moved", "https://data.piscoweb.org/metacat/d1/mn/v2/object/moved"))) {
    seen <- new.env(); seen$u <- character(0); seen$follow <- list()
    local_mocked_bindings(req_perform = .redirector(seen, case[1]), .package = "httr2")
    r <- suppressMessages(TaxaFetch:::.d1_get(MN))
    expect_identical(r$status, 200L)
    expect_identical(r$body, "a,b\n1,2\n")
    expect_identical(seen$u, c(MN, case[2]))
    d <- suppressMessages(TaxaFetch:::.download_data_table(MN))
    expect_identical(nrow(d), 1L)
  }
})

test_that("PLANTED sec-1: a redirect loop stops after 5 hops; the trusted-host head read (Range) refuses an untrusted hop too", {
  .reset(); on.exit(.reset(), add = TRUE); .plant_hosts()
  n <- new.env(); n$k <- 0L
  local_mocked_bindings(req_perform = function(req, ...) { n$k <- n$k + 1L
    httr2::response(302L, url = req$url, headers = list(Location = MN), body = raw(0)) }, .package = "httr2")
  expect_message(r <- TaxaFetch:::.d1_get(MN), "more than 5 redirects")
  expect_null(r); expect_identical(n$k, 6L)
  seen <- new.env(); seen$u <- character(0)
  local_mocked_bindings(req_perform_stream = function(req, callback, ...) { seen$u <- c(seen$u, req$url)
    if (identical(req$url, MN)) return(httr2::response(302L, url = req$url, headers = list(Location = "https://evil.example.org/h"), body = raw(0)))
    callback(charToRaw("a,b\n1,2\n")); httr2::response(206L, url = req$url, body = raw(0)) }, .package = "httr2")
  expect_message(h <- TaxaFetch:::.d1_get(MN, range = 1024), "not https on a trusted DataONE/PASTA host")
  expect_null(h); expect_identical(seen$u, MN)
})

test_that("PLANTED sec-1: preview stream/HEAD and fixed-PASTA reads refuse a FINAL url on an untrusted host", {
  .reset(); on.exit(.reset(), add = TRUE); .plant_hosts()
  local_mocked_bindings(
    req_perform_stream = function(req, callback, ...) { callback(charToRaw("a,b\n1,2\n3,4\n"))
      httr2::response(200L, url = "https://evil.example.org/x", body = raw(0)) },
    req_perform = function(req, ...) httr2::response(200L, url = "https://evil.example.org/x",
                                                     headers = list(`Content-Length` = "1048576"), body = charToRaw("<eml/>")),
    .package = "httr2")
  expect_message(s <- TaxaFetch:::.stream_n_rows(MN, 5L), "not https on a trusted DataONE/PASTA host")
  expect_length(s$lines, 0L)
  expect_true(is.na(suppressMessages(TaxaFetch:::.get_content_length(MN))))
  # sec-fixes-2 item 1: fetch_dataone_eml() now goes through .d1_get() (curl follows no redirect, so a FINAL url cannot
  # differ from the one asked for); its redirect, cap and timeout checks are in test-pasta_fixed_reads_capped.R
})

test_that("sec-1 control: an un-redirected final url is used as before (no registry read)", {
  .reset(); on.exit(.reset(), add = TRUE)
  local_mocked_bindings(
    req_perform_stream = function(req, callback, ...) { callback(charToRaw("a,b\n1,2\n3,4\n")); httr2::response(200L, url = req$url, body = raw(0)) },
    req_perform = function(req, ...) httr2::response(200L, url = req$url, headers = list(`Content-Length` = "1048576"), body = charToRaw("<eml/>")),
    .package = "httr2")
  expect_identical(TaxaFetch:::.stream_n_rows(MN, 5L)$lines, c("a,b", "1,2", "3,4"))
  expect_equal(TaxaFetch:::.get_content_length(MN), 1)
  expect_identical(suppressMessages(TaxaFetch:::fetch_dataone_eml("knb-lter-sbc.17.18")), "<eml/>")
  expect_null(TaxaFetch:::.d1_state$hosts)   # no redirect -> the trust registry was never needed
})

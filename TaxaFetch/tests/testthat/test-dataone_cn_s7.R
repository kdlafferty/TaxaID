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

# sec-fixes-2 item 1 (Kevin "3y", 30 Dec 2026; audit r2 item 9): the four fixed PASTA reads -- the revision list
# (.resolve_pasta_id), the catalog Solr page (.pasta_solr_page), search_dataone()'s Solr query and fetch_dataone_eml() --
# go through .d1_get(), like every other DataONE read: a timeout, the byte cap (option TaxaFetch.d1_max_bytes, default
# 1 GiB) on Content-Length and on the bytes received, and redirects checked by hand (curl never follows one).
# Offline: httr2::req_perform is mocked. Planted-red at the tests-only commit: the old reads set no timeout and no cap.
.reset <- function() rm(list = ls(TaxaFetch:::.d1_state), envir = TaxaFetch:::.d1_state)
.plant_hosts <- function() assign("hosts", c("pasta.lternet.edu", "pasta.edirepository.org", "cn.dataone.org"),
                                  envir = TaxaFetch:::.d1_state)
SOLR_EMPTY <- "<resultset numFound=\"0\"></resultset>"
.reads <- list(
  revisions = list(call = function() TaxaFetch:::.resolve_pasta_id("knb-lter-sbc.17"), body = "16\n17\n18\n",
                   check = function(v) expect_identical(v, "knb-lter-sbc.17.18")),
  catalog = list(call = function() TaxaFetch:::.pasta_solr_page(0L, 10L, character(0)), body = SOLR_EMPTY,
                 check = function(v) expect_identical(v$n_found, 0L)),
  search = list(call = function() TaxaFetch::search_dataone(bbox = NULL, verbose = FALSE), body = SOLR_EMPTY,
                check = function(v) expect_identical(nrow(v), 0L)),
  eml = list(call = function() TaxaFetch:::fetch_dataone_eml("knb-lter-sbc.17.18"), body = "<eml/>",
             check = function(v) expect_identical(v, "<eml/>"))
)
.mock <- function(seen, body, status = 200L, headers = list()) function(req, ...) {
  seen$reqs <- c(seen$reqs, list(req))
  httr2::response(status, url = req$url, headers = c(list(`Content-Type` = "text/xml"), headers), body = charToRaw(body))
}
# runs f(); returns list(value, error, messages) without letting a message or an error escape
.run <- function(f) {
  msgs <- character(0)
  res <- tryCatch(withCallingHandlers(list(value = f(), error = NULL),
                                      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") }),
                  error = function(e) list(value = NULL, error = e))
  res$messages <- msgs
  res
}

test_that("PLANTED sec2-1: each fixed PASTA read sets a timeout and the byte cap, curl follows no redirect, and the body is read as before", {
  .reset(); on.exit(.reset(), add = TRUE)
  for (nm in names(.reads)) {
    r <- .reads[[nm]]
    seen <- new.env(); seen$reqs <- list()
    local_mocked_bindings(req_perform = .mock(seen, r$body), .package = "httr2")
    out <- .run(r$call)
    expect_null(out$error, label = paste(nm, "error"))
    r$check(out$value)
    expect_length(seen$reqs, 1L)
    req <- seen$reqs[[1L]]
    expect_true(is.numeric(req$options$timeout_ms) && isTRUE(req$options$timeout_ms > 0), label = paste(nm, "timeout_ms"))
    expect_equal(req$options$maxfilesize_large, 1024^3, label = paste(nm, "maxfilesize_large"))
    expect_identical(as.integer(req$options$followlocation), 0L, label = paste(nm, "followlocation"))
  }
  expect_null(TaxaFetch:::.d1_state$hosts)   # no redirect -> the trust registry was never read
})

test_that("PLANTED sec2-1: a body larger than the cap is refused (an error naming the cap), for each read", {
  .reset(); on.exit(.reset(), add = TRUE)
  old <- options(TaxaFetch.d1_max_bytes = 64); on.exit(options(old), add = TRUE)
  big <- list(revisions = paste(rep("17\n", 60), collapse = ""), catalog = paste0("<resultset numFound=\"0\">", strrep(" ", 200), "</resultset>"),
              search = paste0("<resultset numFound=\"0\">", strrep(" ", 200), "</resultset>"), eml = paste0("<eml>", strrep("x", 200), "</eml>"))
  for (nm in names(.reads)) {
    seen <- new.env(); seen$reqs <- list()
    local_mocked_bindings(req_perform = .mock(seen, big[[nm]]), .package = "httr2")
    out <- .run(.reads[[nm]]$call)
    expect_s3_class(out$error, "error")
    expect_match(conditionMessage(out$error), "larger than the download cap", label = paste(nm, "error text"))
  }
})

test_that("PLANTED sec2-1: a Content-Length over the cap is refused before the body is used, for each read", {
  .reset(); on.exit(.reset(), add = TRUE)
  for (nm in names(.reads)) {
    seen <- new.env(); seen$reqs <- list()
    local_mocked_bindings(req_perform = .mock(seen, .reads[[nm]]$body, headers = list(`Content-Length` = "2000000000")), .package = "httr2")
    out <- .run(.reads[[nm]]$call)
    expect_s3_class(out$error, "error")
    expect_match(conditionMessage(out$error), "larger than the download cap", label = paste(nm, "error text"))
  }
})

test_that("PLANTED sec2-1: a redirect to an untrusted host is refused and that host is never requested, for each read", {
  .reset(); on.exit(.reset(), add = TRUE); .plant_hosts()
  for (nm in names(.reads)) {
    seen <- new.env(); seen$u <- character(0)
    local_mocked_bindings(req_perform = function(req, ...) {
      seen$u <- c(seen$u, req$url)
      if (grepl("^https://pasta\\.lternet\\.edu/", req$url)) {
        return(httr2::response(302L, url = req$url, headers = list(Location = "https://evil.example.org/x"), body = raw(0)))
      }
      httr2::response(200L, url = req$url, body = charToRaw(.reads[[nm]]$body))
    }, .package = "httr2")
    out <- .run(.reads[[nm]]$call)
    expect_s3_class(out$error, "error")
    expect_match(conditionMessage(out$error), "not https on a trusted DataONE/PASTA host", label = paste(nm, "error text"))
    expect_false(any(grepl("evil.example.org", seen$u)), label = paste(nm, "untrusted host requested"))
  }
})

test_that("sec2-1 control: an HTTP error status is still an error, for each read", {
  .reset(); on.exit(.reset(), add = TRUE)
  for (nm in names(.reads)) {
    seen <- new.env(); seen$reqs <- list()
    local_mocked_bindings(req_perform = .mock(seen, "", status = 500L), .package = "httr2")
    out <- .run(.reads[[nm]]$call)
    expect_s3_class(out$error, "error")
    expect_match(conditionMessage(out$error), "HTTP 500", label = paste(nm, "error text"))
  }
})

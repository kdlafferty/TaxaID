# S7 encoding fix (12-16, Mugu-on-COL arm B): PISCO's swath, upc and fish tables are text/csv with NO charset and are not valid
# UTF-8 (a single Windows-1252 byte in a free-text notes field, the first one ~6 MB in): httr2::resp_body_string() then returns
# NA WITHOUT an error, .d1_get() handed NA on, and the relational reader left the tables out ("Could not read first line", or
# silently). Now the body is decoded from RAW: valid UTF-8 as is, otherwise Windows-1252 -> UTF-8 (counted, one message), never
# NA; and a relational fetch reads only the tables it needs. Planted bytes are real-shaped (the PISCO fish header, a CRLF row, a
# 0x92 apostrophe in notes); no person data. Offline: httr2's req_perform is mocked to return the bytes.
.crlf <- function(...) paste0(paste(c(...), collapse = "\r\n"), "\r\n")
HDR <- '"campus","method","survey_year","year","month","day","site","zone","level","transect","classcode","count","notes"'
ROW_OK <- '"UCSC","SBTL_FISH_PISCO",1999,1999,9,7,"HOPKINS_DC","INNER","BOT",1,"SMYS",3,NA'
ROW_92 <- c(charToRaw('"UCSC","SBTL_FISH_PISCO",1999,1999,9,7,"HOPKINS_DC","INNER","BOT",2,"OYT",1,"DOESN'), as.raw(0x92),
            charToRaw('T ADD UP"'))
body_bytes <- function() c(charToRaw(.crlf(HDR, ROW_OK)), ROW_92, charToRaw("\r\n"))

test_that("PLANTED: raw bytes that are not UTF-8 decode as Windows-1252 (0x92 -> U+2019), never NA; valid UTF-8 is unchanged", {
  raw <- body_bytes()
  expect_false(validUTF8(rawToChar(raw)))
  s <- suppressMessages(TaxaFetch:::.d1_decode_body(raw))
  expect_false(is.na(s)); expect_true(validUTF8(s))
  expect_true(grepl("DOESN’T ADD UP", s, fixed = TRUE))
  expect_message(TaxaFetch:::.d1_decode_body(raw), "not valid UTF-8.*Windows-1252")
  ok <- charToRaw(.crlf(HDR, ROW_OK))
  expect_identical(TaxaFetch:::.d1_decode_body(ok), rawToChar(ok))
  expect_no_message(TaxaFetch:::.d1_decode_body(ok))
  expect_identical(TaxaFetch:::.d1_decode_body(raw(0)), "")
})

test_that("REGRESSION: httr2's resp_body_string() gives NA on these bytes (the silent failure the fix replaces)", {
  resp <- httr2::response(status_code = 200L, headers = list(`Content-Type` = "text/csv"), body = body_bytes())
  expect_true(is.na(suppressWarnings(httr2::resp_body_string(resp))))
})

test_that(".d1_get() returns the decoded body for a non-UTF-8 text/csv answer, and .download_data_table() reads every row", {
  local_mocked_bindings(req_perform = function(req, ...) httr2::response(status_code = 200L, url = req$url,
                                                                       headers = list(`Content-Type` = "text/csv"), body = body_bytes()),
                        .package = "httr2")
  r <- suppressMessages(TaxaFetch:::.d1_get("https://data.piscoweb.org/metacat/d1/mn/v2/object/x"))
  expect_identical(r$status, 200L)
  expect_false(is.na(r$body)); expect_true(validUTF8(r$body))
  local_mocked_bindings(.d1_data_urls = function(url) url, .is_trusted_d1_url = function(url) TRUE)
  d <- suppressMessages(TaxaFetch:::.download_data_table("https://data.piscoweb.org/metacat/d1/mn/v2/object/x",
                                                         col_types = readr::cols(.default = readr::col_character())))
  expect_identical(nrow(d), 2L)
  expect_identical(d$classcode, c("SMYS", "OYT"))
  expect_identical(d$notes[2], "DOESN’T ADD UP")
})

test_that("GUARD: an NA body (any other route) is reported and skipped by name, never parsed", {
  local_mocked_bindings(.d1_data_urls = function(url) url, .is_trusted_d1_url = function(url) TRUE,
                        .d1_get = function(url, ...) list(status = 200L, body = NA_character_))
  expect_message(d <- TaxaFetch:::.download_data_table("https://x.org/a"), "body could not be decoded")
  expect_null(d)
})

# ---- 1.0 security hardening, fix 2 (Kevin 12-29 "1a"): a byte cap on a full DataONE table download -----------------------
# Before: a full table had a timeout but no size cap (only the Range head read was bounded). Now every non-Range .d1_get()
# is capped at getOption("TaxaFetch.d1_max_bytes", 1 GiB): curl is told the cap (maxfilesize_large, so a real transfer
# stops), and the Content-Length header and the bytes actually received are both checked before the body is used.
.cap_mock <- function(seen, body, headers = list(`Content-Type` = "text/csv")) function(req, ...) {
  seen$cap <- req$options$maxfilesize_large
  httr2::response(status_code = 200L, url = req$url, headers = headers, body = body)
}

test_that("PLANTED sec-2: a body over the byte cap is refused (received bytes, or Content-Length); one at the cap is read", {
  op <- options(TaxaFetch.d1_max_bytes = 64); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.d1_data_urls = function(url) url, .is_trusted_d1_url = function(url) TRUE)
  seen <- new.env()
  big <- charToRaw(paste0("a,b\n", strrep("1,2\n", 40)))            # 164 bytes
  local_mocked_bindings(req_perform = .cap_mock(seen, big), .package = "httr2")
  expect_message(r <- TaxaFetch:::.d1_get("https://data.piscoweb.org/big"), "larger than the download cap")
  expect_null(r)
  expect_equal(as.numeric(seen$cap), 64)                             # curl is told the cap too
  expect_null(suppressMessages(TaxaFetch:::.download_data_table("https://data.piscoweb.org/big")))
  # a Content-Length over the cap is refused even when the (mocked) body is small
  local_mocked_bindings(req_perform = .cap_mock(seen, charToRaw("a,b\n1,2\n"),
                                                list(`Content-Type` = "text/csv", `Content-Length` = "1000000000000")), .package = "httr2")
  expect_message(r <- TaxaFetch:::.d1_get("https://data.piscoweb.org/claims-big"), "larger than the download cap")
  expect_null(r)
  # exactly at the cap: read
  at <- charToRaw(paste0("a,b\n", strrep("1,2\n", 15)))              # 64 bytes
  expect_length(at, 64L)
  local_mocked_bindings(req_perform = .cap_mock(seen, at), .package = "httr2")
  d <- suppressMessages(TaxaFetch:::.download_data_table("https://data.piscoweb.org/at"))
  expect_identical(nrow(d), 15L)
})

test_that("PLANTED sec-2: curl's own size refusal is reported as the cap, not as a bare HTTP error", {
  local_mocked_bindings(req_perform = function(req, ...)
    stop("Failed to perform HTTP request.\nCaused by error in `curl::curl_fetch_memory()`:\n! Maximum file size exceeded"),
    .package = "httr2")
  expect_message(r <- TaxaFetch:::.d1_get("https://data.piscoweb.org/big"), "larger than the download cap")
  expect_null(r)
})

test_that("sec-2: the default cap is 1 GiB (no real table near it), the Range head read is not capped, a bad option is an error", {
  op <- options(TaxaFetch.d1_max_bytes = NULL); on.exit(options(op), add = TRUE)
  expect_identical(TaxaFetch:::.d1_max_bytes(), 1024^3)
  options(TaxaFetch.d1_max_bytes = -1)
  expect_error(TaxaFetch:::.d1_max_bytes(), "TaxaFetch.d1_max_bytes")
  options(TaxaFetch.d1_max_bytes = "lots")
  expect_error(TaxaFetch:::.d1_max_bytes(), "TaxaFetch.d1_max_bytes")
  options(TaxaFetch.d1_max_bytes = 8)
  seen <- new.env()
  local_mocked_bindings(req_perform_stream = function(req, callback, ...) { seen$cap <- req$options$maxfilesize_large
    callback(charToRaw("a,b\n1,2\n3,4\n")); httr2::response(206L, url = req$url, body = raw(0)) }, .package = "httr2")
  h <- TaxaFetch:::.d1_get("https://data.piscoweb.org/head", range = 1024)
  expect_identical(h$status, 206L); expect_identical(h$body, "a,b\n1,2\n3,4\n"); expect_null(seen$cap)
})

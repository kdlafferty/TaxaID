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

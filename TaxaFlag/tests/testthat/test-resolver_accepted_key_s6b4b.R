# S6b step 4b (12-16): the review gadget's name resolver maps a synonym's ACCEPTED taxon. Its GBIF JSON is read directly:
# v1 /species/match under the Backbone, v2 /species/match under COL. Bodies are the real V16 records (Sardinops caeruleus).
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
.v1_syn <- list(usageKey = 2412589L, acceptedUsageKey = 2412583L, status = "SYNONYM", matchType = "FUZZY", rank = "SPECIES")
.v1_acc <- list(usageKey = 2412583L, status = "ACCEPTED", matchType = "EXACT", rank = "SPECIES")
.v2_syn <- list(usage = list(key = "79ML4", status = "SYNONYM", rank = "SPECIES"), acceptedUsage = list(key = "6XMKV"),
                diagnostics = list(matchType = "EXACT"), synonym = TRUE)
.v2_acc <- list(usage = list(key = "6XMKV", status = "ACCEPTED", rank = "SPECIES"), diagnostics = list(matchType = "EXACT"))
.mock_json <- function(body, env) {
  testthat::local_mocked_bindings(
    req_perform = function(req, ...) { env$url <- req$url; structure(list(), class = "httr2_response") },
    resp_body_json = function(resp, ...) body,
    .package = "httr2", .env = parent.frame())
}

test_that("PLANTED v1 (Backbone): a synonym resolves to its accepted key (fb2d3040 returned 2412589); accepted unchanged", {
  op <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op), add = TRUE, after = FALSE)
  e <- new.env()
  .mock_json(.v1_syn, e)
  expect_identical(TaxaFlag:::.resolve_gbif_taxon_key("Sardinops caerulea"), "2412583")
  expect_match(e$url, "/v1/species/match", fixed = TRUE)
  .mock_json(.v1_acc, e)
  expect_identical(TaxaFlag:::.resolve_gbif_taxon_key("Sardinops sagax"), "2412583")
})

test_that("PLANTED v2 (COL): a synonym resolves to its accepted id (fb2d3040 returned 79ML4); accepted unchanged", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  e <- new.env()
  .mock_json(.v2_syn, e)
  expect_identical(TaxaFlag:::.resolve_gbif_taxon_key("Sardinops caeruleus"), "6XMKV")
  expect_match(e$url, "/v2/species/match", fixed = TRUE)
  .mock_json(.v2_acc, e)
  expect_identical(TaxaFlag:::.resolve_gbif_taxon_key("Sardinops sagax"), "6XMKV")
})

test_that("no match (no usage key) is NA", {
  op <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op), add = TRUE, after = FALSE)
  e <- new.env()
  .mock_json(list(matchType = "NONE"), e)
  expect_identical(TaxaFlag:::.resolve_gbif_taxon_key("Nonesuch"), NA_character_)
})

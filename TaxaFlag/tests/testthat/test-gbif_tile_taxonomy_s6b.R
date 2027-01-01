# S6b step 2 (12-16): GBIF map tiles read a key against the Backbone unless the URL names the taxonomy (a COL key
# alone returns HTTP 204 = an "empty" tile, measured). Every tile URL carries checklistKey = session taxonomy.
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"

test_that("tile URLs (range check and gadget) carry the session taxonomy: Backbone by default", {
  op <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op), add = TRUE, after = FALSE)
  u <- TaxaFlag:::.gbif_tile_alpha_url("https://api.gbif.org/v2/map/occurrence/density", 6L, 10L, 20L, "2333923")
  expect_match(u, "taxonKey=2333923&checklistKey=d7dddbf4-2cf0-4f39-9b2a-bb099caae36c", fixed = TRUE)
  g <- TaxaFlag:::.gbif_tile_url("2333923", "classic.point", NULL, NULL)
  expect_match(g, paste0("checklistKey=", BB), fixed = TRUE)
})

test_that("under COL the URLs carry COL (the mocked fetch sees the session taxonomy)", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  expect_match(TaxaFlag:::.gbif_tile_url("3TMSV", "classic.point", NULL, NULL), paste0("taxonKey=3TMSV&checklistKey=", COL), fixed = TRUE)
  seen <- new.env()
  testthat::local_mocked_bindings(.fetch_gbif_tile_alpha = function(base_url, zoom, x, y, taxon_key, tile_size, taxonomy, ...) {
    seen$url <- TaxaFlag:::.gbif_tile_alpha_url(base_url, zoom, x, y, taxon_key, taxonomy)
    matrix(0, tile_size, tile_size)
  })
  check_gbif_tile_range(taxon_key = "3TMSV", query_lat = 34, query_lon = -119, zoom = 2L, escalate = FALSE)
  expect_match(seen$url, paste0("taxonKey=3TMSV&checklistKey=", COL), fixed = TRUE)
})

test_that("keys: character or Backbone number accepted; a number under COL and a wrong shape are refused", {
  op <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op), add = TRUE, after = FALSE)
  expect_identical(TaxaFlag:::.flag_gbif_key(2333923), "2333923")
  expect_identical(TaxaFlag:::.flag_gbif_key("2333923"), "2333923")
  expect_error(TaxaFlag:::.flag_gbif_key("3TMSV"), "GBIF Backbone")
  expect_error(TaxaFlag:::.flag_gbif_key(NA), "single non-NA")
  options(TaxaID.gbif_taxonomy = COL)
  expect_identical(TaxaFlag:::.flag_gbif_key("3TMSV"), "3TMSV")
  expect_error(TaxaFlag:::.flag_gbif_key(2333923), "numeric taxon_key")
  expect_error(TaxaFlag:::.flag_gbif_key("2333923"), "Catalogue of Life") # PLANTED: Backbone key as text under COL
})

test_that("the tile cache key carries the taxonomy (a Backbone entry is never served under COL)", {
  a <- TaxaFlag:::.tile_cache_key("123", 34, -119, 512L, 6L, TRUE, 0L, "u", taxonomy = BB)
  b <- TaxaFlag:::.tile_cache_key("123", 34, -119, 512L, 6L, TRUE, 0L, "u", taxonomy = COL)
  expect_false(identical(a, b))
  expect_match(a, "^v2\\|")
})

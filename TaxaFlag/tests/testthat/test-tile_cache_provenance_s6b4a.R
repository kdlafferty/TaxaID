# S6b step 4a (12-16): a cached tile-range verdict records its key provenance; under COL a verdict from another
# release, or with no record, is a miss. Under the Backbone a verdict written before records existed stays a hit.
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
R8 <- list(key = "316165", alias = "COL26.8 XR", version = "2026-08-26", doi = "10.48580/dgyy9")
R11 <- list(key = "317037", alias = "COL26.11 XR", version = "2026-11-26", doi = "10.48580/xxxxx")

test_that("tile cache (snapshot): another COL release is used with a warning; no record is a miss under COL; old Backbone entries hit", {
  d <- tempfile("tile_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  e <- TaxaTools:::.key_prov_state; rm(list = ls(e), envir = e); on.exit(rm(list = ls(e), envir = e), add = TRUE)
  rel <- new.env(); rel$r <- R8
  testthat::local_mocked_bindings(taxaid_col_release = function() rel$r, .package = "TaxaTools")
  n <- new.env(); n$calls <- 0L
  testthat::local_mocked_bindings(.fetch_gbif_tile_alpha = function(base_url, zoom, x, y, taxon_key, tile_size, taxonomy, ...) {
    n$calls <- n$calls + 1L
    matrix(0, tile_size, tile_size)
  })
  run <- function(key) check_gbif_tile_range(taxon_key = key, query_lat = 34, query_lon = -119, zoom = 2L,
                                             escalate = FALSE, cache_dir = d)
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  run("3TMSV"); c1 <- n$calls
  f <- list.files(d, pattern = "_tile_range\\.rds$", full.names = TRUE)
  expect_length(f, 1L)
  expect_identical(readRDS(f)$provenance, list(key_taxonomy = COL, col_release = R8))
  run("3TMSV"); expect_identical(n$calls, c1) # hit
  rel$r <- R11 # PLANTED: another release -> reused, with a classed warning
  expect_warning(run("3TMSV"), class = "taxaid_gbif_key_release_changed"); expect_identical(n$calls, c1)
  c2 <- n$calls
  x <- readRDS(f); x$provenance <- NULL; saveRDS(x, f) # PLANTED: no record = Backbone -> miss under COL
  run("3TMSV"); expect_gt(n$calls, c2)
  options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c")
  run("2333923"); c3 <- n$calls
  fb <- setdiff(list.files(d, pattern = "_tile_range\\.rds$", full.names = TRUE), f)
  expect_identical(readRDS(fb)$provenance, list(key_taxonomy = BB))
  x <- readRDS(fb); x$provenance <- NULL; saveRDS(x, fb) # an entry from before 4a
  run("2333923"); expect_identical(n$calls, c3) # still a hit under the Backbone
})

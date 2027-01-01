# S6b step 6.3 (12-16): under COL no Backbone nubKey path is reachable from get_keys_from_context(): rgbif::name_lookup (whose
# nubKeys are Backbone keys) must never be called, on a cache miss, a HIGHERRANK recovery, a failed recovery, or a cache hit.
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
R8 <- list(key = "316165", alias = "COL26.8 XR", version = "2026-08-26", doi = "10.48580/dgyy9")
.tx <- function() data.frame(kingdom = "Animalia", phylum = "Chordata", class = "Teleostei", order = "Perciformes",
                             family = "Cottidae", genus = NA_character_, species = NA_character_, stringsAsFactors = FALSE)

test_that("COL: HIGHERRANK recovery, failed recovery and cache hit never reach rgbif::name_lookup", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  d <- tempfile("gkfc_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  local_mocked_bindings(taxaid_col_release = function() R8, .package = "TaxaTools")
  local_mocked_bindings(
    name_backbone = function(...) data.frame(usageKey = "N", matchType = "HIGHERRANK", rank = "KINGDOM", stringsAsFactors = FALSE),
    name_lookup = function(...) stop("rgbif name_lookup (Backbone nubKey) reached under COL"),
    .package = "rgbif")
  st <- new.env(); st$fail <- TRUE
  local_mocked_bindings(taxaid_col_search = function(q, rank = NULL, limit = 20L) {
    if (st$fail) stop(structure(class = c("taxaid_col_api_error", "error", "condition"), list(message = "HTTP 503", call = NULL)))
    list(result = tibble::tibble(id = "KV2G7", accepted_id = "KV2G7", name = "Cottidae", rank = "FAMILY", status = "ACCEPTED",
                                 kingdom = "Animalia"), meta = tibble::tibble(total = 1L, offset = 0L, limit = 20L))
  }, .package = "TaxaTools")
  # failed recovery: a warning, the HIGHERRANK row, no name_lookup
  out1 <- suppressMessages(suppressWarnings(get_keys_from_context(.tx(), cache_dir = d)))
  expect_identical(out1$matchType, "HIGHERRANK")
  # recovery: LOOKUP_RECOVERED from ChecklistBank, no name_lookup
  st$fail <- FALSE
  out2 <- suppressMessages(get_keys_from_context(.tx(), cache_dir = d))
  expect_identical(out2$matchType, "LOOKUP_RECOVERED"); expect_identical(out2$usageKey, "KV2G7")
  # cache hit: served, no request at all
  local_mocked_bindings(name_backbone = function(...) stop("no request on a cache hit"), .package = "rgbif")
  out3 <- suppressMessages(get_keys_from_context(.tx(), cache_dir = d))
  expect_identical(out3$usageKey, "KV2G7")
})

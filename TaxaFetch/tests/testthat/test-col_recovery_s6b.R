# S6b step 3 (12-16): name matching uses the session taxonomy; under COL the HIGHERRANK recovery votes over ChecklistBank
# usages (TaxaTools::taxaid_col_search) instead of rgbif::name_lookup (Backbone-only). Offline: all network mocked.
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
.tx <- function() data.frame(kingdom = "Animalia", phylum = "Chordata", class = "Teleostei", order = "Perciformes",
                             family = "Cottidae", genus = NA_character_, species = NA_character_, stringsAsFactors = FALSE)

test_that("ARRIVAL: name_backbone receives the session taxonomy (COL), and a COL key comes back as character", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  seen <- new.env()
  local_mocked_bindings(name_backbone = function(...) { seen$ck <- list(...)$checklistKey
    data.frame(usageKey = "KV2G7", matchType = "EXACT", rank = "FAMILY", stringsAsFactors = FALSE) }, .package = "rgbif")
  out <- suppressMessages(get_keys_from_context(.tx(), cache_dir = NULL))
  expect_identical(seen$ck, COL)
  expect_identical(out$usageKey, "KV2G7")
})

test_that("under the Backbone the request still names the Backbone (unchanged default)", {
  op <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op), add = TRUE, after = FALSE)
  seen <- new.env()
  local_mocked_bindings(name_backbone = function(...) { seen$ck <- list(...)$checklistKey
    data.frame(usageKey = 4269L, matchType = "EXACT", rank = "FAMILY", stringsAsFactors = FALSE) }, .package = "rgbif")
  out <- suppressMessages(get_keys_from_context(.tx(), cache_dir = NULL))
  expect_identical(seen$ck, BB)
  expect_identical(out$usageKey, "4269")
})

test_that("COL HIGHERRANK recovery: ChecklistBank vote (synonyms vote for the accepted id); rgbif name_lookup never called", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  local_mocked_bindings(
    name_backbone = function(...) data.frame(usageKey = "N", matchType = "HIGHERRANK", rank = "KINGDOM", stringsAsFactors = FALSE),
    name_lookup = function(...) stop("rgbif name_lookup must not be used under COL"),
    .package = "rgbif")
  local_mocked_bindings(taxaid_col_search = function(q, rank = NULL, limit = 20L) {
    expect_identical(q, "Cottidae"); expect_identical(rank, "family")
    list(result = tibble::tibble(id = c("KV2G7", "S1", "X9"), accepted_id = c("KV2G7", "KV2G7", "X9"),
                                 name = "Cottidae", rank = "FAMILY", status = c("ACCEPTED", "SYNONYM", "ACCEPTED"),
                                 kingdom = c("Animalia", "Animalia", "Plantae")),
         meta = tibble::tibble(total = 3L, offset = 0L, limit = 20L))
  }, .package = "TaxaTools")
  out <- suppressMessages(get_keys_from_context(.tx(), cache_dir = NULL))
  expect_identical(out$matchType, "LOOKUP_RECOVERED")
  expect_identical(out$usageKey, "KV2G7") # 2 votes (accepted + its synonym), kingdom-narrowed to Animalia
})

test_that("the name-match cache separates taxonomies (the request, incl. checklistKey, is the cache key)", {
  d <- tempfile("gkfc_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  local_mocked_bindings(taxaid_col_release = function() list(key = "316165", alias = "COL26.8 XR", version = "2026-08-26",
                                                             doi = "10.48580/dgyy9"), .package = "TaxaTools") # offline (S6b 4a writes it)
  local_mocked_bindings(name_backbone = function(...) {
    ck <- list(...)$checklistKey
    data.frame(usageKey = if (identical(ck, BB)) 4269L else "KV2G7", matchType = "EXACT", rank = "FAMILY", stringsAsFactors = FALSE)
  }, .package = "rgbif")
  op <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op), add = TRUE, after = FALSE)
  a <- suppressMessages(get_keys_from_context(.tx(), cache_dir = d))
  options(TaxaID.gbif_taxonomy = COL)
  b <- suppressMessages(get_keys_from_context(.tx(), cache_dir = d))
  expect_identical(a$usageKey, "4269"); expect_identical(b$usageKey, "KV2G7") # never the Backbone row under COL
  expect_length(list.files(d, pattern = "_gbif_keys\\.rds$"), 2L)
})

# S6b step 4b (12-16): get_keys_from_context()'s usageKey is the ACCEPTED key; the key GBIF matched is verbatim_usageKey,
# the LAST column. Records are shaped as rgbif returns them: Backbone v1 (rgbif 3.8.5) and the COL v2 match flattened by
# rgbif 3.9.0's process_name_backbone_output() (usage.key -> usageKey, acceptedUsage.key -> acceptedUsageKey, status kept;
# probe 12-16). Keys are the real V16 records for Sardinops caeruleus. Offline.
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
.sp <- function(name) data.frame(kingdom = "Animalia", family = "Clupeidae", species = name, stringsAsFactors = FALSE)
.bb_rec <- list(
  "Sardinops caerulea" = list(usageKey = 2412589L, acceptedUsageKey = 2412583L, matchType = "FUZZY", rank = "SPECIES",
                              status = "SYNONYM", species = "Sardinops sagax", speciesKey = 2412583L),
  "Sardinops sagax" = list(usageKey = 2412583L, matchType = "EXACT", rank = "SPECIES", status = "ACCEPTED", speciesKey = 2412583L),
  "Sardinops dubius" = list(usageKey = 9999001L, matchType = "EXACT", rank = "SPECIES", status = "DOUBTFUL", # planted key
                            acceptedUsageKey = 9999001L))
.col_rec <- list(
  "Sardinops caeruleus" = data.frame(usageKey = "79ML4", scientificName = "Sardinops caeruleus (Girard, 1854)", rank = "SPECIES",
                                     status = "SYNONYM", acceptedUsageKey = "6XMKV",
                                     acceptedScientificName = "Sardinops sagax (Jenyns, 1842)", matchType = "EXACT",
                                     stringsAsFactors = FALSE),
  "Sardinops sagax" = data.frame(usageKey = "6XMKV", scientificName = "Sardinops sagax (Jenyns, 1842)", rank = "SPECIES",
                                 status = "ACCEPTED", matchType = "EXACT", stringsAsFactors = FALSE))

test_that("PLANTED Backbone synonym: usageKey = accepted, verbatim_usageKey = own and LAST (fb2d3040 returned the own key)", {
  op <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op), add = TRUE, after = FALSE)
  local_mocked_bindings(name_backbone = function(name, ...) .bb_rec[[name]], .package = "rgbif")
  out <- suppressMessages(get_keys_from_context(.sp(c("Sardinops caerulea", "Sardinops sagax", "Sardinops dubius"))))
  expect_identical(out$usageKey, c("2412583", "2412583", "9999001"))
  expect_identical(out$verbatim_usageKey, c("2412589", "2412583", "9999001")) # ACCEPTED/DOUBTFUL: verbatim == usageKey
  expect_identical(utils::tail(names(out), 1L), "verbatim_usageKey")
  out_k <- suppressMessages(get_keys_from_context(.sp("Sardinops caerulea"), return_keys = TRUE))
  expect_identical(utils::tail(names(out_k), 1L), "verbatim_usageKey") # last even after the gbif_ columns
  expect_identical(out_k$usageKey, "2412583")
})

test_that("PLANTED COL synonym (rgbif 3.9.0 v2 shape): usageKey = 6XMKV, verbatim_usageKey = 79ML4", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  local_mocked_bindings(name_backbone = function(name, ...) .col_rec[[name]], .package = "rgbif")
  out <- suppressMessages(get_keys_from_context(.sp(c("Sardinops caeruleus", "Sardinops sagax"))))
  expect_identical(out$usageKey, c("6XMKV", "6XMKV"))
  expect_identical(out$verbatim_usageKey, c("79ML4", "6XMKV"))
})

test_that("NO_DATA and ERROR rows carry verbatim_usageKey NA; a synonym with no accepted key warns and keeps its own", {
  op <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op), add = TRUE, after = FALSE)
  local_mocked_bindings(name_backbone = function(name, ...) {
    if (name == "Failname") stop("HTTP 503")
    list(usageKey = 2412589L, matchType = "EXACT", rank = "SPECIES", status = "SYNONYM")
  }, .package = "rgbif")
  out <- suppressMessages(suppressWarnings(get_keys_from_context(data.frame(species = c("Failname", NA), stringsAsFactors = FALSE))))
  expect_true(all(is.na(out$verbatim_usageKey)))
  expect_warning(o2 <- suppressMessages(get_keys_from_context(.sp("Sardinops caerulea"))), class = "taxaid_gbif_synonym_no_accepted")
  expect_identical(o2$usageKey, "2412589")
})

test_that("the name-match cache is v2: a v1 row (which may hold a synonym's own key) is re-resolved", {
  d <- tempfile("gkfc_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  op <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op), add = TRUE, after = FALSE)
  n <- new.env(); n$calls <- 0L
  local_mocked_bindings(name_backbone = function(name, ...) { n$calls <- n$calls + 1L; .bb_rec[[name]] }, .package = "rgbif")
  suppressMessages(get_keys_from_context(.sp("Sardinops caerulea"), cache_dir = d))
  f <- list.files(d, pattern = "_gbif_keys\\.rds$", full.names = TRUE)
  expect_identical(readRDS(f)$key$version, "get_keys_from_context_v2")
  expect_identical(readRDS(f)$row$usageKey, "2412583")
})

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

# rc4 (12-31): a COL (v2) match record has no `synonym` field, so gbif_synonym came back NA for EVERY COL row (CI COL pool: 0 of
# 14,197 binomials flagged, 905 with status SYNONYM/AMBIGUOUS_SYNONYM/MISAPPLIED; the CI v8 relabel rule read the flag and relabelled
# nothing). gbif_synonym is now taken from gbif_status where the record carries no flag, on fresh AND cached rows.
.col_flag_rec <- list(
  "Oxyjulis californica" = data.frame(usageKey = "3JBQL", rank = "SPECIES", status = "SYNONYM", acceptedUsageKey = "3JBQM", matchType = "EXACT", stringsAsFactors = FALSE),
  "Halichoeres californicus" = data.frame(usageKey = "3JBQM", rank = "SPECIES", status = "ACCEPTED", matchType = "EXACT", stringsAsFactors = FALSE),
  "Tedania" = data.frame(usageKey = "BDYF9", rank = "GENUS", status = "AMBIGUOUS_SYNONYM", acceptedUsageKey = "85KWW", matchType = "EXACT", stringsAsFactors = FALSE),
  "Sardinops sagax" = data.frame(usageKey = "6XMKV", rank = "SPECIES", status = "PROVISIONALLY_ACCEPTED", matchType = "EXACT", stringsAsFactors = FALSE))
.col_names <- c("Oxyjulis californica", "Halichoeres californicus", "Sardinops sagax")

test_that("PLANTED COL record without a synonym field: gbif_synonym follows gbif_status (was NA for every COL row)", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  local_mocked_bindings(name_backbone = function(name, ...) .col_flag_rec[[name]], .package = "rgbif")
  out <- suppressMessages(get_keys_from_context(.sp(.col_names), return_keys = TRUE))
  expect_identical(out$gbif_status, c("SYNONYM", "ACCEPTED", "PROVISIONALLY_ACCEPTED"))
  expect_identical(out$gbif_synonym, c(TRUE, FALSE, FALSE))
  g <- suppressMessages(get_keys_from_context(data.frame(kingdom = "Animalia", genus = "Tedania", stringsAsFactors = FALSE), return_keys = TRUE))
  expect_identical(g$gbif_synonym, TRUE)                              # AMBIGUOUS_SYNONYM is a synonym
})

test_that("a record's OWN synonym flag is kept, never overwritten from status; no status and no flag stays NA", {
  op <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op), add = TRUE, after = FALSE)
  local_mocked_bindings(name_backbone = function(name, ...) switch(name,
    "Own flag" = list(usageKey = 1L, matchType = "EXACT", rank = "SPECIES", status = "SYNONYM", acceptedUsageKey = 2L, synonym = FALSE),
    "No status" = list(usageKey = 3L, matchType = "EXACT", rank = "SPECIES")), .package = "rgbif")
  out <- suppressMessages(get_keys_from_context(.sp(c("Own flag", "No status")), return_keys = TRUE))
  expect_identical(out$gbif_synonym, c(FALSE, NA))
})

test_that("a CACHED COL row written without the flag (rc3) is read back with gbif_synonym from status, with no new request", {
  d <- tempfile("gkfc_flag_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  n <- new.env(); n$calls <- 0L
  local_mocked_bindings(name_backbone = function(name, ...) { n$calls <- n$calls + 1L; .col_flag_rec[[name]] }, .package = "rgbif")
  suppressMessages(get_keys_from_context(.sp("Oxyjulis californica"), return_keys = TRUE, cache_dir = d))
  f <- list.files(d, pattern = "_gbif_keys\\.rds$", full.names = TRUE); expect_length(f, 1L)
  x <- readRDS(f); x$row$gbif_synonym <- NA; saveRDS(x, f)             # the row exactly as rc3 cached it
  out <- suppressMessages(get_keys_from_context(.sp("Oxyjulis californica"), return_keys = TRUE, cache_dir = d))
  expect_identical(n$calls, 1L)                                       # served from the cache
  expect_identical(out$gbif_synonym, TRUE)
})

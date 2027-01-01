# S6b step 4b (12-16): a synonym's OWN key retrieves only the records filed under the synonym (V16: Sardinops caeruleus
# Backbone 2412589 = 519 records vs accepted 2412583 = 201,197; COL 79ML4 = 362 vs 6XMKV = 201,050), so TaxaID uses the
# ACCEPTED key for synonyms and misapplied names. Keys and statuses below are the real V16 records unless marked planted.
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
ak <- function(...) taxaid_gbif_accepted_key(...)

test_that("vectorised over mixed rows: SYNONYM -> accepted; ACCEPTED and DOUBTFUL keep their own; NA key stays NA", {
  withr::local_options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c")
  out <- ak(c("2412589", "2412583", "777", NA, "888"),
            c("2412583", NA, "999", NA, "888"),
            c("SYNONYM", "ACCEPTED", "DOUBTFUL", NA, "ACCEPTED"))
  expect_identical(out, c("2412583", "2412583", "777", NA, "888"))
})

test_that("PINNED: the full GBIF Backbone status list (and COL's) maps as documented", {
  withr::local_options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c")
  to_acc <- c("SYNONYM", "HETEROTYPIC_SYNONYM", "HOMOTYPIC_SYNONYM", "PROPARTE_SYNONYM", "MISAPPLIED", "AMBIGUOUS_SYNONYM")
  own <- c("ACCEPTED", "DOUBTFUL", "PROVISIONALLY_ACCEPTED")
  n <- length(to_acc) + length(own)
  out <- ak(rep("100", n), rep("200", n), c(to_acc, own))
  expect_identical(out, c(rep("200", length(to_acc)), rep("100", length(own))))
  expect_identical(TaxaTools:::.GBIF_STATUS_TO_ACCEPTED, c("SYNONYM", "HETEROTYPIC_SYNONYM", "HOMOTYPIC_SYNONYM",
                                                           "PROPARTE_SYNONYM", "AMBIGUOUS_SYNONYM", "MISAPPLIED"))
  expect_identical(TaxaTools:::.GBIF_STATUS_OWN, c("ACCEPTED", "DOUBTFUL", "PROVISIONALLY_ACCEPTED"))
})

test_that("status is matched case-insensitively and trimmed; numeric Backbone keys are accepted", {
  withr::local_options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c")
  expect_identical(ak(2412589, 2412583, " synonym "), "2412583")
  expect_identical(ak("2412589", "2412583", "Heterotypic_Synonym"), "2412583")
})

test_that("PLANTED: a synonym with NO accepted key keeps its own key, with a classed warning naming it", {
  withr::local_options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c")
  for (missing in list(NA, "")) {
    w <- expect_warning(out <- ak(c("2412589", "2412583"), c(missing, NA), c("SYNONYM", "ACCEPTED")),
                        class = "taxaid_gbif_synonym_no_accepted")
    expect_identical(out, c("2412589", "2412583"))
    expect_match(conditionMessage(w), "2412589")
  }
})

test_that("an unknown status keeps its own key, with a classed warning naming the status", {
  withr::local_options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c")
  w <- expect_warning(out <- ak("100", "200", "BARE_NAME"), class = "taxaid_gbif_status_unknown")
  expect_identical(out, "100")
  expect_match(conditionMessage(w), "BARE_NAME")
})

test_that("a missing status with a DIFFERENT accepted key is a synonym (GBIF states it by the key alone); same key is own", {
  withr::local_options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c")
  expect_silent(out <- ak(c("2389311", "2389310"), c("2389310", "2389310"), c(NA, NA)))
  expect_identical(out, c("2389310", "2389310"))
})

test_that("under COL: the real COL synonym pair maps to the accepted id; keys are checked against the session taxonomy", {
  withr::local_options(TaxaID.gbif_taxonomy = COL)
  expect_identical(ak(c("79ML4", "6XMKV"), c("6XMKV", NA), c("SYNONYM", "ACCEPTED")), c("6XMKV", "6XMKV"))
  expect_error(ak(2412589, 2412583, "SYNONYM"), class = "taxaid_gbif_key_wrong_taxonomy") # numeric = Backbone
  expect_error(ak("1", c("2", "3"), "SYNONYM"), "same length")
})

# ---- writer arrival: scientific_to_common() reads a synonym's vernaculars from its ACCEPTED taxon --------------------
test_that("ARRIVAL Backbone: a GENUS synonym with no speciesKey reads vernaculars of its accepted key (old code: own key)", {
  withr::local_options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c")
  seen <- new.env()
  local_mocked_bindings(
    name_backbone = function(...) list(matchType = "EXACT", usageKey = 5202001L, acceptedUsageKey = 5202000L, # planted keys
                                       status = "SYNONYM", rank = "GENUS"),
    name_usage = function(key, ...) { seen$key <- key
      list(data = data.frame(vernacularName = "western suckers", language = "eng")) },
    .package = "rgbif")
  out <- .gbif_common_names("Pantosteus")
  expect_identical(seen$key, "5202000")
  expect_identical(out$primary, "western suckers")
})

test_that("ARRIVAL COL: the real COL synonym (79ML4 -> 6XMKV, v2 match flattened by rgbif 3.9.0) reads 6XMKV's vernaculars", {
  withr::local_options(TaxaID.gbif_taxonomy = COL)
  seen <- new.env()
  local_mocked_bindings(
    name_backbone = function(...) list(matchType = "EXACT", usageKey = "79ML4", acceptedUsageKey = "6XMKV", status = "SYNONYM",
                                       rank = "SPECIES"),
    name_usage = function(...) stop("rgbif name_usage must not be used under COL"),
    .package = "rgbif")
  local_mocked_bindings(.col_vernacular = function(id, ...) { seen$id <- id
    .col_result(data.frame(vernacularName = "South American pilchard", language = "eng"), 1L) })
  out <- .gbif_common_names("Sardinops caeruleus")
  expect_identical(seen$id, "6XMKV")
  expect_identical(out$primary, "South American pilchard")
})

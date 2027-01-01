# taxaid_gbif_taxonomy(): the one source of TaxaID's GBIF checklist keys (S6, 12-16).
test_that("default is the Catalogue of Life (S6b 6.5); 'which' names either key", {
  op <- options(TaxaID.gbif_taxonomy = NULL); on.exit(options(op), add = TRUE, after = FALSE)
  expect_identical(taxaid_gbif_taxonomy(), "7ddf754f-d193-4cc9-b351-99906754a03b")
  expect_identical(taxaid_gbif_taxonomy("backbone"), "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c")
  expect_identical(taxaid_gbif_taxonomy("col"), "7ddf754f-d193-4cc9-b351-99906754a03b")
  expect_error(taxaid_gbif_taxonomy("ncbi"), "'which'")
})

test_that("the option selects the session checklist; an unknown value is refused, never passed on", {
  op <- options(TaxaID.gbif_taxonomy = "7ddf754f-d193-4cc9-b351-99906754a03b")
  on.exit(options(op), add = TRUE, after = FALSE)
  expect_identical(taxaid_gbif_taxonomy(), "7ddf754f-d193-4cc9-b351-99906754a03b")
  options(TaxaID.gbif_taxonomy = "d7dddbf4")
  expect_error(taxaid_gbif_taxonomy(), class = "taxaid_gbif_unknown_taxonomy")
  options(TaxaID.gbif_taxonomy = c("d7dddbf4-2cf0-4f39-9b2a-bb099caae36c", "7ddf754f-d193-4cc9-b351-99906754a03b"))
  expect_error(taxaid_gbif_taxonomy(), class = "taxaid_gbif_unknown_taxonomy")
})

test_that("the Backbone key is written once in TaxaTools' R code", {
  # the other two packages read it from here; one literal here, used by both functions
  expect_identical(.GBIF_BACKBONE_CHECKLIST, taxaid_gbif_taxonomy("backbone"))
})

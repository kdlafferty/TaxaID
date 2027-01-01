# S6b step 4b (12-16): regional proximity evidence fetches a synonym's ACCEPTED key. rgbif's batch and single matchers return
# usageKey / acceptedUsageKey / status under both taxonomies (3.9.0 flattens the v2 match the same way). Real V16 keys.
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"

test_that("PLANTED batch (Backbone): a synonym's usage_key is its accepted key (fb2d3040 kept 2412589); accepted unchanged", {
  op <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op), add = TRUE, after = FALSE)
  local_mocked_bindings(name_backbone_checklist = function(name_data, ...) tibble::tibble(
    verbatim_name = c("Sardinops caerulea", "Sardinops sagax"), usageKey = c(2412589, 2412583),
    acceptedUsageKey = c(2412583, NA), status = c("SYNONYM", "ACCEPTED"), rank = "SPECIES",
    species = c("Sardinops sagax", "Sardinops sagax")), .package = "rgbif")
  out <- TaxaExpect:::.resolve_gbif_taxon_keys_batch(c("Sardinops caerulea", "Sardinops sagax"))
  expect_identical(out$usage_key, c("2412583", "2412583"))
  expect_identical(out$taxon_name, c("Sardinops caerulea", "Sardinops sagax")) # the caller's names are unchanged
})

test_that("PLANTED single (COL, rgbif 3.9.0 v2 shape): 79ML4 -> 6XMKV", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  local_mocked_bindings(name_backbone = function(...) tibble::tibble(usageKey = "79ML4", acceptedUsageKey = "6XMKV",
    status = "SYNONYM", rank = "SPECIES", matchType = "EXACT"), .package = "rgbif")
  expect_identical(TaxaExpect:::.resolve_gbif_taxon_key("Sardinops caeruleus"), "6XMKV")
})

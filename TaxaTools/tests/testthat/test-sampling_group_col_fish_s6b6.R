# S6b step 6.7 (12-16): under the Catalogue of Life, ray-finned fishes carry a class (Teleostei, Chondrostei, Holostei,
# Cladistii) where the GBIF Backbone carries none. The "fishes" group must take every COL fish class and no other chordate.
# The class list is COL's own (v20 fixture: every class-rank taxon under Chordata in release 316165, 19 classes).
.v20 <- function() {
  b <- jsonlite::fromJSON(testthat::test_path("fixtures", "col", "v20_chordata_classes.json"), simplifyVector = FALSE)
  vapply(b$result, function(r) r$usage$name$scientificName, character(1))
}
.grp <- function(cl, order = NA_character_) assign_sampling_group(
  data.frame(kingdom = "Animalia", phylum = "Chordata", class = cl, order = order, stringsAsFactors = FALSE), verbose = FALSE)$sampling_group

test_that("PINNED: every COL Chordata class (v20) is classified exactly once, fish or non-fish", {
  cls <- .v20()
  expect_length(cls, 19L)
  fish <- TaxaTools:::.COL_FISH_CLASSES; non <- TaxaTools:::.COL_NONFISH_CHORDATE_CLASSES
  expect_length(intersect(fish, non), 0L)
  expect_setequal(c(fish, non), cls) # release 316165 (frozen fixture); the live test below covers later releases
})

test_that("LIVE: the COL release GBIF serves now has no Chordata class that neither set names", {
  skip_on_cran(); skip_if(nzchar(Sys.getenv("TAXAID_SKIP_LIVE")), "TAXAID_SKIP_LIVE is set"); skip_if_offline("api.checklistbank.org")
  rel <- .col_release()
  ch <- .col_search("Chordata", rank = "phylum", dataset_key = rel$key)$result
  ch_id <- ch$id[ch$name == "Chordata" & ch$status == "ACCEPTED"]
  expect_length(ch_id, 1L)
  b <- .col_get_json(sprintf("%s/dataset/%s/nameusage/search", .CLB_BASE, rel$key), list(TAXON_ID = ch_id, rank = "class", limit = 1000L))
  expect_true(isTRUE(b$last))
  cls <- unique(vapply(b$result, function(r) r$usage$name$scientificName, character(1)))
  unknown <- setdiff(cls, c(.COL_FISH_CLASSES, .COL_NONFISH_CHORDATE_CLASSES))
  expect_identical(unknown, character(0), info = sprintf("release %s: classify these in sampling_group.R", rel$key))
})

test_that("every COL fish class lands in fishes; every non-fish chordate class does not", {
  for (cl in TaxaTools:::.COL_FISH_CLASSES) expect_identical(.grp(cl), "fishes", info = cl)
  for (cl in TaxaTools:::.COL_NONFISH_CHORDATE_CLASSES) expect_false(identical(.grp(cl), "fishes"), info = cl)
})

test_that("PLANTED: sturgeon, gar and bichir under COL classes are fishes (were missing before 6.7)", {
  expect_identical(.grp("Chondrostei", "Acipenseriformes"), "fishes") # Acipenser
  expect_identical(.grp("Holostei", "Lepisosteiformes"), "fishes")    # Lepisosteus
  expect_identical(.grp("Cladistii", "Polypteriformes"), "fishes")    # Polypterus
})

test_that("PLANTED non-fish guard: a sea squirt and a lancelet are never fishes; class-NA Chordata stays fishes", {
  withr::local_options(TaxaID.gbif_taxonomy = taxaid_gbif_taxonomy("backbone")) # 6.5: the class-NA fallback is Backbone-only
  expect_false(identical(.grp("Ascidiacea", "Stolidobranchia"), "fishes"))
  expect_false(identical(.grp("Leptocardii", "Amphioxiformes"), "fishes"))
  expect_identical(.grp(NA_character_, "Perciformes"), "fishes") # the Backbone fallback is kept
})

test_that("6.8 B PLANTED both taxonomies: Chordata + class NA is fishes under the Backbone; under COL the catch-all + one message", {
  tax <- data.frame(kingdom = "Animalia", phylum = "Chordata", class = c(NA, NA, "Teleostei"), order = "Perciformes", stringsAsFactors = FALSE)
  withr::local_options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c")
  expect_identical(assign_sampling_group(tax, verbose = FALSE)$sampling_group, rep("fishes", 3))
  withr::local_options(TaxaID.gbif_taxonomy = taxaid_gbif_taxonomy("col"))
  m <- expect_message(out <- assign_sampling_group(tax, verbose = FALSE), class = "taxaid_col_class_missing")
  expect_match(conditionMessage(m), "^assign_sampling_group: 2 Chordata row")
  expect_identical(out$sampling_group, c(default_sampling_scheme()$catch_all, default_sampling_scheme()$catch_all, "fishes"))
  # and no message when every chordate has a class
  expect_no_message(assign_sampling_group(tax[3, , drop = FALSE], verbose = FALSE), class = "taxaid_col_class_missing")
})

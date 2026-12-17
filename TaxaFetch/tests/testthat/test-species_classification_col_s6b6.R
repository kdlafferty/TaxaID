# S6b step 6.1 (12-16): under COL the occurrence-count facet keys are COL ids (coordinator read 12-16: checklistKey = COL ->
# speciesKey facet of COL ids), and GBIF's /species/{key} answers only Backbone keys: names and lineage come from ChecklistBank,
# cached in a per-taxonomy file that records its provenance. Under the Backbone nothing changes.
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
R8 <- list(key = "316165", alias = "COL26.8 XR", version = "2026-08-26", doi = "10.48580/dgyy9")

test_that("PLANTED COL: classification from ChecklistBank, /species never called, COL cache file with provenance", {
  d <- tempfile("cls_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  local_mocked_bindings(taxaid_col_release = function() R8,
    taxaid_col_classification = function(ids, ...) data.frame(id = ids, taxon_name = "Leptocottus armatus", rank = "SPECIES",
      kingdom = "Animalia", phylum = "Chordata", class = "Teleostei", order = "Perciformes", family = "Cottidae", genus = "Leptocottus",
      stringsAsFactors = FALSE), .package = "TaxaTools")
  local_mocked_bindings(.gbif_get_json_parallel = function(...) stop("GBIF /species must not be read under COL"))
  out <- TaxaFetch:::.gbif_species_classification("3TMSV", d, 4L, "https://api.gbif.org/v1", taxonomy = COL)
  expect_identical(out$class, "Teleostei"); expect_identical(out$taxon_name, "Leptocottus armatus")
  expect_true(file.exists(file.path(d, "gbif_species_classification_col.rds")))
  expect_false(file.exists(file.path(d, "gbif_species_classification.rds")))   # the Backbone cache is never touched
  expect_identical(attr(readRDS(file.path(d, "gbif_species_classification_col.rds")), "key_provenance"), list(key_taxonomy = COL, col_release = R8))
  expect_identical(TaxaFetch:::.gbif_species_classification_path(d, COL), file.path(d, "gbif_species_classification_col.rds"))
  expect_identical(TaxaFetch:::.gbif_species_classification_path(d, BB), file.path(d, "gbif_species_classification.rds"))
  expect_identical(utils::tail(names(formals(TaxaFetch:::.gbif_species_classification)), 1L), "taxonomy")
})

test_that("PLANTED COL: a failed id is NA, warned, and NOT cached (asked again next time); the others are cached", {
  d <- tempfile("cls_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  n <- new.env(); n$asked <- character(0)
  local_mocked_bindings(taxaid_col_release = function() R8,
    taxaid_col_classification = function(ids, ...) {
      n$asked <- c(n$asked, ids); bad <- ids == "NOPE"
      if (any(bad)) warning(structure(class = c("taxaid_col_classification_failed", "warning", "condition"),
                                      list(message = "1 id(s) could not be read (e.g. NOPE)", call = NULL)))
      x <- data.frame(id = ids, taxon_name = ifelse(bad, NA, "Leptocottus armatus"), rank = "SPECIES", kingdom = "Animalia",
                      phylum = "Chordata", class = ifelse(bad, NA, "Teleostei"), order = "Perciformes", family = "Cottidae",
                      genus = "Leptocottus", stringsAsFactors = FALSE)
      attr(x, "failed_ids") <- ids[bad]; x
    }, .package = "TaxaTools")
  local_mocked_bindings(.gbif_get_json_parallel = function(...) stop("GBIF /species must not be read under COL"))
  expect_warning(out <- TaxaFetch:::.gbif_species_classification(c("3TMSV", "NOPE", "KV2G7"), d, 4L, "u", taxonomy = COL),
                 class = "taxaid_col_classification_failed")
  expect_identical(out$class, c("Teleostei", NA, "Teleostei"))
  expect_setequal(readRDS(file.path(d, "gbif_species_classification_col.rds"))$speciesKey, c("3TMSV", "KV2G7")) # the cache holds 2
  n$asked <- character(0)
  suppressWarnings(TaxaFetch:::.gbif_species_classification(c("3TMSV", "NOPE", "KV2G7"), d, 4L, "u", taxonomy = COL))
  expect_identical(n$asked, "NOPE") # only the failed id is asked again
})

test_that("Backbone: unchanged (GBIF /species, the old file name)", {
  d <- tempfile("cls_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  local_mocked_bindings(.gbif_get_json_parallel = function(urls, ...) lapply(urls, function(u)
    list(species = "Leptocottus armatus", kingdom = "Animalia", phylum = "Chordata", order = "Perciformes", family = "Cottidae", genus = "Leptocottus")))
  out <- TaxaFetch:::.gbif_species_classification("2333923", d, 4L, "https://api.gbif.org/v1", taxonomy = BB)
  expect_identical(out$family, "Cottidae")
  expect_true(file.exists(file.path(d, "gbif_species_classification.rds")))
})

test_that("the cache-clear pattern covers both classification files", {
  pat <- TaxaFetch:::.taxafetch_cache_patterns
  expect_true(any(vapply(pat, function(p) grepl(p, "gbif_species_classification_col.rds"), logical(1))))
  expect_true(any(vapply(pat, function(p) grepl(p, "gbif_species_classification.rds"), logical(1))))
})

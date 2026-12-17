# S6b step 2 (12-16): TaxaTools' copy of the key checker, and census_genus_species() keys as character.
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"

.op_bb <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c") # S6b 6.5: this file's fixtures are GBIF Backbone keys/ids; restored on the
# LAST line (test-zzz_taxonomy_option_unset.R fails if it leaks). Unset, the session taxonomy is the Catalogue of Life.

test_that(".gbif_taxon_key (TaxaTools copy) matches the TaxaFetch rules", {
  k <- .gbif_taxon_key
  expect_identical(k(c(1L, NA), "t", BB), c("1", NA))
  expect_identical(k(100000, "t", BB), "100000")
  expect_error(k("3TMSV", "t", BB), class = "taxaid_gbif_key_not_backbone")
  expect_identical(k("3TMSV", "t", COL), "3TMSV")
  expect_error(k(5L, "t", COL), class = "taxaid_gbif_key_wrong_taxonomy")
})

test_that("census_genus_species: character Backbone keys work and stay character (were coerced to numeric)", {
  seen <- NULL
  local_mocked_bindings(.fetch_children_species = function(key, status_filter) { seen <<- c(seen, key); c("Leptocottus armatus") })
  out <- census_genus_species(c(Leptocottus = "2333920"), verbose = FALSE)
  expect_identical(seen, "2333920")
  expect_type(out$gbif_key, "character")
  expect_identical(out$gbif_key, "2333920")
})

test_that("PLANTED census_genus_species: a COL key is refused (Backbone-only children lookup), never NA", {
  local_mocked_bindings(.fetch_children_species = function(...) stop("must not be reached"))
  expect_error(census_genus_species(c(Leptocottus = "3TMSV"), verbose = FALSE), class = "taxaid_gbif_key_wrong_taxonomy")
})

test_that("the three copies of .gbif_taxon_key (TaxaTools, TaxaFetch, TaxaExpect) are identical (no drift)", {
  root <- normalizePath(testthat::test_path("..", "..", ".."), mustWork = FALSE)
  files <- file.path(root, c("TaxaTools", "TaxaFetch", "TaxaExpect"), "R", "gbif_backbone.R")
  skip_if_not(all(file.exists(files)), "not run from the source tree")
  body_of <- function(f) {
    e <- new.env(); exprs <- parse(f, keep.source = FALSE)
    for (x in exprs) if (is.call(x) && identical(x[[1]], as.name("<-")) && identical(x[[2]], as.name(".gbif_taxon_key"))) return(deparse(x[[3]]))
    NULL
  }
  b <- lapply(files, body_of)
  expect_false(any(vapply(b, is.null, TRUE)))
  expect_identical(b[[2]], b[[1]])
  expect_identical(b[[3]], b[[1]])
})

options(.op_bb) # S6b 6.5: restore (see the top of this file)

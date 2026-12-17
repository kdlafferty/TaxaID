# S6b step 6.8 A (12-16): every taxon name in default_sampling_scheme() must exist in the Catalogue of Life, or be listed as a
# Backbone/NCBI-only name whose COL equivalent the scheme also names (or whose loss is documented). Fixture v21: every scheme
# name looked up in release 316165 (any status).
.v21 <- function() jsonlite::fromJSON(testthat::test_path("fixtures", "col", "v21_scheme_names.json"), simplifyVector = FALSE)$names
.scheme_names <- function() {
  sch <- default_sampling_scheme()
  sort(unique(c(unlist(lapply(sch$rules, function(r) lapply(r$when, function(cl) unlist(cl)))), sch$animal_phyla)))
}
# Names the scheme keeps for Backbone/NCBI sessions that COL does not hold, with what covers them under COL (12-16, approved)
.NOT_IN_COL <- c(Hexanauplia = "Copepoda", Siphonostomatoida = "(none: parasitic copepods fall to zooplankton)",
                 Porocephalida = "Pentastomida", Raillietiellida = "Pentastomida", Ectoprocta = "Bryozoa", Rhynchocoela = "Nemertea",
                 Nemertinea = "Nemertea", Urochordata = "Tunicata", Lepidosauria = "Reptilia", Rhynchocephalia = "(none: tuatara unplaced)",
                 Vestimentifera = "Annelida", Myzostomida = "Annelida", Aschelminthes = "(obsolete)", Hyolitha = "(obsolete)",
                 Metazoa = "Animalia", Monoblastozoa = "(obsolete)", Prasinodermophyta = "(not in COL)")

test_that("PINNED: every scheme name is in COL 316165, or listed in .NOT_IN_COL; each named COL equivalent is in the scheme", {
  fx <- .v21(); nm <- setdiff(.scheme_names(), c("Animalia", "Plantae", "Fungi", "Chromista", "Protozoa", "Bacteria", "Archaea"))
  # names the scheme gained in 6.7/6.8 (COL fish classes, Pentastomida) were not in the v21 lookup: they are found through
  # the same release's class/order fixtures (v20 Chordata classes; v21 classes and orders of the scheme's phyla)
  co <- jsonlite::fromJSON(testthat::test_path("fixtures", "col", "v21_col_classes_orders.json"), simplifyVector = FALSE)$phyla
  v20 <- jsonlite::fromJSON(testthat::test_path("fixtures", "col", "v20_chordata_classes.json"), simplifyVector = FALSE)$result
  in_cols <- unique(c(unlist(lapply(co, function(p) vapply(c(p$classes, p$orders), function(r) r$name, ""))),
                      vapply(v20, function(r) r$usage$name$scientificName, "")))
  found <- union(names(fx)[vapply(fx, length, 1L) > 0L], in_cols)
  missing <- setdiff(nm, c(found, names(.NOT_IN_COL)))
  expect_identical(missing, character(0))
  expect_identical(setdiff(names(.NOT_IN_COL), setdiff(names(fx), found)), character(0)) # the list holds only truly absent names
  eq <- .NOT_IN_COL[!grepl("^\\(", .NOT_IN_COL)]
  expect_identical(setdiff(unname(eq), c(.scheme_names(), "Animalia")), character(0))
})

test_that("PLANTED: pentastomids are parasites under COL (class Pentastomida); copepods stay zooplankton", {
  withr::local_options(TaxaID.gbif_taxonomy = taxaid_gbif_taxonomy("col"))
  g <- function(cl) assign_sampling_group(data.frame(kingdom = "Animalia", phylum = "Arthropoda", class = cl, order = NA_character_),
                                          verbose = FALSE)$sampling_group
  expect_identical(g("Pentastomida"), "parasites")
  expect_identical(g("Copepoda"), "zooplankton")
})

test_that("LIVE: every scheme name not in .NOT_IN_COL still exists in the COL release GBIF serves", {
  skip_on_cran(); skip_if(nzchar(Sys.getenv("TAXAID_SKIP_LIVE")), "TAXAID_SKIP_LIVE is set"); skip_if_offline("api.checklistbank.org")
  rel <- .col_release()
  nm <- setdiff(.scheme_names(), c(names(.NOT_IN_COL), "Animalia", "Plantae", "Fungi", "Chromista", "Protozoa", "Bacteria", "Archaea"))
  gone <- nm[!vapply(nm, function(n) {
    b <- .col_get_json(sprintf("%s/dataset/%s/nameusage/search", .CLB_BASE, rel$key), list(q = n, type = "EXACT", limit = 5L))
    any(vapply(b$result %||% list(), function(r) identical(r$usage$name$scientificName, n), logical(1)))
  }, logical(1))]
  expect_identical(gone, character(0), info = sprintf("release %s", rel$key))
})

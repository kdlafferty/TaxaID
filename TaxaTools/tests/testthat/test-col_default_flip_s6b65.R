# S6b 6.5 (12-16, Kevin "1y 2y"): the session taxonomy defaults to the Catalogue of Life; every TaxaTools name-source
# default follows it through ONE function (.session_data_source(), rule C of 6.8); the 21 class-group calls (2y). Offline.
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
.with_tax <- function(tax, code) { op <- options(TaxaID.gbif_taxonomy = tax); on.exit(options(op)); force(code) }

test_that("unset, the session taxonomy is COL and the name source is 1; under the Backbone it is 11", {
  .with_tax(NULL, {
    expect_identical(taxaid_gbif_taxonomy(), COL)
    expect_identical(TaxaTools:::.session_data_source(), 1L)
  })
  .with_tax(BB, expect_identical(TaxaTools:::.session_data_source(), 11L))
  .with_tax(COL, expect_identical(TaxaTools:::.session_data_source(), 1L))
})

test_that("PINNED: every name-source default follows the session (the list is exact)", {
  ns <- asNamespace("TaxaTools")
  want <- list(c("verify_taxon_names", "fallback_backbone_id"), c(".verify_via_ncbi", "fallback_backbone_id"),
               c("fill_higher_ranks", "fallback_backbone_id"), c("escalate_taxonomic_rank", "fallback_backbone_id"),
               c("assign_sampling_group", "backbone_id"), c("common_to_scientific", "backbone_id"),
               c("build_taxon_registry", "key_backbone_id"))
  for (w in want) expect_identical(formals(get(w[1], ns))[[w[2]]], quote(.session_data_source()), info = paste(w, collapse = "$"))
  # the one deliberate exception: 11 there selects GBIF's vernacular names (which read the session checklist), not a name source
  expect_identical(formals(scientific_to_common)$backbone_id, 11L)
  # no other function in the namespace keeps a literal 11 default for a *backbone_id argument
  lit <- character(0)
  for (f in ls(ns, all.names = TRUE)) {
    fn <- get(f, ns); if (!is.function(fn)) next
    fm <- formals(fn); if (is.null(fm)) next
    for (a in grep("backbone_id$", names(fm), value = TRUE)) if (is.numeric(fm[[a]]) && identical(as.integer(fm[[a]]), 11L)) lit <- c(lit, paste0(f, "$", a))
  }
  expect_identical(lit, "scientific_to_common$backbone_id")
})

test_that("build_taxon_registry(): pool_keys under the COL default are allowed (key authority 1 = session)", {
  .with_tax(NULL, expect_identical(eval(formals(build_taxon_registry)$key_backbone_id, asNamespace("TaxaTools")), 1L))
})

# 2y: the 21 classes, one row each, under BOTH taxonomies (the rules name the same classes for both)
CLASSES <- rbind(
  data.frame(class = c("Myxozoa", "Branchiura"), phylum = c("Cnidaria", "Arthropoda"), kingdom = "Animalia", group = "parasites"),
  data.frame(class = c("Aurearenophyceae", "Bolidophyceae", "Chrysomeridophyceae", "Chrysomerophyceae", "Chrysoparadoxophyceae",
                       "Chrysophyceae", "Dictyochophyceae", "Eustigmatophyceae", "Olisthodiscophyceae", "Pelagophyceae",
                       "Phaeosacciophyceae", "Phaeothamniophyceae", "Picophagea", "Picophagophyceae", "Pinguiophyceae",
                       "Raphidophyceae", "Synchromophyceae"), phylum = "Ochrophyta", kingdom = "Chromista", group = "phytoplankton"),
  data.frame(class = c("Xanthophyceae", "Schizocladiophyceae"), phylum = "Ochrophyta", kingdom = "Chromista", group = "macroalgae"))

test_that("2y PINNED per class: Myxozoa/Branchiura -> parasites; 17 Ochrophyta -> phytoplankton; 2 -> macroalgae", {
  expect_identical(nrow(CLASSES), 21L)
  for (tax in list(COL, BB)) .with_tax(tax, {
    got <- assign_sampling_group(data.frame(kingdom = CLASSES$kingdom, phylum = CLASSES$phylum, class = CLASSES$class,
                                            order = NA_character_), verbose = FALSE)$sampling_group
    for (i in seq_len(nrow(CLASSES))) expect_identical(got[i], CLASSES$group[i], info = paste(tax, CLASSES$class[i]))
  })
})

test_that("2y did not move the neighbours: diatoms phytoplankton, kelps macroalgae, an unnamed animal class still the catch-all", {
  .with_tax(NULL, {
    got <- assign_sampling_group(data.frame(kingdom = c("Chromista", "Chromista", "Animalia"), phylum = c("Ochrophyta", "Ochrophyta", "Mollusca"),
                                            class = c("Bacillariophyceae", "Phaeophyceae", "Gastropoda"), order = NA_character_),
                                 verbose = FALSE)$sampling_group
    expect_identical(got, c("phytoplankton", "macroalgae", default_sampling_scheme()$catch_all))
  })
})

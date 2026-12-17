# S6b step 6.8 E (12-16): the domestic/food lists are compared with the match list and the existing priors by a normalised
# name key (hybrid sign, case, spacing) and, when a frozen registry is supplied, through its accepted ids
# (names_or_accepted), so a synonym or a lumped spelling meets the name it stands for. One-word entries are genus rows.
# Name pairs are real (12-16 crosswalk TSV): Citrus sinensis + C. aurantium (COL lump); Brassica nigra -> Rhamphospermum nigrum.
.mod <- function() structure(list(params = list(n_records_stratum = 200L), N_total = 200L, meta = list(habitat_col = "main_habitat")),
                             class = "taxaexpect_kernel_priors")
.inat <- function(taxon_names, ...) tibble::tibble(taxon_name = taxon_names, taxon_id = 1L, matched_name = taxon_names,
  inat_kingdom = "Plantae", n_observations_local = 3L, query_status = "ok", radius_km = 50, captive = "any", quality_grade = "any")
.run <- function(food, match, registry = NULL, priors = NULL) {
  local_mocked_bindings(fetch_inat_occurrence_counts = .inat, .package = "TaxaFetch", .env = parent.frame())
  suppressMessages(suppressWarnings(generate_domestic_food_priors(.mod(), lat = 34.1, lng = -119.1,
    domestic_animal_taxa = character(0), food_species_taxa = food, known_cultivar_taxa = character(0),
    match_list_taxa = match, taxaexpect_priors = priors, registry = registry)))
}
# a frozen registry whose lookup files `syn` under `acc` (one accepted id), built under the given taxonomy
.reg <- function(names, acc_of, kb) {
  lk <- function(names_q, rank, context) {
    acc <- unname(acc_of[names_q]); acc[is.na(acc)] <- names_q[is.na(acc)]
    id <- paste0("K", as.integer(factor(acc, levels = unique(unname(acc_of)))))
    data.frame(user_supplied_name = names_q, matched_name = acc, matched_rank = "species", is_synonym = names_q != acc,
               classification_path = paste("Plantae|Tracheophyta|Rutaceae|Citrus", acc, sep = "|"),
               classification_ranks = "kingdom|phylum|family|genus|species", score = NA_real_, verified = TRUE, matched = TRUE,
               record_id = paste0(id, ifelse(names_q != acc, "s", "")), current_record_id = id,
               classification_ids = paste("P|T|R|G", id, sep = "|"), data_source_id = kb, entry_date = "2026-08-26",
               match_type = "Exact", stringsAsFactors = FALSE)
  }
  nm <- data.frame(verbatim_name = names, source_table = "match", rank_given = "species", stringsAsFactors = FALSE)
  TaxaTools::freeze_taxon_registry(suppressMessages(suppressWarnings(TaxaTools::build_taxon_registry(nm, run_id = "food",
    key_backbone_id = kb, lookup = lk))))
}

.op_bb <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c") # S6b 6.5: this file's fixtures are GBIF Backbone keys/ids; restored on the
# LAST line (test-zzz_taxonomy_option_unset.R fails if it leaks). Unset, the session taxonomy is the Catalogue of Life.

test_that("hybrid sign: 'Citrus x limon' in the list meets 'Citrus limon' and 'Citrus ×limon' in the match list (no registry)", {
  expect_identical(nrow(.run("Citrus x limon", "Citrus limon")), 1L)
  expect_identical(nrow(.run("Citrus x limon", "Citrus ×limon")), 1L)
  expect_identical(nrow(.run("Citrus x limon", "Citrus medica")), 0L)
  expect_identical(.dfp_name_key(c("Citrus x limon", "Citrus ×limon", "Citrus × limon", " CITRUS  limon ")),
                   rep("citrus limon", 4))
})

for (tx in list(list(lab = "Backbone", opt = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c", kb = 11L), list(lab = "COL", opt = "7ddf754f-d193-4cc9-b351-99906754a03b", kb = 1L))) {
  test_that(sprintf("registry (%s): a lumped spelling and a synonym meet their accepted name; without a registry they do not", tx$lab), {
    withr::local_options(TaxaID.gbif_taxonomy = tx$opt)
    if (tx$lab == "COL") local_mocked_bindings(taxaid_col_release = function() list(key = "316165", alias = "COL26.8 XR",
      version = "2026-08-26", doi = "10.48580/dgyy9"), .package = "TaxaTools")
    acc_of <- c("Citrus sinensis" = "Citrus aurantium", "Citrus aurantium" = "Citrus aurantium",
                "Brassica nigra" = "Rhamphospermum nigrum", "Rhamphospermum nigrum" = "Rhamphospermum nigrum")
    reg <- .reg(names(acc_of), acc_of, tx$kb)
    expect_identical(nrow(.run("Citrus sinensis", "Citrus aurantium", registry = reg)), 1L)        # lumped pair
    expect_identical(nrow(.run("Brassica nigra", "Rhamphospermum nigrum", registry = reg)), 1L)    # synonym
    expect_identical(nrow(.run("Citrus sinensis", "Citrus aurantium")), 0L)                       # name path: spelling only
  })
}

test_that("one-word list entries are genus rows; 'Capsicum spp' / 'Zanthoxylum sp.' are now explicit genus entries", {
  out <- .run(c("Capsicum", "Prunus persica"), NULL)
  expect_identical(out$taxon_name_rank[match(c("Capsicum", "Prunus persica"), out$taxon_name)], c("genus", "species"))
  expect_true(all(c("Capsicum", "Zanthoxylum") %in% TaxaExpect:::.default_food_species_taxa))
  expect_false(any(grepl("\\b(spp|sp)\\.?$", TaxaExpect:::.default_food_species_taxa)))
})

options(.op_bb) # S6b 6.5: restore (see the top of this file)

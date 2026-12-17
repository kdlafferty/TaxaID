# S6b step 6.4 (12-16): build_taxon_registry(pool_keys = ) under the Catalogue of Life: the pool's COL keys are ids of the COL
# authority (key_backbone_id = 1) in a COL session; a key of the wrong shape (a Backbone integer) is an error. Offline.
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c" # 6.5: the Backbone arm names its key (NULL now means COL)
R8 <- list(key = "316165", alias = "COL26.8 XR", version = "2026-08-26", doi = "10.48580/dgyy9")
.lk_col <- function(names, rank, context) data.frame(
  user_supplied_name = names, matched_name = "Sardinops sagax", matched_rank = "species", is_synonym = FALSE,
  classification_path = "Animalia|Chordata|Clupeidae|Sardinops|Sardinops sagax",
  classification_ranks = "kingdom|phylum|family|genus|species", score = NA_real_, verified = TRUE, matched = TRUE,
  record_id = "6XMKV", current_record_id = "6XMKV", classification_ids = "N|CH2|F9C|G7Q|6XMKV", data_source_id = 1L,
  entry_date = "2026-08-26", match_type = "Exact", stringsAsFactors = FALSE)
.nm <- data.frame(verbatim_name = "Sardinops sagax", source_table = "pool", rank_given = "species", stringsAsFactors = FALSE)

test_that("under COL, pool_keys with COL ids build a COL registry keyed from the pool", {
  withr::local_options(TaxaID.gbif_taxonomy = COL)
  local_mocked_bindings(taxaid_col_release = function() R8)
  reg <- suppressMessages(suppressWarnings(build_taxon_registry(.nm, run_id = "pk", key_backbone_id = 1L, lookup = .lk_col,
                                            pool_keys = data.frame(verbatim_name = "Sardinops sagax", species_key = "6XMKV"))))
  expect_identical(reg$meta$authority, "col")
  expect_identical(reg$names$taxon_id[reg$names$verbatim_name == "Sardinops sagax"], "col:6XMKV")
})

test_that("PLANTED: under COL, a Backbone integer pool key is refused (shape), never turned into a COL id", {
  withr::local_options(TaxaID.gbif_taxonomy = COL)
  local_mocked_bindings(taxaid_col_release = function() R8)
  expect_error(build_taxon_registry(.nm, run_id = "pk", key_backbone_id = 1L, lookup = .lk_col,
                                    pool_keys = data.frame(verbatim_name = "Sardinops sagax", species_key = 2412583L)),
               class = "taxaid_gbif_key_wrong_taxonomy")
  expect_error(build_taxon_registry(.nm, run_id = "pk", key_backbone_id = 1L, lookup = .lk_col,
                                    pool_keys = data.frame(verbatim_name = "Sardinops sagax", species_key = "2412583")),
               class = "taxaid_gbif_key_wrong_taxonomy") # 6+ digits as text: a Backbone key, not a COL id
})

test_that("WoRMS still refuses pool_keys under either taxonomy", {
  for (tx in list(BB, COL)) { # 6.5: NULL now means COL; the Backbone arm names BB
    withr::local_options(TaxaID.gbif_taxonomy = tx)
    expect_error(build_taxon_registry(.nm, run_id = "pk", key_backbone_id = 9L, lookup = .lk_col,
                                      pool_keys = data.frame(verbatim_name = "Sardinops sagax", species_key = "6XMKV")),
                 "pool_keys.*key_backbone_id")
  }
})

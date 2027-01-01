# S6b step 4d (12-16): a taxon registry records its name source and the GBIF taxonomy (+ COL release) its ids are keys
# of; every registry reader refuses one from another taxonomy. Offline: synthetic GBIF-shaped answers, COL release mocked.
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
R8 <- list(key = "316165", alias = "COL26.8 XR", version = "2026-08-26", doi = "10.48580/dgyy9")
.lk <- function(names, rank, context) data.frame(
  user_supplied_name = names, matched_name = "Hypsurus caryi", matched_rank = "species", is_synonym = FALSE,
  classification_path = "Animalia|Chordata|Embiotocidae|Hypsurus|Hypsurus caryi",
  classification_ranks = "kingdom|phylum|family|genus|species", score = NA_real_, verified = TRUE, matched = TRUE,
  record_id = "411", current_record_id = "411", classification_ids = "1|44|400|410|411", data_source_id = 11L,
  entry_date = "2024-01-11", match_type = "Exact", stringsAsFactors = FALSE)
.nm <- data.frame(verbatim_name = "Hypsurus caryi", source_table = "priors", rank_given = "species", stringsAsFactors = FALSE)
.build <- function(id = 11L) freeze_taxon_registry(suppressMessages(suppressWarnings(
  build_taxon_registry(.nm, run_id = "prov", key_backbone_id = id, lookup = .lk))))
.readers <- function(reg) list(
  attach = function() attach_taxon_ids(data.frame(taxon_name = "Hypsurus caryi"), reg, "taxon_name", "priors"),
  ids = function() registry_ids_for_names("Hypsurus caryi", reg),
  parent = function() parent_at(reg$taxa$taxon_id[1], "family", reg),
  check = function() check_taxon_registry(reg, verbose = FALSE))

test_that("a new registry records its name source and key provenance (Backbone: no release lookup)", {
  withr::local_options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c")
  local_mocked_bindings(taxaid_col_release = function() stop("no release lookup for a Backbone registry"))
  reg <- .build()
  expect_identical(reg$meta$key_provenance, list(key_taxonomy = BB))
  expect_identical(reg$meta$name_source$service, "gnverifier")
  expect_identical(reg$meta$name_source$data_source_id, 11L)
  expect_identical(reg$meta$name_source$snapshot, "2024-01-11")
  for (f in .readers(reg)) expect_no_error(suppressMessages(f()))
})

test_that("PLANTED: an OLD registry (no key_provenance; authority 11 = Backbone) read under COL stops in every reader, naming the rebuild", {
  withr::local_options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c")
  reg <- .build(); reg$meta$key_provenance <- NULL; reg$meta$name_source <- NULL # as built before 4d (meta is not in the digest)
  expect_true(TaxaTools:::.registry_digest_ok(reg))
  withr::local_options(TaxaID.gbif_taxonomy = COL)
  local_mocked_bindings(taxaid_col_release = function() R8)
  for (f in .readers(reg)) {
    e <- expect_error(f(), class = "taxaid_gbif_key_wrong_taxonomy")
    expect_match(conditionMessage(e), "Rebuild the registry.*key_backbone_id = 1")
  }
  withr::local_options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c") # the same old registry still works under the Backbone
  for (f in .readers(reg)) expect_no_error(suppressMessages(f()))
})

test_that("a registry recorded under COL stops under the Backbone; under COL it is used, and another release warns", {
  withr::local_options(TaxaID.gbif_taxonomy = COL)
  rel <- new.env(); rel$r <- R8
  local_mocked_bindings(taxaid_col_release = function() rel$r)
  reg <- .build(1L)
  expect_identical(reg$meta$key_provenance, list(key_taxonomy = COL, col_release = R8))
  expect_no_warning(suppressMessages(.readers(reg)$parent()))
  rel$r <- modifyList(R8, list(key = "317037", alias = "COL26.11 XR"))
  expect_warning(suppressMessages(.readers(reg)$parent()), class = "taxaid_gbif_key_release_changed")
  withr::local_options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c")
  e <- expect_error(.readers(reg)$attach(), class = "taxaid_gbif_key_wrong_taxonomy")
  expect_match(conditionMessage(e), "key_backbone_id = 11")
})

test_that("a registry from a non-GBIF authority (WoRMS) is not compared; an offline COL build records no release, with a warning", {
  withr::local_options(TaxaID.gbif_taxonomy = COL)
  local_mocked_bindings(taxaid_col_release = function() stop("not called for WoRMS"))
  reg <- .build(9L)
  expect_identical(reg$meta$key_provenance, list(key_taxonomy = NA_character_))
  expect_no_error(suppressMessages(.readers(reg)$parent()))
  local_mocked_bindings(taxaid_col_release = function() stop(structure(class = c("taxaid_col_api_error", "error", "condition"),
                                                                       list(message = "offline", call = NULL))))
  w <- expect_warning(build_taxon_registry(.nm, run_id = "off", key_backbone_id = 1L, lookup = .lk), class = "taxaid_col_release_unverified")
  reg1 <- suppressWarnings(build_taxon_registry(.nm, run_id = "off", key_backbone_id = 1L, lookup = .lk))
  expect_identical(reg1$meta$key_provenance, list(key_taxonomy = COL))
})

test_that("PLANTED both ways: build stops BEFORE any request when key_backbone_id's taxonomy is not the session's", {
  local_mocked_bindings(taxaid_col_release = function() R8)
  no_lookup <- function(names, rank, context) stop("the lookup must not run")
  withr::local_options(TaxaID.gbif_taxonomy = COL)
  e <- expect_error(build_taxon_registry(.nm, run_id = "x", key_backbone_id = 11L, lookup = no_lookup),
                    class = "taxaid_gbif_key_wrong_taxonomy")
  expect_match(conditionMessage(e), "key_backbone_id = 1,")
  withr::local_options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c")
  e <- expect_error(build_taxon_registry(.nm, run_id = "x", key_backbone_id = 1L, lookup = no_lookup),
                    class = "taxaid_gbif_key_wrong_taxonomy")
  expect_match(conditionMessage(e), "key_backbone_id = 11,")
  # WoRMS ids are not GBIF keys: not checked under either taxonomy (the lookup runs)
  for (tx in list(BB, COL)) { # 6.5: NULL now means COL; the Backbone arm names BB
    withr::local_options(TaxaID.gbif_taxonomy = tx)
    expect_error(build_taxon_registry(.nm, run_id = "x", key_backbone_id = 9L, lookup = no_lookup), "the lookup must not run")
  }
})

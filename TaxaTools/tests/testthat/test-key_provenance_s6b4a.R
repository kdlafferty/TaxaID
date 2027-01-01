# S6b step 4a (12-16): GBIF key provenance at file boundaries. Offline: the COL release is mocked.
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
R8 <- list(key = "316165", alias = "COL26.8 XR", version = "2026-08-26", doi = "10.48580/dgyy9")
R11 <- list(key = "317037", alias = "COL26.11 XR", version = "2026-11-26", doi = "10.48580/xxxxx")
.under <- function(tax, rel = R8, env = parent.frame()) {
  withr::local_options(TaxaID.gbif_taxonomy = tax, .local_envir = env)
  local_mocked_bindings(taxaid_col_release = function() rel, .env = env)
}

.op_bb <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c") # S6b 6.5: this file's fixtures are GBIF Backbone keys/ids; restored on the
# LAST line (test-zzz_taxonomy_option_unset.R fails if it leaks). Unset, the session taxonomy is the Catalogue of Life.

test_that("the record names the taxonomy, and under COL the release GBIF serves (no network under the Backbone)", {
  .under(BB)
  local_mocked_bindings(taxaid_col_release = function() stop("no release lookup under the Backbone"))
  expect_identical(taxaid_key_provenance(), list(key_taxonomy = BB))
  .under(COL)
  expect_identical(taxaid_key_provenance(), list(key_taxonomy = COL, col_release = R8))
})

test_that("PLANTED: a record with NO key_taxonomy field is read as Backbone, so under COL keys stop and caches miss", {
  .under(COL)
  for (rec in list(NULL, list(), list(col_release = R8), list(key_taxonomy = NA_character_), list(key_taxonomy = ""))) {
    expect_error(taxaid_check_key_provenance(rec, "old file", "keys"), class = "taxaid_gbif_key_wrong_taxonomy")
    expect_false(taxaid_check_key_provenance(rec, "old file", "cache"))
  }
  .under(BB)
  for (rec in list(NULL, list())) {
    expect_true(taxaid_check_key_provenance(rec, "old file", "keys"))
    expect_true(taxaid_check_key_provenance(rec, "old file", "cache"))
  }
})

test_that("another taxonomy: keys stop naming both; caches miss", {
  .under(BB)
  e <- expect_error(taxaid_check_key_provenance(list(key_taxonomy = COL, col_release = R8), "k.rds", "keys"),
                    class = "taxaid_gbif_key_wrong_taxonomy")
  expect_match(conditionMessage(e), "Catalogue of Life XR.*GBIF Backbone")
  expect_false(taxaid_check_key_provenance(list(key_taxonomy = COL, col_release = R8), "c", "cache"))
})

test_that("under COL another recorded release: cache miss; keys warn (classed, naming both releases) and are used", {
  .under(COL, rel = R11)
  old <- list(key_taxonomy = COL, col_release = R8)
  expect_false(taxaid_check_key_provenance(old, "c", "cache"))
  w <- expect_warning(ok <- taxaid_check_key_provenance(old, "k.rds", "keys"), class = "taxaid_gbif_key_release_changed")
  expect_true(ok)
  expect_match(conditionMessage(w), "COL26.8 XR.*316165.*COL26.11 XR.*317037")
  # the same release: used silently
  .under(COL, rel = R8)
  expect_silent(expect_true(taxaid_check_key_provenance(old, "k.rds", "keys")))
  # a COL record with no release: keys warn, caches miss
  expect_warning(taxaid_check_key_provenance(list(key_taxonomy = COL), "k.rds", "keys"), class = "taxaid_gbif_key_release_changed")
  expect_false(taxaid_check_key_provenance(list(key_taxonomy = COL), "c", "cache"))
})

test_that("save/read round trip under each taxonomy writes list(keys, provenance)", {
  f <- withr::local_tempfile(fileext = ".rds")
  .under(BB)
  taxaid_save_keys(c(2333923L, 4269L), f)
  expect_identical(readRDS(f), list(keys = c("2333923", "4269"), provenance = list(key_taxonomy = BB)))
  expect_identical(taxaid_read_keys(f), c("2333923", "4269"))
  .under(COL)
  taxaid_save_keys(c("KV2G7", "6XMKV"), f)
  expect_identical(taxaid_read_keys(f), c("KV2G7", "6XMKV"))
})

test_that("PLANTED: an old bare-vector valid_keys.rds holding 4-digit Backbone family keys stops under COL", {
  # the exact gap shape checks cannot close: "4269" is a valid-looking COL id
  f <- withr::local_tempfile(fileext = ".rds")
  saveRDS(c("4269", "9586"), f)
  .under(COL)
  expect_identical(.gbif_taxon_key(c("4269", "9586"), "shape only", COL), c("4269", "9586")) # shape passes...
  expect_error(taxaid_read_keys(f), class = "taxaid_gbif_key_wrong_taxonomy")              # ...provenance stops it
  saveRDS(c(4269L, 9586L), f) # integer bare vector too
  expect_error(taxaid_read_keys(f), class = "taxaid_gbif_key_wrong_taxonomy")
  .under(BB)
  expect_identical(taxaid_read_keys(f), c("4269", "9586")) # still works under the Backbone
})

test_that("keys saved under the Backbone stop under COL, and COL keys stop under the Backbone", {
  f <- withr::local_tempfile(fileext = ".rds")
  .under(BB); taxaid_save_keys("4269", f)
  .under(COL); expect_error(taxaid_read_keys(f), class = "taxaid_gbif_key_wrong_taxonomy")
  taxaid_save_keys("4269", f) # a 4-digit COL id, recorded as COL
  .under(BB); expect_error(taxaid_read_keys(f), class = "taxaid_gbif_key_wrong_taxonomy")
})

test_that("an unknown taxonomy is refused", {
  expect_error(taxaid_key_provenance("not-a-checklist"), "must be taxaid_gbif_taxonomy")
  expect_error(taxaid_check_key_provenance(NULL, "x", "cache", taxonomy = "nope"), "must be taxaid_gbif_taxonomy")
})

test_that("census_genus_species() output carries key_provenance (Backbone, mocked children)", {
  .under(BB)
  local_mocked_bindings(.taxon_children = function(key, target_rank, taxonomy = NULL)
    list(data = data.frame(key = "1", canonicalName = "Sebastes miniatus", scientificName = "Sebastes miniatus",
                           rank = "SPECIES", taxonomicStatus = "ACCEPTED", stringsAsFactors = FALSE)))
  out <- suppressMessages(census_genus_species(c(Sebastes = "2333923"), verbose = FALSE))
  expect_identical(attr(out, "key_provenance"), list(key_taxonomy = BB))
})

.reset_warned <- function() rm(list = ls(.key_prov_state), envir = .key_prov_state)

test_that("SNAPSHOT, PLANTED release change: used and warned (classed, naming both releases), once per session per `what`", {
  .reset_warned(); on.exit(.reset_warned(), add = TRUE)
  .under(COL, rel = R11)
  old <- list(key_taxonomy = COL, col_release = R8)
  w <- expect_warning(ok <- taxaid_check_key_provenance(old, "download cache", "snapshot"), class = "taxaid_gbif_key_release_changed")
  expect_true(ok)
  expect_match(conditionMessage(w), "COL26.8 XR.*316165.*COL26.11 XR.*317037")
  expect_silent(expect_true(taxaid_check_key_provenance(old, "download cache", "snapshot"))) # once per what
  expect_warning(taxaid_check_key_provenance(old, "tile cache", "snapshot"), class = "taxaid_gbif_key_release_changed") # another what
  # snapshot still misses on another taxonomy, including no record (read as Backbone)
  expect_false(taxaid_check_key_provenance(NULL, "download cache", "snapshot"))
  expect_false(taxaid_check_key_provenance(list(key_taxonomy = BB), "download cache", "snapshot"))
  # cache kind still misses on a release change
  expect_false(taxaid_check_key_provenance(old, "download cache", "cache"))
  # keys kind warns every time (not once)
  expect_warning(taxaid_check_key_provenance(old, "k.rds", "keys"), class = "taxaid_gbif_key_release_changed")
  expect_warning(taxaid_check_key_provenance(old, "k.rds", "keys"), class = "taxaid_gbif_key_release_changed")
})

test_that("OFFLINE release lookup: keys and snapshots are used with taxaid_col_release_unverified; caches miss", {
  .reset_warned(); on.exit(.reset_warned(), add = TRUE)
  withr::local_options(TaxaID.gbif_taxonomy = COL)
  local_mocked_bindings(taxaid_col_release = function() stop(structure(class = c("taxaid_col_api_error", "error", "condition"),
                                                                       list(message = "offline", call = NULL))))
  rec <- list(key_taxonomy = COL, col_release = R8)
  expect_warning(ok <- taxaid_check_key_provenance(rec, "download cache", "snapshot"), class = "taxaid_col_release_unverified")
  expect_true(ok)
  expect_silent(expect_true(taxaid_check_key_provenance(rec, "download cache", "snapshot")))
  expect_warning(expect_true(taxaid_check_key_provenance(rec, "k.rds", "keys")), class = "taxaid_col_release_unverified")
  expect_false(taxaid_check_key_provenance(rec, "counts cache", "cache"))
  # another taxonomy is decided before any lookup: still a miss / a stop, offline or not
  expect_false(taxaid_check_key_provenance(NULL, "download cache", "snapshot"))
  expect_error(taxaid_check_key_provenance(NULL, "k.rds", "keys"), class = "taxaid_gbif_key_wrong_taxonomy")
  # a non-API error is NOT swallowed
  local_mocked_bindings(taxaid_col_release = function() stop("bug"))
  expect_error(taxaid_check_key_provenance(rec, "download cache", "snapshot"), "bug")
})

options(.op_bb) # S6b 6.5: restore (see the top of this file)

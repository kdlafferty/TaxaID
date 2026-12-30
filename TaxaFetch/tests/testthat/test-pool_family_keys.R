# pool_family_keys() (col-pool-families, 12-17): the family keys an occurrence pool is requested by, derived per GENUS from
# GBIF's own match in the session taxonomy -- the classification GBIF's occurrence index files records under. Mugu COL-A
# requested families from Global Names names (verify_taxon_names data source 1: Epinephelus -> Serranidae, Girella ->
# Girellidae) while GBIF indexes COL XR (Epinephelidae D56XK, Kyphosidae KVFSZ): 17 genera lost every record (probe
# col_family_probe, 12-17). Under COL: one v2 species/match per genus (checklistKey = session COL, kingdom/phylum context),
# read as JSON through .gbif_match_get() (mockable). Under the Backbone: rgbif::name_backbone(), as final7's top-up did.
# Family keys/names/ranks are the probes' real answers (col_family_probe, col_family_probe2); GENUS keys are placeholders. Offline.
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
.cls <- function(...) { e <- list(...); lapply(seq(1, length(e), by = 3), function(i) list(key = e[[i]], name = e[[i + 1]], rank = e[[i + 2]])) }
.v2 <- function(key, name, rank, cls, status = "ACCEPTED", match = "EXACT", accepted = NULL) {
  u <- list(key = key, name = name, rank = rank, status = status)
  list(usage = u, acceptedUsage = accepted, classification = cls, diagnostics = list(matchType = match))
}
V2 <- list(
  Epinephelus = .v2("6TV5", "Epinephelus", "GENUS", .cls("N", "Animalia", "KINGDOM", "CH2", "Chordata", "PHYLUM", "D56XK", "Epinephelidae", "FAMILY", "6TV5", "Epinephelus", "GENUS")),
  Girella     = .v2("6WD7", "Girella", "GENUS", .cls("N", "Animalia", "KINGDOM", "CH2", "Chordata", "PHYLUM", "KVFSZ", "Kyphosidae", "FAMILY", "6WD7", "Girella", "GENUS")),
  Mugil       = .v2("KVKFM", "Mugil", "GENUS", .cls("N", "Animalia", "KINGDOM", "CH2", "Chordata", "PHYLUM", "KVH3R", "Mugilidae", "FAMILY", "KVKFM", "Mugil", "GENUS")),
  # a genus filed in a subfamily: the FAMILY entry is still the family (Gobiidae), never the subfamily
  Clevelandia = .v2("3K2Q", "Clevelandia", "GENUS", .cls("N", "Animalia", "KINGDOM", "CH2", "Chordata", "PHYLUM", "KV98Z", "Gobiidae", "FAMILY",
                                                         "KVLX8", "Oxudercinae", "SUBFAMILY", "3K2Q", "Clevelandia", "GENUS")),
  # a synonym genus: the ACCEPTED usage's classification gives the family
  Sardinops   = .v2("9ZZQ", "Sardinops", "GENUS", .cls("N", "Animalia", "KINGDOM", "CH2", "Chordata", "PHYLUM", "D53Q4", "Alosidae", "FAMILY", "9ZZA", "Sardinops", "GENUS"),
                    status = "SYNONYM", accepted = list(key = "9ZZA", name = "Sardinops", rank = "GENUS")),
  Nomatchia   = list(usage = NULL, classification = list(), diagnostics = list(matchType = "NONE")),
  Higheria    = .v2("CH2", "Chordata", "PHYLUM", .cls("N", "Animalia", "KINGDOM", "CH2", "Chordata", "PHYLUM"), match = "HIGHERRANK"),
  Nofamilia   = .v2("QQ1", "Nofamilia", "GENUS", .cls("N", "Animalia", "KINGDOM", "CH2", "Chordata", "PHYLUM", "QQ1", "Nofamilia", "GENUS")))
.fake_v2 <- function(seen = NULL) function(url, ...) {
  if (!is.null(seen)) assign("urls", c(get("urls", envir = seen), url), envir = seen)
  q <- httr2::url_parse(url)$query; V2[[q$scientificName]] }
.genera <- function(g) data.frame(genus = g, kingdom = rep("Animalia", length(g)), phylum = rep("Chordata", length(g)), stringsAsFactors = FALSE)   # rep(): data.frame(scalar, character(0)) errors

test_that("COL: Epinephelus is requested by Epinephelidae (D56XK), the family GBIF's index uses -- NOT Global Names' Serranidae", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_match_get = .fake_v2(seen))
  local_mocked_bindings(name_backbone = function(...) stop("rgbif name_backbone must not be used under COL"), .package = "rgbif")
  out <- pool_family_keys(.genera(c("Epinephelus", "Girella", "Mugil")))
  expect_identical(out$family, c("Epinephelidae", "Kyphosidae", "Mugilidae"))
  expect_identical(out$family_key, c("D56XK", "KVFSZ", "KVH3R"))
  expect_identical(out$genus_key, c("6TV5", "6WD7", "KVKFM"))
  expect_false(any(out$family %in% c("Serranidae", "Girellidae")))            # the Global Names families that lost the records
  expect_true(all(c("genus", "kingdom", "phylum") %in% names(out)))           # the input's columns are kept, first
  expect_identical(names(out)[1:3], c("genus", "kingdom", "phylum"))
  # one v2 match per genus, naming the session checklist, the genus rank and the context
  expect_length(seen$urls, 3L)
  expect_true(all(grepl("/v2/species/match", seen$urls, fixed = TRUE)))
  expect_true(all(grepl(paste0("checklistKey=", COL), seen$urls, fixed = TRUE)))
  expect_true(all(grepl("phylum=Chordata", seen$urls, fixed = TRUE)) && all(grepl("kingdom=Animalia", seen$urls, fixed = TRUE)))
  expect_true(all(grepl("taxonRank=GENUS", seen$urls, fixed = TRUE)))   # col-pool-context: v2 reads taxonRank, not rank
  expect_false(any(grepl("[?&]rank=", seen$urls)))
})

test_that("COL: the FAMILY entry of the classification is used (a genus in a subfamily is requested by its family, never the subfamily)", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_match_get = .fake_v2())
  out <- pool_family_keys(.genera("Clevelandia"))
  expect_identical(out$family, "Gobiidae"); expect_identical(out$family_key, "KV98Z")
  expect_false(identical(out$family_key, "KVLX8"))
})

test_that("COL: a synonym genus takes the ACCEPTED usage's key and family", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_match_get = .fake_v2())
  out <- pool_family_keys(.genera("Sardinops"))
  expect_identical(out$genus_key, "9ZZA"); expect_identical(out$family_key, "D53Q4"); expect_identical(out$family, "Alosidae")
})

test_that("(b) a genus with no match or a HIGHERRANK match: classed warning, row KEPT and reported; no FAMILY entry -> its own genus key (col-pool-context)", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_match_get = .fake_v2())
  w <- NULL
  out <- withCallingHandlers(pool_family_keys(.genera(c("Mugil", "Nomatchia", "Higheria", "Nofamilia"))),
                             taxaid_pool_family_unresolved = function(c) { w <<- c; invokeRestart("muffleWarning") })
  expect_s3_class(w, "taxaid_pool_family_unresolved")
  expect_match(conditionMessage(w), "Nomatchia"); expect_match(conditionMessage(w), "Higheria"); expect_false(grepl("Nofamilia", conditionMessage(w), fixed = TRUE))
  expect_identical(nrow(out), 4L)                                              # never silently dropped
  expect_identical(out$genus, c("Mugil", "Nomatchia", "Higheria", "Nofamilia"))
  expect_identical(out$family_key, c("KVH3R", NA, NA, "QQ1"))                  # Nofamilia: requested by its genus key
  expect_identical(out$genus_key[3], NA_character_)                            # a HIGHERRANK key (the phylum) is never used as the genus key
  expect_identical(out$pool_family_status, c("ok", "no_match", "higher_rank", "ok_genus_key"))
})

test_that("(b) PLANTED: the warning fires on its own (not only alongside other output) and a fully resolved set raises none", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_match_get = .fake_v2())
  expect_warning(pool_family_keys(.genera("Higheria")), class = "taxaid_pool_family_unresolved")
  expect_no_warning(pool_family_keys(.genera(c("Mugil", "Girella"))))
})

test_that("(a) Backbone: the family keys are final7's, byte-identical, from rgbif::name_backbone -- no v2 request", {
  op <- options(TaxaID.gbif_taxonomy = BB); on.exit(options(op), add = TRUE)
  # final7's Backbone answers (requested_keys_final7.txt holds 4279, 8597, 7332, 8621; col_family_probe 12-17)
  bb <- list(Girella = c(usageKey = 2394331, familyKey = 4279, family = "Kyphosidae"),
             Epinephelus = c(usageKey = 2388728, familyKey = 8597, family = "Serranidae"),
             Harengula = c(usageKey = 2417050, familyKey = 7332, family = "Clupeidae"),
             Hemilepidotus = c(usageKey = 2335297, familyKey = 8621, family = "Cottidae"))
  calls <- list()
  local_mocked_bindings(name_backbone = function(name, ...) {
    calls[[length(calls) + 1L]] <<- c(list(name = name), list(...)); b <- bb[[name]]
    tibble::tibble(usageKey = as.integer(b[["usageKey"]]), scientificName = name, canonicalName = name, rank = "GENUS", status = "ACCEPTED",
                   matchType = "EXACT", kingdom = "Animalia", phylum = "Chordata", family = b[["family"]], familyKey = as.integer(b[["familyKey"]]),
                   genus = name, genusKey = as.integer(b[["usageKey"]])) }, .package = "rgbif")
  local_mocked_bindings(.gbif_match_get = function(...) stop("no v2 request under the Backbone"))
  out <- pool_family_keys(.genera(names(bb)))
  pinned <- data.frame(genus = names(bb), kingdom = "Animalia", phylum = "Chordata",
                       genus_key = c("2394331", "2388728", "2417050", "2335297"),
                       family = c("Kyphosidae", "Serranidae", "Clupeidae", "Cottidae"),
                       family_key = c("4279", "8597", "7332", "8621"),
                       pool_family_status = "ok", stringsAsFactors = FALSE)
  expect_identical(out[, names(pinned)], pinned)
  expect_length(calls, 4L)
  expect_true(all(vapply(calls, function(a) identical(a$rank, "genus") && identical(a$phylum, "Chordata") && identical(a$kingdom, "Animalia"), logical(1))))
  expect_true(all(vapply(calls, function(a) identical(a$checklistKey, BB), logical(1))))   # the session taxonomy, named
})

test_that("input checks: a data frame with a genus column; an empty input returns 0 rows with the output columns", {
  expect_error(pool_family_keys(c("Mugil")), "data frame")
  expect_error(pool_family_keys(data.frame(family = "Mugilidae")), "genus")
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_match_get = function(...) stop("no request for an empty input"))
  e <- pool_family_keys(.genera(character(0)))
  expect_identical(nrow(e), 0L)
  expect_true(all(c("genus_key", "family", "family_key", "pool_family_status") %in% names(e)))
})

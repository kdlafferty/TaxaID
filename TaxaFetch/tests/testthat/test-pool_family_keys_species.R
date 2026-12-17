# pool_family_keys() species fallback (col-pool-families v3, 12-17). Under the Catalogue of Life a bare genus match with only
# kingdom/phylum context can come back HIGHERRANK at the phylum (Mugu: Micropterus -> Chordata, PHYLUM; Poecilia too), and the
# match objects' class names are NCBI's (Actinopteri), not COL's (Teleostei), so passing them is no general fix. When genus_df has
# an optional `species` column (one matched binomial per genus), a genus that comes back no_match / higher_rank is resolved by
# matching that binomial under the session taxonomy with the same context and taking the GENUS and FAMILY entries of ITS
# classification (binomial matched EXACT, or a synonym resolved to an accepted SPECIES): same genus -> "ok_via_species"; a binomial
# COL files under ANOTHER genus (a rename, common and legitimate under COL: Hyperprosopon anale -> Hypocritichthys analis) ->
# "ok_via_species_genus_changed" with the NEW genus's key (the presence guard then looks for its records there), named in the message.
# FUZZY / HIGHERRANK / NONE / a non-SPECIES answer -> "species_unresolved" (unresolved warning). Fixture keys: Centrarchidae KV2DK
# is real (probe2); genus keys are placeholders. Offline.
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
.cl <- function(...) { e <- list(...); lapply(seq(1, length(e), by = 3), function(i) list(key = e[[i]], name = e[[i + 1]], rank = e[[i + 2]])) }
.ans <- list(
  "Micropterus" = list(usage = list(key = "CH2", name = "Chordata", rank = "PHYLUM", status = "ACCEPTED"),
                       classification = .cl("N", "Animalia", "KINGDOM", "CH2", "Chordata", "PHYLUM"), diagnostics = list(matchType = "HIGHERRANK")),
  "Micropterus salmoides" = list(usage = list(key = "4QHKG", name = "Micropterus salmoides", rank = "SPECIES", status = "ACCEPTED"),
                                 classification = .cl("N", "Animalia", "KINGDOM", "CH2", "Chordata", "PHYLUM", "TEL", "Teleostei", "CLASS",
                                                      "CEN", "Centrarchiformes", "ORDER", "KV2DK", "Centrarchidae", "FAMILY", "MIC1", "Micropterus", "GENUS",
                                                      "4QHKG", "Micropterus salmoides", "SPECIES"),
                                 diagnostics = list(matchType = "EXACT")),
  # a binomial COL files under ANOTHER genus (a rename): accepted, with the NEW genus's key
  "Micropterus treculii" = list(usage = list(key = "LEP9", name = "Lepomis treculii", rank = "SPECIES", status = "ACCEPTED"),
                                classification = .cl("N", "Animalia", "KINGDOM", "KV2DK", "Centrarchidae", "FAMILY", "LEP1", "Lepomis", "GENUS",
                                                     "LEP9", "Lepomis treculii", "SPECIES"),
                                diagnostics = list(matchType = "EXACT")),
  # a FUZZY binomial: never used
  "Poecilia latipina" = list(usage = list(key = "PL9", name = "Poecilia latipinna", rank = "SPECIES", status = "ACCEPTED"),
                             classification = .cl("N", "Animalia", "KINGDOM", "KVMHX", "Poeciliidae", "FAMILY", "POE1", "Poecilia", "GENUS",
                                                  "PL9", "Poecilia latipinna", "SPECIES"),
                             diagnostics = list(matchType = "FUZZY")),
  "Poecilia" = list(usage = list(key = "CH2", name = "Chordata", rank = "PHYLUM", status = "ACCEPTED"),
                    classification = .cl("N", "Animalia", "KINGDOM", "CH2", "Chordata", "PHYLUM"), diagnostics = list(matchType = "HIGHERRANK")),
  "Mugil" = list(usage = list(key = "KVKFM", name = "Mugil", rank = "GENUS", status = "ACCEPTED"),
                 classification = .cl("N", "Animalia", "KINGDOM", "KVH3R", "Mugilidae", "FAMILY", "KVKFM", "Mugil", "GENUS"), diagnostics = list(matchType = "EXACT")))
.fake <- function(seen) function(url, ...) {
  assign("urls", c(get("urls", envir = seen), url), envir = seen)
  .ans[[httr2::url_parse(url)$query$scientificName]] }
.df <- function(genus, species) data.frame(genus = genus, kingdom = rep("Animalia", length(genus)), phylum = rep("Chordata", length(genus)),
                                           species = species, stringsAsFactors = FALSE)

test_that("PLANTED Micropterus: genus HIGHERRANK (Chordata) -> its binomial's COL classification gives genus + Centrarchidae; status ok_via_species, reported", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_match_get = .fake(seen))
  expect_message(out <- pool_family_keys(.df(c("Micropterus", "Mugil"), c("Micropterus salmoides", "Mugil cephalus"))), "Micropterus")
  expect_identical(out$pool_family_status, c("ok_via_species", "ok"))
  expect_identical(out$family, c("Centrarchidae", "Mugilidae")); expect_identical(out$family_key, c("KV2DK", "KVH3R"))
  expect_identical(out$genus_key, c("MIC1", "KVKFM"))                       # the GENUS entry of the binomial's classification
  # requests: genus Micropterus, then the binomial (same context, no rank=GENUS); Mugil resolved at genus rank needs no species request
  expect_length(seen$urls, 3L)
  sp <- seen$urls[grepl("Micropterus%20salmoides|Micropterus\\+salmoides", seen$urls)]
  expect_length(sp, 1L)
  expect_match(sp, paste0("checklistKey=", COL), fixed = TRUE); expect_match(sp, "phylum=Chordata", fixed = TRUE)
  expect_false(grepl("rank=GENUS", sp, fixed = TRUE))
  expect_false(any(grepl("Mugil%20cephalus|Mugil\\+cephalus", seen$urls)))
})

test_that("no species column (or NA for that genus): behaviour unchanged -- higher_rank + the classed unresolved warning, no species request", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_match_get = .fake(seen))
  d <- data.frame(genus = "Micropterus", kingdom = "Animalia", phylum = "Chordata", stringsAsFactors = FALSE)
  expect_warning(out <- pool_family_keys(d), class = "taxaid_pool_family_unresolved")
  expect_identical(out$pool_family_status, "higher_rank"); expect_length(seen$urls, 1L)
  seen$urls <- character(0)
  expect_warning(out2 <- pool_family_keys(.df("Micropterus", NA_character_)), class = "taxaid_pool_family_unresolved")
  expect_identical(out2$pool_family_status, "higher_rank"); expect_length(seen$urls, 1L)
})

test_that("PLANTED rename: a binomial COL files under ANOTHER genus is accepted with the NEW genus's key -- ok_via_species_genus_changed, named", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_match_get = .fake(seen))
  expect_message(out <- pool_family_keys(.df("Micropterus", "Micropterus treculii")), "Micropterus.*Lepomis")
  expect_identical(out$pool_family_status, "ok_via_species_genus_changed")
  expect_identical(out$genus_key, "LEP1"); expect_identical(out$family, "Centrarchidae"); expect_identical(out$family_key, "KV2DK")
  expect_no_warning(pool_family_keys(.df("Micropterus", "Micropterus treculii")))
})

test_that("PLANTED: a FUZZY binomial is never used -- species_unresolved, unresolved warning, no keys", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_match_get = .fake(seen))
  w <- NULL
  out <- withCallingHandlers(pool_family_keys(.df("Poecilia", "Poecilia latipina")),
                             taxaid_pool_family_unresolved = function(c) { w <<- c; invokeRestart("muffleWarning") })
  expect_s3_class(w, "taxaid_pool_family_unresolved"); expect_match(conditionMessage(w), "species_unresolved")
  expect_identical(out$pool_family_status, "species_unresolved")
  expect_identical(out$family_key, NA_character_); expect_identical(out$genus_key, NA_character_)
})

test_that("the downstream guards treat both ok_via_* statuses as placed", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  pk <- data.frame(genus = c("Micropterus", "Hyperprosopon"), genus_key = c("MIC1", "HYP2"), family = "Centrarchidae", family_key = c("KV2DK", "KV76S"),
                   pool_family_status = c("ok_via_species", "ok_via_species_genus_changed"), stringsAsFactors = FALSE)
  local_mocked_bindings(.gbif_search_get = function(...) stop("covered: no count"))
  expect_identical(check_pool_family_coverage(pk, c("KV2DK", "KV76S"))$coverage, c("family_requested", "family_requested"))
  expect_identical(check_pool_genus_presence(pk, data.frame(genusKey = c("MIC1", "HYP2")))$presence, c("in_raw", "in_raw"))
})

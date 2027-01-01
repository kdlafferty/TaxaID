# pool_family_keys(): the ACCEPTED usage of a genus match must itself be a genus (30 Dec 2026). In the COL XR checklist the
# name "Tedania" (taxonRank=GENUS) matches usage BDYF9 (GENUS, AMBIGUOUS_SYNONYM) whose acceptedUsage is 85KWW, the SUBGENUS
# Tedania (Tedania); the genus is BDYF8, the GENUS entry of the match's classification. Taking the accepted key unchecked put
# the subgenus key in genus_key: check_pool_genus_presence() then found no download row under it (the records carry genusKey
# BDYF8), and a genus requested by its own key would have downloaded the subgenus only.
# Offline: .gbif_match_get() is mocked; keys and names mirror the real COL XR answer.
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
.cls <- function(...) { e <- list(...); lapply(seq(1, length(e), by = 3), function(i) list(key = e[[i]], name = e[[i + 1]], rank = e[[i + 2]])) }
.m <- function(usage, accepted, cls) list(usage = usage, acceptedUsage = accepted, classification = cls, diagnostics = list(matchType = "EXACT"))
TED_CLS <- .cls("N", "Animalia", "KINGDOM", "B8TXQ", "Porifera", "PHYLUM", "84KTV", "Tedaniidae", "FAMILY",
                "BDYF8", "Tedania", "GENUS", "85KWW", "Tedania", "SUBGENUS")
TED <- .m(list(key = "BDYF9", name = "Tedania Gray, 1867", rank = "GENUS", status = "AMBIGUOUS_SYNONYM"),
          list(key = "85KWW", name = "Tedania (Tedania) Gray, 1867", rank = "SUBGENUS"), TED_CLS)
SYN_GENUS <- .m(list(key = "OLD1", name = "Oldgenus", rank = "GENUS", status = "SYNONYM"),
                list(key = "NEW1", name = "Newgenus", rank = "GENUS"),
                .cls("N", "Animalia", "KINGDOM", "F1", "Famidae", "FAMILY", "NEW1", "Newgenus", "GENUS"))
NO_GENUS <- .m(list(key = "X1", name = "Oddgenus", rank = "GENUS", status = "SYNONYM"),
               list(key = "X2", name = "Oddgenus (Oddgenus)", rank = "SUBGENUS"),
               .cls("N", "Animalia", "KINGDOM", "F2", "Oddidae", "FAMILY", "X2", "Oddgenus", "SUBGENUS"))
.fake <- function(url, ...) switch(httr2::url_parse(url)$query$scientificName, Tedania = TED, Oldgenus = SYN_GENUS, Oddgenus = NO_GENUS,
                                   stop("unexpected request: ", url))
.g <- function(g) data.frame(genus = g, kingdom = "Animalia", phylum = "Porifera", stringsAsFactors = FALSE)

test_that("PLANTED: a genus synonym accepted as a SUBGENUS gets the GENUS key of the classification, not the subgenus key", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_match_get = .fake)
  out <- suppressMessages(pool_family_keys(.g("Tedania")))
  expect_identical(out$genus_key, "BDYF8")
  expect_false(identical(out$genus_key, "85KWW"))
  expect_identical(out$family_key, "84KTV")
  expect_identical(out$pool_family_status, "ok")
})

test_that("a genus synonym accepted as a GENUS still takes the accepted key (unchanged)", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_match_get = .fake)
  out <- suppressMessages(pool_family_keys(.g("Oldgenus")))
  expect_identical(out$genus_key, "NEW1"); expect_identical(out$family_key, "F1"); expect_identical(out$pool_family_status, "ok")
})

test_that("EMPTY case: an accepted SUBGENUS with no GENUS entry is not placed (higher_rank, listed unresolved), never the subgenus key", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_match_get = .fake)
  out <- suppressMessages(suppressWarnings(pool_family_keys(.g("Oddgenus"))))
  expect_identical(out$pool_family_status, "higher_rank")
  expect_true(is.na(out$genus_key)); expect_true(is.na(out$family_key))
  expect_identical(attr(out, "pool_family_unresolved")$genus, "Oddgenus")
})

test_that("the cache key names the corrected request (v3): an entry written before the fix is never read", {
  p2 <- .pool_family_cache_path(tempdir(), COL, "Tedania", list())
  expect_match(basename(p2), "_pool_family\\.rds$")
  expect_false(identical(p2, file.path(tempdir(), paste0(rlang::hash(list("pool_family_keys_v2", COL, "Tedania", list())), "_pool_family.rds"))))
})

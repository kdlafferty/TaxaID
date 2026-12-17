# get_keys_from_context() accepted_rank (col-pool-families, 12-17): gbif_rank is the rank of the usage GBIF MATCHED, but usageKey
# is the ACCEPTED key (S6b 4b). For a synonym the two differ: Mugu COL-A asked for "Oxudercidae" (KVLX7, FAMILY, SYNONYM), got
# usageKey KVLX8 = Oxudercinae, a SUBFAMILY, and the driver's FAMILY-rank filter read gbif_rank (FAMILY) and let it through
# (col_family_probe2, 12-17). New column accepted_rank: the rank of the usage usageKey points to -- gbif_rank itself when the match
# is accepted (no request), else looked up once through .gkfc_accepted_rank() (mockable). It sits just before verbatim_usageKey,
# which stays the LAST column (S6b 4b pin). Keys are the probe's real COL answers. Offline.
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
.rec <- list(
  Oxudercidae = data.frame(usageKey = "KVLX7", scientificName = "Oxudercidae Günther, 1861", rank = "FAMILY", status = "SYNONYM",
                           acceptedUsageKey = "KVLX8", acceptedScientificName = "Oxudercinae Günther, 1861", matchType = "EXACT",
                           stringsAsFactors = FALSE),
  Gobiidae = data.frame(usageKey = "KV98Z", scientificName = "Gobiidae Cuvier, 1816", rank = "FAMILY", status = "ACCEPTED",
                        matchType = "EXACT", stringsAsFactors = FALSE))
.fam <- function(f) data.frame(kingdom = "Animalia", phylum = "Chordata", family = f, stringsAsFactors = FALSE)

test_that("PLANTED synonym family -> subfamily: accepted_rank = SUBFAMILY while gbif_rank says FAMILY (the 12-17 leak)", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  asked <- character(0)
  local_mocked_bindings(name_backbone = function(name, ...) .rec[[name]], .package = "rgbif")
  local_mocked_bindings(.gkfc_accepted_rank = function(key, taxonomy, ...) { asked <<- c(asked, key); c(KVLX8 = "SUBFAMILY")[[key]] })
  out <- suppressMessages(get_keys_from_context(.fam(c("Oxudercidae", "Gobiidae"))))
  expect_identical(out$usageKey, c("KVLX8", "KV98Z"))
  expect_identical(out$gbif_rank, c("FAMILY", "FAMILY"))                     # unchanged: the matched usage's rank
  expect_identical(out$accepted_rank, c("SUBFAMILY", "FAMILY"))
  expect_identical(asked, "KVLX8")                                           # one lookup, for the synonym only
  # the driver's filter on accepted_rank now refuses the subfamily; on gbif_rank (today) it let it through
  expect_identical(toupper(out$accepted_rank) %in% "FAMILY", c(FALSE, TRUE))
  expect_identical(toupper(out$gbif_rank) %in% "FAMILY", c(TRUE, TRUE))
})

test_that("column order: accepted_rank immediately before verbatim_usageKey, which stays LAST (also with return_keys)", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  local_mocked_bindings(name_backbone = function(name, ...) .rec[[name]], .package = "rgbif")
  local_mocked_bindings(.gkfc_accepted_rank = function(key, taxonomy, ...) "SUBFAMILY")
  for (rk in c(FALSE, TRUE)) {
    out <- suppressMessages(get_keys_from_context(.fam("Oxudercidae"), return_keys = rk))
    n <- names(out)
    expect_identical(utils::tail(n, 2L), c("accepted_rank", "verbatim_usageKey"))
  }
})

test_that("an accepted match makes no lookup; a failed lookup gives NA (classed warning), never the matched rank", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  local_mocked_bindings(name_backbone = function(name, ...) .rec[[name]], .package = "rgbif")
  local_mocked_bindings(.gkfc_accepted_rank = function(...) stop("no lookup for an accepted match"))
  out <- suppressMessages(get_keys_from_context(.fam("Gobiidae")))
  expect_identical(out$accepted_rank, "FAMILY")
  local_mocked_bindings(.gkfc_accepted_rank = function(...) NA_character_)
  expect_warning(out2 <- suppressMessages(get_keys_from_context(.fam("Oxudercidae"))), class = "taxaid_gkfc_accepted_rank_unknown")
  expect_identical(out2$accepted_rank, NA_character_)
})

test_that("Backbone: an accepted match's accepted_rank is its gbif_rank and no lookup is made (Backbone output otherwise unchanged)", {
  op <- options(TaxaID.gbif_taxonomy = BB); on.exit(options(op), add = TRUE, after = FALSE)
  local_mocked_bindings(name_backbone = function(name, ...) list(usageKey = 8597L, matchType = "EXACT", rank = "FAMILY", status = "ACCEPTED"), .package = "rgbif")
  local_mocked_bindings(.gkfc_accepted_rank = function(...) stop("no lookup for an accepted match"))
  out <- suppressMessages(get_keys_from_context(.fam("Serranidae")))
  expect_identical(out$usageKey, "8597"); expect_identical(out$gbif_rank, "FAMILY"); expect_identical(out$accepted_rank, "FAMILY")
  expect_identical(setdiff(names(out), "accepted_rank"), c(names(.fam("x")), "usageKey", "matchType", "gbif_rank", "verbatim_usageKey"))
})


test_that("v1b: with cache_dir a looked-up accepted rank is cached -- a rerun makes NO lookup; an NA answer is never cached", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  cd <- tempfile("gkfc_ar_"); on.exit(unlink(cd, recursive = TRUE), add = TRUE)
  local_mocked_bindings(name_backbone = function(name, ...) .rec[[name]], .package = "rgbif")
  # a COL cache write records the COL release (key provenance, S6b 4a): stub it offline, as the S6b provenance tests do
  local_mocked_bindings(taxaid_col_release = function() list(key = "316165", alias = "COL26.8 XR", version = "2026-08-26",
                                                             doi = "10.48580/dgyy9"), .package = "TaxaTools")
  n <- 0L
  local_mocked_bindings(.gkfc_accepted_rank = function(key, taxonomy, ...) { n <<- n + 1L; "SUBFAMILY" })
  a <- suppressMessages(get_keys_from_context(.fam("Oxudercidae"), cache_dir = cd))
  expect_identical(a$accepted_rank, "SUBFAMILY"); expect_identical(n, 1L)
  local_mocked_bindings(.gkfc_accepted_rank = function(...) stop("cache hit expected: no lookup"))
  b <- suppressMessages(get_keys_from_context(.fam("Oxudercidae"), cache_dir = cd))
  expect_identical(b$accepted_rank, "SUBFAMILY")
  # PLANTED: a lookup that answers NA is not cached -- the next run asks again
  cd2 <- tempfile("gkfc_ar2_"); on.exit(unlink(cd2, recursive = TRUE), add = TRUE)
  m <- 0L
  local_mocked_bindings(.gkfc_accepted_rank = function(key, taxonomy, ...) { m <<- m + 1L; NA_character_ })
  expect_warning(c1 <- suppressMessages(get_keys_from_context(.fam("Oxudercidae"), cache_dir = cd2)), class = "taxaid_gkfc_accepted_rank_unknown")
  expect_warning(c2 <- suppressMessages(get_keys_from_context(.fam("Oxudercidae"), cache_dir = cd2)), class = "taxaid_gkfc_accepted_rank_unknown")
  expect_identical(m, 2L)                                                   # NA was not cached: asked both times
  expect_identical(c2$accepted_rank, NA_character_)
  expect_length(list.files(cd2, pattern = "_gbif_accepted_rank[.]rds$"), 0L)
})

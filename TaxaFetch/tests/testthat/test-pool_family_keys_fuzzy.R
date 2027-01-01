# pool_family_keys(): a FUZZY genus match (review rc1 F7, 30 Dec 2026). A genus matched only FUZZY is a different spelling:
# a typo ("Grateloupa" -> Grateloupia) or a genus the taxonomy does not hold matched to a near-homonym in ANOTHER family
# ("Sebastas" -> Sebastapistes, Scorpaenidae, when Sebastes, Sebastidae, was meant). Requesting the near-homonym's family
# misses the genus's own records and the coverage/presence checks then vouch for the wrong genus, so by default a FUZZY genus
# is NOT placed (status "fuzzy_match", unresolved warning), unless an EXACT binomial places it. `accept_fuzzy = TRUE` places
# it ("ok_fuzzy"). Either way the fuzzy answers are listed in attr(, "pool_family_fuzzy") and counted in a message.
# Offline: .gbif_match_get() and rgbif::name_backbone() are mocked; keys are placeholders.
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
.cls <- function(...) { e <- list(...); lapply(seq(1, length(e), by = 3), function(i) list(key = e[[i]], name = e[[i + 1]], rank = e[[i + 2]])) }
.v2 <- function(key, name, rank, cls, match = "EXACT") list(usage = list(key = key, name = name, rank = rank, status = "ACCEPTED"),
                                                         classification = cls, diagnostics = list(matchType = match))
SEB_FUZZY <- .v2("SBP1", "Sebastapistes", "GENUS", .cls("N", "Animalia", "KINGDOM", "CH2", "Chordata", "PHYLUM", "SCO1", "Scorpaenidae", "FAMILY",
                                                       "SBP1", "Sebastapistes", "GENUS"), match = "FUZZY")
SEB_SP <- .v2("SMIN", "Sebastes miniatus", "SPECIES", .cls("N", "Animalia", "KINGDOM", "CH2", "Chordata", "PHYLUM", "SEB0", "Sebastidae", "FAMILY",
                                                         "SEBG", "Sebastes", "GENUS", "SMIN", "Sebastes miniatus", "SPECIES"))
MUG_EXACT <- .v2("KVKFM", "Mugil", "GENUS", .cls("N", "Animalia", "KINGDOM", "CH2", "Chordata", "PHYLUM", "KVH3R", "Mugilidae", "FAMILY",
                                                "KVKFM", "Mugil", "GENUS"))
.fake <- function(seen = NULL) function(url, ...) {
  if (!is.null(seen)) assign("urls", c(get("urls", envir = seen), url), envir = seen)
  switch(httr2::url_parse(url)$query$scientificName, Sebastas = SEB_FUZZY, Mugil = MUG_EXACT, "Sebastes miniatus" = SEB_SP,
         stop("unexpected request: ", url))
}
.g <- function(g, ...) data.frame(genus = g, kingdom = rep("Animalia", length(g)), phylum = rep("Chordata", length(g)), ..., stringsAsFactors = FALSE)

test_that("PLANTED default: a FUZZY genus is NOT placed -- fuzzy_match, no keys, unresolved warning, listed and messaged", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_match_get = .fake())
  w <- NULL
  expect_message(withCallingHandlers(out <- pool_family_keys(.g(c("Sebastas", "Mugil"))),
                                     taxaid_pool_family_unresolved = function(cnd) { w <<- cnd; invokeRestart("muffleWarning") }),
                 "1 genus/genera matched only FUZZY.*Sebastas -> Sebastapistes \\(Scorpaenidae\\).*NOT placed")
  expect_false(is.null(w))
  expect_match(conditionMessage(w), "Sebastas \\(fuzzy_match\\)")
  expect_identical(out$pool_family_status, c("fuzzy_match", "ok"))
  expect_true(is.na(out$genus_key[1])); expect_true(is.na(out$family_key[1])); expect_true(is.na(out$family[1]))
  expect_identical(out$family_key[2], "KVH3R")
  un <- attr(out, "pool_family_unresolved")
  expect_identical(un$genus, "Sebastas"); expect_identical(un$pool_family_status, "fuzzy_match")
  fz <- attr(out, "pool_family_fuzzy")
  expect_identical(nrow(fz), 1L)
  expect_identical(fz$genus, "Sebastas"); expect_identical(fz$matched_name, "Sebastapistes")
  expect_identical(fz$family, "Scorpaenidae"); expect_identical(fz$family_key, "SCO1"); expect_identical(fz$pool_family_status, "fuzzy_match")
})

test_that("accept_fuzzy = TRUE places a FUZZY genus as ok_fuzzy (no unresolved warning), still listed and messaged", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_match_get = .fake())
  expect_no_warning(expect_message(out <- pool_family_keys(.g("Sebastas"), accept_fuzzy = TRUE), "matched only FUZZY.*placed"))
  expect_identical(out$pool_family_status, "ok_fuzzy")
  expect_identical(out$family_key, "SCO1"); expect_identical(out$genus_key, "SBP1")
  expect_identical(nrow(attr(out, "pool_family_unresolved")), 0L)
  expect_identical(attr(out, "pool_family_fuzzy")$pool_family_status, "ok_fuzzy")
  expect_true("ok_fuzzy" %in% .POOL_PLACED)
  expect_identical(utils::tail(names(formals(pool_family_keys)), 1L), "accept_fuzzy")   # new argument LAST
  expect_false(formals(pool_family_keys)$accept_fuzzy)
})

test_that("an EXACT binomial places a FUZZY genus by its own classification (ok_via_species...), not the near-homonym's", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_match_get = .fake(seen))
  out <- suppressMessages(pool_family_keys(.g("Sebastas", species = "Sebastes miniatus")))
  expect_identical(out$pool_family_status, "ok_via_species_genus_changed")
  expect_identical(out$family_key, "SEB0"); expect_identical(out$genus_key, "SEBG")
  expect_length(seen$urls, 2L)
  # the fuzzy answer is still listed, with the status the genus ended with
  expect_identical(attr(out, "pool_family_fuzzy")$pool_family_status, "ok_via_species_genus_changed")
})

test_that("PLANTED cache: a FUZZY answer cached as 'ok' (as rc1 wrote it) is read as fuzzy, never placed silently", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  cd <- tempfile("pfk_fuzzy_"); dir.create(cd)
  ctx <- list(kingdom = "Animalia", phylum = "Chordata")
  old <- list(genus_key = "SBP1", family = "Scorpaenidae", family_key = "SCO1", status = "ok", match_type = "FUZZY", usage_rank = "GENUS")
  saveRDS(old, .pool_family_cache_path(cd, COL, "Sebastas", ctx))
  local_mocked_bindings(.gbif_match_get = function(...) stop("the cached answer is used: no request"))
  out <- suppressMessages(suppressWarnings(pool_family_keys(.g("Sebastas"), cache_dir = cd)))
  expect_identical(out$pool_family_status, "fuzzy_match")
  expect_true(is.na(out$family_key))
  expect_true(is.na(attr(out, "pool_family_fuzzy")$matched_name))   # rc1 did not record the matched name
})

test_that("Backbone: a FUZZY name_backbone genus answer is not placed by default either", {
  op <- options(TaxaID.gbif_taxonomy = BB); on.exit(options(op), add = TRUE)
  local_mocked_bindings(name_backbone = function(name, ...) {
    tibble::tibble(usageKey = 2334000L, scientificName = "Sebastapistes", canonicalName = "Sebastapistes", rank = "GENUS",
                   status = "ACCEPTED", matchType = "FUZZY", kingdom = "Animalia", phylum = "Chordata", family = "Scorpaenidae",
                   familyKey = 4517L, genus = "Sebastapistes", genusKey = 2334000L) }, .package = "rgbif")
  local_mocked_bindings(.gbif_match_get = function(...) stop("no v2 request under the Backbone"))
  out <- suppressMessages(suppressWarnings(pool_family_keys(.g("Sebastas"))))
  expect_identical(out$pool_family_status, "fuzzy_match")
  fz <- attr(out, "pool_family_fuzzy")
  expect_identical(fz$matched_name, "Sebastapistes"); expect_identical(fz$family_key, "4517")
  ok <- suppressMessages(pool_family_keys(.g("Sebastas"), accept_fuzzy = TRUE))
  expect_identical(ok$pool_family_status, "ok_fuzzy"); expect_identical(ok$family_key, "4517")
})

test_that("empty case: EXACT genera -> no fuzzy message, a 0-row pool_family_fuzzy table; empty input too", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_match_get = .fake())
  expect_no_message(out <- pool_family_keys(.g("Mugil")))
  fz <- attr(out, "pool_family_fuzzy")
  expect_identical(nrow(fz), 0L)
  expect_identical(names(fz), c("genus", "matched_name", "family", "family_key", "pool_family_status"))
  e <- pool_family_keys(.g(character(0)))
  expect_identical(nrow(attr(e, "pool_family_fuzzy")), 0L)
  expect_error(pool_family_keys(.g("Mugil"), accept_fuzzy = NA), "accept_fuzzy")
})

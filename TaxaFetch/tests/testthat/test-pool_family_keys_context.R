# pool_family_keys() context handling (col-pool-context, 12-30). The CI COL keys phase (12-30 12:30) left 177 of 7,985 genera
# unplaced, two of them genera of detected calls. Three causes, each probed live on GBIF's v2 species/match (12-30):
#   (1) Epiactis: the request named the rank as `rank=GENUS`, which v2 does not read (its parameter is `taxonRank`); the bare
#       name then matched HIGHERRANK (Actiniidae). With taxonRank=GENUS: EXACT, Epiactis 7NYWG, Actiniidae 7NFTC.
#   (2) Grateloupia: COL holds several accepted genera of that name inside Rhodophyta (Halymeniaceae x2, Grateloupiaceae), so
#       kingdom + phylum context gives HIGHERRANK (Halymeniales); adding family=Halymeniaceae gives EXACT 9JMPG, Halymeniaceae 625J8.
#   (3) Amphisamytha, Albinaria, Agathylla, Alopia: an EXACT accepted genus whose COL classification has no FAMILY entry (only a
#       subfamily). The genus's own key is a valid request key (TAXON_KEY is hierarchical); it is now used, never dropped.
# Kingdom names: kingdom=Metazoa gives the same EXACT answers as Animalia (Epiactis, Ameiurus; 12-30), so no kingdom mapping.
# Offline: .gbif_match_get() is mocked; keys and names are the probes' real answers.
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"
.cls <- function(...) { e <- list(...); lapply(seq(1, length(e), by = 3), function(i) list(key = e[[i]], name = e[[i + 1]], rank = e[[i + 2]])) }
.v2 <- function(key, name, rank, cls, match = "EXACT") list(usage = list(key = key, name = name, rank = rank, status = "ACCEPTED"),
                                                         classification = cls, diagnostics = list(matchType = match))
EPI_EXACT <- .v2("7NYWG", "Epiactis", "GENUS", .cls("N", "Animalia", "KINGDOM", "CN2", "Cnidaria", "PHYLUM", "7NFTC", "Actiniidae", "FAMILY", "7NYWG", "Epiactis", "GENUS"))
EPI_HIGHER <- .v2("7NFTC", "Actiniidae", "FAMILY", .cls("N", "Animalia", "KINGDOM", "CN2", "Cnidaria", "PHYLUM", "7NFTC", "Actiniidae", "FAMILY"), match = "HIGHERRANK")
GRA_EXACT <- .v2("9JMPG", "Grateloupia", "GENUS", .cls("P", "Plantae", "KINGDOM", "RH2", "Rhodophyta", "PHYLUM", "3BC", "Halymeniales", "ORDER",
                                                       "625J8", "Halymeniaceae", "FAMILY", "9JMPG", "Grateloupia", "GENUS"))
GRA_HIGHER <- .v2("3BC", "Halymeniales", "ORDER", .cls("P", "Plantae", "KINGDOM", "RH2", "Rhodophyta", "PHYLUM", "3BC", "Halymeniales", "ORDER"), match = "HIGHERRANK")
AMP_NOFAM <- .v2("AMPH1", "Amphisamytha", "GENUS", .cls("N", "Animalia", "KINGDOM", "AN2", "Annelida", "PHYLUM", "AMAG1", "Amaginae", "SUBFAMILY",
                                                        "AMPH1", "Amphisamytha", "GENUS"))
# The fake answers as GBIF did: the genus rank is honoured only as taxonRank; Grateloupia resolves only with its family.
.fake <- function(seen) function(url, ...) {
  assign("urls", c(get("urls", envir = seen), url), envir = seen)
  q <- httr2::url_parse(url)$query
  ranked <- identical(q$taxonRank, "GENUS")
  switch(q$scientificName,
         Epiactis = if (ranked) EPI_EXACT else EPI_HIGHER,
         Grateloupia = if (ranked && identical(q$family, "Halymeniaceae")) GRA_EXACT else GRA_HIGHER,
         Amphisamytha = AMP_NOFAM,
         stop("unexpected request: ", url))
}
.row <- function(genus, kingdom, phylum, ...) data.frame(genus = genus, kingdom = kingdom, phylum = phylum, ..., stringsAsFactors = FALSE)

test_that("(1) Epiactis-like: the genus rank is sent as taxonRank=GENUS (v2's parameter), so the genus matches EXACT", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_match_get = .fake(seen))
  out <- pool_family_keys(.row("Epiactis", "Animalia", "Cnidaria"))
  expect_identical(out$pool_family_status, "ok")
  expect_identical(out$genus_key, "7NYWG"); expect_identical(out$family, "Actiniidae"); expect_identical(out$family_key, "7NFTC")
  expect_length(seen$urls, 1L)
  expect_true(grepl("taxonRank=GENUS", seen$urls, fixed = TRUE))
  expect_false(grepl("[?&]rank=", seen$urls))                                   # the parameter v2 ignores is gone
})

test_that("(2) Grateloupia-like homonym: HIGHERRANK under kingdom/phylum, retried ONCE with lineage_family, then placed", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_match_get = .fake(seen))
  expect_message(out <- pool_family_keys(.row("Grateloupia", "Plantae", "Rhodophyta", lineage_family = "Halymeniaceae")),
                 "lineage family.*Grateloupia \\(Halymeniaceae\\)")
  expect_identical(out$pool_family_status, "ok")
  expect_identical(out$genus_key, "9JMPG"); expect_identical(out$family, "Halymeniaceae"); expect_identical(out$family_key, "625J8")
  expect_length(seen$urls, 2L)
  expect_false(grepl("family=", seen$urls[1], fixed = TRUE))                     # the first pass never uses the lineage family
  expect_true(grepl("family=Halymeniaceae", seen$urls[2], fixed = TRUE))
  expect_identical(out$lineage_family, "Halymeniaceae")                         # the input column is kept, not overwritten
})

test_that("(2) PLANTED: without lineage_family, or when the retry is still HIGHERRANK, the homonym stays higher_rank and is reported", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_match_get = .fake(seen))
  w <- NULL
  out <- withCallingHandlers(pool_family_keys(rbind(.row("Grateloupia", "Plantae", "Rhodophyta", lineage_family = NA_character_),
                                                    .row("Grateloupia", "Plantae", "Rhodophyta", lineage_family = "Grateloupiaceae"))),
                             taxaid_pool_family_unresolved = function(c) { w <<- c; invokeRestart("muffleWarning") })
  expect_identical(out$pool_family_status, c("higher_rank", "higher_rank"))
  expect_identical(out$family_key, c(NA_character_, NA_character_)); expect_identical(out$genus_key, c(NA_character_, NA_character_))
  expect_s3_class(w, "taxaid_pool_family_unresolved"); expect_match(conditionMessage(w), "Grateloupia")
  expect_length(seen$urls, 3L)                                                   # row 1: one request (no family to retry); row 2: two
})

test_that("(3) an EXACT genus with no FAMILY in its classification is requested by its own genus key (ok_genus_key), not dropped", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_match_get = .fake(seen))
  expect_message(out <- pool_family_keys(.row("Amphisamytha", "Animalia", "Annelida")), "own genus key.*Amphisamytha")
  expect_identical(out$pool_family_status, "ok_genus_key")
  expect_identical(out$genus_key, "AMPH1"); expect_identical(out$family_key, "AMPH1"); expect_identical(out$family, NA_character_)
  expect_false(identical(out$family_key, "AMAG1"))                               # never the subfamily
  cov <- check_pool_family_coverage(out, requested_keys = out$family_key)       # the request covers it: no count call is needed
  expect_identical(cov$coverage, "family_requested")
})

test_that("cache: a placed retry and a genus-key answer are cached; a rerun sends no request", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  cd <- tempfile("pfk_ctx_cache_")                                              # session temp dir (no withr in Suggests)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_match_get = .fake(seen))
  inp <- rbind(.row("Grateloupia", "Plantae", "Rhodophyta", lineage_family = "Halymeniaceae"), .row("Amphisamytha", "Animalia", "Annelida", lineage_family = NA_character_))
  a <- suppressMessages(pool_family_keys(inp, cache_dir = cd)); n1 <- length(seen$urls)
  b <- suppressMessages(pool_family_keys(inp, cache_dir = cd))
  expect_identical(n1, 3L)                                                       # Grateloupia 2, Amphisamytha 1
  expect_length(seen$urls, n1 + 1L)                                              # only Grateloupia's failed first pass is asked again (never cached)
  expect_identical(a[, c("genus_key", "family_key", "pool_family_status")], b[, c("genus_key", "family_key", "pool_family_status")])
})

test_that("EMPTY: a 0-row input with lineage_family returns 0 rows with the output columns and sends no request", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  local_mocked_bindings(.gbif_match_get = function(...) stop("no request expected"))
  out <- pool_family_keys(.row("Epiactis", "Animalia", "Cnidaria", lineage_family = "Actiniidae")[0, , drop = FALSE])
  expect_identical(nrow(out), 0L)
  expect_true(all(c("genus_key", "family", "family_key", "pool_family_status", "lineage_family") %in% names(out)))
})

# --- r2 (coordinator GO 12-30): cache keyed on the corrected request, F3 (up to 3 binomials), full unresolved list ---------
GRA_TURUTURU <- .v2("GTUR1", "Grateloupia turuturu", "SPECIES", .cls("P", "Plantae", "KINGDOM", "RH2", "Rhodophyta", "PHYLUM", "625J8", "Halymeniaceae", "FAMILY",
                                                                  "9JMPG", "Grateloupia", "GENUS", "GTUR1", "Grateloupia turuturu", "SPECIES"))
NONE_ANSWER <- list(usage = NULL, classification = list(), diagnostics = list(matchType = "NONE"))
.fake2 <- function(seen) function(url, ...) {
  assign("urls", c(get("urls", envir = seen), url), envir = seen)
  q <- httr2::url_parse(url)$query; nm <- q$scientificName
  if (identical(nm, "Epiactis")) return(if (identical(q$taxonRank, "GENUS")) EPI_EXACT else EPI_HIGHER)
  if (identical(nm, "Grateloupia")) return(GRA_HIGHER)
  if (nm %in% c("Grateloupia angusta", "Grateloupia filicina", "Grateloupia catenata")) return(GRA_HIGHER)   # binomials COL answers HIGHERRANK
  if (identical(nm, "Grateloupia turuturu")) return(GRA_TURUTURU)
  if (grepl("^Nomatchia", nm)) return(NONE_ANSWER)
  stop("unexpected request: ", url)
}

test_that("cache: answers are keyed on the CORRECTED request (v2 key); an old v1 entry is never read", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  cd <- tempfile("pfk_v1_"); dir.create(cd)
  ctx <- list(kingdom = "Animalia", phylum = "Cnidaria")
  wrong <- list(genus_key = "WRONG", family = "Wrongidae", family_key = "WRONG", status = "ok")
  saveRDS(wrong, file.path(cd, paste0(rlang::hash(list("pool_family_keys_v1", COL, "Epiactis", ctx)), "_pool_family.rds")))
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_match_get = .fake2(seen))
  out <- pool_family_keys(.row("Epiactis", "Animalia", "Cnidaria"), cache_dir = cd)
  expect_length(seen$urls, 1L)                                                   # asked again, not read from the v1 entry
  expect_identical(out$family_key, "7NFTC")
  expect_true(file.exists(.pool_family_cache_path(cd, COL, "Epiactis", ctx)))   # the corrected answer is cached under v2
})

test_that("cache PLANTED: a cached answer that is not EXACT/FUZZY at GENUS rank is re-asked, even under the v2 key", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  cd <- tempfile("pfk_v2bad_"); dir.create(cd)
  ctx <- list(kingdom = "Animalia", phylum = "Cnidaria")
  bad <- list(genus_key = "7NFTC", family = "Actiniidae", family_key = "7NFTC", status = "ok", match_type = "HIGHERRANK", usage_rank = "FAMILY")
  saveRDS(bad, .pool_family_cache_path(cd, COL, "Epiactis", ctx))
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_match_get = .fake2(seen))
  out <- pool_family_keys(.row("Epiactis", "Animalia", "Cnidaria"), cache_dir = cd)
  expect_length(seen$urls, 1L)
  expect_identical(out$genus_key, "7NYWG")                                       # the re-asked EXACT genus answer, not the cached family key
  hit <- readRDS(.pool_family_cache_path(cd, COL, "Epiactis", ctx))
  expect_identical(hit$match_type, "EXACT"); expect_identical(hit$usage_rank, "GENUS")
  # a good v2 entry IS reused: no request
  seen$urls <- character(0)
  out2 <- pool_family_keys(.row("Epiactis", "Animalia", "Cnidaria"), cache_dir = cd)
  expect_length(seen$urls, 0L); expect_identical(out2$genus_key, "7NYWG")
})

test_that("F3: the species fallback tries up to 3 binomials, in the order given (';'-separated), and stops at the first placed", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_match_get = .fake2(seen))
  expect_message(out <- pool_family_keys(.row("Grateloupia", "Plantae", "Rhodophyta",
                                              species = "Grateloupia angusta; Grateloupia turuturu; Grateloupia filicina")),
                 "Grateloupia \\(via Grateloupia turuturu\\)")
  expect_identical(out$pool_family_status, "ok_via_species")
  expect_identical(out$family_key, "625J8"); expect_identical(out$genus_key, "9JMPG")
  q <- vapply(seen$urls, function(u) httr2::url_parse(u)$query$scientificName, "", USE.NAMES = FALSE)
  expect_identical(q, c("Grateloupia", "Grateloupia angusta", "Grateloupia turuturu"))   # filicina never asked
})

test_that("F3 PLANTED: a 4th binomial is never tried; three failures leave species_unresolved", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_match_get = .fake2(seen))
  out <- suppressWarnings(pool_family_keys(.row("Grateloupia", "Plantae", "Rhodophyta",
                                                species = "Grateloupia angusta;Grateloupia filicina;Grateloupia catenata;Grateloupia turuturu")))
  expect_identical(out$pool_family_status, "species_unresolved")
  q <- vapply(seen$urls, function(u) httr2::url_parse(u)$query$scientificName, "", USE.NAMES = FALSE)
  expect_identical(q, c("Grateloupia", "Grateloupia angusta", "Grateloupia filicina", "Grateloupia catenata"))
})

test_that("unresolved: the warning gives the COUNT (and at most 10 names); the FULL list is attr(, 'pool_family_unresolved'); EMPTY -> 0 rows", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE)
  seen <- new.env(); seen$urls <- character(0)
  local_mocked_bindings(.gbif_match_get = .fake2(seen))
  g <- sprintf("Nomatchia%02d", 1:12)
  w <- NULL
  out <- withCallingHandlers(pool_family_keys(data.frame(genus = g, kingdom = rep("Animalia", 12), phylum = rep("Chordata", 12), stringsAsFactors = FALSE)),
                             taxaid_pool_family_unresolved = function(c) { w <<- c; invokeRestart("muffleWarning") })
  expect_match(conditionMessage(w), "^pool_family_keys: 12 genus/genera")
  expect_match(conditionMessage(w), "Nomatchia01"); expect_false(grepl("Nomatchia12", conditionMessage(w), fixed = TRUE))
  u <- attr(out, "pool_family_unresolved")
  expect_identical(u$genus, g); expect_identical(u$pool_family_status, rep("no_match", 12))
  ok <- pool_family_keys(.row("Epiactis", "Animalia", "Cnidaria"))
  expect_identical(nrow(attr(ok, "pool_family_unresolved")), 0L)
  expect_identical(names(attr(ok, "pool_family_unresolved")), c("genus", "pool_family_status"))
})

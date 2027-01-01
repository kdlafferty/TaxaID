# Taxa the habitat model omits, TREE path (SPEC_habitat_omissions_v1 31c17011, coordinator 12-18; Mugu 12-18 lost Anguilla rostrata
# twice and Eucyclogobius kristinae once). (a) unrequested returned names are logged (names only); (b) a variant name is recovered
# only when its normalised key matches EXACTLY ONE requested taxon; (c) a still-missing taxon is re-asked ONCE in its own prompt; (d)
# still missing -> a "no_answer" cache entry (model + date; a hit only for the same model) and today's NA. Flat path unchanged.
# Offline: a mock llm_fn answers by prompt (as test-build_habitat_lookup_tree.R).
.tr6 <- function() habitat_tree(data.frame(
  node_id = c("sea", "land", "sea.reef", "sea.open"), parent_id = c(NA, NA, "sea", "sea"),
  label = c("Sea", "Land", "Reef", "Open water"), definition = c("Salt water", "Dry ground", "Rocky reef", "Water column"),
  realm = c("marine", "terrestrial", "marine", "marine"), stringsAsFactors = FALSE))
.l1 <- "0.05,0.95,0,"        # sea 0.05 (< r_min 0.10: never asked within sea, so level 1 is the only level called), land 0.95
# mock: answers level 1 for every asked taxon (land-heavy, so few deeper calls), within sea "0.5,0.5"; `rename` maps a requested name
# to the string the model writes in a CHUNK call (>1 taxon); `drop_chunk` / `drop_always` leave taxa out of chunk / every call.
.mock6 <- function(log, rename = list(), drop_chunk = character(0), drop_always = character(0)) function(p, ...) {
  l <- strsplit(p, "\n", fixed = TRUE)[[1]]
  cols <- strsplit(l[which(l == "REQUIRED COLUMNS (in this order):") + 1L], ", ", fixed = TRUE)[[1]]
  key <- if ("sea.reef" %in% cols) "sea" else "l1"
  sp <- gsub('"', "", regmatches(l[length(l)], gregexpr('"[^"]+"', l[length(l)]))[[1]])
  single <- length(sp) == 1L
  log$calls[[length(log$calls) + 1L]] <- list(key = key, taxa = sp, single = single)
  sp <- setdiff(sp, c(drop_always, if (!single) drop_chunk))
  out <- vapply(sp, function(t) {
    nm <- if (!single && !is.null(rename[[t]])) rename[[t]] else t
    paste0('"', nm, '",', if (key == "l1") .l1 else "0.5,0.5") }, "")
  paste(c(paste(cols, collapse = ","), out), collapse = "\n")
}
.run6 <- function(taxa, log, cache_dir = NULL, ...) {
  w <- character(0)
  out <- withCallingHandlers(suppressMessages(build_habitat_lookup(taxa, llm_fn = .mock6(log, ...), cache_dir = cache_dir,
                                                                   pause_seconds = 0, verbose = FALSE, habitat_tree = .tr6())),
                             warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  list(out = out, warnings = w, keys = vapply(log$calls, `[[`, "", "key"), single = vapply(log$calls, `[[`, NA, "single"))
}
.newlog <- function() { e <- new.env(); e$calls <- list(); e }

test_that("T1 (b) a variant (case + author) of ONE requested taxon is recovered: rated, no re-ask, no missing warning", {
  log <- .newlog()
  r <- .run6(c("Anguilla rostrata", "Engraulis mordax"), log, rename = list("Anguilla rostrata" = "anguilla rostrata (Lesueur, 1817)"))
  i <- match("Anguilla rostrata", r$out$taxon_name)
  expect_equal(r$out$land[i], 0.95)
  expect_false(any(r$single))                                                 # no single-taxon re-ask
  expect_false(any(grepl("Anguilla rostrata", r$warnings) & grepl("missing|no answer", r$warnings)))
})

test_that("T2 (b) two requested names collapsing to one key are NOT recovered from a variant; logged; each re-asked once", {
  log <- .newlog()
  r <- .run6(c("Sebastes sp. A", "Sebastes sp. a"), log, rename = list("Sebastes sp. A" = "SEBASTES SP. A"), drop_chunk = "Sebastes sp. a")
  expect_true(any(grepl("SEBASTES SP. A", r$warnings, fixed = TRUE)))        # (a) the unrequested name is logged
  expect_identical(sum(r$single & r$keys == "l1"), 2L)                        # both re-asked once at level 1
  expect_equal(r$out$land[match(c("Sebastes sp. A", "Sebastes sp. a"), r$out$taxon_name)], c(0.95, 0.95))
})

test_that("T3 (c) a taxon omitted in the chunk is re-asked ONCE alone and rated; the re-ask is counted in n_calls_by_level", {
  log <- .newlog()
  r <- .run6(c("Taxon x", "Taxon y"), log, drop_chunk = "Taxon x")
  expect_identical(sum(r$single), 1L)
  expect_identical(log$calls[[which(r$single)]]$taxa, "Taxon x")
  expect_equal(r$out$land[match("Taxon x", r$out$taxon_name)], 0.95)
  expect_identical(attr(r$out, "cache_summary")$n_calls_by_level[["1"]], 2L)
})

test_that("T4 (d) still missing after the re-ask: NA ratings, rated_at no_answer, a no_answer cache entry (model + date); same model 0 calls; another model re-asks", {
  cd <- withr::local_tempdir()
  log <- .newlog()
  r <- .run6(c("Taxon x", "Taxon y"), log, cache_dir = cd, drop_always = "Taxon x")
  expect_identical(length(log$calls), 2L)                                    # the chunk + one re-ask
  i <- match("Taxon x", r$out$taxon_name)
  expect_true(is.na(r$out$sea[i]) && is.na(r$out$land[i]))
  expect_match(r$out$rated_at[i], "^no_answer")
  ents <- lapply(list.files(cd, pattern = "_habitat\\.rds$", full.names = TRUE), readRDS)
  na_ent <- Filter(function(e) isTRUE(e$no_answer) && identical(as.character(e$row$taxon_name), "Taxon x"), ents)
  expect_length(na_ent, 1L)
  expect_false(is.null(na_ent[[1]]$model)); expect_false(is.null(na_ent[[1]]$date))
  log2 <- .newlog(); .run6(c("Taxon x", "Taxon y"), log2, cache_dir = cd, drop_always = "Taxon x")
  expect_identical(sum(vapply(log2$calls, function(z) "Taxon x" %in% z$taxa, NA)), 0L)   # same model: served, not re-asked
  f <- Filter(function(p) { e <- readRDS(p); isTRUE(e$no_answer) }, list.files(cd, pattern = "_habitat\\.rds$", full.names = TRUE))[[1]]
  e <- readRDS(f); e$model <- "another-model"; saveRDS(e, f)
  log3 <- .newlog(); .run6(c("Taxon x", "Taxon y"), log3, cache_dir = cd, drop_always = "Taxon x")
  expect_true(sum(vapply(log3$calls, function(z) "Taxon x" %in% z$taxa, NA)) >= 1L)     # another model: asked again
})

test_that("T5 (a) the warning names the missing taxa and the unrequested returned names (names only)", {
  log <- .newlog()
  r <- .run6(c("Taxon x", "Taxon y"), log, rename = list("Taxon y" = "Taxonus why"), drop_always = "Taxon x")
  expect_true(any(grepl("Taxon x", r$warnings, fixed = TRUE)))
  expect_true(any(grepl("Taxonus why", r$warnings, fixed = TRUE)))
})

test_that("T6 a no_answer taxon behaves downstream exactly like today's NA (point labels; no rated_at use)", {
  log <- .newlog()
  r <- .run6(c("Taxon x", "Taxon y"), log, drop_always = "Taxon x")
  lk <- r$out; lk_today <- lk; lk_today$rated_at[lk_today$taxon_name == "Taxon x"] <- NA_character_
  occ <- data.frame(point_id = c("p1", "p1", "p2"), taxon_name = c("Taxon x", "Taxon y", "Taxon x"),
                    decimalLatitude = c(1, 1, 2), decimalLongitude = c(1, 1, 2), stringsAsFactors = FALSE)
  a <- suppressWarnings(suppressMessages(assign_habitat_biological(occ, lk, habitat_tree = .tr6(), threshold = 0.5)))
  b <- suppressWarnings(suppressMessages(assign_habitat_biological(occ, lk_today, habitat_tree = .tr6(), threshold = 0.5)))
  expect_identical(a$main_habitat, b$main_habitat); expect_identical(a$habitat_level, b$habitat_level)
  expect_false(isTRUE(a$main_habitat[a$point_id == "p2"] %in% .tr6()$node_id))   # a point of only the no_answer taxon gets no node
})

test_that("T7 FLAT path unchanged: an omitted taxon is not re-asked; today's warning; one call", {
  n <- 0L
  flat <- function(p, ...) { n <<- n + 1L
    paste(c("taxon_name,Marine,Freshwater,Terrestrial,Other_weight,habitat_best_guess", "Taxon y,1,0,0,0,"), collapse = "\n") }
  expect_warning(suppressMessages(build_habitat_lookup(c("Taxon x", "Taxon y"), llm_fn = flat, pause_seconds = 0, verbose = FALSE)),
                 "missing from response")
  expect_identical(n, 1L)
})

test_that("parse_hierarchical_habitat_response(): match_variants is the LAST formal, default FALSE", {
  fm <- formals(parse_hierarchical_habitat_response)
  expect_identical(utils::tail(names(fm), 1L), "match_variants"); expect_false(fm$match_variants)
})

test_that("T8 a FAILED re-ask (NA response, or an unparseable one) caches NO no_answer; rated_at stays as today; the next run asks again", {
  for (bad in list(NA_character_, "this is not a table")) {
    cd <- withr::local_tempdir()
    mk <- function(log) { inner <- .mock6(log, drop_chunk = "Taxon x")
      function(p, ...) { out <- inner(p, ...); if (isTRUE(log$calls[[length(log$calls)]]$single)) bad else out } }
    log <- .newlog(); w <- character(0)
    out <- withCallingHandlers(suppressMessages(build_habitat_lookup(c("Taxon x", "Taxon y"), llm_fn = mk(log), cache_dir = cd,
                                                                     pause_seconds = 0, verbose = FALSE, habitat_tree = .tr6())),
                               warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
    i <- match("Taxon x", out$taxon_name)
    expect_true(is.na(out$land[i])); expect_true(is.na(out$rated_at[i]))                   # today's NA, no no_answer tag
    ents <- lapply(list.files(cd, pattern = "_habitat\\.rds$", full.names = TRUE), readRDS)
    expect_false(any(vapply(ents, function(e) isTRUE(e$no_answer), NA)))
    log2 <- .newlog()   # the next run (a healthy model): X is not served from cache, so it is asked
    suppressWarnings(suppressMessages(build_habitat_lookup(c("Taxon x", "Taxon y"), llm_fn = .mock6(log2), cache_dir = cd,
                                                           pause_seconds = 0, verbose = FALSE, habitat_tree = .tr6())))
    expect_true(any(vapply(log2$calls, function(z) "Taxon x" %in% z$taxa, NA)))           # asked again next run
  }
})

test_that("T4b a header-only answer inside a ``` fence (trailing blank line) is a valid omission: no_answer", {
  cd <- withr::local_tempdir()
  mk <- function(log) { inner <- .mock6(log, drop_always = "Taxon x")
    function(p, ...) { out <- inner(p, ...); if (isTRUE(log$calls[[length(log$calls)]]$single)) paste0("```csv\n", out, "\n```\n\n") else out } }
  log <- .newlog()
  out <- suppressWarnings(suppressMessages(build_habitat_lookup(c("Taxon x", "Taxon y"), llm_fn = mk(log), cache_dir = cd,
                                                                pause_seconds = 0, verbose = FALSE, habitat_tree = .tr6())))
  expect_match(out$rated_at[match("Taxon x", out$taxon_name)], "^no_answer")
  ents <- lapply(list.files(cd, pattern = "_habitat\\.rds$", full.names = TRUE), readRDS)
  expect_true(any(vapply(ents, function(e) isTRUE(e$no_answer), NA)))
})

test_that("T9 cost cap: a header-only answer to a 12-taxon chunk -> exactly 5 single re-asks; the other 7 failed (uncached), with a warning", {
  cd <- withr::local_tempdir()
  tx <- sprintf("Taxon %02d", 1:12)
  log <- .newlog(); w <- character(0)
  out <- withCallingHandlers(suppressMessages(build_habitat_lookup(tx, llm_fn = .mock6(log, drop_always = tx), cache_dir = cd,
                                                                   pause_seconds = 0, verbose = FALSE, habitat_tree = .tr6())),
                             warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  single <- vapply(log$calls, `[[`, NA, "single")
  expect_identical(sum(single), 5L)
  reasked <- unlist(lapply(log$calls[single], `[[`, "taxa"))
  ents <- lapply(list.files(cd, pattern = "_habitat\\.rds$", full.names = TRUE), readRDS)
  na_taxa <- unlist(lapply(Filter(function(e) isTRUE(e$no_answer), ents), function(e) as.character(e$row$taxon_name)))
  expect_setequal(na_taxa, reasked)                                           # the 5 re-asked: no_answer
  expect_length(intersect(na_taxa, setdiff(tx, reasked)), 0L)                 # the 7 others: no entry
  expect_true(all(is.na(out$rated_at[match(setdiff(tx, reasked), out$taxon_name)])))
  expect_true(any(grepl("cost cap", w) & grepl("7 are left", w)))
})

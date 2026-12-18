# build_habitat_lookup(habitat_tree =) (SPEC_habitat_tree_v1.1 step 5, §1.2, §2, §4.1 v). New arg LAST: `habitat_tree = NULL`.
# Level loop: level 1 asks every taxon; for each internal node P, the taxa with r(P) >= r_min (0.10) are asked the CONDITIONAL prompt
# and their absolute child ratings are conditional x r(P); taxa below r_min (or not answered) get r(P) / n_children, recorded in
# `rated_at` ("model", or "uniform:<P>" entries joined by "; " in tree order; "other_only" when level 1 gave every realm 0). Output: one numeric column per node (ABSOLUTE), internal
# node = sum of its children, tips + Other_weight = 1. Attributes: habitat_tree, habitat_cols (tips + Other_weight), part_cols (tips),
# node_cols (every node id, tree order), cache_summary (+ n_calls_by_level, model). Cache: token "v3" + parent id + children ids in the
# key, one entry per (taxon, parent); a flat cache in the same directory is not read. Offline: a mock llm_fn answers by prompt.
.tr5 <- function() habitat_tree(data.frame(
  node_id = c("sea", "land", "sea.reef", "sea.open", "land.a", "land.b"), parent_id = c(NA, NA, "sea", "sea", "land", "land"),
  label = c("Sea", "Land", "Reef", "Open water", "Upland", "Lowland"),
  definition = c("Salt water", "Dry ground", "Rocky reef", "Water column", "Above the floodplain", "On the floodplain"),
  realm = c("marine", "terrestrial", "marine", "marine", "terrestrial", "terrestrial"), stringsAsFactors = FALSE))
.tx5 <- c("Taxon a", "Taxon b", "Taxon c", "Taxon d")
# answers by level: level 1 (sea, land, Other_weight, habitat_best_guess); within sea (reef, open); within land (a, b)
.ans5 <- list(
  l1 = list("Taxon a" = "0.92,0.08,0,", "Taxon b" = "0.05,0.95,0,", "Taxon c" = "0.5,0.5,0,", "Taxon d" = "0,0,1,cave pool"),
  sea = list("Taxon a" = "0.8,0.2", "Taxon b" = "0.5,0.5", "Taxon c" = "0.5,0.5", "Taxon d" = "0.5,0.5"),
  land = list("Taxon a" = "0.5,0.5", "Taxon b" = "0.6,0.4", "Taxon c" = "0.2,0.8", "Taxon d" = "0.5,0.5"))
# a mock that answers the asked columns and logs (level key, taxa asked) per call; `drop` = taxa it leaves out of a given key
.mock5 <- function(log, drop = list()) function(p, ...) {
  l <- strsplit(p, "\n", fixed = TRUE)[[1]]
  cols <- strsplit(l[which(l == "REQUIRED COLUMNS (in this order):") + 1L], ", ", fixed = TRUE)[[1]]
  key <- if ("sea.reef" %in% cols) "sea" else if ("land.a" %in% cols) "land" else "l1"
  sp <- gsub('"', "", regmatches(l[length(l)], gregexpr('"[^"]+"', l[length(l)]))[[1]])
  log$calls[[length(log$calls) + 1L]] <- list(key = key, taxa = sp)
  sp <- setdiff(sp, drop[[key]])
  paste(c(paste(cols, collapse = ","), vapply(sp, function(t) paste0(t, ",", .ans5[[key]][[t]]), "")), collapse = "\n")
}
.run5 <- function(log, cache_dir = NULL, ...) suppressMessages(build_habitat_lookup(
  .tx5, llm_fn = .mock5(log, ...), cache_dir = cache_dir, pause_seconds = 0, verbose = FALSE, habitat_tree = .tr5()))

test_that("absolute ratings per node: conditional x r(P); below r_min -> uniform; internal = sum of children; tips + Other = 1", {
  log <- new.env(); log$calls <- list()
  out <- .run5(log)
  m <- match(.tx5, out$taxon_name)
  expect_equal(out$sea.reef[m], c(0.736, 0.025, 0.25, 0))
  expect_equal(out$sea.open[m], c(0.184, 0.025, 0.25, 0))
  expect_equal(out$land.a[m], c(0.04, 0.57, 0.10, 0))
  expect_equal(out$land.b[m], c(0.04, 0.38, 0.40, 0))
  expect_equal(out$sea[m], c(0.92, 0.05, 0.5, 0)); expect_equal(out$land[m], c(0.08, 0.95, 0.5, 0))
  expect_equal(out$sea, out$sea.reef + out$sea.open); expect_equal(out$land, out$land.a + out$land.b)
  expect_equal(unname(rowSums(out[, c("sea.reef", "sea.open", "land.a", "land.b", "Other_weight")])), rep(1, 4))
  expect_identical(out$rated_at[m], c("uniform:land", "uniform:sea", "model", "other_only"))
})

test_that("ALL-OTHER (planted): level 1 gives every realm 0 -> no deeper call for that taxon; every node 0, Other 1; rated_at other_only", {
  log <- new.env(); log$calls <- list()
  out <- .run5(log)
  i <- match("Taxon d", out$taxon_name)
  expect_false(any(vapply(log$calls[-1], function(k) "Taxon d" %in% k$taxa, NA)))
  expect_true(all(unlist(out[i, .tr5()$node_id]) == 0))
  expect_equal(out$Other_weight[i], 1)
  expect_identical(out$rated_at[i], "other_only")
})

test_that("calls: level 1 asks every taxon once; each parent is asked ONLY for taxa with r(P) >= r_min; n_calls_by_level", {
  log <- new.env(); log$calls <- list()
  out <- .run5(log)
  keys <- vapply(log$calls, `[[`, "", "key")
  expect_identical(keys, c("l1", "sea", "land"))
  expect_setequal(log$calls[[1]]$taxa, .tx5)
  expect_setequal(log$calls[[2]]$taxa, c("Taxon a", "Taxon c"))          # b (0.05) and d (0) not asked within sea
  expect_setequal(log$calls[[3]]$taxa, c("Taxon b", "Taxon c"))          # a (0.08) and d (0) not asked within land
  expect_identical(attr(out, "cache_summary")$n_calls_by_level, c("1" = 1L, "2" = 2L))
})

test_that("attributes: habitat_tree, habitat_cols = tips + Other_weight, part_cols = tips, node_cols = every node; model recorded", {
  log <- new.env(); log$calls <- list()
  out <- .run5(log)
  expect_identical(attr(out, "habitat_tree"), .tr5())
  expect_identical(attr(out, "habitat_cols"), c("sea.reef", "sea.open", "land.a", "land.b", "Other_weight"))
  expect_identical(attr(out, "part_cols"), c("sea.reef", "sea.open", "land.a", "land.b"))
  expect_identical(attr(out, "node_cols"), c("sea", "land", "sea.reef", "sea.open", "land.a", "land.b"))
  cs <- attr(out, "cache_summary")
  expect_type(cs$model, "character"); expect_true(nzchar(cs$model))
  expect_true(all(c("taxon_name", .tr5()$node_id, "Other_weight", "habitat_best_guess", "rated_at") %in% names(out)))
})

test_that("cache v3: one entry per (taxon, parent asked); a second call makes 0 LLM calls and returns the same table", {
  cd <- withr::local_tempdir()
  log <- new.env(); log$calls <- list()
  a <- .run5(log, cache_dir = cd)
  expect_length(list.files(cd, pattern = "_habitat\\.rds$"), 8L)       # 4 level-1 + 2 within sea + 2 within land
  log2 <- new.env(); log2$calls <- list()
  b <- .run5(log2, cache_dir = cd)
  expect_length(log2$calls, 0L)
  expect_identical(attr(b, "cache_summary")$n_calls_by_level, c("1" = 0L, "2" = 0L))
  expect_equal(as.data.frame(b)[, names(a)], as.data.frame(a)[, names(a)], ignore_attr = TRUE)
  expect_length(list.files(cd, pattern = "_habitat\\.rds$"), 8L)
})

test_that("a FLAT cache in the same directory is not read by the tree call (and the tree's entries are not read by a flat call)", {
  cd <- withr::local_tempdir()
  flat <- function(p, ...) paste(c("taxon_name,sea,land,Other_weight,habitat_best_guess",
                                   sprintf("%s,1,0,0,", .tx5)), collapse = "\n")
  suppressMessages(build_habitat_lookup(.tx5, habitat_scheme = data.frame(l1_name = c("sea", "land"), stringsAsFactors = FALSE),
                                        llm_fn = flat, cache_dir = cd, pause_seconds = 0, verbose = FALSE))
  log <- new.env(); log$calls <- list()
  out <- .run5(log, cache_dir = cd)
  expect_identical(vapply(log$calls, `[[`, "", "key")[1], "l1")                # level 1 was asked, not served from the flat entries
  expect_equal(out$sea[match("Taxon b", out$taxon_name)], 0.05)
})

test_that("an asked taxon the model leaves out -> uniform within that parent, a warning naming it, rated_at records it", {
  log <- new.env(); log$calls <- list()
  w <- character(0)
  out <- withCallingHandlers(.run5(log, drop = list(sea = "Taxon c")),
                             warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("Taxon c", w) & grepl("no answer", w)))
  i <- match("Taxon c", out$taxon_name)
  expect_equal(c(out$sea.reef[i], out$sea.open[i]), c(0.25, 0.25))
  expect_identical(out$rated_at[i], "no_answer:sea; uniform:sea")   # 12-18 omission rule: re-asked once alone, still omitted
  expect_identical(sum(vapply(log$calls, function(z) identical(z$taxa, "Taxon c"), NA)), 1L)
})

test_that("habitat_tree is the LAST formal; compound_rule is ignored with a message; no tree -> no rated_at (flat path unchanged)", {
  expect_identical(utils::tail(names(formals(build_habitat_lookup)), 1L), "habitat_tree")
  log <- new.env(); log$calls <- list()
  expect_message(build_habitat_lookup(.tx5, llm_fn = .mock5(log), pause_seconds = 0, verbose = FALSE, habitat_tree = .tr5(),
                                      compound_rule = "max"), "compound_rule")
  flat <- function(p, ...) paste(c("taxon_name,Marine,Freshwater,Terrestrial,Other_weight,habitat_best_guess",
                                   sprintf("%s,1,0,0,0,", .tx5)), collapse = "\n")
  f <- suppressMessages(build_habitat_lookup(.tx5, llm_fn = flat, pause_seconds = 0, verbose = FALSE))
  expect_false("rated_at" %in% names(f)); expect_null(attr(f, "node_cols"))
})

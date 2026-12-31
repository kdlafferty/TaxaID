# rc1's review_assignments() output must be byte-identical unless a caller
# uses one of the expert-review arguments added for rc2 (data_details,
# action_set, mode, method_blind, evidence, observation_col, evidence_cols,
# top_n, count_col). The rc1 golden pins live in test-review_assignments_sites.R
# ("sites = NULL: prompt, cache key, cache file and columns are pinned"): the
# prompt fixture fixtures/review_assignments_null_prompt.txt and the frozen
# v15 keys. This file replays that pinned call with every new argument written
# out at its default and requires the SAME prompt, keys, cache file names,
# columns, values and attributes -- so a default-path change made while adding
# the new arguments fails here, against values committed at rc1.

.erd_df <- function() {
  data.frame(
    obs = c("o1", "o2", "o3"),
    consensus_taxon = c("Gobiidae", "Sardinops sagax", "Gobiidae"),
    stringsAsFactors = FALSE
  )
}

.erd_fn <- function(prompt_str, ...) {
  paste0(
    '[{"id":"T1","taxon_name":"Gobiidae","p_habitat":0.95,"p_geographic":0.95,',
    '"p_scope":0.95,"p_contamination":0.02,"review_confidence":"high",',
    '"review_comment":"ok"},{"id":"T2","taxon_name":"Sardinops sagax",',
    '"p_habitat":0.95,"p_geographic":0.95,"p_scope":0.95,',
    '"p_contamination":0.02,"review_confidence":"high","review_comment":"ok"}]'
  )
}

.erd_call <- function(cd, ...) {
  review_assignments(.erd_df(),
    context = list(geography = "Pacific coast", habitat = "rocky intertidal"),
    target_group = "fish", marker = "12S", data_type = "eDNA", llm_fn = .erd_fn,
    model_label = "frozen", cache_dir = cd, pause_seconds = 0, verbose = FALSE, ...
  )
}

.erd_frozen_keys <- c(
  "v15\001fish\00112S\001eDNA\001FALSE\001frozen\001geography=Pacific coast|habitat=rocky intertidal\001Gobiidae\001NA\001FALSE\001FALSE",
  "v15\001fish\00112S\001eDNA\001FALSE\001frozen\001geography=Pacific coast|habitat=rocky intertidal\001Sardinops sagax\001NA\001FALSE\001FALSE"
)

test_that("every new argument at its default reproduces rc1's pinned prompt, keys and columns", {
  cd_omit <- tempfile("erd_omit")
  cd_expl <- tempfile("erd_expl")
  omitted <- .erd_call(cd_omit)
  explicit <- .erd_call(cd_expl,
    data_details = NULL, action_set = FALSE, mode = "observation",
    method_blind = FALSE, evidence = NULL, observation_col = "observation_id",
    evidence_cols = c("identity", "coverage", "score"), top_n = 10L, count_col = NULL
  )

  # rc1's golden prompt, byte for byte.
  fixture <- readLines(
    testthat::test_path("fixtures", "review_assignments_null_prompt.txt"),
    warn = FALSE
  )
  for (out in list(omitted, explicit)) {
    expect_identical(
      strsplit(attr(out, "llm_prompts")[["1"]], "\n", fixed = TRUE)[[1]], fixture
    )
  }
  # rc1's frozen keys, and the same file names in both caches.
  for (cd in c(cd_omit, cd_expl)) {
    files <- list.files(cd, full.names = TRUE)
    keys <- sort(vapply(files, function(f) readRDS(f)$key, character(1), USE.NAMES = FALSE))
    expect_identical(keys, .erd_frozen_keys)
  }
  expect_identical(sort(list.files(cd_omit)), sort(list.files(cd_expl)))
  # Values, columns and every attribute.
  expect_identical(explicit, omitted)
  expect_false(any(grepl("^expert_", names(explicit))))
})

test_that("the default call never reaches the expert-review engine", {
  # The engine is replaced by one that stops. The default call must not notice;
  # the action-set call must, which is what makes this check able to fail.
  local_mocked_bindings(
    .expert_run = function(...) stop("expert engine reached"),
    .package = "TaxaFlag"
  )
  expect_no_error(.erd_call(NULL))
  expect_error(
    .erd_call(NULL, action_set = TRUE, taxon_rank_col = NULL),
    "expert engine reached"
  )
})

test_that("data_details reaches the probability prompt only when supplied", {
  base <- .erd_call(NULL)
  with_dd <- .erd_call(NULL, data_details = list(marker = "12S MiFish-U", amplicon_length = 170))
  p0 <- attr(base, "llm_prompts")[["1"]]
  p1 <- attr(with_dd, "llm_prompts")[["1"]]
  expect_false(grepl("DATA DETAILS", p0, fixed = TRUE))
  expect_match(p1, "DATA DETAILS (facts about how the data were produced):\n  marker: 12S MiFish-U\n  amplicon_length: 170\n",
    fixed = TRUE
  )
  # The block sits before TASK and nothing else in the prompt moves.
  expect_identical(sub("DATA DETAILS[^\n]*\n(  [^\n]*\n)+\n", "", p1), p0)
  # The verdicts themselves are read the same way.
  expect_identical(with_dd$llm_p_habitat, base$llm_p_habitat)
})

test_that("data_details enters the cache key only when supplied", {
  cd <- tempfile("erd_dd")
  .erd_call(cd)
  n0 <- length(list.files(cd))
  .erd_call(cd, data_details = list(platform = "MiSeq"))
  files <- list.files(cd, full.names = TRUE)
  expect_identical(length(files), 2L * n0)
  keys <- vapply(files, function(f) readRDS(f)$key, character(1), USE.NAMES = FALSE)
  expect_identical(sum(grepl("data_details_v1", keys, fixed = TRUE)), n0)
  expect_true(all(grepl("platform=MiSeq", keys[grepl("data_details_v1", keys, fixed = TRUE)], fixed = TRUE)))
})

test_that("data_details guards: unnamed, non-scalar and empty lists are refused", {
  expect_error(.erd_call(NULL, data_details = list("12S")), "named")
  expect_error(.erd_call(NULL, data_details = list(marker = c("12S", "16S"))), "single value")
  expect_error(.erd_call(NULL, data_details = list(marker = NA)), "single value")
  expect_error(.erd_call(NULL, data_details = list()), "empty")
  expect_error(.erd_call(NULL, data_details = "12S"), "named list")
})

test_that("method_blind = TRUE sends no pipeline column, and returns every input column", {
  df <- data.frame(
    obs = c("o1", "o2"),
    consensus_taxon = c("Gobiidae", "Sardinops sagax"),
    best_identity = c(91.234, 99.876),
    consensus_discrimination = c("indistinguishable", NA),
    poor_absolute_fit = c(TRUE, FALSE),
    winner_rank_expanded = c(TRUE, FALSE),
    consensus_hypothesis_type = c("named", "unreferenced_species"),
    stringsAsFactors = FALSE
  )
  run <- function(mb) {
    review_assignments(df,
      context = list(geography = "Pacific coast", habitat = "rocky intertidal"),
      target_group = "fish", marker = "12S", data_type = "eDNA", llm_fn = .erd_fn,
      pause_seconds = 0, verbose = FALSE, method_blind = mb
    )
  }
  open <- run(FALSE)
  blind <- run(TRUE)
  p_open <- paste(unlist(attr(open, "llm_prompts")), collapse = "\n")
  p_blind <- paste(unlist(attr(blind, "llm_prompts")), collapse = "\n")
  # The planted columns DO reach the default prompt, so the blind check can fail.
  expect_match(p_open, "91.2", fixed = TRUE)
  expect_match(p_open, "INDISTINGUISHABLE", fixed = TRUE)
  expect_match(p_open, "NO reference sequence", fixed = TRUE)
  for (s in c("91.2", "99.9", "INDISTINGUISHABLE", "poor absolute fit",
              "NO reference sequence", "resolve this call to species")) {
    expect_false(grepl(s, p_blind, fixed = TRUE), info = s)
  }
  # No taxon line carries a bracket after its id; the open prompt's do.
  taxon_lines <- function(p) grep("^- \\[T[0-9]+\\] ", strsplit(p, "\n", fixed = TRUE)[[1]], value = TRUE)
  expect_true(any(grepl("^- \\[T[0-9]+\\] [^[]*\\[", taxon_lines(p_open))))
  expect_false(any(grepl("^- \\[T[0-9]+\\] [^[]*\\[", taxon_lines(p_blind))))
  # Every input column comes back, in order, followed by the review columns.
  expect_identical(names(blind)[seq_along(df)], names(df))
  expect_identical(blind[names(df)], df)
  expect_identical(nrow(blind), nrow(df))
  expect_true(all(c("llm_habitat_plausibility", "review_comment") %in% names(blind)))
  expect_false(is.null(attr(blind, "llm_prompts")))
  expect_identical(attr(blind, "n_unreviewed_rows"), 0L)
})

test_that("method_blind = TRUE on an empty taxon column errors as the default does", {
  df <- data.frame(obs = "o1", consensus_taxon = NA_character_, stringsAsFactors = FALSE)
  expect_error(
    review_assignments(df,
      context = .er_ctx, data_type = "eDNA", llm_fn = .erd_fn,
      pause_seconds = 0, verbose = FALSE, method_blind = TRUE
    ),
    "No non-NA taxa"
  )
})

test_that("arguments read only by the action set are refused on the probability path", {
  ev <- .er_hits()
  expect_error(.erd_call(NULL, evidence = ev), "action_set = TRUE")
  expect_error(.erd_call(NULL, count_col = "reads"), "mode = \"list\"")
  expect_error(.erd_call(NULL, mode = "list", action_set = FALSE), "action set")
  expect_error(.erd_call(NULL, method_blind = NA), "TRUE or FALSE")
  expect_error(.erd_call(NULL, action_set = "yes"), "TRUE or FALSE")
})

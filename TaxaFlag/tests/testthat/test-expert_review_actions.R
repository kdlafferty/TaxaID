# review_assignments(action_set = TRUE): per-observation expert review that
# returns an action (keep / remove / coarsen / replace), a reason and a
# confidence. The verdict is stored as given (keep / remove / coarsen / replace), with the expert's name, rank and
# reason and the call as reviewed; no plausible / implausible lumping (Kevin, 30 Dec 2026).
# Every llm_fn is a mock (helper-expert_review.R); no live call is made.

.era_run <- function(df = .er_calls(), llm_fn, ...) {
  review_assignments(df,
    taxon_col = "taxon", taxon_rank_col = "rank", site_col = "Site",
    context = .er_ctx, target_group = "fish", marker = "12S",
    data_type = "eDNA", llm_fn = llm_fn, model_label = "mock-label",
    pause_seconds = 0, verbose = FALSE, action_set = TRUE, ...
  )
}

# Answers by NAME, so the test does not depend on batch order.
.era_by_name <- function(p, n) {
  ids <- .er_ids(p, "E")
  .er_json(lapply(ids, function(i) {
    nm <- .er_name_of(p, i)
    switch(nm,
      "Fundulus lima" = .er_obj(i, "replace", "Fundulus parvipinnis", "species", "local_knowledge", 0.8, "F. lima is Baja only"),
      "Atherinops affinis" = .er_obj(i, "keep", confidence = 0.95),
      "Homo sapiens" = .er_obj(i, "remove", confidence = 0.99, reason = "contaminant"),
      "Gobiidae" = .er_obj(i, "coarsen", "Gobiiformes", "order", confidence = 0.6),
      .er_obj(i, "keep")
    )
  }))
}

test_that("the action set is parsed per call and mapped back to every row", {
  m <- .er_mock(.era_by_name)
  out <- .era_run(llm_fn = m$fn)
  expect_identical(nrow(out), 5L)
  expect_identical(out$expert_action, c("replace", "keep", "remove", "coarsen", "keep"))
  expect_identical(out$expert_taxon, c("Fundulus parvipinnis", "Atherinops affinis", NA, "Gobiiformes", "Atherinops affinis"))
  expect_identical(out$expert_rank, c("species", "species", NA, "order", "species"))
  expect_identical(out$expert_replacement_source, c("local_knowledge", NA, NA, NA, NA))
  expect_identical(out$expert_verdict, c("replace", "keep", "remove", "coarsen", "keep"))
  expect_identical(out$expert_original_taxon, .er_calls()$taxon)
  expect_identical(out$expert_original_rank, .er_calls()$rank)
  expect_equal(out$expert_confidence, c(0.8, 0.95, 0.99, 0.6, 0.95))
  expect_identical(out$expert_reason[3], "contaminant")
  # Rows 2 and 5 are one item (same name, rank, site, no evidence): one answer.
  expect_identical(m$state$n, 1L)
  expect_identical(length(.er_ids(m$state$prompts[[1]], "E")), 4L)
  # Input columns are untouched.
  expect_identical(out[names(.er_calls())], .er_calls())
})

test_that("PLANTED (Kevin 30 Dec): a coarsen-to-family keeps its verdict and named rank, is not implausible, and leaves the posterior", {
  df <- data.frame(
    observation_id = c("c1", "c2"), taxon = c("Clevelandia ios", "Atherinops affinis"), rank = "species",
    Site = "Mugu", consensus_posterior = c(0.97, 0.8), stringsAsFactors = FALSE
  )
  m <- .er_mock(function(p, n) .er_json(lapply(.er_ids(p, "E"), function(i) {
    if (.er_name_of(p, i) == "Clevelandia ios") {
      .er_obj(i, "coarsen", "Gobiidae", "family", confidence = 0.7, reason = "larval gobies are not separable here")
    } else {
      .er_obj(i, "keep")
    }
  })))
  msgs <- character(0)
  out <- withCallingHandlers(
    review_assignments(df,
      taxon_col = "taxon", taxon_rank_col = "rank", site_col = "Site",
      context = .er_ctx, target_group = "fish", marker = "12S", data_type = "eDNA",
      llm_fn = m$fn, model_label = "mock-label", pause_seconds = 0, verbose = TRUE, action_set = TRUE
    ),
    message = function(cnd) {
      msgs <<- c(msgs, conditionMessage(cnd))
      invokeRestart("muffleMessage")
    }
  )
  # the raw verdict, the expert's name and rank, and the reason, each in its own column
  expect_identical(out$expert_verdict, c("coarsen", "keep"))
  expect_identical(out$expert_action, c("coarsen", "keep"))
  expect_identical(out$expert_taxon[1], "Gobiidae")
  expect_identical(out$expert_rank[1], "family")
  expect_identical(out$expert_reason[1], "larval gobies are not separable here")
  # the call as reviewed, beside the new rank
  expect_identical(out$expert_original_taxon, c("Clevelandia ios", "Atherinops affinis"))
  expect_identical(out$expert_original_rank, c("species", "species"))
  # never lumped as implausible, in the columns or in what is printed
  expect_false(any(unlist(out[grepl("^expert_", names(out))]) %in% c("implausible", "plausible")))
  expect_false(any(grepl("implausible", msgs)))
  expect_true(any(grepl("expert verdicts: keep 1, coarsen 1, replace 0, remove 0", msgs, fixed = TRUE)))
  # the posterior (and every input column) is unchanged
  expect_identical(out$consensus_posterior, df$consensus_posterior)
  expect_identical(out[names(df)], df)
})

test_that("the prompt is method-blind: no pipeline column, no method name", {
  m <- .er_mock(.era_by_name)
  .era_run(llm_fn = m$fn)
  p <- m$state$prompts[[1]]
  expect_false(grepl("0.123456|0.654321|0.987654", p))
  expect_false(grepl("posterior", p, ignore.case = TRUE))
  expect_false(grepl("TaxaID", p, fixed = TRUE))
  expect_match(p, "DATA TYPE: eDNA", fixed = TRUE)
  expect_match(p, "MARKER / METHOD: 12S", fixed = TRUE)
  expect_match(p, "DATA DETAILS: none supplied", fixed = TRUE)
  expect_match(p, "site: Mugu", fixed = TRUE)
})

test_that("data_details is rendered as a fixed block in the action prompt", {
  m <- .er_mock(.era_by_name)
  .era_run(llm_fn = m$fn, data_details = list(marker = "12S MiFish-U", amplicon_length = 170, platform = "MiSeq"))
  expect_match(m$state$prompts[[1]],
    "DATA DETAILS (facts about how the data were produced):\n  marker: 12S MiFish-U\n  amplicon_length: 170\n  platform: MiSeq\n",
    fixed = TRUE
  )
})

test_that("evidence is shown per observation, and items are de-duplicated on it", {
  calls <- .er_calls()[1:3, ]
  calls$taxon[2] <- "Fundulus lima" # same name as row 1, different evidence
  ev <- .er_hits()
  m <- .er_mock(function(p, n) .er_json(lapply(.er_ids(p, "E"), function(i) .er_obj(i, "keep"))))
  out <- .era_run(calls, llm_fn = m$fn, evidence = ev, top_n = 2L)
  p <- m$state$prompts[[1]]
  expect_identical(length(.er_ids(p, "E")), 3L)
  expect_match(p, "1. Fundulus lima | identity=99 | coverage=100", fixed = TRUE)
  expect_match(p, "2. Fundulus parvipinnis | identity=97.5 | coverage=100", fixed = TRUE)
  # top_n = 2 drops the third hit; the posterior column is never sent.
  expect_false(grepl("Fundulus heteroclitus", p, fixed = TRUE))
  expect_false(grepl("0.424242", p, fixed = TRUE))
  # keep: the called name is among the hits shown for row 1, not for row 2.
  expect_identical(out$expert_in_evidence, c(TRUE, FALSE, TRUE))
})

test_that("a replacement's source is the model's claim; in_evidence is the code's check", {
  ev <- .er_hits()
  m <- .er_mock(function(p, n) {
    .er_json(lapply(.er_ids(p, "E"), function(i) {
      if (identical(.er_name_of(p, i), "Fundulus lima")) {
        .er_obj(i, "replace", "Fundulus parvipinnis", "species", "evidence", 0.7)
      } else {
        .er_obj(i, "replace", "Leuresthes tenuis", "species", "local_knowledge", 0.5)
      }
    }))
  })
  out <- .era_run(.er_calls()[1:2, ], llm_fn = m$fn, evidence = ev)
  expect_identical(out$expert_replacement_source, c("evidence", "local_knowledge"))
  # Leuresthes tenuis IS in u2's hits although the model said local_knowledge:
  # both are kept, so the disagreement is visible.
  expect_identical(out$expert_in_evidence, c(TRUE, TRUE))
})

test_that("unusable answers are re-asked, then left NA and reported (planted failures)", {
  bad <- list(
    function(i) .er_obj(i, "delete"), # not an action
    function(i) .er_obj(i, "coarsen", "Fundulus", "species"), # not coarser than species
    function(i) .er_obj(i, "replace", "Fundulus parvipinnis", "species", NULL), # no source
    function(i) .er_obj(i, "replace", "Fundulus parvipinnis", "species", "guess"), # bad source
    function(i) .er_obj(i, "keep", confidence = 1.5), # out of [0, 1]
    function(i) .er_obj(i, "keep", confidence = "high"), # not a number
    function(i) .er_obj(i, "coarsen", NULL, "genus"), # coarsen with no taxon
    function(i) .er_obj(i, "replace", "Fundulus\nparvipinnis", "species", "evidence"), # control char
    function(i) .er_obj(i, "replace", "Fundulus parvipinnis", "subclade", "evidence") # not a rank
  )
  for (k in seq_along(bad)) {
    m <- .er_mock(function(p, n) .er_json(lapply(.er_ids(p, "E"), bad[[k]])))
    expect_warning(
      out <- .era_run(.er_calls()[1, ], llm_fn = m$fn, max_retries = 2L),
      "no expert answer", info = k
    )
    expect_true(is.na(out$expert_action), info = k)
    expect_true(is.na(out$expert_verdict), info = k)
    expect_identical(attr(out, "n_unreviewed_rows"), 1L, info = k)
    expect_identical(attr(out, "unreviewed_items"), "Fundulus lima", info = k)
    # The first call, then one re-ask; that re-ask recovers nothing, so the
    # remaining budget is not spent asking the same question again.
    expect_identical(m$state$n, 2L, info = k)
  }
})

test_that("an omitted item is re-asked alone and recovered", {
  m <- .er_mock(function(p, n) {
    ids <- .er_ids(p, "E")
    if (n == 1L) ids <- ids[-1L]
    .er_json(lapply(ids, function(i) .er_obj(i, "keep")))
  })
  out <- .era_run(llm_fn = m$fn)
  expect_false(anyNA(out$expert_action))
  expect_identical(m$state$n, 2L)
  expect_identical(length(.er_ids(m$state$prompts[[2]], "E")), 1L)
  expect_identical(attr(out, "n_unreviewed_rows"), 0L)
  expect_identical(attr(out, "unreviewed_items"), character(0))
})

test_that("on_unreviewed = 'error' stops; a hard llm_fn error is not retried", {
  m <- .er_mock(function(p, n) "not json at all")
  expect_error(.era_run(llm_fn = m$fn, on_unreviewed = "error"), "no expert answer")
  broken <- .er_mock(function(p, n) stop("HTTP 401"))
  expect_warning(
    expect_warning(out <- .era_run(llm_fn = broken$fn), "HTTP 401"),
    "no expert answer"
  )
  expect_identical(broken$state$n, 1L)
  expect_true(all(is.na(out$expert_action)))
})

test_that("reproducibility columns are filled per row", {
  m <- .er_mock(.era_by_name, model = "claude-test-9")
  out <- .era_run(llm_fn = m$fn)
  expect_identical(unique(out$expert_model), "claude-test-9")
  expect_identical(unique(out$expert_model_label), "mock-label")
  expect_true(all(is.na(out$expert_temperature)))
  expect_identical(unique(out$expert_prompt_hash),
    attr(review_prompt_template("observation", "eDNA"), "template_hash"))
  expect_identical(unique(out$expert_template_version), "expert-v1")
  expect_identical(unique(out$expert_package_version), as.character(utils::packageVersion("TaxaFlag")))
  expect_identical(unique(out$expert_mode), "observation")
  expect_true(all(nzchar(out$expert_cache_key)))
  expect_identical(out$expert_cache_key[2], out$expert_cache_key[5])
  expect_false(identical(out$expert_cache_key[1], out$expert_cache_key[2]))
  expect_identical(out$expert_cached, rep(FALSE, 5L))
})

test_that("the cache serves a second run with no call, and keys on what is asked", {
  cd <- tempfile("era_cache")
  m1 <- .er_mock(.era_by_name)
  first <- .era_run(llm_fn = m1$fn, cache_dir = cd)
  expect_true(all(grepl("_expert_review\\.rds$", list.files(cd))))
  m2 <- .er_mock(function(p, n) stop("must not be called"))
  second <- .era_run(llm_fn = m2$fn, cache_dir = cd)
  expect_identical(m2$state$n, 0L)
  expect_identical(second$expert_action, first$expert_action)
  expect_identical(second$expert_model, first$expert_model)
  expect_identical(second$expert_cached, rep(TRUE, 5L))
  # A different data_details is a different question: a miss.
  m3 <- .er_mock(.era_by_name)
  .era_run(llm_fn = m3$fn, cache_dir = cd, data_details = list(platform = "MiSeq"))
  expect_identical(m3$state$n, 1L)
  # Unanswered items are never cached.
  cd2 <- tempfile("era_cache_bad")
  m4 <- .er_mock(function(p, n) "[]")
  suppressWarnings(.era_run(llm_fn = m4$fn, cache_dir = cd2))
  expect_identical(length(list.files(cd2)), 0L)
  # The expert cache is managed by taxaflag_clear_cache() like the review cache.
  inv <- taxaflag_clear_cache(cache_dir = cd, dry_run = TRUE)
  expect_identical(nrow(inv), length(list.files(cd)))
})

test_that("guards: candidate sets, missing columns, forbidden evidence, empty input", {
  m <- .er_keep_all()
  df <- .er_calls()
  df$plausible_taxa <- I(as.list(df$taxon))
  expect_error(.era_run(df, llm_fn = m$fn, plausible_taxa_col = "plausible_taxa"), "plausible_taxa_col")
  expect_error(.era_run(.er_calls(), llm_fn = m$fn, count_col = "reads"), "mode = \"list\"")
  expect_error(
    review_assignments(.er_calls(), taxon_col = "taxon", site_col = "SITE_X",
      context = .er_ctx, data_type = "eDNA", llm_fn = m$fn, pause_seconds = 0,
      verbose = FALSE, action_set = TRUE),
    "SITE_X"
  )
  # Evidence naming a pipeline quantity is refused: the prompt must stay method-blind.
  expect_error(.era_run(llm_fn = m$fn, evidence = .er_hits(), evidence_cols = c("identity", "consensus_posterior")),
    "consensus_posterior")
  expect_error(.era_run(llm_fn = m$fn, evidence = .er_hits(), evidence_cols = "prior_weight"), "prior_weight")
  # Evidence with none of the named columns.
  expect_error(.era_run(llm_fn = m$fn, evidence = .er_hits(), evidence_cols = "bitscore"), "none of")
  # Evidence without the observation column on the calls.
  calls <- .er_calls(); calls$observation_id <- NULL
  expect_error(.era_run(calls, llm_fn = m$fn, evidence = .er_hits()), "observation_id")
  expect_error(.era_run(llm_fn = m$fn, evidence = .er_hits(), top_n = 0L), "top_n")
  # Empty cases: no rows, and no named taxon.
  expect_error(.era_run(.er_calls()[0, ], llm_fn = m$fn), "No non-NA taxa")
  none <- .er_calls(); none$taxon <- NA_character_
  expect_error(.era_run(none, llm_fn = m$fn), "No non-NA taxa")
  expect_identical(m$state$n, 0L)
})

test_that("rows with no taxon are left NA and are not counted as unreviewed", {
  df <- .er_calls()
  df$taxon[3] <- NA
  m <- .er_keep_all()
  out <- .era_run(df, llm_fn = m$fn)
  expect_true(is.na(out$expert_action[3]))
  expect_false(anyNA(out$expert_action[-3]))
  expect_identical(attr(out, "n_unreviewed_rows"), 0L)
})

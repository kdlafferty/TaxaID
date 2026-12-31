# review_assignments(mode = "list"): the expert sees a whole site's (or the
# whole table's) list of reported names in one call, with counts if supplied,
# and returns the action set for each name. Mocks only.

.erl_calls <- function() {
  data.frame(
    observation_id = paste0("u", 1:7),
    taxon = c("Fundulus lima", "Atherinops affinis", "Atherinops affinis",
              "Homo sapiens", "Gobiidae", "Atherinops affinis", "Gillichthys mirabilis"),
    rank = c("species", "species", "species", "species", "family", "species", "species"),
    Site = c("Mugu", "Mugu", "Mugu", "Mugu", "Mugu", "Carp", "Carp"),
    reads = c(120, 5000, 2500, 40, 300, 800, NA),
    consensus_posterior = c(0.123456, 0.654321, 0.654321, 0.111111, 0.987654, 0.5, 0.25),
    stringsAsFactors = FALSE
  )
}

.erl_run <- function(df = .erl_calls(), llm_fn, ...) {
  review_assignments(df,
    taxon_col = "taxon", taxon_rank_col = "rank", site_col = "Site",
    context = .er_ctx, target_group = "fish", marker = "12S",
    data_type = "eDNA", llm_fn = llm_fn, model_label = "mock-label",
    pause_seconds = 0, verbose = FALSE, mode = "list", ...
  )
}

.erl_by_name <- function(p, n) {
  .er_json(lapply(.er_answer_ids(p), function(i) {
    switch(.er_name_of(p, i),
      "Fundulus lima" = .er_obj(i, "replace", "Fundulus parvipinnis", "species", "local_knowledge", 0.8),
      "Homo sapiens" = .er_obj(i, "remove", confidence = 0.99),
      "Gobiidae" = .er_obj(i, "keep", confidence = 0.7),
      .er_obj(i, "keep", confidence = 0.9)
    )
  }))
}

test_that("one call per site list; every name answered; rows mapped back", {
  m <- .er_mock(.erl_by_name)
  out <- .erl_run(llm_fn = m$fn, count_col = "reads")
  expect_identical(m$state$n, 2L)
  expect_identical(out$expert_action, c("replace", "keep", "keep", "remove", "keep", "keep", "keep"))
  expect_identical(out$expert_list, c(rep("Mugu", 5L), rep("Carp", 2L)))
  expect_identical(out$expert_mode, rep("list", 7L))
  expect_identical(out$expert_verdict, out$expert_action) # the raw verdict, never plausible / implausible
  expect_identical(out[names(.erl_calls())], .erl_calls())
})

test_that("the list prompt shows every name once, with summed counts, and no pipeline column", {
  m <- .er_mock(.erl_by_name)
  .erl_run(llm_fn = m$fn, count_col = "reads")
  p <- m$state$prompts[[which(vapply(m$state$prompts, function(x) grepl("site Mugu", x, fixed = TRUE), logical(1)))]]
  expect_identical(length(.er_ids(p, "L")), 4L)
  expect_identical(length(.er_answer_ids(p)), 4L)
  expect_match(p, "Atherinops affinis (rank: species) [count: 7500]", fixed = TRUE)
  expect_match(p, "Homo sapiens (rank: species) [count: 40]", fixed = TRUE)
  expect_false(grepl("0.654321|0.123456", p))
  expect_false(grepl("posterior", p, ignore.case = TRUE))
  # A name whose counts are all NA shows no count rather than a zero.
  pc <- m$state$prompts[[which(vapply(m$state$prompts, function(x) grepl("site Carp", x, fixed = TRUE), logical(1)))]]
  expect_match(pc, "Gillichthys mirabilis (rank: species)\n", fixed = TRUE)
  expect_false(grepl("Gillichthys mirabilis (rank: species) [count", pc, fixed = TRUE))
})

test_that("without count_col no count is shown", {
  m <- .er_mock(.erl_by_name)
  .erl_run(llm_fn = m$fn)
  expect_false(any(grepl("[count:", unlist(m$state$prompts), fixed = TRUE)))
})

test_that("a re-ask shows the full list but asks only for the missing names", {
  m <- .er_mock(function(p, n) {
    ids <- .er_answer_ids(p)
    if (n == 1L) ids <- ids[-1L]
    .er_json(lapply(ids, function(i) .er_obj(i, "keep")))
  })
  out <- .erl_run(.erl_calls()[1:5, ], llm_fn = m$fn)
  expect_identical(m$state$n, 2L)
  expect_identical(length(.er_ids(m$state$prompts[[2]], "L")), 4L)
  expect_identical(.er_answer_ids(m$state$prompts[[2]]), "L1")
  expect_false(anyNA(out$expert_action))
})

test_that("with no site column the whole table is one list; an absent named site_col is an error", {
  df <- .erl_calls()
  df$Site <- NULL
  m <- .er_mock(.erl_by_name)
  out <- review_assignments(df,
    taxon_col = "taxon", taxon_rank_col = "rank",
    context = .er_ctx, data_type = "eDNA", llm_fn = m$fn,
    pause_seconds = 0, verbose = FALSE, mode = "list"
  )
  expect_identical(m$state$n, 1L)
  expect_identical(unique(out$expert_list), "all")
  expect_match(m$state$prompts[[1]], "the whole study", fixed = TRUE)
  expect_error(.erl_run(df, llm_fn = m$fn), "Site")
})

test_that("rows with no site form their own list, named as such", {
  df <- .erl_calls()
  df$Site[7] <- NA
  m <- .er_mock(.erl_by_name)
  out <- .erl_run(df, llm_fn = m$fn)
  expect_identical(m$state$n, 3L)
  expect_identical(out$expert_list[7], "(site not given)")
})

test_that("list-mode guards (planted failures and the empty case)", {
  m <- .er_keep_all("L")
  expect_error(.erl_run(llm_fn = m$fn, count_col = "nope"), "nope")
  df <- .erl_calls(); df$reads <- as.character(df$reads)
  expect_error(.erl_run(df, llm_fn = m$fn, count_col = "reads"), "numeric")
  expect_error(.erl_run(llm_fn = m$fn, evidence = .er_hits()), "evidence")
  expect_error(.erl_run(.erl_calls()[0, ], llm_fn = m$fn), "No non-NA taxa")
  expect_identical(m$state$n, 0L)
})

test_that("the list cache keys on the whole list: a changed list is a miss", {
  cd <- tempfile("erl_cache")
  m1 <- .er_mock(.erl_by_name)
  .erl_run(llm_fn = m1$fn, cache_dir = cd)
  m2 <- .er_mock(function(p, n) stop("must not be called"))
  again <- .erl_run(llm_fn = m2$fn, cache_dir = cd)
  expect_identical(m2$state$n, 0L)
  expect_true(all(again$expert_cached))
  # Drop one Mugu name: Mugu's list changed (a miss), Carp's did not (a hit).
  m3 <- .er_mock(.erl_by_name)
  .erl_run(.erl_calls()[-4, ], llm_fn = m3$fn, cache_dir = cd)
  expect_identical(m3$state$n, 1L)
  expect_match(m3$state$prompts[[1]], "site Mugu", fixed = TRUE)
})

test_that("list mode's prompt hash is the list template's", {
  m <- .er_mock(.erl_by_name)
  out <- .erl_run(llm_fn = m$fn)
  expect_identical(unique(out$expert_prompt_hash),
    attr(review_prompt_template("list", "eDNA"), "template_hash"))
})

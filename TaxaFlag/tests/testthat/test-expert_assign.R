# expert_assign(): the expert as the assigner. Per observation it is shown the
# top hits (taxon and raw scores) plus the study context, never a TaxaID
# quantity, and names a taxon and rank, or nothing. Mocks only.

.eas_run <- function(hits = .er_hits(), llm_fn, ...) {
  expert_assign(hits,
    context = .er_ctx, data_type = "eDNA", target_group = "fish",
    llm_fn = llm_fn, model_label = "mock-label", pause_seconds = 0,
    verbose = FALSE, ...
  )
}

# Answers by the first hit shown for each observation.
.eas_answer <- function(p, n) {
  ids <- .er_ids(p, "O")
  .er_json(lapply(ids, function(i) {
    blk <- regmatches(p, regexpr(sprintf("\\[%s\\][^\n]*\n +1\\. [^|]*", i), p))
    first <- trimws(sub(".*1\\. ", "", blk))
    switch(first,
      "Fundulus lima" = list(id = i, taxon = "Fundulus parvipinnis", rank = "species",
        source = "evidence", confidence = 0.8, reason = "F. lima is not local"),
      "Atherinops affinis" = list(id = i, taxon = "Atherinopsidae", rank = "family",
        source = "evidence", confidence = 0.9, reason = "ties"),
      "Homo sapiens" = list(id = i, taxon = NULL, rank = NULL, source = NULL,
        confidence = 0.95, reason = "contaminant")
    )
  }))
}

test_that("one row per observation, in input order, with the expert's call", {
  m <- .er_mock(.eas_answer)
  out <- .eas_run(llm_fn = m$fn)
  expect_identical(out$observation_id, c("u1", "u2", "u3"))
  expect_identical(out$expert_taxon, c("Fundulus parvipinnis", "Atherinopsidae", NA))
  expect_identical(out$expert_rank, c("species", "family", NA))
  expect_identical(out$expert_replacement_source, c("evidence", "evidence", NA))
  expect_equal(out$expert_confidence, c(0.8, 0.9, 0.95))
  expect_identical(out$expert_n_candidates, c(3L, 2L, 1L))
  # Code check: the species is among u1's hits; the family name is not a hit
  # name (no lineage columns were supplied); no call has no check.
  expect_identical(out$expert_in_evidence, c(TRUE, FALSE, NA))
  expect_identical(unique(out$expert_mode), "assign")
  expect_identical(unique(out$expert_prompt_hash),
    attr(review_prompt_template("assign", "eDNA"), "template_hash"))
  expect_identical(m$state$n, 1L)
})

test_that("the prompt carries hits and raw scores, never a posterior or a method", {
  m <- .er_mock(.eas_answer)
  .eas_run(llm_fn = m$fn)
  p <- m$state$prompts[[1]]
  expect_match(p, "1. Fundulus lima | identity=99 | coverage=100", fixed = TRUE)
  expect_match(p, "3. Fundulus heteroclitus | identity=95.1 | coverage=98", fixed = TRUE)
  for (s in c("0.424242", "0.313131", "0.515151", "posterior", "TaxaID")) {
    expect_false(grepl(s, p, ignore.case = TRUE), info = s)
  }
  expect_match(p, "DATA TYPE: eDNA", fixed = TRUE)
  # The observation ids of the caller are not sent either.
  expect_false(grepl("u1", p, fixed = TRUE))
})

test_that("top_n keeps the best hits by the first evidence column", {
  m <- .er_mock(.eas_answer)
  out <- .eas_run(llm_fn = m$fn, top_n = 1L)
  p <- m$state$prompts[[1]]
  expect_false(grepl("Fundulus parvipinnis", p, fixed = TRUE))
  expect_identical(out$expert_n_candidates, c(1L, 1L, 1L))
  # Shuffled input: the order shown is still best first.
  h <- .er_hits()[c(3, 1, 2, 5, 4, 6), ]
  m2 <- .er_mock(.eas_answer)
  .eas_run(h, llm_fn = m2$fn)
  expect_true(regexpr("1. Fundulus lima", m2$state$prompts[[1]], fixed = TRUE) > 0)
})

test_that("observations with identical evidence are asked once", {
  h <- rbind(.er_hits(), transform(.er_hits()[.er_hits()$observation_id == "u2", ], observation_id = "u9"))
  m <- .er_mock(.eas_answer)
  out <- .eas_run(h, llm_fn = m$fn)
  expect_identical(length(.er_ids(m$state$prompts[[1]], "O")), 3L)
  expect_identical(out$observation_id, c("u1", "u2", "u3", "u9"))
  expect_identical(out$expert_taxon[4], out$expert_taxon[2])
  expect_identical(out$expert_cache_key[4], out$expert_cache_key[2])
})

test_that("a site column is shown per observation and keys the item", {
  h <- .er_hits()
  h$site <- c("Mugu", "Mugu", "Mugu", "Carp", "Carp", "Mugu")
  sites <- data.frame(site = c("Mugu", "Carp"), lat = c(34.1, 34.4), lon = c(-119.1, -119.5))
  m <- .er_mock(.eas_answer)
  .eas_run(h, llm_fn = m$fn, sites = sites)
  expect_match(m$state$prompts[[1]], "site: Mugu (lat 34.10, lon -119.10)", fixed = TRUE)
  bad <- h
  bad$site[2] <- "Carp" # u1 now spans two sites
  expect_error(.eas_run(bad, llm_fn = m$fn), "more than one site")
})

test_that("unusable answers are re-asked then left NA (planted failures)", {
  bad <- list(
    function(i) list(id = i, taxon = "Fundulus parvipinnis", rank = "species", source = "guess", confidence = 0.5),
    function(i) list(id = i, taxon = "Fundulus parvipinnis", rank = "kingdomish", source = "evidence", confidence = 0.5),
    function(i) list(id = i, taxon = "Fundulus parvipinnis", rank = "species", source = "evidence", confidence = -0.1),
    function(i) list(id = i, taxon = "Fundulus parvipinnis", rank = NULL, source = "evidence", confidence = 0.5),
    function(i) list(id = "O99", taxon = "Fundulus parvipinnis", rank = "species", source = "evidence", confidence = 0.5)
  )
  for (k in seq_along(bad)) {
    m <- .er_mock(function(p, n) .er_json(lapply(.er_ids(p, "O"), bad[[k]])))
    expect_warning(out <- .eas_run(.er_hits()[1, ], llm_fn = m$fn), "no expert answer", info = k)
    expect_true(is.na(out$expert_confidence), info = k)
    expect_identical(attr(out, "n_unreviewed_rows"), 1L, info = k)
    expect_identical(attr(out, "unreviewed_items"), "u1", info = k)
  }
})

test_that("guards: missing columns, forbidden evidence, empty input, bad args", {
  m <- .er_mock(.eas_answer)
  expect_error(.eas_run(.er_hits()[0, ], llm_fn = m$fn), "no hits")
  h <- .er_hits(); h$taxon <- NA_character_
  expect_error(.eas_run(h, llm_fn = m$fn), "no hits")
  expect_error(.eas_run(.er_hits()[, -1], llm_fn = m$fn), "observation_id")
  expect_error(.eas_run(llm_fn = m$fn, evidence_cols = "bitscore"), "none of")
  # The expert must never receive a TaxaID posterior or prior.
  expect_error(.eas_run(llm_fn = m$fn, evidence_cols = c("identity", "consensus_posterior")), "consensus_posterior")
  expect_error(.eas_run(llm_fn = m$fn, evidence_cols = "winner_prior"), "winner_prior")
  expect_error(.eas_run(llm_fn = m$fn, top_n = NA), "top_n")
  expect_error(.eas_run(llm_fn = m$fn, data_details = list("x")), "named")
  expect_error(expert_assign(.er_hits(), context = .er_ctx, data_type = "DNA", llm_fn = m$fn), "data_type")
  expect_error(expert_assign(.er_hits(), data_type = "eDNA", llm_fn = m$fn), "context")
  expect_error(expert_assign(as.list(.er_hits()), context = .er_ctx, data_type = "eDNA", llm_fn = m$fn), "data frame")
  expect_identical(m$state$n, 0L)
})

test_that("the cache serves a re-run with no call; closures without model_label are refused", {
  cd <- tempfile("eas_cache")
  m1 <- .er_mock(.eas_answer)
  first <- .eas_run(llm_fn = m1$fn, cache_dir = cd)
  m2 <- .er_mock(function(p, n) stop("must not be called"))
  second <- .eas_run(llm_fn = m2$fn, cache_dir = cd)
  expect_identical(m2$state$n, 0L)
  expect_identical(second$expert_taxon, first$expert_taxon)
  expect_true(all(second$expert_cached))
  expect_error(
    expert_assign(.er_hits(), context = .er_ctx, data_type = "eDNA",
      llm_fn = m1$fn, cache_dir = cd, pause_seconds = 0, verbose = FALSE),
    "model_label"
  )
})

test_that("obs_per_call batches the observations", {
  m <- .er_mock(.eas_answer)
  out <- .eas_run(llm_fn = m$fn, obs_per_call = 1L)
  expect_identical(m$state$n, 3L)
  expect_false(anyNA(out$expert_confidence))
  expect_identical(length(attr(out, "llm_prompts")), 3L)
})

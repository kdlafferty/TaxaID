# Tests first (SPEC_REVIEW_R1R2_r2, rank 2): assign_scores(unreferenced_evidence =).
# Written BEFORE the code. On the base (93a4a4b8) every test that passes
# unreferenced_evidence errors with "unused argument", so the file is red until
# the formal exists. T2.1 and T2.6 also encode behaviour that is IMPOSSIBLE on base:
# there an unreferenced row gets a median of ratios <= 1 = the best listed taxon.

.make_residual_hyp <- function(p, h2_genus = "Alpha", obs = "IMG_1",
                               with_h2 = TRUE, with_h3 = TRUE) {
  n <- length(p)
  genera <- c("Alpha", "Beta", "Gamma", "Delta")[seq_len(n)]
  h1 <- data.frame(
    observation_id = obs,
    score_original = p,
    taxon_name = paste(genera, "one"),
    taxon_name_rank = "species",
    family = "Fam",
    genus = genera,
    species = paste(genera, "one"),
    hypothesis_type = "specific_candidate",
    stringsAsFactors = FALSE
  )
  out <- h1
  if (with_h2) {
    out <- rbind(out, data.frame(
      observation_id = obs, score_original = NA_real_,
      taxon_name = paste(h2_genus, "sp."), taxon_name_rank = "genus",
      family = "Fam", genus = h2_genus, species = NA_character_,
      hypothesis_type = "unreferenced_species", stringsAsFactors = FALSE
    ))
  }
  if (with_h3) {
    out <- rbind(out, data.frame(
      observation_id = obs, score_original = NA_real_,
      taxon_name = "Fam sp.", taxon_name_rank = "family",
      family = "Fam", genus = NA_character_, species = NA_character_,
      hypothesis_type = "unreferenced_genus", stringsAsFactors = FALSE
    ))
  }
  out
}

.lik <- function(res, type) res$score_likelihood[res$hypothesis_type %in% type]

test_that("T2.1 residual: a low-confidence image lets the unreferenced congener beat every listed taxon", {
  hyp <- .make_residual_hyp(c(0.04, 0.03, 0.02))
  res <- assign_scores(hyp, score_type = "probability",
                       unreferenced_evidence = "residual")
  h1 <- .lik(res, "specific_candidate")
  expect_equal(sort(h1), sort(c(0.04, 0.03, 0.02)))          # raw p, not p / max
  expect_equal(.lik(res, "unreferenced_species"), 1 - 0.09)  # r = 1 - sum(p)
  expect_equal(.lik(res, "unreferenced_genus"), 1 - 0.09)
  expect_gt(.lik(res, "unreferenced_species"), max(h1))      # impossible under "median"
})

test_that("T2.2 residual: a confident image keeps the listed taxon on top", {
  hyp <- .make_residual_hyp(c(0.95, 0.03))
  res <- assign_scores(hyp, score_type = "probability",
                       unreferenced_evidence = "residual")
  expect_equal(.lik(res, "unreferenced_species"), 0.02)
  expect_gt(max(.lik(res, "specific_candidate")), .lik(res, "unreferenced_species"))
})

test_that("T2.3 default is 'median' and equals the explicit 'median' call", {
  hyp <- .make_residual_hyp(c(0.04, 0.03, 0.02))
  a <- assign_scores(hyp, score_type = "probability")
  b <- assign_scores(hyp, score_type = "probability", unreferenced_evidence = "median")
  expect_identical(a, b)
  # and "median" keeps today's rule: the H2 row is the congener's ratio (Alpha is the top, ratio 1)
  expect_equal(.lik(b, "unreferenced_species"), 1)
  expect_equal(max(.lik(b, "specific_candidate")), 1)
})

test_that("T2.4 residual guards: sum > 1, p > 1, and similarity_softmax all error", {
  expect_error(
    assign_scores(.make_residual_hyp(c(0.7, 0.6)), score_type = "probability",
                  unreferenced_evidence = "residual"),
    "softmax"
  )
  expect_error(
    suppressWarnings(assign_scores(.make_residual_hyp(c(1.5, 0.2)), score_type = "probability",
                                   unreferenced_evidence = "residual")),
    "softmax|\\[0, 1\\]|scale"  # p > 1 also makes sum > 1; either guard may fire first
  )
  expect_error(
    assign_scores(.make_residual_hyp(c(90, 50)), score_type = "similarity_softmax",
                  unreferenced_evidence = "residual"),
    "probability"
  )
  expect_error(
    assign_scores(.make_residual_hyp(c(0.2, 0.1)), score_type = "probability",
                  unreferenced_evidence = "bogus")
  )
})

test_that("T2.5 EMPTY: no H2/H3 rows -> same as 'median'; zero-row input -> zero rows", {
  hyp <- .make_residual_hyp(c(0.04, 0.03), with_h2 = FALSE, with_h3 = FALSE)
  a <- assign_scores(hyp, score_type = "probability", unreferenced_evidence = "median")
  b <- assign_scores(hyp, score_type = "probability", unreferenced_evidence = "residual")
  expect_equal(b$score_likelihood, a$score_likelihood)
  z <- assign_scores(hyp[0, ], score_type = "probability", unreferenced_evidence = "residual")
  expect_equal(nrow(z), 0L)
})

test_that("T2.7 documented limit: sigmoid-like scores summing below 1 are NOT caught", {
  # BirdNET-style independent detections 0.2 and 0.1 (sum 0.3). The guard is
  # one-sided (sum > 1 only), so this runs and misreads the input. The help says
  # sigmoid outputs must use "median"; this test pins the limit so any change to
  # the guard is visible.
  hyp <- .make_residual_hyp(c(0.2, 0.1))
  expect_no_error(
    assign_scores(hyp, score_type = "probability", unreferenced_evidence = "residual")
  )
  res <- assign_scores(hyp, score_type = "probability", unreferenced_evidence = "residual")
  expect_equal(.lik(res, "unreferenced_species"), 0.7)
})

test_that("residual records the rule in score_method", {
  res <- assign_scores(.make_residual_hyp(c(0.04, 0.03)), score_type = "probability",
                       unreferenced_evidence = "residual")
  expect_true(all(grepl("\\+residual$", res$score_method)))
})

test_that("residual labels only observations it scored (planted mixed case)", {
  with_unref <- .make_residual_hyp(c(0.04, 0.03), obs = "IMG_A")
  without <- .make_residual_hyp(c(0.04, 0.03), obs = "IMG_B", with_h2 = FALSE, with_h3 = FALSE)
  res <- assign_scores(rbind(with_unref, without), score_type = "probability",
                       unreferenced_evidence = "residual")
  expect_true(all(res$score_method[res$observation_id == "IMG_A"] == "probability+residual"))
  expect_true(all(res$score_method[res$observation_id == "IMG_B"] == "probability"))
  # IMG_B is scored by the median rule: best listed taxon = 1
  expect_equal(max(res$score_likelihood[res$observation_id == "IMG_B"]), 1)
})

test_that("unreferenced_evidence is the LAST formal", {
  f <- names(formals(assign_scores))
  expect_identical(f[length(f)], "unreferenced_evidence")
})

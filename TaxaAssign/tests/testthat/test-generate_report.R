# Tests for generate_report.R

# --- Helpers: mock data -------------------------------------------------------

.mock_posterior_result <- function() {
  df <- data.frame(
    observation_id = rep(c("S1", "S2", "S3"), each = 3),
    taxon_name = rep(c("Gobius niger", "Pomatoschistus minutus", NA_character_), 3),
    taxon_name_rank = rep(c("species", "species", NA_character_), 3),
    hypothesis_type = rep(c("specific_candidate", "specific_candidate", "unreferenced_family"), 3),
    range_status = rep(c("native", "native", "unknown"), 3),
    habitat_fit = rep(c("expected", "occasional", "unlikely"), 3),
    information_quality = rep(c("high", "moderate", "low"), 3),
    score_likelihood = rep(c(0.6, 0.3, 0.1), 3),
    score_likelihood_mean = rep(c(0.6, 0.3, 0.1), 3),
    score_likelihood_sd = rep(c(0.05, 0.03, 0.01), 3),
    prior_mean = rep(c(0.5, 0.3, 0.2), 3),
    prior_alpha = rep(c(25, 3, 0.6), 3),
    prior_beta = rep(c(25, 7, 2.4), 3),
    posterior_point_est = rep(c(0.65, 0.25, 0.10), 3),
    posterior_mean = rep(c(0.64, 0.26, 0.10), 3),
    posterior_sd = rep(c(0.05, 0.04, 0.02), 3),
    confidence_score = rep(c(0.80, 0.15, 0.05), 3),
    stringsAsFactors = FALSE
  )
  attr(df, "report_params") <- list(
    score_sharpness       = 0.1,
    unknown_lik_weight    = 0.05,
    prior_phi             = c(high = 50, moderate = 10, low = 3),
    score_threshold       = 80,
    top_n                 = 10L,
    n_sims                = 1000L,
    absent_detection_prob = 0.80
  )
  df
}

.mock_bayesian_result <- function() {
  df <- data.frame(
    observation_id = rep(c("S1", "S2", "S3"), each = 3),
    taxon_name = rep(c("Gobius niger", "Pomatoschistus minutus", NA_character_), 3),
    taxon_name_rank = rep(c("species", "species", NA_character_), 3),
    hypothesis_type = rep(c("specific_candidate", "specific_candidate", "unreferenced_family"), 3),
    score_likelihood = rep(c(0.6, 0.3, 0.1), 3),
    score_likelihood_mean = rep(c(0.6, 0.3, 0.1), 3),
    score_likelihood_sd = rep(c(0.05, 0.03, 0.01), 3),
    prior_mean = rep(c(0.5, 0.3, 0.2), 3),
    prior_alpha = rep(c(25, 3, 0.6), 3),
    prior_beta = rep(c(25, 7, 2.4), 3),
    posterior_point_est = rep(c(0.65, 0.25, 0.10), 3),
    posterior_mean = rep(c(0.64, 0.26, 0.10), 3),
    posterior_sd = rep(c(0.05, 0.04, 0.02), 3),
    confidence_score = rep(c(0.80, 0.15, 0.05), 3),
    stringsAsFactors = FALSE
  )
  attr(df, "report_params") <- list(n_sims = 1000L)
  df
}

.mock_consensus <- function() {
  df <- data.frame(
    observation_id = c("S1", "S2", "S3"),
    consensus_taxon = c("Gobius niger", "Pomatoschistus minutus", "Gobius niger"),
    consensus_rank = c("species", "species", "species"),
    is_resolved = c(TRUE, TRUE, TRUE),
    consensus_posterior = c(0.65, 0.55, 0.60),
    consensus_confidence_score = c(0.80, 0.70, 0.75),
    n_plausible = c(2L, 2L, 2L),
    stringsAsFactors = FALSE
  )
  attr(df, "report_params") <- list(
    cumulative_threshold = 0.9,
    min_posterior        = 0.05,
    posterior_col        = "posterior_mean"
  )
  df
}



# --- .gather_report_params ----------------------------------------------------

test_that(".gather_report_params merges attributes from both objects", {
  result <- .mock_posterior_result()
  consensus <- .mock_consensus()
  params <- .gather_report_params(result, consensus)

  expect_equal(params$score_sharpness, 0.1)
  expect_equal(params$cumulative_threshold, 0.9)
  # result n_sims should override consensus if both present
  expect_equal(params$n_sims, 1000L)
})


# --- .extract_report_stats ----------------------------------------------------

test_that(".extract_report_stats computes correct summary statistics", {
  result <- .mock_posterior_result()
  consensus <- .mock_consensus()
  stats <- .extract_report_stats(result, consensus)

  expect_equal(stats$n_samples, 3)
  expect_equal(stats$n_resolved, 3)
  expect_equal(stats$resolution_rate, 100.0)
  expect_equal(stats$n_unique_taxa, 2)
  expect_true(stats$has_mc)
  expect_true(stats$has_confidence)
})


# --- .extract_unreferenced_stats ----------------------------------------------

test_that(".extract_unreferenced_stats extracts from S3 object", {
  # Build a minimal unreferenced_species_result
  unref <- structure(
    c("Gobius paganellus", "Gobius cobitis"),
    class = "unreferenced_species_result",
    census = data.frame(
      genus = "Gobius",
      in_reference = 2L,
      unreferenced = 2L,
      stringsAsFactors = FALSE
    ),
    plausible = c(
      "Gobius niger", "Gobius paganellus", "Gobius cobitis",
      "Gobius bucchichii"
    )
  )

  result <- .mock_posterior_result()
  consensus <- .mock_consensus()

  us <- .extract_unreferenced_stats(unref, result, consensus)

  expect_equal(us$n_unreferenced, 2)
  expect_equal(us$n_plausible, 4)
  expect_equal(us$frac_unreferenced, 0.5)
  expect_false(us$has_family_expansion)

  rc <- us$ref_completeness
  expect_equal(rc$n_genera, 1)
  expect_equal(rc$median_pct_ref, 50.0)
})


# --- .build_methods_text ------------------------------------------------------

# Strings that only the removed second-pass (prior update from the consensus)
# paragraphs printed. "empirical Bayes" alone is NOT one of them: the
# likelihood paragraph says "empirical Bayes shrinkage toward a global mean"
# on every Bayesian run, so a bare grepl() on it could never fail.
.second_pass_strings <- c(
  "Following the initial consensus",
  "single-pass empirical Bayes",
  "power-prior",
  "re-run for the affected observations",
  "EMPIRICAL BAYES",
  "Empirical Bayes refinement",
  "priors updated",
  "had priors updated"
)

.expect_no_second_pass_text <- function(txt) {
  for (s in .second_pass_strings) {
    expect_false(grepl(s, txt, fixed = TRUE), info = s)
  }
}

test_that(".build_methods_text produces Bayesian workflow methods", {
  set.seed(1) # simulation path: seeded here so other tests cannot shift its stream
  params <- list(
    n_sims = 1000L,
    cumulative_threshold = 0.9,
    min_posterior = 0.05
  )

  text <- .build_methods_text("bayesian", params, "eDNA", NULL,
    has_unreferenced = FALSE,
    has_family_expansion = FALSE
  )

  expect_true(grepl("hierarchical statistical model", text))
  expect_true(grepl("TaxaExpect", text))
  expect_false(grepl("unreferenced", text))
  .expect_no_second_pass_text(text)
})

test_that("stale confirmation report_params print no second-pass Methods paragraph", {
  # TaxaID 1.0 has no step that updates priors from the consensus. A
  # report_params list saved by an older run can still carry
  # confirmation_quantile / confirmation_discount; the Methods text must not
  # describe a step that no longer exists because those keys are present.
  set.seed(1) # simulation path: seeded here so other tests cannot shift its stream
  params <- list(
    n_sims = 1000L,
    cumulative_threshold = 0.9,
    min_posterior = 0.05,
    confirmation_quantile = 0.9,
    confirmation_discount = 0.25
  )
  text <- .build_methods_text("bayesian", params, "eDNA", NULL,
    has_unreferenced = FALSE,
    has_family_expansion = FALSE
  )
  expect_true(grepl("A consensus taxonomic assignment", text, fixed = TRUE))
  .expect_no_second_pass_text(text)
  # The guard can fail: the paragraph it looks for is not in the text, but the
  # consensus paragraph next to it is.
  expect_false("has_empirical_bayes" %in% names(formals(.build_methods_text)))
})

test_that("a result carrying an old prior_updated column prints no second-pass text", {
  # Objects saved by an older run can carry prior_updated (and
  # confirmation_* report_params). Neither the Methods text, the Results
  # template nor the LLM prompt may report a prior update from them.
  result <- .mock_bayesian_result()
  result$prior_updated <- rep(c(TRUE, FALSE, FALSE), 3)
  attr(result, "report_params") <- list(
    n_sims = 1000L, confirmation_quantile = 0.9, confirmation_discount = 0.25
  )
  consensus <- .mock_consensus()

  stats <- .extract_report_stats(result, consensus)
  expect_false(any(c("has_empirical_bayes", "n_prior_updated") %in% names(stats)))

  prompt <- .build_results_prompt(stats, NULL, NULL)
  expect_true(grepl("ASSIGNMENT SUMMARY", prompt, fixed = TRUE))
  .expect_no_second_pass_text(prompt)
  expect_false(grepl("empirical Bayes", prompt, ignore.case = TRUE))

  template <- .build_results_template(stats, NULL)
  .expect_no_second_pass_text(template)
  expect_false(grepl("empirical Bayes", template, ignore.case = TRUE))

  # The full LLM prompt (paragraph instructions + data block) as sent.
  seen <- NULL
  capture_llm <- function(prompt) {
    seen <<- prompt
    "Results prose."
  }
  out <- .build_results_llm(stats, NULL, NULL, capture_llm)
  expect_identical(out, "Results prose.")
  expect_true(grepl("Write 2-4 paragraphs", seen, fixed = TRUE))
  expect_false(grepl("empirical Bayes", seen, ignore.case = TRUE))

  report <- generate_report(result, consensus, llm_fn = NULL)
  expect_true(grepl("## Methods", report, fixed = TRUE))
  .expect_no_second_pass_text(report)
})


# --- .build_results_template --------------------------------------------------

test_that(".build_results_template produces structured text", {
  result <- .mock_posterior_result()
  consensus <- .mock_consensus()
  stats <- .extract_report_stats(result, consensus)

  text <- .build_results_template(stats, NULL)

  expect_true(grepl("3 observations", text))
  expect_true(grepl("100.0%", text, fixed = TRUE))
  expect_true(grepl("2 unique", text))
})


# --- generate_report (integration) -------------------------------------------

test_that("generate_report works with a Beta-prior result and NULL llm_fn", {
  result <- .mock_posterior_result()
  consensus <- .mock_consensus()

  report <- generate_report(result, consensus, llm_fn = NULL)

  expect_type(report, "character")
  expect_true(grepl("## Methods", report))
  expect_true(grepl("## Results", report))
  expect_true(grepl("hierarchical statistical model", report))
})

test_that("generate_report works with Bayesian result and NULL llm_fn", {
  result <- .mock_bayesian_result()
  consensus <- .mock_consensus()

  report <- generate_report(result, consensus, llm_fn = NULL)

  expect_type(report, "character")
  expect_true(grepl("## Methods", report))
  expect_true(grepl("hierarchical statistical model", report))
})


# --- the posterior's scope reaches the manuscript -----------------------------
# This paragraph is what a reader of the user's manuscript sees INSTEAD of the
# package documentation, so an unstated scope here is the one that reaches a
# journal. The Methods text has two branches (Monte Carlo and point estimate)
# and nothing else pinned either of them, so a branch could have shipped
# stating the posterior without saying what it is a posterior over.
test_that("the Methods text says the posterior is relative to the hypotheses offered", {
  consensus <- .mock_consensus()
  pin <- "relative to the hypotheses evaluated for each observation"
  not_calibrated <- "not[[:space:]]+calibrated probabilities that an assignment is correct"

  mc_marker <- "Monte Carlo simulations were performed"

  for (nm in c("point estimate", "Monte Carlo")) {
    result <- .mock_bayesian_result()
    if (identical(nm, "point estimate")) {
      # Both mocks ship n_sims = 1000L and generate_report() branches on
      # `n_sims > 0`, so without this override BOTH iterations took the Monte
      # Carlo path and the loop proved one branch twice.
      attr(result, "report_params")$n_sims <- 0L
    }
    report <- generate_report(result, consensus, llm_fn = NULL)

    # Prove which branch ran, so neither iteration can silently become the
    # other one again.
    if (identical(nm, "point estimate")) {
      expect_false(grepl(mc_marker, report, fixed = TRUE), info = nm)
    } else {
      expect_true(grepl(mc_marker, report, fixed = TRUE), info = nm)
    }

    expect_true(grepl(pin, report, fixed = TRUE), info = nm)
    expect_true(grepl(not_calibrated, report), info = nm)
    # The scope sentence must sit WITH the Bayes sentence it qualifies, not in
    # some later section a reader may not reach.
    expect_true(
      grepl("Bayes", report, fixed = TRUE) &&
        regexpr(pin, report, fixed = TRUE) > regexpr("Bayes", report, fixed = TRUE),
      info = nm
    )
  }
})

test_that("the Methods text does not claim unreferenced hypotheses a run did not use", {
  # .build_methods_text() takes has_unreferenced, and an existing test asserts
  # the word is absent when it is FALSE. The scope sentence must respect that:
  # naming unreferenced-lineage hypotheses in a run that evaluated none would be
  # a claim about THIS analysis that is not true of it.
  params <- list(n_sims = 0L, cumulative_threshold = 0.9, min_posterior = 0.05)
  off <- .build_methods_text("bayesian", params, "eDNA", NULL,
    has_unreferenced = FALSE, has_family_expansion = FALSE)
  on <- .build_methods_text("bayesian", params, "eDNA", NULL,
    has_unreferenced = TRUE, has_family_expansion = FALSE)

  # The scope caveat applies either way -- a posterior over referenced
  # candidates alone is still relative to that set.
  for (txt in list(off, on)) {
    expect_true(grepl("relative to the hypotheses evaluated", txt, fixed = TRUE))
  }
  expect_false(grepl("unreferenced", off))
  expect_true(grepl("unreferenced-lineage hypotheses", on, fixed = TRUE))
  expect_true(grepl("candidates with reference sequences for the marker", off, fixed = TRUE))
})

test_that("the posterior's scope is not described as calibrated anywhere in the report", {
  # The rule the wording follows: "calibrated" belongs to the per-marker
  # likelihood training and never to the posterior. This fails if a future edit
  # reintroduces "calibrated posterior" in any casing.
  report <- generate_report(.mock_bayesian_result(), .mock_consensus(), llm_fn = NULL)
  expect_false(grepl("calibrated posterior", report, ignore.case = TRUE))
  expect_false(grepl("posterior probabilities were calibrated", report, ignore.case = TRUE))
  expect_true(grepl("calibration refers only to the per-marker training", report, fixed = TRUE))
})

test_that("generate_report includes unreferenced stats when provided", {
  result <- .mock_posterior_result()
  consensus <- .mock_consensus()

  unref <- structure(
    c("Gobius paganellus"),
    class = "unreferenced_species_result",
    census = data.frame(
      genus = "Gobius",
      in_reference = 2L,
      unreferenced = 1L,
      stringsAsFactors = FALSE
    ),
    plausible = c("Gobius niger", "Gobius paganellus")
  )

  report <- generate_report(result, consensus,
    unreferenced_result = unref,
    llm_fn = NULL
  )

  expect_true(grepl("unreferenced", report))
  expect_true(grepl("barcode", report))
})

test_that("generate_report validates inputs", {
  # consensus must be a data frame
  expect_error(generate_report(data.frame(), "not_df"), "data frame")

  # Missing columns in consensus
  expect_error(
    generate_report(data.frame(x = 1), data.frame(y = 1), llm_fn = NULL),
    "missing column"
  )

  # Posterior consensus requires non-NULL result
  posterior_con <- data.frame(
    observation_id = "s1", consensus_taxon = "Sp A", consensus_rank = "species",
    is_resolved = TRUE, consensus_posterior = 0.9
  )
  expect_error(
    generate_report(NULL, posterior_con, llm_fn = NULL),
    "data frame"
  )
})

test_that(".build_methods_text describes kernel + curve priors when flagged (2026-09-01)", {
  set.seed(1) # simulation path: seeded here so other tests cannot shift its stream
  params <- list(
    n_sims = 1000L, cumulative_threshold = 0.9, min_posterior = 0.05,
    confirmation_quantile = 0.9, confirmation_discount = 0.25
  )
  text <- .build_methods_text("bayesian", params, "eDNA", NULL,
    has_unreferenced = FALSE,
    has_family_expansion = FALSE,
    kernel_priors = TRUE
  )
  expect_true(grepl("kernel", text))
  expect_true(grepl("Good-Turing", text))
  expect_true(grepl("Chao", text))
  # 2026-09-06: theta_present pricing switched mass/chao_missing -> mass/f1
  # (TaxaExpect's own B4 decision); the audit sentence still legitimately
  # mentions Chao (it remains the separate budget-audit figure), but the
  # PRICING sentence must name f1, not Chao, as the divisor.
  expect_true(grepl("divided by f1", text))
  expect_true(grepl("presence-distance curve", text))
  expect_true(grepl("transport branch", text))
  expect_false(grepl("habitat models", text)) # the GLMM-era paragraph must be gone
  # default (legacy tables) keeps the original paragraph byte-identical
  legacy <- .build_methods_text("bayesian", params, "eDNA", NULL,
    has_unreferenced = FALSE,
    has_family_expansion = FALSE
  )
  expect_true(grepl("habitat models", legacy))
})

test_that(".build_methods_text describes the actual score_transform used (2026-09-06)", {
  set.seed(1) # simulation path: seeded here so other tests cannot shift its stream
  # Found stale on a real report: the bayesian-workflow likelihood paragraph
  # unconditionally said "logit-transformed" regardless of what
  # train_likelihood_model(score_transform=) was actually set to. Now reads
  # params$score_transform (threaded through by the caller from
  # the trained model's own Score_Transform field).
  base_params <- list(n_sims = 1000L, cumulative_threshold = 0.9, min_posterior = 0.05)

  logit_text <- .build_methods_text(
    "bayesian", c(base_params, list(score_transform = "logit")), "eDNA", NULL,
    has_unreferenced = FALSE,
    has_family_expansion = FALSE
  )
  expect_true(grepl("logit-transformed", logit_text))
  expect_false(grepl("square-root-mismatch", logit_text))

  sqrt_text <- .build_methods_text(
    "bayesian", c(base_params, list(score_transform = "sqrt_mismatch")), "eDNA", NULL,
    has_unreferenced = FALSE,
    has_family_expansion = FALSE
  )
  expect_true(grepl("square-root-mismatch", sqrt_text))
  expect_false(grepl("logit-transformed", sqrt_text))

  # Absent score_transform (report_params predating this fix) falls back to
  # the historical "logit" assumption rather than erroring.
  no_transform_text <- .build_methods_text(
    "bayesian", base_params, "eDNA", NULL,
    has_unreferenced = FALSE,
    has_family_expansion = FALSE
  )
  expect_true(grepl("logit-transformed", no_transform_text))
})


# --- the Methods paragraph must match the prior the run actually used ---------

test_that(".detect_prior_kind reads the prior off the result table", {
  # kernel/curve architecture: identified by its own column
  expect_equal(.detect_prior_kind(data.frame(prior_branch = "resident", prior_mean = 0.3)), "kernel")
  # one prior value shared by competing hypotheses is a flat prior
  expect_equal(.detect_prior_kind(data.frame(prior_mean = c(0.01, 0.01, 0.01))), "flat")
  # varying priors are the occurrence/habitat model's signature
  expect_equal(.detect_prior_kind(data.frame(prior_mean = c(0.5, 0.3, 0.2))), "occurrence")
  # a constant is not evidence of flatness when there is nothing to compare
  expect_equal(.detect_prior_kind(data.frame(prior_mean = 0.3)), "unknown")
  expect_equal(.detect_prior_kind(data.frame(prior_mean = c(0.3, NA_real_))), "unknown")
  expect_equal(.detect_prior_kind(data.frame(prior_mean = c(NA_real_, NA_real_))), "unknown")
  # nothing to read at all
  expect_equal(.detect_prior_kind(data.frame(taxon_name = c("a", "b"))), "unknown")
})

test_that("generate_report does not claim TaxaExpect priors on a flat-prior run", {
  result <- .mock_posterior_result()
  result$prior_mean <- 0.01
  result$prior_alpha <- NULL
  result$prior_beta <- NULL
  report <- generate_report(result, .mock_consensus(), llm_fn = NULL)

  expect_true(grepl("flat prior was used", report))
  expect_true(grepl("follows the likelihoods alone", report))
  # the false Methods sentences a collaborator could paste into a manuscript
  expect_false(grepl("TaxaExpect", report))
  expect_false(grepl("occurrence records and habitat models", report))
  # the workflow preamble asserts a prior source of its own, and must agree
  expect_false(grepl("occurrence-based priors", report))
  expect_true(grepl("flat prior over the competing hypotheses", report))
})

test_that("generate_report keeps the TaxaExpect paragraph when the priors vary", {
  # the detector has to be able to fail: a real varying prior must still be
  # described as the occurrence/habitat model's
  result <- .mock_posterior_result()
  expect_equal(length(unique(result$prior_mean)), 3L)
  report <- generate_report(result, .mock_consensus(), llm_fn = NULL)

  expect_true(grepl("occurrence records and", report))
  expect_true(grepl("TaxaExpect", report))
  expect_true(grepl("occurrence-based priors", report))
  expect_false(grepl("flat prior was used", report))
})

test_that("generate_report states nothing about a prior it cannot read", {
  result <- .mock_posterior_result()
  result$prior_mean <- NULL
  report <- generate_report(result, .mock_consensus(), llm_fn = NULL)

  expect_true(grepl("not recorded in the posterior result", report))
  expect_false(grepl("TaxaExpect", report))
  expect_false(grepl("occurrence-based priors", report))
  expect_false(grepl("flat prior was used", report))
})

test_that(".build_methods_text leaves the kernel paragraph to the kernel branch", {
  params <- list(n_sims = 1000L)
  # prior_kind never overrides the kernel/curve text
  text <- .build_methods_text("bayesian", params, "eDNA", NULL,
    FALSE, FALSE, NULL,
    kernel_priors = TRUE, prior_kind = "flat"
  )
  expect_true(grepl("site-centered kernel estimation", text))
  expect_false(grepl("flat prior was used", text))
})

test_that("generate_report says the prior was fixed when no Beta was supplied", {
  # compute_posterior() samples the prior only where prior_alpha/prior_beta are
  # present; without them it holds the prior at prior_mean, so the Monte Carlo
  # sentence must not claim Beta draws.
  result <- .mock_posterior_result()
  result$prior_mean <- 0.01
  result$prior_alpha <- NULL
  result$prior_beta <- NULL
  report <- generate_report(result, .mock_consensus(), llm_fn = NULL)

  expect_true(grepl("prior was held fixed at its point value", report))
  expect_false(grepl("sampled from their Beta distributions", report))
})

test_that("generate_report keeps the Beta-draw sentence when alpha and beta are present", {
  result <- .mock_posterior_result()
  expect_true(all(c("prior_alpha", "prior_beta") %in% names(result)))
  report <- generate_report(result, .mock_consensus(), llm_fn = NULL)

  expect_true(grepl("sampled from their Beta distributions", report))
  expect_false(grepl("prior was held fixed", report))
})

test_that("the Methods text describes the consensus rule that actually ran", {
  set.seed(1) # simulation path: seeded so other tests cannot shift its stream
  # Found by an independent pre-tag reader. The consensus paragraph is
  # publication-ready Methods text, and it unconditionally described a lowest
  # common ancestor algorithm that excludes candidates below min_posterior.
  # Under the default consensus_method = "credible_node" no candidate is
  # dropped below min_posterior at all (posterior_consensus()'s own help says
  # so), so the paragraph described an analysis that had not been run. Nothing
  # asserted this paragraph, which is why it survived to a human reader.
  base_params <- list(n_sims = 1000L, cumulative_threshold = 0.9, min_posterior = 0.05)
  args <- list("bayesian", base_params, "eDNA", NULL,
               has_unreferenced = FALSE, has_family_expansion = FALSE)

  # The default rule: node summing, and no exclusion claim.
  node_text <- do.call(.build_methods_text, args)
  expect_match(node_text, "summing posterior probability under each candidate taxon")
  expect_match(node_text, "No candidate was excluded on its individual posterior")
  expect_false(grepl("lowest common ancestor", node_text, fixed = TRUE))
  # The threshold is still reported, because it is what the rule tests.
  expect_match(node_text, "0.9")

  # The opt-in rule keeps its own, correct description.
  lca_text <- do.call(.build_methods_text, c(args, list(consensus_method = "lca")))
  expect_match(lca_text, "lowest common ancestor \\(LCA\\) algorithm")
  expect_match(lca_text, "posterior probabilities below 0.05 were excluded")
  expect_false(grepl("No candidate was excluded", lca_text, fixed = TRUE))

  # The two must not be the same paragraph.
  expect_false(identical(node_text, lca_text))
})

test_that("generate_report reads the consensus rule from the result it was given", {
  set.seed(1) # simulation path: seeded so other tests cannot shift its stream
  # The paragraph is only right if the method reaches it from the actual
  # object. report_params does not carry consensus_method, so it is read from
  # the consensus_settings attribute posterior_consensus() attaches. Pinning
  # the helper alone would not catch a caller that stopped passing it.
  result <- .mock_bayesian_result()

  cons_lca <- .mock_consensus()
  attr(cons_lca, "consensus_settings") <- list(consensus_method = "lca")
  rep_lca <- generate_report(result, cons_lca, llm_fn = NULL)
  expect_match(rep_lca, "lowest common ancestor \\(LCA\\) algorithm")

  cons_node <- .mock_consensus()
  attr(cons_node, "consensus_settings") <- list(consensus_method = "credible_node")
  rep_node <- generate_report(result, cons_node, llm_fn = NULL)
  expect_match(rep_node, "summing posterior probability under each candidate taxon")
  expect_false(grepl("lowest common ancestor", rep_node, fixed = TRUE))

  # An object recording no settings falls back to the package default, which
  # is what an unlabelled run actually used.
  cons_bare <- .mock_consensus()
  attr(cons_bare, "consensus_settings") <- NULL
  rep_bare <- generate_report(result, cons_bare, llm_fn = NULL)
  expect_match(rep_bare, "summing posterior probability under each candidate taxon")
})

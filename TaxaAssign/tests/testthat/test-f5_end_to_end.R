# test-f5_end_to_end.R -- F5 through the REAL producer -> consumer path (coordinator 12-14: the suite passed while no
# test ran it). TaxaLikely::evaluate_likelihoods() carries is_restored from a match_df with restored rows; join_priors()
# and compute_posterior() keep it; posterior_consensus(bar_restored_species = TRUE) reads it. Nothing is hand-built
# between the steps. Offline: the lineage comes from taxonomy_lookup, the priors from a fixed table.
# Planted defect: is_restored lost on the way (all FALSE after compute_posterior()) must make the bar check FAIL.

.e2e_rs <- c("family", "genus", "species")

.e2e_params <- function() {
  nm <- c("score_logit", "gap_logit")
  sig <- matrix(c(2.0, 0.2, 0.2, 1.0), 2L, dimnames = list(nm, nm))
  h2s <- diag(c(1.0, 1.0)); dimnames(h2s) <- list(nm, nm)
  h3s <- diag(c(1.5, 1.0)); dimnames(h3s) <- list(nm, nm)
  structure(list(
    H1_Lookup = data.frame(lookup_key = "Hypsoblennius sordidus", rank = "species", mu_score = 3.9, mu_gap = 2.0,
                           sigma_score = 2.0, n_obs_species = 5L, stringsAsFactors = FALSE),
    H1_Global_Mu = c(score_logit = 3.5, gap_logit = 1.5), H1_Sigma = sig,
    H2 = list(delta = 3.0, sigma = h2s), H3 = list(delta = 5.0, sigma = h3s),
    Stats = list(n_species = 1L, n_singletons = 0L), Score_Transform = "logit"), class = "taxa_model_params")
}

# One read: a real hit (H. sordidus), a congener added by the restore step with the same score (H. hentz, restored),
# and a confamilial real hit (P. sanguinolentus). The prior favours the restored congener, so without the bar it is
# the species call.
.e2e_match <- function() data.frame(
  observation_id = "O1",
  taxon_name = c("Hypsoblennius sordidus", "Hypsoblennius hentz", "Parablennius sanguinolentus"),
  score = c(86.08, 86.08, 84.81), taxon_name_rank = "species", family = "Blenniidae",
  genus = c("Hypsoblennius", "Hypsoblennius", "Parablennius"),
  species = c("Hypsoblennius sordidus", "Hypsoblennius hentz", "Parablennius sanguinolentus"),
  is_restored = c(FALSE, TRUE, FALSE), stringsAsFactors = FALSE)

.e2e_priors <- function() {
  p <- data.frame(taxon_name = c("Hypsoblennius sordidus", "Hypsoblennius hentz", "Parablennius sanguinolentus", NA),
                  taxon_name_rank = "species", grid_id = "s1", main_habitat = "Rocky",
                  alpha = c(1, 95, 1, 1), beta = c(99, 5, 99, 999), undetected_type = c(NA, NA, NA, "global_floor"),
                  stringsAsFactors = FALSE)
  p$theta_mean <- p$alpha / (p$alpha + p$beta)
  p
}

.e2e_lookup <- function() data.frame(
  taxon_name = c("Hypsoblennius sordidus", "Hypsoblennius hentz", "Parablennius sanguinolentus", "Hypsoblennius",
                 "Parablennius", "Blenniidae"),
  genus = c("Hypsoblennius", "Hypsoblennius", "Parablennius", "Hypsoblennius", "Parablennius", NA),
  family = "Blenniidae", stringsAsFactors = FALSE)

.e2e_posterior <- function() {
  lik <- suppressWarnings(suppressMessages(TaxaLikely::evaluate_likelihoods(.e2e_match(), .e2e_params(),
    rank_system = .e2e_rs)))$likelihoods
  jp <- suppressWarnings(suppressMessages(join_priors(lik, .e2e_priors(), site = list(grid_id = "s1", main_habitat = "Rocky"),
    taxonomy_lookup = .e2e_lookup(), rank_system = .e2e_rs, backbone_id = 11L)))
  set.seed(20261214)
  post <- suppressWarnings(suppressMessages(compute_posterior(jp, n_sims = 2000)))
  list(lik = lik, jp = jp, post = post)
}

.e2e_call <- function(post, bar) suppressWarnings(suppressMessages(posterior_consensus(post, rank_system = .e2e_rs,
  consensus_method = "credible_node", cumulative_threshold = 0.9, bar_restored_species = bar)))

.e2e_barred_ok <- function(on) identical(on$consensus_rank, "genus") && identical(on$consensus_taxon, "Hypsoblennius") &&
  isTRUE(on$restored_call_barred)

test_that("E2E: is_restored flows from evaluate_likelihoods() through join_priors() and compute_posterior()", {
  skip_if_not_installed("TaxaLikely")
  x <- .e2e_posterior()
  for (d in list(x$lik, x$jp, x$post)) {
    expect_true("is_restored" %in% names(d))
    expect_true(is.logical(d$is_restored) && !anyNA(d$is_restored))
    expect_identical(sort(unique(d$taxon_name[d$is_restored])), "Hypsoblennius hentz")
  }
})

test_that("E2E: posterior_consensus(bar_restored_species = TRUE) bars the restored winner on real pipeline output", {
  skip_if_not_installed("TaxaLikely")
  post <- .e2e_posterior()$post
  off <- .e2e_call(post, FALSE)
  expect_identical(off$consensus_taxon, "Hypsoblennius hentz")   # precondition: without the bar the restored row wins
  expect_identical(off$consensus_rank, "species")
  on <- .e2e_call(post, TRUE)
  expect_identical(on$consensus_taxon, "Hypsoblennius")
  expect_identical(on$consensus_rank, "genus")
  expect_true(isTRUE(on$restored_call_barred))
  expect_true(.e2e_barred_ok(on))
  # planted defect: is_restored lost between producer and consumer (all FALSE) -> the restored species is called
  lost <- post; lost$is_restored <- FALSE
  expect_failure(expect_true(.e2e_barred_ok(.e2e_call(lost, TRUE))))
})

# Tests first (SPEC_REVIEW_R1R2_r2, rank 2, T2.6): assign_scores(unreferenced_evidence = "residual")
# through compute_posterior() and posterior_consensus().
#
# Fixture chosen so TODAY's behaviour FAILS: one image whose classifier was barely
# confident about anything (p = 0.08 and 0.002 over its full label set, so 91.8% of its
# probability lies on taxa it did not list), plus one unreferenced congener (genus Beta)
# of the weaker listed taxon. Flat priors.
#   - base / "median": H1 ratios 1 and 0.025; the H2 row gets the Beta median 0.025.
#     The posterior of "Alpha one" is 1/1.05 = 0.95, so the SPECIES call is "Alpha one".
#   - "residual": H1 = 0.08 and 0.002; H2 = 1 - 0.082 = 0.918. The Beta node holds
#     0.92 >= 0.9, so the call backs off from species.
# Only hand-built step: flat prior_mean (as in test-compute_posterior.R). Point
# estimates (n_sims = 0), so no randomness.
# NOTE: this file calls TaxaLikely::assign_scores, i.e. the INSTALLED TaxaLikely. It is
# red locally until TaxaLikely is installed from the branch (temp-lib install = Kevin's
# word), and is meant to run green in CI, where every package is installed from the branch.

.res_rs <- c("family", "genus", "species")

.res_hyp <- function() {
  data.frame(
    observation_id = "IMG_1",
    score_original = c(0.08, 0.002, NA),
    taxon_name = c("Alpha one", "Beta one", "Beta"),
    taxon_name_rank = c("species", "species", "genus"),
    family = "Fam",
    genus = c("Alpha", "Beta", "Beta"),
    species = c("Alpha one", "Beta one", NA),
    hypothesis_type = c("specific_candidate", "specific_candidate", "unreferenced_species"),
    stringsAsFactors = FALSE
  )
}

.res_call <- function(evidence) {
  lik <- if (identical(evidence, "base")) {
    TaxaLikely::assign_scores(.res_hyp(), score_type = "probability")
  } else {
    TaxaLikely::assign_scores(.res_hyp(), score_type = "probability",
                              unreferenced_evidence = evidence)
  }
  lik$prior_mean <- 1 / nrow(lik)   # flat prior
  post <- suppressWarnings(suppressMessages(compute_posterior(lik, n_sims = 0)))
  suppressWarnings(suppressMessages(
    posterior_consensus(post, rank_system = .res_rs, cumulative_threshold = 0.9)
  ))
}

test_that("T2.6 precondition: today's rule names the top listed species on a low-confidence image", {
  skip_if_not_installed("TaxaLikely")
  cons <- .res_call("base")
  expect_identical(cons$consensus_rank, "species")
  expect_identical(cons$consensus_taxon, "Alpha one")
})

test_that("T2.6 residual: the same image backs off from the species call", {
  skip_if_not_installed("TaxaLikely")
  cons <- .res_call("residual")
  expect_false(identical(cons$consensus_rank, "species"))
  expect_false(identical(cons$consensus_taxon, "Alpha one"))
})

test_that("T2.6 'median' end to end equals today's rule", {
  skip_if_not_installed("TaxaLikely")
  a <- .res_call("base")
  b <- .res_call("median")
  expect_identical(a$consensus_taxon, b$consensus_taxon)
  expect_identical(a$consensus_rank, b$consensus_rank)
})

# join_priors(registry =): when one observation holds a taxon under two names (a synonym and its accepted name), the two likelihood
# rows become ONE hypothesis. Which row survives must not depend on input order: a MEASURED row (is_restored FALSE) is kept over a
# RESTORED copy of the same taxon (TaxaLikely::restore_suppressed_candidates), because the restored row carries a copied score and
# would make posterior_consensus(bar_restored_species = TRUE) bar the call. Defect found on Mugu COL 16S (12-17): the restored synonym
# Mugil ashanteensis row survived over the measured M. cephalus row (tied prior_mean; the dedup kept the first in input order), so
# six M. cephalus calls at posterior 1.0 were reported at genus. Fixtures: helper-registry.R (Embiotoca caryi = Hypsurus caryi).
.jrr_site <- list(grid_id = "s1", main_habitat = "Rocky")
.jrr_lik <- function(names, restored, scores) {
  data.frame(observation_id = "E1", taxon_name = names, taxon_name_rank = "species", hypothesis_type = "specific_candidate",
             score_likelihood = scores, is_restored = restored, restored_measured = !restored,
             genus = sub(" .*$", "", names), family = "Embiotocidae", stringsAsFactors = FALSE)
}
.jrr_pri <- function() {
  data.frame(taxon_name = c("Hypsurus caryi", NA), taxon_name_rank = "species", grid_id = "s1", main_habitat = "Rocky",
             alpha = c(20, 0.5), beta = c(80, 99.5), undetected_type = c(NA, "tier3"), stringsAsFactors = FALSE)
}
.jrr <- function(lik, reg) suppressWarnings(suppressMessages(join_priors(
  .rg_stamp(lik, reg, "joined"), .rg_stamp(.jrr_pri(), reg, "priors"), site = .jrr_site,
  rank_system = c("family", "genus", "species"), backbone_id = 11L, registry = reg)))

test_that("a measured row is kept over a restored synonym copy of the same taxon, whatever the input order", {
  .rg_skip(); reg <- .rg_registry()
  id <- .rg_id(reg, "Hypsurus caryi")
  # restored synonym FIRST (the Mugu order), then the measured accepted-name row
  a <- .jrr(.jrr_lik(c("Embiotoca caryi", "Hypsurus caryi"), c(TRUE, FALSE), c(0.2, 0.9)), reg)
  ra <- a[a$taxon_id == id, ]
  expect_identical(nrow(ra), 1L)
  expect_false(ra$is_restored)
  expect_equal(ra$score_likelihood, 0.9)
  # the measured row first: the same result
  b <- .jrr(.jrr_lik(c("Hypsurus caryi", "Embiotoca caryi"), c(FALSE, TRUE), c(0.9, 0.2)), reg)
  rb <- b[b$taxon_id == id, ]
  expect_false(rb$is_restored); expect_equal(rb$score_likelihood, 0.9)
  # the measured row under the SYNONYM name and the restored copy under the accepted name: still the measured one
  c2 <- .jrr(.jrr_lik(c("Hypsurus caryi", "Embiotoca caryi"), c(TRUE, FALSE), c(0.2, 0.9)), reg)
  rc <- c2[c2$taxon_id == id, ]
  expect_false(rc$is_restored); expect_equal(rc$score_likelihood, 0.9)
})

test_that("when every row of the taxon is restored, the kept row stays restored (the bar still applies)", {
  .rg_skip(); reg <- .rg_registry()
  out <- .jrr(.jrr_lik(c("Embiotoca caryi", "Hypsurus caryi"), c(TRUE, TRUE), c(0.2, 0.9)), reg)
  r <- out[out$taxon_id == .rg_id(reg, "Hypsurus caryi"), ]
  expect_identical(nrow(r), 1L)
  expect_true(r$is_restored)
})

test_that("WITHOUT a registry the dedup is unchanged: two different names stay two rows, each with its own score and restored flag", {
  lik <- .jrr_lik(c("Embiotoca caryi", "Hypsurus caryi"), c(TRUE, FALSE), c(0.2, 0.9))
  pri <- .jrr_pri()
  out <- suppressWarnings(suppressMessages(join_priors(lik, pri, site = .jrr_site, rank_system = c("family", "genus", "species"),
                                                       backbone_id = 11L)))
  ec <- out[out$taxon_name %in% "Embiotoca caryi", ]; hc <- out[out$taxon_name %in% "Hypsurus caryi", ]
  expect_identical(c(nrow(ec), nrow(hc)), c(1L, 1L))
  expect_true(ec$is_restored); expect_equal(ec$score_likelihood, 0.2)
  expect_false(hc$is_restored); expect_equal(hc$score_likelihood, 0.9)
})

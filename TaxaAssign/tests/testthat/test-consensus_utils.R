# tests/testthat/test-consensus_utils.R
# .consensus_settings_of() (R/consensus_utils.R): reads back and validates the
# consensus_settings attribute posterior_consensus() attaches. Ported from the
# settings tests of the removed update_prior_from_consensus() (test-update_prior.R).
# .report_reference_snapshots() is tested in test-reference_snapshot.R.

.cu_posterior <- function() {
  data.frame(
    observation_id = rep(c("S1", "S2"), each = 2),
    taxon_name = c("Clupea harengus", "Clupea pallasii", "Clupea harengus", "Clupea pallasii"),
    taxon_name_rank = "species",
    hypothesis_type = "specific_candidate",
    family = "Clupeidae", genus = "Clupea",
    species = c("Clupea harengus", "Clupea pallasii", "Clupea harengus", "Clupea pallasii"),
    posterior_point_est = c(0.95, 0.05, 0.6, 0.4),
    posterior_mean = c(0.95, 0.05, 0.6, 0.4),
    stringsAsFactors = FALSE
  )
}

test_that("posterior_consensus() attaches its own settings and .consensus_settings_of() returns them", {
  cons <- suppressMessages(posterior_consensus(.cu_posterior(), cumulative_threshold = 0.8, min_posterior = 0.05))
  cs <- TaxaAssign:::.consensus_settings_of(cons)
  # bar_restored_species is recorded only when TRUE, name_groups only when given, so at the defaults both are absent
  expect_identical(
    sort(names(cs)),
    sort(setdiff(names(formals(posterior_consensus)), c("posterior_df", "bar_restored_species", "name_groups")))
  )
  expect_identical(cs$cumulative_threshold, 0.8)
  expect_identical(cs$consensus_method, "credible_node") # match.arg()'d, as the call used it
  # replaying the settings reproduces the calls
  again <- suppressMessages(do.call(posterior_consensus, c(list(.cu_posterior()), cs)))
  expect_identical(again$consensus_taxon, cons$consensus_taxon)
})

test_that(".consensus_settings_of() stops, with the fix, when the settings are missing or malformed", {
  cons <- suppressMessages(posterior_consensus(.cu_posterior(), cumulative_threshold = 0.8, min_posterior = 0.05))
  cs <- attr(cons, "consensus_settings")
  # row subsetting keeps the attribute; merge() drops it
  expect_identical(attr(cons[1, ], "consensus_settings"), cs)
  sub <- merge(cons, data.frame(observation_id = c("S1", "S2")))
  expect_null(attr(sub, "consensus_settings"))
  expect_error(TaxaAssign:::.consensus_settings_of(sub), "consensus_settings")
  expect_error(TaxaAssign:::.consensus_settings_of(sub), "Re-attach")
  # re-attaching restores it
  attr(sub, "consensus_settings") <- cs
  expect_identical(TaxaAssign:::.consensus_settings_of(sub), cs)
  # malformed
  attr(sub, "consensus_settings") <- list(not_an_arg = 1)
  expect_error(TaxaAssign:::.consensus_settings_of(sub), "not_an_arg")
  attr(sub, "consensus_settings") <- list(0.9)
  expect_error(TaxaAssign:::.consensus_settings_of(sub), "named list")
})

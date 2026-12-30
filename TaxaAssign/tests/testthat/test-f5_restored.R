# test-f5_restored.R -- F5: a restored candidate informs the back-off but is never the called species
# (spec v1.3, md5 7e5a0a74). The rule lives in posterior_consensus(), consensus_method = "credible_node",
# behind the one new argument `bar_restored_species = FALSE`. Restored rows are marked by the carried columns
# `is_restored` and `restored_measured` (never by hypothesis_type). Each test names the planted defect that must
# make it fail; where a defect cannot be planted inside the package, the test applies its own check to the output
# the defect would produce (the unmasked / un-exempted call) and expects that check to FAIL.

.f5_rs <- c("order", "family", "genus", "species")
.f5 <- function(df, ...) suppressWarnings(suppressMessages(posterior_consensus(df, rank_system = .f5_rs,
  consensus_method = "credible_node", ...)))

# T1 fixture: a restored species R at 0.95 (borrowed score), a real congener at 0.03, the genus ring at 0.02.
.f5_t1 <- function(measured = FALSE) data.frame(
  observation_id = "E1",
  taxon_name = c("Gena alpha", "Gena beta", "Gena"),
  taxon_name_rank = c("species", "species", "genus"),
  hypothesis_type = c("specific_candidate", "specific_candidate", "unreferenced_species"),
  order = "Ordo", family = "Famidae", genus = "Gena",
  posterior_point_est = c(0.95, 0.03, 0.02),
  is_restored = c(TRUE, FALSE, FALSE),
  restored_measured = c(measured, FALSE, FALSE),
  stringsAsFactors = FALSE)

.f5_check_t1 <- function(out) {
  expect_equal(out$consensus_taxon, "Gena")
  expect_equal(out$consensus_rank, "genus")
  expect_true(isTRUE(out$restored_call_barred))
}
# one logical per check, for the planted-defect expect_failure() (testthat 3e: exactly one failure, no success)
.f5_ok_t1 <- function(out) identical(out$consensus_taxon, "Gena") && identical(out$consensus_rank, "genus") && isTRUE(out$restored_call_barred)

test_that("T1: a restored winner with a borrowed score is barred and the call backs off to its genus", {
  df <- .f5_t1()
  off <- .f5(df)
  expect_equal(off$consensus_taxon, "Gena alpha")            # the defect: by default the restored row is the call
  expect_equal(off$consensus_rank, "species")
  expect_false("restored_call_barred" %in% names(off))       # the column exists only when F5 is on
  on <- .f5(df, bar_restored_species = TRUE)
  .f5_check_t1(on)
  # planted defect: F5 without the species-rank mask gives the unmasked call, which the check must reject
  expect_true(.f5_ok_t1(on))
  expect_failure(expect_true(.f5_ok_t1(transform(off, restored_call_barred = TRUE))))
})

# T2 fixture: restored R 0.60, real congener 0.10, genus ring 0.05, a confamilial other genus 0.25.
.f5_t2 <- function() data.frame(
  observation_id = "E1",
  taxon_name = c("Gena alpha", "Gena beta", "Gena", "Othera zeta"),
  taxon_name_rank = c("species", "species", "genus", "species"),
  hypothesis_type = c("specific_candidate", "specific_candidate", "unreferenced_species", "specific_candidate"),
  order = "Ordo", family = "Famidae", genus = c("Gena", "Gena", "Gena", "Othera"),
  posterior_point_est = c(0.60, 0.10, 0.05, 0.25),
  is_restored = c(TRUE, FALSE, FALSE, FALSE), restored_measured = FALSE, stringsAsFactors = FALSE)

.f5_check_t2 <- function(df, off, on) {
  tot <- sum(df$posterior_point_est)
  g <- sum(df$posterior_point_est[df$genus %in% "Gena"]) / tot
  expect_equal(off$consensus_taxon, "Gena"); expect_equal(on$consensus_taxon, "Gena")
  expect_equal(off$consensus_posterior, g, tolerance = 1e-12)
  expect_equal(on$consensus_posterior, g, tolerance = 1e-12)   # the restored row stays in the genus node and the denominator
}

test_that("T2: node sums and the denominator are unchanged with F5 on and off", {
  df <- .f5_t2()   # threshold 0.7: R (0.60) does not reach it, so both calls are the genus (0.75)
  off <- .f5(df, cumulative_threshold = 0.7)
  on <- .f5(df, cumulative_threshold = 0.7, bar_restored_species = TRUE)
  .f5_check_t2(df, off, on)
  expect_false(isTRUE(on$restored_call_barred))
  # planted defect: DROPPING the restored row instead of masking it moves the genus share (0.15 / 0.40)
  dropped <- .f5(df[!df$is_restored, ], cumulative_threshold = 0.7, bar_restored_species = TRUE)
  tot <- sum(df$posterior_point_est); g <- sum(df$posterior_point_est[df$genus %in% "Gena"]) / tot
  .ok_t2 <- function(o) identical(o$consensus_taxon, "Gena") && isTRUE(abs(o$consensus_posterior - g) < 1e-12)
  expect_true(.ok_t2(on))
  expect_failure(expect_true(.ok_t2(dropped)))
})

test_that("T3: a non-restored winner is unaffected", {
  df <- .f5_t1(); df$is_restored <- c(TRUE, FALSE, FALSE)       # Gena alpha (restored) is minor
  df$posterior_point_est <- c(0.03, 0.95, 0.02)                  # the real species Gena beta wins
  off <- .f5(df); on <- .f5(df, bar_restored_species = TRUE)
  expect_equal(on$consensus_taxon, "Gena beta"); expect_equal(on$consensus_rank, "species")
  expect_identical(on$consensus_taxon, off$consensus_taxon)
  expect_false(isTRUE(on$restored_call_barred))
})

# T3b (inverted by spec v1.4.2, U1b): a restored row is barred whether its score was measured or imputed.
test_that("T3b: a restored row scored by the query's own alignment (restored_measured) is barred too", {
  on <- .f5(.f5_t1(measured = TRUE), bar_restored_species = TRUE)
  .f5_check_t1(on)
  expect_true(.f5_ok_t1(on))
  # planted defect: the v1.3 exemption (bar is_restored & !restored_measured) leaves the measured winner called; it is
  # reproduced here by the same transform on the input (is_restored masked on measured rows)
  ex <- .f5_t1(measured = TRUE); ex$is_restored <- ex$is_restored & !ex$restored_measured
  expect_failure(expect_true(.f5_ok_t1(.f5(ex, bar_restored_species = TRUE))))
})

# T3c (spec v1.4.2): restored_measured is reporting only. A posterior_df without it runs and bars as T1; without
# is_restored it still aborts. (Replaces T7's former "missing restored_measured aborts".)
test_that("T3c: the measured flag is not needed; is_restored still is", {
  df <- .f5_t1(); df$restored_measured <- NULL
  on <- .f5(df, bar_restored_species = TRUE)
  .f5_check_t1(on)
  expect_error(.f5(df[, setdiff(names(df), "is_restored")], bar_restored_species = TRUE), "is_restored")
})

test_that("T4: no new threshold -- when no node reaches it under F5, the result is no_credible_node", {
  df <- data.frame(observation_id = "E1", taxon_name = c("Gena alpha", "Othera zeta"), taxon_name_rank = "species",
    hypothesis_type = "specific_candidate", order = c("Ordo", "Ordo2"), family = c("Famidae", "Famidae2"),
    genus = c("Gena", "Othera"), posterior_point_est = c(0.80, 0.20),
    is_restored = c(TRUE, FALSE), restored_measured = FALSE, stringsAsFactors = FALSE)
  on <- .f5(df, bar_restored_species = TRUE)
  expect_true(is.na(on$consensus_taxon))
  expect_equal(on$consensus_reason, "no_credible_node")
  expect_false(isTRUE(on$restored_call_barred))                  # unmasked and masked calls are both "no call"
})

# T5: golden. fixtures/f5_golden_v1.R was written from this package's code at a0069670 (before F5), with the inputs
# stored beside the outputs: three calls (credible_node plain, credible_node robust, lca).
test_that("T5: at the default and with FALSE passed explicitly, the output is identical to the stored 1.0.0 output", {
  g <- eval(parse(test_path("fixtures", "f5_golden_v1.R")))
  expect_identical(g$commit, "a0069670")
  inp <- g$input; gold <- g$output
  for (k in names(gold)) {
    a <- suppressWarnings(suppressMessages(do.call(posterior_consensus, c(list(inp[[k]]$df), inp[[k]]$args))))
    b <- suppressWarnings(suppressMessages(do.call(posterior_consensus, c(list(inp[[k]]$df), inp[[k]]$args, list(bar_restored_species = FALSE)))))
    # identical() except double values, which agree to 1e-12 (helper-portable_pins.R): the gold was written on
    # arm64 macOS and differs from x86_64 Linux in the last ulp (CI PR #107). The former byte md5 of saveRDS() is
    # dropped for the same reason; it held nothing the structural comparison does not.
    expect_same_output(a, gold[[k]], info = k); expect_same_output(b, gold[[k]], info = k)
    # planted defect: always recording the argument in consensus_settings
    a2 <- a; cs <- attr(a2, "consensus_settings"); cs$bar_restored_species <- FALSE; attr(a2, "consensus_settings") <- cs
    expect_failure(expect_same_output(a2, gold[[k]]))
  }
  expect_pin_comparison_not_blind(gold[[1L]])
})

# T6: the robust path inherits the mask (it reaches .credible_node()). The fixture makes the UNBARRED robust call the
# restored species (its likelihood 1, every other row 0.2, N = 500 records), so the bar is exercised on this path.
.f5_robust <- function(df, L = c(1, 0.2, 0.2, 0.2)) {
  df$score_likelihood <- L[seq_len(nrow(df))]
  df$prior_mean <- df$posterior_point_est; df$prior_alpha <- df$prior_mean * 500; df$prior_beta <- (1 - df$prior_mean) * 500
  df$prior_branch <- "kernel_estimated"; df$prior_site_records <- 500
  df
}
test_that("T6: the robust path bars a borrowed-score restored winner and leaves node sums unchanged", {
  df <- .f5_robust(.f5_t1())
  off <- .f5(df, robust_prior_s = 1); on <- .f5(df, robust_prior_s = 1, bar_restored_species = TRUE)
  expect_false(is.na(off$robust_lower_posterior)); expect_false(is.na(on$robust_lower_posterior))   # the robust bound ran
  expect_equal(off$consensus_taxon, "Gena alpha"); expect_equal(off$consensus_rank, "species")
  expect_equal(on$consensus_taxon, "Gena"); expect_equal(on$consensus_rank, "genus")
  expect_true(isTRUE(on$restored_call_barred))
  d2 <- .f5_robust(.f5_t2(), L = rep(1, 4))   # w = prior: restored 0.60 < 0.7, so the call is the genus with and without the bar
  off2 <- .f5(d2, robust_prior_s = 1, cumulative_threshold = 0.7); on2 <- .f5(d2, robust_prior_s = 1, cumulative_threshold = 0.7, bar_restored_species = TRUE)
  expect_identical(on2$consensus_taxon, off2$consensus_taxon)
  expect_identical(on2$robust_lower_posterior, off2$robust_lower_posterior)
})

test_that("T7: guards abort; an F5 consensus stays F5 when re-called from its settings", {
  df <- .f5_t1()
  expect_error(suppressMessages(posterior_consensus(df, rank_system = .f5_rs, consensus_method = "lca", bar_restored_species = TRUE)),
               "bar_restored_species")
  expect_error(.f5(df[, setdiff(names(df), "is_restored")], bar_restored_species = TRUE), "is_restored")
  dn <- df; dn$is_restored[2] <- NA
  expect_error(.f5(dn, bar_restored_species = TRUE), "is_restored")
  expect_error(suppressMessages(posterior_consensus(df, rank_system = c("order", "family", "species"),
    consensus_method = "credible_node", bar_restored_species = TRUE)), "genus")
  expect_error(.f5(df, bar_restored_species = NA), "bar_restored_species")
  expect_error(.f5(df, bar_restored_species = c(TRUE, TRUE)), "bar_restored_species")
  # replay: posterior_consensus re-called with .consensus_settings_of(consensus) (R/consensus_utils.R)
  on <- .f5(df, bar_restored_species = TRUE)
  st <- TaxaAssign:::.consensus_settings_of(on)
  expect_true(isTRUE(st$bar_restored_species))
  r2 <- suppressWarnings(suppressMessages(do.call(posterior_consensus, c(list(df), st))))
  expect_true("restored_call_barred" %in% names(r2))
  expect_true(isTRUE(r2$restored_call_barred))
  expect_equal(r2$consensus_taxon, "Gena")
  # at the default the setting is absent, and a replay runs without F5
  st0 <- TaxaAssign:::.consensus_settings_of(.f5(df))
  expect_false("bar_restored_species" %in% names(st0))
})

test_that("T8: a hidden placeholder (named unreferenced_species at species rank) is never barred", {
  df <- data.frame(observation_id = "E1",
    taxon_name = c("Gena gamma", "Gena alpha", "Gena"), taxon_name_rank = c("species", "species", "genus"),
    hypothesis_type = c("unreferenced_species", "specific_candidate", "unreferenced_species"),
    order = "Ordo", family = "Famidae", genus = "Gena", posterior_point_est = c(0.92, 0.05, 0.03),
    is_restored = c(FALSE, TRUE, FALSE), restored_measured = FALSE, stringsAsFactors = FALSE)
  off <- .f5(df); on <- .f5(df, bar_restored_species = TRUE)
  expect_identical(on$consensus_taxon, off$consensus_taxon)
  expect_equal(on$consensus_taxon, "Gena gamma")
  expect_false(isTRUE(on$restored_call_barred))
})

# T9: the species reference must not narrow a barred call back onto the barred taxon. With species_reference,
# .downrank_consensus() narrows an unresolved genus call to the genus's only reference species when that species is in
# the observation's plausible set. The plausible set is cut where the cumulative posterior reaches the threshold, so after
# a bar it holds the restored winner alone: the narrowing can then only land on the barred species (reverted) or be
# blocked. Two checks show the revert is what holds the genus: (1) with the reference holding the barred species, no
# downranking step is blocked (the gate passed, so the narrowing ran and was reverted); (2) the control, the same genus
# call reached WITHOUT a bar (nothing restored, both species plausible), is narrowed onto that species.
.f5_t9 <- function() data.frame(
  observation_id = "E1",
  taxon_name = c("Gena alpha", "Gena beta", "Gena"), taxon_name_rank = c("species", "species", "genus"),
  hypothesis_type = c("specific_candidate", "specific_candidate", "unreferenced_species"),
  order = "Ordo", family = "Famidae", genus = "Gena", posterior_point_est = c(0.91, 0.06, 0.03),
  is_restored = c(TRUE, FALSE, FALSE), restored_measured = FALSE, stringsAsFactors = FALSE)
.f5_ref <- function(sp) data.frame(taxon_name = sp, genus = "Gena", family = "Famidae", order = "Ordo", stringsAsFactors = FALSE)

test_that("T9: the species reference never narrows a barred call back onto the barred restored species", {
  df <- .f5_t9()
  off <- .f5(df, species_reference = .f5_ref("Gena alpha"))
  expect_equal(off$consensus_taxon, "Gena alpha")                       # unbarred: the restored row is the call
  expect_no_message(on <- suppressWarnings(posterior_consensus(df, rank_system = .f5_rs, consensus_method = "credible_node",
    species_reference = .f5_ref("Gena alpha"), bar_restored_species = TRUE)), message = "blocked")
  expect_equal(on$consensus_taxon, "Gena"); expect_equal(on$consensus_rank, "genus")
  expect_false(isTRUE(on$downranked))
  expect_true(isTRUE(on$restored_call_barred))
  # control: the same genus call without a bar (nothing restored, alpha 0.85 and beta 0.12 both plausible) IS narrowed
  dc <- df; dc$is_restored <- FALSE; dc$posterior_point_est <- c(0.85, 0.12, 0.03)
  ctl <- .f5(dc, species_reference = .f5_ref("Gena alpha"))
  expect_equal(ctl$consensus_taxon, "Gena alpha"); expect_true(isTRUE(ctl$downranked))
  # after a bar the plausible set is the restored winner alone, so a reference naming only the real congener is blocked
  blk <- .f5(df, species_reference = .f5_ref("Gena beta"), bar_restored_species = TRUE)
  expect_equal(blk$consensus_taxon, "Gena"); expect_false(isTRUE(blk$downranked)); expect_true(isTRUE(blk$restored_call_barred))
  # T9 extended (spec v1.4.2, formerly T3d): the same with the restored winner MEASURED: the guard still holds the genus
  dm <- df; dm$restored_measured <- dm$is_restored
  expect_no_message(onm <- suppressWarnings(posterior_consensus(dm, rank_system = .f5_rs, consensus_method = "credible_node",
    species_reference = .f5_ref("Gena alpha"), bar_restored_species = TRUE)), message = "blocked")
  expect_equal(onm$consensus_taxon, "Gena"); expect_false(isTRUE(onm$downranked)); expect_true(isTRUE(onm$restored_call_barred))
  # planted defect: the v1.3 .brw (measured rows exempt), reproduced by masking is_restored on measured rows, names the species
  ex <- dm; ex$is_restored <- ex$is_restored & !ex$restored_measured
  exo <- .f5(ex, species_reference = .f5_ref("Gena alpha"), bar_restored_species = TRUE)
  expect_failure(expect_equal(exo$consensus_taxon, "Gena"))
})

# T11 (spec v1.4.2): the built Rd says what the code does. Read from the package source's man/ (test_local); skipped when
# the source tree is not there (an installed check), never passed vacuously.
.f5_rd <- function(name) { p <- test_path("..", "..", "man", paste0(name, ".Rd")); if (!file.exists(p)) skip("source man/ not available")
  gsub("\\s+", " ", paste(readLines(p, warn = FALSE), collapse = " ")) }
test_that("T11: posterior_consensus.Rd says TRUE bars measured and imputed restored rows alike", {
  rd <- .f5_rd("posterior_consensus")
  expect_true(grepl("whether its score was measured from the query's own alignment or imputed", rd, fixed = TRUE))
  expect_false(grepl("is not barred", rd, fixed = TRUE))
  # planted defect: the v1.3 sentence left in the Rd must fail the check
  old <- paste(rd, "A restored row scored by the query's own alignment (restored_measured = TRUE, a dropped-hit replacement) is not barred.")
  expect_failure(expect_false(grepl("is not barred", old, fixed = TRUE)))
})

# posterior_reliability(): how often calls in each posterior band were right,
# against the band's mean posterior. Synthetic fixtures only; each value below
# is computed by hand from the fixture.

.pr_calls <- function() {
  data.frame(
    observation_id = paste0("o", 1:8),
    consensus_posterior = c(0.50, 0.80, 0.95, 0.97, 0.995, 0.999, 1.000, NA),
    correct = c(0, 1, 1, 0, 1, 1, 1, 1),
    taxon = c("A", "A", "B", "B", "C", "C", "D", "E"),
    stringsAsFactors = FALSE
  )
}

test_that("per band: n, mean posterior, observed share correct and the gap", {
  r <- posterior_reliability(.pr_calls(), correct_col = "correct", n_boot = 0L)
  expect_identical(r$band, c("<0.9", "0.9-0.99", "0.99-0.999", ">=0.999", "all"))
  expect_identical(r$n, c(2L, 2L, 1L, 2L, 8L))
  expect_equal(r$mean_posterior, c(0.65, 0.96, 0.995, 0.9995, mean(c(0.5, 0.8, 0.95, 0.97, 0.995, 0.999, 1))))
  expect_equal(r$observed_correct, c(0.5, 0.5, 1, 1, 6 / 8))
  expect_equal(r$overconfidence, r$mean_posterior - r$observed_correct)
  # The call with no posterior is in "all" only, and counted there.
  expect_identical(r$n_no_posterior, c(0L, 0L, 0L, 0L, 1L))
  expect_true(all(is.na(r$correct_lo)) && all(is.na(r$correct_hi)))
})

test_that("an empty band is a row with n = 0, not a missing row", {
  x <- .pr_calls()[.pr_calls()$consensus_posterior %in% c(0.5, 1), ]
  r <- posterior_reliability(x, correct_col = "correct", n_boot = 0L)
  expect_identical(r$n, c(1L, 0L, 0L, 1L, 2L))
  expect_true(is.na(r$mean_posterior[2]) && is.na(r$observed_correct[2]))
})

test_that("bootstrap intervals: reproducible, cluster-aware, and the caller's RNG is untouched", {
  set.seed(1)
  before <- stats::runif(1)
  set.seed(1)
  r1 <- posterior_reliability(.pr_calls(), correct_col = "correct", n_boot = 200L)
  after <- stats::runif(1)
  expect_identical(after, before)
  r2 <- posterior_reliability(.pr_calls(), correct_col = "correct", n_boot = 200L)
  expect_identical(r1, r2)
  ok <- !is.na(r1$correct_lo)
  expect_true(all(r1$correct_lo[ok] <= r1$observed_correct[ok] + 1e-12))
  expect_true(all(r1$correct_hi[ok] >= r1$observed_correct[ok] - 1e-12))
  # A band where every call was right has a degenerate interval at 1.
  expect_identical(c(r1$correct_lo[4], r1$correct_hi[4]), c(1, 1))
  rc <- posterior_reliability(.pr_calls(), correct_col = "correct", cluster_col = "taxon", n_boot = 200L)
  expect_identical(rc$n_clusters, c(1L, 1L, 1L, 2L, 5L))
  expect_identical(r1$n_clusters, r1$n)
})

test_that("custom breaks, a weighted (fractional) correctness and a logical one", {
  x <- .pr_calls()
  x$correct <- c(0, 0.5, 1, 0.25, 1, 1, 1, 1)
  r <- posterior_reliability(x, correct_col = "correct", breaks = 0.9, n_boot = 0L)
  expect_identical(r$band, c("<0.9", ">=0.9", "all"))
  expect_equal(r$observed_correct[1:2], c(0.25, (1 + 0.25 + 1 + 1 + 1) / 5))
  x$ok <- c(FALSE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE)
  rl <- posterior_reliability(x, correct_col = "ok", n_boot = 0L)
  expect_equal(rl$observed_correct[5], 6 / 8)
})

test_that("rows with NA correctness are left out and counted", {
  x <- .pr_calls()
  x$correct[2] <- NA
  r <- posterior_reliability(x, correct_col = "correct", n_boot = 0L)
  expect_identical(r$n[5], 7L)
  expect_identical(attr(r, "n_no_correct"), 1L)
})

test_that("guards (planted failures and the empty cases)", {
  x <- .pr_calls()
  expect_error(posterior_reliability(x), "correct_col")
  expect_error(posterior_reliability(x, correct_col = "nope"), "nope")
  expect_error(posterior_reliability(x, correct_col = "correct", posterior_col = "nope"), "nope")
  y <- x; y$correct[1] <- 2
  expect_error(posterior_reliability(y, correct_col = "correct"), "\\[0, 1\\]")
  y <- x; y$consensus_posterior[1] <- 1.2
  expect_error(posterior_reliability(y, correct_col = "correct"), "\\[0, 1\\]")
  y <- x; y$correct <- as.character(y$correct)
  expect_error(posterior_reliability(y, correct_col = "correct"), "numeric or logical")
  expect_error(posterior_reliability(x, correct_col = "correct", breaks = c(0.99, 0.9)), "increasing")
  expect_error(posterior_reliability(x, correct_col = "correct", breaks = c(0, 0.9)), "strictly between 0 and 1")
  expect_error(posterior_reliability(x, correct_col = "correct", breaks = numeric(0)), "breaks")
  expect_error(posterior_reliability(x, correct_col = "correct", n_boot = -1), "n_boot")
  expect_error(posterior_reliability(x, correct_col = "correct", conf = 1), "conf")
  y <- x; y$taxon[1] <- NA
  expect_error(posterior_reliability(y, correct_col = "correct", cluster_col = "taxon", n_boot = 10L), "cluster")
  expect_error(posterior_reliability(x[0, ], correct_col = "correct"), "no rows")
  y <- x; y$correct <- NA_real_
  expect_error(posterior_reliability(y, correct_col = "correct"), "no call")
  expect_error(posterior_reliability(as.list(x), correct_col = "correct"), "data frame")
})

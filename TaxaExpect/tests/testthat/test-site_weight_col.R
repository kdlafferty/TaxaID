# Tests for site_weight_col in estimate_kernel_priors() and
# calibrate_kernel_bandwidth() (spec_2b_tier2_production v6b, section A, T1-T5b).
# Written BEFORE the code: on the unchanged package every test here that passes
# site_weight_col fails ("unused argument").

# 39 records near the site (within ~30 km: inside the support radius at
# lambda 20) plus 5 far A records (~170-220 km) so the pool reaches past
# 6 lambda and no fetch-boundary warning fires. Near counts: A 20, B 8, C 3,
# D 1, E 2, F 1, G 2, so f1 = 2 (D, F) and f2 = 2 (E, G).
.sw_occ <- function() {
  set.seed(20261203)
  tx <- c(rep("A", 20), rep("B", 8), rep("C", 3), "D", "E", "E", "F", "G", "G")
  n <- length(tx)
  near <- data.frame(
    taxon_name = tx,
    decimalLatitude = 34 + stats::runif(n, -0.2, 0.2),
    decimalLongitude = -120 + stats::runif(n, -0.2, 0.2),
    stringsAsFactors = FALSE
  )
  far <- data.frame(
    taxon_name = "A", decimalLatitude = c(35.5, 35.6, 35.7, 35.8, 36.0),
    decimalLongitude = -120, stringsAsFactors = FALSE
  )
  occ <- rbind(near, far)
  occ$main_habitat <- "Marine"
  # per-TAXON site weights, as habitat_site_weights() returns them
  occ$sw <- unname(c(A = 1, B = 0.5, C = 0.2, D = 0.05, E = 0.3, F = 0.7, G = 0.1)[occ$taxon_name])
  occ
}
.fit <- function(occ, ...) estimate_kernel_priors(occ, 34, -120, "Marine", lambda_km = 20, m = 1, ...)

test_that("T1: site_weight_col = NULL is identical() to omitting it (estimate_kernel_priors)", {
  occ <- .sw_occ()
  expect_identical(.fit(occ, site_weight_col = NULL), .fit(occ))
})

test_that("T2: all weights 1 is identical() to NULL, apart from the recorded column name", {
  occ <- .sw_occ()
  occ$one <- 1
  a <- .fit(occ, site_weight_col = "one")
  b <- .fit(occ)
  expect_identical(a$params$site_weight_col, "one")
  expect_null(b$params$site_weight_col)
  a$params$site_weight_col <- NULL
  expect_identical(a, b)
})

test_that("T3: fractional weights leave f1, f2 and the singletons unchanged (n_whole rule); theta moves", {
  occ <- .sw_occ()
  u <- .fit(occ)
  w <- .fit(occ, site_weight_col = "sw")
  # the fixture is what it claims to be
  expect_identical(c(u$f1, u$f2), c(2L, 2L))
  expect_identical(w$f1, u$f1)
  expect_identical(w$f2, u$f2)
  expect_identical(sort(w$singletons$taxon_name), sort(u$singletons$taxon_name))
  expect_identical(w$params$n_records_whole, u$params$n_records_whole)
  # the weight did act: thetas and the weighted record total move
  expect_false(isTRUE(all.equal(w$priors$theta_mean, u$priors$theta_mean)))
  expect_lt(w$params$n_records_stratum, u$params$n_records_stratum)
  expect_equal(w$params$n_records_stratum, sum(occ$sw))
})

test_that("T4: one taxon at weight 0.05 gets exactly 0.05 times its partner's theta", {
  # A and B share every location, so their kernel weights are equal record by
  # record; A at weight 0.05 makes c_raw, p_reg and alpha exactly 0.05 x B's.
  lat <- 34 + seq(0, 1.5, length.out = 10)
  occ <- data.frame(
    taxon_name = rep(c("A", "B"), each = 10),
    decimalLatitude = c(lat, lat), decimalLongitude = -120,
    main_habitat = "Marine", stringsAsFactors = FALSE
  )
  occ$sw <- ifelse(occ$taxon_name == "A", 0.05, 1)
  kp <- estimate_kernel_priors(occ, 34, -120, "Marine", lambda_km = 20, m = 1, site_weight_col = "sw")
  th <- kp$priors$theta_mean[match(c("A", "B"), kp$priors$taxon_name)]
  expect_equal(th[1] / th[2], 0.05, tolerance = 1e-12)
  al <- kp$priors$alpha[match(c("A", "B"), kp$priors$taxon_name)]
  expect_equal(al[1] / al[2], 0.05, tolerance = 1e-12)
})

test_that("site_weight_col is validated like count_col", {
  occ <- .sw_occ()
  # a valid column is accepted (so the checks below cannot pass on an "unused argument" error)
  expect_s3_class(.fit(occ, site_weight_col = "sw"), "taxaexpect_kernel_priors")
  expect_error(.fit(occ, site_weight_col = "nope"), "site_weight_col")
  expect_error(.fit(occ, site_weight_col = c("sw", "sw")), "site_weight_col")
  bad <- occ; bad$sw[3] <- NA
  expect_error(.fit(bad, site_weight_col = "sw"), "site_weight_col")
  bad <- occ; bad$sw[3] <- 1.2
  expect_error(.fit(bad, site_weight_col = "sw"), "site_weight_col")
  bad <- occ; bad$sw[3] <- -0.1
  expect_error(.fit(bad, site_weight_col = "sw"), "site_weight_col")
  bad <- occ; bad$sw <- as.character(bad$sw)
  expect_error(.fit(bad, site_weight_col = "sw"), "site_weight_col")
})

test_that("kernel_budget_sensitivity() reproduces a site-weighted fit", {
  occ <- .sw_occ()
  w <- .fit(occ, site_weight_col = "sw")
  s <- kernel_budget_sensitivity(w, occ, support_weight_grid = exp(-3))
  expect_true(s$reproduces_fit)
})

test_that("plot_theta_surface() refuses a site-weighted fit rather than drawing the unweighted field", {
  occ <- .sw_occ()
  w <- .fit(occ, site_weight_col = "sw")
  expect_error(plot_theta_surface(w, occ, taxon = "A"), "site_weight_col")
})

# ---- calibrate_kernel_bandwidth --------------------------------------------
.cal_occ <- function() {
  set.seed(7)
  nsp <- 12
  sp <- paste0("sp", seq_len(nsp))
  cl <- seq(34.15, 35.85, length.out = nsp)
  co <- seq(-121.35, -119.65, length.out = nsp)
  i <- sample(nsp, 3000, TRUE)
  d <- data.frame(
    taxon_name = sp[i],
    decimalLatitude = pmin(pmax(stats::rnorm(3000, cl[i], 0.1), 34), 36),
    decimalLongitude = pmin(pmax(stats::rnorm(3000, co[i], 0.1), -121.5), -119.5),
    main_habitat = "Marine", stringsAsFactors = FALSE
  )
  d$sw <- unname(stats::setNames(rep(c(1, 0.05, 0.5, 0.2), 3), sp)[d$taxon_name])
  d$one <- 1
  d
}
.cal <- function(d, ...) {
  suppressWarnings(suppressMessages(calibrate_kernel_bandwidth(d, "Marine", lambda_grid = c(5, 10, 25, 50),
                                                               m_grid = c(0, 1), block_size_deg = 0.5,
                                                               min_block_records = 20L, ...)))
}

test_that("T1: site_weight_col = NULL is identical() to omitting it (calibrate_kernel_bandwidth)", {
  d <- .cal_occ()
  expect_identical(.cal(d, site_weight_col = NULL), .cal(d))
})

test_that("T5: LOBO with all weights 1 is identical() to LOBO without", {
  d <- .cal_occ()
  expect_identical(.cal(d, site_weight_col = "one"), .cal(d))
})

test_that("T5b: the site weight enters the PREDICTOR only; the held-out target is unweighted", {
  d <- .cal_occ()
  u <- .cal(d)
  w <- .cal(d, site_weight_col = "sw")
  # The two reference rows predict from today's (unweighted) composition and
  # score the held-out target: they are identical() only if the target counts
  # are untouched by the site weight.
  expect_identical(u$results[c("regional", "nearest_block"), ], w$results[c("regional", "nearest_block"), ])
  # the kernel rows (the predictor) do move
  k <- seq_len(nrow(u$results) - 2L)
  expect_false(isTRUE(all.equal(u$results$weighted_logloss[k], w$results$weighted_logloss[k])))
  expect_identical(w$n_blocks, u$n_blocks)
})

test_that("T5b (hand check): one block's weighted-predictor log loss against an unweighted target", {
  # 3 blocks of 20 records (A 10, B 10 each), m = 0. Each held-out block's
  # target is today's counts (A 10, B 10); the predictor is the other blocks'
  # kernel composition with B's records at weight 0.25.
  mk <- function(lat, a, b) data.frame(taxon_name = c(rep("A", a), rep("B", b)),
                                      decimalLatitude = lat, decimalLongitude = -120.25,
                                      main_habitat = "Marine", stringsAsFactors = FALSE)
  d <- rbind(mk(34.25, 10, 10), mk(34.75, 10, 10), mk(35.25, 10, 10))
  d$sw <- ifelse(d$taxon_name == "B", 0.25, 1)
  # (a one-value grid is its own largest value: that warning is expected and not under test)
  r <- suppressWarnings(calibrate_kernel_bandwidth(d, "Marine", lambda_grid = 1e9, m_grid = 0, block_size_deg = 0.5,
                                                   min_block_records = 20L, smoothing = 0, site_weight_col = "sw"))
  # near-flat kernel (lambda 1e9 km; kernel weights differ by ~1e-7): predictor q = (A 20, B 20 x 0.25) / 25 in every block
  q <- c(A = 20, B = 5) / 25
  expect_equal(r$results$weighted_logloss[1], -(10 * log(q[["A"]]) + 10 * log(q[["B"]])) / 20, tolerance = 1e-6)
  # and the regional reference row is today's: q = 1/2 each
  expect_equal(r$results["regional", "weighted_logloss"], log(2), tolerance = 1e-12)
})

test_that("calibrate_kernel_bandwidth() validates site_weight_col", {
  d <- .cal_occ()
  expect_true(is.list(.cal(d, site_weight_col = "sw"))) # accepted, as above
  expect_error(.cal(d, site_weight_col = "nope"), "site_weight_col")
  bad <- d; bad$sw[1] <- NA
  expect_error(.cal(bad, site_weight_col = "sw"), "site_weight_col")
  bad <- d; bad$sw[1] <- 2
  expect_error(.cal(bad, site_weight_col = "sw"), "site_weight_col")
})

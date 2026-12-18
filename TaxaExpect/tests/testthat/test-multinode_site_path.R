# A habitat-tree site with SEVERAL nodes through the whole TaxaExpect path (12-18 audit; the Mugu tree run stopped in
# generate_undetected_diversity() with "Size 16 vs Size 4": kp$params$site_habitat is the node VECTOR there, not the site key).
# Every row the path writes must carry the CANONICAL site key habitat_site_key(nodes) in main_habitat, because
# TaxaAssign::join_priors() matches main_habitat by string equality (the drivers pass site$main_habitat = that key).
# Refits from a fit's own params (kernel_budget_sensitivity, plot_theta_surface) must use the fit's tree and weights.
.mn_tree <- function() TaxaHabitat::default_habitat_tree
.mn_nodes <- c("marine.shallow", "estuarine")
.mn_key <- "estuarine+marine.shallow"
.mn_occ <- function() {
  tx <- c(rep("A", 5), rep("B", 4), rep("F", 3), "C", "D", "E")              # C, D, E: three singletons
  hb <- c(rep("marine.shallow.hard", 5), rep("estuarine.shallow.soft", 4), rep("marine.shallow", 3),
          "marine.shallow", "estuarine", "marine.shallow.soft")
  data.frame(taxon_name = tx, decimalLatitude = 34 + seq_along(tx) * 1e-3, decimalLongitude = -120 + seq_along(tx) * 1e-3,
             main_habitat = hb, stringsAsFactors = FALSE)
}
.mn_fit <- function(...) suppressWarnings(suppressMessages(
  estimate_kernel_priors(.mn_occ(), 34, -120, .mn_nodes, lambda_km = 50, m = 0, site_id = "Site_mn", habitat_tree = .mn_tree(), ...)))

test_that("generate_undetected_diversity() on a 2-node tree fit: one mirror per singleton, every row at the site key", {
  kp <- .mn_fit()
  expect_identical(unique(kp$priors$main_habitat), .mn_key)
  expect_identical(nrow(kp$singletons), 3L)
  u <- generate_undetected_diversity(kp)
  m <- u[u$undetected_type %in% "singleton_mirror", , drop = FALSE]
  expect_identical(nrow(m), 3L)                                              # one per singleton (no recycling over the nodes)
  expect_true(all(u$main_habitat[!is.na(u$main_habitat)] == .mn_key))
})

test_that("the join invariant: kernel rows + undetected + curve-priced evidence all carry the site key (or NA)", {
  kp <- .mn_fit()
  pri <- dplyr::bind_rows(kp$priors, generate_undetected_diversity(kp))
  ev <- generate_presence_curve_evidence(c("X1", "X2"), w_scale = 0.05, d_half = 150, d_cap = 1000)
  out <- suppressMessages(apply_undetected_evidence(pri, kp, ev, grid_id = "Site_mn", main_habitat = .mn_key, pricing = "curve",
                                                    habitat_tree = .mn_tree()))
  all_rows <- dplyr::bind_rows(pri, out)
  mh <- all_rows$main_habitat[!is.na(all_rows$main_habitat)]
  expect_true(length(mh) > 0L && all(mh == .mn_key))
})

test_that("kernel_budget_sensitivity() refits a 2-node tree fit with its own tree (and weights, and mix) and reproduces it", {
  hw <- data.frame(taxon_name = c("A", "B", "C", "D", "E", "F"), marine.shallow = c(1, 0, 1, 0, 1, 1),
                   estuarine = c(0, 1, 0, 1, 0, 0), check.names = FALSE, stringsAsFactors = FALSE)
  kp <- .mn_fit(habitat_weights = hw)
  s <- suppressWarnings(suppressMessages(kernel_budget_sensitivity(kp, .mn_occ(), support_weight_grid = c(1, 0.5))))
  expect_true(isTRUE(s$reproduces_fit))
  mix <- data.frame(node_id = .mn_nodes, share = c(0.6, 0.4), stringsAsFactors = FALSE)
  kp2 <- .mn_fit(habitat_weights = hw, site_mix = mix)
  s2 <- suppressWarnings(suppressMessages(kernel_budget_sensitivity(kp2, .mn_occ(), support_weight_grid = c(1, 0.5))))
  expect_true(isTRUE(s2$reproduces_fit))
  expect_match(paste(utils::capture.output(print(s)), collapse = " "), .mn_key, fixed = TRUE)
})

test_that("a FLAT fit with habitat_levels + habitat_weights: kernel_budget_sensitivity() refits with them and reproduces the fit", {
  occ <- data.frame(taxon_name = c("A", "A", "B", "C", "D"), decimalLatitude = 34 + 1:5 * 1e-3, decimalLongitude = -120 + 1:5 * 1e-3,
                    main_habitat = c("Marine", "Marine", "Marine", "Uncertain", "Marine"), stringsAsFactors = FALSE)
  hw <- data.frame(taxon_name = c("A", "B", "C", "D"), Marine = c(1, 1, 0.5, 1), Freshwater = c(0, 0, 0.5, 0), stringsAsFactors = FALSE)
  kp <- suppressWarnings(suppressMessages(estimate_kernel_priors(occ, 34, -120, "Marine", lambda_km = 50, m = 0, site_id = "S",
                                                                 habitat_levels = c("Marine", "Freshwater"), habitat_weights = hw)))
  s <- suppressWarnings(suppressMessages(kernel_budget_sensitivity(kp, occ, support_weight_grid = c(1, 0.5))))
  expect_true(isTRUE(s$reproduces_fit))
})

test_that("plot_theta_surface() on a 2-node tree fit uses the fit's tree stratum (all 15 records weigh in)", {
  testthat::skip_if_not_installed("ggplot2")
  kp <- .mn_fit()
  s <- suppressWarnings(suppressMessages(plot_theta_surface(kp, .mn_occ(), taxon = "A", n_grid = 8L)))
  # every one of the 15 records lies at or under marine.shallow / estuarine and within ~2 km of each other (lambda 50 km), so the
  # total kernel weight at the best lattice cell is ~15; a flat, element-wise match of the node vector keeps only a few records
  # (r1 of this test only checked "no error" and passed on 81178eaf: a test that could not fail)
  expect_gt(max(s$surface$W, na.rm = TRUE), 12)
})

test_that("print() names a multi-node fit by its site key", {
  kp <- .mn_fit()
  expect_match(paste(utils::capture.output(print(kp)), collapse = " "), .mn_key, fixed = TRUE)
})

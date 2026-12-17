# Step 8b (SPEC_habitat_tree_v1.1 §4.2 ii): the estimators with a habitat tree. New args LAST: `site_mix = NULL, habitat_tree = NULL`
# on estimate_kernel_priors(), calibrate_kernel_bandwidth() and estimate_kernel_priors_from_counts(); `habitat_tree = NULL` on
# generate_uncertain_habitat_evidence() (it weights nothing, so no mix) and apply_undetected_evidence() (its singleton-row filter
# matches by ancestry; a composite key "a+b" matches rows under any of its nodes). With a tree, site_habitat may be several nodes; the stratum is
# by ancestry (.habitat_record_weights, step 8a) and the priors' main_habitat is the CANONICAL site key habitat_site_key(site_habitat):
# one node -> its id; several -> the top-most nodes, sorted, joined by "+" (TaxaAssign::join_priors matches main_habitat by string
# equality, so drivers build the sample side's label with the same exported function). Without a tree every function is unchanged.
.occ8b <- function(habitat) data.frame(
  taxon_name = c("A", "A", "A", "B", "B", "C", "D", "E")[seq_along(habitat)],
  decimalLatitude = 34 + seq_along(habitat) * 1e-6, decimalLongitude = -120 + seq_along(habitat) * 1e-6,
  main_habitat = habitat, stringsAsFactors = FALSE)
.hab8b <- c("marine.shallow.hard", "marine.shallow.hard", "marine.shallow.hard",
            "marine > marine.shallow > marine.shallow.soft", "marine.shallow", "marine", "estuarine.shallow.soft", "Uncertain")
.site8b <- c("marine.shallow", "estuarine")
.tr8b <- function() TaxaHabitat::default_habitat_tree

test_that("habitat_site_key(): one node -> itself; order-free; nested nodes dedupe to the top-most; checks", {
  expect_identical(habitat_site_key("marine.shallow"), "marine.shallow")
  expect_identical(habitat_site_key(c("marine.shallow", "estuarine")), "estuarine+marine.shallow")
  expect_identical(habitat_site_key(c("estuarine", "marine.shallow")), habitat_site_key(c("marine.shallow", "estuarine")))
  expect_identical(habitat_site_key(c("marine.shallow", "marine", "marine.shallow.hard")), "marine")
  expect_identical(habitat_site_key(c("freshwater.lotic", "estuarine", "freshwater.lotic")), "estuarine+freshwater.lotic")
  expect_error(habitat_site_key(character(0)), "site_habitat")
  expect_error(habitat_site_key(c("marine", NA)), "site_habitat")
})

test_that("estimate_kernel_priors(habitat_tree =): stratum by ancestry over several site nodes; main_habitat = the site key", {
  kp <- estimate_kernel_priors(.occ8b(.hab8b[1:7]), 34, -120, .site8b, lambda_km = 1e9, m = 0, habitat_tree = .tr8b())
  th <- kp$priors$theta_mean[match(c("A", "B", "D"), kp$priors$taxon_name)]
  expect_equal(th, c(3, 2, 1) / 6, tolerance = 1e-6)                    # C ("marine", an ancestor) is out
  expect_false("C" %in% kp$priors$taxon_name)
  expect_identical(unique(kp$priors$main_habitat), "estuarine+marine.shallow")
  expect_identical(unique(kp$priors$main_habitat), habitat_site_key(rev(.site8b)))
})

test_that("estimate_kernel_priors(habitat_tree, habitat_weights, site_mix): an unplaceable record weighs the site weight (sum, or the mix)", {
  hw <- data.frame(taxon_name = c("A", "B", "D", "E"), marine.shallow = c(1, 1, 0, 0.5), estuarine = c(0, 0, 1, 0.25),
                   check.names = FALSE, stringsAsFactors = FALSE)
  kp <- suppressMessages(estimate_kernel_priors(.occ8b(.hab8b), 34, -120, .site8b, lambda_km = 1e9, m = 0,
                                                habitat_weights = hw, habitat_tree = .tr8b()))
  expect_equal(kp$W, 6.75, tolerance = 1e-6)                             # E (Uncertain): 0.5 + 0.25
  mix <- data.frame(node_id = .site8b, share = c(0.5, 0.5), stringsAsFactors = FALSE)
  kp2 <- suppressMessages(estimate_kernel_priors(.occ8b(.hab8b), 34, -120, .site8b, lambda_km = 1e9, m = 0,
                                                 habitat_weights = hw, habitat_tree = .tr8b(), site_mix = mix))
  expect_equal(kp2$W, 6.375, tolerance = 1e-6)                           # E: 0.5 x 0.5 + 0.5 x 0.25
})

test_that("without a tree, site_habitat stays a single name (unchanged)", {
  expect_error(estimate_kernel_priors(.occ8b(.hab8b[1:7]), 34, -120, .site8b, lambda_km = 1e9, m = 0), "single")
})

test_that("calibrate_kernel_bandwidth() passes habitat_tree and site_mix to the record weights (captured)", {
  cap <- NULL
  local_mocked_bindings(.habitat_record_weights = function(...) { cap <<- list(...); stop("captured") })
  mix <- data.frame(node_id = .site8b, share = c(0.5, 0.5), stringsAsFactors = FALSE)
  expect_error(calibrate_kernel_bandwidth(.occ8b(.hab8b), .site8b, habitat_tree = .tr8b(), site_mix = mix), "captured")
  expect_identical(cap$habitat_tree, .tr8b()); expect_identical(cap$site_mix, mix); expect_identical(cap[[3]], .site8b)
})

test_that("generate_uncertain_habitat_evidence(habitat_tree =): residents by ancestry; placed = tree nodes; only unplaceable-only taxa recovered", {
  occ <- .occ8b(c("marine.shallow.hard", "Uncertain", "Uncertain", "Uncertain", "marine", "marine", "Uncertain"))   # A A A B B C D
  # taxa by record: A shallow.hard, Uncertain, Uncertain -> resident, excluded; B Uncertain + "marine" (placed, not under the
  # site) -> recovered; C "marine" only -> nothing unplaceable, not recovered; D Uncertain only -> recovered
  ev <- suppressMessages(generate_uncertain_habitat_evidence(occ, 34, -120, "marine.shallow", habitat_levels = NULL,
                                                             habitat_tree = .tr8b(), verbose = FALSE))
  expect_setequal(unique(ev$taxon_name), c("B", "D"))
})

test_that("estimate_kernel_priors_from_counts() passes habitat_tree and site_mix to the record weights of its extra occurrences (captured)", {
  cap <- NULL
  local_mocked_bindings(.habitat_record_weights = function(...) { cap <<- list(...); stop("captured") })
  oc <- data.frame(taxon_name = c("A", "B"), band_lo_km = 0, band_hi_km = 10, n = c(5, 3), stringsAsFactors = FALSE)
  attr(oc, "query") <- list(site_lat = 34, site_lon = -120)
  ex <- .occ8b(.hab8b[1:3])
  mix <- data.frame(node_id = .site8b, share = c(0.5, 0.5), stringsAsFactors = FALSE)
  expect_error(suppressWarnings(suppressMessages(estimate_kernel_priors_from_counts(
    oc, .site8b, lambda_km = 10, extra_occurrences = ex, habitat_tree = .tr8b(), site_mix = mix))), "captured")
  expect_identical(cap$habitat_tree, .tr8b()); expect_identical(cap$site_mix, mix); expect_identical(cap[[3]], .site8b)
})

# apply_undetected_evidence(): the site's singleton rows are those whose main_habitat matches the call's. Two singleton rows at the
# grid: "marine.shallow.hard" (theta 0.025) and "freshwater" (theta 0.1). Planted so the two rules give different ceilings.
.pri8b <- function() {
  r <- function(tx, g, a, b, tier, ut, src, h) tibble::tibble(taxon_name = tx, taxon_name_rank = if (is.na(tx)) NA_character_ else "species",
    grid_id = g, alpha = a, beta = b, theta_mean = a / (a + b), theta_sd = NA_real_, model_tier = tier, undetected_type = ut,
    source_taxon_name = src, main_habitat = h)
  dplyr::bind_rows(r(NA, NA, 1, 999, "tier3_undetected", "global_floor", NA, NA),
                   r(NA, "Grid_A", 0.05, 1.95, "tier3_undetected", "singleton_mirror", "Sander vitreus", "marine.shallow.hard"),
                   r(NA, "Grid_A", 0.2, 1.8, "tier3_undetected", "singleton_mirror", "Esox lucius", "freshwater"),
                   r("Perca flavescens", "Grid_A", 40, 60, "tier1", NA, NA, "marine.shallow.hard"))
}
.ev8b <- function() tibble::tibble(taxon_name = "Gymnocephalus cernua", weight = 0.5, p_conc = 4, source = "invasive_watch")
.mko8b <- function() structure(list(), class = "taxaexpect_kernel_priors")

test_that("apply_undetected_evidence(habitat_tree =): the site node takes its descendants' singleton rows by ANCESTRY; without a tree, equality as today", {
  a <- suppressMessages(apply_undetected_evidence(.pri8b(), .mko8b(), .ev8b(), grid_id = "Grid_A", main_habitat = "marine.shallow",
                                                  habitat_tree = .tr8b()))
  expect_equal(a$prior_mix_theta_present, 0.025, tolerance = 1e-8)         # only the marine.shallow.hard singleton row
  k <- suppressMessages(apply_undetected_evidence(.pri8b(), .mko8b(), .ev8b(), grid_id = "Grid_A",
                                                  main_habitat = habitat_site_key(c("marine.shallow", "estuarine")), habitat_tree = .tr8b()))
  expect_equal(k$prior_mix_theta_present, 0.025, tolerance = 1e-8)         # a composite site key matches by any of its nodes
  b <- suppressMessages(apply_undetected_evidence(.pri8b(), .mko8b(), .ev8b(), grid_id = "Grid_A", main_habitat = "marine.shallow"))
  expect_equal(b$prior_mix_theta_present, 0.125 / 2, tolerance = 1e-8)     # no row EQUALS "marine.shallow": falls back to both rows
  expect_identical(utils::tail(names(formals(apply_undetected_evidence)), 1L), "habitat_tree")
})

test_that("new formals LAST on the four estimators", {
  expect_identical(utils::tail(names(formals(estimate_kernel_priors)), 2L), c("site_mix", "habitat_tree"))
  expect_identical(utils::tail(names(formals(calibrate_kernel_bandwidth)), 2L), c("site_mix", "habitat_tree"))
  expect_identical(utils::tail(names(formals(estimate_kernel_priors_from_counts)), 2L), c("site_mix", "habitat_tree"))
  expect_identical(utils::tail(names(formals(generate_uncertain_habitat_evidence)), 1L), "habitat_tree")
})

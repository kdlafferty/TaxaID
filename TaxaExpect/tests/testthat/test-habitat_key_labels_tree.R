# Step 8c: a record labelled with a SITE KEY (habitat_site_key(), "a+b") -- e.g. a checklist site record stamped with the template's
# SITE_KEY -- is in the stratum when ALL its nodes lie at or under the site nodes (the same rule as apply_undetected_evidence's
# singleton filter: one rule, .key_under()); a key with a node outside the site is placed elsewhere (excluded, not warned). Planted
# where the pre-8c code EXCLUDES the checklist record (a "+" key is not a node id). Offline.
.tr8c <- function() TaxaHabitat::default_habitat_tree
.site8c <- c("marine.shallow", "estuarine")

test_that(".habitat_record_weights(tree): a '+' key label under the site nodes is IN the stratum; one with a node outside is placed elsewhere", {
  hab <- c("estuarine+marine.shallow", "estuarine+freshwater", "marine.shallow.hard", "estuarine+marine.shallow.soft")
  hw <- .habitat_record_weights(hab, c("a", "b", "c", "d"), .site8c, NULL, NULL, "t", habitat_tree = .tr8c())
  expect_identical(hw$keep, c(TRUE, FALSE, TRUE, TRUE))
  lk <- data.frame(taxon_name = c("a", "b", "c", "d"), marine.shallow = 0.5, estuarine = 0.2, stringsAsFactors = FALSE)
  expect_silent(hw2 <- .habitat_record_weights(hab, c("a", "b", "c", "d"), .site8c, NULL, lk, "t", habitat_tree = .tr8c()))  # no odd-label warning
  expect_identical(hw2$weight, c(1, 0, 1, 1))
})

test_that("estimate_kernel_priors(tree): checklist-style records stamped with the site key join the fit", {
  occ <- data.frame(taxon_name = c("A", "A", "B"), decimalLatitude = 34 + 1:3 * 1e-6, decimalLongitude = -120 + 1:3 * 1e-6,
                    main_habitat = c("marine.shallow.hard", habitat_site_key(.site8c), habitat_site_key(.site8c)), stringsAsFactors = FALSE)
  kp <- estimate_kernel_priors(occ, 34, -120, .site8c, lambda_km = 1e9, m = 0, habitat_tree = .tr8c())
  expect_equal(kp$priors$theta_mean[match(c("A", "B"), kp$priors$taxon_name)], c(2, 1) / 3, tolerance = 1e-6)
})

test_that("generate_uncertain_habitat_evidence(tree): a taxon whose only site record carries the site key is RESIDENT (not recovered)", {
  occ <- data.frame(taxon_name = c("A", "A", "B"), decimalLatitude = 34 + 1:3 * 1e-6, decimalLongitude = -120 + 1:3 * 1e-6,
                    main_habitat = c(habitat_site_key(.site8c), "Uncertain", "Uncertain"), stringsAsFactors = FALSE)
  ev <- suppressMessages(generate_uncertain_habitat_evidence(occ, 34, -120, .site8c, habitat_levels = NULL, habitat_tree = .tr8c(),
                                                             verbose = FALSE))
  expect_identical(unique(ev$taxon_name), "B")
})

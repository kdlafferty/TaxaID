# Step 8a (SPEC_habitat_tree_v1.1 §4.2 i, iii): .habitat_record_weights() and condition_evidence_on_habitat() with a habitat tree.
# .habitat_record_weights(..., habitat_tree = NULL, site_mix = NULL) (new args LAST): with a tree, site_habitat may be several nodes
# and a record is IN the stratum when its label (a node id, or a " > " habitat_path) lies at or under one of them
# (TaxaHabitat::habitat_matches); placed labels are the tree's nodes, the no-verdict markers stay unplaceable, "Other" is excluded
# silently and any other label is excluded and named. An unplaceable record weighs sum(share x r) with site_mix (the same p_site as
# placed records), else the SUM of its ratings at the site nodes, after dropping any site node that lies under another (no double
# counting: a node already holds the sum of its tips). habitat_levels is not used with a tree (the tree's nodes are the levels).
# condition_evidence_on_habitat(..., site_mix = NULL) (LAST): h = sum(share x lookup[[node]]) (NA if any mixed node is NA).
# Without a tree / mix both are unchanged (their existing tests). Offline.
.tr8 <- function() TaxaHabitat::default_habitat_tree
.hab8 <- c("marine.shallow.hard", "marine.shallow", "marine", "Uncertain", "freshwater.lotic", "Other",
           "marine > marine.shallow > marine.shallow.soft", "bogus")
.tx8 <- paste0("t", 1:8)
.lk8 <- function() data.frame(taxon_name = .tx8, marine = c(0.95, 0.85, 0.6, 0.45, 0, 0.1, 0.75, 0.3),
                              marine.shallow = c(0.9, 0.8, 0.5, 0.4, 0, 0.1, 0.7, 0.2),
                              estuarine = c(0, 0.1, 0.2, 0.5, 0, 0, 0.2, 0.3), check.names = FALSE, stringsAsFactors = FALSE)
.mix8 <- function(node, share) data.frame(node_id = node, share = share, stringsAsFactors = FALSE)

test_that("tree, no weights: in the stratum by ANCESTRY (node id or ' > ' path); an ancestor of the site node is not in it", {
  hw <- .habitat_record_weights(.hab8, .tx8, "marine.shallow", NULL, NULL, "t", habitat_tree = .tr8())
  expect_identical(hw$keep, c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE))
  expect_identical(hw$weight, c(1, 1, 0, 0, 0, 0, 1, 0))
  hw2 <- .habitat_record_weights(.hab8, .tx8, c("marine.shallow", "freshwater"), NULL, NULL, "t", habitat_tree = .tr8())
  expect_identical(hw2$keep, c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, TRUE, FALSE))       # several site nodes
})

test_that("tree + weights, no mix: an unplaceable record weighs the SUM of its site-node ratings (top-most nodes only); Other silent; odd named", {
  expect_warning(hw <- .habitat_record_weights(.hab8, .tx8, "marine.shallow", NULL, .lk8(), "t", habitat_tree = .tr8()), "bogus")
  expect_identical(hw$weight, c(1, 1, 0, 0.4, 0, 0, 1, 0))
  expect_identical(hw$n_unplaceable, 1L)
  # TWO site nodes (planted to BREAK a site_habitat[1] rule, which would give 0.4): marine.shallow 0.4 + estuarine 0.5
  hw2 <- suppressWarnings(.habitat_record_weights(.hab8, .tx8, c("marine.shallow", "estuarine"), NULL, .lk8(), "t", habitat_tree = .tr8()))
  expect_equal(hw2$weight[4], 0.9)
  # a site node UNDER another is dropped first: marine (0.45) already holds marine.shallow (0.4) -> 0.45, not 0.85
  hw3 <- suppressWarnings(.habitat_record_weights(.hab8, .tx8, c("marine", "marine.shallow"), NULL, .lk8(), "t", habitat_tree = .tr8()))
  expect_equal(hw3$weight[4], 0.45)
  expect_error(suppressWarnings(.habitat_record_weights(.hab8, .tx8, c("marine.shallow", "freshwater"), NULL, .lk8(), "t",
                                                        habitat_tree = .tr8())), "freshwater")   # a site node absent from the weights
})

test_that("tree + site_mix: an unplaceable record weighs sum(share x r) over the mix", {
  hw <- suppressWarnings(.habitat_record_weights(.hab8, .tx8, c("marine.shallow", "estuarine"), NULL, .lk8(), "t",
                                                 habitat_tree = .tr8(), site_mix = .mix8(c("marine.shallow", "estuarine"), c(0.6, 0.4))))
  expect_equal(hw$weight[4], 0.6 * 0.4 + 0.4 * 0.5)
  expect_identical(hw$keep[c(1, 2, 7)], c(TRUE, TRUE, TRUE))
})

test_that("checks: site node not in the tree (named); zero-length site_habitat; mix shares, empty mix, a mix node missing from the weights; mix without a tree", {
  expect_error(.habitat_record_weights(.hab8, .tx8, "marine.reef", NULL, NULL, "t", habitat_tree = .tr8()), "marine.reef")
  expect_error(.habitat_record_weights(.hab8, .tx8, character(0), NULL, NULL, "t", habitat_tree = .tr8()), "site_habitat")
  expect_error(.habitat_record_weights(.hab8, .tx8, "marine.shallow", NULL, .lk8(), "t", habitat_tree = .tr8(),
                                       site_mix = .mix8(c("marine.shallow", "estuarine"), c(0.6, 0.3))), "sum")
  expect_error(.habitat_record_weights(.hab8, .tx8, "marine.shallow", NULL, .lk8(), "t", habitat_tree = .tr8(),
                                       site_mix = .mix8(character(0), numeric(0))), "site_mix")
  expect_error(.habitat_record_weights(.hab8, .tx8, "marine.shallow", NULL, .lk8(), "t", habitat_tree = .tr8(),
                                       site_mix = .mix8(c("marine.shallow", "freshwater"), c(0.5, 0.5))), "freshwater")
  expect_error(.habitat_record_weights(.hab8, .tx8, "Marine", c("Marine", "Freshwater"), .lk8(), "t",
                                       site_mix = .mix8("marine.shallow", 1)), "habitat_tree")
  expect_identical(utils::tail(names(formals(.habitat_record_weights)), 2L), c("habitat_tree", "site_mix"))
})

test_that("condition_evidence_on_habitat(site_mix =): h = sum(share x lookup[[node]]); an NA node leaves the row unconditioned", {
  ev <- data.frame(taxon_name = c("t1", "t4", "zz"), weight = c(1, 1, 1), stringsAsFactors = FALSE)
  lk <- .lk8(); lk$estuarine[lk$taxon_name == "t1"] <- NA
  out <- condition_evidence_on_habitat(ev, lk, c("marine.shallow", "estuarine"), verbose = FALSE,
                                       site_mix = .mix8(c("marine.shallow", "estuarine"), c(0.6, 0.4)))
  expect_equal(out$habitat_weight, c(NA, 0.6 * 0.4 + 0.4 * 0.5, NA))
  expect_equal(out$weight, c(1, 0.44, 1))
  expect_error(condition_evidence_on_habitat(ev, lk, "marine.shallow", verbose = FALSE, site_mix = .mix8("kelp", 1)), "kelp")
  expect_error(condition_evidence_on_habitat(ev, lk, "marine.shallow", verbose = FALSE, site_mix = .mix8(c("marine.shallow", "estuarine"), c(0.5, 0.2))), "sum")
  expect_identical(utils::tail(names(formals(condition_evidence_on_habitat)), 1L), "site_mix")
})

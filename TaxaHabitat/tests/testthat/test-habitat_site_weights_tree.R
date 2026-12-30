# habitat_site_weights(site_mix =) and apply_habitat_overrides() with a habitat tree (SPEC_habitat_tree_v1.1 step 7, §1.3, §4.1
# viii-ix). New args LAST: habitat_site_weights(..., site_mix = NULL); apply_habitat_overrides(..., habitat_tree = NULL).
# site_mix: data frame node_id, share (>= 0, sum 1; internal nodes allowed). p_site = sum(share * lookup[[node]]) replaces the sum
# of site_parts (pass site_parts = NULL). With site_mix, site_habitat may be a vector of nodes matched by ANCESTRY on the deepest node
# in habitat_col (habitat_matches(): node ids are hierarchical); the floor, median and local rules are unchanged.
# apply_habitat_overrides on a tree lookup: the overridable parts are the TIPS (+ Other_weight); every ancestor of an overridden row
# is re-derived as the sum of its tips; an internal node is not overridable. Offline.
.tr7 <- function() habitat_tree(data.frame(
  node_id = c("sea", "land", "sea.reef", "sea.open", "land.a", "land.b"), parent_id = c(NA, NA, "sea", "sea", "land", "land"),
  label = c("Sea", "Land", "Reef", "Open water", "Upland", "Lowland"), definition = c("Salt water", "Dry ground", "Rocky reef",
  "Water column", "Above the floodplain", "On the floodplain"),
  realm = c("marine", "terrestrial", "marine", "marine", "terrestrial", "terrestrial"), stringsAsFactors = FALSE))
.lk7 <- function() {
  lk <- data.frame(taxon_name = c("A", "B", "C", "D"),
                   sea = c(0.9, 0, 0.02, NA), land = c(0.1, 1, 0.98, NA),
                   sea.reef = c(0.6, 0, 0.02, NA), sea.open = c(0.3, 0, 0, NA),
                   land.a = c(0.1, 0.5, 0.98, NA), land.b = c(0, 0.5, 0, NA),
                   Other_weight = c(0, 0, 0, NA), check.names = FALSE, stringsAsFactors = FALSE)
  attr(lk, "habitat_tree") <- .tr7(); attr(lk, "habitat_cols") <- c("sea.reef", "sea.open", "land.a", "land.b", "Other_weight")
  attr(lk, "part_cols") <- c("sea.reef", "sea.open", "land.a", "land.b"); attr(lk, "node_cols") <- .tr7()$node_id
  lk
}
# E has no lookup row; D has a blank row
.occ7 <- function() data.frame(taxon_name = c("A", "B", "C", "D", "E", "A"),
                               main_habitat = c("sea.reef", "land.a", "sea.open", "sea", "sea", "land.b"), stringsAsFactors = FALSE)
.mix <- function(node, share) data.frame(node_id = node, share = share, stringsAsFactors = FALSE)
.sw <- function(...) suppressMessages(habitat_site_weights(...))

test_that("an internal node in site_mix (share 1) = the old site_parts sum over its tips, record for record", {
  # floor = 0.02 given on the mix call: since SPEC_floor_default_fK_r2 (q05) the mix path's DEFAULT floor is the q05 rule
  # (here no local records -> fallback 0.30), while the site_parts path keeps the old min(0.05, .) = 0.02. Was the default.
  a <- .sw(.occ7(), .lk7(), NULL, "sea", floor = 0.02, site_mix = .mix("sea", 1))
  b <- .sw(.occ7(), .lk7(), c("sea.reef", "sea.open"), c("sea.reef", "sea.open", "sea"))
  expect_equal(as.numeric(a), as.numeric(b))
  expect_equal(attr(a, "table")$p_site, c(0.9, 0, 0.02, NA, NA))
  expect_equal(attr(a, "f"), 0.02)
  expect_equal(attr(a, "median"), 0.46)                                   # scored in-stratum (under "sea"): A 0.9, C 0.02
})

test_that("p_site = sum(share x rating) over the mix; weights = min(max(p_site / max_share, f), 1)", {
  # Updated for SPEC_floor_f_r4 s.1 (Kevin 12-26 "1y"): with a mix the weight is normalised by max_share (here 0.5), so
  # A 0.35 -> 0.7 and B, C 0.5 -> 1; p_site in the table stays raw. Was max(p_site, f) = 0.35, 0.5, 0.5.
  w <- .sw(.occ7(), .lk7(), NULL, c("sea.reef", "land"), site_mix = .mix(c("sea.reef", "land"), c(0.5, 0.5)))
  tb <- attr(w, "table")
  expect_equal(tb$p_site[match(c("A", "B", "C"), tb$taxon_name)], c(0.35, 0.5, 0.5))
  expect_equal(as.numeric(w)[1:3], c(0.7, 1, 1))
})

test_that("site_habitat by ANCESTRY: a record at a descendant node is in-stratum; a record at an ancestor is not", {
  w <- .sw(.occ7(), .lk7(), NULL, c("sea.reef", "land"), site_mix = .mix("sea", 1))
  # in-stratum: A (sea.reef, land.b), B (land.a); NOT C (sea.open) or D/E ("sea" is an ancestor of sea.reef, not under it)
  expect_equal(attr(w, "median"), stats::median(c(0.9, 0)))
  expect_equal(as.numeric(w)[match(c("D", "E"), .occ7()$taxon_name)], c(0.45, 0.45))
})

test_that("site_mix checks: shares sum to 1 and are >= 0; nodes exist (named); not empty; not together with site_parts", {
  expect_error(.sw(.occ7(), .lk7(), NULL, "sea", site_mix = .mix(c("sea", "land"), c(0.5, 0.4))), "sum")
  expect_error(.sw(.occ7(), .lk7(), NULL, "sea", site_mix = .mix(c("sea", "land"), c(1.2, -0.2))), "share")
  expect_error(.sw(.occ7(), .lk7(), NULL, "sea", site_mix = .mix(c("sea", "kelp"), c(0.5, 0.5))), "kelp")
  expect_error(.sw(.occ7(), .lk7(), NULL, "sea", site_mix = .mix(character(0), numeric(0))), "site_mix")
  expect_error(.sw(.occ7(), .lk7(), "sea.reef", "sea", site_mix = .mix("sea", 1)), "site_parts.*site_mix|site_mix.*site_parts")
  # SPEC_floor_f_r4 s.3 then added declared_mix after site_mix (the declared fallback mix): tail 1 -> tail 2
  expect_identical(utils::tail(names(formals(habitat_site_weights)), 2L), c("site_mix", "declared_mix"))
})

test_that("the local rule is unchanged with a mix: a record within the radius keeps weight 1", {
  occ <- .occ7(); occ$decimalLatitude <- c(34, 40, 40, 40, 40, 40); occ$decimalLongitude <- -119
  w <- .sw(occ, .lk7(), NULL, "sea", site_mix = .mix("sea", 1), local_radius_km = 2,
           site_coords = data.frame(decimalLatitude = 34, decimalLongitude = -119))
  expect_identical(attr(w, "local"), c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(as.numeric(w)[c(1, 6)], c(1, 0.9))                        # A's local record 1; its distant record keeps p_site
})

test_that("overrides on a TREE lookup: tips are the parts; ancestors re-derived as sums; an internal node is not overridable", {
  ov <- data.frame(taxon_name = "A", part = "sea.reef", weight = 0.2, reason = "test", decided_by = "analyst", date = "2026-12-17")
  out <- suppressMessages(apply_habitat_overrides(.lk7(), ov))
  i <- match("A", out$taxon_name)
  # listed tip 0.2; unlisted tips (sea.open 0.3, land.a 0.1, land.b 0, Other 0) rescale to 0.8 over 0.4: x2
  expect_equal(unlist(out[i, c("sea.reef", "sea.open", "land.a", "land.b", "Other_weight")]),
               c(sea.reef = 0.2, sea.open = 0.6, land.a = 0.2, land.b = 0, Other_weight = 0))
  expect_equal(c(out$sea[i], out$land[i]), c(0.8, 0.2))                   # ancestors = sums of their tips
  expect_identical(out[-i, ], .lk7()[-i, ], ignore_attr = TRUE)
  ov2 <- ov; ov2$part <- "sea"
  expect_error(suppressMessages(apply_habitat_overrides(.lk7(), ov2)), "not an overridable part")
  # the tree may be passed explicitly; habitat_tree is the LAST formal
  lk <- .lk7(); attr(lk, "habitat_tree") <- NULL
  out2 <- suppressMessages(apply_habitat_overrides(lk, ov, habitat_tree = .tr7()))
  expect_equal(c(out2$sea[i], out2$land[i]), c(0.8, 0.2))
  expect_identical(utils::tail(names(formals(apply_habitat_overrides)), 1L), "habitat_tree")
})

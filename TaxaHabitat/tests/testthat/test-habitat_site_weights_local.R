# Tests for habitat_site_weights() local records (fix 1, spec_item1_W12_WL v1b 37436313): records within
# local_radius_km of ANY site location keep weight 1. Written BEFORE the code.

.SPL <- c("Estuary/lagoon", "Coastal stream")
.lkL <- function() {
  lk <- data.frame(
    taxon_name = c("A", "B"),
    `Estuary/lagoon` = c(0, 0.6),
    `Coastal stream` = c(0, 0.2),
    `Rocky reef` = c(1, 0.2),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  attr(lk, "habitat_cols") <- c("Estuary/lagoon", "Coastal stream", "Rocky reef")
  lk
}
# Site 1 at (34, -119); 0.01 degree of latitude is about 1.11 km. Site 2 at (34.1, -119).
.occL <- function() {
  data.frame(
    taxon_name = c("A", "A", "A", "A", "A", "A", "B"),
    main_habitat = "Estuary",
    decimalLatitude = c(34.01, 34.02, 34.105, 34.01, 34.01, 34.01, 34.5),
    decimalLongitude = -119,
    coordinateUncertaintyInMeters = c(NA, NA, NA, 2500, 1500, NA, NA),
    stringsAsFactors = FALSE
  )
}
.site1 <- data.frame(decimalLatitude = 34, decimalLongitude = -119)
.sites2 <- data.frame(decimalLatitude = c(34, 34.1), decimalLongitude = c(-119, -119))

test_that("[new path] a record within r of a site gets weight 1; one outside keeps max(p_site, f)", {
  w <- suppressMessages(habitat_site_weights(.occL(), .lkL(), .SPL, "Estuary", local_radius_km = 2, site_coords = .site1))
  expect_equal(attr(w, "f"), 0.05)
  expect_equal(as.numeric(w[1]), 1)    # 1.11 km, NA uncertainty: local
  expect_equal(as.numeric(w[2]), 0.05) # 2.22 km: outside r, the floor
  expect_equal(as.numeric(w[7]), 0.8)  # B outside r keeps its score
  expect_identical(attr(w, "local"), c(TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE))
  tab <- attr(w, "table")
  expect_identical(tab$n_local[tab$taxon_name == "A"], 3L)
})

test_that("[new path] the radius is measured from ANY site location", {
  w <- suppressMessages(habitat_site_weights(.occL(), .lkL(), .SPL, "Estuary", local_radius_km = 2, site_coords = .sites2))
  expect_equal(as.numeric(w[3]), 1) # 0.56 km from site 2 only
  w1 <- suppressMessages(habitat_site_weights(.occL(), .lkL(), .SPL, "Estuary", local_radius_km = 2, site_coords = .site1))
  expect_equal(as.numeric(w1[3]), 0.05)
})

test_that("[new path] uncertainty above r is not local; at or below r, or NA, is local", {
  w <- suppressMessages(habitat_site_weights(.occL(), .lkL(), .SPL, "Estuary", local_radius_km = 2, site_coords = .site1))
  expect_equal(as.numeric(w[4]), 0.05) # 2500 m > 2000 m
  expect_equal(as.numeric(w[5]), 1)    # 1500 m
  expect_equal(as.numeric(w[6]), 1)    # NA
})

test_that("[new path] no uncertainty column: every record is treated as NA, so local within r, with a message", {
  occ <- .occL(); occ$coordinateUncertaintyInMeters <- NULL
  expect_message(w <- habitat_site_weights(occ, .lkL(), .SPL, "Estuary", local_radius_km = 2, site_coords = .site1),
                 "coordinateUncertaintyInMeters")
  expect_equal(as.numeric(w[4]), 1)
})

test_that("[new path] local_radius_km and site_coords go together, and are the LAST formals", {
  expect_error(habitat_site_weights(.occL(), .lkL(), .SPL, "Estuary", local_radius_km = 2), "together")
  expect_error(habitat_site_weights(.occL(), .lkL(), .SPL, "Estuary", site_coords = .site1), "together")
  expect_error(habitat_site_weights(.occL(), .lkL(), .SPL, "Estuary", local_radius_km = -1, site_coords = .site1), "local_radius_km")
  occ <- .occL(); occ$decimalLatitude <- NULL
  expect_error(habitat_site_weights(occ, .lkL(), .SPL, "Estuary", local_radius_km = 2, site_coords = .site1), "decimalLatitude")
  # step 7 (habitat tree) then added site_mix after them (pinned in test-habitat_site_weights_tree.R), and the floor
  # default (SPEC_floor_f_r4 s.3) added declared_mix LAST (pinned in test-habitat_site_weights_localmix.R): tail 3 -> tail 4
  expect_identical(utils::tail(names(formals(habitat_site_weights)), 4L),
                   c("local_radius_km", "site_coords", "site_mix", "declared_mix"))
})

test_that("[regression] without the new args the weights do not depend on coordinates", {
  occ <- .occL(); occ2 <- occ[, c("taxon_name", "main_habitat")]
  a <- suppressMessages(habitat_site_weights(occ, .lkL(), .SPL, "Estuary"))
  b <- suppressMessages(habitat_site_weights(occ2, .lkL(), .SPL, "Estuary"))
  expect_identical(a, b)
  expect_null(attr(a, "local"))
  expect_false("n_local" %in% names(attr(a, "table")))
})

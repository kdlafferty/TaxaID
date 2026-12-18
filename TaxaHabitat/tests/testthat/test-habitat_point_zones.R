# habitat_point_zones() (SPEC_habitat_tree_v1.1 step 2, §3, §4.1 iii): the flagger's per-point geography (land polygon, coastline +
# minor islands, coastal buffer, distance, GEBCO, physical_zone; flag_habitat_inconsistencies.R l.237-458 at a9881d36) as its own
# export, computed once per unique point; the flagger calls it (identical outputs, pinned) and gains `zones = NULL` (new arg LAST).
# Offline: helper-zones_fixture.R mocks Natural Earth and GEBCO with a synthetic island (geometry in that file).

test_that("one row per unique point: in_land, in_coastal_buffer, dist_to_coast_km, elevation_m, physical_zone as planted", {
  .zfix_mock()
  occ <- rbind(.zfix_points(), .zfix_points()[1, ])                         # a repeated point is computed once
  z <- habitat_point_zones(occ, verbose = FALSE)
  expect_identical(nrow(z), 6L)
  expect_true(all(c("decimalLongitude", "decimalLatitude", "in_land", "in_coastal_buffer", "dist_to_coast_km", "elevation_m",
                    "physical_zone") %in% names(z)))
  z <- z[order(z$decimalLongitude), ]
  expect_identical(z$in_land, c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_identical(z$in_coastal_buffer, c(FALSE, TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_identical(z$physical_zone, c("inland", "coastal", "coastal", "marine_shallow", "marine_deep", "marine_abyssal"))
  expect_true(z$dist_to_coast_km[4] > 19 && z$dist_to_coast_km[4] < 23)    # ~20.8 km at lat 20.5
  expect_true(z$dist_to_coast_km[1] > 45)                                    # the island's centre
  expect_identical(sign(z$elevation_m[c(1, 2, 4, 5, 6)]), c(1, 1, -1, -1, -1))
  # PINNED FACT (read 12-17 with read_p3_zone.R: P3 elevation +100): P3 is OFFSHORE (in_land FALSE, 0.53 km) yet its GEBCO
  # value is the shore cell's land +100. Gridded bathymetry cannot resolve depth inside the coastal band, which is why the tree's
  # point rule (SPEC v1.1 Q1) never reads GEBCO for nearshore depth: within the band the assemblage decides.
  expect_false(z$in_land[3]); expect_true(z$elevation_m[3] > 0)
})

test_that("the thresholds pass through: a 100 m buffer and a 1000 m neritic depth move P3 and P5", {
  .zfix_mock()
  z <- habitat_point_zones(.zfix_points(), coast_buffer_m = 100, depth_neritic_m = 1000, verbose = FALSE)
  z <- z[order(z$decimalLongitude), ]
  expect_identical(z$physical_zone[3], "marine_shallow")                     # 0.5 km off: outside a 100 m buffer
  expect_identical(z$physical_zone[5], "marine_shallow")                     # -800 m is neritic at 1000 m
})

test_that("rows with NA coordinates are dropped; no complete point stops; GEBCO failure -> NA elevation, ocean = marine_depth_unknown + warning", {
  .zfix_mock()
  occ <- .zfix_points(); occ$decimalLatitude[2] <- NA
  expect_identical(nrow(habitat_point_zones(occ, verbose = FALSE)), 5L)
  occ$decimalLatitude <- NA_real_
  expect_error(habitat_point_zones(occ, verbose = FALSE), "complete|no point")
  local_mocked_bindings(getNOAA.bathy = function(...) stop("offline"), .package = "marmap")
  expect_warning(z <- habitat_point_zones(.zfix_points(), verbose = FALSE), "bathymetry")
  expect_true(all(is.na(z$elevation_m)))
  expect_identical(sort(unique(z$physical_zone[!z$in_land & !z$in_coastal_buffer])), "marine_depth_unknown")   # bathy spec 12-18 (was marine_shallow)
})

test_that("the flagger now returns physical_zone and in_coastal_buffer, and its geography equals habitat_point_zones()'s", {
  .zfix_mock()
  f <- flag_habitat_inconsistencies(.zfix_points(), verbose = FALSE)
  expect_true(all(c("physical_zone", "in_coastal_buffer") %in% names(f)))
  z <- habitat_point_zones(.zfix_points(), verbose = FALSE)
  m <- match(paste(f$decimalLongitude, f$decimalLatitude), paste(z$decimalLongitude, z$decimalLatitude))
  expect_identical(f$physical_zone, z$physical_zone[m])
  expect_identical(f$in_coastal_buffer, z$in_coastal_buffer[m])
  expect_equal(f$dist_to_coast_km, z$dist_to_coast_km[m]); expect_equal(f$elevation_m, z$elevation_m[m])
})

test_that("zones = (precomputed) makes NO geography call and gives the same output as computing it", {
  .zfix_mock()
  z <- habitat_point_zones(.zfix_points(), verbose = FALSE)
  a <- flag_habitat_inconsistencies(.zfix_points(), verbose = FALSE)
  .zfix_mock_dead()
  b <- flag_habitat_inconsistencies(.zfix_points(), verbose = FALSE, zones = z)
  expect_identical(b, a)
  # step 2 added `zones` LAST; step 3 added `habitat_tree`; the bathy spec (12-18) added `bathy`, `bathy_cache_dir` after them
  expect_identical(utils::tail(names(formals(flag_habitat_inconsistencies)), 4L), c("zones", "habitat_tree", "bathy", "bathy_cache_dir"))
})

test_that("PIN: the refactored flagger's output equals the pre-refactor flagger's (a9881d36) on a fixture hitting EVERY flag path", {
  .zfix_mock()
  pin <- readRDS(testthat::test_path("fixtures", "flagger_pin_step2.rds"))
  expect_setequal(pin$spatial_flag, c("likely", "questionable", "unlikely"))    # the pin itself can catch a broken flag path
  expect_identical(nrow(pin), nrow(.zfix_flag_points()))                         # one output row per input row
  f <- suppressWarnings(flag_habitat_inconsistencies(.zfix_flag_points(), verbose = FALSE, marine_questionable_km = 0.4))
  expect_identical(f[, names(pin), drop = FALSE], pin)
  expect_identical(setdiff(names(f), names(pin)), c("physical_zone", "in_coastal_buffer"))
})

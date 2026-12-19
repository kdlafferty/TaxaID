# Local / cached bathymetry + "marine_depth_unknown" (SPEC_bathy_local_cache_v1 14a99fe6, 2026-12-18; Kevin: "Might we have depths
# cached somewhere? We should allow them."). New LAST args `bathy` (SpatRaster or path) and `bathy_cache_dir` on habitat_point_zones()
# and flag_habitat_inconsistencies(); an ocean point without depth is "marine_depth_unknown" (was "marine_shallow"). Every test
# mocks marmap::getNOAA.bathy: no network. Geography = helper-zones_fixture.R (square island; P4 -50 m, P5 -800 m, P6 -5000 m).

.bz_raster <- function() {   # the fixture's bathymetry as a terra SpatRaster (same values as .zfix_bathy())
  testthat::skip_if_not_installed("terra")
  terra::rast(marmap::as.raster(.zfix_bathy()))
}
.bz_dead_download <- function(env = parent.frame())
  testthat::local_mocked_bindings(getNOAA.bathy = function(...) stop("network called"), .package = "marmap", .env = env)
.bz_sea <- function(z) z[order(z$decimalLongitude), ][4:6, ]   # P4-P6: the open-ocean points

test_that("T-a bathy = SpatRaster: zones from the raster, the download is NEVER called", {
  .zfix_mock(); .bz_dead_download()
  z <- habitat_point_zones(.zfix_points(), verbose = FALSE, bathy = .bz_raster())
  s <- .bz_sea(z)
  expect_identical(s$physical_zone, c("marine_shallow", "marine_deep", "marine_abyssal"))
  expect_equal(s$elevation_m, c(-50, -800, -5000))
  expect_identical(attr(z, "n_depth_unknown"), 0L)
})

test_that("T-b bathy = a GeoTIFF path gives the same zones; no download", {
  .zfix_mock(); .bz_dead_download()
  f <- tempfile(fileext = ".tif"); terra::writeRaster(.bz_raster(), f)
  z1 <- habitat_point_zones(.zfix_points(), verbose = FALSE, bathy = f)
  z2 <- habitat_point_zones(.zfix_points(), verbose = FALSE, bathy = .bz_raster())
  expect_identical(z1$physical_zone, z2$physical_zone); expect_equal(z1$elevation_m, z2$elevation_m)
})

test_that("T-c bathy_cache_dir: one download, then cache hits (same box, a box inside it); a box outside downloads again", {
  .zfix_mock()
  n <- 0L
  local_mocked_bindings(getNOAA.bathy = function(...) { n <<- n + 1L; .zfix_bathy() }, .package = "marmap")
  d <- file.path(tempfile(), "bathy_cache")
  z1 <- habitat_point_zones(.zfix_points(), verbose = FALSE, bathy_cache_dir = d)
  expect_identical(n, 1L)
  expect_length(list.files(d, pattern = "^bathy_r4_.*[.]tif$"), 1L)
  expect_message(z2 <- habitat_point_zones(.zfix_points(), verbose = TRUE, bathy_cache_dir = d), "from cache")
  expect_identical(n, 1L); expect_identical(z2$physical_zone, z1$physical_zone); expect_equal(z2$elevation_m, z1$elevation_m)
  inner <- .zfix_points()[4:5, ]                                            # a smaller box inside the cached one
  z3 <- habitat_point_zones(inner, verbose = FALSE, bathy_cache_dir = d)
  expect_identical(n, 1L)
  expect_identical(z3$physical_zone[order(z3$decimalLongitude)], c("marine_shallow", "marine_deep"))
  far <- data.frame(decimalLongitude = -130, decimalLatitude = 10)          # outside the cached extent
  suppressWarnings(habitat_point_zones(far, verbose = FALSE, bathy_cache_dir = d))
  expect_identical(n, 2L)
})

test_that("T-d a failed download writes nothing to the cache; ocean points become marine_depth_unknown, with a warning and a count", {
  .zfix_mock(); .bz_dead_download()
  d <- file.path(tempfile(), "bathy_cache")
  expect_warning(z <- habitat_point_zones(.zfix_points(), verbose = FALSE, bathy_cache_dir = d), "bathymetry")
  expect_length(list.files(d, pattern = "[.]tif$"), 0L)
  expect_identical(.bz_sea(z)$physical_zone, rep("marine_depth_unknown", 3L))
  expect_identical(attr(z, "n_depth_unknown"), 3L)
  expect_false(any(z$physical_zone[z$in_land | z$in_coastal_buffer] == "marine_depth_unknown"))   # land / band: unchanged
})

test_that("T-d2 points outside a given bathy's extent are marine_depth_unknown and counted (no download)", {
  .zfix_mock(); .bz_dead_download()
  r <- terra::crop(.bz_raster(), terra::ext(-141, -138.3, 19, 22))         # P6 (-137.9) falls outside
  z <- habitat_point_zones(.zfix_points(), verbose = FALSE, bathy = r)
  expect_identical(.bz_sea(z)$physical_zone, c("marine_shallow", "marine_deep", "marine_depth_unknown"))
  expect_identical(attr(z, "n_depth_unknown"), 1L)
})

test_that("T-e consumers: flat flags unchanged at a depth-unknown point; no geography marine.deep; tree depth check skipped", {
  .zfix_mock(); .bz_dead_download()
  occ <- .zfix_points()[c(4, 6), ]; occ$main_habitat <- c("Terrestrial", "Marine")
  f <- suppressWarnings(flag_habitat_inconsistencies(occ, verbose = FALSE))
  expect_identical(f$physical_zone, rep("marine_depth_unknown", 2L))
  expect_identical(f$spatial_flag, c("unlikely", "likely"))                # terrestrial at sea / marine at sea, as before
  # tree flagger: a deep-water habitat at a depth-unknown point is NOT flagged (no depth evidence either way)
  occ2 <- .zfix_points()[6, ]; occ2$main_habitat <- "marine.deep.water"
  f2 <- suppressWarnings(flag_habitat_inconsistencies(occ2, verbose = FALSE, habitat_tree = default_habitat_tree))
  expect_identical(f2$spatial_flag, "likely")
  # admissibility: marine nodes are admissible at a depth-unknown point, inland realms are not; "zone:marine_deep" does not match
  tr <- as_habitat_tree(default_habitat_tree)
  expect_true(TaxaHabitat:::.tree_node_admissible(tr, "marine.shallow", "marine_depth_unknown"))
  expect_false(TaxaHabitat:::.tree_node_admissible(tr, "freshwater.lentic", "marine_depth_unknown"))
  expect_false(TaxaHabitat:::.tree_rule_matches("zone:marine_deep", "marine_depth_unknown"))
  expect_true("marine_depth_unknown" %in% TaxaHabitat:::.TREE_ZONES)
})

test_that("T-f refusals: multi-layer, projected, non-raster bathy; bathy with precomputed zones", {
  .zfix_mock(); .bz_dead_download()
  r <- .bz_raster()
  expect_error(habitat_point_zones(.zfix_points(), verbose = FALSE, bathy = c(r, r)), "one layer")
  expect_error(habitat_point_zones(.zfix_points(), verbose = FALSE, bathy = terra::project(r, "EPSG:3857")), "longitude/latitude")
  expect_error(habitat_point_zones(.zfix_points(), verbose = FALSE, bathy = data.frame(x = 1)), "SpatRaster or a file path")
  z <- suppressWarnings(habitat_point_zones(.zfix_points(), verbose = FALSE))
  expect_error(flag_habitat_inconsistencies(.zfix_points(), verbose = FALSE, zones = z, bathy = r), "already computed")
  expect_error(flag_habitat_inconsistencies(.zfix_points(), verbose = FALSE, zones = z, bathy_cache_dir = tempdir()), "already computed")
})

test_that("bathy and bathy_cache_dir are the LAST formals of both functions", {
  expect_identical(utils::tail(names(formals(habitat_point_zones)), 2L), c("bathy", "bathy_cache_dir"))
  expect_identical(utils::tail(names(formals(flag_habitat_inconsistencies)), 4L), c("zones", "habitat_tree", "bathy", "bathy_cache_dir"))
})

# --- Cache covering with NOAA's cell snapping (defect 12-18: gate T1 r1 re-downloaded twice for a box its cached tile was named for).
# NOAA snaps the returned raster to its cell grid, sometimes INWARD by < 1 cell, so "raster extent covers the request" fails for a tile
# requested for that very box. Covering is: the box in the cached FILE NAME covers the request, OR (any cached file) the raster extent
# covers it within one cell. The request box for .zfix_points() is lon -140.00..-137.40, lat 20.00..21.00 (point range +/- 0.5 deg).
.bz_cache_tile <- function(d, name_box, ext_box) {   # write a fixture tile cropped to ext_box (lon/lat), named bathy_r4_<name_box>.tif
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  r <- terra::crop(.bz_raster(), terra::ext(ext_box))
  f <- file.path(d, if (is.character(name_box)) name_box else sprintf("bathy_r4_%.2f_%.2f_%.2f_%.2f.tif", name_box[1], name_box[2], name_box[3], name_box[4]))
  terra::writeRaster(r, f); f
}
test_that("T-g a cached tile NAMED for a covering box but snapped inward by half a cell is a cache HIT (no download)", {
  .zfix_mock(); .bz_dead_download()
  d <- file.path(tempfile(), "bathy_cache")
  # named for lat 20.00..21.01 (not the exact key ...21.00, so the exact-name shortcut cannot hit); raster ymin = 20.025 (0.5 cell inward)
  f <- .bz_cache_tile(d, c(-140, -137.4, 20, 21.01), c(-140.025, -137.375, 20.025, 21.025))
  expect_gt(as.vector(terra::ext(terra::rast(f)))[["ymin"]], 20)                        # the fixture really is snapped inward
  expect_message(z <- habitat_point_zones(.zfix_points(), verbose = TRUE, bathy_cache_dir = d), "from cache")
  expect_identical(.bz_sea(z)$physical_zone, c("marine_shallow", "marine_deep", "marine_abyssal"))
  expect_length(list.files(d, pattern = "[.]tif$"), 1L)                     # nothing new written
})
test_that("T-g2 a cached tile with a non-standard name, snapped inward by half a cell, is a HIT within one cell (no download)", {
  .zfix_mock(); .bz_dead_download()
  d <- file.path(tempfile(), "bathy_cache")
  .bz_cache_tile(d, "bathy_r4_userfile.tif", c(-140.025, -137.375, 20.025, 21.025))
  expect_message(habitat_point_zones(.zfix_points(), verbose = TRUE, bathy_cache_dir = d), "from cache")
})
test_that("T-h a cached tile short by 2 cells (name AND extent) is a MISS: the download is called", {
  .zfix_mock()
  n <- 0L
  local_mocked_bindings(getNOAA.bathy = function(...) { n <<- n + 1L; .zfix_bathy() }, .package = "marmap")
  d <- file.path(tempfile(), "bathy_cache")
  .bz_cache_tile(d, c(-140, -137.4, 20.1, 21.01), c(-140.025, -137.375, 20.1, 21.025))
  habitat_point_zones(.zfix_points(), verbose = FALSE, bathy_cache_dir = d)
  expect_identical(n, 1L)
})

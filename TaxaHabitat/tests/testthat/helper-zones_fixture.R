# Offline geography for habitat_point_zones() / flag_habitat_inconsistencies() tests (SPEC_habitat_tree_v1.1 step 2). Both call
# Natural Earth (rnaturalearth::ne_countries, ne_coastline) and NOAA GEBCO (marmap::getNOAA.bathy) on every run; these mocks replace
# them with a synthetic world in the open Pacific: one square island, lon -140..-139, lat 20..21, its boundary as the coastline, and a
# bathymetry grid stepping offshore: land +100 m; -139 < lon <= -138.6: -50 m; <= -138.1: -800 m; beyond: -5000 m.
.zfix_square <- function() sf::st_polygon(list(rbind(c(-140, 20), c(-139, 20), c(-139, 21), c(-140, 21), c(-140, 20))))
.zfix_land <- function(...) sf::st_sf(name = "Squareland", geometry = sf::st_sfc(.zfix_square(), crs = 4326))
.zfix_coast <- function(...) sf::st_sf(name = "Squareland coast",
                                       geometry = sf::st_sfc(sf::st_linestring(.zfix_square()[[1]]), crs = 4326))
.zfix_bathy <- function(...) {
  g <- expand.grid(lon = seq(-141, -137, by = 0.05), lat = seq(19, 22, by = 0.05))
  g$depth <- ifelse(g$lon <= -139 & g$lat >= 20 & g$lat <= 21, 100,
                    ifelse(g$lon <= -138.6, -50, ifelse(g$lon <= -138.1, -800, -5000)))
  marmap::as.bathy(g)
}
# P1 inland centre; P2 on land 0.3 km from the east shore; P3 at sea 0.5 km off it; P4 20 km off (-50 m); P5 60 km off (-800 m);
# P6 110 km off (-5000 m)
.zfix_points <- function() data.frame(
  point = paste0("P", 1:6),
  decimalLongitude = c(-139.5, -139.003, -138.995, -138.8, -138.4, -137.9),
  decimalLatitude = rep(20.5, 6),
  main_habitat = c("Terrestrial", "Marine", "Marine", "Marine", "Marine", "Marine"),
  stringsAsFactors = FALSE)
# the PIN fixture: every flag path the flagger has today (flag_habitat_inconsistencies.R l.588-662 at a9881d36), run with
# marine_questionable_km = 0.4 so the marine coastal-buffer path is exercised both ways. Points reuse the 6 locations above; the flagger
# keys points by (lon, lat, habitat) but joins its flags back by (lon, lat) ONLY (l.698-701 at a9881d36), so a location carrying two
# habitats multiplies rows (r2 pin: 13 -> 29). Each case therefore gets its OWN location: the same longitude (same zone and distance)
# at its own latitude (0.002 deg = 222 m apart, all inside the island's 20-21 band).
.zfix_flag_points <- function() {
  p <- .zfix_points(); at <- function(id) p[p$point == id, c("decimalLongitude", "decimalLatitude")]
  k <- 0L
  row <- function(case, id, hab) { x <- at(id); k <<- k + 1L
    data.frame(case = case, decimalLongitude = x$decimalLongitude, decimalLatitude = x$decimalLatitude + 0.002 * k,
               main_habitat = hab, stringsAsFactors = FALSE) }
  out <- rbind(
    row("terrestrial_on_land_likely",        "P1", "Terrestrial"),
    row("marine_inland_unlikely",            "P1", "Marine"),
    row("marine_coastal_0.31km_questionable", "P2", "Marine"),
    row("marine_coastal_0.52km_likely",      "P3", "Marine"),
    row("terrestrial_coastal_questionable",  "P2", "Terrestrial"),
    row("terrestrial_at_sea_unlikely",       "P4", "Terrestrial"),
    row("freshwater_at_sea_likely_unverified", "P4", "Freshwater"),
    row("marine_shelf_likely",               "P4", "Marine"),
    row("marine_deep_likely_zone_in_reason", "P5", "Marine"),
    row("marine_abyssal_likely",             "P6", "Marine"),
    row("unknown_habitat_skipped",           "P4", "Moon dust"),
    row("uncertain_not_validated",           "P5", "Uncertain"))
  rbind(out, data.frame(case = "missing_coordinates", decimalLongitude = NA_real_, decimalLatitude = 20.5, main_habitat = "Marine",
                        stringsAsFactors = FALSE))
}
# install the mocks for the calling test (testthat 3e: local to the caller's frame)
.zfix_mock <- function(env = parent.frame()) {
  testthat::skip_if_not_installed("sf"); testthat::skip_if_not_installed("marmap"); testthat::skip_if_not_installed("rnaturalearth")
  testthat::local_mocked_bindings(ne_countries = .zfix_land, ne_coastline = .zfix_coast, .package = "rnaturalearth", .env = env)
  testthat::local_mocked_bindings(getNOAA.bathy = function(...) .zfix_bathy(), .package = "marmap", .env = env)
}
.zfix_mock_dead <- function(env = parent.frame()) {   # any geography call fails the test (used with zones = precomputed)
  testthat::local_mocked_bindings(ne_countries = function(...) stop("geography called"), ne_coastline = function(...) stop("geography called"),
                                  .package = "rnaturalearth", .env = env)
  testthat::local_mocked_bindings(getNOAA.bathy = function(...) stop("geography called"), .package = "marmap", .env = env)
}

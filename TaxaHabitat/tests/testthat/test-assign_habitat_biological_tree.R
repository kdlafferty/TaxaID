# assign_habitat_biological() with a habitat tree (SPEC_habitat_tree_v1.1 step 6, §3, §1.4, §7 plants). New args LAST:
# `habitat_tree = NULL, zones = NULL`. habitats_df holds ABSOLUTE node ratings (build_habitat_lookup(habitat_tree =)). Per point, one
# `threshold` at every level: level 1 = realm proportions over the species present, argmax restricted to the realms GEOGRAPHY admits
# (inland -> not marine-realm; ocean outside the coastal band -> marine-realm only; a node's admissible_zones narrows this, e.g.
# estuarine = coastal; coastal band or no zone -> all). NO renormalisation: inadmissible realms keep their share in the denominator;
# habitat_conflict TRUE when an inadmissible realm held >= threshold. Below threshold ->
# "Uncertain", habitat_level 0. Deeper: a child whose point_rule names the point's zone ("zone:marine_deep" matches marine_deep and
# marine_abyssal: deeper than 200 m) is taken by geography (habitat_source "geography"; habitat_conflict TRUE when the assemblage puts
# >= threshold of the parent on another child); otherwise the conditional proportions among the children (child sum / parent sum over
# the species present) resolve the child with max >= threshold, else the point stops at the parent. GEBCO never decides nearshore depth:
# within the band the assemblage decides. One matched species -> habitat_source "single_species". zones = NULL -> assemblage only.
# Output (one row per occurrence, as today): main_habitat (deepest node id), habitat_path ("a > a.b > a.b.c"), habitat_level,
# habitat_source, habitat_conflict, n_species_at_point, main_habitat_prop / main_habitat_breadth at the resolved level, habitat_best_guess;
# attribute habitat_proportions = point id + every node + Other, as shares of the point's total weight.
# Without a tree: identical() to the pre-change function (fixtures/assign_flat_pin_step6.rds, recorded at 79fa86b9).
.tips6 <- function() { t <- default_habitat_tree; t$node_id[!t$node_id %in% t$parent_id] }
# one species row: tip ratings given, every internal node = sum of its descendant tips, Other_weight = 1 - sum
.sp6 <- function(name, ..., other = 0, guess = "") {
  t <- default_habitat_tree; v <- c(...); stopifnot(all(names(v) %in% .tips6()))
  tipv <- stats::setNames(numeric(length(.tips6())), .tips6()); tipv[names(v)] <- v
  node <- vapply(t$node_id, function(n) sum(tipv[startsWith(names(tipv), paste0(n, ".")) | names(tipv) == n]), 0)
  out <- data.frame(taxon_name = name, t(node), check.names = FALSE, stringsAsFactors = FALSE)
  out$Other_weight <- other; out$habitat_best_guess <- guess; out
}
.zone6 <- function(pts) data.frame(               # a zones table as habitat_point_zones() returns it, one row per point
  decimalLongitude = pts$lon, decimalLatitude = pts$lat, in_land = pts$zone == "inland", in_coastal_buffer = pts$zone == "coastal",
  dist_to_coast_km = pts$km, elevation_m = pts$elev, physical_zone = pts$zone, stringsAsFactors = FALSE)
.occ6 <- function(point, taxa, lon, lat) data.frame(point_id = point, taxon_name = taxa, decimalLongitude = lon, decimalLatitude = lat,
                                                     stringsAsFactors = FALSE)
.pt6 <- function(r, id) r[match(id, r$point_id), , drop = FALSE]
.run6 <- function(occ, hab, zones = NULL, threshold = 0.5) suppressMessages(assign_habitat_biological(
  occ, hab, threshold = threshold, habitat_tree = default_habitat_tree, zones = zones))

test_that("(1) MUGU reproduction: estuarine 0.3 / marine.shallow 0.6 / freshwater.lotic 0.1 -> the tree labels marine.shallow (the flat compound said 'Site')", {
  sp <- paste("Mix", 1:6)
  hab <- do.call(rbind, lapply(sp, .sp6, estuarine.shallow.water = 0.3, marine.shallow.hard = 0.2, marine.shallow.soft = 0.2,
                               marine.shallow.water = 0.2, freshwater.lotic = 0.1))
  occ <- .occ6("M1", sp, -119.0, 34.0)
  z <- .zone6(data.frame(lon = -119.0, lat = 34.0, zone = "coastal", km = 0.3, elev = -2))
  p <- .pt6(.run6(occ, hab, z), "M1")
  expect_identical(p$main_habitat, "marine.shallow")
  expect_identical(p$habitat_path, "marine > marine.shallow")
  expect_identical(p$habitat_level, 2L); expect_identical(p$habitat_source, "consensus"); expect_identical(p$n_species_at_point, 6L)
  expect_equal(p$main_habitat_prop, 1)                                     # conditional within marine
  # the flat compound the Mugu driver used: one 'Site' column carrying the three parts' sum wins outright
  flat <- data.frame(taxon_name = sp, Site = 1, Pelagic = 0, Other_weight = 0, habitat_best_guess = "", stringsAsFactors = FALSE)
  expect_identical(unique(suppressMessages(assign_habitat_biological(occ, flat, threshold = 0.5))$main_habitat), "Site")
})

test_that("(2) KELP FOREST 500 m offshore inside the coastal band, GEBCO -8 m -> marine.shallow.hard by consensus, NOT intertidal", {
  sp <- paste("Kelp", 1:8)
  hab <- do.call(rbind, lapply(sp, .sp6, marine.shallow.hard = 0.7, marine.shallow.soft = 0.1, marine.shallow.water = 0.1,
                               marine.intertidal.hard = 0.05, marine.intertidal.soft = 0.05))
  z <- .zone6(data.frame(lon = -119.5, lat = 34.4, zone = "coastal", km = 0.5, elev = -8))
  p <- .pt6(.run6(.occ6("K1", sp, -119.5, 34.4), hab, z), "K1")
  expect_identical(p$main_habitat, "marine.shallow.hard")
  expect_identical(p$habitat_path, "marine > marine.shallow > marine.shallow.hard")
  expect_identical(p$habitat_level, 3L); expect_identical(p$habitat_source, "consensus"); expect_false(p$habitat_conflict)
  expect_equal(p$main_habitat_prop, 0.7 / 0.9)
})

test_that("(3) DEEP OFFSHORE: species rate marine.deep 0, point at -800 m outside the band -> marine.deep by geography, conflict marked", {
  sp <- paste("Pelagic", 1:3)
  hab <- do.call(rbind, lapply(sp, .sp6, marine.shallow.water = 1))
  z <- .zone6(data.frame(lon = -121, lat = 33, zone = "marine_deep", km = 60, elev = -800))
  p <- .pt6(.run6(.occ6("D1", sp, -121, 33), hab, z), "D1")
  expect_identical(p$main_habitat, "marine.deep")
  expect_identical(p$habitat_source, "geography"); expect_identical(p$habitat_level, 2L)
  expect_true(p$habitat_conflict)                                          # the assemblage said shallow (1.0 >= 0.5)
  z$physical_zone <- "marine_abyssal"                                      # "deep" = deeper than 200 m: abyssal too
  expect_identical(.pt6(.run6(.occ6("D1", sp, -121, 33), hab, z), "D1")$main_habitat, "marine.deep")
})

test_that("(4) one-species point -> that species' own path, habitat_source single_species, n_species_at_point 1", {
  hab <- .sp6("Lone kelp fish", marine.shallow.hard = 0.9, marine.shallow.soft = 0.1)
  z <- .zone6(data.frame(lon = -119.6, lat = 34.4, zone = "coastal", km = 0.2, elev = -5))
  p <- .pt6(.run6(.occ6("S1", "Lone kelp fish", -119.6, 34.4), hab, z), "S1")
  expect_identical(p$main_habitat, "marine.shallow.hard")
  expect_identical(p$habitat_source, "single_species"); expect_identical(p$n_species_at_point, 1L)
})

test_that("(5) conditional 0.45 / 0.40 / 0.15 at threshold 0.5 -> label = the realm, habitat_level 1, NOT Uncertain", {
  sp <- paste("Spread", 1:2)
  hab <- do.call(rbind, lapply(sp, .sp6, marine.intertidal.hard = 0.45, marine.shallow.hard = 0.40, marine.deep.bottom = 0.15))
  z <- .zone6(data.frame(lon = -119.7, lat = 34.4, zone = "coastal", km = 0.4, elev = -3))
  p <- .pt6(.run6(.occ6("C1", sp, -119.7, 34.4), hab, z), "C1")
  expect_identical(p$main_habitat, "marine"); expect_identical(p$habitat_level, 1L); expect_identical(p$habitat_path, "marine")
  expect_equal(p$main_habitat_prop, 1)
})

test_that("(6) inland point with an all-marine assemblage -> Uncertain, habitat_level 0 (marine is not admissible inland)", {
  sp <- paste("Reef", 1:3)
  hab <- do.call(rbind, lapply(sp, .sp6, marine.shallow.hard = 1))
  z <- .zone6(data.frame(lon = -118, lat = 35, zone = "inland", km = 40, elev = 300))
  p <- .pt6(.run6(.occ6("I1", sp, -118, 35), hab, z), "I1")
  expect_identical(p$main_habitat, "Uncertain"); expect_identical(p$habitat_level, 0L)
  expect_true(p$habitat_conflict)                                  # marine (1.0, inadmissible inland) held >= threshold
  # the same assemblage in the open ocean outside the band: marine admitted; with no zones at all: assemblage only
  z2 <- .zone6(data.frame(lon = -118, lat = 35, zone = "marine_shallow", km = 20, elev = -50))
  expect_identical(.pt6(.run6(.occ6("I1", sp, -118, 35), hab, z2), "I1")$main_habitat, "marine.shallow.hard")
  expect_identical(.pt6(.run6(.occ6("I1", sp, -118, 35), hab, NULL), "I1")$main_habitat, "marine.shallow.hard")
})

test_that("zones = NULL: assemblage only (no geography label); the pelagic set resolves to marine.shallow.water by consensus", {
  sp <- paste("Pelagic", 1:3)
  hab <- do.call(rbind, lapply(sp, .sp6, marine.shallow.water = 1))
  p <- .pt6(.run6(.occ6("D1", sp, -121, 33), hab, NULL), "D1")
  expect_identical(p$main_habitat, "marine.shallow.water"); expect_identical(p$habitat_source, "consensus")
  expect_false(p$habitat_conflict)
})

test_that("habitat_proportions with a tree: one row per point, every node + Other as shares of the point's total", {
  sp <- paste("Mix", 1:2)
  hab <- rbind(.sp6(sp[1], marine.shallow.hard = 1), .sp6(sp[2], freshwater.lotic = 0.5, other = 0.5, guess = "cave"))
  r <- .run6(.occ6("P1", sp, -119, 34), hab, NULL)
  hp <- attr(r, "habitat_proportions")
  expect_identical(nrow(hp), 1L)
  expect_true(all(c("point_id", default_habitat_tree$node_id, "Other") %in% names(hp)))
  expect_equal(c(hp$marine, hp$marine.shallow.hard, hp$freshwater, hp$Other), c(0.5, 0.5, 0.25, 0.25))
})

test_that("new formals LAST; without a tree the output is identical() to the pre-change function (flat pin, every flat path)", {
  expect_identical(utils::tail(names(formals(assign_habitat_biological)), 2L), c("habitat_tree", "zones"))
  pin <- readRDS(testthat::test_path("fixtures", "assign_flat_pin_step6.rds"))
  for (nm in names(pin$calls)) {
    a <- pin$calls[[nm]]
    got <- suppressMessages(suppressWarnings(do.call(assign_habitat_biological, c(list(pin$occ, pin$hab), a))))
    # identical() except double values, which agree to 1e-12 (helper-portable_pins.R): the pin was written on arm64
    # macOS and differs from x86_64 Linux in the last ulp (CI PR #107)
    expect_same_output(got, pin$out[[nm]], info = nm)
  }
  expect_pin_comparison_not_blind(pin$out[[1L]])
})

test_that("(7) ESTUARINE at an OCEAN point (admissible_zones = coastal): NO renormalisation -> Uncertain + habitat_conflict, never estuarine", {
  sp <- paste("Bay", 1:4)
  hab <- do.call(rbind, lapply(sp, .sp6, estuarine.shallow.soft = 0.7, marine.shallow.soft = 0.3))
  z <- .zone6(data.frame(lon = -120.5, lat = 34.0, zone = "marine_shallow", km = 15, elev = -40))
  p <- .pt6(.run6(.occ6("E1", sp, -120.5, 34.0), hab, z), "E1")
  expect_false(startsWith(p$main_habitat, "estuarine"))
  # the inadmissible realm keeps its share in the denominator: marine 0.3 < 0.5 -> Uncertain (a 10% minority must never label a
  # 90%-other point); the reviewer sees the conflict
  expect_identical(p$main_habitat, "Uncertain"); expect_identical(p$habitat_level, 0L)
  expect_true(p$habitat_conflict)                                  # an inadmissible realm held >= threshold (0.7)
  # inside the coastal band estuarine is admissible and wins
  z$physical_zone <- "coastal"
  expect_identical(.pt6(.run6(.occ6("E1", sp, -120.5, 34.0), hab, z), "E1")$main_habitat, "estuarine.shallow.soft")
})

test_that("single species AND geography at some level -> habitat_source 'single_species+geography' (the deep-zone label is not hidden)", {
  hab <- .sp6("Lone pelagic", marine.shallow.water = 1)
  z <- .zone6(data.frame(lon = -121, lat = 33, zone = "marine_deep", km = 60, elev = -800))
  p <- .pt6(.run6(.occ6("G1", "Lone pelagic", -121, 33), hab, z), "G1")
  expect_identical(p$main_habitat, "marine.deep")
  expect_identical(p$habitat_source, "single_species+geography"); expect_identical(p$n_species_at_point, 1L)
  expect_true(p$habitat_conflict)
  # the same species inside the coastal band: no geography -> plain single_species
  z$physical_zone <- "coastal"
  expect_identical(.pt6(.run6(.occ6("G1", "Lone pelagic", -121, 33), hab, z), "G1")$habitat_source, "single_species")
})

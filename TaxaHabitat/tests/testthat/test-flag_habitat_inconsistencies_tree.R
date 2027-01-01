# flag_habitat_inconsistencies() with a habitat tree (SPEC_habitat_tree_v1.1 step 3, §4.1 vii; item 8) and the (lon, lat, habitat)
# join fix. New args LAST: `habitat_tree = NULL` (after `zones`). With a tree, a point's main_habitat is a node id and its REALM comes
# from the tree (no name matching). Depth check is FLAG-ONLY: a resolved marine.deep* node at a coastal/marine_shallow point, or a
# *.intertidal* / estuarine* node at a marine_deep point -> "questionable", never "unlikely". Freshwater in water is REPORT-ONLY: a
# freshwater-realm point in an ocean zone stays "likely" and is counted in the verification message. The join fix: flags are joined
# back by (lon, lat, habitat), so two habitats at one location keep one row each with their own flags. Offline (helper-zones_fixture.R).
.at <- function(id, hab, k = 0) { p <- .zfix_points(); x <- p[p$point == id, ]
  data.frame(decimalLongitude = x$decimalLongitude, decimalLatitude = x$decimalLatitude + 0.002 * k, main_habitat = hab, stringsAsFactors = FALSE) }
.flag <- function(occ, ...) suppressWarnings(flag_habitat_inconsistencies(occ, verbose = FALSE, ...))

test_that("JOIN FIX (planted): two habitats at ONE location -> one row each, each with its own flag", {
  .zfix_mock()
  occ <- rbind(.at("P1", "Marine"), .at("P1", "Terrestrial"), .at("P1", "Marine"))   # inland: marine unlikely, terrestrial likely
  f <- .flag(occ)
  expect_identical(nrow(f), 3L)
  expect_identical(f$spatial_flag, c("unlikely", "likely", "unlikely"))
  expect_identical(f$main_habitat, occ$main_habitat)                                  # input order kept
})

test_that("tree realm replaces name matching: a node whose NAME matches the marine pattern (kelp) but realm terrestrial is judged terrestrial", {
  .zfix_mock()
  tr <- habitat_tree(data.frame(
    node_id = c("land", "sea", "land.kelp", "land.forest"), parent_id = c(NA, NA, "land", "land"),
    label = c("Land", "Sea", "Kelp wrack (beach)", "Forest"), definition = c("Land", "Sea", "Stranded kelp above the tide", "Forest"),
    realm = c("terrestrial", "marine", "terrestrial", "terrestrial"), stringsAsFactors = FALSE))
  occ <- rbind(.at("P1", "land.kelp", 1), .at("P4", "land.kelp", 2), .at("P1", "sea", 3))
  f <- .flag(occ, habitat_tree = tr)
  expect_identical(f$spatial_flag, c("likely", "unlikely", "unlikely"))   # wrack inland ok; wrack at sea; sea inland
  # without the tree, the name rule (.marine_name_pattern matches "kelp") reads it as MARINE and flags the inland point unlikely
  expect_identical(.flag(occ[1, ])$spatial_flag, "unlikely")
})

test_that("default tree: estuarine nodes are marine (Q3); terrestrial at sea and marine inland are unlikely; freshwater inland likely", {
  .zfix_mock()
  occ <- rbind(.at("P1", "estuarine.shallow.soft", 1), .at("P4", "terrestrial.forest", 2), .at("P1", "freshwater.lotic", 3),
               .at("P4", "marine.shallow.hard", 4))
  f <- .flag(occ, habitat_tree = default_habitat_tree)
  expect_identical(f$spatial_flag, c("unlikely", "unlikely", "likely", "likely"))
})

test_that("DEPTH flag-only: marine.deep* at coastal / shelf, and intertidal or estuarine at marine_deep OR abyssal -> questionable, never unlikely", {
  .zfix_mock()
  occ <- rbind(.at("P4", "marine.deep.bottom", 1), .at("P3", "marine.deep.water", 2), .at("P5", "marine.intertidal.hard", 3),
               .at("P5", "estuarine.shallow.soft", 4), .at("P5", "marine.deep.bottom", 5), .at("P4", "marine.intertidal.soft", 6),
               .at("P6", "marine.intertidal.hard", 7))                                 # "deep" = > 200 m: abyssal too
  f <- .flag(occ, habitat_tree = default_habitat_tree)
  expect_identical(f$spatial_flag, c("questionable", "questionable", "questionable", "questionable", "likely", "likely", "questionable"))
  expect_true(all(grepl("depth", f$spatial_flag_reason[1:4], ignore.case = TRUE)))
  expect_false(any(f$spatial_flag == "unlikely"))
})

test_that("FRESHWATER in water is report-only: likely, and counted in the verification message", {
  .zfix_mock()
  occ <- rbind(.at("P4", "freshwater.lentic", 1), .at("P6", "freshwater.lotic", 2), .at("P1", "freshwater.lotic", 3))
  msgs <- character(0)
  f <- withCallingHandlers(suppressWarnings(flag_habitat_inconsistencies(occ, verbose = TRUE, habitat_tree = default_habitat_tree)),
                           message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_identical(f$spatial_flag, c("likely", "likely", "likely"))
  expect_true(any(grepl("2 freshwater", msgs) & grepl("ocean|sea", msgs)))
})

test_that("with a tree: a node not in the tree is skipped (likely, named); Uncertain and NA coordinates are not validated", {
  .zfix_mock()
  occ <- rbind(.at("P4", "marine.reef", 1), .at("P4", "Uncertain", 2))
  occ <- rbind(occ, data.frame(decimalLongitude = NA_real_, decimalLatitude = 20.5, main_habitat = "marine", stringsAsFactors = FALSE))
  f <- .flag(occ, habitat_tree = default_habitat_tree)
  expect_identical(f$spatial_flag, c("likely", "likely", "likely"))
  expect_match(f$spatial_flag_reason[1], "marine.reef.*not.*tree")
  expect_match(f$spatial_flag_reason[2], "uncertain", ignore.case = TRUE)
  expect_match(f$spatial_flag_reason[3], "missing coordinates")
})

test_that("habitat_tree follows zones (then the bathy args, 12-18); a flat scheme converts with as_habitat_tree(); without a tree the habitat_scheme path is unchanged", {
  fm <- names(formals(flag_habitat_inconsistencies))
  expect_identical(utils::tail(fm, 4L), c("zones", "habitat_tree", "bathy", "bathy_cache_dir"))
  .zfix_mock()
  pin <- readRDS(testthat::test_path("fixtures", "flagger_pin_step2.rds"))
  f <- suppressWarnings(flag_habitat_inconsistencies(.zfix_flag_points(), verbose = FALSE, marine_questionable_km = 0.4))
  expect_identical(f[, names(pin), drop = FALSE], pin)
})

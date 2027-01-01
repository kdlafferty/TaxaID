# consensus_habitat() and resolve_habitat_by_geography() with a habitat tree (SPEC_habitat_tree_v1.1 step 6c, §4.1 vi, §3 item 6).
# consensus_habitat(..., habitat_tree = NULL, zones = NULL) (new args LAST): the same deepest-resolved-level rule as
# assign_habitat_biological(habitat_tree =) over the whole assemblage (each taxon once) at one site; zones is a one-row
# habitat_point_zones() table for the site (or NULL: assemblage only). main_habitat stays NA (never "Uncertain") below threshold,
# as the flat function documents; adds habitat_path, habitat_level, habitat_conflict. resolve_habitat_by_geography(..., habitat_tree =
# NULL): with a tree it returns occurrence_data unchanged, with a message (the tree rule already uses geography). Offline.
.sp6c <- function(name, ...) {
  t <- default_habitat_tree; tips <- t$node_id[!t$node_id %in% t$parent_id]; v <- c(...)
  tipv <- stats::setNames(numeric(length(tips)), tips); tipv[names(v)] <- v
  node <- vapply(t$node_id, function(n) sum(tipv[startsWith(names(tipv), paste0(n, ".")) | names(tipv) == n]), 0)
  out <- data.frame(taxon_name = name, t(node), check.names = FALSE, stringsAsFactors = FALSE)
  out$Other_weight <- 1 - sum(v); out$habitat_best_guess <- ""; out
}
.z6c <- function(zone) data.frame(decimalLongitude = -119, decimalLatitude = 34, in_land = zone == "inland",
                                  in_coastal_buffer = zone == "coastal", dist_to_coast_km = 1, elevation_m = -5,
                                  physical_zone = zone, stringsAsFactors = FALSE)
.ch <- function(...) suppressMessages(consensus_habitat(..., habitat_tree = default_habitat_tree))

test_that("tree consensus: the deepest resolved node over the assemblage; path, level; zones = NULL is assemblage only", {
  hab <- do.call(rbind, lapply(paste("Kelp", 1:4), .sp6c, marine.shallow.hard = 0.8, marine.shallow.soft = 0.2))
  r <- .ch(hab, threshold = 0.5)
  expect_identical(nrow(r), 1L)
  expect_identical(r$main_habitat, "marine.shallow.hard"); expect_identical(r$habitat_level, 3L)
  expect_identical(r$habitat_path, "marine > marine.shallow > marine.shallow.hard"); expect_false(r$habitat_conflict)
})

test_that("tree consensus: below threshold -> NA (not 'Uncertain'); a zone restricts the realms and can mark a conflict", {
  hab <- do.call(rbind, lapply(paste("Bay", 1:3), .sp6c, estuarine.shallow.soft = 0.7, marine.shallow.soft = 0.3))
  r <- .ch(hab, threshold = 0.5, zones = .z6c("marine_shallow"))      # estuarine is coastal-only: Uncertain at sea -> NA here
  expect_true(is.na(r$main_habitat)); expect_identical(r$habitat_level, 0L); expect_true(r$habitat_conflict)
  expect_identical(.ch(hab, threshold = 0.5, zones = .z6c("coastal"))$main_habitat, "estuarine.shallow.soft")
  expect_error(.ch(hab, threshold = 0.5, zones = rbind(.z6c("coastal"), .z6c("inland"))), "one row|one site")
  expect_identical(utils::tail(names(formals(consensus_habitat)), 2L), c("habitat_tree", "zones"))
})

test_that("resolve_habitat_by_geography(habitat_tree =) returns the input unchanged, with a message; habitat_tree LAST", {
  occ <- data.frame(point_id = "P1", main_habitat = "marine.shallow", decimalLatitude = 34, decimalLongitude = -119,
                    stringsAsFactors = FALSE)
  expect_message(r <- resolve_habitat_by_geography(occ, habitat_tree = default_habitat_tree, verbose = FALSE), "tree")
  expect_identical(r, occ)
  expect_identical(utils::tail(names(formals(resolve_habitat_by_geography)), 1L), "habitat_tree")
})

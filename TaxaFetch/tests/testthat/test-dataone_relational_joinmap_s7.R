# S7 reader piece 2b (12-16, spec §2.2): a user-supplied join_map overrides detection and is validated against the real
# columns (a mismatch stops, naming it); a location table that is not unique on its key collapses to the centroid, with
# the maximum spread recorded. Real PISCO slices + planted cases. Offline.
.csv <- function(f) utils::read.csv(testthat::test_path("fixtures", "dataone", f), colClasses = "character", na.strings = "NA",
                                    check.names = FALSE)
tabs <- list("PISCO kelp forest fish data" = .csv("pisco_fish_head.csv"), "PISCO taxonomic lookup table" = .csv("pisco_taxonomy.csv"),
             "PISCO kelp forest site lookup table" = .csv("pisco_sites_subset.csv"))
jm <- list(observation = "PISCO kelp forest fish data",
           location = list(entity = "PISCO kelp forest site lookup table", by = c(campus = "campus", method = "method",
                                                                                   survey_year = "survey_year", site = "site")),
           code = list(entity = "PISCO taxonomic lookup table", by = c(campus = "campus", classcode = "classcode"),
                       partition = list(column = "sample_type", value = "FISH")),
           event_key = c("site", "year", "month", "day", "zone", "level", "transect"))

test_that("a valid join_map is accepted as given (real PISCO columns)", {
  v <- TaxaFetch:::.rel_check_join_map(jm, tabs)
  expect_identical(v$observation, "PISCO kelp forest fish data")
  expect_identical(v$location$target_cols, c("campus", "method", "survey_year", "site"))
  expect_identical(v$code$partition, list(column = "sample_type", value = "FISH"))
})

test_that("PLANTED mismatches stop, naming what is missing: an entity, an obs column, a target column, a partition value, an event column", {
  bad <- jm; bad$observation <- "no such table"; expect_error(TaxaFetch:::.rel_check_join_map(bad, tabs), "no such table")
  bad <- jm; bad$location$by <- c(campus = "campus", plot = "site"); expect_error(TaxaFetch:::.rel_check_join_map(bad, tabs), "plot")
  bad <- jm; bad$code$by <- c(classcode = "code"); expect_error(TaxaFetch:::.rel_check_join_map(bad, tabs), "code")
  bad <- jm; bad$code$partition$value <- "BIRDS"; expect_error(TaxaFetch:::.rel_check_join_map(bad, tabs), "BIRDS")
  bad <- jm; bad$event_key <- c("site", "quadrat"); expect_error(TaxaFetch:::.rel_check_join_map(bad, tabs), "quadrat")
})

test_that("PLANTED non-unique location key: collapsed to the centroid, the maximum spread recorded", {
  loc <- data.frame(site = c("A", "A", "B"), latitude = c("34.0", "34.002", "35.0"), longitude = c("-120.0", "-120.0", "-121.0"),
                    stringsAsFactors = FALSE)
  out <- TaxaFetch:::.rel_location_collapse(loc, "site", "latitude", "longitude")
  expect_identical(nrow(out$table), 2L)
  expect_equal(as.numeric(out$table$latitude[out$table$site == "A"]), 34.001)
  expect_identical(out$n_keys_collapsed, 1L)
  expect_gt(out$max_spread_km, 0.1); expect_lt(out$max_spread_km, 0.12)  # 0.001 deg lat ~ 0.111 km
  same <- TaxaFetch:::.rel_location_collapse(loc[2:3, ], "site", "latitude", "longitude")
  expect_identical(same$n_keys_collapsed, 0L); expect_identical(same$max_spread_km, 0)
  expect_no_message(TaxaFetch:::.rel_location_collapse(loc, "site", "latitude", "longitude"), class = "taxaid_dataone_location_spread")
})

test_that("PLANTED: a duplicate key ~5 km apart gives ONE classed spread message naming the key; under 1 km gives none", {
  far <- data.frame(site = c("A", "A", "B"), latitude = c("34.0", "34.09", "35.0"), longitude = "-120.0", stringsAsFactors = FALSE)
  m <- expect_message(out <- TaxaFetch:::.rel_location_collapse(far, "site", "latitude", "longitude"),
                      class = "taxaid_dataone_location_spread")
  expect_match(conditionMessage(m), "1 key\\(s\\).*worst: A, 5\\.0 km")
  expect_identical(out$n_keys_over_1km, 1L)
})

test_that("the trimmed PISCO EML has no geographicCoverage: meta$sites is a 0-row data.frame (CN path)", {
  e <- TaxaFetch:::.d1_state; rm(list = ls(e), envir = e); on.exit(rm(list = ls(e), envir = e), add = TRUE)
  eml <- paste(readLines(testthat::test_path("fixtures", "dataone", "pisco_eml_trimmed.xml"), warn = FALSE), collapse = "\n")
  local_mocked_bindings(.d1_get = function(url, ...) list(status = 200L, body = eml))
  meta <- suppressMessages(TaxaFetch:::.parse_eml_metadata("doi:10.6085/AA/PISCO_kelpforest.1.11"))
  expect_s3_class(meta$sites, "data.frame"); expect_identical(nrow(meta$sites), 0L)
})

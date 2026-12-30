# Fake GBIF: species "11" has records at 3, 30 and 300 km; "22" at 60 km;
# every record is inside the polygon. Cumulative facet counts are derived from
# these distances, so the band differencing is checked against known truth.
.fake_records <- data.frame(key = c("11", "11", "11", "11", "22"), d = c(3, 3, 30, 300, 60))

.fake_gbif <- function(urls, max_active = 4L) {
  lapply(urls, function(u) {
    if (grepl("/species/", u)) {
      k <- sub(".*/species/", "", u)
      return(list(species = paste("Species", k), kingdom = "Animalia", phylum = "Chordata",
                  class = "Actinopterygii", order = "O", family = "F", genus = "Species"))
    }
    r <- if (grepl("geoDistance=", u)) {
      e <- as.numeric(sub("km.*", "", sub(".*geoDistance=[^,]+,[^,]+,", "", u)))
      .fake_records[.fake_records$d <= e, ]
    } else {
      .fake_records
    }
    tab <- table(r$key)
    list(count = nrow(r), facets = list(list(field = "SPECIES_KEY", counts = lapply(names(tab), function(k) {
      list(name = k, count = as.integer(tab[[k]]))
    }))))
  })
}

.op_bb <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c") # S6b 6.5: this file's fixtures are GBIF Backbone keys/ids; restored on the
# LAST line (test-zzz_taxonomy_option_unset.R fails if it leaks). Unset, the session taxonomy is the Catalogue of Life.

test_that("band counts difference cumulative rings and add the polygon remainder", {
  local_mocked_bindings(.gbif_get_json_parallel = .fake_gbif)
  out <- suppressMessages(fetch_gbif_occurrence_counts(1, 34, -120,
    geometry = "POLYGON ((0 0, 1 0, 1 1, 0 0))",
    breaks_km = c(10, 100), cache_dir = NULL
  ))
  got <- out[order(out$speciesKey, out$band), c("speciesKey", "band_lo_km", "band_hi_km", "n")]
  expect_equal(got$speciesKey, c("11", "11", "11", "22"))
  expect_equal(got$band_hi_km, c(10, 100, Inf, 100))
  expect_equal(got$n, c(2, 1, 1, 1))
  expect_equal(sum(out$n), nrow(.fake_records))
  expect_equal(unique(out$taxon_name[out$speciesKey == "22"]), "Species 22")
  expect_equal(attr(out, "total_records"), 5)
})

test_that("without geometry there is no remainder band", {
  local_mocked_bindings(.gbif_get_json_parallel = .fake_gbif)
  out <- suppressMessages(fetch_gbif_occurrence_counts(1, 34, -120, breaks_km = c(10, 100), cache_dir = NULL))
  expect_false(any(is.infinite(out$band_hi_km)))
  expect_equal(sum(out$n), 4) # the 300 km record lies beyond the last ring
})

test_that("default breaks come from lambda_km and include 3 and 6 bandwidths", {
  seen <- character(0)
  local_mocked_bindings(.gbif_get_json_parallel = function(urls, max_active = 4L) {
    seen <<- c(seen, urls)
    .fake_gbif(urls, max_active)
  })
  suppressMessages(fetch_gbif_occurrence_counts(1, 34, -120, lambda_km = 20, cache_dir = NULL))
  edges <- as.numeric(sub("km.*", "", sub(".*geoDistance=[^,]+,[^,]+,", "", grep("geoDistance", seen, value = TRUE))))
  expect_true(all(c(60, 120) %in% edges))
})

test_that("the cache key encodes the query: a changed argument misses, an identical call hits", {
  n_calls <- 0L
  local_mocked_bindings(.gbif_get_json_parallel = function(urls, max_active = 4L) {
    n_calls <<- n_calls + 1L
    .fake_gbif(urls, max_active)
  })
  cd <- tempfile("facet_cache_")
  on.exit(unlink(cd, recursive = TRUE), add = TRUE)
  suppressMessages(fetch_gbif_occurrence_counts(1, 34, -120, breaks_km = c(10, 100), cache_dir = cd))
  after_first <- n_calls
  suppressMessages(fetch_gbif_occurrence_counts(1, 34, -120, breaks_km = c(10, 100), cache_dir = cd))
  expect_equal(n_calls, after_first) # hit: no requests
  suppressMessages(fetch_gbif_occurrence_counts(1, 34, -120, breaks_km = c(10, 100), year_range = "2010,2020", cache_dir = cd))
  expect_gt(n_calls, after_first) # different question: refetched
  # species names were cached by the first call, so the third made no lookups
  expect_true(file.exists(file.path(cd, "gbif_species_classification.rds")))
})

test_that("a facet page at the limit stops instead of silently truncating", {
  local_mocked_bindings(
    .gbif_get_json_parallel = function(urls, max_active = 4L) {
      lapply(urls, function(u) list(count = 3, facets = list(list(counts = lapply(1:3, function(i) list(name = as.character(i), count = 1L))))))
    },
    .facet_limit = 3L
  )
  expect_error(suppressMessages(fetch_gbif_occurrence_counts(1, 34, -120, breaks_km = 10, cache_dir = NULL)), "facet limit")
})

test_that("input validation", {
  expect_error(fetch_gbif_occurrence_counts(numeric(0), 34, -120, lambda_km = 10), "empty")
  expect_error(fetch_gbif_occurrence_counts(1, 34, -120, cache_dir = NULL), "lambda_km")
  expect_error(fetch_gbif_occurrence_counts(1, 34, -120, breaks_km = c(10, 5), cache_dir = NULL), "increasing")
})

test_that("plan_gbif_fetch prices both paths from one count pass", {
  local_mocked_bindings(.gbif_get_json_parallel = function(urls, max_active = 4L) {
    lapply(urls, function(u) list(count = 2e6, facets = list(list(counts = list(
      list(name = "11", count = 1.5e6), list(name = "22", count = 1e5)
    )))))
  })
  x <- suppressMessages(plan_gbif_fetch(1, lambda_km = 25, cache_dir = NULL, ram_gb = 16))
  expect_equal(x$n_records, 2e6)
  expect_equal(x$n_species, 2L)
  expect_equal(x$records_peak_gb, 8)
  expect_equal(x$recommended, "records") # 8 GB is not over half of 16
  y <- suppressMessages(plan_gbif_fetch(1, lambda_km = 25, cache_dir = NULL, ram_gb = 8))
  expect_equal(y$recommended, "counts")
  z <- suppressMessages(plan_gbif_fetch(1, lambda_km = 25, cache_dir = NULL, ram_gb = 1e3, max_records = 1e6))
  expect_equal(z$recommended, "counts")
})

# --- MACHINE_OBSERVATION excluded by default (PI decision 12-29) -------------
# This fake honours the basisOfRecord parameters in the URL (GBIF ORs repeated
# values; none = every basis), so a planted machine-only species "33" shows
# whether the request asked for it. "11" and "22" are human observations.
.fake_basis_records <- data.frame(
  key = c("11", "11", "22", "33", "33"), d = c(3, 30, 60, 3, 30),
  basis = c("HUMAN_OBSERVATION", "HUMAN_OBSERVATION", "PRESERVED_SPECIMEN", "MACHINE_OBSERVATION", "MACHINE_OBSERVATION"),
  stringsAsFactors = FALSE
)
.fake_gbif_basis <- function(urls, max_active = 4L, records = .fake_basis_records) {
  lapply(urls, function(u) {
    if (grepl("/species/", u)) {
      k <- sub(".*/species/", "", u)
      return(list(species = paste("Species", k), kingdom = "Animalia", phylum = "Chordata",
                  class = "Actinopterygii", order = "O", family = "F", genus = "Species"))
    }
    r <- records
    b <- sub("basisOfRecord=", "", regmatches(u, gregexpr("basisOfRecord=[A-Z_]+", u))[[1]])
    if (length(b)) r <- r[r$basis %in% b, , drop = FALSE]
    if (grepl("geoDistance=", u)) {
      e <- as.numeric(sub("km.*", "", sub(".*geoDistance=[^,]+,[^,]+,", "", u)))
      r <- r[r$d <= e, , drop = FALSE]
    }
    tab <- table(r$key)
    list(count = nrow(r), facets = list(list(field = "SPECIES_KEY", counts = lapply(names(tab), function(k) {
      list(name = k, count = as.integer(tab[[k]]))
    }))))
  })
}

test_that("default counts leave out a planted MACHINE_OBSERVATION species and keep human/specimen ones", {
  seen <- character(0)
  local_mocked_bindings(.gbif_get_json_parallel = function(urls, max_active = 4L) {
    seen <<- c(seen, urls)
    .fake_gbif_basis(urls, max_active)
  })
  out <- suppressMessages(fetch_gbif_occurrence_counts(1, 34, -120,
    geometry = "POLYGON ((0 0, 1 0, 1 1, 0 0))", breaks_km = c(10, 100), cache_dir = NULL
  ))
  expect_false("33" %in% out$speciesKey)
  expect_true(all(c("11", "22") %in% out$speciesKey))
  expect_equal(attr(out, "total_records"), 3)
  band_urls <- grep("facet=speciesKey", seen, value = TRUE)
  expect_true(any(grepl("basisOfRecord=HUMAN_OBSERVATION", band_urls, fixed = TRUE)))
})

test_that("an explicit basis_of_record override that names MACHINE_OBSERVATION keeps it; NULL keeps every basis", {
  local_mocked_bindings(.gbif_get_json_parallel = .fake_gbif_basis)
  keep_all <- c("HUMAN_OBSERVATION", "MACHINE_OBSERVATION", "LIVING_SPECIMEN", "PRESERVED_SPECIMEN")
  out <- suppressMessages(fetch_gbif_occurrence_counts(1, 34, -120,
    geometry = "POLYGON ((0 0, 1 0, 1 1, 0 0))", breaks_km = c(10, 100), basis_of_record = keep_all, cache_dir = NULL
  ))
  expect_true("33" %in% out$speciesKey)
  expect_identical(attr(out, "n_machine_observation_excluded"), 0)
  out_null <- suppressMessages(fetch_gbif_occurrence_counts(1, 34, -120,
    geometry = "POLYGON ((0 0, 1 0, 1 1, 0 0))", breaks_km = c(10, 100), basis_of_record = NULL, cache_dir = NULL
  ))
  expect_true("33" %in% out_null$speciesKey)
  expect_identical(attr(out_null, "n_machine_observation_excluded"), 0)
})

test_that("the excluded machine-observation count is reported (message and attribute), never dropped silently", {
  local_mocked_bindings(.gbif_get_json_parallel = .fake_gbif_basis)
  msgs <- testthat::capture_messages(out <- fetch_gbif_occurrence_counts(1, 34, -120,
    geometry = "POLYGON ((0 0, 1 0, 1 1, 0 0))", breaks_km = c(10, 100), cache_dir = NULL
  ))
  expect_identical(attr(out, "n_machine_observation_excluded"), 2)
  expect_identical(attr(out, "n_machine_observation_species_excluded"), 1L)
  expect_true(any(grepl("excluded 2 MACHINE_OBSERVATION", msgs, fixed = TRUE)))
  # without geometry the count covers the outermost ring only (the area counted)
  out_ring <- suppressMessages(fetch_gbif_occurrence_counts(1, 34, -120, breaks_km = 10, cache_dir = NULL))
  expect_identical(attr(out_ring, "n_machine_observation_excluded"), 1)
})

test_that("count path normalises basis_of_record forms: camelCase/lower_snake are sent as GBIF's UPPER_SNAKE and compared as one basis", {
  seen <- character(0)
  local_mocked_bindings(.gbif_get_json_parallel = function(urls, max_active = 4L) {
    seen <<- c(seen, urls)
    .fake_gbif_basis(urls, max_active)
  })
  geom <- "POLYGON ((0 0, 1 0, 1 1, 0 0))"
  out <- suppressMessages(fetch_gbif_occurrence_counts(1, 34, -120, geometry = geom, breaks_km = c(10, 100),
    basis_of_record = c("HumanObservation", "preserved_specimen"), cache_dir = NULL))
  expect_true(all(c("11", "22") %in% out$speciesKey))
  expect_false("33" %in% out$speciesKey)
  expect_identical(attr(out, "n_machine_observation_excluded"), 2)
  expect_true(any(grepl("basisOfRecord=HUMAN_OBSERVATION", seen, fixed = TRUE)))
  expect_true(any(grepl("basisOfRecord=PRESERVED_SPECIMEN", seen, fixed = TRUE)))
  expect_false(any(grepl("basisOfRecord=HumanObservation|basisOfRecord=preserved_specimen", seen)))
  # "MachineObservation" names the machine basis: counted, not excluded
  out_m <- suppressMessages(fetch_gbif_occurrence_counts(1, 34, -120, geometry = geom, breaks_km = c(10, 100),
    basis_of_record = c("HUMAN_OBSERVATION", "MachineObservation"), cache_dir = NULL))
  expect_true("33" %in% out_m$speciesKey)
  expect_identical(attr(out_m, "n_machine_observation_excluded"), 0)
})

test_that("empty case: no machine records in the area reports zero excluded, with no error", {
  no_machine <- .fake_basis_records[.fake_basis_records$basis != "MACHINE_OBSERVATION", ]
  local_mocked_bindings(.gbif_get_json_parallel = function(urls, max_active = 4L) {
    .fake_gbif_basis(urls, max_active, records = no_machine)
  })
  msgs <- testthat::capture_messages(out <- fetch_gbif_occurrence_counts(1, 34, -120,
    geometry = "POLYGON ((0 0, 1 0, 1 1, 0 0))", breaks_km = c(10, 100), cache_dir = NULL
  ))
  expect_identical(attr(out, "n_machine_observation_excluded"), 0)
  expect_identical(attr(out, "n_machine_observation_species_excluded"), 0L)
  expect_true(any(grepl("excluded 0 MACHINE_OBSERVATION", msgs, fixed = TRUE)))
})

options(.op_bb) # S6b 6.5: restore (see the top of this file)

# Tests for the route by which verified, independent records raise a
# species' prior (TaxaID 1.0). No new mechanism: run the new records through
# TaxaFetch::filter_gbif_quality() (basis of record and eDNA keywords), stack
# them onto the filtered pool with TaxaFetch::stack_occurrences(), collapse
# repeat reports of one occasion with TaxaFetch::dedupe_occurrences(), and
# re-estimate with estimate_kernel_priors(). An expert-verified photo at the
# site is one more record at distance zero.
#
# Synthetic fixture, no network. Every assertion has a planted case that
# breaks it (the same records without the filter, or without the dedupe), and
# the empty case (no new record, or every new record filtered out) leaves the
# prior unchanged.

skip_if_not_installed("TaxaFetch")

.km_lon <- function(km) km / (111.32 * cos(34 * pi / 180))

# The filtered pool: A x6 and B x3 within 8 km of the site, the target T once,
# 40 km away. Every row is its own occasion (distinct dates).
.vr_pool <- function() {
  data.frame(
    scientificName = c(rep("A", 6), rep("B", 3), "T"),
    decimalLatitude = 34,
    decimalLongitude = -120 + .km_lon(c(1:6, 2, 4, 8, 40)),
    eventDate = sprintf("2020-01-%02d", 1:10),
    basisOfRecord = "HUMAN_OBSERVATION",
    main_habitat = "Marine",
    stringsAsFactors = FALSE
  )
}

# New records at the site (distance zero). `lon_jitter` keeps repeat reports
# within the dedupe's 3-decimal rounding (about 100 m).
.vr_new <- function(taxon = "T", basis = "HUMAN_OBSERVATION",
                    protocol = NA_character_, date = "2024-06-01",
                    lon_jitter = 0, observer = "observer 1") {
  n <- max(length(taxon), length(basis), length(protocol), length(date),
           length(lon_jitter), length(observer))
  data.frame(
    scientificName = rep_len(taxon, n),
    decimalLatitude = 34,
    decimalLongitude = -120 + rep_len(lon_jitter, n),
    eventDate = rep_len(date, n),
    basisOfRecord = rep_len(basis, n),
    samplingProtocol = rep_len(as.character(protocol), n),
    recordedBy = rep_len(observer, n),
    main_habitat = "Marine",
    stringsAsFactors = FALSE
  )
}

# The route. filter = FALSE / dedupe = FALSE are the planted breaks.
.vr_route <- function(pool, new, filter = TRUE, dedupe = TRUE) {
  if (filter && nrow(new) > 0L) {
    # The coordinate-cleaner checks are off so the test does not depend on
    # CoordinateCleaner being installed; this test is about basis and eDNA.
    new <- suppressMessages(TaxaFetch::filter_gbif_quality(new,
      max_coord_uncertainty = Inf, exclude_equal_coords = FALSE,
      exclude_near_zero = FALSE, exclude_near_gbif_hq = FALSE,
      exclude_country_centroid = FALSE, exclude_capital = FALSE,
      flag_institution = FALSE
    ))
  }
  occ <- suppressMessages(TaxaFetch::stack_occurrences(pool, new))
  if (dedupe) occ <- suppressMessages(TaxaFetch::dedupe_occurrences(occ))
  occ
}

.vr_theta <- function(occ, taxon = "T") {
  kp <- estimate_kernel_priors(occ, 34, -120, "Marine",
    lambda_km = 5, m = 1,
    taxon_col = "scientificName"
  )
  th <- kp$priors$theta_mean[kp$priors$taxon_name == taxon]
  if (length(th) != 1L) stop("taxon ", taxon, " has ", length(th), " prior rows")
  th
}

test_that("an expert-verified record at the site raises the target's prior", {
  pool <- .vr_pool()
  before <- .vr_theta(.vr_route(pool, .vr_new()[0, ]))
  after <- .vr_theta(.vr_route(pool, .vr_new()))
  expect_gt(after, 2 * before)
  # the other species' priors fall: the prior is a share
  th_a <- function(occ) .vr_theta(occ, "A")
  expect_lt(th_a(.vr_route(pool, .vr_new())), th_a(.vr_route(pool, .vr_new()[0, ])))
})

test_that("empty cases leave the prior unchanged", {
  pool <- .vr_pool()
  base <- .vr_theta(suppressMessages(TaxaFetch::dedupe_occurrences(
    suppressMessages(TaxaFetch::stack_occurrences(pool))))
  )
  # no new record
  expect_equal(.vr_theta(.vr_route(pool, .vr_new()[0, ])), base)
  # every new record filtered out: a 0-row frame reaches stack_occurrences()
  only_bad <- .vr_new(basis = "MACHINE_OBSERVATION")
  occ <- .vr_route(pool, only_bad)
  expect_equal(nrow(occ), nrow(pool))
  expect_equal(.vr_theta(occ), base)
})

test_that("repeat reports of one occasion count once; another date counts again", {
  pool <- .vr_pool()
  one <- .vr_route(pool, .vr_new())
  # three observers report the same individual, same day, within ~30 m
  three <- .vr_new(lon_jitter = c(0, 1e-4, 3e-4),
                   observer = c("observer 1", "observer 2", "observer 3"))
  occ3 <- .vr_route(pool, three)
  expect_equal(nrow(occ3), nrow(pool) + 1L)
  expect_equal(.vr_theta(occ3), .vr_theta(one))
  # planted break: without the dedupe the three reports count three times
  expect_gt(.vr_theta(.vr_route(pool, three, dedupe = FALSE)), .vr_theta(one))
  # a second occasion (another date) is a second record
  two_dates <- .vr_new(date = c("2024-06-01", "2024-07-15"))
  expect_gt(.vr_theta(.vr_route(pool, two_dates)), .vr_theta(one))
})

test_that("a machine-only or eDNA-derived record is not added", {
  pool <- .vr_pool()
  expert_only <- .vr_theta(.vr_route(pool, .vr_new()))
  mixed <- .vr_new(
    basis = c("HUMAN_OBSERVATION", "MACHINE_OBSERVATION", "MATERIAL_SAMPLE",
              "HUMAN_OBSERVATION"),
    protocol = c(NA, NA, NA, "eDNA metabarcoding, 12S"),
    date = c("2024-06-01", "2024-06-02", "2024-06-03", "2024-06-04")
  )
  filtered <- suppressMessages(TaxaFetch::filter_gbif_quality(mixed,
    max_coord_uncertainty = Inf, exclude_equal_coords = FALSE,
    exclude_near_zero = FALSE, exclude_near_gbif_hq = FALSE,
    exclude_country_centroid = FALSE, exclude_capital = FALSE,
    flag_institution = FALSE
  ))
  expect_equal(nrow(filtered), 1L)
  expect_setequal(attr(filtered, "removed_records")$filter_reason,
                  c("machine_observation", "basis_of_record", "edna_keyword"))
  # only the expert record reaches the prior
  expect_equal(.vr_theta(.vr_route(pool, mixed)), expert_only)
  # planted break: stack_occurrences() itself does not filter, so records
  # stacked without filter_gbif_quality() do raise the prior
  expect_gt(.vr_theta(.vr_route(pool, mixed, filter = FALSE)), expert_only)
})

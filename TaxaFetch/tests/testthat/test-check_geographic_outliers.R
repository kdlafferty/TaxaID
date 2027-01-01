# test-check_geographic_outliers.R
# Tests for check_geographic_outliers().
#
# Strategy: mock rgbif::occ_data (same layer test-fetch_gbif_occurrences.R
# mocks at) so the real fetch_gbif_occurrences() and
# CoordinateCleaner::cc_outl() both run for real underneath -- genuine
# end-to-end coverage of this function's own logic, only the network
# boundary is faked.

library(testthat)

# =============================================================================
# Fixtures
# =============================================================================

# Local (bbox-scoped) occurrences: species A is well-supported locally (10
# records, never checked); B/C/D are all rare (below the default
# min_local_n = 5) and exercise the three possible outcomes.
.make_local <- function() {
  data.frame(
    gbifID = 1:14,
    species = c(
      rep("Species A", 10), "Species B", "Species C",
      "Species C", "Species D"
    ),
    speciesKey = c(rep(100L, 10), 200L, 300L, 300L, 400L),
    decimalLatitude = c(runif(10, 33.5, 34.5), 34.4, 34.0, 34.1, 10.02),
    decimalLongitude = c(runif(10, -120.5, -119.5), -119.86, -120.0, -119.9, 10.03),
    stringsAsFactors = FALSE
  )
}

# Global response for species B (key 200): the local point (gbifID 11, near
# California) plus a real, well-separated cluster on another continent --
# the local point should come out flagged as an outlier.
.global_resp_outlier <- function() {
  df <- data.frame(
    gbifID           = c(11L, 101:108),
    species          = "Species B",
    speciesKey       = 200L,
    decimalLatitude  = c(34.4, 5.0, 5.05, 5.1, 5.15, 5.2, 5.25, 5.3, 5.35),
    decimalLongitude = c(-119.86, 5.0, 5.05, 5.1, 5.15, 5.2, 5.25, 5.3, 5.35),
    stringsAsFactors = FALSE
  )
  list(data = df)
}

# Global response for species C (key 300): only the 2 local records, no
# additional global data -- below min_occs, cannot be tested.
.global_resp_sparse <- function() {
  df <- data.frame(
    gbifID           = c(12L, 13L),
    species          = "Species C",
    speciesKey       = 300L,
    decimalLatitude  = c(34.0, 34.1),
    decimalLongitude = c(-120.0, -119.9),
    stringsAsFactors = FALSE
  )
  list(data = df)
}

# Global response for species D (key 400): the local point (gbifID 14) sits
# inside a tight global cluster -- should come out consistent, not flagged.
.global_resp_consistent <- function() {
  df <- data.frame(
    gbifID           = c(14L, 401:408),
    species          = "Species D",
    speciesKey       = 400L,
    decimalLatitude  = c(10.02, 10.0, 10.05, 10.1, 10.15, 10.2, 10.25, 10.3, 10.35),
    decimalLongitude = c(10.03, 10.0, 10.05, 10.1, 10.15, 10.2, 10.25, 10.3, 10.35),
    stringsAsFactors = FALSE
  )
  list(data = df)
}

.mock_occ_data <- function(taxonKey, ...) {
  switch(as.character(taxonKey),
    "200" = .global_resp_outlier(),
    "300" = .global_resp_sparse(),
    "400" = .global_resp_consistent(),
    list(data = NULL)
  )
}

# =============================================================================
# Dependency / input validation
# =============================================================================

.op_bb <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c") # S6b 6.5: this file's fixtures are GBIF Backbone keys/ids; restored on the
# LAST line (test-zzz_taxonomy_option_unset.R fails if it leaks). Unset, the session taxonomy is the Catalogue of Life.

test_that("stops if CoordinateCleaner is not installed", {
  skip_if(
    requireNamespace("CoordinateCleaner", quietly = TRUE),
    "CoordinateCleaner is installed; skipping missing-package test"
  )
  expect_error(
    check_geographic_outliers(.make_local()),
    regexp = "CoordinateCleaner"
  )
})

test_that("stops if local_occurrences is not a data frame", {
  skip_if_not_installed("CoordinateCleaner")
  expect_error(
    check_geographic_outliers("not a df"),
    regexp = "data frame"
  )
})

test_that("stops if a required column is missing", {
  skip_if_not_installed("CoordinateCleaner")
  df <- .make_local()
  df$speciesKey <- NULL
  expect_error(
    check_geographic_outliers(df),
    regexp = "speciesKey"
  )
})

# =============================================================================
# Behaviour (mocked GBIF)
# =============================================================================

test_that("species clearing min_local_n are never tested", {
  skip_if_not_installed("CoordinateCleaner")
  skip_if_not_installed("rgbif")
  local_mocked_bindings(occ_search = .mock_occ_data, .package = "rgbif")

  out <- check_geographic_outliers(.make_local(), cache_dir = NULL)
  a_rows <- out[out$species == "Species A", ]

  expect_true(all(a_rows$outlier_status == "not_tested_sufficient_local_data"))
  expect_true(all(is.na(a_rows$global_n_unique)))
})

test_that("a locally-isolated record is flagged as an outlier against its global range", {
  skip_if_not_installed("CoordinateCleaner")
  skip_if_not_installed("rgbif")
  local_mocked_bindings(occ_search = .mock_occ_data, .package = "rgbif")

  out <- check_geographic_outliers(.make_local(), cache_dir = NULL)
  b_row <- out[out$gbifID == 11L, ]

  expect_equal(b_row$outlier_status, "outlier")
  expect_gte(b_row$global_n_unique, 7L)
})

test_that("a species with too little global data is reported as untested, not passed", {
  skip_if_not_installed("CoordinateCleaner")
  skip_if_not_installed("rgbif")
  local_mocked_bindings(occ_search = .mock_occ_data, .package = "rgbif")

  out <- check_geographic_outliers(.make_local(), cache_dir = NULL)
  c_rows <- out[out$species == "Species C", ]

  expect_true(all(c_rows$outlier_status == "insufficient_global_data"))
  expect_true(all(c_rows$global_n_unique < 7L))
})

test_that("a record within its global cluster is consistent, not flagged", {
  skip_if_not_installed("CoordinateCleaner")
  skip_if_not_installed("rgbif")
  local_mocked_bindings(occ_search = .mock_occ_data, .package = "rgbif")

  out <- check_geographic_outliers(.make_local(), cache_dir = NULL)
  d_row <- out[out$gbifID == 14L, ]

  expect_equal(d_row$outlier_status, "consistent")
  expect_gte(d_row$global_n_unique, 7L)
})

test_that("every species clearing min_local_n short-circuits with a message", {
  skip_if_not_installed("CoordinateCleaner")
  df <- .make_local()
  expect_message(
    out <- check_geographic_outliers(df, min_local_n = 1L, cache_dir = NULL),
    regexp = "nothing to check"
  )
  expect_true(all(out$outlier_status == "not_tested_sufficient_local_data"))
})

test_that("cc_outl() is called once per species, not once for the whole batch", {
  # Regression test for a real production bug (2026-07-20, Mugu data):
  # CoordinateCleaner::cc_outl()'s "distance" method silently switches EVERY
  # species in a single call to a coarser raster approximation whenever ANY
  # ONE species in that call has >=10,000 records -- a locally-rare species
  # can still be globally common, so batching every rare species into one
  # cc_outl() call let one common species degrade every other species'
  # precision, clearing a real ~9,000km outlier. This asserts the fix (one
  # cc_outl() call per species) directly, rather than trying to synthesize
  # a 10,000+ row fixture to reproduce the raster branch itself.
  skip_if_not_installed("CoordinateCleaner")
  skip_if_not_installed("rgbif")
  local_mocked_bindings(occ_search = .mock_occ_data, .package = "rgbif")

  call_species <- list()
  local_mocked_bindings(
    cc_outl = function(x, species, ...) {
      call_species[[length(call_species) + 1]] <<- unique(x[[species]])
      rep(TRUE, nrow(x))
    },
    .package = "CoordinateCleaner"
  )

  check_geographic_outliers(.make_local(), cache_dir = NULL)

  expect_true(all(lengths(call_species) == 1L))
  expect_setequal(unlist(call_species), c("Species B", "Species C", "Species D"))
})

test_that("output preserves row count and adds exactly the documented columns", {
  skip_if_not_installed("CoordinateCleaner")
  skip_if_not_installed("rgbif")
  local_mocked_bindings(occ_search = .mock_occ_data, .package = "rgbif")

  local <- .make_local()
  out <- check_geographic_outliers(local, cache_dir = NULL)

  expect_equal(nrow(out), nrow(local))
  expect_true(all(c("local_n", "global_n_unique", "outlier_status") %in% names(out)))
})

# ==============================================================================
# candidate scoping + verdict caching (2026-09-05). A family-derived occurrence
# pool is ~20x wider than its species-level candidates; checking all of it earned
# a GBIF rate-limit block at ~360 keys on real PtConception 18S data.
# ==============================================================================

.cgo_local <- function() {
  # 3 locally-rare species (1 record each) + 1 common one (6 records)
  data.frame(
    gbifID = as.character(1:9),
    species = c("Cand alpha", "Cong beta", "Other gamma", rep("Common sp", 6)),
    speciesKey = c(101L, 102L, 103L, rep(104L, 6)),
    decimalLatitude = 34 + seq_len(9) / 100,
    decimalLongitude = -120 + seq_len(9) / 100,
    stringsAsFactors = FALSE
  )
}

test_that("candidate_scope='species' checks only exact candidates", {
  seen <- new.env()
  seen$keys <- NULL
  local_mocked_bindings(
    get_gbif_occurrences = function(keys, ...) {
      seen$keys <- keys
      data.frame(
        gbifID = character(0), species = character(0),
        decimalLatitude = numeric(0), decimalLongitude = numeric(0),
        stringsAsFactors = FALSE
      )
    }
  )
  suppressMessages(check_geographic_outliers(
    .cgo_local(),
    min_local_n = 5L, cache_dir = NULL,
    candidate_taxa = "Cand alpha", candidate_scope = "species"
  ))
  expect_equal(seen$keys, 101L) # Cong/Other excluded
})

test_that("candidate_scope='genus' also keeps congeners of a candidate", {
  seen <- new.env()
  seen$keys <- NULL
  local_mocked_bindings(
    get_gbif_occurrences = function(keys, ...) {
      seen$keys <- keys
      data.frame(
        gbifID = character(0), species = character(0),
        decimalLatitude = numeric(0), decimalLongitude = numeric(0),
        stringsAsFactors = FALSE
      )
    }
  )
  suppressMessages(check_geographic_outliers(
    .cgo_local(),
    min_local_n = 5L, cache_dir = NULL,
    candidate_taxa = c("Cand alpha", "Cong delta"), candidate_scope = "genus"
  ))
  expect_setequal(seen$keys, c(101L, 102L)) # Cong beta joins via its genus
})

test_that("candidate_taxa = NULL preserves the original full sweep", {
  seen <- new.env()
  seen$keys <- NULL
  local_mocked_bindings(
    get_gbif_occurrences = function(keys, ...) {
      seen$keys <- keys
      data.frame(
        gbifID = character(0), species = character(0),
        decimalLatitude = numeric(0), decimalLongitude = numeric(0),
        stringsAsFactors = FALSE
      )
    }
  )
  suppressMessages(check_geographic_outliers(
    .cgo_local(),
    min_local_n = 5L, cache_dir = NULL
  ))
  expect_setequal(seen$keys, c(101L, 102L, 103L))
})

test_that("no assignable rare species short-circuits without any GBIF call", {
  called <- new.env()
  called$fetched <- FALSE
  local_mocked_bindings(
    get_gbif_occurrences = function(...) {
      called$fetched <- TRUE
      data.frame(gbifID = character(0))
    }
  )
  out <- suppressMessages(check_geographic_outliers(
    .cgo_local(),
    min_local_n = 5L, cache_dir = NULL,
    candidate_taxa = "Nothing here", candidate_scope = "species"
  ))
  expect_false(called$fetched)
  expect_equal(nrow(out), 9L)
})

test_that("verdicts are cached, and the second call makes no GBIF request", {
  cd <- file.path(tempdir(), paste0("cgo_", as.integer(runif(1, 1, 1e9))))
  dir.create(cd, recursive = TRUE)
  glob <- data.frame(
    gbifID = as.character(1:3),
    species = c("Cand alpha", "Cand alpha", "Cand alpha"),
    decimalLatitude = c(34.01, 34.02, 60.0),
    decimalLongitude = c(-120.01, -120.02, 10.0),
    stringsAsFactors = FALSE
  )
  n_calls <- new.env()
  n_calls$n <- 0L
  local_mocked_bindings(
    get_gbif_occurrences = function(...) {
      n_calls$n <- n_calls$n + 1L
      glob
    }
  )
  args <- list(.cgo_local(),
    min_local_n = 5L, cache_dir = cd,
    candidate_taxa = "Cand alpha", candidate_scope = "species",
    min_occs = 1L
  )
  suppressMessages(do.call(check_geographic_outliers, args))
  expect_equal(n_calls$n, 1L)
  v <- list.files(cd, pattern = "outlier_verdicts", full.names = TRUE)
  expect_length(v, 1L)
  # the durable artifact is tiny and holds only the two needed values
  expect_setequal(names(readRDS(v)), c("gbifID", "global_n_unique", "cc_pass"))
  expect_lt(file.info(v)$size, 5000)
  suppressMessages(do.call(check_geographic_outliers, args))
  expect_equal(n_calls$n, 1L) # served from the verdict cache
})

test_that("verdict cache filenames do not collide across disjoint species-key sets that sum equal", {
  skip_if_not_installed("CoordinateCleaner")
  # Regression for the sum-mod-1e9 checksum bug: two DISJOINT 2-species key
  # sets with equal sums used to produce the identical cache filename, so the
  # second call would silently read the first call's verdicts (all gbifID
  # matches fail -> every record reported "insufficient_global_data" with no
  # warning). rlang::hash() of the actual sorted key set must give each set
  # its own file, and each call must produce a CORRECT verdict, not a
  # collided one.
  cd <- file.path(tempdir(), paste0("cgo_collide_", as.integer(runif(1, 1, 1e9))))
  dir.create(cd, recursive = TRUE)

  # Local occurrences for two disjoint species, sharing an equal-sum key pair
  # (100000001 + 100000002 == 100000000 + 100000003) and the same shape
  # (1 rare record each) so the OLD filename scheme collided exactly.
  local_a <- data.frame(
    gbifID = "a1",
    species = "Species Alpha",
    speciesKey = 100000001L,
    decimalLatitude = 34.0,
    decimalLongitude = -119.0,
    stringsAsFactors = FALSE
  )
  local_b <- data.frame(
    gbifID = "b1",
    species = "Species Beta",
    speciesKey = 100000000L,
    decimalLatitude = 10.0,
    decimalLongitude = 10.0,
    stringsAsFactors = FALSE
  )

  # Species Alpha's global cloud: local point is an isolated outlier.
  global_a <- data.frame(
    gbifID = c("a1", paste0("ga", 1:8)),
    species = "Species Alpha",
    decimalLatitude = c(34.0, 5.0, 5.05, 5.1, 5.15, 5.2, 5.25, 5.3, 5.35),
    decimalLongitude = c(-119.0, 5.0, 5.05, 5.1, 5.15, 5.2, 5.25, 5.3, 5.35),
    stringsAsFactors = FALSE
  )
  # Species Beta's global cloud: local point sits inside a tight cluster --
  # consistent, not an outlier.
  global_b <- data.frame(
    gbifID = c("b1", paste0("gb", 1:8)),
    species = "Species Beta",
    decimalLatitude = c(10.0, 10.0, 10.05, 10.1, 10.15, 10.2, 10.25, 10.3, 10.35),
    decimalLongitude = c(10.0, 10.0, 10.05, 10.1, 10.15, 10.2, 10.25, 10.3, 10.35),
    stringsAsFactors = FALSE
  )

  local_mocked_bindings(
    get_gbif_occurrences = function(keys, ...) {
      if (identical(as.integer(keys), 100000001L)) global_a else global_b
    }
  )

  out_a <- suppressMessages(check_geographic_outliers(
    local_a, min_local_n = 5L, cache_dir = cd, min_occs = 1L
  ))
  out_b <- suppressMessages(check_geographic_outliers(
    local_b, min_local_n = 5L, cache_dir = cd, min_occs = 1L
  ))

  # Each call gets its own cache file -- no collision.
  cache_files <- list.files(cd, pattern = "outlier_verdicts", full.names = TRUE)
  expect_length(cache_files, 2L)

  # Each call's verdict is correct, not garbage inherited from the other.
  expect_equal(out_a$outlier_status, "outlier")
  expect_equal(out_b$outlier_status, "consistent")
})

test_that("an identical repeat call still hits the verdict cache after the hash-keying fix", {
  skip_if_not_installed("CoordinateCleaner")
  cd <- file.path(tempdir(), paste0("cgo_repeat_", as.integer(runif(1, 1, 1e9))))
  dir.create(cd, recursive = TRUE)

  local <- data.frame(
    gbifID = "z1",
    species = "Species Zeta",
    speciesKey = 555L,
    decimalLatitude = 10.0,
    decimalLongitude = 10.0,
    stringsAsFactors = FALSE
  )
  global <- data.frame(
    gbifID = c("z1", paste0("gz", 1:8)),
    species = "Species Zeta",
    decimalLatitude = c(10.0, 10.0, 10.05, 10.1, 10.15, 10.2, 10.25, 10.3, 10.35),
    decimalLongitude = c(10.0, 10.0, 10.05, 10.1, 10.15, 10.2, 10.25, 10.3, 10.35),
    stringsAsFactors = FALSE
  )

  n_calls <- new.env()
  n_calls$n <- 0L
  local_mocked_bindings(
    get_gbif_occurrences = function(...) {
      n_calls$n <- n_calls$n + 1L
      global
    }
  )

  args <- list(local, min_local_n = 5L, cache_dir = cd, min_occs = 1L)
  out1 <- suppressMessages(do.call(check_geographic_outliers, args))
  out2 <- suppressMessages(do.call(check_geographic_outliers, args))

  expect_equal(n_calls$n, 1L)
  expect_equal(out1$outlier_status, out2$outlier_status)
})

test_that("a verdict cache file matching this call's key but holding none of its gbifIDs is treated as a miss", {
  skip_if_not_installed("CoordinateCleaner")
  # Simulates a stale/foreign cache file surviving under a correctly-hashed
  # name (e.g. hand-copied from another project's cache_dir): the read must
  # be rejected and the call recomputed, with a message naming the skip --
  # never a silent "insufficient_global_data" for every row.
  cd <- file.path(tempdir(), paste0("cgo_stale_", as.integer(runif(1, 1, 1e9))))
  dir.create(cd, recursive = TRUE)

  local <- data.frame(
    gbifID = "q1",
    species = "Species Qux",
    speciesKey = 999L,
    decimalLatitude = 10.0,
    decimalLongitude = 10.0,
    stringsAsFactors = FALSE
  )
  global <- data.frame(
    gbifID = c("q1", paste0("gq", 1:8)),
    species = "Species Qux",
    decimalLatitude = c(10.0, 10.0, 10.05, 10.1, 10.15, 10.2, 10.25, 10.3, 10.35),
    decimalLongitude = c(10.0, 10.0, 10.05, 10.1, 10.15, 10.2, 10.25, 10.3, 10.35),
    stringsAsFactors = FALSE
  )
  local_mocked_bindings(get_gbif_occurrences = function(...) global)

  key_hash <- .outlier_verdict_hash(
    rare_keys = 999L, year_range = .gbif_default_year_range(),
    method = "distance", min_occs = 1L, tdi = 1000, mltpl = 5,
    local_ids = "q1", on_cap = "warn"
  )
  stale_path <- file.path(cd, sprintf("gbif_outlier_verdicts_%s.rds", key_hash))
  saveRDS(
    data.frame(gbifID = "not-a-real-id", global_n_unique = 9L, cc_pass = TRUE),
    stale_path
  )

  expect_message(
    out <- check_geographic_outliers(
      local, min_local_n = 5L, cache_dir = cd, min_occs = 1L, on_cap = "warn"
    ),
    "stale or foreign cache"
  )
  expect_equal(out$outlier_status, "consistent")
})


# =============================================================================
# on_cap: a truncated global cloud must not pass as a full one
# =============================================================================
# Fewer than 50 rare species take the direct API, which caps each key at
# 10,000 records in GBIF's return order. The verdict is measured against that
# cloud, so a prefix-derived verdict must be reported, escalated when the
# caller asks for that, and never served from cache to a call that asked for
# the full cloud.

.cap_glob <- function() {
  data.frame(
    gbifID = as.character(1:3),
    species = "Cand alpha",
    decimalLatitude = c(34.01, 34.02, 60.0),
    decimalLongitude = c(-120.01, -120.02, 10.0),
    stringsAsFactors = FALSE
  )
}
.cap_args <- function(cd, ...) {
  c(list(.cgo_local(),
    min_local_n = 5L, cache_dir = cd,
    candidate_taxa = "Cand alpha", candidate_scope = "species", min_occs = 1L
  ), list(...))
}
.cap_dir <- function() {
  cd <- file.path(tempdir(), paste0("cgo_cap_", as.integer(runif(1, 1, 1e9))))
  dir.create(cd, recursive = TRUE)
  cd
}

test_that("on_cap defaults to 'warn' and is forwarded to the global fetch", {
  # The default is the fetcher's default, so a plain call reports a truncated
  # cloud and keeps it; submitting a GBIF download is opt-in. See
  # test-gbif-oncap-default.R for the two defaults agreeing and for what each
  # value does once it reaches get_gbif_occurrences().
  seen <- new.env()
  local_mocked_bindings(get_gbif_occurrences = function(..., on_cap) {
    seen$on_cap <- on_cap
    .cap_glob()
  })
  suppressMessages(do.call(check_geographic_outliers, .cap_args(.cap_dir())))
  expect_identical(seen$on_cap, "warn")
  suppressMessages(do.call(check_geographic_outliers, .cap_args(.cap_dir(), on_cap = "escalate")))
  expect_identical(seen$on_cap, "escalate")
})

test_that("keys left truncated are reported on the result, and again on a cache hit", {
  cd <- .cap_dir()
  n_calls <- new.env()
  n_calls$n <- 0L
  local_mocked_bindings(get_gbif_occurrences = function(...) {
    n_calls$n <- n_calls$n + 1L
    g <- .cap_glob()
    attr(g, "capped_keys") <- "101" # as under on_cap = "warn" with a capped key
    g
  })
  args <- .cap_args(cd, on_cap = "warn")
  expect_message(out <- do.call(check_geographic_outliers, args), "TRUNCATED")
  expect_identical(attr(out, "capped_keys"), "101")

  v <- list.files(cd, pattern = "outlier_verdicts", full.names = TRUE)
  expect_length(v, 1L)
  saved <- readRDS(v)
  expect_identical(attr(saved, "capped_keys"), "101")
  expect_identical(attr(saved, "backend"), "fetch")
  expect_s3_class(attr(saved, "fetch_date"), "Date")

  expect_message(again <- do.call(check_geographic_outliers, args), "TRUNCATED")
  expect_equal(n_calls$n, 1L) # served from cache
  expect_identical(attr(again, "capped_keys"), "101")
})

test_that("no truncation reports capped_keys as character(0), not absent", {
  local_mocked_bindings(get_gbif_occurrences = function(...) .cap_glob())
  out <- suppressMessages(do.call(check_geographic_outliers, .cap_args(.cap_dir())))
  expect_identical(attr(out, "capped_keys"), character(0))
})

test_that("a verdict cached under on_cap = 'warn' is not served to an 'escalate' call", {
  cd <- .cap_dir()
  n_calls <- new.env()
  n_calls$n <- 0L
  local_mocked_bindings(get_gbif_occurrences = function(...) {
    n_calls$n <- n_calls$n + 1L
    .cap_glob()
  })
  suppressMessages(do.call(check_geographic_outliers, .cap_args(cd, on_cap = "warn")))
  suppressMessages(do.call(check_geographic_outliers, .cap_args(cd, on_cap = "escalate")))
  expect_equal(n_calls$n, 2L)
  expect_length(list.files(cd, pattern = "outlier_verdicts"), 2L)
})

test_that("the same species keys with different local records are a different cache entry", {
  cd <- .cap_dir()
  n_calls <- new.env()
  n_calls$n <- 0L
  local_mocked_bindings(get_gbif_occurrences = function(...) {
    n_calls$n <- n_calls$n + 1L
    .cap_glob()
  })
  suppressMessages(do.call(check_geographic_outliers, .cap_args(cd)))
  other <- .cap_args(cd)
  other[[1]]$gbifID[1] <- "2" # Cand alpha's one local record is now a different gbifID
  suppressMessages(do.call(check_geographic_outliers, other))
  expect_equal(n_calls$n, 2L)
})

options(.op_bb) # S6b 6.5: restore (see the top of this file)

# test-download_gbif_occurrences.R
# Tests for download_gbif_occurrences().
#
# Strategy:
#   - Input validation (credentials, keys, geometry, year_range): no network needed.
#   - issue -> issues rename: exercised end to end via a pre-populated cache hit
#     (synthetic SIMPLE_CSV zip + matching meta.rds), so no rgbif/network calls
#     are made. Regression test for a Session 129/131 finding: a prior session
#     incorrectly claimed this rename was never implemented; it was, and always
#     had been -- this test pins the behavior down so that claim can't silently
#     recur.

library(testthat)

skip_if_not_installed("rgbif")
skip_if_not_installed("zip")

# =============================================================================
# Fixtures
# =============================================================================

# Build a minimal SIMPLE_CSV-shaped zip: tab-delimited, "issue" column
# (singular, matching GBIF's real SIMPLE_CSV export), inside a zip whose
# member file name does not itself contain "occurrence" (exercises the
# fallback file-detection branch in .read_gbif_zip() as a side effect).
# Uses zip::zip()'s `root` argument to store a relative entry name without
# a setwd() dance, and to avoid depending on an external `zip` binary.
.make_fake_gbif_zip <- function(dir) {
  csv_name <- "0000000-000000000000000.csv"
  writeLines(
    c(
      paste(
        c(
          "gbifID", "taxonKey", "speciesKey", "kingdom", "phylum",
          "class", "order", "family", "genus", "species",
          "decimalLatitude", "decimalLongitude", "basisOfRecord",
          "issue", "occurrenceStatus", "year", "month", "day"
        ),
        collapse = "\t"
      ),
      paste(
        c(
          "1", "100", "100", "Animalia", "Chordata", "Actinopterygii",
          "Gadiformes", "Gadidae", "Gadus", "Gadus morhua",
          "60.0", "2.0", "HUMAN_OBSERVATION", "", "PRESENT",
          "2020", "1", "1"
        ),
        collapse = "\t"
      )
    ),
    file.path(dir, csv_name)
  )
  zip_path <- file.path(dir, "0000000-000000000000000.zip")
  zip::zip(zip_path, csv_name, root = dir)
  zip_path
}

# Same fixture shape, but named after a caller-supplied dl_key -- used to
# mock rgbif::occ_download_get()'s real behavior (writing "<dl_key>.zip"
# into the destination directory) for the overwrite/orphan-cleanup tests.
.make_fake_gbif_zip_named <- function(dir, dl_key) {
  csv_name <- paste0(dl_key, ".csv")
  writeLines(
    c(
      paste(
        c(
          "gbifID", "taxonKey", "speciesKey", "kingdom", "phylum",
          "class", "order", "family", "genus", "species",
          "decimalLatitude", "decimalLongitude", "basisOfRecord",
          "issue", "occurrenceStatus", "year", "month", "day"
        ),
        collapse = "\t"
      ),
      paste(
        c(
          "2", "100", "100", "Animalia", "Chordata", "Actinopterygii",
          "Gadiformes", "Gadidae", "Gadus", "Gadus morhua",
          "61.0", "3.0", "HUMAN_OBSERVATION", "", "PRESENT",
          "2021", "1", "1"
        ),
        collapse = "\t"
      )
    ),
    file.path(dir, csv_name)
  )
  zip_path <- file.path(dir, paste0(dl_key, ".zip"))
  zip::zip(zip_path, csv_name, root = dir)
  zip_path
}

# The S6 empty/wrong-checklist guard (test-download_gbif_checklist_guard.R)
# reads two counts over the network before a fetch. These tests are about
# caching, retry and import, so both counts are fixed EQUAL for the whole file
# (ratio 1: the guard passes silently, with no network). The guard's own
# behaviour, including its planted failures, is tested in that file.
local_mocked_bindings(
  .gbif_expected_count = function(...) c(1, 1),
  .gbif_prepared_total = function(...) 1
)

.op_bb <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c") # S6b 6.5: this file's fixtures are GBIF Backbone keys/ids; restored on the
# LAST line (test-zzz_taxonomy_option_unset.R fails if it leaks). Unset, the session taxonomy is the Catalogue of Life.

test_that("FIRST test: the file-level count mocks are active", {
  expect_equal(TaxaFetch:::.gbif_expected_count(), c(1, 1))
  expect_equal(TaxaFetch:::.gbif_prepared_total("any"), 1)
})

# =============================================================================
# Input validation (no network)
# =============================================================================

test_that("stops with informative message when GBIF credentials are missing", {
  expect_error(
    download_gbif_occurrences(
      keys = 1L, geometry = "POLYGON((0 0,0 1,1 1,1 0,0 0))",
      gbif_user = "", gbif_pwd = "", gbif_email = ""
    ),
    regexp = "missing GBIF credentials"
  )
})

test_that("stops if keys is empty after NA removal", {
  expect_error(
    download_gbif_occurrences(
      keys = NA_integer_, geometry = "POLYGON((0 0,0 1,1 1,1 0,0 0))",
      gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
    ),
    regexp = "empty"
  )
})

test_that("stops on malformed year_range", {
  expect_error(
    download_gbif_occurrences(
      keys = 1L, geometry = "POLYGON((0 0,0 1,1 1,1 0,0 0))",
      year_range = "not-a-range",
      gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
    ),
    regexp = "year_range"
  )
})

# =============================================================================
# issue -> issues rename (cache-hit path, no network)
# =============================================================================

test_that("renames SIMPLE_CSV's 'issue' column to 'issues' on import", {
  cache_dir <- tempfile("gbif_test_")
  dir.create(cache_dir, recursive = TRUE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  zip_path <- .make_fake_gbif_zip(cache_dir)

  keys <- 100L
  geometry <- "POLYGON((0 0,0 1,1 1,1 0,0 0))"
  year_range <- "2000,2024"

  meta_path <- TaxaFetch:::.gbif_dl_meta_path(cache_dir, keys, geometry, year_range)
  saveRDS(
    list(dl_key = "0000000-000000000000000", zip_path = zip_path, timestamp = Sys.time()),
    meta_path
  )

  out <- download_gbif_occurrences(
    keys = keys,
    geometry = geometry,
    year_range = year_range,
    cache_dir = cache_dir,
    overwrite = FALSE,
    gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
  )

  expect_true("issues" %in% names(out))
  expect_false("issue" %in% names(out))
})

# =============================================================================
# overwrite = TRUE: orphan cleanup + cache summary (2026-09-03)
# =============================================================================

test_that("overwrite = TRUE in a non-interactive session removes the old cached zip after a fresh download", {
  cache_dir <- tempfile("gbif_test_")
  dir.create(cache_dir, recursive = TRUE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)

  old_zip <- .make_fake_gbif_zip(cache_dir)
  keys <- 100L
  geometry <- "POLYGON((0 0,0 1,1 1,1 0,0 0))"
  year_range <- "2000,2024"
  meta_path <- TaxaFetch:::.gbif_dl_meta_path(cache_dir, keys, geometry, year_range)
  saveRDS(
    list(dl_key = "0000000-000000000000000", zip_path = old_zip, timestamp = Sys.time() - 86400),
    meta_path
  )
  expect_true(file.exists(old_zip))

  new_dl_key <- "1111111-999999999999999"
  testthat::local_mocked_bindings(
    occ_download = function(...) new_dl_key,
    occ_download_wait = function(...) invisible(NULL),
    occ_download_get = function(key, path, overwrite = TRUE) {
      .make_fake_gbif_zip_named(path, key)
      invisible(NULL)
    },
    .package = "rgbif"
  )

  out <- download_gbif_occurrences(
    keys = keys, geometry = geometry, year_range = year_range,
    cache_dir = cache_dir, overwrite = TRUE,
    gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
  )

  expect_false(file.exists(old_zip))
  new_zip <- file.path(cache_dir, paste0(new_dl_key, ".zip"))
  expect_true(file.exists(new_zip))
  meta <- readRDS(meta_path)
  expect_equal(meta$dl_key, new_dl_key)
  expect_equal(attr(out, "download_key"), new_dl_key)
})

# The interactive confirmation prompt itself (`interactive()` + `utils::menu()`)
# is not covered by an automated test: `interactive()` is a .Primitive, not an
# ordinary closure, so it cannot be reliably intercepted by
# testthat::local_mocked_bindings() the way an ordinary base/utils function can
# -- confirmed directly (a mocked TRUE return silently had no effect on the
# real call path). The non-interactive orphan-cleanup path above already
# covers the actual bug fix (the old zip is never left behind); the prompt's
# own UI behavior (showing the cached zip's date/size, honoring both menu
# choices) is exercised by hand per this feature's plan verification step --
# run the same `overwrite = TRUE` repeat call from a real interactive R
# console and confirm both choices behave as documented in `@param overwrite`.

test_that("download_gbif_occurrences reports the total cache size after a run", {
  cache_dir <- tempfile("gbif_test_")
  dir.create(cache_dir, recursive = TRUE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  zip_path <- .make_fake_gbif_zip(cache_dir)

  keys <- 100L
  geometry <- "POLYGON((0 0,0 1,1 1,1 0,0 0))"
  year_range <- "2000,2024"
  meta_path <- TaxaFetch:::.gbif_dl_meta_path(cache_dir, keys, geometry, year_range)
  saveRDS(
    list(dl_key = "0000000-000000000000000", zip_path = zip_path, timestamp = Sys.time()),
    meta_path
  )

  expect_message(
    download_gbif_occurrences(
      keys = keys, geometry = geometry, year_range = year_range,
      cache_dir = cache_dir, overwrite = FALSE,
      gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
    ),
    "TaxaFetch cache: 2 file"
  )
})

# ==============================================================================
# Zip integrity (2026-09-04). A truncated GBIF download used to be cached as if
# complete, then fail at import on EVERY subsequent run -- a poisoned cache with
# no hint that the cache was the problem. Real case: 127,733,417 of GBIF's
# declared 130,577,434 bytes.
# ==============================================================================

.make_real_zip <- function(n = 3L) {
  d <- file.path(tempdir(), paste0("zipsrc_", as.integer(runif(1, 1, 1e9))))
  dir.create(d, showWarnings = FALSE)
  csv <- file.path(d, "occ.csv")
  utils::write.csv(data.frame(a = seq_len(n), b = strrep("x", 200)), csv,
    row.names = FALSE
  )
  z <- file.path(d, "good.zip")
  old <- setwd(d)
  on.exit(setwd(old), add = TRUE)
  # Check the status. Without it the only signal is !file.exists(z), and the
  # caller can do nothing but guess at the reason -- which cost a long
  # diagnostic when the real cause was skip_on_cran() two lines below.
  st <- utils::zip(z, "occ.csv", flags = "-q")
  if (!identical(st, 0L)) {
    testthat::skip(sprintf("utils::zip() failed with status %s (R_ZIPCMD=%s)",
                           st, Sys.getenv("R_ZIPCMD")))
  }
  z
}

test_that("a complete zip passes both the structural and the size test", {
  skip_on_cran()
  z <- .make_real_zip()
  skip_if(!file.exists(z), "system zip unavailable")
  chk <- TaxaFetch:::.gbif_zip_intact(z)
  expect_true(chk$ok)
  expect_true(is.na(chk$reason))
  expect_true(TaxaFetch:::.gbif_zip_intact(z, expected_size = file.info(z)$size)$ok)
})

test_that("a TRUNCATED zip is rejected -- the real 2026-09-04 failure", {
  skip_on_cran()
  z <- .make_real_zip()
  skip_if(!file.exists(z), "system zip unavailable")
  full <- file.info(z)$size
  # Chop the tail, exactly as an interrupted transfer does: the local header
  # survives, the central directory does not.
  raw <- readBin(z, "raw", n = full)
  trunc <- file.path(dirname(z), "truncated.zip")
  writeBin(raw[seq_len(floor(full * 0.9))], trunc)
  expect_equal(
    readBin(trunc, "raw", n = 4L),
    as.raw(c(0x50, 0x4b, 0x03, 0x04))
  ) # still looks like a zip
  chk <- TaxaFetch:::.gbif_zip_intact(trunc)
  expect_false(chk$ok)
  expect_match(chk$reason, "truncated|corrupt|unreadable")
  # and the size test names the shortfall when GBIF's figure is known
  chk2 <- TaxaFetch:::.gbif_zip_intact(trunc, expected_size = full)
  expect_false(chk2$ok)
  expect_match(chk2$reason, "size mismatch")
  expect_match(chk2$reason, "short by")
})

test_that("missing and empty files are rejected without erroring", {
  expect_false(TaxaFetch:::.gbif_zip_intact(NULL)$ok)
  expect_false(TaxaFetch:::.gbif_zip_intact(file.path(tempdir(), "nope.zip"))$ok)
  e <- file.path(tempdir(), "empty.zip")
  file.create(e)
  expect_match(TaxaFetch:::.gbif_zip_intact(e)$reason, "empty")
})

test_that("a wrecked central directory is rejected even at the right size", {
  skip_on_cran()
  z <- .make_real_zip(50L)
  skip_if(!file.exists(z), "system zip unavailable")
  full <- file.info(z)$size
  raw <- readBin(z, "raw", n = full)
  raw[(full - 21L):full] <- as.raw(0) # the whole 22-byte EOCD record
  bad <- file.path(dirname(z), "same_size_corrupt.zip")
  writeBin(raw, bad)
  expect_equal(file.info(bad)$size, full) # the size test alone would pass it
  expect_false(TaxaFetch:::.gbif_zip_intact(bad, expected_size = full)$ok)
})

test_that("payload corruption is NOT this check's job -- extraction's CRC catches it", {
  # Documents the real division of labour, established by probing both paths
  # (2026-09-04). .gbif_zip_intact() reads only the central DIRECTORY, so it
  # catches truncation and directory damage -- the failure that actually
  # happens, cheaply, without decompressing ~868 MB on every run. Corruption
  # inside the compressed payload leaves the directory perfectly readable and
  # passes this check; it is caught moments later by .read_gbif_zip(), because
  # unzip verifies each entry's CRC on EXTRACTION. Nothing reaches the data
  # silently; the two steps together are what make that true, so do not
  # "strengthen" this check into a full extraction and do not weaken the
  # extraction step assuming this one already validated the bytes.
  skip_on_cran()
  z <- .make_real_zip(50L)
  skip_if(!file.exists(z), "system zip unavailable")
  full <- file.info(z)$size
  raw <- readBin(z, "raw", n = full)
  raw[100:150] <- as.raw(0) # middle of the compressed data
  bad <- file.path(dirname(z), "payload_corrupt.zip")
  writeBin(raw, bad)
  expect_true(TaxaFetch:::.gbif_zip_intact(bad, expected_size = full)$ok)
  # NB signalled as a WARNING ("error -3 in extracting from zip file"), not an
  # error -- so a caller that ignores warnings would sail past it. .read_gbif_zip()
  # checks the extracted file afterwards, which is what makes this safe.
  expect_warning(
    utils::unzip(bad, exdir = file.path(dirname(z), "extract_here")),
    "extracting"
  )
})

test_that(".gbif_declared_size returns NULL rather than erroring when GBIF is unreachable", {
  local_mocked_bindings(
    occ_download_meta = function(...) stop("network down"),
    .package = "rgbif"
  )
  expect_null(TaxaFetch:::.gbif_declared_size("0000000-000000000000000"))
})

test_that(".read_gbif_zip() turns a failed extraction into an error, not a short table", {
  skip_on_cran()
  z <- .make_real_zip(50L)
  skip_if(!file.exists(z), "system zip unavailable")
  full <- file.info(z)$size
  raw <- readBin(z, "raw", n = full)
  raw[100:150] <- as.raw(0) # payload corrupt, directory fine
  bad <- file.path(dirname(z), "payload_for_read.zip")
  writeBin(raw, bad)
  # passes the cheap directory check ...
  expect_true(TaxaFetch:::.gbif_zip_intact(bad)$ok)
  # ... and is stopped here rather than silently returning fewer rows
  expect_error(TaxaFetch:::.read_gbif_zip(bad), "corrupt, not merely truncated")
})

test_that("overwrite = TRUE does not ASK when the cached zip is unusable", {
  # There is no trade-off to weigh once the cache fails verification, so the
  # menu is skipped and the file replaced. Regression for the prompt rewrite
  # of 2026-09-05, which the package's own author could not read confidently.
  cache_dir <- file.path(tempdir(), paste0("gbif_prompt_", as.integer(runif(1, 1, 1e9))))
  dir.create(cache_dir, recursive = TRUE)
  key <- "0000000-000000000000000"
  zp <- file.path(cache_dir, paste0(key, ".zip"))
  writeBin(as.raw(c(0x50, 0x4b, 0x03, 0x04, rep(0, 40))), zp) # truncated
  meta <- TaxaFetch:::.gbif_dl_meta_path(cache_dir,
    keys = 1L, geometry = "POLYGON",
    year_range = "2000,2024"
  )
  saveRDS(list(dl_key = key, zip_path = zp, timestamp = Sys.time()), meta)

  called <- new.env()
  called$menu <- FALSE
  local_mocked_bindings(
    menu = function(...) {
      called$menu <- TRUE
      1L
    },
    .package = "utils"
  )
  local_mocked_bindings(
    occ_download_meta = function(...) stop("offline"),
    occ_download = function(...) stop("STOPPED_BEFORE_REQUEST"),
    .package = "rgbif"
  )
  # Reaches the download stage (i.e. decided to replace) without ever asking.
  expect_error(
    suppressMessages(download_gbif_occurrences(
      keys = 1L, geometry = "POLYGON", year_range = "2000,2024",
      cache_dir = cache_dir, overwrite = TRUE,
      gbif_user = "u", gbif_pwd = "p", gbif_email = "e@x.org"
    )),
    "STOPPED_BEFORE_REQUEST"
  )
  expect_false(called$menu)
})

test_that("a failing cache-size report cannot discard the imported data", {
  # Regression for 2026-09-05: a lazy-load failure inside the purely cosmetic
  # cache report threw away 1,717,250 successfully imported rows at the last
  # step of the function. The report is now advisory only.
  cache_dir <- file.path(tempdir(), paste0("gbif_rep_", as.integer(runif(1, 1, 1e9))))
  dir.create(cache_dir, recursive = TRUE)
  local_mocked_bindings(
    list_cache_files = function(...) stop("lazy-load database is corrupt"),
    .package = "TaxaTools"
  )
  local_mocked_bindings(
    .read_gbif_zip = function(...) {
      data.frame(
        gbifID = 1:3, species = "A a",
        stringsAsFactors = FALSE
      )
    },
    .gbif_zip_intact = function(...) list(ok = TRUE, reason = NA_character_),
    .gbif_declared_size = function(...) NULL
  )
  key <- "0000000-000000000000000"
  zp <- file.path(cache_dir, paste0(key, ".zip"))
  file.create(zp)
  meta <- TaxaFetch:::.gbif_dl_meta_path(cache_dir,
    keys = 1L, geometry = "POLYGON",
    year_range = "2000,2024"
  )
  saveRDS(list(dl_key = key, zip_path = zp, timestamp = Sys.time()), meta)

  expect_warning(
    out <- suppressMessages(download_gbif_occurrences(
      keys = 1L, geometry = "POLYGON", year_range = "2000,2024",
      cache_dir = cache_dir, gbif_user = "u", gbif_pwd = "p",
      gbif_email = "e@x.org"
    )),
    "cache-size report failed"
  )
  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), 3L) # the data survives
})

test_that("the pre-download summary reports size, records and cache impact", {
  local_mocked_bindings(
    occ_download_meta = function(...) {
      list(
        size = 124.5 * 1024^2,
        totalRecords = 1717250
      )
    },
    .package = "rgbif"
  )
  cd <- file.path(tempdir(), paste0("consent_", as.integer(runif(1, 1, 1e9))))
  dir.create(cd, recursive = TRUE)
  msgs <- capture_messages(
    d <- TaxaFetch:::.gbif_download_consent("KEY", cd, NULL,
      prompt_mb = 50,
      keys = rep(1L, 762)
    )
  )
  txt <- paste(msgs, collapse = "")
  expect_match(txt, "1,717,250") # (a) records
  expect_match(txt, "124.5 MB") # (a) size
  expect_match(txt, "none for this query") # (b) cache state
  expect_match(txt, "no download") # what caching buys
  expect_equal(d, "download") # non-interactive never blocks
})

test_that("an existing cache is named, and replacement is stated plainly", {
  local_mocked_bindings(
    occ_download_meta = function(...) list(size = 124.5 * 1024^2, totalRecords = 10),
    .package = "rgbif"
  )
  cd <- file.path(tempdir(), paste0("consent2_", as.integer(runif(1, 1, 1e9))))
  dir.create(cd, recursive = TRUE)
  z <- file.path(cd, "KEY.zip")
  writeBin(raw(2048), z)
  msgs <- capture_messages(
    d <- TaxaFetch:::.gbif_download_consent("KEY", cd, z, prompt_mb = 50)
  )
  txt <- paste(msgs, collapse = "")
  expect_match(txt, "THIS EXACT query already exists") # (b)
  expect_match(txt, "REPLACES it") # (c)
  # Non-interactive must NOT override an explicit overwrite = TRUE (which is
  # the only way a cached zip reaches this code path).
  expect_equal(d, "download")
})

test_that("small downloads and Inf prompt_mb stay silent about choices", {
  local_mocked_bindings(
    occ_download_meta = function(...) list(size = 2 * 1024^2, totalRecords = 5),
    .package = "rgbif"
  )
  cd <- file.path(tempdir(), paste0("consent3_", as.integer(runif(1, 1, 1e9))))
  dir.create(cd, recursive = TRUE)
  expect_equal(
    suppressMessages(TaxaFetch:::.gbif_download_consent("KEY", cd, NULL, prompt_mb = 50)),
    "download"
  )
})

test_that("NO menu() is ever reached with default allow_prompts = FALSE", {
  # THE regression for 2026-09-05: a menu() inside a function called from a
  # sourced script consumes the remaining SCRIPT LINES as its answers --
  # re-prompting on each and silently swallowing them so they never run. The
  # real incident ate the entire PtConception 18S workflow after the GBIF
  # download; only raw_gbif had been saved. Nothing may block by default.
  cache_dir <- file.path(tempdir(), paste0("noprompt_", as.integer(runif(1, 1, 1e9))))
  dir.create(cache_dir, recursive = TRUE)
  called <- new.env()
  called$menu <- FALSE
  local_mocked_bindings(
    menu = function(...) {
      called$menu <- TRUE
      1L
    },
    .package = "utils"
  )
  local_mocked_bindings(
    list_cache_files = function(...) {
      data.frame(
        path = file.path(cache_dir, "big.zip"), size_mb = 99999,
        mtime = Sys.time(), stringsAsFactors = FALSE
      )
    },
    .package = "TaxaTools"
  )
  local_mocked_bindings(
    .read_gbif_zip = function(...) {
      data.frame(
        gbifID = 1:2, species = "A a",
        stringsAsFactors = FALSE
      )
    },
    .gbif_zip_intact = function(...) list(ok = TRUE, reason = NA_character_),
    .gbif_declared_size = function(...) NULL
  )
  key <- "0000000-000000000000000"
  zp <- file.path(cache_dir, paste0(key, ".zip"))
  file.create(zp)
  meta <- TaxaFetch:::.gbif_dl_meta_path(cache_dir,
    keys = 1L, geometry = "POLYGON",
    year_range = "2000,2024"
  )
  saveRDS(list(dl_key = key, zip_path = zp, timestamp = Sys.time()), meta)

  # A 97 GB cache is far over cache_prompt_mb -- the old code would have asked.
  out <- suppressMessages(download_gbif_occurrences(
    keys = 1L, geometry = "POLYGON", year_range = "2000,2024",
    cache_dir = cache_dir, gbif_user = "u", gbif_pwd = "p", gbif_email = "e@x.org"
  ))
  expect_false(called$menu)
  expect_equal(nrow(out), 2L)
})

test_that("the cache report names the clear commands instead of prompting", {
  cache_dir <- file.path(tempdir(), paste0("cmds_", as.integer(runif(1, 1, 1e9))))
  dir.create(cache_dir, recursive = TRUE)
  local_mocked_bindings(
    list_cache_files = function(...) {
      data.frame(
        path = file.path(cache_dir, "big.zip"), size_mb = 20000,
        mtime = Sys.time(), stringsAsFactors = FALSE
      )
    },
    .package = "TaxaTools"
  )
  local_mocked_bindings(
    .read_gbif_zip = function(...) {
      data.frame(
        gbifID = 1L, species = "A a",
        stringsAsFactors = FALSE
      )
    },
    .gbif_zip_intact = function(...) list(ok = TRUE, reason = NA_character_),
    .gbif_declared_size = function(...) NULL
  )
  key <- "0000000-000000000000000"
  zp <- file.path(cache_dir, paste0(key, ".zip"))
  file.create(zp)
  meta <- TaxaFetch:::.gbif_dl_meta_path(cache_dir,
    keys = 1L, geometry = "POLYGON",
    year_range = "2000,2024"
  )
  saveRDS(list(dl_key = key, zip_path = zp, timestamp = Sys.time()), meta)
  msgs <- capture_messages(download_gbif_occurrences(
    keys = 1L, geometry = "POLYGON", year_range = "2000,2024",
    cache_dir = cache_dir, gbif_user = "u", gbif_pwd = "p", gbif_email = "e@x.org"
  ))
  txt <- paste(msgs, collapse = "")
  expect_match(txt, "taxafetch_clear_cache\\(dry_run = TRUE\\)")
  expect_match(txt, "orphans_only = TRUE")
  expect_match(txt, "19.5 GB") # reported in GB, not 20000 MB
})

test_that("keep_zip = FALSE removes the zip after import but keeps the metadata", {
  cache_dir <- file.path(tempdir(), paste0("keepzip_", as.integer(runif(1, 1, 1e9))))
  dir.create(cache_dir, recursive = TRUE)
  local_mocked_bindings(
    .read_gbif_zip = function(...) {
      data.frame(
        gbifID = 1:4, species = "A a",
        stringsAsFactors = FALSE
      )
    },
    .gbif_zip_intact = function(...) list(ok = TRUE, reason = NA_character_),
    .gbif_declared_size = function(...) NULL
  )
  key <- "0000000-000000000000000"
  zp <- file.path(cache_dir, paste0(key, ".zip"))
  writeBin(raw(4096), zp)
  meta <- TaxaFetch:::.gbif_dl_meta_path(cache_dir,
    keys = 1L, geometry = "POLYGON",
    year_range = "2000,2024"
  )
  saveRDS(list(dl_key = key, zip_path = zp, timestamp = Sys.time()), meta)

  out <- suppressMessages(download_gbif_occurrences(
    keys = 1L, geometry = "POLYGON", year_range = "2000,2024",
    cache_dir = cache_dir, keep_zip = FALSE,
    gbif_user = "u", gbif_pwd = "p", gbif_email = "e@x.org"
  ))
  expect_equal(nrow(out), 4L) # data returned
  expect_false(file.exists(zp)) # zip gone
  expect_true(file.exists(meta)) # key still recoverable
  expect_equal(readRDS(meta)$dl_key, key)
})

test_that("a missing zip re-fetches the SAME prepared key, not a new request", {
  cache_dir <- file.path(tempdir(), paste0("regone_", as.integer(runif(1, 1, 1e9))))
  dir.create(cache_dir, recursive = TRUE)
  key <- "0000000-000000000000000"
  zp <- file.path(cache_dir, paste0(key, ".zip")) # deliberately absent
  meta <- TaxaFetch:::.gbif_dl_meta_path(cache_dir,
    keys = 1L, geometry = "POLYGON",
    year_range = "2000,2024"
  )
  saveRDS(list(dl_key = key, zip_path = zp, timestamp = Sys.time()), meta)
  local_mocked_bindings(
    occ_download = function(...) stop("A NEW REQUEST WAS SUBMITTED"),
    occ_download_get = function(dl_key, path, ...) {
      writeBin(raw(4096), file.path(path, paste0(dl_key, ".zip")))
      invisible(TRUE)
    },
    occ_download_meta = function(...) stop("offline"),
    .package = "rgbif"
  )
  local_mocked_bindings(
    .read_gbif_zip = function(...) {
      data.frame(
        gbifID = 1:2, species = "A a",
        stringsAsFactors = FALSE
      )
    },
    .gbif_zip_intact = function(...) list(ok = TRUE, reason = NA_character_),
    .gbif_declared_size = function(...) NULL
  )
  msgs <- capture_messages(
    out <- download_gbif_occurrences(
      keys = 1L, geometry = "POLYGON", year_range = "2000,2024",
      cache_dir = cache_dir, gbif_user = "u", gbif_pwd = "p", gbif_email = "e@x.org"
    )
  )
  expect_equal(nrow(out), 2L)
  expect_true(any(grepl("no new request", paste(msgs, collapse = ""))))
})

test_that("geometry = NULL is a global download: no within predicate, cache signs g0", {
  # Regression for 2026-09-05: fetch_gbif_occurrences() has supported
  # geometry = NULL since 2026-07 (check_geographic_outliers() needs a species'
  # whole global range), but this backend rejected it -- so routing that call
  # through get_gbif_occurrences() died at the 50-key threshold with
  # "'geometry' must be a single non-empty WKT string".
  # S6: the request body is built by TaxaFetch (not rgbif's pred_*()), so the
  # check reads the body that reaches occ_download().
  seen <- new.env()
  seen$body <- NULL
  local_mocked_bindings(
    occ_download = function(..., body = NULL) {
      seen$body <- body
      stop("STOP_AFTER_PREDICATES")
    },
    .package = "rgbif"
  )
  .types <- function() {
    TaxaFetch:::.gbif_walk_predicates(jsonlite::fromJSON(seen$body, simplifyVector = FALSE)$predicate)$type
  }
  expect_error(
    suppressMessages(download_gbif_occurrences(
      keys = c(1L, 2L), geometry = NULL, year_range = "2000,2024",
      cache_dir = NULL, gbif_user = "u", gbif_pwd = "p", gbif_email = "e@x.org"
    )),
    "STOP_AFTER_PREDICATES"
  )
  expect_false("within" %in% .types())

  # the cache signature must not choke on NULL (nchar(NULL) is integer(0))
  pth <- TaxaFetch:::.gbif_dl_meta_path(tempdir(),
    keys = c(1L, 2L),
    geometry = NULL, year_range = "2000,2024"
  )
  expect_match(basename(pth), "_g0_")

  # and a real WKT still restricts
  expect_error(
    suppressMessages(download_gbif_occurrences(
      keys = 1L, geometry = "POLYGON((0 0,1 0,1 1,0 0))", year_range = "2000,2024",
      cache_dir = NULL, gbif_user = "u", gbif_pwd = "p", gbif_email = "e@x.org"
    )),
    "STOP_AFTER_PREDICATES"
  )
  expect_true("within" %in% .types())
})

# =============================================================================
# Download-request retry + verified-cache fallback (2026-09-10). Motivated by a
# real GreatLakes run dying at Step 3 on GBIF's own "HTTP 503 Backend fetch
# failed" while a verified 1.1 MB zip for the identical query sat in the cache.
# =============================================================================

.gbif_503 <- function(...) stop("[\n  \"HTTP 503 Backend fetch failed\",\n  \"Request XID: 141370626077\"\n]")

test_that("a transient 503 at submission is retried and then succeeds", {
  cache_dir <- tempfile("gbif_retry_")
  dir.create(cache_dir, recursive = TRUE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  calls <- 0L
  new_dl_key <- "2222222-999999999999999"
  testthat::local_mocked_bindings(
    occ_download = function(...) {
      calls <<- calls + 1L
      if (calls < 3L) .gbif_503()
      new_dl_key
    },
    occ_download_wait = function(...) invisible(NULL),
    occ_download_get = function(key, path, overwrite = TRUE) {
      .make_fake_gbif_zip_named(path, key)
      invisible(NULL)
    },
    .package = "rgbif"
  )
  out <- suppressMessages(download_gbif_occurrences(
    keys = 100L, geometry = "POLYGON((0 0,0 1,1 1,1 0,0 0))", year_range = "2000,2024",
    cache_dir = cache_dir, submit_wait = 0,
    gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
  ))
  expect_equal(calls, 3L)
  expect_equal(attr(out, "download_key"), new_dl_key)
  expect_false(attr(out, "served_from_cache_after_failure"))
})

test_that("with overwrite = TRUE and GBIF down, the verified cached zip is used with a loud warning", {
  cache_dir <- tempfile("gbif_fallback_")
  dir.create(cache_dir, recursive = TRUE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  old_zip <- .make_fake_gbif_zip(cache_dir)
  keys <- 100L
  geometry <- "POLYGON((0 0,0 1,1 1,1 0,0 0))"
  year_range <- "2000,2024"
  meta_path <- TaxaFetch:::.gbif_dl_meta_path(cache_dir, keys, geometry, year_range)
  saveRDS(list(dl_key = "0000000-000000000000000", zip_path = old_zip, timestamp = Sys.time() - 3600), meta_path)
  calls <- 0L
  testthat::local_mocked_bindings(
    occ_download = function(...) {
      calls <<- calls + 1L
      .gbif_503()
    },
    occ_download_meta = function(...) stop("offline"),
    occ_download_get = function(...) stop("must not download"),
    .package = "rgbif"
  )
  expect_warning(
    out <- suppressMessages(download_gbif_occurrences(
      keys = keys, geometry = geometry, year_range = year_range,
      cache_dir = cache_dir, overwrite = TRUE, submit_attempts = 2L, submit_wait = 0,
      gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
    )),
    "USING THE VERIFIED CACHED ZIP"
  )
  expect_equal(calls, 2L)
  expect_true(attr(out, "served_from_cache_after_failure"))
  expect_equal(attr(out, "download_key"), "0000000-000000000000000")
  expect_true(file.exists(old_zip)) # the cache is the live zip again, not an orphan
  expect_equal(readRDS(meta_path)$dl_key, "0000000-000000000000000")
  expect_gt(nrow(out), 0L)
})

test_that("on_submit_failure = 'error' fails even with a verified cache; no cache always fails", {
  cache_dir <- tempfile("gbif_fallback_err_")
  dir.create(cache_dir, recursive = TRUE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  old_zip <- .make_fake_gbif_zip(cache_dir)
  keys <- 100L
  geometry <- "POLYGON((0 0,0 1,1 1,1 0,0 0))"
  year_range <- "2000,2024"
  meta_path <- TaxaFetch:::.gbif_dl_meta_path(cache_dir, keys, geometry, year_range)
  saveRDS(list(dl_key = "0000000-000000000000000", zip_path = old_zip, timestamp = Sys.time()), meta_path)
  testthat::local_mocked_bindings(
    occ_download = function(...) .gbif_503(),
    occ_download_meta = function(...) stop("offline"),
    .package = "rgbif"
  )
  expect_error(
    suppressMessages(suppressWarnings(download_gbif_occurrences(
      keys = keys, geometry = geometry, year_range = year_range,
      cache_dir = cache_dir, overwrite = TRUE, submit_attempts = 2L, submit_wait = 0,
      on_submit_failure = "error",
      gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
    ))),
    "GBIF rejected the download request 2 time"
  )
  expect_error(
    suppressMessages(download_gbif_occurrences(
      keys = 101L, geometry = geometry, year_range = year_range,
      cache_dir = cache_dir, submit_attempts = 2L, submit_wait = 0,
      gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
    )),
    "no verified cached zip"
  )
})

test_that("a non-transient submission error (bad credentials) is raised at once, not retried", {
  cache_dir <- tempfile("gbif_auth_")
  dir.create(cache_dir, recursive = TRUE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  calls <- 0L
  testthat::local_mocked_bindings(
    occ_download = function(...) {
      calls <<- calls + 1L
      stop("HTTP 401 Unauthorized")
    },
    .package = "rgbif"
  )
  expect_error(
    suppressMessages(download_gbif_occurrences(
      keys = 100L, geometry = "POLYGON((0 0,0 1,1 1,1 0,0 0))", year_range = "2000,2024",
      cache_dir = cache_dir, submit_wait = 0,
      gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
    )),
    "does not look transient"
  )
  expect_equal(calls, 1L)
})

test_that("a thrown transfer error at occ_download_get() is retried, then falls back to the verified cache", {
  cache_dir <- tempfile("gbif_get_fallback_")
  dir.create(cache_dir, recursive = TRUE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  old_zip <- .make_fake_gbif_zip(cache_dir)
  keys <- 100L
  geometry <- "POLYGON((0 0,0 1,1 1,1 0,0 0))"
  year_range <- "2000,2024"
  meta_path <- TaxaFetch:::.gbif_dl_meta_path(cache_dir, keys, geometry, year_range)
  saveRDS(list(dl_key = "0000000-000000000000000", zip_path = old_zip, timestamp = Sys.time() - 3600), meta_path)
  gets <- 0L
  testthat::local_mocked_bindings(
    occ_download = function(...) "3333333-999999999999999",
    occ_download_wait = function(...) invisible(NULL),
    occ_download_meta = function(...) stop("offline"),
    occ_download_get = function(...) {
      gets <<- gets + 1L
      stop("Timeout was reached [occurrence-download.gbif.org]: Connection timed out after 10002 milliseconds")
    },
    .package = "rgbif"
  )
  expect_warning(
    out <- suppressMessages(download_gbif_occurrences(
      keys = keys, geometry = geometry, year_range = year_range,
      cache_dir = cache_dir, overwrite = TRUE, submit_attempts = 3L, submit_wait = 0,
      gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
    )),
    "could not be fetched in 3 attempt"
  )
  expect_equal(gets, 3L)
  expect_true(attr(out, "served_from_cache_after_failure"))
  expect_equal(attr(out, "download_key"), "0000000-000000000000000")
  expect_true(file.exists(old_zip))
  expect_equal(readRDS(meta_path)$dl_key, "0000000-000000000000000") # metadata untouched
  expect_gt(nrow(out), 0L)
})

test_that("a thrown transfer error with no cache errors after all attempts and names the prepared key", {
  cache_dir <- tempfile("gbif_get_err_")
  dir.create(cache_dir, recursive = TRUE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  testthat::local_mocked_bindings(
    occ_download = function(...) "4444444-999999999999999",
    occ_download_wait = function(...) invisible(NULL),
    occ_download_meta = function(...) stop("offline"),
    occ_download_get = function(...) stop("Connection timed out"),
    .package = "rgbif"
  )
  expect_error(
    suppressMessages(download_gbif_occurrences(
      keys = 100L, geometry = "POLYGON((0 0,0 1,1 1,1 0,0 0))", year_range = "2000,2024",
      cache_dir = cache_dir, submit_attempts = 2L, submit_wait = 0,
      gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
    )),
    "4444444-999999999999999.*no verified cached zip"
  )
})

test_that("a transient timeout while polling status is retried, then the download proceeds", {
  cache_dir <- tempfile("gbif_poll_")
  dir.create(cache_dir, recursive = TRUE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  polls <- 0L
  key <- "5555555-999999999999999"
  testthat::local_mocked_bindings(
    occ_download = function(...) key,
    occ_download_wait = function(...) {
      polls <<- polls + 1L
      if (polls < 3L) stop("Timeout was reached [api.gbif.org]: Connection timed out after 10003 milliseconds")
      invisible(NULL)
    },
    occ_download_meta = function(...) stop("offline"),
    occ_download_get = function(k, path, overwrite = TRUE) {
      .make_fake_gbif_zip_named(path, k)
      invisible(NULL)
    },
    .package = "rgbif"
  )
  out <- suppressMessages(download_gbif_occurrences(
    keys = 100L, geometry = "POLYGON((0 0,0 1,1 1,1 0,0 0))", year_range = "2000,2024",
    cache_dir = cache_dir, submit_wait = 0,
    gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
  ))
  expect_equal(polls, 3L)
  expect_equal(attr(out, "download_key"), key)
})

test_that("a poll that never succeeds records the prepared key, and the re-run fetches it without a new request", {
  cache_dir <- tempfile("gbif_pending_")
  dir.create(cache_dir, recursive = TRUE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  keys <- 100L
  geometry <- "POLYGON((0 0,0 1,1 1,1 0,0 0))"
  year_range <- "2000,2024"
  key <- "6666666-999999999999999"
  requests <- 0L
  testthat::local_mocked_bindings(
    occ_download = function(...) {
      requests <<- requests + 1L
      key
    },
    occ_download_wait = function(...) stop("Timeout was reached [api.gbif.org]"),
    occ_download_meta = function(...) stop("offline"),
    .package = "rgbif"
  )
  expect_error(
    suppressMessages(download_gbif_occurrences(
      keys = keys, geometry = geometry, year_range = year_range,
      cache_dir = cache_dir, submit_attempts = 2L, submit_wait = 0,
      gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
    )),
    "recorded in the cache metadata"
  )
  meta_path <- TaxaFetch:::.gbif_dl_meta_path(cache_dir, keys, geometry, year_range)
  expect_true(file.exists(meta_path))
  expect_true(isTRUE(readRDS(meta_path)$pending))
  expect_equal(requests, 1L)

  # Re-run: GBIF is back. No new request may be submitted; the pending key is fetched.
  testthat::local_mocked_bindings(
    occ_download = function(...) stop("must not submit a new request"),
    occ_download_wait = function(...) invisible(NULL),
    occ_download_meta = function(...) stop("offline"),
    occ_download_get = function(k, path, overwrite = TRUE) {
      .make_fake_gbif_zip_named(path, k)
      invisible(NULL)
    },
    .package = "rgbif"
  )
  out <- suppressMessages(download_gbif_occurrences(
    keys = keys, geometry = geometry, year_range = year_range,
    cache_dir = cache_dir, overwrite = TRUE, submit_wait = 0,
    gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
  ))
  expect_equal(attr(out, "download_key"), key)
  expect_false(isTRUE(readRDS(meta_path)$pending))
  expect_gt(nrow(out), 0L)
})

# =============================================================================
# Dead pending keys (2026-09-13): clear and resubmit in the same call
# =============================================================================

test_that(paste0(
  "a pending key whose poll dies non-transiently is cleared and a fresh ",
  "request is submitted in the same call"
), {
  cache_dir <- tempfile("gbif_dead_pending_")
  dir.create(cache_dir, recursive = TRUE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  keys <- 100L
  geometry <- "POLYGON((0 0,0 1,1 1,1 0,0 0))"
  year_range <- "2000,2024"
  dead_key <- "7777777-999999999999999"
  new_key <- "8888888-999999999999999"

  meta_path <- TaxaFetch:::.gbif_dl_meta_path(cache_dir, keys, geometry, year_range)
  dir.create(dirname(meta_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(
    list(
      dl_key = dead_key, zip_path = file.path(cache_dir, paste0(dead_key, ".zip")),
      timestamp = Sys.time(), pending = TRUE
    ),
    meta_path
  )

  submits <- 0L
  testthat::local_mocked_bindings(
    occ_download = function(...) {
      submits <<- submits + 1L
      new_key
    },
    occ_download_wait = function(dl_key, ...) {
      if (identical(dl_key, dead_key)) stop("404 Not Found: download key does not exist")
      invisible(NULL)
    },
    occ_download_meta = function(...) stop("offline"),
    occ_download_get = function(k, path, overwrite = TRUE) {
      .make_fake_gbif_zip_named(path, k)
      invisible(NULL)
    },
    .package = "rgbif"
  )

  out <- suppressMessages(download_gbif_occurrences(
    keys = keys, geometry = geometry, year_range = year_range,
    cache_dir = cache_dir, submit_wait = 0,
    gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
  ))

  expect_equal(submits, 1L) # exactly one fresh request, not a retry loop
  expect_equal(attr(out, "download_key"), new_key)
  final_meta <- readRDS(meta_path)
  expect_false(isTRUE(final_meta$pending)) # the dead key's pending flag is gone
  expect_equal(final_meta$dl_key, new_key) # and the cache now points at the live key
  expect_gt(nrow(out), 0L)
})

test_that(paste0(
  "a pending key older than pending_max_age_days is abandoned without ",
  "polling it, and a fresh request is submitted"
), {
  cache_dir <- tempfile("gbif_stale_pending_")
  dir.create(cache_dir, recursive = TRUE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  keys <- 100L
  geometry <- "POLYGON((0 0,0 1,1 1,1 0,0 0))"
  year_range <- "2000,2024"
  old_key <- "9999999-999999999999999"
  new_key <- "1010101-999999999999999"

  meta_path <- TaxaFetch:::.gbif_dl_meta_path(cache_dir, keys, geometry, year_range)
  dir.create(dirname(meta_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(
    list(
      dl_key = old_key, zip_path = file.path(cache_dir, paste0(old_key, ".zip")),
      timestamp = Sys.time() - 40 * 86400, pending = TRUE # 40 days old > default 30
    ),
    meta_path
  )

  submits <- 0L
  waited_keys <- character(0)
  testthat::local_mocked_bindings(
    occ_download = function(...) {
      submits <<- submits + 1L
      new_key
    },
    occ_download_wait = function(dl_key, ...) {
      waited_keys <<- c(waited_keys, dl_key)
      invisible(NULL)
    },
    occ_download_meta = function(...) stop("offline"),
    occ_download_get = function(k, path, overwrite = TRUE) {
      .make_fake_gbif_zip_named(path, k)
      invisible(NULL)
    },
    .package = "rgbif"
  )

  out <- suppressMessages(download_gbif_occurrences(
    keys = keys, geometry = geometry, year_range = year_range,
    cache_dir = cache_dir, submit_wait = 0,
    gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
  ))

  expect_false(old_key %in% waited_keys) # the stale key was never polled
  expect_true(new_key %in% waited_keys) # only the fresh key's own poll ran
  expect_equal(submits, 1L)
  expect_equal(attr(out, "download_key"), new_key)
  expect_gt(nrow(out), 0L)
})

test_that("pending_max_age_days = NULL always polls a pending key first, no matter how old", {
  cache_dir <- tempfile("gbif_stale_pending_nullage_")
  dir.create(cache_dir, recursive = TRUE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  keys <- 100L
  geometry <- "POLYGON((0 0,0 1,1 1,1 0,0 0))"
  year_range <- "2000,2024"
  old_key <- "1212121-999999999999999"

  meta_path <- TaxaFetch:::.gbif_dl_meta_path(cache_dir, keys, geometry, year_range)
  dir.create(dirname(meta_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(
    list(
      dl_key = old_key, zip_path = file.path(cache_dir, paste0(old_key, ".zip")),
      timestamp = Sys.time() - 400 * 86400, pending = TRUE
    ),
    meta_path
  )

  waited_keys <- character(0)
  testthat::local_mocked_bindings(
    occ_download = function(...) stop("must not submit a new request"),
    occ_download_wait = function(dl_key, ...) {
      waited_keys <<- c(waited_keys, dl_key)
      invisible(NULL)
    },
    occ_download_meta = function(...) stop("offline"),
    occ_download_get = function(k, path, overwrite = TRUE) {
      .make_fake_gbif_zip_named(path, k)
      invisible(NULL)
    },
    .package = "rgbif"
  )

  out <- suppressMessages(download_gbif_occurrences(
    keys = keys, geometry = geometry, year_range = year_range,
    cache_dir = cache_dir, submit_wait = 0, pending_max_age_days = NULL,
    gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
  ))

  expect_true(old_key %in% waited_keys)
  expect_equal(attr(out, "download_key"), old_key)
  expect_gt(nrow(out), 0L)
})

test_that("pending_max_age_days validates its input", {
  expect_error(
    download_gbif_occurrences(
      keys = 1L, geometry = "POLYGON((0 0,0 1,1 1,1 0,0 0))",
      pending_max_age_days = -1,
      gbif_user = "u", gbif_pwd = "p", gbif_email = "e@example.com"
    ),
    regexp = "pending_max_age_days"
  )
})

# =============================================================================
# LAST test in the file: the top-level count mocks above must still be active
# here, i.e. they applied through the WHOLE file, not only to the first test.
# If testthat ever scoped them to one test, every download test above would
# have reached the network instead (and warned count_unchecked).
# =============================================================================
test_that("LAST test: the file-level count mocks are still active at the end of the file", {
  expect_equal(TaxaFetch:::.gbif_expected_count(), c(1, 1))
  expect_equal(TaxaFetch:::.gbif_prepared_total("any"), 1)
})

options(.op_bb) # S6b 6.5: restore (see the top of this file)

# ---- 1.0 security hardening, fix 4 (Kevin 12-29 "2a"): GBIF credentials never pass through in error text ----------------
# Before: rgbif's error text was passed on (messages, warnings, stop(), stored failure objects) unredacted, so a password
# echoed by rgbif or curl would be shown. Now the values of GBIF_PWD, GBIF_USER and GBIF_EMAIL (and the credentials passed
# as arguments) are replaced by ***REDACTED*** (the TaxaTools::call_api() pattern); an EMPTY value is never used as a pattern.
.gbif_env_keep <- function() {
  old <- Sys.getenv(c("GBIF_PWD", "GBIF_USER", "GBIF_EMAIL"), unset = NA)
  function() for (k in names(old)) if (is.na(old[[k]])) Sys.unsetenv(k) else do.call(Sys.setenv, stats::setNames(list(old[[k]]), k))
}
PLANT_MSG <- "401 Unauthorized https://planted_user:Pl4nted pw!@api.gbif.org/v1/occurrence/download/request for planted@example.org"

test_that("PLANTED sec-4: a planted GBIF password, user and email come out redacted (raw, URL-encoded, whitespace-collapsed)", {
  restore <- .gbif_env_keep(); on.exit(restore(), add = TRUE)
  Sys.setenv(GBIF_PWD = "Pl4nted pw!", GBIF_USER = "planted_user", GBIF_EMAIL = "planted@example.org")
  out <- TaxaFetch:::.redact_gbif_secrets(PLANT_MSG)
  for (s in c("Pl4nted pw!", "planted_user", "planted@example.org")) expect_false(grepl(s, out, fixed = TRUE))
  expect_match(out, "api.gbif.org/v1/occurrence/download/request", fixed = TRUE)
  expect_match(out, "***REDACTED***", fixed = TRUE)
  expect_false(grepl("Pl4nted", TaxaFetch:::.redact_gbif_secrets("url ...Pl4nted%20pw%21@api..."), fixed = TRUE))
  Sys.setenv(GBIF_PWD = "Pl4nted \t pw!")   # a password with a run of whitespace, in a message whose whitespace was collapsed
  expect_false(grepl("Pl4nted", TaxaFetch:::.redact_gbif_secrets("collapsed Pl4nted pw! text"), fixed = TRUE))
  # credentials passed as arguments, not in the environment
  expect_identical(TaxaFetch:::.redact_gbif_secrets("x arg_only_pw y", c("arg_only_pw", NA)), "x ***REDACTED*** y")
})

test_that("PLANTED sec-4: EMPTY credential values redact nothing (an empty pattern would match everywhere)", {
  restore <- .gbif_env_keep(); on.exit(restore(), add = TRUE)
  Sys.setenv(GBIF_PWD = "", GBIF_USER = "", GBIF_EMAIL = "")
  expect_identical(TaxaFetch:::.redact_gbif_secrets(PLANT_MSG), PLANT_MSG)
  expect_identical(TaxaFetch:::.redact_gbif_secrets(PLANT_MSG, c("", NA_character_)), PLANT_MSG)
  Sys.unsetenv(c("GBIF_PWD", "GBIF_USER", "GBIF_EMAIL"))
  expect_identical(TaxaFetch:::.redact_gbif_secrets(PLANT_MSG), PLANT_MSG)
})

test_that("PLANTED sec-4: a rejected download request, a dead poll and a retried request never echo the password", {
  restore <- .gbif_env_keep(); on.exit(restore(), add = TRUE)
  Sys.setenv(GBIF_PWD = "env_pw_PLANT", GBIF_USER = "", GBIF_EMAIL = "")
  local_mocked_bindings(occ_download = function(...) stop("401 Unauthorized for user u with password arg_pw_PLANT and env_pw_PLANT"),
                        occ_download_wait = function(...) stop("killed: request by env_pw_PLANT"), .package = "rgbif")
  e <- expect_error(TaxaFetch:::.gbif_submit_with_retry(list(), list(user = "u_arg", pwd = "arg_pw_PLANT", email = "e@x.org"),
                                                        max_attempts = 1L), "GBIF rejected the download request")
  expect_false(grepl("PLANT", conditionMessage(e)))
  w <- TaxaFetch:::.gbif_wait_with_retry("KEY", status_ping = 1L, max_attempts = 1L)
  expect_s3_class(w, "gbif_poll_dead")
  expect_false(grepl("PLANT", conditionMessage(w$error)))       # the STORED failure object is redacted too
  # a transient failure: the retry message is redacted, and so is the returned failure
  local_mocked_bindings(occ_download = function(...) stop("503 Service Unavailable; pwd=arg_pw_PLANT"), .package = "rgbif")
  msgs <- capture_messages(f <- TaxaFetch:::.gbif_submit_with_retry(list(), list(pwd = "arg_pw_PLANT"), max_attempts = 2L, waits = 0))
  expect_true(any(grepl("attempt 1 of 2", msgs)))
  expect_false(any(grepl("PLANT", msgs)))
  expect_s3_class(f, "gbif_submit_failure")
  expect_false(grepl("PLANT", conditionMessage(f$error)))
})

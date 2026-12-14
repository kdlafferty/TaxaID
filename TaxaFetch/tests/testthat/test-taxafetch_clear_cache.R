# test-taxafetch_clear_cache.R
# Tests for taxafetch_clear_cache() and its shared internal inventory helper.
# Fully offline -- everything operates on tempfile() directories.

test_that("taxafetch_clear_cache validates its arguments", {
  d <- tempfile("empty_cache_")   # never the user's own cache directory
  expect_error(taxafetch_clear_cache(cache_dir = 1L), "cache_dir")
  expect_error(taxafetch_clear_cache(cache_dir = d, older_than_days = -1), "older_than_days")
  expect_error(taxafetch_clear_cache(cache_dir = d, older_than_days = "a"), "older_than_days")
  expect_error(taxafetch_clear_cache(cache_dir = d, dry_run = "yes"), "dry_run")
})

test_that("taxafetch_clear_cache validates its arguments BEFORE reading the cache directory", {
  # A directory holding a non-cache file makes the listing stop; a bad argument must be reported first.
  d <- tempfile("cache_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  writeLines("y", file.path(d, "not_a_cache_file.txt"))
  expect_error(taxafetch_clear_cache(cache_dir = d, older_than_days = -1), "older_than_days")
  expect_error(taxafetch_clear_cache(cache_dir = d, older_than_days = "a"), "older_than_days")
  expect_error(taxafetch_clear_cache(cache_dir = d, dry_run = "yes"), "dry_run")
  expect_error(taxafetch_clear_cache(cache_dir = d, force = NA), "force")
})

test_that("taxafetch_clear_cache lists and clears check_geographic_outliers()' verdict cache", {
  # check_geographic_outliers() writes gbif_outlier_verdicts_<hash>.rds into the same default cache directory.
  d <- tempfile("cache_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  f <- file.path(d, "gbif_outlier_verdicts_d226f03667cc5d8259fcaac069f42173.rds")
  saveRDS(list(), f)
  out <- taxafetch_clear_cache(cache_dir = d, dry_run = TRUE)
  expect_identical(basename(out$path), basename(f))
  expect_true(file.exists(f))
  taxafetch_clear_cache(cache_dir = d, dry_run = FALSE)
  expect_false(file.exists(f))
})

test_that("taxafetch_clear_cache lists and clears the GBIF count and species-classification caches", {
  # fetch_gbif_occurrence_counts() and plan_gbif_fetch() write these into the same default cache directory.
  d <- tempfile("cache_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  f1 <- file.path(d, "gbif_counts_0123456789abcdef.rds")
  f2 <- file.path(d, "gbif_species_classification.rds")
  saveRDS(list(), f1)
  saveRDS(list(), f2)
  out <- taxafetch_clear_cache(cache_dir = d, dry_run = TRUE)
  expect_setequal(basename(out$path), basename(c(f1, f2)))
  taxafetch_clear_cache(cache_dir = d, dry_run = FALSE)
  expect_false(file.exists(f1))
  expect_false(file.exists(f2))
})

test_that("taxafetch_clear_cache reports and no-ops on an empty/nonexistent cache dir", {
  d <- tempfile("empty_cache_")
  expect_message(out <- taxafetch_clear_cache(cache_dir = d), "no cache files found")
  expect_equal(nrow(out), 0L)
})

test_that("taxafetch_clear_cache refuses a cache_dir holding a non-cache file unless force = TRUE", {
  d <- tempfile("cache_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  f1 <- file.path(d, "0000000-000000000000000.zip")
  writeLines("x", f1)
  f2 <- file.path(d, "gbif_dl_1k_s1_g1_2000_meta.rds")
  saveRDS(list(), f2)
  f3 <- file.path(d, "not_a_cache_file.txt")
  writeLines("y", f3)

  expect_error(
    taxafetch_clear_cache(cache_dir = d, dry_run = TRUE),
    "not_a_cache_file\\.txt"
  )
  expect_true(file.exists(f1))
  expect_true(file.exists(f2))
  expect_true(file.exists(f3))

  out <- taxafetch_clear_cache(cache_dir = d, dry_run = TRUE, force = TRUE)
  expect_setequal(basename(out$path), c(basename(f1), basename(f2)))
  expect_true(file.exists(f1))
  expect_true(file.exists(f2))
  expect_true(file.exists(f3)) # dry_run = TRUE: nothing is deleted either way

  taxafetch_clear_cache(cache_dir = d, dry_run = FALSE, force = TRUE)
  expect_false(file.exists(f1))
  expect_false(file.exists(f2))
  expect_true(file.exists(f3)) # non-cache file survives even a real clear
})

test_that("taxafetch_clear_cache(dry_run = FALSE) actually deletes matching files", {
  d <- tempfile("cache_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  f1 <- file.path(d, "0000000-000000000000000.zip")
  writeLines("x", f1)
  f2 <- file.path(d, "gbif_fetch_1k_s1_g1_2000_l10.rds")
  saveRDS(list(), f2)

  out <- taxafetch_clear_cache(cache_dir = d, dry_run = FALSE)
  expect_equal(nrow(out), 2L)
  expect_false(file.exists(f1))
  expect_false(file.exists(f2))
})

test_that("taxafetch_clear_cache(older_than_days=) only targets stale files", {
  d <- tempfile("cache_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  old_f <- file.path(d, "old.zip")
  writeLines("x", old_f)
  Sys.setFileTime(old_f, Sys.time() - 100 * 86400)
  new_f <- file.path(d, "new.zip")
  writeLines("y", new_f)

  out <- taxafetch_clear_cache(cache_dir = d, older_than_days = 30, dry_run = FALSE)
  expect_equal(basename(out$path), "old.zip")
  expect_false(file.exists(old_f))
  expect_true(file.exists(new_f))
})

test_that("taxafetch_clear_cache reports a no-match message when older_than_days excludes everything", {
  d <- tempfile("cache_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  writeLines("x", file.path(d, "fresh.zip"))

  expect_message(
    out <- taxafetch_clear_cache(cache_dir = d, older_than_days = 9999, dry_run = TRUE),
    "no cache files match"
  )
  expect_equal(nrow(out), 0L)
})

# list_cache_files() itself is tested generically in TaxaTools; these two
# tests only pin down TaxaFetch's OWN pattern set (.taxafetch_cache_patterns).

test_that(".taxafetch_cache_patterns recognizes every real TaxaFetch cache file shape", {
  d <- tempfile("cache_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  writeLines("x", file.path(d, "0000000-000000000000000.zip"))
  writeLines("x", file.path(d, "gbif_dl_1k_s1_g1_2000_meta.rds"))
  writeLines("x", file.path(d, "gbif_fetch_1k_s1_g1_2000_l10.rds"))
  writeLines("x", file.path(d, "12345.geojson"))
  writeLines("x", file.path(d, "openalex_cache_abc123.rds"))
  writeLines("x", file.path(d, "not_cache.txt"))
  writeLines("x", file.path(d, "random_other.rds"))

  expect_error(
    TaxaTools::list_cache_files(d, TaxaFetch:::.taxafetch_cache_patterns),
    "not_cache\\.txt.*random_other\\.rds|random_other\\.rds.*not_cache\\.txt"
  )

  inv <- TaxaTools::list_cache_files(d, TaxaFetch:::.taxafetch_cache_patterns, force = TRUE)
  expect_setequal(
    basename(inv$path),
    c(
      "0000000-000000000000000.zip", "gbif_dl_1k_s1_g1_2000_meta.rds",
      "gbif_fetch_1k_s1_g1_2000_l10.rds", "12345.geojson", "openalex_cache_abc123.rds"
    )
  )
  expect_true(file.exists(file.path(d, "not_cache.txt")))
  expect_true(file.exists(file.path(d, "random_other.rds")))
})

# =============================================================================
# orphans_only (2026-09-03) -- "keep the most recent cache per query, remove
# only stale leftovers never cleaned up by a pre-fix overwrite = TRUE run"
# =============================================================================

test_that("orphans_only validates its argument", {
  expect_error(taxafetch_clear_cache(orphans_only = "yes"), "orphans_only")
  expect_error(taxafetch_clear_cache(orphans_only = NA), "orphans_only")
})

test_that(".taxafetch_referenced_zips reads zip_path out of every meta.rds", {
  d <- tempfile("cache_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  z1 <- file.path(d, "AAA.zip")
  writeLines("x", z1)
  z2 <- file.path(d, "BBB.zip")
  writeLines("x", z2)
  saveRDS(
    list(dl_key = "AAA", zip_path = z1, timestamp = Sys.time()),
    file.path(d, "gbif_dl_1_meta.rds")
  )
  saveRDS(
    list(dl_key = "BBB", zip_path = z2, timestamp = Sys.time()),
    file.path(d, "gbif_dl_2_meta.rds")
  )

  refs <- TaxaFetch:::.taxafetch_referenced_zips(d)
  expect_setequal(basename(refs), c("AAA.zip", "BBB.zip"))
})

test_that("orphans_only removes only a zip no current meta.rds points to", {
  d <- tempfile("cache_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)

  # One query: an orphaned OLD zip (superseded, un-cleaned pre-fix leftover)
  # plus the CURRENT zip its meta.rds actually points to.
  old_zip <- file.path(d, "OLD.zip")
  writeLines("x", old_zip)
  new_zip <- file.path(d, "NEW.zip")
  writeLines("x", new_zip)
  saveRDS(
    list(dl_key = "NEW", zip_path = new_zip, timestamp = Sys.time()),
    file.path(d, "gbif_dl_1k_s1_g1_2000_meta.rds")
  )

  # A second, unrelated query, fully current (no orphan).
  other_zip <- file.path(d, "OTHER.zip")
  writeLines("x", other_zip)
  saveRDS(
    list(dl_key = "OTHER", zip_path = other_zip, timestamp = Sys.time()),
    file.path(d, "gbif_dl_2k_s2_g2_2000_meta.rds")
  )

  out <- taxafetch_clear_cache(cache_dir = d, orphans_only = TRUE, dry_run = TRUE)
  expect_equal(basename(out$path), "OLD.zip")

  taxafetch_clear_cache(cache_dir = d, orphans_only = TRUE, dry_run = FALSE)
  expect_false(file.exists(old_zip))
  expect_true(file.exists(new_zip))
  expect_true(file.exists(other_zip))
  # meta.rds files themselves are never touched by orphans_only.
  expect_true(file.exists(file.path(d, "gbif_dl_1k_s1_g1_2000_meta.rds")))
  expect_true(file.exists(file.path(d, "gbif_dl_2k_s2_g2_2000_meta.rds")))
})

test_that("orphans_only never targets checkpoint or geojson files", {
  d <- tempfile("cache_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  ckpt <- file.path(d, "gbif_fetch_1k_s1_g1_2000_l10.rds")
  saveRDS(list(), ckpt)
  geo <- file.path(d, "12345.geojson")
  writeLines("x", geo)
  writeLines("x", file.path(d, "CURRENT.zip"))
  saveRDS(
    list(dl_key = "CURRENT", zip_path = file.path(d, "CURRENT.zip"), timestamp = Sys.time()),
    file.path(d, "gbif_dl_1k_s1_g1_2000_meta.rds")
  )

  expect_message(
    out <- taxafetch_clear_cache(cache_dir = d, orphans_only = TRUE, dry_run = TRUE),
    "no orphaned zips found"
  )
  expect_equal(nrow(out), 0L)
  expect_true(file.exists(ckpt))
  expect_true(file.exists(geo))
})

test_that("orphans_only reports nothing to remove when every zip is current", {
  d <- tempfile("cache_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  z <- file.path(d, "AAA.zip")
  writeLines("x", z)
  saveRDS(
    list(dl_key = "AAA", zip_path = z, timestamp = Sys.time()),
    file.path(d, "gbif_dl_1_meta.rds")
  )

  expect_message(
    out <- taxafetch_clear_cache(cache_dir = d, orphans_only = TRUE, dry_run = TRUE),
    "no orphaned zips found"
  )
  expect_equal(nrow(out), 0L)
  expect_true(file.exists(z))
})

test_that("zips_only targets the zips and leaves metadata and checkpoints alone", {
  cd <- file.path(tempdir(), paste0("zonly_", as.integer(runif(1, 1, 1e9))))
  dir.create(cd, recursive = TRUE)
  z1 <- file.path(cd, "0000001-000000000000000.zip")
  writeBin(raw(2048), z1)
  z2 <- file.path(cd, "0000002-000000000000000.zip")
  writeBin(raw(2048), z2)
  m1 <- file.path(cd, "gbif_dl_1k_s1_g7_20002024_meta.rds")
  saveRDS(list(
    dl_key = "0000001-000000000000000", zip_path = z1,
    timestamp = Sys.time()
  ), m1)
  ck <- file.path(cd, "gbif_fetch_1k_s1_g7_20002024_l10000.rds")
  saveRDS(data.frame(a = 1), ck)

  res <- taxafetch_clear_cache(cache_dir = cd, zips_only = TRUE, dry_run = TRUE)
  expect_true(all(grepl("\\.zip$", basename(res$path))))
  expect_equal(nrow(res), 2L) # BOTH zips, incl. the referenced one

  taxafetch_clear_cache(cache_dir = cd, zips_only = TRUE)
  expect_false(file.exists(z1))
  expect_false(file.exists(z2))
  expect_true(file.exists(m1)) # key stays recoverable
  expect_true(file.exists(ck)) # checkpoints untouched
})

test_that("zips_only and orphans_only cannot be combined", {
  expect_error(
    taxafetch_clear_cache(cache_dir = tempdir(), zips_only = TRUE, orphans_only = TRUE),
    "not both"
  )
})

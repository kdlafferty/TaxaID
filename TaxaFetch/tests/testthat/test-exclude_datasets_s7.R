# S7 Q3 (decided 12-16): filter_gbif_quality(exclude_datasets =) removes named datasets, or named samplingProtocols of a
# dataset, matched exactly and case-insensitively (GBIF records SBTL_FISH_PISCO; its facet lists sbtl_fish_pisco). Every
# removal is audited ("excluded_dataset") and counted per table row. Real keys/protocols: PISCO f84538b9, read 12-16.
K <- "f84538b9-ec10-4a35-a12e-3b6a7f0b8f33"; K2 <- "8a1c2b3d-0000-4000-8000-000000000002"
.occ <- function() data.frame(
  datasetKey = c(K, K, K, K, K2, NA), samplingProtocol = c("SBTL_FISH_PISCO", "SBTL_SWATH_PISCO", "SBTL_FISH_OREGON",
  "SBTL_ROVINGDIVERSIZEFREQ_PISCO", "SBTL_FISH_PISCO", NA), decimalLatitude = 34.4, decimalLongitude = -119.7,
  occurrenceStatus = "PRESENT", basisOfRecord = "HUMAN_OBSERVATION", stringsAsFactors = FALSE)
.fq <- function(x, ex) suppressMessages(filter_gbif_quality(x, exclude_datasets = ex, exclude_edna = FALSE, bad_issues = character(0),
  max_coord_uncertainty = Inf, exclude_equal_coords = FALSE, exclude_near_zero = FALSE, exclude_near_gbif_hq = FALSE,
  exclude_country_centroid = FALSE, exclude_capital = FALSE, flag_institution = FALSE))

test_that("PLANTED: the fish protocols of K are removed (lower-case table, upper-case records); swath, other datasets and NA kept", {
  ex <- data.frame(datasetKey = K, samplingProtocol = c("sbtl_fish_pisco", "sbtl_fish_oregon", "sbtl_rovingdiversizefreq_pisco"))
  out <- .fq(.occ(), ex)
  expect_setequal(out$samplingProtocol, c("SBTL_SWATH_PISCO", "SBTL_FISH_PISCO", NA)) # K swath, K2 fish, the NA row
  expect_identical(out$datasetKey[out$samplingProtocol %in% "SBTL_FISH_PISCO"], K2)
  rr <- attr(out, "removed_records"); expect_identical(sum(rr$filter_reason == "excluded_dataset"), 3L)
  cnt <- attr(out, "excluded_dataset_counts")
  expect_identical(cnt$n_removed, c(1L, 1L, 1L))
})

test_that("samplingProtocol = NA removes the whole dataset; a row matching nothing reports 0", {
  out <- .fq(.occ(), data.frame(datasetKey = c(K, K2), samplingProtocol = c(NA, "sbtl_nothing")))
  expect_false(any(out$datasetKey %in% K))
  expect_identical(attr(out, "excluded_dataset_counts")$n_removed, c(4L, 0L))
})

test_that("guards: no datasetKey column, protocol rows without a samplingProtocol column, a non-UUID key, a bad table", {
  x <- .occ()
  expect_error(.fq(x[, setdiff(names(x), "datasetKey")], data.frame(datasetKey = K, samplingProtocol = NA)), "datasetKey")
  expect_error(.fq(x[, setdiff(names(x), "samplingProtocol")], data.frame(datasetKey = K, samplingProtocol = "sbtl_fish_pisco")),
               "samplingProtocol")
  expect_error(.fq(x, data.frame(datasetKey = "PISCO", samplingProtocol = NA)), "UUID")
  expect_error(.fq(x, "f84538b9-ec10-4a35-a12e-3b6a7f0b8f33"), "data frame")
  expect_identical(utils::tail(names(formals(filter_gbif_quality)), 1L), "exclude_datasets")
})

test_that("NULL (the default) changes nothing", {
  expect_identical(nrow(.fq(.occ(), NULL)), 6L)
})

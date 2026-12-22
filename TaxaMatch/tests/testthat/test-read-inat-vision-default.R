# Tests first (SPEC_REVIEW_R1R2_r2, rank 1 = S1r3 Part B): read_inaturalist_cv_output()
# default score_type = "vision". Written BEFORE the code. The v1 fixture uses the field
# names the live v1 score_image endpoint returns (measured 2026-12-15: vision_score and
# combined_score, NO "score" key), with vision order != combined order, so:
#   - base (default combined_score) FAILS T1.3;
#   - a literal flip to score_type = "score" also FAILS T1.3 (0 rows).

.write_inat_v1_json <- function(path, vision = c(3.0, 1.0), combined = c(10, 40),
                                score = NULL) {
  species <- c("Canis latrans", "Urocyon cinereoargenteus")
  results <- lapply(seq_along(species), function(i) {
    r <- list(taxon = list(name = species[i], rank = "species"))
    if (!is.null(vision))   r$vision_score   <- vision[i]
    if (!is.null(combined)) r$combined_score <- combined[i]
    if (!is.null(score))    r$score          <- score[i]
    r
  })
  writeLines(jsonlite::toJSON(list(results = results), auto_unbox = TRUE), path)
  invisible(path)
}

# The reader names the taxon column `species` (read_image_classifiers.R:636-645).
.score_of <- function(out, sp) {
  # Guard: a renamed column or an empty selection must FAIL, not compare numeric(0).
  testthat::expect_true("species" %in% names(out))
  sel <- out$score[out$species %in% sp]
  testthat::expect_gt(length(sel), 0L)
  sel
}

test_that("T1.3 default reads vision_score from a v1 response", {
  skip_if_not_installed("jsonlite")
  tmp <- withr::local_tempfile(fileext = ".json")
  .write_inat_v1_json(tmp)
  out <- read_inaturalist_cv_output(tmp)
  expect_equal(nrow(out), 2L)
  expect_equal(.score_of(out, "Canis latrans"), 3.0)
  expect_equal(.score_of(out, "Urocyon cinereoargenteus"), 1.0)
})

test_that("T1.3 'combined' reads combined_score", {
  skip_if_not_installed("jsonlite")
  tmp <- withr::local_tempfile(fileext = ".json")
  .write_inat_v1_json(tmp)
  out <- read_inaturalist_cv_output(tmp, score_type = "combined")
  expect_equal(.score_of(out, "Canis latrans"), 10)
  expect_equal(.score_of(out, "Urocyon cinereoargenteus"), 40)
})

test_that("T1.4 default falls back to the older 'score' field, never to combined_score", {
  skip_if_not_installed("jsonlite")
  tmp <- withr::local_tempfile(fileext = ".json")
  .write_inat_v1_json(tmp, vision = NULL, combined = c(0.9, 0.1), score = c(0.2, 0.6))
  out <- read_inaturalist_cv_output(tmp)
  expect_equal(.score_of(out, "Canis latrans"), 0.2)
  expect_equal(.score_of(out, "Urocyon cinereoargenteus"), 0.6)
})

test_that("T1.4 old values are accepted as aliases, with a message", {
  skip_if_not_installed("jsonlite")
  tmp <- withr::local_tempfile(fileext = ".json")
  .write_inat_v1_json(tmp, vision = c(3.0, 1.0), combined = c(10, 40))
  expect_message(read_inaturalist_cv_output(tmp, score_type = "score"), "vision")
  expect_message(read_inaturalist_cv_output(tmp, score_type = "combined_score"), "combined")
  out_s <- suppressMessages(read_inaturalist_cv_output(tmp, score_type = "score"))
  out_c <- suppressMessages(read_inaturalist_cv_output(tmp, score_type = "combined_score"))
  expect_equal(.score_of(out_s, "Canis latrans"), 3.0)
  expect_equal(.score_of(out_c, "Canis latrans"), 10)
})

test_that("T1.5 EMPTY: a file with no vision_score and no score gives 0 rows and a warning naming it", {
  skip_if_not_installed("jsonlite")
  tmp <- withr::local_tempfile(fileext = ".json")
  .write_inat_v1_json(tmp, vision = NULL, combined = c(10, 40), score = NULL)
  expect_warning(
    out <- suppressMessages(read_inaturalist_cv_output(tmp)),
    basename(tmp), fixed = TRUE
  )
  out <- suppressWarnings(suppressMessages(read_inaturalist_cv_output(tmp)))
  expect_equal(nrow(out), 0L)
})

test_that("score_type formal lists the new default first", {
  expect_identical(eval(formals(read_inaturalist_cv_output)$score_type)[1], "vision")
})

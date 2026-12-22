# Tests first (SPEC_REVIEW_R1R2_r2, rank 1 = S1r3): score_image_inat(score_source =).
# Written BEFORE the code. Fixtures are chosen so today's behaviour FAILS:
# vision order != combined order, and today's request carries lat/lng/observed_on.
# No network: httr::POST / content / status_code are mocked. lat, lng and
# observed_on are all supplied, so need_exif is FALSE and exiftool never runs.

.inat_parsed_fixture <- function(vision = c(3.0, 1.0), combined = c(10, 40)) {
  list(results = list(
    list(vision_score = vision[1], combined_score = combined[1], frequency_score = 0,
         taxon = list(name = "Canis latrans", rank = "species", id = 42069L)),
    list(vision_score = vision[2], combined_score = combined[2], frequency_score = 0,
         taxon = list(name = "Urocyon cinereoargenteus", rank = "species", id = 42076L))
  ))
}

.run_mocked_inat <- function(parsed, ...) {
  tmp_dir <- withr::local_tempdir(.local_envir = parent.frame())
  img <- file.path(tmp_dir, "obs1.jpg")
  writeBin(as.raw(c(0xFF, 0xD8, 0xFF, 0xD9)), img)  # never read by the mock
  calls <- new.env()
  calls$n <- 0L
  calls$body <- NULL
  testthat::local_mocked_bindings(
    POST = function(url, ..., body = NULL, encode = NULL) {
      calls$n <- calls$n + 1L
      calls$body <- body
      structure(list(), class = "response")
    },
    status_code = function(x) 200L,
    content = function(x, ...) parsed,
    .package = "httr",
    .env = parent.frame()
  )
  out <- score_image_inat(img, lat = 34.42, lng = -119.70,
                          observed_on = "2026-06-01", api_token = "x", ...)
  list(out = out, calls = calls)
}

test_that("T1.1 default score_source is 'vision': score_original = vision_score", {
  skip_if_not_installed("withr")
  r <- .run_mocked_inat(.inat_parsed_fixture())
  expect_equal(r$out$score_original, r$out$vision_score)
  expect_false(isTRUE(all.equal(r$out$score_original, r$out$combined_score)))
})

test_that("T1.1 'combined' keeps the old behaviour", {
  skip_if_not_installed("withr")
  r <- .run_mocked_inat(.inat_parsed_fixture(), score_source = "combined")
  expect_equal(r$out$score_original, r$out$combined_score)
})

test_that("T1.2 'vision' (default) sends the image WITHOUT location; output still carries it", {
  skip_if_not_installed("withr")
  r <- .run_mocked_inat(.inat_parsed_fixture())
  expect_equal(r$calls$n, 1L)
  expect_true("image" %in% names(r$calls$body))
  expect_false(any(c("lat", "lng", "observed_on") %in% names(r$calls$body)))
  expect_equal(unique(r$out$lat), 34.42)
  expect_equal(unique(r$out$lng), -119.70)
  expect_equal(unique(as.character(r$out$observed_on)), "2026-06-01")
})

test_that("T1.2 'combined' sends lat, lng and observed_on", {
  skip_if_not_installed("withr")
  r <- .run_mocked_inat(.inat_parsed_fixture(), score_source = "combined")
  expect_true(all(c("image", "lat", "lng", "observed_on") %in% names(r$calls$body)))
})

test_that("T1.2 a bad score_source errors before any POST", {
  skip_if_not_installed("withr")
  calls <- new.env(); calls$n <- 0L
  testthat::local_mocked_bindings(
    POST = function(...) { calls$n <- calls$n + 1L; structure(list(), class = "response") },
    .package = "httr"
  )
  tmp <- withr::local_tempfile(fileext = ".jpg")
  writeBin(as.raw(c(0xFF, 0xD8, 0xFF, 0xD9)), tmp)
  expect_error(score_image_inat(tmp, lat = 1, lng = 1, observed_on = "2026-06-01",
                                api_token = "x", score_source = "bad"))
  expect_equal(calls$n, 0L)
})

test_that("T1.5 EMPTY-ish: a missing vision_score gives NA (no fallback) and a message", {
  skip_if_not_installed("withr")
  parsed <- .inat_parsed_fixture()
  parsed$results[[2]]$vision_score <- NULL
  # Capture messages by hand: expect_message() returns the condition, not the value.
  msgs <- character()
  r <- withCallingHandlers(
    .run_mocked_inat(parsed),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("1 row", msgs)))
  expect_true(is.na(r$out$score_original[r$out$taxon_name == "Urocyon cinereoargenteus"]))
})

test_that("EMPTY: .apply_score_source keeps score_original when the score column is absent", {
  odd <- tibble::tibble(taxon_name = c("A b", "C d"), combined_score = c(1, 2))
  out_v <- suppressMessages(.apply_score_source(odd, "vision"))
  expect_true("score_original" %in% names(out_v))
  expect_true(all(is.na(out_v$score_original)))
  out_c <- .apply_score_source(odd[, "taxon_name"], "combined")
  expect_true("score_original" %in% names(out_c))
  expect_true(all(is.na(out_c$score_original)))
  zero <- .apply_score_source(odd[0, "taxon_name"], "vision")
  expect_true("score_original" %in% names(zero))
  expect_equal(nrow(zero), 0L)
})

test_that("score_source is the LAST formal", {
  f <- names(formals(score_image_inat))
  expect_identical(f[length(f)], "score_source")
})

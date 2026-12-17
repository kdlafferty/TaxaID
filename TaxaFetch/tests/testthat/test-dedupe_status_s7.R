# S7 Q4 (decided 12-16): occurrenceStatus joins dedupe_occurrences()'s occasion key, so an ABSENT/NOT_DETECTED row never
# replaces a present one at the same species x date x location; both are kept and the split is reported.
.occ <- function(status) data.frame(scientificName = "Sebastes mystinus", eventDate = "2024-06-25", decimalLatitude = 34.4,
  decimalLongitude = -119.7, occurrenceStatus = status, gbifID = seq_along(status), stringsAsFactors = FALSE)

test_that("PLANTED: a present and an absent row at one occasion both survive (absent listed first, so the old key kept it)", {
  out <- suppressMessages(dedupe_occurrences(.occ(c("NOT_DETECTED", "PRESENT"))))
  expect_identical(nrow(out), 2L)
  expect_setequal(out$occurrenceStatus, c("NOT_DETECTED", "PRESENT"))
  m <- testthat::capture_messages(dedupe_occurrences(.occ(c("NOT_DETECTED", "PRESENT"))))
  expect_true(any(grepl("1 occasion\\(s\\) hold both present and absent records", m)))
})

test_that("duplicates WITHIN one status still collapse; ABSENT and NOT_DETECTED are one status; DETECTED and NA are present", {
  expect_identical(nrow(suppressMessages(dedupe_occurrences(.occ(c("PRESENT", "DETECTED", NA))))), 1L)
  expect_identical(nrow(suppressMessages(dedupe_occurrences(.occ(c("ABSENT", "not_detected"))))), 1L)
})

test_that("without an occurrenceStatus column the key is unchanged", {
  x <- .occ(c("PRESENT", "PRESENT")); x$occurrenceStatus <- NULL
  expect_identical(nrow(suppressMessages(dedupe_occurrences(x))), 1L)
})

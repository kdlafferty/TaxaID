# Tests for dedupe_occurrences()'s date key: one occasion is one calendar day.
# The key is the ISO date part (YYYY-MM-DD) of date_col, so two reports of one
# species at one place on one day collapse whatever their times of day. A value
# that is not an ISO calendar date (a range, a month, free text, an impossible
# date) is matched as written and counted in a message. Planted: same day at
# different times (collapses), different days (stay apart), the empty case.

.day_occ <- function(dates, lon = -120.41, taxon = "Sebastes mystinus") {
  n <- if (length(dates)) max(length(dates), length(lon), length(taxon)) else 0L
  tibble::tibble(
    scientificName = rep_len(taxon, n),
    eventDate = rep_len(dates, n),
    decimalLatitude = 34.40,
    decimalLongitude = rep_len(lon, n)
  )
}

test_that("same species, same calendar day, same place: different times collapse to one", {
  df <- .day_occ(c("2026-06-01T09:15:00", "2026-06-01T16:40:00Z", "2026-06-01 07:00",
                   "2026-06-01T23:59:59-08:00"))
  res <- suppressMessages(dedupe_occurrences(df))
  expect_equal(nrow(res), 1L)
  expect_equal(res$eventDate, "2026-06-01T09:15:00") # first kept, as written
})

test_that("a plain date and a date-time on the same day collapse", {
  res <- suppressMessages(dedupe_occurrences(.day_occ(c("2026-06-01", "2026-06-01T10:00"))))
  expect_equal(nrow(res), 1L)
})

test_that("different calendar days stay separate occasions", {
  res <- suppressMessages(dedupe_occurrences(.day_occ(c("2026-06-01T09:00", "2026-06-02T09:00",
                                                        "2026-06-02"))))
  expect_equal(nrow(res), 2L)
  expect_equal(res$eventDate, c("2026-06-01T09:00", "2026-06-02T09:00"))
  # same day but another place (> ~100 m) or another species: separate
  expect_equal(nrow(suppressMessages(dedupe_occurrences(
    .day_occ(c("2026-06-01T09:00", "2026-06-01T10:00"), lon = c(-120.41, -120.42))))), 2L)
  expect_equal(nrow(suppressMessages(dedupe_occurrences(
    .day_occ(c("2026-06-01T09:00", "2026-06-01T10:00"), taxon = c("A b", "C d"))))), 2L)
})

test_that("a value that is not an ISO calendar date is matched as written and counted", {
  df <- .day_occ(c("2026-06-01/2026-06-03", "2026-06-01", "2026-06", "2026-06",
                   "2026-13-40T10:00", "2026-06-01T08:00"))
  expect_message(res <- dedupe_occurrences(df),
                 "4 record\\(s\\) .*not an ISO calendar date")
  # the range is not merged into its first day; the two identical "2026-06"
  # rows match as written; the impossible date stays as written; the plain
  # date and the date-time on 2026-06-01 collapse
  expect_equal(res$eventDate, c("2026-06-01/2026-06-03", "2026-06-01", "2026-06",
                                "2026-13-40T10:00"))
  # no such message when every value is an ISO calendar date
  msgs <- character(0)
  withCallingHandlers(dedupe_occurrences(.day_occ(c("2026-06-01T09:00", "2026-06-02"))),
                      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_false(any(grepl("not an ISO calendar date", msgs)))
})

test_that("Date and POSIXct columns are keyed by calendar day", {
  df <- .day_occ("x")[c(1, 1), ]
  df$eventDate <- as.POSIXct(c("2026-06-01 09:00:00", "2026-06-01 17:30:00"), tz = "UTC")
  expect_equal(nrow(suppressMessages(dedupe_occurrences(df))), 1L)
  df$eventDate <- as.POSIXct(c("2026-06-01 09:00:00", "2026-06-02 09:00:00"), tz = "UTC")
  expect_equal(nrow(suppressMessages(dedupe_occurrences(df))), 2L)
  df$eventDate <- as.Date(c("2026-06-01", "2026-06-01"))
  expect_equal(nrow(suppressMessages(dedupe_occurrences(df))), 1L)
})

test_that("empty case: a 0-row table returns 0 rows with no date message", {
  df <- .day_occ(character(0))
  expect_equal(nrow(df), 0L)
  msgs <- character(0)
  res <- withCallingHandlers(dedupe_occurrences(df),
                             message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_equal(nrow(res), 0L)
  expect_false(any(grepl("not an ISO calendar date", msgs)))
})

test_that("PLANTED POSIXct time zone (review rc1): the day is read in the column's own tz, else UTC -- never the session tz", {
  old_tz <- Sys.getenv("TZ", unset = NA)
  on.exit(if (is.na(old_tz)) Sys.unsetenv("TZ") else Sys.setenv(TZ = old_tz), add = TRUE)
  df <- .day_occ("x")[c(1, 1), ]
  # 2026-06-01 23:30 UTC and 2026-06-02 06:00 UTC: two UTC days, ONE Pacific day (16:30 and 23:00 PDT)
  t_utc <- c(as.numeric(as.POSIXct("2026-06-01 23:30:00", tz = "UTC")), as.numeric(as.POSIXct("2026-06-02 06:00:00", tz = "UTC")))
  df$eventDate <- .POSIXct(t_utc)           # no tzone attribute: keyed in UTC
  attr(df$eventDate, "tzone") <- NULL
  Sys.setenv(TZ = "America/Los_Angeles")
  n_pacific <- nrow(suppressMessages(dedupe_occurrences(df)))
  Sys.setenv(TZ = "UTC")
  n_utc <- nrow(suppressMessages(dedupe_occurrences(df)))
  expect_identical(n_pacific, 2L)           # before the fix: 1 (the session's Pacific day)
  expect_identical(n_utc, 2L)
  attr(df$eventDate, "tzone") <- ""         # an empty tzone is unset too
  Sys.setenv(TZ = "America/Los_Angeles")
  expect_identical(nrow(suppressMessages(dedupe_occurrences(df))), 2L)
  # the column's own tzone is used when it has one: in Pacific time the two are one day, whatever the session tz
  attr(df$eventDate, "tzone") <- "America/Los_Angeles"
  Sys.setenv(TZ = "UTC")
  expect_identical(nrow(suppressMessages(dedupe_occurrences(df))), 1L)
  # POSIXlt is read the same way
  df$eventDate <- as.POSIXlt(.POSIXct(t_utc, tz = "UTC"))
  Sys.setenv(TZ = "America/Los_Angeles")
  expect_identical(nrow(suppressMessages(dedupe_occurrences(df))), 2L)
  # empty case: a same-UTC-day pair collapses under any session tz
  df$eventDate <- .POSIXct(t_utc[c(2, 2)] - c(0, 3600))
  attr(df$eventDate, "tzone") <- NULL
  for (tz in c("UTC", "America/Los_Angeles", "Asia/Tokyo")) {
    Sys.setenv(TZ = tz)
    expect_identical(nrow(suppressMessages(dedupe_occurrences(df))), 1L)
  }
})

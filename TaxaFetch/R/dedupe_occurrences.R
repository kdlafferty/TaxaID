# ==============================================================================
# dedupe_occurrences.R
# TaxaFetch -- Remove duplicate/redundant occurrence records
# ==============================================================================

#' Remove Duplicate Occurrence Records
#'
#' Removes duplicate occurrence records from a single data frame via two
#' independent mechanisms -- an exact-ID match on \code{gbifID}, and a
#' content-based match on species x calendar day x coarse location. Deliberately
#' separate from \code{\link{stack_occurrences}}: deduplication is relevant
#' whether or not you are combining multiple sources, since duplicates can
#' occur entirely within a single fetch (see Details) -- a caller with only
#' one data source has no reason to skip this step, unlike
#' \code{stack_occurrences} itself.
#'
#' @param occurrence_data A single data frame of occurrence records, typically the
#'   output of \code{\link{get_gbif_occurrences}}, \code{\link{stack_occurrences}},
#'   or any other TaxaFetch source function.
#' @param collapse_duplicate_occasions Logical. Default \code{TRUE}. Collapse
#'   rows describing the same species x calendar day x location \emph{detection
#'   occasion} to one row, keeping the first. When an \code{occurrenceStatus}
#'   column is present, presence and absence (\code{ABSENT} or
#'   \code{NOT_DETECTED}) are different occasions: an absent row never replaces
#'   a present one, and occasions holding both are counted in a message.
#'   Unlike the \code{gbifID} check
#'   below (an exact-ID match, unambiguous), this is a content-based match --
#'   see Details for what it is for and why it defaults on.
#' @param taxon_col Character. Name of the taxon-identity column used to key
#'   \code{collapse_duplicate_occasions}. Default \code{"scientificName"} --
#'   every current TaxaFetch source (GBIF, DataONE, BioTime, literature/PDF)
#'   already produces this column under this exact name. Ignored if
#'   \code{collapse_duplicate_occasions = FALSE}.
#' @param date_col Character. Name of the date column used to key
#'   \code{collapse_duplicate_occasions}. Default \code{"eventDate"}. Falls
#'   back to a \code{year}/\code{month}/\code{day} triple (constructed as
#'   \code{"YYYY-MM-DD"}) for any row where \code{date_col} is absent or
#'   \code{NA} -- needed because \code{get_gbif_occurrences()}'s
#'   \code{"standard"} column set carries \code{year}/\code{month}/\code{day}
#'   but not \code{eventDate} itself. The key is the calendar day (the ISO
#'   date part of \code{date_col}; see Details). Ignored if
#'   \code{collapse_duplicate_occasions = FALSE}.
#' @param lat_col Character. Name of the latitude column, used to key
#'   \code{collapse_duplicate_occasions}. Default \code{"decimalLatitude"}.
#' @param lon_col Character. Name of the longitude column, used to key
#'   \code{collapse_duplicate_occasions}. Default \code{"decimalLongitude"}.
#' @param coord_precision Integer. Decimal places \code{lat_col}/\code{lon_col}
#'   are rounded to before matching in \code{collapse_duplicate_occasions}.
#'   Default \code{3} (~111 m at the equator). Ignored if
#'   \code{collapse_duplicate_occasions = FALSE}.
#'
#' @return \code{occurrence_data} as a tibble with duplicate rows removed. If a
#'   \code{report_params} attribute is present (as attached by
#'   \code{\link{stack_occurrences}}), its \code{n_records} entry is
#'   refreshed to the post-dedup row count and a \code{n_duplicates_removed}
#'   entry is added.
#'
#' @details
#' \strong{gbifID deduplication:} If \code{occurrence_data} has a \code{gbifID} column,
#' rows with a duplicated non-\code{NA} \code{gbifID} are dropped (first
#' occurrence kept). This is defense-in-depth against the same GBIF record
#' being counted twice -- e.g. two queries with overlapping search geometry,
#' or one call querying overlapping taxon keys -- since neither
#' \code{\link{get_gbif_occurrences}} nor \code{\link{filter_gbif_quality}}
#' dedupe records themselves.
#' Sources without a \code{gbifID} column (e.g. literature or DataONE
#' occurrences) are unaffected.
#'
#' \strong{Duplicate detection occasions (\code{collapse_duplicate_occasions}):}
#' a different problem than the \code{gbifID} check above. That check catches
#' the identical GBIF record entering twice; this one catches \emph{different}
#' records -- often from different platforms and observers -- that describe
#' the same underlying detection event. GBIF aggregates eBird, iNaturalist,
#' Observation.org, OBIS, and museum collections (see
#' \code{\link{get_gbif_occurrences}}'s own Details), and citizen-science
#' platforms routinely produce many independent reports of one detection
#' (dozens of eBird checklists for one rare bird; a dozen iNaturalist uploads
#' from one bioblitz). Each is a distinct \code{gbifID}, so the check above
#' does not touch them, but not a distinct \emph{occasion} on which the species
#' was documented. This can all happen inside \emph{one}
#' \code{get_gbif_occurrences()} call, so a caller with only one data source is
#' not exempt.
#'
#' This matters beyond bookkeeping: TaxaExpect's occurrence model
#' counts raw records (\code{dplyr::n()}) as both \code{n_species} (the
#' binomial numerator for a taxon at a site) and \code{n_total_at_site} (the
#' shared effort denominator across every taxon at that site). Uncollapsed
#' repeat reports of one individual therefore inflate that species' modeled
#' relative detection frequency directly. Collapsing
#' to one row per unique combination of \code{taxon_col} (case-insensitive),
#' \code{date_col} (or \code{year}/\code{month}/\code{day} when
#' \code{date_col} is absent), and \code{lat_col}/\code{lon_col} rounded to
#' \code{coord_precision} answers the question TaxaExpect's composition prior
#' asks of each record: \emph{was the species documented here, on this
#' occasion} -- not \emph{how many people documented it}.
#'
#' Only rows with a non-missing value for every key component participate --
#' a row missing \code{taxon_col}, both \code{date_col} and
#' \code{year}/\code{month}/\code{day}, or either coordinate (including a
#' present column holding \code{NA} for that row) is always kept, never dropped
#' on incomplete information. This is a content-based match, not
#' an exact-ID match like \code{gbifID} -- it can only ever produce false
#' negatives (a real duplicate occasion missed, e.g. differing date precision
#' or coordinate rounding across platforms), never false positives, since two
#' records agreeing on species, date, and location to ~100 m are extremely
#' unlikely to be genuinely independent occasions. Set
#' \code{collapse_duplicate_occasions = FALSE} to keep one row per raw report
#' instead (e.g. if you deliberately want observer-effort/reporting-volume as
#' your own signal, rather than TaxaExpect's one-record-per-occasion framing).
#'
#' \strong{What one record is:} after this function, one row is one detection
#' occasion: the same species (\code{taxon_col}, case-insensitive), the same
#' calendar day and the same place (coordinates rounded to
#' \code{coord_precision} decimals, about 100 m at the default), with presence
#' and absence kept apart. Observer, platform, \code{basisOfRecord} and
#' \code{gbifID} are not in the key, so several people reporting one individual
#' count once, while two days, or two places more than about 100 m apart, count
#' twice. The day is the ISO date part (\code{YYYY-MM-DD}) of \code{date_col},
#' so same-day reports at different times of day count once; a \code{Date} or
#' \code{POSIXct} column is keyed by its day (a \code{POSIXct} day is read in the column's own
#' time zone, its \code{tzone} attribute, or in UTC when it has none; never in the session's,
#' so a table gives the same occasions on every machine). A value that is not an ISO
#' calendar date (a date range, a month, free text, an impossible date) is
#' matched as written, never cut to a guessed day, and such records are counted
#' in a message. Verified records added through \code{\link{stack_occurrences}}
#' are counted in this unit; see that function's Details for which records
#' belong in a prior.
#'
#' \strong{Missing columns:} \code{occurrence_data} is a data table, and a
#' missing key column is a data problem, not something to silently paper
#' over. The two checks differ in what counts as "missing":
#' \itemize{
#'   \item \code{gbifID} is genuinely optional -- sources without it (e.g.
#'     literature or DataONE occurrences) are expected, so when it is absent
#'     that check is simply skipped, with no message.
#'   \item When \code{collapse_duplicate_occasions = TRUE} (the default),
#'     \code{taxon_col}, \code{date_col} (or a full
#'     \code{year}/\code{month}/\code{day} triple), \code{lat_col}, and
#'     \code{lon_col} are all required as columns -- they are named
#'     parameters with documented defaults, not optional metadata. If any is
#'     absent from \code{occurrence_data}, the function \code{stop()}s
#'     immediately, naming the missing column(s) and the columns actually
#'     present, rather than silently skipping the step. Set
#'     \code{collapse_duplicate_occasions = FALSE} to skip this step
#'     entirely on a source that genuinely lacks these columns.
#' }
#'
#'
#' @seealso \code{\link{stack_occurrences}}, \code{\link{get_gbif_occurrences}},
#'   \code{\link[TaxaExpect]{estimate_kernel_priors}}
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Single source -- still worth deduping (see Details)
#' occ <- get_gbif_occurrences(keys, bbox)
#' occ <- dedupe_occurrences(occ)
#'
#' # Multiple sources -- dedupe after combining, so cross-platform occasion
#' # duplicates (only visible once sources are combined) are caught too
#' occ <- stack_occurrences(gbif_occ, dataone_occ)
#' occ <- dedupe_occurrences(occ)
#' }
dedupe_occurrences <- function(occurrence_data,
                               collapse_duplicate_occasions = TRUE,
                               taxon_col = "scientificName",
                               date_col = "eventDate",
                               lat_col = "decimalLatitude",
                               lon_col = "decimalLongitude",
                               coord_precision = 3L) {
  if (!is.data.frame(occurrence_data)) {
    stop("dedupe_occurrences: 'occurrence_data' must be a data frame.", call. = FALSE)
  }

  # --- Validate key columns at entry (see @details, "Missing columns") --------
  # occurrence_data is a data table: a missing key column is a data problem
  # (a caller's select()/rename() dropped it, or a hand-assembled data frame
  # never had it) and gets a loud, named error here -- not a silent skip
  # (the previous behavior) and not an opaque downstream failure (a missing
  # lat_col/lon_col used to surface several steps later as round()'s
  # "non-numeric argument to mathematical function"). Only checked when
  # collapse_duplicate_occasions = TRUE, since that is the only step that
  # needs these columns; gbifID dedup below has its own, genuinely optional,
  # no-op convention.
  if (isTRUE(collapse_duplicate_occasions)) {
    has_taxon <- taxon_col %in% names(occurrence_data)
    has_ymd <- all(c("year", "month", "day") %in% names(occurrence_data))
    has_date <- date_col %in% names(occurrence_data) || has_ymd
    has_lat <- lat_col %in% names(occurrence_data)
    has_lon <- lon_col %in% names(occurrence_data)

    missing_key_cols <- c(
      if (!has_taxon) sprintf("taxon_col ('%s')", taxon_col),
      if (!has_date) sprintf(
        "date_col ('%s') or a year/month/day triple", date_col
      ),
      if (!has_lat) sprintf("lat_col ('%s')", lat_col),
      if (!has_lon) sprintf("lon_col ('%s')", lon_col)
    )
    if (length(missing_key_cols) > 0L) {
      stop(
        "dedupe_occurrences: collapse_duplicate_occasions = TRUE requires ",
        "the following key column(s), missing from 'occurrence_data': ",
        paste(missing_key_cols, collapse = "; "), ". Columns present: ",
        paste(names(occurrence_data), collapse = ", "), ". Pass the correct ",
        "column name(s), or set collapse_duplicate_occasions = FALSE to ",
        "skip this step.",
        call. = FALSE
      )
    }
  }

  out <- occurrence_data
  n_gbifid_dup <- 0L
  n_occasion_dup <- 0L

  # --- Dedup by gbifID (see @details) ------------------------------------------
  if ("gbifID" %in% names(out)) {
    is_dup <- duplicated(out$gbifID) & !is.na(out$gbifID)
    if (any(is_dup)) {
      n_gbifid_dup <- sum(is_dup)
      message(sprintf(
        "dedupe_occurrences: dropped %d record(s) with a duplicate gbifID.",
        n_gbifid_dup
      ))
      out <- out[!is_dup, , drop = FALSE]
    }
  }

  # --- Collapse duplicate detection occasions (see @details) -------------------
  # Different problem than gbifID above: this catches DIFFERENT records (often
  # different platforms/observers entirely) describing the same underlying
  # detection event -- e.g. several eBird checklists for one rare-bird-alert
  # individual, or several iNaturalist uploads from one bioblitz. Content-based
  # match (species x calendar day x coarse location), not an exact-ID match, so a row
  # missing any key component is always kept, never dropped on incomplete
  # information. The key COLUMNS themselves are already validated above --
  # taxon_col/date_col (or year/month/day)/lat_col/lon_col are guaranteed
  # present here whenever this block runs.
  if (isTRUE(collapse_duplicate_occasions)) {
    # One occasion is one CALENDAR DAY (Viewpoint 2c, 12-30): the key is the ISO date part (YYYY-MM-DD) of date_col, so
    # same-day reports at different times of day collapse. A value that is not an ISO calendar date (a range, a month,
    # free text, an impossible date) is matched as written and counted in a message, never cut to a guessed day.
    date_key <- if (!date_col %in% names(out)) {
      rep(NA_character_, nrow(out))
    } else if (inherits(out[[date_col]], "Date")) {
      format(out[[date_col]], "%Y-%m-%d")
    } else if (inherits(out[[date_col]], "POSIXt")) {
      # review rc1: the day of an instant depends on the time zone it is read in. Read it in the column's own tzone,
      # else in UTC -- never the session's, so the same table gives the same occasions on every machine
      .dedupe_posix_day(out[[date_col]])
    } else {
      .dedupe_day_key(as.character(out[[date_col]]))
    }
    n_as_written <- attr(date_key, "n_as_written") %||% 0L
    attr(date_key, "n_as_written") <- NULL
    if (n_as_written > 0L) {
      message(sprintf(paste0("dedupe_occurrences: %d record(s) have a %s value that is not an ISO calendar date ",
                             "(YYYY-MM-DD, optionally with a time of day), e.g. a date range or a month; they are ",
                             "matched as written."), n_as_written, date_col))
    }
    needs_ymd <- is.na(date_key) | !nzchar(date_key)
    if (has_ymd && any(needs_ymd)) {
      y <- as.integer(out$year[needs_ymd])
      m <- as.integer(out$month[needs_ymd])
      d <- as.integer(out$day[needs_ymd])
      # An incomplete y/m/d triple must stay NA, not be pasted into a literal
      # "2015-06-NA" (sprintf renders NA as text, not NA) -- such a string is
      # non-NA and non-empty, so it would pass the key_complete test below and
      # let two records with an UNKNOWN day collapse into one, exactly the
      # drop-on-incomplete-information this function documents it never does.
      built <- rep(NA_character_, length(y))
      complete_ymd <- !is.na(y) & !is.na(m) & !is.na(d)
      built[complete_ymd] <- sprintf(
        "%04d-%02d-%02d",
        y[complete_ymd], m[complete_ymd],
        d[complete_ymd]
      )
      date_key[needs_ymd] <- built
    }

    taxon_key <- tolower(trimws(as.character(out[[taxon_col]])))
    lat_key <- round(out[[lat_col]], coord_precision)
    lon_key <- round(out[[lon_col]], coord_precision)

    key_complete <- !is.na(taxon_key) & nzchar(taxon_key) &
      !is.na(date_key) & nzchar(date_key) &
      !is.na(lat_key) & !is.na(lon_key)

    # S7 Q4: presence and absence are different occasions -- an ABSENT/NOT_DETECTED row must never replace a present
    # one (DETECTED, PRESENT or no status count as present, as in filter_gbif_quality()).
    status_key <- if ("occurrenceStatus" %in% names(out)) {
      ifelse(toupper(trimws(as.character(out$occurrenceStatus))) %in% c("ABSENT", "NOT_DETECTED"), "absent", "present")
    } else rep("present", nrow(out))
    occasion_key <- paste(taxon_key, date_key, lat_key, lon_key, status_key, sep = "|")
    both <- unique(paste(taxon_key, date_key, lat_key, lon_key, sep = "|")[key_complete & status_key == "absent"])
    both <- both[both %in% paste(taxon_key, date_key, lat_key, lon_key, sep = "|")[key_complete & status_key == "present"]]
    if (length(both)) {
      message(sprintf(paste0("dedupe_occurrences: %d occasion(s) hold both present and absent records; both are kept ",
                             "(an absence never replaces a presence)."), length(both)))
    }
    is_dup_occasion <- rep(FALSE, nrow(out))
    is_dup_occasion[key_complete] <- duplicated(occasion_key[key_complete])

    if (any(is_dup_occasion)) {
      n_occasion_dup <- sum(is_dup_occasion)
      message(sprintf(
        paste0(
          "dedupe_occurrences: collapsed %d record(s) describing a repeat ",
          "report of the same species x calendar day x location detection ",
          "occasion (e.g. multiple observers at a bioblitz or rare-",
          "species alert) -- see ?dedupe_occurrences, ",
          "collapse_duplicate_occasions."
        ),
        n_occasion_dup
      ))
      out <- out[!is_dup_occasion, , drop = FALSE]
    }
  }

  out <- tibble::as_tibble(out)

  # --- Refresh report_params if present (see @return) --------------------------
  rp <- attr(occurrence_data, "report_params")
  if (!is.null(rp)) {
    rp$n_records <- nrow(out)
    rp$n_duplicates_removed <- n_gbifid_dup + n_occasion_dup
    attr(out, "report_params") <- rp
  }

  out
}

#' Calendar day (YYYY-MM-DD) of a POSIXct / POSIXlt column, read in the column's own time zone (its first `tzone`
#' entry), or in UTC when it has none (`NULL`, `NA` or ""): never the session time zone
#' @noRd
.dedupe_posix_day <- function(x) {
  tz <- attr(x, "tzone")[1L]
  if (is.null(tz) || is.na(tz) || !nzchar(tz)) tz <- "UTC"
  format(as.POSIXct(x), "%Y-%m-%d", tz = tz)
}

#' Calendar-day key for dedupe_occurrences()
#'
#' The ISO date part (YYYY-MM-DD) of each value that is an ISO calendar date, optionally followed by a time of day and
#' an offset ("2026-06-01T09:15:00-08:00" -> "2026-06-01"). Any other non-empty value (a range such as
#' "2026-06-01/2026-06-03", a month, free text, an impossible date such as "2026-13-40") is returned as written and
#' counted in attr "n_as_written". NA and "" stay as they are (the year/month/day fallback reads them).
#' @noRd
.dedupe_day_key <- function(x) {
  xt <- trimws(x)
  ok <- !is.na(xt) & nzchar(xt)
  iso <- ok & grepl(paste0("^[0-9]{4}-[0-9]{2}-[0-9]{2}",
                           "([T ][0-9]{2}(:[0-9]{2}(:[0-9]{2}([.,][0-9]+)?)?)?(Z|[+-][0-9]{2}(:?[0-9]{2})?)?)?$"), xt)
  day <- substr(xt, 1L, 10L)
  valid <- iso & !is.na(as.Date(day, format = "%Y-%m-%d"))
  out <- x
  out[valid] <- day[valid]
  attr(out, "n_as_written") <- sum(ok & !valid)
  out
}

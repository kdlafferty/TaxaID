utils::globalVariables("taxonKey")

# ==============================================================================
# download_gbif_occurrences.R
# TaxaFetch -- Async bulk GBIF occurrence download via the GBIF download API
# ==============================================================================

#' Download GBIF Occurrence Records via the Async Download API
#'
#' Submits a bulk download request to GBIF, polls until the file is ready,
#' downloads the result, and returns a tibble compatible with
#' \code{\link{fetch_gbif_occurrences}} output. Requires a free GBIF account.
#'
#' @param keys Character vector (or numeric). GBIF Backbone taxon usage keys,
#'   carried as character.
#'   Typically the output of \code{\link{get_keys_from_context}}. Duplicates
#'   are removed before processing. See \strong{Checklist} below.
#' @param geometry Character or \code{NULL}. A WKT polygon string defining the
#'   geographic search area. Use \code{\link{make_bbox_wkt}} to generate from a
#'   centre lat/lon and radius. \strong{Note:} GBIF requires counter-clockwise
#'   winding order; \code{make_bbox_wkt} produces the correct winding order
#'   automatically. \code{NULL} issues an UNRESTRICTED global download --
#'   the \code{pred_within} predicate is omitted and the cache signs as
#'   \code{g0} -- matching \code{\link{fetch_gbif_occurrences}}'s contract, so
#'   \code{\link{get_gbif_occurrences}} can route a global query (e.g.
#'   \code{\link{check_geographic_outliers}}'s) to whichever backend its key
#'   count calls for. A global query can be very large; the pre-download summary
#'   reports its size and record count before any bytes are transferred.
#' @param year_range Character. Year range formatted as \code{"YYYY,YYYY"},
#'   e.g. \code{"2000,2024"}. Passed to GBIF as year >= and year <=
#'   predicates. Default \code{"2000"} through the current year, computed
#'   at call time -- not a fixed year that would silently go stale.
#' @param limit Integer or \code{NULL}. Maximum records to retain
#'   \strong{per taxon key} after import, matching the per-key semantics of
#'   \code{\link{fetch_gbif_occurrences}}. Records are kept in GBIF's return
#'   order; a message reports how many keys were truncated. \code{NULL}
#'   (default) retains all records for every key. When \code{taxonKey} is
#'   absent from the download, the cap is applied to the total row count
#'   instead, with a warning.
#' @param on_cap Character. What to do when `limit` actually truncates a
#'   taxon key. `"warn"` (default) raises a warning naming the affected keys
#'   and records them in `attr(result, "capped_keys")`; `"error"` stops.
#'   Truncation keeps GBIF's return order -- a non-random prefix -- so both
#'   abundance and spatial pattern become unreliable for capped taxa; prefer
#'   `limit = NULL`, which costs nothing since the records are already
#'   downloaded.
#' @param cache_dir Character or \code{NULL}. Directory for the downloaded
#'   zip file and a small metadata file. Defaults to a persistent user-level
#'   cache directory. Re-running with the same arguments reuses the cached
#'   zip and skips the GBIF download entirely. Set to \code{NULL} to
#'   disable caching.
#' @param overwrite Logical. If \code{FALSE} (default), an existing cached
#'   zip is reused. Set to \code{TRUE} to force a fresh download from GBIF --
#'   in an interactive session this asks for confirmation first (showing the
#'   cached zip's date and size) before deleting it; a non-interactive session
#'   proceeds straight to a fresh download. Either way, the old cached zip is
#'   removed once the new one is saved -- it is never silently orphaned on
#'   disk.
#' @param pending_max_age_days Numeric or \code{NULL} (default \code{30}). A
#'   download key recorded in the cache metadata as \emph{pending} (see
#'   \strong{GBIF outages} below) is normally polled and re-fetched on the
#'   next call. When that record is older than this many days, it is instead
#'   abandoned WITHOUT polling it -- a message names the key and its age --
#'   and a fresh request is submitted in the same call, since GBIF has almost
#'   certainly killed, cancelled, or purged a prepared download that old.
#'   \code{NULL} disables the age check, so a pending key is always polled
#'   first no matter how old.
#' @param submit_attempts Integer (default \code{4}). How many times the download
#'   \emph{request} is submitted (and, separately, how many times the prepared
#'   file is fetched) before giving up when GBIF answers with a
#'   transient server-side failure (HTTP 5xx such as \code{"503 Backend fetch
#'   failed"}, gateway errors, timeouts). Non-transient errors (bad credentials,
#'   a malformed predicate) are raised immediately, never retried.
#' @param submit_wait Numeric vector of seconds (default \code{c(15, 30, 60)})
#'   slept between submission attempts; the last value repeats if
#'   \code{submit_attempts} exceeds its length.
#' @param on_submit_failure \code{"use_cache"} (default) or \code{"error"}. What
#'   to do when every submission attempt -- or every attempt to fetch the
#'   prepared file (curl timeouts, resets, truncated transfers) -- fails AND a
#'   verified cached zip for
#'   this exact query exists (only possible with \code{overwrite = TRUE}, since
#'   the default already reuses such a zip without asking GBIF at all).
#'   \code{"use_cache"} imports that zip with a loud \code{warning()} naming
#'   the failure, the cache date and the download key, and sets
#'   \code{attr(result, "served_from_cache_after_failure") = TRUE}; the cached
#'   zip is kept as the live cache. \code{"error"} raises the failure instead.
#'   With no usable cached zip the function always errors.
#' @param prompt_mb Numeric. In an INTERACTIVE session, a prepared download at
#'   least this many MB triggers a summary (size, record count, whether a zip
#'   for this exact query is already cached, what the cache holds now and will
#'   hold afterwards) and a choice: use the cache, download and replace it, or
#'   abort to narrow the query first. Smaller downloads proceed silently, and a
#'   NON-interactive session never blocks -- it reports the same facts and
#'   continues. Default \code{50}; \code{Inf} disables the prompt entirely.
#'   The summary is placed before any bytes are transferred, because GBIF
#'   reports a prepared download's size and record count at that point, which
#'   is the only moment the information can still change the decision.
#' @param cache_prompt_mb Numeric. After a run, if the cache directory exceeds
#'   this many MB, an interactive session is offered a choice to free space
#'   (leave it; remove OTHER downloads but keep this query's zip; remove
#'   everything). A non-interactive session only reports. Default \code{5120}
#'   (5 GB); \code{Inf} disables the prompt while keeping the size report.
#' @param keep_zip Logical, default \code{TRUE}. Whether to retain the
#'   downloaded zip in \code{cache_dir} after a successful import. The zip is
#'   pure redundancy once imported -- its only value is avoiding a re-download
#'   -- and it is by far the largest thing this package writes: on one real
#'   machine 38 zips accounted for 17 GB of a 17.05 GB cache, while every
#'   \code{.rds} checkpoint together came to 52 MB. With \code{FALSE} the zip
#'   is deleted after import and the small metadata file is KEPT, so a later
#'   identical call re-fetches the SAME prepared GBIF key -- no new request, no
#'   queue wait, just the transfer. Set \code{FALSE} when the caller persists
#'   the imported data itself (every workflow in this ecosystem saves a
#'   \code{_raw_gbif.rds} checkpoint, which makes the zip doubly redundant).
#'
#' @section Why nothing here blocks by default:
#' A \code{utils::menu()} inside a function called from a sourced workflow
#' script is dangerous: it can consume the ENTIRE remainder of the script as
#' its answers -- every remaining line rejected as an invalid selection, each
#' therefore never executed, even after the GBIF download itself has
#' succeeded. RStudio queues the rest of a script as pending console input, and
#' \code{menu()}/\code{readline()} read exactly that queue, so
#' \code{interactive()} being \code{TRUE} says nothing about whether a human is
#' waiting to type. Every decision here is therefore REPORTED, with the command to
#' act on it, unless \code{allow_prompts = TRUE} is passed deliberately.
#'
#' @param allow_prompts Logical, default \code{FALSE}. Whether this function may
#'   BLOCK on an interactive \code{utils::menu()}. Off by default because a
#'   blocking prompt inside a function that is called from a script is unsafe:
#'   when RStudio runs or sources a script it queues the remaining lines as
#'   console input, and \code{menu()} consumes those lines as answers --
#'   re-prompting on each one, and, far worse, SILENTLY SWALLOWING them so they
#'   never execute. With \code{FALSE} every decision is REPORTED
#'   with the exact command to act on it, and nothing blocks. Set \code{TRUE}
#'   only when calling this function by hand at the console.
#' @param status_ping Numeric. Seconds between download-status polls while
#'   waiting for GBIF to prepare the file. Default 15. Minimum enforced by
#'   rgbif is 3.
#' @param gbif_user Character. GBIF username. Defaults to the
#'   \code{GBIF_USER} environment variable; see Details for setup.
#' @param gbif_pwd Character. GBIF password. Defaults to the \code{GBIF_PWD}
#'   environment variable.
#' @param gbif_email Character. GBIF registered email address. Defaults to
#'   the \code{GBIF_EMAIL} environment variable.
#' @param exclude_absent Logical. When \code{TRUE} (default), adds a
#'   server-side \code{occurrenceStatus = PRESENT} predicate, excluding
#'   explicit absence records before the file is built by GBIF. Systematic
#'   surveys (e.g., eBird, iNaturalist) can contribute large numbers of
#'   \code{ABSENT} rows that inflate the download size without providing
#'   presence data. Set to \code{FALSE} only if you need absence records.
#'   Changing this parameter changes the cache key and triggers a fresh
#'   download.
#' @param basis_keep Character vector or \code{NULL}. When not \code{NULL},
#'   adds a server-side \code{basisOfRecord} predicate to the GBIF download
#'   request, reducing the size of the downloaded zip. Only occurrence records
#'   with a \code{basisOfRecord} value in this vector are included. Typical
#'   values: \code{"HUMAN_OBSERVATION"}, \code{"MACHINE_OBSERVATION"},
#'   \code{"LIVING_SPECIMEN"}, \code{"PRESERVED_SPECIMEN"},
#'   \code{"MATERIAL_SAMPLE"}. \code{NULL} (default) requests all basis types.
#'   Changing this parameter changes the cache key and triggers a fresh
#'   download. This is a download-size lever only: the occurrence pool's
#'   basis rule is applied afterwards by \code{\link{filter_gbif_quality}},
#'   whose default \code{basis_keep} excludes \code{MACHINE_OBSERVATION}
#'   (a machine-only identification is not independent evidence) and
#'   reports how many it removed. To shrink the download to the records that
#'   rule keeps, pass that same keep-list,
#'   \code{c("HUMAN_OBSERVATION", "LIVING_SPECIMEN", "PRESERVED_SPECIMEN")};
#'   a list without \code{MACHINE_OBSERVATION} leaves those records out
#'   server-side, uncounted.
#' @param select_cols Character vector or \code{NULL}. Columns to retain after
#'   import. Uses \code{data.table::fread}'s \code{select} argument so only
#'   the named columns are read into memory, which is much faster for large
#'   files. Does not reduce the downloaded zip size; use \code{basis_keep} for
#'   that. \code{NULL} loads all columns. The default is a set of ~35 columns
#'   covering the full TaxaID pipeline (taxonomy, spatial, temporal, quality,
#'   the eDNA-detection exclusion filter, and backbone keys). Unrecognised
#'   column names are silently ignored.
#' @param beep Logical. If \code{TRUE} and the \code{beepr} package is
#'   available, plays a sound on completion. Falls back to a system bell
#'   character if \code{beepr} is absent. Default \code{FALSE}.
#' @param format \code{"DWCA"} (default) or \code{"SIMPLE_CSV"}. The GBIF
#'   download format. DWCA (Darwin Core Archive) carries the survey-event and
#'   effort columns -- \code{samplingProtocol}, \code{eventID},
#'   \code{organismQuantity}, \code{organismQuantityType} -- and the
#'   \code{familyKey}/\code{genusKey} columns, none of which SIMPLE_CSV has.
#'   Only the interpreted table (\code{occurrence.txt}) is extracted and read.
#'   Measured on one 626,707-record query (34 keys, December 2026): GBIF
#'   prepared the DWCA in 27.7 min (SIMPLE_CSV 12.2 min), the zip was 109 MB
#'   (31.5 MB), and reading the selected columns took 3.8 s (1.7 s). Part of
#'   the cache key.
#' @param count_ratio Numeric \code{c(lower, upper)}, default
#'   \code{c(0.9, 1.1)}. Before any bytes are fetched, GBIF's record count for
#'   the prepared download is compared with an occurrence-search count of the
#'   same query; outside \code{lower * count} to \code{upper * count} the call
#'   stops (class \code{taxaid_gbif_count_mismatch}). Keys are counted 100 per
#'   search; when they need several searches and the key set nests (a family
#'   and one of its species), the searches give only bounds on the count, and
#'   the test uses the largest single count (low side) and their sum (high
#'   side). See \strong{Checklist}.
#' @param allow_empty Logical, default \code{FALSE}. A prepared download with
#'   0 records stops the call (class \code{taxaid_gbif_empty_download}),
#'   because keys read against the wrong checklist give exactly that. Set
#'   \code{TRUE} only for a query that truly has no records.
#' @param keep_person_fields Logical, default \code{FALSE}. By default the
#'   returned table leaves out columns that name people (Darwin Core
#'   \code{recordedBy}, \code{identifiedBy}, \code{rightsHolder},
#'   \code{georeferencedBy} and their \code{*ID} forms, and observer,
#'   collector, recorder or e-mail columns) and free-text remarks columns
#'   (\code{occurrenceRemarks}, \code{eventRemarks} and any other name ending
#'   in \code{Remarks}, and columns named \code{notes} or \code{comments}).
#'   This is done after the import, the absence and basis
#'   filters and \code{limit}. Before \code{occurrenceRemarks} is left out,
#'   whether it names eDNA is kept in the logical column \code{remarks_edna}, which
#'   \code{\link{filter_gbif_quality}} reads, so its eDNA filter removes the
#'   same records. \code{TRUE} returns these columns. TaxaID never prints
#'   their values. The downloaded GBIF zip in \code{cache_dir} (kept unless
#'   \code{keep_zip = FALSE}) still holds every column GBIF delivered,
#'   person names included; it is the GBIF download as published, used under
#'   GBIF's data-user agreement and each dataset's licence, so treat it as
#'   such and do not share it outside those terms.
#'
#' @section Checklist:
#' A GBIF taxon key means something only together with the checklist
#' (taxonomy) it came from. TaxaID 1.0's keys are GBIF Backbone keys, and GBIF
#' reads a download's keys against the checklist named in the request: since
#' rgbif 3.9.0 that defaults to the Catalogue of Life, against which Backbone
#' keys match other taxa or none, and GBIF returns the download without an
#' error. So the request is built here with the checklist
#' (\code{TaxaTools::taxaid_gbif_taxonomy()}) set at the request root AND on
#' every taxon predicate, on any rgbif version; the built request is checked
#' before it is sent (class \code{taxaid_gbif_request_checklist_mismatch});
#' and the prepared download's record count is compared with an
#' occurrence-search count of the same query (\code{count_ratio},
#' \code{allow_empty}). When either count cannot be read, a warning (class
#' \code{taxaid_gbif_count_unchecked}) says the check did not run. The
#' checklist and \code{format} are part of the cache key. The checklist is the
#' session's (\code{TaxaTools::taxaid_gbif_taxonomy()}, the Catalogue of Life
#' by default); keys of the other taxonomy stop before any request
#' (class \code{taxaid_gbif_key_wrong_taxonomy}). No e-mail address is written
#' into the request body.
#'
#' @return A tibble of occurrence records. Column structure matches
#'   \code{\link{fetch_gbif_occurrences}} for downstream compatibility with
#'   \code{\link{filter_gbif_quality}} and \code{\link{stack_occurrences}}.
#'   The \code{bibliographicCitation} column contains the GBIF download DOI
#'   (or the download key if DOI lookup fails). A \code{download_key}
#'   attribute stores the GBIF download key for citation purposes.
#'
#' @section Attributes:
#' Beyond \code{download_key}, the returned tibble always carries:
#' \itemize{
#'   \item \code{report_params} -- a list recording the call's own
#'     parameterization for downstream reporting: \code{source} (always
#'     \code{"GBIF (async download)"}), \code{n_keys}, \code{n_records},
#'     \code{doi} (the download's DOI URL, or \code{NA} if lookup failed),
#'     \code{geometry}, \code{year_range}, \code{checklist}, \code{format},
#'     \code{count_check} (\code{total}, \code{expected_lower},
#'     \code{expected_upper}, \code{ratio_lower}, \code{ratio_upper},
#'     \code{status}; \code{NULL} when the zip came from the cache), and
#'     \code{col_release} (under the Catalogue of Life, the release GBIF
#'     serves, from \code{TaxaTools::taxaid_col_release()}; \code{NULL} under
#'     the GBIF Backbone).
#'   \item \code{served_from_cache_after_failure} -- logical, \code{TRUE}
#'     when every submission/fetch/poll attempt failed and a verified cached
#'     zip for this exact query was imported instead (see the
#'     \code{on_submit_failure} parameter); \code{FALSE} otherwise.
#'   \item \code{capped_keys} -- integer vector of taxon keys `limit`
#'     actually truncated (see the \code{on_cap} parameter); \code{integer(0)}
#'     when nothing was capped.
#' }
#'
#' @details
#' \strong{When to use this function vs \code{fetch_gbif_occurrences}:}
#' \itemize{
#'   \item Use \code{download_gbif_occurrences} for large taxon lists
#'     (roughly 50 or more keys), for any run where completeness matters
#'     (no per-key record cap), or when \code{fetch_gbif_occurrences} hits
#'     HTTP 429 rate-limit errors. Downloads are processed server-side so
#'     no per-key API calls are made from the client. A GBIF account is
#'     required.
#'   \item Use \code{fetch_gbif_occurrences} for small exploratory queries
#'     (fewer than roughly 50 keys), when you want immediate per-key
#'     progress feedback, or when you do not have a GBIF account.
#' }
#'
#' \strong{GBIF account setup:} Register for a free account at
#' \url{https://www.gbif.org/user/profile}. Then add your credentials to
#' \file{~/.Renviron} (run \code{usethis::edit_r_environ()} to open the
#' file):
#' \preformatted{
#' GBIF_USER=your_username
#' GBIF_PWD=your_password
#' GBIF_EMAIL=your@email.com
#' }
#' Save the file and restart R. Verify with \code{Sys.getenv("GBIF_USER")}.
#' You only need to do this once; the variables are loaded automatically
#' at the start of every R session.
#'
#' \strong{Caching:} The zip file returned by GBIF is saved to
#' \code{cache_dir} using a filename that encodes the call signature (key
#' count, key checksum, geometry length, year range, \code{basis_keep}, the
#' checklist and \code{format}).
#' Changing any of these parameters automatically triggers a fresh download.
#' The cached zip is permanent and survives R sessions -- delete it manually
#' or set \code{overwrite = TRUE} to refresh. A small companion metadata file
#' (\code{_meta.rds}) stores the GBIF download key and timestamp.
#' \code{select_cols} is applied at import time and does not affect the cache
#' key; the same zip can be re-imported with different column sets.
#'
#' \strong{Rank-specific predicates:} Unlike the occurrence search API
#' (\code{occ_data}), the download API's \code{taxonKey} predicate is an
#' exact match, not a hierarchical search. Querying by a family key returns
#' only records where the occurrence's accepted taxon IS that family (i.e.,
#' identified only to family level), not records of species within it.
#' \code{download_gbif_occurrences} avoids this by using an OR across
#' \code{familyKey}, \code{genusKey}, \code{speciesKey}, and
#' \code{taxonKey}, so records at all ranks within the queried taxa are
#' returned.
#'
#' \strong{Hierarchy validation:} Each returned record is checked to confirm
#' that one of its rank-specific key columns (\code{taxonKey},
#' \code{familyKey}, \code{genusKey}, \code{speciesKey}, etc.) matches one
#' of the requested keys. Off-target records are dropped with a diagnostic
#' message.
#'
#' \strong{GBIF outages:} GBIF's API can return a 5xx during an outage. A
#' production run that re-requests its occurrences on every run
#' (\code{overwrite = TRUE}) would otherwise die at this step even with a
#' verified zip for the identical query already on disk. Instead the request is retried with backoff
#' (\code{submit_attempts}/\code{submit_wait}), and if GBIF is still refusing,
#' \code{on_submit_failure = "use_cache"} falls back to that zip -- with a
#' warning, never silently -- so the run completes on data that differ from a
#' fresh pull only if GBIF's holdings changed since the cache was written. The
#' status poll and the file fetch retry the same way. When a key has been issued
#' but the poll or fetch still fails and there is no cache to fall back on, the
#' key is recorded in the cache metadata as \emph{pending}, and the next call
#' re-fetches that prepared download instead of submitting a new request.
#'
#' \strong{Dead pending keys:} a pending record is cleared automatically once
#' it can no longer be honoured (a key GBIF has killed, cancelled, failed, or
#' purged server-side). Two mechanisms, both automatic: (1) a
#' pending key older than \code{pending_max_age_days} is abandoned unpolled
#' and a fresh request is submitted instead (see that parameter); (2) when the
#' poll on a still-fresh pending key fails non-transiently, the dead record is
#' cleared (the whole metadata file is removed when its zip was never
#' obtained, the common case; otherwise the record is kept but marked no
#' longer pending, so the real local zip is still served as an ordinary cache
#' hit) and a fresh request is submitted automatically, in the same call -- no
#' manual intervention needed. A brand-new key that itself fails to poll
#' non-transiently is unaffected by this: that is still raised as an
#' immediate error, since a first-time failure of that kind is a real problem.
#'
#' \strong{Concurrent download limits:} GBIF limits accounts to 3
#' concurrent downloads (fewer for accounts with many prior downloads). If
#' a request is rejected, cancel in-progress downloads at
#' \url{https://www.gbif.org/user/download} and retry.
#'
#' @seealso \code{\link{fetch_gbif_occurrences}} (streaming alternative for
#'   small queries, no account required),
#'   \code{\link{make_bbox_wkt}}, \code{\link{get_keys_from_context}},
#'   \code{\link{filter_gbif_quality}}, \code{\link{stack_occurrences}}
#'
#' @importFrom dplyr tibble
#' @export
#'
#' @examples
#' \dontrun{
#' # --- One-time setup -------------------------------------------------------
#' # Add credentials to ~/.Renviron (run once, then restart R):
#' usethis::edit_r_environ()
#' # Add these three lines, save, and restart R:
#' #   GBIF_USER=your_username
#' #   GBIF_PWD=your_password
#' #   GBIF_EMAIL=your@email.com
#'
#' # --- Typical workflow -----------------------------------------------------
#' taxa_df <- data.frame(
#'   family = "Gadidae",
#'   species = "Gadus morhua",
#'   stringsAsFactors = FALSE
#' )
#' keys_df <- get_keys_from_context(taxa_df)
#' valid_keys <- keys_df$usageKey[!is.na(keys_df$usageKey)]
#'
#' bbox <- make_bbox_wkt(lat = 56.0, lon = 4.0, radius_deg = 2.0)
#' occ <- download_gbif_occurrences(
#'   keys       = valid_keys,
#'   geometry   = bbox,
#'   year_range = "2010,2024"
#' )
#'
#' occ_clean <- filter_gbif_quality(occ)
#' attr(occ, "download_key") # cite this in your methods section
#' }
download_gbif_occurrences <- function(
  keys,
  geometry,
  year_range = .gbif_default_year_range(),
  limit = NULL,
  on_cap = c("warn", "error"),
  cache_dir = tools::R_user_dir("TaxaFetch", "cache"),
  overwrite = FALSE,
  pending_max_age_days = 30,
  submit_attempts = 4L,
  submit_wait = c(15, 30, 60),
  on_submit_failure = c("use_cache", "error"),
  prompt_mb = 50,
  cache_prompt_mb = 5120,
  allow_prompts = FALSE,
  keep_zip = TRUE,
  status_ping = 15,
  exclude_absent = TRUE,
  basis_keep = NULL,
  select_cols = c(
    # Taxonomy text
    "kingdom", "phylum", "class", "order", "family",
    "genus", "species", "infraspecificEpithet",
    "taxonRank", "scientificName",
    # Taxon keys (familyKey/genusKey are in DWCA only; absent from SIMPLE_CSV)
    "taxonKey", "speciesKey", "familyKey", "genusKey",
    # Spatial
    "decimalLatitude", "decimalLongitude",
    "coordinateUncertaintyInMeters",
    "countryCode", "stateProvince",
    # Temporal
    "year", "month", "day", "eventDate",
    # Survey effort and events (checklist screen; DWCA only except
    # individualCount, eventDate and collectionCode)
    "eventID", "individualCount", "organismQuantity", "organismQuantityType",
    "collectionCode",
    # Quality / filter_gbif_quality inputs
    "basisOfRecord", "issue", "occurrenceStatus",
    # eDNA detection columns (filter_gbif_quality exclude_edna filter)
    "samplingProtocol", "occurrenceRemarks", "preparations",
    # ID / citation
    "gbifID", "datasetKey", "license"
  ),
  gbif_user = Sys.getenv("GBIF_USER"),
  gbif_pwd = Sys.getenv("GBIF_PWD"),
  gbif_email = Sys.getenv("GBIF_EMAIL"),
  beep = FALSE,
  format = c("DWCA", "SIMPLE_CSV"),
  count_ratio = c(0.9, 1.1),
  allow_empty = FALSE,
  keep_person_fields = FALSE
) {
  on_cap <- match.arg(on_cap)
  on_submit_failure <- match.arg(on_submit_failure)
  format <- match.arg(format)
  .check_keep_person_fields(keep_person_fields, "download_gbif_occurrences")
  if (!is.numeric(count_ratio) || length(count_ratio) != 2L || anyNA(count_ratio) ||
    count_ratio[1L] <= 0 || count_ratio[1L] > 1 || count_ratio[2L] < 1) {
    stop("download_gbif_occurrences: 'count_ratio' must be c(lower, upper) with 0 < lower <= 1 <= upper.")
  }
  if (!is.logical(allow_empty) || length(allow_empty) != 1L || is.na(allow_empty)) {
    stop("download_gbif_occurrences: 'allow_empty' must be TRUE or FALSE.")
  }
  if (!is.null(pending_max_age_days) &&
    (!is.numeric(pending_max_age_days) || length(pending_max_age_days) != 1L ||
      is.na(pending_max_age_days) || pending_max_age_days <= 0)) {
    stop("download_gbif_occurrences: 'pending_max_age_days' must be a single positive number or NULL.")
  }
  if (!is.numeric(submit_attempts) || length(submit_attempts) != 1L ||
    is.na(submit_attempts) || submit_attempts < 1) {
    stop("submit_attempts must be a single number >= 1")
  }
  if (!is.numeric(submit_wait) || length(submit_wait) == 0L || any(is.na(submit_wait)) ||
    any(submit_wait < 0)) {
    stop("submit_wait must be a non-empty numeric vector of non-negative seconds")
  }

  # --- Dependency check -------------------------------------------------------
  if (!requireNamespace("rgbif", quietly = TRUE)) {
    stop(
      "download_gbif_occurrences: package 'rgbif' is required.\n",
      "Install it with: install.packages('rgbif')"
    )
  }

  # --- Credential check -------------------------------------------------------
  missing_creds <- c(
    if (!nzchar(gbif_user)) "GBIF_USER",
    if (!nzchar(gbif_pwd)) "GBIF_PWD",
    if (!nzchar(gbif_email)) "GBIF_EMAIL"
  )
  if (length(missing_creds) > 0L) {
    stop(
      "download_gbif_occurrences: missing GBIF credentials: ",
      paste(missing_creds, collapse = ", "), ".\n",
      "Add them to ~/.Renviron (run usethis::edit_r_environ() to open):\n",
      "  GBIF_USER=your_username\n",
      "  GBIF_PWD=your_password\n",
      "  GBIF_EMAIL=your@email.com\n",
      "Register for a free account at https://www.gbif.org/user/profile\n",
      "Save the file, then restart R (run .rs.restartR() in the console)."
    )
  }

  # --- Input checks -----------------------------------------------------------
  # The checklist the keys are read against (TaxaTools, the one source). Keys
  # are checked against it (.gbif_taxon_key: numeric Backbone keys stop under
  # COL), and it is written at the request root and on every taxon predicate.
  checklist <- TaxaTools::taxaid_gbif_taxonomy()
  keys <- unique(.gbif_taxon_key(keys, "download_gbif_occurrences", checklist))
  keys <- keys[!is.na(keys)]
  if (length(keys) == 0L) {
    stop("download_gbif_occurrences: 'keys' is empty after removing NAs.")
  }
  # geometry = NULL is an UNRESTRICTED (global) search, matching
  # fetch_gbif_occurrences()'s own contract -- required so
  # check_geographic_outliers() can route a global query through
  # get_gbif_occurrences() to whichever backend its key count calls for,
  # since it needs a species' whole global range to judge whether a local
  # record is isolated. A global query is exactly the case the bulk API is
  # best at: one prepared download instead of hundreds of per-key requests.
  if (!is.null(geometry) &&
    (!is.character(geometry) || length(geometry) != 1L || !nzchar(geometry))) {
    stop(
      "download_gbif_occurrences: 'geometry' must be a single non-empty WKT ",
      "string, or NULL for an unrestricted global search."
    )
  }
  if (!is.null(limit)) {
    if (!is.numeric(limit) || length(limit) != 1L || is.na(limit) || limit < 1L) {
      stop("download_gbif_occurrences: 'limit' must be a single positive integer or NULL.")
    }
    limit <- as.integer(limit)
  }

  # --- Parse year range -------------------------------------------------------
  yr_parts <- suppressWarnings(as.integer(strsplit(year_range, ",")[[1L]]))
  if (length(yr_parts) != 2L || any(is.na(yr_parts))) {
    stop("download_gbif_occurrences: 'year_range' must be \"YYYY,YYYY\", e.g. \"1995,2026\".")
  }

  # --- Cache paths ------------------------------------------------------------
  if (!is.null(cache_dir)) {
    message(sprintf(
      "download_gbif_occurrences: cache directory: %s",
      normalizePath(cache_dir, mustWork = FALSE)
    ))
  }
  meta_path <- .gbif_dl_meta_path(
    cache_dir, keys, geometry, year_range,
    basis_keep, exclude_absent,
    checklist = checklist, format = format
  )
  meta <- NULL # set by the cached-metadata read below, if any
  dl_key <- NULL
  zip_path <- NULL
  old_zip_path <- NULL
  redownload_key <- NULL # a prepared GBIF key whose local zip was unusable
  .poll_failed <- NULL
  .pending_key <- FALSE
  .served_from_cache_fallback <- FALSE
  .count_check <- NULL # set by the empty/wrong-checklist guard when a key is fetched

  if (!is.null(meta_path) && file.exists(meta_path)) {
    meta <- readRDS(meta_path)

    # Guard the nchar(geometry) key collision documented in
    # .gbif_dl_meta_path(): the key cannot distinguish two equal-length
    # polygons, so the geometry is verified against what the cache actually
    # holds. A mismatch is a cache MISS, not a wrong-region cache hit.
    if (!is.null(meta$geometry)) {
      if (!identical(meta$geometry, geometry)) {
        message(
          "download_gbif_occurrences: cached download was made for a DIFFERENT ",
          "geometry of the same string length (cache-key collision) -- ignoring ",
          "it and requesting a fresh download."
        )
        meta <- NULL
      }
    } else if (!is.null(geometry)) {
      warning(
        "download_gbif_occurrences: this cached download predates geometry ",
        "recording, so it cannot be verified against the geometry you passed. ",
        "The cache key encodes only the geometry's string LENGTH, so an edited ",
        "coordinate of equal length would reuse it silently. If you have ",
        "changed the search polygon since this cache was written, delete ",
        normalizePath(meta_path, mustWork = FALSE), " to force a fresh download.",
        call. = FALSE
      )
    }
  }

  # provenance (S6b 4a): the meta path names the checklist, not the COL release. A record from another taxonomy (or
  # with none, read as Backbone) is a miss; from another COL release the download is REUSED with a once-per-session
  # warning, so a rerun after GBIF's monthly COL update reuses its cached download
  if (!is.null(meta) && !TaxaTools::taxaid_check_key_provenance(meta$key_provenance, "download_gbif_occurrences cache", "snapshot", checklist)) {
    message("download_gbif_occurrences: the cached download was made under another taxonomy -- requesting a fresh download.")
    meta <- NULL
  }

  if (!is.null(meta_path) && file.exists(meta_path) && !is.null(meta)) {
    cached_zip_exists <- file.exists(meta$zip_path)

    if (isTRUE(meta$pending)) {
      # A previous run got a download key from GBIF but never finished the
      # poll or the fetch (e.g. a curl timeout on the status poll). The
      # prepared file is still server-side, so re-fetch THAT key -- no new
      # request, no new queue wait -- regardless of overwrite: a key that was
      # never downloaded is not a stale cache. UNLESS the record is old enough
      # that GBIF has almost certainly killed/cancelled/purged it server-side
      # by now: a pending record is never cleared on its own, so an ancient
      # one would otherwise poll (and fail) identically forever. An old record
      # is abandoned WITHOUT polling it, and the call proceeds exactly as if
      # no usable cache existed at all -- old_zip_path is left unset here just
      # like every other "no cache" case.
      .pending_age_days <- as.numeric(difftime(Sys.time(), meta$timestamp, units = "days"))
      if (!is.null(pending_max_age_days) && .pending_age_days > pending_max_age_days) {
        message(sprintf(
          paste0(
            "download_gbif_occurrences: abandoning download key %s, prepared %.1f day(s) ago ",
            "(older than pending_max_age_days = %s) -- not polling it. Submitting a fresh request."
          ),
          meta$dl_key, .pending_age_days, format(pending_max_age_days)
        ))
      } else {
        redownload_key <- meta$dl_key
        .pending_key <- TRUE
        message(sprintf(
          paste0(
            "download_gbif_occurrences: a previous run left download key %s ",
            "prepared but never fetched; re-fetching it (no new request)."
          ),
          meta$dl_key
        ))
      }
    } else if (!overwrite) {
      if (cached_zip_exists) {
        # Verify before trusting it -- a truncated cached zip would otherwise
        # be reused forever, failing at import on every single run with no
        # hint that the CACHE was the problem.
        .chk <- .gbif_zip_intact(meta$zip_path)
        if (isTRUE(.chk$ok)) {
          dl_key <- meta$dl_key
          zip_path <- meta$zip_path
          message(sprintf(
            paste0(
              "download_gbif_occurrences: reusing cached zip from %s (key %s).\n",
              "  Set overwrite = TRUE to force a fresh download."
            ),
            format(meta$timestamp, "%Y-%m-%d"), dl_key
          ))
        } else {
          message(sprintf(
            paste0(
              "download_gbif_occurrences: the cached zip is UNUSABLE (%s).\n",
              "  Discarding it and re-fetching download key %s from GBIF -- the key is\n",
              "  already prepared server-side, so this costs no new queue wait."
            ),
            .chk$reason, meta$dl_key
          ))
          file.remove(meta$zip_path)
          redownload_key <- meta$dl_key # re-fetch THIS key, don't re-request
        }
      } else {
        # The metadata survives a deleted zip on purpose (keep_zip = FALSE, or
        # a manual cache clear), and it carries the download key -- so re-fetch
        # THAT prepared file instead of paying for a fresh request and queue
        # wait. GBIF retains a prepared download for months; if the key has
        # expired the fetch below falls back to a new request.
        redownload_key <- meta$dl_key
        message(sprintf(
          "download_gbif_occurrences: cached zip is gone (%s); re-fetching prepared key %s -- no new request.",
          basename(meta$zip_path), meta$dl_key
        ))
      }
    } else if (cached_zip_exists) {
      # overwrite = TRUE and there's a real cached zip that would otherwise be
      # silently orphaned (repointed away from with no cleanup). Interactively
      # confirm the replacement when possible; a non-interactive session
      # proceeds straight to a fresh download, but the stale zip is still
      # removed once the new one lands (see the cleanup block below) instead
      # of being left as an orphan.
      keep_existing <- FALSE
      # Only ASK when there is a real trade-off. A cached zip that fails the
      # integrity check has nothing to weigh -- replacing it is the only sane
      # move -- so say so and proceed rather than offering "keep the broken
      # file" as a choice.
      old_size_mb <- round(file.info(meta$zip_path)$size / 1024^2, 1)
      .cached_chk <- .gbif_zip_intact(meta$zip_path,
        expected_size = .gbif_declared_size(meta$dl_key)
      )
      if (!isTRUE(.cached_chk$ok)) {
        message(sprintf(
          "download_gbif_occurrences: the cached zip is unusable (%s) -- replacing it, no choice to make.",
          .cached_chk$reason
        ))
      } else if (isTRUE(allow_prompts) && interactive()) {
        # The decision needs four facts: that the cache is for THIS EXACT
        # query (a hit means every cache-key component matched -- keys,
        # geometry, years, basis, presence-only), that the file is verified
        # complete, what re-downloading actually costs, and which option is
        # normally right.
        message(sprintf(
          paste0(
            "download_gbif_occurrences: a cached zip for THIS EXACT query already exists.\n",
            "  key      : %s\n",
            "  file     : %.1f MB, verified complete (matches GBIF's declared size)\n",
            "  fetched  : %s"
          ),
          meta$dl_key, old_size_mb, format(meta$timestamp, "%Y-%m-%d %H:%M")
        ))
        choice <- utils::menu(
          c(
            paste0(
              "Re-download -- discard it and fetch again from GBIF ",
              "(new request + queue wait + ", sprintf("%.1f", old_size_mb),
              " MB; identical result unless GBIF's data changed since)"
            ),
            "Use the cache -- skip the download and import now  [normally what you want]"
          ),
          title = "This zip is already downloaded and verified. Re-download it?"
        )
        keep_existing <- identical(choice, 2L)
      } else {
        message(sprintf(paste0(
          "download_gbif_occurrences: a verified cached zip for this exact query exists (%.1f MB),\n",
          "  but overwrite = TRUE, so it will be re-downloaded and replaced. To use it instead,\n",
          "  drop overwrite = TRUE (the default reuses it)."
        ), old_size_mb))
      }
      if (keep_existing) {
        dl_key <- meta$dl_key
        zip_path <- meta$zip_path
        message("download_gbif_occurrences: keeping the existing cached zip.")
      } else {
        old_zip_path <- meta$zip_path
      }
    }
  }

  # --- Submit download if needed ----------------------------------------------
  if (is.null(zip_path)) {
    # A `repeat` wrapping this decision, not a plain if/else, because a dead
    # pending key (below) needs to fall through to the exact same
    # fresh-request path a first-time call takes -- `next` re-enters this body
    # with `redownload_key`/`.pending_key` cleared, reusing the code instead
    # of duplicating it.
    repeat {
      if (!is.null(redownload_key)) {
        # The query is unchanged and GBIF already prepared this key -- re-fetch the
        # SAME file rather than paying for a fresh request and queue wait.
        dl_key <- redownload_key
        message(sprintf(
          "download_gbif_occurrences: re-fetching prepared download key %s (no new request).",
          dl_key
        ))
        if (isTRUE(.pending_key)) {
          # A PENDING key (a run died mid-poll or mid-fetch) may still be
          # preparing, so poll it first; a completed key re-fetched because its
          # zip went missing is never polled (it finished long ago).
          .waited <- .gbif_wait_with_retry(dl_key, status_ping = max(status_ping, 3L),
            max_attempts = as.integer(submit_attempts), waits = submit_wait
          )
          if (inherits(.waited, "gbif_poll_dead")) {
            # GBIF has killed/cancelled/failed/purged this key server-side --
            # polling it again would fail identically forever. Clear the
            # record (so a later run cannot re-honour it either, and cannot
            # mistake the dead key for a completed cache) and submit a fresh
            # request in THIS SAME CALL.
            .err <- gsub("\\s+", " ", conditionMessage(.waited$error))
            message(sprintf(
              paste0(
                "download_gbif_occurrences: download key %s is dead server-side (%s). ",
                "Clearing it and submitting a fresh request."
              ),
              dl_key, .err
            ))
            .gbif_clear_pending_key(meta_path, meta)
            redownload_key <- NULL
            .pending_key <- FALSE
            dl_key <- NULL
            next
          } else if (inherits(.waited, "gbif_submit_failure")) {
            .poll_failed <- .waited
          }
        }
      } else {
        message(sprintf(
          "download_gbif_occurrences: submitting GBIF download request for %d key(s)...",
          length(keys)
        ))

        # Build predicate list. Rank-specific OR ensures family/genus keys reach
        # all descendant records (download API taxonKey is exact-match only).
        # basis_keep is optional -- when supplied it shrinks the download server-side.
        #
        # The request body is built HERE, not by rgbif's pred_*() helpers, so the
        # checklist is in it on every rgbif version: rgbif 3.9.0 writes its own
        # default checklist (Catalogue of Life) into each taxon predicate unless
        # told otherwise -- the Backbone keys then match nothing, and GBIF returns
        # an empty download without an error (measured 12-16: 2 downloads, 0
        # records, against 626,707 by occ_search) -- and rgbif < 3.9.0 cannot set
        # a checklist at all. The built body is walked before it is sent.
        .body <- .gbif_download_body(
          keys = keys, year_parts = yr_parts, geometry = geometry,
          exclude_absent = exclude_absent, basis_keep = basis_keep,
          format = format, checklist = checklist, creator = gbif_user
        )
        .gbif_check_request_checklist(.body, checklist)
        dl_req <- .gbif_submit_with_retry(
          list(),
          list(
            body = as.character(jsonlite::toJSON(.body, auto_unbox = TRUE)),
            format = format, user = gbif_user, pwd = gbif_pwd, email = gbif_email
          ),
          max_attempts = as.integer(submit_attempts), waits = submit_wait
        )
        if (inherits(dl_req, "gbif_submit_failure")) {
          # GBIF itself refused the request (a 5xx/timeout, retried above). A
          # verified cached zip for THIS EXACT query -- the one overwrite = TRUE
          # was about to replace -- is the only thing that can rescue the run,
          # and it is used loudly, never silently: this is the difference between
          # a 5-hour production run dying at Step 3 and it completing on data
          # that is identical unless GBIF changed since the cache was written.
          .fallback_zip <- if (!is.null(old_zip_path) && file.exists(old_zip_path) &&
            isTRUE(.gbif_zip_intact(old_zip_path)$ok)) {
            old_zip_path
          } else {
            NULL
          }
          .err <- gsub("\\s+", " ", conditionMessage(dl_req$error))
          if (identical(on_submit_failure, "use_cache") && !is.null(.fallback_zip)) {
            .meta_ts <- tryCatch(readRDS(meta_path)$timestamp, error = function(e) NA)
            warning(sprintf(
              paste0(
                "download_gbif_occurrences: GBIF rejected the download request %d time(s) (%s). ",
                "USING THE VERIFIED CACHED ZIP for this exact query instead (fetched %s, key %s). ",
                "The data are identical unless GBIF's holdings changed since then. Re-run with ",
                "overwrite = TRUE once GBIF is back if you need a fresh pull; pass ",
                "on_submit_failure = \"error\" to fail instead of falling back."
              ),
              dl_req$attempts, .err, format(.meta_ts, "%Y-%m-%d %H:%M"), meta$dl_key
            ), call. = FALSE)
            dl_key <- meta$dl_key
            zip_path <- .fallback_zip
            old_zip_path <- NULL # it is the live zip again; nothing to clean up
            .served_from_cache_fallback <- TRUE
          } else {
            stop(sprintf(
              paste0(
                "download_gbif_occurrences: GBIF rejected the download request %d time(s) (%s). ",
                "This is a GBIF-side failure, not a query problem%s. Wait and re-run; ",
                "check https://www.gbif.org/health for outages."
              ),
              dl_req$attempts, .err,
              if (is.null(.fallback_zip)) {
                paste0(" -- and no verified cached zip for this exact ",
                       "query exists to fall back on")
              } else {
                ""
              }
            ), call. = FALSE)
          }
        } else {
          dl_key <- as.character(dl_req)
          message(sprintf(
            "  Download key: %s\n  Waiting for GBIF to prepare the file (polling every %d s)...",
            dl_key, as.integer(max(status_ping, 3))
          ))

          .waited <- .gbif_wait_with_retry(dl_key, status_ping = max(status_ping, 3L),
            max_attempts = as.integer(submit_attempts), waits = submit_wait
          )
          if (inherits(.waited, "gbif_poll_dead")) {
            # A BRAND-NEW key failing non-transiently is a real problem, not a
            # stale-cache situation to route around -- an immediate error.
            stop(sprintf(
              "download_gbif_occurrences: polling download key %s failed with a non-transient error: %s",
              dl_key, gsub("\\s+", " ", conditionMessage(.waited$error))
            ), call. = FALSE)
          } else if (inherits(.waited, "gbif_submit_failure")) {
            .poll_failed <- .waited
          }
        }
      }
      break
    }
    if (!is.null(.poll_failed)) {
      .fallback_zip <- if (!is.null(old_zip_path) && file.exists(old_zip_path) &&
        isTRUE(.gbif_zip_intact(old_zip_path)$ok)) {
        old_zip_path
      } else {
        NULL
      }
      .err <- gsub("\\s+", " ", conditionMessage(.poll_failed$error))
      if (identical(on_submit_failure, "use_cache") && !is.null(.fallback_zip)) {
        .meta_ts <- tryCatch(readRDS(meta_path)$timestamp, error = function(e) NA)
        warning(sprintf(
          paste0(
            "download_gbif_occurrences: GBIF accepted download key %s but its status could not be ",
            "polled in %d attempt(s) (%s). USING THE VERIFIED CACHED ZIP for this exact query ",
            "instead (fetched %s, key %s); the new key stays prepared server-side. Pass ",
            "on_submit_failure = \"error\" to fail instead of falling back."
          ),
          dl_key, .poll_failed$attempts, .err, format(.meta_ts, "%Y-%m-%d %H:%M"), meta$dl_key
        ), call. = FALSE)
        dl_key <- meta$dl_key
        zip_path <- .fallback_zip
        old_zip_path <- NULL
        .served_from_cache_fallback <- TRUE
      } else {
        .gbif_record_pending_key(meta_path, dl_key, dest_dir_for = cache_dir,
                                   geometry = geometry, key_provenance = TaxaTools::taxaid_key_provenance(checklist))
        stop(sprintf(
          paste0(
            "download_gbif_occurrences: GBIF accepted download key %s but its status could not be ",
            "polled in %d attempt(s) (%s). The key stays prepared server-side and has been recorded ",
            "in the cache metadata, so simply re-running fetches it without a new request. ",
            "Check https://www.gbif.org/health if it keeps failing."
          ),
          dl_key, .poll_failed$attempts, .err
        ), call. = FALSE)
      }
    }

    if (!isTRUE(.served_from_cache_fallback)) {
    # Download zip to cache_dir (or tempdir if caching disabled)
    dest_dir <- if (!is.null(cache_dir)) {
      dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
      cache_dir
    } else {
      tempdir()
    }
    zip_path <- file.path(dest_dir, paste0(dl_key, ".zip"))

    # Empty / wrong-checklist guard, BEFORE any bytes move: GBIF's record count
    # for the prepared file against an occurrence-search count of the same query.
    .count_check <- .gbif_check_prepared_count(
      dl_key,
      expected = .gbif_expected_count(
        keys = keys, checklist = checklist, geometry = geometry, year_parts = yr_parts,
        exclude_absent = exclude_absent, basis_keep = basis_keep
      ),
      count_ratio = count_ratio, allow_empty = allow_empty,
      checklist = checklist, keys = keys
    )

    # Consent + cost communication, placed BEFORE any bytes move (GBIF reports
    # size and record count as soon as the download is prepared).
    .prior_zip <- if (!is.null(meta_path) && file.exists(meta_path)) {
      .m <- tryCatch(readRDS(meta_path), error = function(e) NULL)
      if (!is.null(.m) && file.exists(.m$zip_path) &&
        TaxaTools::taxaid_check_key_provenance(.m$key_provenance, "download_gbif_occurrences cache", "snapshot", checklist) &&
        isTRUE(.gbif_zip_intact(.m$zip_path)$ok)) {
        .m$zip_path
      } else {
        NULL
      }
    } else {
      NULL
    }
    .decision <- .gbif_download_consent(dl_key, cache_dir, .prior_zip,
      prompt_mb = prompt_mb, keys = keys,
      allow_prompts = allow_prompts
    )
    if (identical(.decision, "abort")) {
      stop("download_gbif_occurrences: aborted before downloading, at your request. ",
        "Narrow the query and re-run -- `geometry` (a smaller polygon), `keys` ",
        "(fewer taxa), `year_range`, or `basis_keep` all shrink it. The prepared ",
        "download stays available on GBIF as key ", dl_key,
        " if you change your mind.",
        call. = FALSE
      )
    }
    if (identical(.decision, "use_cache") && !is.null(.prior_zip)) {
      message("download_gbif_occurrences: using the cached zip; no download made.")
      zip_path <- .prior_zip
      old_zip_path <- NULL # nothing superseded, so nothing to clean up
    } else {
      # Verify EVERY download before it is cached, and retry once. A truncated
      # transfer is precisely the transient failure a retry fixes, and caching
      # an unverified zip is what turns one bad night into a permanent
      # failure. GBIF's declared size makes the check exact when reachable;
      # the structural test stands alone when it is not.
      .expected <- .gbif_declared_size(dl_key)
      .chk <- list(ok = FALSE, reason = "not attempted")
      # A thrown transfer error (curl "Connection timed out", "Empty reply", a
      # reset) is treated as the same transient failure as a bad zip: both
      # retry, with the same backoff the request step uses, and both can fall
      # back to the verified cached zip when GBIF stays down.
      .get_attempts <- max(2L, as.integer(submit_attempts))
      for (.attempt in seq_len(.get_attempts)) {
        .got <- tryCatch(
          {
            rgbif::occ_download_get(dl_key, path = dest_dir, overwrite = TRUE)
            TRUE
          },
          error = function(e) .redact_gbif_condition(e, list(gbif_user, gbif_pwd, gbif_email))
        )
        if (inherits(.got, "error")) {
          .chk <- list(ok = FALSE, reason = paste(
            "transfer error:", gsub("\\s+", " ", conditionMessage(.got))
          ))
        } else if (!file.exists(zip_path)) {
          .chk <- list(ok = FALSE, reason = "no file written")
        } else {
          .chk <- .gbif_zip_intact(zip_path, expected_size = .expected)
        }
        if (isTRUE(.chk$ok)) break
        message(sprintf(
          "  Download attempt %d of %d failed (%s).",
          .attempt, .get_attempts, substr(.chk$reason, 1L, 160L)
        ))
        if (file.exists(zip_path)) file.remove(zip_path)
        if (.attempt < .get_attempts) {
          .w <- submit_wait[min(.attempt, length(submit_wait))]
          message(sprintf("  Retrying the same prepared key in %s s...", format(.w)))
          Sys.sleep(.w)
        }
      }
      if (!isTRUE(.chk$ok)) {
        .fallback_zip <- if (!is.null(old_zip_path) && file.exists(old_zip_path) &&
          isTRUE(.gbif_zip_intact(old_zip_path)$ok)) {
          old_zip_path
        } else {
          NULL
        }
        if (identical(on_submit_failure, "use_cache") && !is.null(.fallback_zip)) {
          .meta_ts <- tryCatch(readRDS(meta_path)$timestamp, error = function(e) NA)
          warning(sprintf(
            paste0(
              "download_gbif_occurrences: GBIF prepared download key %s but the file could not ",
              "be fetched in %d attempt(s) (%s). USING THE VERIFIED CACHED ZIP for this exact ",
              "query instead (fetched %s, key %s). The data are identical unless GBIF's holdings ",
              "changed since then; the new key stays prepared server-side. Re-run with ",
              "overwrite = TRUE once GBIF is back for a fresh pull; pass ",
              "on_submit_failure = \"error\" to fail instead of falling back."
            ),
            dl_key, .get_attempts, substr(.chk$reason, 1L, 160L),
            format(.meta_ts, "%Y-%m-%d %H:%M"), meta$dl_key
          ), call. = FALSE)
          dl_key <- meta$dl_key
          zip_path <- .fallback_zip
          old_zip_path <- NULL
          .served_from_cache_fallback <- TRUE
        } else {
          .gbif_record_pending_key(meta_path, dl_key, dest_dir_for = cache_dir,
                                   geometry = geometry, key_provenance = TaxaTools::taxaid_key_provenance(checklist))
          stop(sprintf(
            paste0(
              "download_gbif_occurrences: the GBIF zip for key %s could not be downloaded ",
              "intact after %d attempts (%s). Nothing was cached, so simply re-running is ",
              "safe -- the key stays prepared server-side and is recorded so the re-run ",
              "fetches it without a new request%s. If it keeps failing, check ",
              "https://www.gbif.org/health, free disk space and network stability, or fetch ",
              "it by hand from\n  %s"
            ),
            dl_key, .get_attempts, substr(.chk$reason, 1L, 160L),
            if (is.null(.fallback_zip)) " (no verified cached zip for this exact query exists to fall back on)" else "",
            sprintf("https://api.gbif.org/v1/occurrence/download/request/%s.zip", dl_key)
          ), call. = FALSE)
        }
      }
      if (!isTRUE(.served_from_cache_fallback)) message(sprintf(
        "  Zip saved to: %s (verified%s)", zip_path,
        if (is.null(.expected)) {
          " structurally"
        } else {
          sprintf(
            ", %s bytes as GBIF declares",
            format(.expected, big.mark = ",")
          )
        }
      ))
    }

    # Save metadata -- only ever AFTER verification passes (and never when the
    # verified cached zip was used as a fallback: its metadata is already right).
    if (!is.null(meta_path) && !isTRUE(.served_from_cache_fallback)) {
      saveRDS(
        list(
          dl_key = dl_key, zip_path = zip_path, timestamp = Sys.time(),
          # Recorded so the nchar()-only key cannot serve another polygon's
          # download; verified on read above.
          geometry = geometry,
          checklist = checklist, format = format,
          key_provenance = TaxaTools::taxaid_key_provenance(checklist)
        ),
        meta_path
      )
      message(
        "  Zip cached. Starting import now -- please wait for the R prompt to return.\n",
        "  (Re-running with the same parameters will skip the GBIF wait.)"
      )
    }

    if (!is.null(old_zip_path) && file.exists(old_zip_path)) {
      file.remove(old_zip_path)
      message(sprintf("  Removed previous cached zip: %s", old_zip_path))
    }
    } # end !.served_from_cache_fallback
  }

  # --- Import -----------------------------------------------------------------
  fsize_mb <- round(file.info(zip_path)$size / 1024^2, 1)
  message(sprintf(
    "download_gbif_occurrences: importing records (zip: %.1f MB) -- still working, please wait...",
    fsize_mb
  ))
  t_import <- proc.time()["elapsed"]
  raw <- .read_gbif_zip(zip_path, select_cols = select_cols)
  message(sprintf(
    "  Imported %d rows in %.0f s.", nrow(raw),
    proc.time()["elapsed"] - t_import
  ))

  # ---- Zip retention -------------------------------------------------------
  # Deleted only AFTER a successful import, so a failed import never loses the
  # bytes. The metadata file stays, so the download key remains recoverable and
  # a later identical call re-fetches the same prepared file rather than
  # queueing a new request.
  if (!isTRUE(keep_zip) && !is.null(cache_dir) && file.exists(zip_path)) {
    .zip_mb <- file.info(zip_path)$size / 1024^2
    if (isTRUE(file.remove(zip_path))) {
      message(sprintf(
        paste0(
          "  keep_zip = FALSE: removed the %.1f MB zip after import. The download key\n",
          "  (%s) is kept, so an identical re-run re-fetches it without a new request."
        ),
        .zip_mb, dl_key %||% "unknown"
      ))
    }
  }

  # Normalise SIMPLE_CSV column names to match occ_data() conventions so that
  # filter_gbif_quality() and other downstream functions work without changes.
  # Known divergences: SIMPLE_CSV uses singular forms for a few fields.
  simple_csv_renames <- c(issue = "issues")
  for (from in names(simple_csv_renames)) {
    to <- simple_csv_renames[[from]]
    if (from %in% names(raw) && !to %in% names(raw)) {
      names(raw)[names(raw) == from] <- to
    }
  }

  if (is.null(raw) || nrow(raw) == 0L) {
    warning(
      "download_gbif_occurrences: no records in download. ",
      "Check that keys are valid and the geometry intersects known records.",
      call. = FALSE
    )
    return(dplyr::tibble())
  }

  # Hierarchy validation is intentionally omitted here. The download API's
  # rank-specific predicates (familyKey, genusKey, speciesKey OR) already
  # filter server-side. GBIF SIMPLE_CSV does not include familyKey/genusKey/
  # etc. -- only taxonKey and speciesKey -- so key-based validation would
  # incorrectly drop every species-level record (whose taxonKey is a species
  # key, not the queried family key).

  # --- Apply per-key limit ----------------------------------------------------
  t_limit <- proc.time()["elapsed"]
  capped_keys <- character(0)
  if (!is.null(limit)) {
    if ("taxonKey" %in% names(raw)) {
      counts <- tapply(seq_len(nrow(raw)), raw$taxonKey, length)
      n_over <- sum(counts > limit)
      # Truncation is applied HERE, after import -- and what survives is
      # GBIF's own return order, a non-random prefix, NOT a sample. Reported
      # as a warning (not a message) because a silent cap destroys exactly
      # the quantity an occurrence-composition prior is built from: in
      # production data, a limit of 10,000 truncated 45 of Mugu's 231 taxa
      # (95% of the pool) and 110 of PtConception's 666, leaving every capped
      # species with an IDENTICAL spatial distribution because the prefixes
      # came from the same few large survey datasets. `limit = NULL` avoids
      # this entirely and costs nothing -- the records are already
      # downloaded.
      if (n_over > 0L) {
        .cap_msg <- sprintf(
          paste0(
            "download_gbif_occurrences: %d of %d taxon key(s) exceeded limit = %s ",
            "and were TRUNCATED (%.0f%% of rows). Kept records are GBIF's return order, ",
            "not a random sample, so abundance AND spatial pattern are unreliable for ",
            "those taxa. Pass limit = NULL to keep every record -- they are already downloaded."
          ),
          n_over, length(counts), format(limit),
          100 * sum(counts[counts > limit]) / nrow(raw)
        )
        if (identical(on_cap, "error")) stop(.cap_msg, call. = FALSE)
        warning(.cap_msg, call. = FALSE)
        capped_keys <- names(counts)[counts > limit]
      }
      raw <- raw |>
        dplyr::group_by(taxonKey) |>
        dplyr::slice_head(n = limit) |>
        dplyr::ungroup() |>
        as.data.frame()
    } else if (nrow(raw) > limit) {
      warning(sprintf(
        paste0(
          "download_gbif_occurrences: taxonKey column absent; truncating total ",
          "rows to %d (was %d). Per-key limit could not be applied."
        ),
        limit, nrow(raw)
      ), call. = FALSE)
      raw <- raw[seq_len(limit), , drop = FALSE]
    }
    elapsed_limit <- proc.time()["elapsed"] - t_limit
    if (elapsed_limit > 2) {
      message(sprintf("  Per-key limit applied in %.0f s.", elapsed_limit))
    }
  }

  # --- Person-name and free-text columns (sec-fixes-2 item 5) ----------------
  # Left out of the returned table after the import, filters and limit; the zip on disk is unchanged.
  raw <- .drop_person_fields(raw, keep = keep_person_fields, what = "download_gbif_occurrences")

  # --- Bibliographic citation -------------------------------------------------
  # Construct the GBIF download portal URL directly from the key -- avoids an
  # occ_download_meta() network call that can hang indefinitely with no timeout.
  # The DOI (10.15468/dl.XXXXXX) is registered asynchronously by GBIF and is
  # accessible via the portal URL below once the download record is published.
  doi_url <- if (!is.null(dl_key) && nzchar(dl_key)) {
    paste0("https://www.gbif.org/occurrence/download/", dl_key)
  } else {
    "GBIF.org occurrence download (key unavailable)"
  }
  raw$bibliographicCitation <- doi_url

  message(sprintf(
    "download_gbif_occurrences: %d records retrieved for %d key(s).",
    nrow(raw), length(keys)
  ))

  # --- Attributes -------------------------------------------------------------
  attr(raw, "download_key") <- dl_key %||% NA_character_
  attr(raw, "served_from_cache_after_failure") <- isTRUE(.served_from_cache_fallback)
  attr(raw, "capped_keys") <- capped_keys
  attr(raw, "report_params") <- list(
    source     = "GBIF (async download)",
    n_keys     = length(keys),
    n_records  = nrow(raw),
    doi        = doi_url,
    geometry   = geometry,
    year_range = year_range,
    checklist  = checklist,
    format     = format,
    count_check = .count_check,
    col_release = TaxaTools::taxaid_key_provenance(checklist)$col_release # NULL under the Backbone
  )

  # --- Cache summary / offer to clear ------------------------------------------
  # Wrapped: this block is PURELY COSMETIC -- a size report and an optional
  # housekeeping prompt -- and it runs AFTER the download, the import and the
  # attribute assembly are all complete. Anything that throws in here would
  # discard the entire result: a package reinstall underneath a running
  # session can make a lazy-load read of .taxafetch_cache_patterns fail
  # ("lazy-load database ... is corrupt"), which would throw away every
  # successfully imported row (1,717,250 in one real case) at the last step.
  # A reporting convenience must never be able to lose the data. force = TRUE
  # for the same reason: this call only counts and reports, never deletes, so
  # an unrelated file sitting in cache_dir (a stray non-cache leftover) must
  # not turn a cosmetic report into a warning.
  .cache_report <- function() {
    if (!is.null(cache_dir)) {
      inv <- TaxaTools::list_cache_files(cache_dir, .taxafetch_cache_patterns, force = TRUE)
      if (nrow(inv) > 0L) {
        total_mb <- sum(inv$size_mb)
        # GB once past a gigabyte: "17123.7 MB" is a number people have to stop
        # and convert before it means anything.
        .gb <- function(mb) {
          if (mb >= 1024) {
            sprintf("%.1f GB", mb / 1024)
          } else {
            sprintf("%.1f MB", mb)
          }
        }
        message(sprintf(
          "download_gbif_occurrences: TaxaFetch cache: %d file(s), %s in %s.",
          nrow(inv), .gb(total_mb), normalizePath(cache_dir, mustWork = FALSE)
        ))
        # This query's own zip is called out separately and offered as a KEEP
        # -- deleting the file just downloaded would make an identical re-run
        # pay for it again. Naming its size is also the honest way to show
        # what caching buys.
        this_zip <- if (!is.null(zip_path) && file.exists(zip_path)) {
          normalizePath(zip_path, mustWork = FALSE)
        } else {
          NA_character_
        }
        this_mb <- if (!is.na(this_zip)) file.info(this_zip)$size / 1024^2 else 0
        other_mb <- max(total_mb - this_mb, 0)
        if (!is.na(this_zip)) {
          message(sprintf(
            "  This query's own zip is %s -- keeping it makes an identical re-run free.",
            .gb(this_mb)
          ))
        }
        if (total_mb > cache_prompt_mb) {
          if (isTRUE(allow_prompts) && interactive()) {
            choice <- utils::menu(
              c(
                "Leave it as it is",
                sprintf("Remove OTHER cached downloads (%s), keep this query's zip", .gb(other_mb)),
                sprintf("Remove everything including this query's zip (%s)", .gb(total_mb))
              ),
              title = sprintf("The TaxaFetch cache is %s. Free some space?", .gb(total_mb))
            )
            if (identical(choice, 2L)) {
              keep <- if (!is.na(this_zip)) this_zip else character(0)
              gone <- inv$path[normalizePath(inv$path, mustWork = FALSE) != keep]
              removed <- sum(file.remove(gone))
              message(sprintf("  Removed %d file(s); this query's zip kept.", removed))
            } else if (identical(choice, 3L)) {
              taxafetch_clear_cache(cache_dir = cache_dir, dry_run = FALSE)
            }
          } else {
            # Report the same choices as COMMANDS. Never block: a menu here
            # consumes the rest of a sourced script as its answers.
            message(sprintf(
              paste0(
                "  Over the %s reporting threshold. To free space (nothing is removed automatically):\n",
                "    TaxaFetch::taxafetch_clear_cache(dry_run = TRUE)        # see what is there\n",
                "    TaxaFetch::taxafetch_clear_cache(orphans_only = TRUE)   # superseded files only\n",
                "    TaxaFetch::taxafetch_clear_cache(older_than_days = 30)  # keep recent downloads%s"
              ),
              .gb(cache_prompt_mb),
              if (!is.na(this_zip)) {
                sprintf(
                  "\n  This query's zip is %s -- keep it unless you are done with this query.",
                  .gb(this_mb)
                )
              } else {
                ""
              }
            ))
          }
        }
      }
    }
  }
  tryCatch(.cache_report(), error = function(e) {
    warning(sprintf(
      paste0(
        "download_gbif_occurrences: the cache-size report failed (%s). The ",
        "downloaded data is unaffected and is being returned normally."
      ),
      conditionMessage(e)
    ), call. = FALSE)
  })

  # --- Completion sound -------------------------------------------------------
  if (beep) {
    if (requireNamespace("beepr", quietly = TRUE)) beepr::beep(sound = 2L) else cat("\007")
  }

  raw
}


# ==============================================================================
# Internal helpers
# ==============================================================================

#' Build the metadata RDS path for a download_gbif_occurrences call
#'
#' Encodes key count, a content hash of the sorted key set, geometry length,
#' and year range. Changing any parameter produces a different path and
#' triggers a fresh download.
#'
#' @param cache_dir Character or NULL.
#' @param keys Character vector of keys (deduped, NA-free).
#' @param geometry WKT string.
#' @param year_range Character year range.
#' @param checklist GBIF checklist key the keys are read against.
#' @param format GBIF download format.
#' @return A file path string, or NULL if cache_dir is NULL.
#' @noRd
.gbif_dl_meta_path <- function(cache_dir, keys, geometry, year_range,
                               basis_keep = NULL, exclude_absent = TRUE,
                               checklist = TaxaTools::taxaid_gbif_taxonomy(),
                               format = "DWCA") {
  if (is.null(cache_dir)) {
    return(NULL)
  }
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  # WARNING: `geometry` enters this key only as nchar(), NOT as its content,
  # so two different polygons of equal WKT string length collide. That is not
  # hypothetical -- editing one bbox coordinate from "-122.385" to "-122.386"
  # preserves the length exactly, and the cache would then serve the WRONG
  # REGION'S occurrences under the same key. The key itself is left alone
  # deliberately: adding a geometry hash would orphan every existing GBIF zip
  # at once (163 MB here, and tens of GB in a large cache), a growth pattern
  # worth avoiding. Instead the full geometry is stored INSIDE the cached
  # metadata and verified on read -- see the `meta$geometry` check in
  # download_gbif_occurrences().
  #
  # The key-SET component, by contrast, previously WAS
  # `as.integer(sum(as.numeric(keys)) %% 1e9)` -- a count-plus-checksum, not
  # a hash, and the same collision-prone shape removed from
  # check_geographic_outliers() for the same reason: two disjoint taxon-key
  # sets can sum to the same value mod 1e9, producing the SAME filename for
  # DIFFERENT taxa, so the second call would silently read the first call's
  # download metadata. Unlike the geometry decision above, keeping this
  # checksum bought nothing worth the risk, so it is replaced with
  # `rlang::hash()` of the sorted key set (the ecosystem's real hashing
  # convention -- see `.query_hash()` in literature_search.R and the
  # verdict-cache key in check_geographic_outliers()). This changes every
  # existing meta filename, so the on-disk GBIF download-zip cache is a
  # total miss after this change and re-downloads; that cache is disposable
  # by design (`taxafetch_clear_cache(zips_only = TRUE)`).
  basis_tag <- if (!is.null(basis_keep)) paste0("_b", sum(nchar(basis_keep))) else ""
  absent_tag <- if (isTRUE(exclude_absent)) "_pres" else ""
  # The checklist the keys are read against, and the file format, are part of
  # the query: a Backbone download must never be served to a run under another
  # checklist, nor a SIMPLE_CSV (no event or effort columns) to a DWCA request.
  checklist_tag <- paste0("_cl", substr(.cache_hash(checklist), 1L, 8L))
  format_tag <- paste0("_", tolower(format))
  sig <- sprintf(
    "%dk_s%s_g%d_%s%s%s%s%s",
    length(keys),
    .cache_hash(sort(.gbif_key_text(keys))), # type-independent: 2333923L and "2333923" are the same key set
    if (is.null(geometry)) 0L else nchar(geometry),
    gsub("[^0-9]", "", year_range),
    basis_tag,
    absent_tag,
    checklist_tag,
    format_tag
  )
  file.path(cache_dir, paste0("gbif_dl_", sig, "_meta.rds"))
}


# ------------------------------------------------------------------------------
# Checklist-explicit download request, and the empty / wrong-checklist guard
# ------------------------------------------------------------------------------

#' Keys as text for requests and cache keys: numbers written in full (never "1e+05"), NA kept
#' @noRd
.gbif_key_text <- function(keys) {
  if (is.numeric(keys)) {
    out <- rep(NA_character_, length(keys))
    out[!is.na(keys)] <- format(keys[!is.na(keys)], scientific = FALSE, trim = TRUE)
    return(out)
  }
  as.character(keys)
}

#' GBIF predicate keys that name taxa, and so are read against a checklist
#' @noRd
.GBIF_TAXON_PREDICATE_KEYS <- c(
  "TAXON_KEY", "ACCEPTED_TAXON_KEY", "KINGDOM_KEY", "PHYLUM_KEY", "CLASS_KEY",
  "ORDER_KEY", "FAMILY_KEY", "GENUS_KEY", "SUBGENUS_KEY", "SPECIES_KEY"
)

#' Build the GBIF download request body (a list, serialised with
#' jsonlite::toJSON(auto_unbox = TRUE)). `checklistKey` is set at the root AND
#' on every taxon predicate. No e-mail address is written into the body
#' (`sendNotification = FALSE`); rgbif still receives it as an argument.
#' @noRd
.gbif_download_body <- function(keys, year_parts, geometry, exclude_absent, basis_keep,
                                format, checklist, creator) {
  vals <- as.list(.gbif_key_text(keys))
  taxon <- lapply(c("TAXON_KEY", "FAMILY_KEY", "GENUS_KEY", "SPECIES_KEY"), function(k) {
    list(type = "in", key = k, values = vals, checklistKey = checklist)
  })
  preds <- list(
    list(type = "or", predicates = taxon),
    list(type = "greaterThanOrEquals", key = "YEAR", value = as.character(year_parts[1L])),
    list(type = "lessThanOrEquals", key = "YEAR", value = as.character(year_parts[2L])),
    list(type = "equals", key = "HAS_COORDINATE", value = "true")
  )
  # Spatial restriction only when one was asked for; NULL = global.
  if (!is.null(geometry)) preds <- c(preds, list(list(type = "within", geometry = geometry)))
  if (isTRUE(exclude_absent)) {
    preds <- c(preds, list(list(type = "equals", key = "OCCURRENCE_STATUS", value = "PRESENT")))
  }
  if (!is.null(basis_keep)) {
    preds <- c(preds, list(list(type = "in", key = "BASIS_OF_RECORD", values = as.list(basis_keep))))
  }
  list(
    creator = creator, sendNotification = FALSE, format = format,
    checklistKey = checklist,
    predicate = list(type = "and", predicates = preds)
  )
}

#' Every predicate in a request body, flattened (type, key, checklistKey)
#' @noRd
.gbif_walk_predicates <- function(p) {
  out <- list()
  walk <- function(x) {
    if (!is.list(x)) return(invisible())
    if (!is.null(x$type)) {
      out[[length(out) + 1L]] <<- data.frame(
        type = as.character(x$type),
        key = if (is.null(x$key)) NA_character_ else as.character(x$key),
        checklistKey = if (is.null(x$checklistKey)) NA_character_ else as.character(x$checklistKey),
        stringsAsFactors = FALSE
      )
    }
    for (y in x) walk(y)
  }
  walk(p)
  if (!length(out)) {
    return(data.frame(type = character(0), key = character(0), checklistKey = character(0)))
  }
  do.call(rbind, out)
}

#' Stop (class `taxaid_gbif_request_checklist_mismatch`) unless the request's
#' root checklistKey AND every taxon predicate's checklistKey are `checklist`,
#' and at least one taxon predicate exists. Accepts the body as a list or JSON.
#' @noRd
.gbif_check_request_checklist <- function(body, checklist) {
  if (is.character(body)) body <- jsonlite::fromJSON(body, simplifyVector = FALSE)
  wk <- .gbif_walk_predicates(body$predicate)
  tx <- wk[!is.na(wk$key) & wk$key %in% .GBIF_TAXON_PREDICATE_KEYS, , drop = FALSE]
  root <- if (is.null(body$checklistKey)) NA_character_ else as.character(body$checklistKey)
  bad <- tx[is.na(tx$checklistKey) | tx$checklistKey != checklist, , drop = FALSE]
  if (!nrow(tx) || !identical(root, checklist) || nrow(bad)) {
    stop(structure(class = c("taxaid_gbif_request_checklist_mismatch", "error", "condition"), list(
      message = sprintf(paste0(
        "download_gbif_occurrences: the download request does not read every taxon key against checklist %s ",
        "(root checklistKey %s; %d taxon predicate(s), %d with another or no checklist: %s). Not submitted: ",
        "GBIF would read the keys against another taxonomy and return other taxa or none, without an error."
      ), checklist, root, nrow(tx), nrow(bad),
      if (nrow(bad)) paste(sprintf("%s=%s", bad$key, bad$checklistKey), collapse = ", ") else "-"),
      call = NULL
    )))
  }
  invisible(TRUE)
}

#' Bounds on the occurrence-search count for the same query as the download
#' (taxonKey in search is hierarchical, so it covers the download's
#' TAXON/FAMILY/GENUS/SPECIES_KEY OR).
#'
#' One GET carries every key only for small sets: the largest real call so far
#' sent 924 family keys (PtConception/CI pool), about 16 KB of query string. So
#' the sorted keys are counted in chunks of `chunk` keys. Chunk counts cannot
#' simply be summed when the set nests (a family key and one of its species
#' in different chunks count the same record twice), so two bounds are
#' returned: the largest chunk count (no larger than the true count) and the
#' sum (no smaller than it). With one chunk both are the exact count.
#' Returns c(lower, upper), or c(NA, NA) when any chunk's count cannot be read.
#' @noRd
.gbif_expected_count <- function(keys, checklist, geometry, year_parts, exclude_absent, basis_keep,
                                 chunk = 100L) {
  ks <- sort(unique(keys))
  groups <- split(ks, ceiling(seq_along(ks) / chunk))
  counts <- vapply(groups, function(k) {
    args <- list(
      taxonKey = paste(.gbif_key_text(k), collapse = ";"),
      checklistKey = checklist, hasCoordinate = TRUE,
      year = paste(year_parts, collapse = ","), limit = 0
    )
    if (!is.null(geometry)) args$geometry <- geometry
    if (isTRUE(exclude_absent)) args$occurrenceStatus <- "PRESENT"
    if (!is.null(basis_keep)) args$basisOfRecord <- paste(basis_keep, collapse = ";")
    n <- tryCatch(do.call(rgbif::occ_search, args)$meta$count, error = function(e) NULL)
    n <- suppressWarnings(as.numeric(n))
    if (length(n) == 1L && is.finite(n) && n >= 0) n else NA_real_
  }, numeric(1))
  if (!length(counts) || anyNA(counts)) return(c(NA_real_, NA_real_))
  c(max(counts), sum(counts))
}

#' GBIF's record count for a prepared download; NA when unreadable
#' @noRd
.gbif_prepared_total <- function(dl_key) {
  m <- tryCatch(rgbif::occ_download_meta(dl_key), error = function(e) NULL)
  n <- suppressWarnings(as.numeric(m$totalRecords))
  if (length(n) == 1L && is.finite(n) && n >= 0) n else NA_real_
}

#' The empty / wrong-checklist guard on a prepared download, before any bytes
#' move. 0 records stops (class `taxaid_gbif_empty_download`) on its own,
#' whatever the search count, unless `allow_empty`. Otherwise the record count
#' must lie in [count_ratio[1] * lower, count_ratio[2] * upper], where
#' `expected` = c(lower, upper) from .gbif_expected_count() (equal when the
#' keys fit one search); outside, stop (class `taxaid_gbif_count_mismatch`).
#' An unreadable count warns (class `taxaid_gbif_count_unchecked`).
#' Returns list(total, expected_lower, expected_upper, ratio_lower, ratio_upper, status).
#' @noRd
.gbif_check_prepared_count <- function(dl_key, expected, count_ratio, allow_empty, checklist, keys) {
  total <- .gbif_prepared_total(dl_key)
  expected <- suppressWarnings(as.numeric(expected))
  expected <- if (length(expected) == 1L) rep(expected, 2L) else expected[1:2]
  lo <- expected[1L]; hi <- expected[2L]
  first <- paste(utils::head(.gbif_key_text(keys), 5L), collapse = ", ")
  exp_txt <- if (anyNA(expected)) "unknown" else if (lo == hi) format(lo, big.mark = ",") else
    sprintf("between %s and %s", format(lo, big.mark = ","), format(hi, big.mark = ","))
  res <- list(total = total, expected_lower = lo, expected_upper = hi,
              ratio_lower = NA_real_, ratio_upper = NA_real_, status = "checked")
  if (is.na(total)) {
    warning(structure(class = c("taxaid_gbif_count_unchecked", "warning", "condition"), list(
      message = sprintf(paste0(
        "download_gbif_occurrences: GBIF's record count for download %s could not be read, so the ",
        "empty-download check did not run. Check the result's row count."
      ), dl_key),
      call = NULL
    )))
    res$status <- "unchecked"
    return(res)
  }
  # Empty stops on its own: no search count, readable or not, can excuse it.
  if (total == 0) {
    if (isTRUE(allow_empty)) {
      message(sprintf("download_gbif_occurrences: download %s has 0 records (allow_empty = TRUE).", dl_key))
      res$status <- "empty_allowed"
      return(res)
    }
    stop(structure(class = c("taxaid_gbif_empty_download", "error", "condition"), list(
      message = sprintf(paste0(
        "download_gbif_occurrences: GBIF prepared download %s with 0 records for %d taxon key(s) (first: %s) ",
        "read against checklist %s; an occurrence search for the same query counts %s. Keys read against the ",
        "wrong checklist give exactly this. Nothing was downloaded. Pass allow_empty = TRUE only for a query ",
        "that truly has no records."
      ), dl_key, length(keys), first, checklist, exp_txt),
      call = NULL
    )))
  }
  if (anyNA(expected)) {
    warning(structure(class = c("taxaid_gbif_count_unchecked", "warning", "condition"), list(
      message = sprintf(paste0(
        "download_gbif_occurrences: the occurrence-search count for this query could not be read, so the ",
        "%s records of download %s were not compared with it."
      ), format(total, big.mark = ","), dl_key),
      call = NULL
    )))
    res$status <- "unchecked"
    return(res)
  }
  res$ratio_lower <- if (hi > 0) total / hi else Inf
  res$ratio_upper <- if (lo > 0) total / lo else Inf
  if (total < count_ratio[1L] * lo || total > count_ratio[2L] * hi) {
    stop(structure(class = c("taxaid_gbif_count_mismatch", "error", "condition"), list(
      message = sprintf(paste0(
        "download_gbif_occurrences: GBIF prepared download %s with %s records, but an occurrence search for ",
        "the same query (checklist %s) counts %s, outside count_ratio [%s, %s]. The download does not hold ",
        "what was asked for; nothing was downloaded."
      ), dl_key, format(total, big.mark = ","), checklist, exp_txt,
      format(count_ratio[1L]), format(count_ratio[2L])),
      call = NULL
    )))
  }
  if (lo != hi) res$status <- "checked_bounds"
  res
}


#' Import occurrence records from a GBIF SIMPLE_CSV or DWCA zip file
#'
#' Unzips to a temporary directory and reads the tab-delimited occurrence
#' file. Uses \code{data.table::fread} when available (much faster for large
#' files); falls back to \code{utils::read.table}.
#'
#' Tell the user what a pending GBIF download will cost, and let them choose
#'
#' Placed where the facts exist: GBIF reports a prepared download's size and
#' record count BEFORE any bytes are transferred, so the decision belongs
#' there rather than after the file has already landed. Communicates, in one
#' place: how big the download is, whether a cached zip for this exact query
#' already exists (and that downloading REPLACES it), what the cache directory
#' currently holds and what it will hold afterwards, and -- when the answer is
#' "that is too much" -- that the real remedy is narrowing the query, naming
#' the arguments that do it.
#'
#' Silent for small downloads (`prompt_mb`) and in any non-interactive session,
#' which must never block: there it reports and proceeds.
#'
#' @return One of "download", "use_cache", "abort".
#' @noRd
.gbif_download_consent <- function(dl_key, cache_dir, cached_zip_path = NULL,
                                   prompt_mb = 50, keys = NULL,
                                   allow_prompts = FALSE) {
  m <- tryCatch(rgbif::occ_download_meta(dl_key), error = function(e) NULL)
  sz <- suppressWarnings(as.numeric(m$size))
  n_rec <- suppressWarnings(as.numeric(m$totalRecords))
  sz_mb <- if (length(sz) == 1L && isTRUE(is.finite(sz))) sz / 1024^2 else NA_real_

  cache_mb <- NA_real_
  if (!is.null(cache_dir) && dir.exists(cache_dir)) {
    f <- list.files(cache_dir, full.names = TRUE, recursive = TRUE)
    if (length(f)) cache_mb <- sum(file.info(f)$size, na.rm = TRUE) / 1024^2
  }
  .gb <- function(mb) {
    if (!isTRUE(is.finite(mb))) {
      "unknown"
    } else if (mb >= 1024) {
      sprintf("%.1f GB", mb / 1024)
    } else {
      sprintf("%.1f MB", mb)
    }
  }

  have_cache <- !is.null(cached_zip_path) && file.exists(cached_zip_path)
  cached_mb <- if (have_cache) file.info(cached_zip_path)$size / 1024^2 else NA_real_

  lines <- c(
    "download_gbif_occurrences: GBIF has prepared this download.",
    sprintf("  records    : %s", if (isTRUE(is.finite(n_rec))) {
      format(n_rec, big.mark = ",")
    } else {
      "unknown"
    }),
    sprintf(
      "  size       : %s%s", .gb(sz_mb),
      if (!is.null(keys)) sprintf("   (%d taxon key(s))", length(keys)) else ""
    ),
    if (!is.null(cache_dir)) sprintf("  cache dir  : %s", cache_dir),
    if (!is.null(cache_dir)) {
      sprintf(
        "  cache now  : %s%s", .gb(cache_mb),
        if (isTRUE(is.finite(cache_mb)) && isTRUE(is.finite(sz_mb))) {
          sprintf(
            "  ->  %s after this download",
            .gb(cache_mb + sz_mb - if (have_cache) cached_mb else 0)
          )
        } else {
          ""
        }
      )
    }
  )
  if (have_cache) {
    lines <- c(
      lines,
      sprintf("  cached zip : a zip for THIS EXACT query already exists (%s).", .gb(cached_mb)),
      "               Downloading again REPLACES it; the result is identical",
      "               unless GBIF's data has changed since."
    )
  } else if (!is.null(cache_dir)) {
    lines <- c(
      lines,
      "  cached zip : none for this query -- the file is kept so an identical",
      "               re-run costs no download."
    )
  }
  message(paste(lines[!vapply(lines, is.null, logical(1))], collapse = "\n"))

  # Reaching this point at all means the caller already asked for a download --
  # with overwrite = FALSE a good cached zip is served earlier and never gets
  # here, so a cache present HERE means overwrite = TRUE, an explicit request.
  # Never quietly override that: a non-interactive session (and any download
  # below the prompt threshold) proceeds, and "use the cache" is offered only
  # as an INTERACTIVE second thought.
  too_small <- !isTRUE(is.finite(sz_mb)) || sz_mb < prompt_mb
  if (too_small || !isTRUE(allow_prompts) || !interactive()) {
    if (!too_small && !isTRUE(allow_prompts)) {
      message(paste0(
        "  Proceeding with the download. To narrow it instead, interrupt and adjust\n",
        "  `geometry` (a smaller polygon), `keys` (fewer taxa), `year_range` or\n",
        "  `basis_keep`. Pass allow_prompts = TRUE to be asked interactively."
      ))
    }
    return("download")
  }

  narrow <- paste0(
    "Abort, to narrow the query first -- geometry (a smaller polygon), ",
    "keys (fewer taxa), year_range, basis_keep"
  )
  opts <- if (have_cache) {
    c(
      sprintf("Use the cached zip -- no download, import now  [recommended]"),
      sprintf("Download %s and replace the cached zip", .gb(sz_mb)),
      narrow
    )
  } else {
    c(sprintf("Download %s now  [recommended]", .gb(sz_mb)), narrow)
  }
  choice <- utils::menu(opts, title = "How do you want to proceed?")
  if (have_cache) {
    switch(as.character(choice),
      "1" = "use_cache",
      "2" = "download",
      "abort"
    )
  } else {
    switch(as.character(choice),
      "1" = "download",
      "abort"
    )
  }
}

#' Is a downloaded GBIF zip actually complete?
#'
#' A zip's central directory lives at the END of the file, so a download that
#' is cut short leaves a file that still starts with a valid local header (and
#' that `file`/magic-byte checks still call "Zip archive data") but cannot be
#' opened by any reader. Checking only `file.exists()` therefore accepts a
#' truncated download, caches it, and fails on every subsequent import --
#' a self-perpetuating poisoned cache. A truncated download can land the
#' overwhelming majority of GBIF's declared bytes (127,733,417 of 130,577,434
#' in one real case) and still be unusable: every re-run prints "Zip cached.
#' Starting import now" and then dies in `utils::unzip()`.
#'
#' @param zip_path Character. Path to check.
#' @param expected_size Optional numeric. GBIF's own declared byte size for
#'   this download, when it could be retrieved; `NULL` skips the size test and
#'   relies on the structural one alone (which needs no network).
#' @return List with `ok` (logical) and `reason` (character, `NA` when ok).
#' @noRd
.gbif_zip_intact <- function(zip_path, expected_size = NULL) {
  .bad <- function(r) list(ok = FALSE, reason = r)
  if (is.null(zip_path) || !file.exists(zip_path)) {
    return(.bad("file does not exist"))
  }
  sz <- file.info(zip_path)$size
  if (!isTRUE(is.finite(sz)) || sz <= 0) {
    return(.bad("file is empty"))
  }
  if (!is.null(expected_size) && isTRUE(is.finite(expected_size)) &&
    expected_size > 0 && !isTRUE(sz == expected_size)) {
    return(.bad(sprintf(
      "size mismatch: %s bytes on disk, GBIF declares %s (short by %s)",
      format(sz, big.mark = ","), format(expected_size, big.mark = ","),
      format(expected_size - sz, big.mark = ",")
    )))
  }
  # Structural test: reading the central directory is exactly what the import
  # step needs to succeed, and it needs no network.
  lst <- tryCatch(utils::unzip(zip_path, list = TRUE),
    error = function(e) e, warning = function(w) w
  )
  if (inherits(lst, c("error", "condition")) || !is.data.frame(lst) || nrow(lst) < 1L) {
    return(.bad("central directory unreadable -- the file is truncated or corrupt"))
  }
  list(ok = TRUE, reason = NA_character_)
}

#' GBIF's own declared byte size for a download key, or NULL
#' @noRd
.gbif_declared_size <- function(dl_key) {
  m <- tryCatch(rgbif::occ_download_meta(dl_key), error = function(e) NULL)
  sz <- suppressWarnings(as.numeric(m$size))
  if (length(sz) == 1L && isTRUE(is.finite(sz)) && sz > 0) sz else NULL
}

#' @param zip_path Character. Path to the downloaded GBIF zip file.
#' @return A data frame of occurrence records.
#' @noRd
.read_gbif_zip <- function(zip_path, select_cols = NULL) {
  tmp <- tempfile(pattern = "gbif_unzip_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  # Defense-in-depth against zip-slip: zip_path comes from GBIF's own
  # occ_download()/occ_download_get() (a trusted first party), but nothing
  # downstream re-validates that trust (cache tampering, a MITM'd download,
  # etc.), so entry paths are checked before extraction rather than assumed
  # safe.
  entry_names <- utils::unzip(zip_path, list = TRUE)$Name
  unsafe <- entry_names[
    startsWith(entry_names, "/") | grepl("(^|/)\\.\\.(/|$)", entry_names)
  ]
  if (length(unsafe) > 0L) {
    stop(
      "download_gbif_occurrences: refusing to extract '", zip_path,
      "' -- contains unsafe entry path(s) outside the target directory: ",
      paste(unsafe, collapse = ", ")
    )
  }

  # utils::unzip() signals a FAILED extraction (e.g. a CRC mismatch from
  # corruption inside the compressed payload) as a mere WARNING -- "error -3 in
  # extracting from zip file" -- and carries on, which can leave a partially
  # written CSV that then reads as a silently SHORT occurrence table. Since
  # .gbif_zip_intact() deliberately checks only the central directory (cheap, no
  # decompression), this extraction is the step that validates the payload, so
  # its warning is promoted to an error rather than left to a caller who may
  # not be watching.
  # Choose the data member from the archive's listing, then extract ONLY it: a
  # DWCA also holds verbatim.txt (as large as the data), multimedia and dataset
  # metadata, none of which is read.
  # SIMPLE_CSV: <key>.csv (+ citations/rights); DWCA: occurrence.txt (the
  # interpreted table), verbatim.txt, meta.xml, eml.xml, dataset/*.xml.
  base_names <- basename(entry_names)
  member <- entry_names[grepl("occurrence\\.(csv|txt)$", base_names, ignore.case = TRUE)]
  if (length(member) == 0L) {
    # Fallback: any .csv or .txt that is not a metadata or verbatim file
    member <- entry_names[grepl("\\.(csv|txt)$", base_names) &
      !grepl("citation|rights|dataset|meta|readme|verbatim|multimedia",
        base_names,
        ignore.case = TRUE
      )]
  }
  if (length(member) == 0L) {
    stop("download_gbif_occurrences: no data file found in zip at ", zip_path)
  }
  if (length(member) > 1L) {
    warning(sprintf(
      paste0(
        "download_gbif_occurrences: %d candidate data file(s) found in zip ",
        "at %s -- using the first (%s) and silently ignoring the rest: %s. ",
        "This is unexpected for a standard GBIF download; inspect the ",
        "zip contents if this is not the file you expect."
      ),
      length(member), zip_path, basename(member[1L]),
      paste(basename(member[-1L]), collapse = ", ")
    ), call. = FALSE)
  }
  member <- member[1L]

  withCallingHandlers(
    utils::unzip(zip_path, files = member, exdir = tmp),
    warning = function(w) {
      stop(
        sprintf(paste0(
          "download_gbif_occurrences: extracting '%s' failed (%s). The archive is ",
          "corrupt, not merely truncated. Delete it and re-run -- the download will ",
          "be re-fetched and verified."
        ), zip_path, conditionMessage(w)),
        call. = FALSE
      )
    }
  )
  data_file <- file.path(tmp, member)
  if (!file.exists(data_file)) {
    stop("download_gbif_occurrences: extracting '", member, "' from ", zip_path, " wrote no file.")
  }

  if (requireNamespace("data.table", quietly = TRUE)) {
    # Intersect select_cols with available columns to avoid fread errors on
    # unrecognised names.  Read header-only first (cheap: 0 data rows).
    use_cols <- if (!is.null(select_cols)) {
      available <- names(data.table::fread(data_file,
        nrows = 0L,
        showProgress = FALSE
      ))
      intersect(select_cols, available)
    } else {
      NULL
    }
    as.data.frame(data.table::fread(
      data_file,
      sep = "\t", quote = "", fill = TRUE,
      encoding = "UTF-8", showProgress = FALSE,
      select = if (length(use_cols) > 0L) use_cols else NULL
    ))
  } else {
    message("  data.table not available; using readr (install data.table for faster imports).")
    as.data.frame(readr::read_tsv(
      data_file,
      show_col_types = FALSE, progress = FALSE
    ))
  }
}


# ------------------------------------------------------------------------------
# Download-request submission with retry
# ------------------------------------------------------------------------------

#' Redact GBIF credentials from text that is shown or stored (1.0 security hardening, fix 4)
#'
#' Replaces every occurrence of the values of GBIF_PWD, GBIF_USER and GBIF_EMAIL (as set in the environment) and of
#' `extra` (credentials passed as arguments) with ***REDACTED***, the TaxaTools::call_api() pattern. Each value is also
#' matched URL-encoded and with its whitespace collapsed (the form these messages are printed in). An empty or NA value is
#' never used as a pattern (it would match everywhere). Longest values first, so a user name inside an email address does
#' not leave the rest of the address behind.
#' @noRd
.redact_gbif_secrets <- function(msg, extra = character(0)) {
  vals <- c(unname(Sys.getenv(c("GBIF_PWD", "GBIF_USER", "GBIF_EMAIL"), unset = "")), as.character(unlist(extra)))
  vals <- vals[!is.na(vals) & nzchar(vals)]
  if (!length(vals) || !length(msg)) return(msg)
  vals <- c(vals, gsub("\\s+", " ", vals), vapply(vals, utils::URLencode, "", reserved = TRUE, USE.NAMES = FALSE))
  vals <- unique(vals[nzchar(vals)])
  for (v in vals[order(-nchar(vals))]) msg <- gsub(v, "***REDACTED***", msg, fixed = TRUE)
  msg
}

#' The same condition with its message redacted (.redact_gbif_secrets): a plain error, so no parent or body field of an
#' rlang/cli condition can carry the original text on
#' @noRd
.redact_gbif_condition <- function(e, extra = character(0)) {
  msg <- .redact_gbif_secrets(conditionMessage(e), extra)
  structure(class = c("taxaid_gbif_error", "error", "condition"), list(message = msg, call = NULL))
}

#' Is this error message a transient GBIF/network failure worth retrying?
#' @noRd
.gbif_transient_error <- function(msg) {
  transient_pattern <- paste0(
    "\\b50[0-9]\\b|Backend fetch|Service Unavailable|Gateway|Timeout|",
    "timed out|Could not resolve host|Connection reset|Empty reply|",
    "Failed to connect"
  )
  grepl(transient_pattern, msg, ignore.case = TRUE)
}

#' Submit a GBIF download request, retrying transient failures with backoff
#'
#' Returns the `occ_download` result on success, or an object of class
#' `gbif_submit_failure` (fields `error`, `attempts`) once `max_attempts` are
#' exhausted or a NON-transient error is met (that one is not retried: bad
#' credentials or a malformed predicate will not fix themselves).
#' @noRd
.gbif_submit_with_retry <- function(preds, args, max_attempts = 4L, waits = c(15, 30, 60)) {
  last <- NULL
  attempts <- 0L
  for (i in seq_len(max_attempts)) {
    attempts <- i
    res <- tryCatch(do.call(rgbif::occ_download, c(preds, args)),
                    error = function(e) .redact_gbif_condition(e, args[c("user", "pwd", "email")]))
    if (!inherits(res, "error")) {
      return(res)
    }
    last <- res
    msg <- gsub("\\s+", " ", conditionMessage(res))
    if (!.gbif_transient_error(msg)) {
      stop(sprintf(
        paste0(
          "download_gbif_occurrences: GBIF rejected the download request ",
          "and the error does not look transient, so it was not retried: %s"
        ),
        msg
      ), call. = FALSE)
    }
    if (i < max_attempts) {
      w <- waits[min(i, length(waits))]
      message(sprintf(
        "  GBIF refused the download request (attempt %d of %d): %s\n  Retrying in %s s...",
        i, max_attempts, substr(msg, 1L, 120L), format(w)
      ))
      Sys.sleep(w)
    }
  }
  structure(list(error = last, attempts = attempts), class = "gbif_submit_failure")
}


#' Poll a prepared GBIF download's status, retrying transient failures
#'
#' `rgbif::occ_download_wait()` polls api.gbif.org every `status_ping` seconds
#' and throws on a connection timeout (for example, curl "Timeout was reached
#' `[api.gbif.org]`" mid-poll). The key is already prepared server-side,
#' so the poll can simply be restarted.
#'
#' A NON-transient failure (e.g. the key itself is dead server-side --
#' killed, cancelled, failed, or purged) is returned as a classed
#' `gbif_poll_dead` failure (which also inherits `gbif_submit_failure`, so any
#' caller checking only for that class still sees a failure) so ONE caller --
#' the pending-key re-fetch path -- can react by clearing the dead record and
#' submitting a fresh request in the same call, while every other caller can
#' still choose to re-raise it immediately. A transient failure that exhausts
#' every retry returns a plain `gbif_submit_failure` object.
#' @noRd
.gbif_wait_with_retry <- function(dl_key, status_ping = 15L, max_attempts = 4L, waits = c(15, 30, 60)) {
  last <- NULL
  attempts <- 0L
  for (i in seq_len(max_attempts)) {
    attempts <- i
    res <- tryCatch(
      {
        rgbif::occ_download_wait(dl_key, status_ping = status_ping)
        TRUE
      },
      error = function(e) .redact_gbif_condition(e)
    )
    if (!inherits(res, "error")) {
      return(TRUE)
    }
    last <- res
    msg <- gsub("\\s+", " ", conditionMessage(res))
    if (!.gbif_transient_error(msg)) {
      return(structure(
        list(error = last, attempts = attempts, dl_key = dl_key),
        class = c("gbif_poll_dead", "gbif_submit_failure")
      ))
    }
    if (i < max_attempts) {
      w <- waits[min(i, length(waits))]
      message(sprintf(
        "  Status poll for key %s failed (attempt %d of %d): %s\n  Retrying in %s s...",
        dl_key, i, max_attempts, substr(msg, 1L, 120L), format(w)
      ))
      Sys.sleep(w)
    }
  }
  structure(list(error = last, attempts = attempts), class = "gbif_submit_failure")
}

#' Record a prepared-but-unfetched download key so a re-run reuses it
#'
#' Written only on the error paths after GBIF has issued a key (poll or fetch
#' failed, no cache to fall back on). The next call sees `pending = TRUE` and
#' re-fetches this key instead of submitting a new request. A successful
#' download overwrites this record with the normal one.
#' @noRd
.gbif_record_pending_key <- function(meta_path, dl_key, dest_dir_for,
                                     geometry = NULL, key_provenance = NULL) {
  if (is.null(meta_path) || is.null(dl_key)) {
    return(invisible(NULL))
  }
  dir.create(dirname(meta_path), recursive = TRUE, showWarnings = FALSE)
  dest <- if (!is.null(dest_dir_for)) dest_dir_for else tempdir()
  tryCatch(
    saveRDS(
      list(dl_key = dl_key, zip_path = file.path(dest, paste0(dl_key, ".zip")),
           timestamp = Sys.time(), pending = TRUE, geometry = geometry,
           key_provenance = key_provenance),
      meta_path
    ),
    error = function(e) invisible(NULL)
  )
  invisible(NULL)
}

#' Clear a pending-download record whose key died non-transiently server-side
#'
#' Called only from the pending-key poll when `.gbif_wait_with_retry()`
#' returns a `gbif_poll_dead` result -- the key GBIF issued earlier has since
#' been killed, cancelled, failed, or purged, and polling it again would fail
#' identically forever, so the record must not be honoured by a later run
#' either. `pending = TRUE` is only ever written by `.gbif_record_pending_key()`
#' when there was NO usable zip to fall back on, so the common case here is a
#' `zip_path` that was never actually populated -- the whole metadata file is
#' removed, so a later call sees "no cache at all" and submits fresh rather
#' than repeating the exact re-fetch-this-dead-key attempt forever. In the
#' otherwise-unreachable case that the zip DOES exist on disk, the record is
#' rewritten with `pending` cleared instead of deleted, so it is served as an
#' ordinary completed cache hit from the real local file on the next call --
#' never by trying to reuse the dead key itself as if it were still live.
#' @noRd
.gbif_clear_pending_key <- function(meta_path, meta) {
  if (is.null(meta_path) || is.null(meta)) {
    return(invisible(NULL))
  }
  tryCatch(
    {
      if (!is.null(meta$zip_path) && file.exists(meta$zip_path)) {
        meta$pending <- FALSE
        saveRDS(meta, meta_path)
      } else if (file.exists(meta_path)) {
        file.remove(meta_path)
      }
    },
    error = function(e) invisible(NULL)
  )
  invisible(NULL)
}

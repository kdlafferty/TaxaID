# ==============================================================================
# fetch_gbif_occurrences.R
# TaxaFetch -- Download GBIF occurrence records for a set of taxon keys
# ==============================================================================

#' Default \code{year_range} for GBIF fetch functions: 2000 through the
#' current year, computed at call time. A hardcoded literal year such as
#' \code{"2000,2024"} would silently go stale, and if hand-copied across
#' every function in this package that needs it, would silently exclude
#' newer GBIF occurrence data from every default-argument caller with no
#' warning -- a data-completeness gap. Shared here so the value and its
#' rationale live in one place rather than several hand-copied literals.
#' @noRd
.gbif_default_year_range <- function() {
  sprintf("2000,%d", as.integer(format(Sys.Date(), "%Y")))
}


#' Fetch GBIF Occurrence Records for a Set of Taxon Keys
#'
#' Downloads occurrence records from GBIF for a vector of taxon usage keys,
#' processing them in chunks to stay within API rate limits. Returns a single
#' combined tibble of all records that pass hierarchy validation.
#'
#' @param keys Character vector (or numeric, for Backbone keys). GBIF taxon usage keys as character (a number is accepted for a GBIF Backbone key and returned as character),
#'   read against \code{TaxaTools::taxaid_gbif_taxonomy()}, which every request names. Typically the
#'   output of \code{\link{get_keys_from_context}} or
#'   \code{rgbif::name_backbone()}. Duplicates are removed before processing.
#' @param geometry Character or \code{NULL}. A WKT polygon string defining
#'   the geographic search area. Use \code{\link{make_bbox_wkt}} to generate
#'   from a centre lat/lon and radius. \code{NULL} issues an unrestricted
#'   global search instead -- useful for pulling a species' full range as a
#'   reference cloud (e.g. \code{\link{check_geographic_outliers}}), not for
#'   routine regional fetches.
#' @param year_range Character or \code{NULL}. Year range for the GBIF
#'   query, formatted as \code{"YYYY,YYYY"}, e.g. \code{"2000,2024"}.
#'   Passed directly to \code{rgbif::occ_data(year = ...)}. \code{NULL}
#'   issues no year filter at all (matches \code{geometry = NULL}'s
#'   unrestricted-search convention). Default: \code{"2000"} through the
#'   current year, computed fresh at call time -- not a fixed year that
#'   would silently go stale.
#' @param limit Integer. Maximum records to return per taxon key. GBIF caps
#'   this at 100,000; default 10,000 is usually sufficient for regional
#'   queries.
#' @param chunk_size Integer. Number of keys per API batch. Default 20.
#'   Reduce if you experience HTTP 429 rate-limit errors; increase cautiously.
#' @param pause_seconds Numeric. Seconds to pause between chunks. Default 2.
#'   Increase to be polite to the API under heavy load.
#' @param pause_between_keys Numeric. Seconds to pause between individual key
#'   requests within a chunk. Default 0.5. Increase if 429 errors persist.
#' @param max_retries Integer. Maximum number of retry attempts per key on
#'   transient errors (429 or 503), using exponential backoff. Default 4.
#' @param cache_dir Character or \code{NULL}. Directory for checkpoint files.
#'   Defaults to a persistent user-level cache directory
#'   (\code{tools::R_user_dir("TaxaFetch", "cache")}). If a fetch is
#'   interrupted by a transient error, progress is saved as a checkpoint and
#'   re-running with the same arguments resumes from where it stopped. Set to
#'   \code{NULL} to disable checkpointing.
#' @param beep Logical. If \code{TRUE} and the \code{beepr} package is
#'   available, plays a sound on completion. Falls back to a system bell
#'   character if \code{beepr} is absent. Default \code{FALSE}.
#' @param exclude_absent Logical. When \code{TRUE} (default), every request
#'   sends \code{occurrenceStatus = "PRESENT"}, so GBIF returns no absence
#'   records; GBIF's server matches \code{PRESENT} against both its older
#'   \code{PRESENT} and newer \code{DETECTED} labels, and excludes
#'   \code{ABSENT} and \code{NOT_DETECTED}. When \code{FALSE}, the request
#'   passes \code{occurrenceStatus = NULL} (no status filter), so absences are
#'   returned; \code{\link{filter_gbif_quality}} can still drop them. Same
#'   meaning as in \code{\link{download_gbif_occurrences}}.
#' @param keep_person_fields Logical, default \code{FALSE}. By default the
#'   returned table leaves out columns that name people (\code{recordedBy},
#'   \code{identifiedBy}, \code{rightsHolder} and the like) and free-text
#'   remarks columns (\code{occurrenceRemarks}, \code{eventRemarks}, ...),
#'   keeping in \code{remarks_edna} whether a remark named eDNA; \code{TRUE}
#'   returns them. Same rule as in \code{\link{download_gbif_occurrences}}.
#'   A checkpoint written to \code{cache_dir} during the fetch holds every
#'   column; it is removed when the fetch completes.
#'
#' @return A tibble of occurrence records with GBIF's standard columns.
#'   Only records where the query key appears somewhere in the returned
#'   record's taxonomic hierarchy are retained (see Details). Returns an
#'   empty tibble with a warning if no records pass. Records of every
#'   \code{basisOfRecord} are returned, \code{MACHINE_OBSERVATION} included;
#'   the occurrence pool's basis rule is applied by
#'   \code{\link{filter_gbif_quality}}, whose default removes machine
#'   observations (not independent evidence) and reports how many.
#'
#' @details
#' \strong{Hierarchy validation:} GBIF sometimes returns records for synonyms
#' or higher-rank ancestors of the queried key. Each returned record is
#' checked to confirm that the query key appears somewhere in its taxonomic
#' hierarchy columns (\code{taxonKey}, \code{speciesKey}, \code{genusKey},
#' \code{familyKey}, \code{orderKey}, \code{classKey}, \code{phylumKey},
#' \code{kingdomKey}, \code{acceptedTaxonKey}). Records that fail this check
#' are silently dropped. This prevents off-target taxa from entering the
#' dataset when searching at family or order level.
#'
#' \strong{When to use this function vs \code{download_gbif_occurrences}:}
#' \itemize{
#'   \item Use \code{fetch_gbif_occurrences} for small exploratory queries
#'     (fewer than roughly 50 keys), when you want immediate per-key progress
#'     feedback, or when you do not have a GBIF account.
#'   \item Use \code{\link{download_gbif_occurrences}} for large taxon lists
#'     (roughly 50 or more keys), when completeness matters (no per-key record
#'     cap), or when this function hits HTTP 429 rate-limit errors. The async
#'     download API processes requests server-side with no per-key rate limits.
#'     A free GBIF account is required.
#' }
#'
#' \strong{Rate limiting and transient errors:} HTTP 429 (rate limit) errors
#' trigger exponential backoff with waits of 30, 60, 120, and 240 seconds per
#' key. HTTP 503 (Service Unavailable) errors are retried with shorter waits
#' (5, 10, 20, 40 seconds). If any key exhausts all retries, the function
#' stops immediately to avoid returning an incomplete, session-inconsistent
#' result. Progress is saved so re-running resumes from the last successful
#' key. To test your connection interactively, run
#' \code{rgbif::occ_data(taxonKey = 1, limit = 1)}.
#' If you see HTTP 429 errors frequently, increase \code{pause_seconds} or
#' reduce \code{chunk_size}, or switch to \code{\link{download_gbif_occurrences}}.
#'
#' \strong{Checkpoint / resume:} Progress is saved after each completed chunk
#' to \code{cache_dir}. The checkpoint file name encodes the call signature
#' (number of keys, key sum, geometry length, year range, limit), so changing
#' any parameter automatically starts a fresh fetch rather than loading a
#' stale checkpoint. To force a fresh fetch with the same parameters, delete
#' the checkpoint file (path is printed when a fetch is interrupted) or set
#' \code{cache_dir = NULL}.
#'
#' \strong{rgbif dependency:} This function requires the \code{rgbif} package,
#' listed under \code{Suggests} rather than \code{Imports} because downstream
#' modeling functions do not require it. Install with
#' \code{install.packages("rgbif")}.
#'
#' @seealso \code{\link{download_gbif_occurrences}} (async alternative for
#'   large queries, no rate limits, requires GBIF account),
#'   \code{\link{make_bbox_wkt}}, \code{\link{get_keys_from_context}},
#'   \code{\link{filter_gbif_quality}}, \code{\link{stack_occurrences}}
#'
#' @importFrom dplyr bind_rows tibble
#' @export
#'
#' @examples
#' \dontrun{
#' # Resolve keys first
#' taxa_df <- data.frame(
#'   family = "Gadidae",
#'   species = "Gadus morhua",
#'   stringsAsFactors = FALSE
#' )
#' keys_df <- get_keys_from_context(taxa_df)
#' valid_keys <- keys_df$usageKey[!is.na(keys_df$usageKey)]
#'
#' # Build a bounding box and fetch (checkpoint saved automatically)
#' bbox <- make_bbox_wkt(lat = 56.0, lon = 4.0, radius_deg = 2.0)
#' occ <- fetch_gbif_occurrences(
#'   keys       = valid_keys,
#'   geometry   = bbox,
#'   year_range = "2010,2024",
#'   limit      = 10000L
#' )
#'
#' # Quality-filter and continue pipeline
#' occ_clean <- filter_gbif_quality(occ)
#' }
fetch_gbif_occurrences <- function(keys,
                                   geometry,
                                   year_range = .gbif_default_year_range(),
                                   limit = 10000L,
                                   chunk_size = 20L,
                                   pause_seconds = 2,
                                   pause_between_keys = 0.5,
                                   max_retries = 4L,
                                   cache_dir = tools::R_user_dir("TaxaFetch", "cache"),
                                   beep = FALSE,
                                   exclude_absent = TRUE,
                                   keep_person_fields = FALSE) {
  .check_keep_person_fields(keep_person_fields, "fetch_gbif_occurrences")
  # --- Dependency check -------------------------------------------------------
  if (!requireNamespace("rgbif", quietly = TRUE)) {
    stop(
      "fetch_gbif_occurrences: package 'rgbif' is required for GBIF downloads.\n",
      "Install it with: install.packages('rgbif')"
    )
  }

  # --- Input checks -----------------------------------------------------------
  taxonomy <- TaxaTools::taxaid_gbif_taxonomy()
  keys <- unique(.gbif_taxon_key(keys, "fetch_gbif_occurrences", taxonomy))
  keys <- keys[!is.na(keys)]

  if (length(keys) == 0L) {
    stop("fetch_gbif_occurrences: 'keys' is empty after removing NAs.")
  }
  if (!is.null(geometry) &&
    (!is.character(geometry) || length(geometry) != 1L)) {
    stop(
      "fetch_gbif_occurrences: 'geometry' must be a single WKT string, ",
      "or NULL for an unrestricted global search."
    )
  }

  orig_keys <- keys # full set; preserved for checkpoint signature

  # --- Checkpoint: load if available ------------------------------------------
  prior_records <- NULL
  checkpoint_path <- .gbif_checkpoint_path(cache_dir, keys, geometry, year_range, limit, exclude_absent)

  ckpt <- if (!is.null(checkpoint_path) && file.exists(checkpoint_path)) readRDS(checkpoint_path)
  # provenance (S6b 4a): the checkpoint path does not name the taxonomy, so a checkpoint written under another
  # taxonomy or COL release (or before records existed, read as Backbone) is ignored and the fetch starts fresh
  if (!is.null(ckpt) && !TaxaTools::taxaid_check_key_provenance(ckpt$provenance, "fetch_gbif_occurrences checkpoint", "cache", taxonomy)) {
    message("  fetch_gbif_occurrences: ignoring a checkpoint written under another taxonomy or Catalogue of Life release; starting fresh.")
    ckpt <- NULL
  }
  if (!is.null(ckpt)) {
    n_done <- length(orig_keys) - length(ckpt$remaining_keys)
    message(sprintf(
      paste0(
        "  fetch_gbif_occurrences: resuming from checkpoint -- %d/%d keys ",
        "already fetched (%d records); %d keys remaining."
      ),
      n_done, length(orig_keys),
      if (is.null(ckpt$partial_records)) 0L else nrow(ckpt$partial_records),
      length(ckpt$remaining_keys)
    ))
    keys <- ckpt$remaining_keys
    prior_records <- ckpt$partial_records
  }

  total <- length(keys)
  chunks <- split(keys, ceiling(seq_along(keys) / chunk_size))
  n_chunks <- length(chunks)

  message(sprintf(
    "fetch_gbif_occurrences: fetching %d key(s) in %d chunk(s) of up to %d...",
    total, n_chunks, chunk_size
  ))

  # --- Fetch chunks -----------------------------------------------------------
  results <- vector("list", n_chunks)
  global_pos <- 0L

  for (i in seq_along(chunks)) {
    chunk_keys <- chunks[[i]]
    chunk_result <- .fetch_chunk(
      keys_chunk         = chunk_keys,
      geometry           = geometry,
      year_range         = year_range,
      limit              = limit,
      global_pos         = global_pos,
      total              = total,
      pause_between_keys = pause_between_keys,
      max_retries        = max_retries,
      taxonomy           = taxonomy,
      exclude_absent     = exclude_absent
    )
    if (chunk_result$aborted) {
      # A chunk that aborted partway through has an unknown number of its
      # own keys actually completed -- global_pos (from BEFORE this chunk)
      # is used as-is rather than advanced by the chunk's full size, so the
      # whole chunk (including any keys that succeeded before the failure)
      # is re-attempted on resume. This avoids two real failure modes a
      # naive "always advance by chunk size" count would have: (1) an
      # incorrect "no checkpoint exists" message even when one legitimately
      # does (this chunk's global_pos coincidentally lands on length(keys));
      # (2) genuine silent data loss if the very FIRST chunk of a run
      # aborts partway through, before any prior chunk had a chance to
      # checkpoint. This chunk's own partial records (if any) are discarded
      # in favor of a clean re-fetch on resume, rather than risk duplicate
      # rows for keys that both partially succeeded here and get re-fetched.
      if (!is.null(checkpoint_path)) {
        remaining <- keys[(global_pos + 1L):length(keys)]
        saveRDS(list(
          partial_records = dplyr::bind_rows(c(
            list(prior_records),
            results[seq_len(i - 1L)]
          )),
          remaining_keys = remaining,
          keys_total = orig_keys,
          timestamp = Sys.time(),
          provenance = TaxaTools::taxaid_key_provenance(taxonomy)
        ), checkpoint_path)
        stop(sprintf(
          paste0(
            "fetch_gbif_occurrences: fetch aborted after %d/%d keys.\n",
            "  Progress saved -- re-run with the same arguments to resume.\n",
            "  To start fresh instead, delete: %s"
          ),
          global_pos, length(orig_keys), checkpoint_path
        ), call. = FALSE)
      } else {
        stop(
          "fetch_gbif_occurrences: fetch aborted early.\n",
          "  Enable cache_dir for resumable fetches.",
          call. = FALSE
        )
      }
    }

    if (!is.null(chunk_result$records) && nrow(chunk_result$records) > 0L) {
      results[[i]] <- chunk_result$records
    }
    global_pos <- global_pos + length(chunk_keys)

    # Save checkpoint after each completed chunk (so future abort can resume
    # from here). Signature is baked into the filename -- changed parameters
    # produce a different path and start fresh automatically.
    if (!is.null(checkpoint_path) && global_pos < length(keys)) {
      remaining <- keys[(global_pos + 1L):length(keys)]
      saveRDS(list(
        partial_records = dplyr::bind_rows(c(
          list(prior_records),
          results[seq_len(i)]
        )),
        remaining_keys = remaining,
        keys_total = orig_keys,
        timestamp = Sys.time(),
        provenance = TaxaTools::taxaid_key_provenance(taxonomy)
      ), checkpoint_path)
    }

    if (i < n_chunks) Sys.sleep(pause_seconds)
  }

  # --- Combine all records (prior + this run) ---------------------------------
  out <- dplyr::bind_rows(c(list(prior_records), results))

  # Clean up checkpoint on successful completion
  if (!is.null(checkpoint_path) && file.exists(checkpoint_path)) {
    file.remove(checkpoint_path)
  }

  if (nrow(out) == 0L) {
    warning(
      "fetch_gbif_occurrences: no records returned for any key. ",
      "Check that keys are valid and the geometry intersects known records.",
      call. = FALSE
    )
    return(dplyr::tibble())
  }

  # --- Person-name and free-text columns (sec-fixes-2 item 5) ----------------
  out <- .drop_person_fields(out, keep = keep_person_fields, what = "fetch_gbif_occurrences")

  # --- Add bibliographic citation ---------------------------------------------
  if (!"bibliographicCitation" %in% names(out)) {
    out$bibliographicCitation <- "GBIF.org. GBIF Occurrence Download via rgbif"
  }

  message(sprintf(
    "fetch_gbif_occurrences: %d records retrieved across %d key(s).",
    nrow(out), length(orig_keys)
  ))

  # --- Attach report_params for report_fetch() --------------------------------
  rp <- list(
    source    = "GBIF",
    n_keys    = length(orig_keys),
    n_records = nrow(out)
  )
  if (!is.null(geometry) && nzchar(geometry)) rp$geometry <- geometry
  if (!is.null(year_range) && nzchar(year_range)) rp$year_range <- year_range
  attr(out, "report_params") <- rp

  # --- Optional completion beep -----------------------------------------------
  if (beep) {
    if (requireNamespace("beepr", quietly = TRUE)) {
      beepr::beep(sound = 2)
    } else {
      cat("\007")
    }
  }

  out
}


# ==============================================================================
# Internal helpers
# ==============================================================================

#' Build the checkpoint file path for a given call signature
#'
#' The filename encodes key count, a content hash of the sorted key set,
#' geometry length, year range, and limit. Changing any parameter produces a
#' different filename, so mismatched checkpoints from previous runs are
#' automatically ignored.
#'
#' @param cache_dir Character or NULL.
#' @param keys Character vector of keys (already deduped and NA-free).
#' @param geometry WKT string.
#' @param year_range Character year range.
#' @param limit Integer per-key record limit.
#' @return A file path string, or \code{NULL} if \code{cache_dir} is NULL.
#' @noRd

.gbif_checkpoint_path <- function(cache_dir, keys, geometry, year_range, limit, exclude_absent = TRUE) {
  if (is.null(cache_dir)) {
    return(NULL)
  }
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  geometry_len <- if (is.null(geometry)) 0L else nchar(geometry)
  # year_range can legitimately be NULL (no year filter, matching
  # geometry = NULL's convention) -- gsub() on NULL returns character(0),
  # which would make this whole sprintf() call return character(0) instead
  # of a signature string, silently propagating into a length-zero
  # checkpoint_path and crashing the caller's `if (!is.null(checkpoint_path)
  # && file.exists(checkpoint_path))` check with "argument is of length
  # zero" (2026-08 human review; confirmed reachable from a real caller --
  # TaxaExpect::build_priors()'s own year_range = NULL default forwards
  # straight through to here).
  year_tag <- if (is.null(year_range)) "all" else gsub("[^0-9]", "", year_range)
  # The key-SET component used to be `as.integer(sum(as.numeric(keys)) %%
  # 1e9)` -- a count-plus-checksum, not a hash, and the same collision-prone
  # shape already removed from check_geographic_outliers() and
  # .gbif_dl_meta_path() for the same reason: two disjoint taxon-key sets can
  # sum to the same value mod 1e9, producing the SAME checkpoint filename for
  # DIFFERENT taxa, so the second call could silently resume from the first
  # call's checkpoint. Replaced with `rlang::hash()` of the sorted key set,
  # matching .gbif_dl_meta_path()'s treatment. This changes every existing
  # checkpoint filename, so any on-disk checkpoint from before this change is
  # a miss after it; the checkpoint cache is disposable by design.
  sig <- sprintf(
    "%dk_s%s_g%d_%s_l%d_a%s",
    length(keys),
    .cache_hash(sort(.gbif_key_text(keys))), # type-independent key set
    geometry_len,
    year_tag,
    as.integer(limit),
    # absences in or out (S6b 4c): a resume with the other setting would mix filtered and unfiltered chunks
    if (isTRUE(exclude_absent)) "P" else "A"
  )
  file.path(cache_dir, paste0("gbif_fetch_", sig, ".rds"))
}


#' Fetch one chunk of taxon keys from GBIF
#'
#' Loops over keys in a single chunk, calls \code{rgbif::occ_data} for each,
#' validates that the query key appears in the returned record's taxonomic
#' hierarchy, and returns the combined results for the chunk.
#'
#' @param keys_chunk Character vector of keys for this chunk.
#' @param geometry WKT string, or NULL for an unrestricted global search.
#' @param year_range Character year range e.g. \code{"2000,2024"}.
#' @param limit Integer per-key record limit.
#' @param global_pos Integer. Offset into the full key list for progress
#'   reporting.
#' @param total Integer. Total number of keys across all chunks.
#' @param taxonomy GBIF checklist key the keys are read against (passed to occ_search as checklistKey).
#' @param exclude_absent Logical. TRUE sends occurrenceStatus = "PRESENT" (GBIF matches PRESENT and
#'   DETECTED); FALSE sends occurrenceStatus = NULL (no status filter).
#' @return A named list: \code{$records} (data frame or NULL) and
#'   \code{$aborted} (logical). When \code{aborted} is TRUE, the outer
#'   function saves a checkpoint and stops.
#' @noRd

.fetch_chunk <- function(keys_chunk, geometry, year_range, limit,
                         global_pos, total,
                         pause_between_keys = 0.5,
                         max_retries = 4L,
                         taxonomy = TaxaTools::taxaid_gbif_taxonomy(),
                         exclude_absent = TRUE) {
  hierarchy_cols <- c(
    "taxonKey", "speciesKey", "genusKey", "familyKey",
    "orderKey", "classKey", "phylumKey", "kingdomKey",
    "acceptedTaxonKey"
  )

  # 429 = rate limit: longer waits (30, 60, 120, 240 sec)
  .is_rate_limit <- function(e) {
    grepl("429|Too many requests|rate.limit", conditionMessage(e),
      ignore.case = TRUE
    )
  }

  # 503 = server temporarily unavailable: shorter waits (5, 10, 20, 40 sec)
  .is_service_unavailable <- function(e) {
    grepl("503|Service Unavailable", conditionMessage(e),
      ignore.case = TRUE
    )
  }

  .fetch_one_key <- function(key) {
    # S6b search-path fix: under a non-Backbone session the search JSON's top-level keys and names are the BACKBONE's (the
    # session checklist's are only in classifications[<checklist>], which rgbif drops), so the JSON is read here instead and
    # keys + names come from the session checklist. The Backbone path below (rgbif) is unchanged.
    if (!identical(taxonomy, .gbif_backbone_checklist())) {
      return(.gbif_search_checklist(key, geometry = geometry, year_range = year_range, limit = limit,
                                    exclude_absent = exclude_absent, taxonomy = taxonomy))
    }
    # occ_search, not occ_data: occ_data has no checklistKey in rgbif 3.8.5 or 3.9.0 (read 12-16), and
    # GBIF reads a key against the Backbone unless told otherwise, so a Catalogue of Life key would
    # silently match nothing. occ_search returns the same records and the same $data columns except
    # datasetCategory/dnaSequenceID (read by no TaxaID code); its raw-DNA nucleotideSequence.* columns
    # are dropped here so the fetch path never carries sequences into caches or outputs.
    res <- rgbif::occ_search(
      taxonKey      = key,
      geometry      = geometry,
      year          = year_range,
      limit         = limit,
      hasCoordinate = TRUE,
      checklistKey  = taxonomy,
      # Absences are excluded at the server (GBIF matches PRESENT against PRESENT and DETECTED).
      # NULL is passed explicitly when off, so no status filter is sent whatever rgbif's default is.
      occurrenceStatus = if (isTRUE(exclude_absent)) "PRESENT" else NULL
    )
    .drop_sequence_columns(res)
  }

  should_abort <- FALSE
  per_key_results <- vector("list", length(keys_chunk))

  for (i in seq_along(keys_chunk)) {
    key <- keys_chunk[[i]]
    pos <- global_pos + i
    if (i > 1L) Sys.sleep(pause_between_keys)
    message(sprintf("  [%d / %d] key %s", pos, total, key))

    resp <- NULL
    attempt <- 0L
    repeat {
      resp <- tryCatch(.fetch_one_key(key), error = function(e) e)
      if (!inherits(resp, "error")) break
      attempt <- attempt + 1L
      if (.is_rate_limit(resp) && attempt <= max_retries) {
        wait <- 30 * 2^(attempt - 1L) # 30, 60, 120, 240 sec
        message(sprintf(
          "  Rate limit (429) for key %s (attempt %d/%d). Waiting %d sec...",
          key, attempt, max_retries, wait
        ))
        Sys.sleep(wait)
      } else if (.is_service_unavailable(resp) && attempt <= max_retries) {
        wait <- 5 * 2^(attempt - 1L) # 5, 10, 20, 40 sec
        message(sprintf(
          "  GBIF service unavailable (503) for key %s (attempt %d/%d). Waiting %d sec...",
          key, attempt, max_retries, wait
        ))
        Sys.sleep(wait)
      } else {
        # All retries exhausted. Never silently skip a key -- that would
        # produce session-inconsistent results. Signal abort to outer loop.
        is_503 <- .is_service_unavailable(resp)
        is_429 <- .is_rate_limit(resp)
        reason <- if (is_503) {
          "HTTP 503 (GBIF service unavailable) persisted after all retries."
        } else if (is_429) {
          paste0(
            "HTTP 429 (rate limit) persisted after all retries.",
            " Re-run later or increase pause_seconds."
          )
        } else {
          sprintf(
            "key %s failed after all retries -- %s",
            key, .redact_gbif_secrets(conditionMessage(resp))
          )
        }
        warning(sprintf(
          "fetch_gbif_occurrences: key %s failed -- %s",
          key, .redact_gbif_secrets(conditionMessage(resp))
        ), call. = FALSE)
        message(
          "\n  fetch_gbif_occurrences: ", reason,
          "\n  To diagnose, run: rgbif::occ_data(taxonKey = 1, limit = 1)",
          "\n  If that fails, check your internet connection or GBIF service status at gbif.org."
        )
        should_abort <- TRUE
        resp <- NULL
        break
      }
    }

    if (should_abort) break
    if (is.null(resp) || inherits(resp, "error")) next

    df <- resp$data
    if (is.null(df) || nrow(df) == 0L) next

    # Hierarchy validation: confirm the query key appears somewhere in the
    # returned record's taxonomic lineage. Drops off-target synonyms.
    present_cols <- intersect(hierarchy_cols, names(df))
    if (length(present_cols) == 0L) {
      per_key_results[[i]] <- df
      next
    }

    # Compared as character: an integer cast would turn a Catalogue of Life key into NA and drop
    # every record (S6b); format() keeps large numeric keys out of scientific notation.
    m <- vapply(df[present_cols], function(v) {
      if (is.numeric(v)) ifelse(is.na(v), NA_character_, format(v, scientific = FALSE, trim = TRUE)) else as.character(v)
    }, character(nrow(df)))
    if (!is.matrix(m)) m <- matrix(m, nrow = nrow(df))
    key_found <- rowSums(m == key, na.rm = TRUE) > 0L
    per_key_results[[i]] <- df[key_found, , drop = FALSE]
  }

  records <- dplyr::bind_rows(per_key_results)
  list(
    records = if (nrow(records) == 0L) NULL else records,
    aborted = should_abort
  )
}


#' Drop raw-DNA columns from an occ_search() result's $data
#'
#' occ_search() returns GBIF's nucleotideSequence.* fields (including the
#' sequence itself) for records that carry them; TaxaID never uses them, and
#' the fetch path must not carry raw sequences into caches or outputs.
#' @param res An occ_search() result (a list with $data), or anything else
#'   (returned unchanged).
#' @return `res`, with `^nucleotideSequence\\.` columns removed from `$data`.
#' @noRd
.drop_sequence_columns <- function(res) {
  if (is.list(res) && is.data.frame(res$data)) {
    drop <- grepl("^nucleotideSequence\\.", names(res$data))
    if (any(drop)) res$data <- res$data[, !drop, drop = FALSE]
  }
  res
}


# ---- S6b: occurrence search under a non-Backbone checklist ---------------------------------------------------------------
.GBIF_OCC_SEARCH <- "https://api.gbif.org/v1/occurrence/search"

#' One GET of GBIF's occurrence search (the single network point of the checklist search path; mocked in tests). A non-200
#' answer is an error whose message carries the HTTP status, so .fetch_chunk's 429/503 retry logic applies unchanged.
#' @noRd
.gbif_search_get <- function(url, timeout = 60) {
  resp <- httr2::request(url) |> httr2::req_timeout(timeout) |> httr2::req_error(is_error = function(r) FALSE) |>
    httr2::req_user_agent("TaxaID (https://github.com/DOI-USGS/TaxaID)") |> httr2::req_perform()
  st <- httr2::resp_status(resp)
  if (identical(st, 429L)) {   # col-pool-families v4: a rate limit is its own class, with Retry-After (seconds) when GBIF sends it
    ra <- suppressWarnings(as.numeric(httr2::resp_header(resp, "Retry-After", default = NA_character_)))
    stop(structure(class = c("taxaid_gbif_http_429", "error", "condition"), list(
      message = sprintf("GBIF occurrence search returned HTTP 429 (rate limited; Retry-After %s) (%s)", if (is.na(ra)) "not given" else ra, substr(url, 1L, 120L)),
      call = NULL, retry_after = if (length(ra) == 1L && is.finite(ra)) ra else NA_real_)))
  }
  if (st != 200L) stop(sprintf("GBIF occurrence search returned HTTP %d (%s)", st, substr(url, 1L, 120L)), call. = FALSE)
  httr2::resp_body_json(resp, simplifyVector = FALSE)   # httr2 is imported; jsonlite is only suggested
}

# top-level search fields that carry the BACKBONE's taxonomy: replaced from the session checklist's classification
.GBIF_SEARCH_BB_FIELDS <- c("taxonKey", "acceptedTaxonKey", "kingdomKey", "phylumKey", "classKey", "orderKey", "familyKey", "genusKey",
                            "subgenusKey", "speciesKey", "kingdom", "phylum", "class", "order", "family", "genus", "subgenus", "species",
                            "scientificName", "acceptedScientificName", "taxonRank", "taxonomicStatus", "genericName", "specificEpithet",
                            "infraspecificEpithet", "scientificNameAuthorship", "iucnRedListCategory")
.GBIF_SEARCH_RANKS <- c(kingdom = "KINGDOM", phylum = "PHYLUM", class = "CLASS", order = "ORDER", family = "FAMILY", genus = "GENUS",
                        species = "SPECIES")

#' One search record as a one-row data frame: its scalar fields (minus the Backbone taxonomy fields, person and raw-DNA fields,
#' and verbatim URI-named fields), issues joined with ";" (full GBIF codes, as in a DWCA download), and the taxonomy (keys AND
#' names) from classifications[[taxonomy]]: usage -> taxonKey/scientificName/taxonRank, acceptedUsage -> acceptedTaxonKey,
#' each Linnaean rank of the classification -> <rank> and <rank>Key. A record without that block keeps NA taxonomy.
#' @noRd
.gbif_search_row <- function(r, taxonomy) {
  drop <- c(.GBIF_SEARCH_BB_FIELDS, "classifications", "issues")
  keep <- names(r)[vapply(r, function(v) !is.null(v) && !is.list(v) && length(v) == 1L, logical(1))]
  keep <- keep[!keep %in% drop & !grepl("[:/]", keep) &
               !grepl("^(recordedBy|identifiedBy|rightsHolder|creator)|nucleotideSequence|dnaSequenceID|[Ee]mail", keep)]
  row <- lapply(r[keep], function(v) v)
  if (!"gbifID" %in% names(row) && !is.null(r$key)) row$gbifID <- as.character(r$key)
  row$issues <- if (length(r$issues)) paste(unlist(r$issues), collapse = ";") else NA_character_
  cls <- r$classifications[[taxonomy]]
  u <- cls$usage; a <- cls$acceptedUsage %||% u
  row$taxonKey <- u$key %||% NA_character_; row$acceptedTaxonKey <- a$key %||% NA_character_
  row$scientificName <- u$name %||% NA_character_; row$acceptedScientificName <- a$name %||% NA_character_
  row$taxonRank <- u$rank %||% NA_character_; row$taxonomicStatus <- cls$taxonomicStatus %||% NA_character_
  row$genericName <- u$genericName %||% NA_character_; row$specificEpithet <- u$specificEpithet %||% NA_character_
  row$infraspecificEpithet <- u$infraspecificEpithet %||% NA_character_; row$scientificNameAuthorship <- u$authorship %||% NA_character_
  ranks <- vapply(cls$classification %||% list(), function(e) as.character(e$rank %||% NA), character(1))
  for (rk in names(.GBIF_SEARCH_RANKS)) {
    i <- match(.GBIF_SEARCH_RANKS[[rk]], ranks)
    row[[rk]] <- if (is.na(i)) NA_character_ else as.character(cls$classification[[i]]$name)
    row[[paste0(rk, "Key")]] <- if (is.na(i)) NA_character_ else as.character(cls$classification[[i]]$key)
  }
  row$gbifID <- as.character(row$gbifID)
  as.data.frame(row, stringsAsFactors = FALSE, check.names = FALSE)
}

#' Occurrence search for ONE key under a non-Backbone checklist, read from GBIF's JSON (pages of page_size by offset until
#' endOfRecords, `limit` reached, or GBIF's 100,000-record offset ceiling, which is reported). Returns list(data, meta) in the
#' shape of rgbif::occ_search's, with the session checklist's keys and names at the top level.
#' @noRd
.gbif_search_checklist <- function(key, geometry, year_range, limit, exclude_absent, taxonomy, page_size = 300L) {
  n_want <- if (is.null(limit) || !is.finite(limit)) Inf else as.numeric(limit)
  q0 <- c(taxonKey = key, checklistKey = taxonomy, hasCoordinate = "true",
          occurrenceStatus = if (isTRUE(exclude_absent)) "PRESENT" else NULL,
          year = if (!is.null(year_range)) year_range else NULL,
          geometry = if (!is.null(geometry)) geometry else NULL)
  rows <- list(); offset <- 0; count <- NA_integer_
  repeat {
    page <- min(page_size, n_want - offset)
    if (page <= 0) break
    if (offset >= 100000) {
      warning(sprintf("fetch_gbif_occurrences: key %s: GBIF's search stops at 100,000 records (offset limit); %s more exist. Use the download backend.",
                      key, format(count - offset, big.mark = ",")), call. = FALSE)
      break
    }
    q <- c(q0, limit = as.character(page), offset = format(offset, scientific = FALSE))
    url <- paste0(.GBIF_OCC_SEARCH, "?", paste(names(q), vapply(q, utils::URLencode, character(1), reserved = TRUE), sep = "=", collapse = "&"))
    js <- .gbif_search_get(url)
    count <- as.integer(js$count %||% NA)
    res <- js$results %||% list()
    if (length(res)) rows[[length(rows) + 1L]] <- dplyr::bind_rows(lapply(res, .gbif_search_row, taxonomy = taxonomy))
    offset <- offset + length(res)
    if (isTRUE(js$endOfRecords) || !length(res)) break
  }
  list(data = if (length(rows)) dplyr::bind_rows(rows) else NULL, meta = list(count = count))
}

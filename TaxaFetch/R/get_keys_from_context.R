#' Fetch GBIF Taxon Keys Using Full Taxonomic Context
#'
#' Resolves a dataframe of scientific names to GBIF usage keys by supplying the
#' full taxonomic hierarchy (kingdom, phylum, class, etc.) as context to the
#' GBIF name backbone API. Providing hierarchy context prevents homonym errors
#' where identical names refer to different organisms in different kingdoms.
#'
#' @param hierarchy_df A dataframe. Each row is one taxon. Columns should be
#'   named for Linnaean ranks (case-insensitive): \code{kingdom},
#'   \code{phylum}, \code{class}, \code{order}, \code{family}, \code{genus},
#'   \code{species}. Not all ranks need to be present. For each row, the
#'   most specific rank provided is used as the lookup target; higher ranks
#'   are passed as disambiguation context.
#'
#' @param return_keys Logical, default \code{FALSE}. When \code{TRUE}, the
#'   identifiers GBIF's backbone match already returns are appended as well
#'   (prefixed \code{gbif_}): \code{gbif_acceptedUsageKey}, \code{gbif_status},
#'   \code{gbif_synonym} (the record's own flag; a Catalogue of Life record
#'   has none, so it is \code{TRUE} when \code{gbif_status} is a synonym
#'   status, including \code{AMBIGUOUS_SYNONYM} and \code{MISAPPLIED}, and
#'   \code{NA} only when the status is missing too),
#'   \code{gbif_canonicalName}, and for each rank from
#'   kingdom to species its key and name (\code{gbif_kingdomKey},
#'   \code{gbif_kingdom}, ..., \code{gbif_speciesKey}, \code{gbif_species}).
#'   No extra request is made. For a synonym, \code{usageKey} and
#'   \code{gbif_acceptedUsageKey} are both the accepted record, and its own
#'   record is \code{verbatim_usageKey}. A species answered
#'   only at a higher rank (\code{matchType = "HIGHERRANK"}) carries that higher
#'   rank's key in \code{usageKey}: read \code{gbif_rank} before treating it as
#'   the species.
#' @param cache_dir Character or \code{NULL} (default, no cache). A directory
#'   for a per-row on-disk cache keyed on everything the request sends (the
#'   name, its rank, its context ranks) and on \code{return_keys}. Only answered
#'   rows are written; a row whose request failed (\code{matchType = "ERROR"}),
#'   or a \code{HIGHERRANK} row whose \code{name_lookup()} recovery request
#'   failed, is never cached and is asked again next call. A cached row older
#'   than 365 days (the default lifetime of \code{TaxaTools::verify_taxon_names()}'s
#'   cache), or one with no recorded write time, is asked again, so a GBIF
#'   backbone revision reaches it.
#' @return The input dataframe with five columns appended (\code{accepted_rank}
#'   then \code{verbatim_usageKey} always last, after any \code{return_keys} columns):
#'   \describe{
#'     \item{usageKey}{Character. GBIF usage key for the matched name, or
#'       \code{NA} if no match was found. For a synonym or misapplied name it
#'       is the ACCEPTED key (\code{TaxaTools::taxaid_gbif_accepted_key()}):
#'       an occurrence search by a synonym's own key returns only the records
#'       filed under the synonym, a small fraction of the taxon's records.}
#'     \item{matchType}{Character. GBIF match quality: \code{"EXACT"},
#'       \code{"FUZZY"}, \code{"HIGHERRANK"}, \code{"LOOKUP_RECOVERED"}
#'       (a \code{"HIGHERRANK"} result recovered via a secondary
#'       \code{name_lookup()} call -- see \code{@details}), \code{"NONE"},
#'       \code{"NO_DATA"} (no rank columns present in this row), or
#'       \code{"ERROR"} (API call failed).}
#'     \item{gbif_rank}{Character. The rank GBIF assigned to the matched
#'       record, or \code{NA} if no match. For a synonym this is the
#'       synonym's rank, not \code{usageKey}'s: filter on \code{accepted_rank}.}
#'     \item{accepted_rank}{Character. The rank of the usage \code{usageKey}
#'       points to: \code{gbif_rank} for an accepted match; for a synonym, read
#'       once from GBIF (a FAMILY-rank synonym can point to a SUBFAMILY, e.g.
#'       Oxudercidae -> Oxudercinae under the Catalogue of Life). \code{NA}, with a
#'       warning of class \code{taxaid_gkfc_accepted_rank_unknown}, when GBIF
#'       does not answer.}
#'     \item{verbatim_usageKey}{Character. The key GBIF's match returned,
#'       before a synonym is replaced by its accepted key (equal to
#'       \code{usageKey} for an accepted or doubtful name, and for a
#'       \code{"LOOKUP_RECOVERED"} row).}
#'   }
#'
#' @details
#' \strong{Homonym prevention:} Many scientific names are valid in multiple
#' kingdoms (e.g., \emph{Alaria} is both a brown alga and a trematode worm).
#' Supplying the full hierarchy ensures GBIF resolves the name to the correct
#' lineage. Rows that provide only a species name with no higher-rank context
#' may return incorrect matches for homonyms.
#'
#' \strong{Target rank selection:} For each row the function identifies the
#' most specific non-empty rank (species > genus > family > order > class >
#' phylum > kingdom) and treats it as the lookup target. Column names are
#' matched case-insensitively, so \code{Kingdom}, \code{KINGDOM}, and
#' \code{kingdom} all work.
#'
#' \strong{Errors and missing matches:} API failures for individual rows
#' produce a warning and return \code{matchType = "ERROR"} for that row
#' rather than stopping the entire run. Review rows with
#' \code{matchType \%in\% c("NONE", "FUZZY", "ERROR", "LOOKUP_RECOVERED")}
#' before downstream use -- \code{"LOOKUP_RECOVERED"} rows were resolved by a
#' secondary, less-precise lookup (narrowed by kingdom when available, but
#' not guaranteed correct for homonyms; see the Homonym prevention section
#' above) and deserve the same scrutiny as a \code{"FUZZY"} match.
#'
#' \strong{rgbif:} This function requires the \code{rgbif} package, listed
#' under \code{Suggests} because it is only needed for the data-ingest
#' portion of the pipeline. Install with \code{install.packages("rgbif")}.
#'
#' @seealso \code{\link{fetch_gbif_occurrences}}, which accepts the
#'   \code{usageKey} column as its \code{keys} argument.
#'
#' @examples
#' \dontrun{
#' keys <- get_keys_from_context(hierarchy_df)
#' # The input's own columns are kept and usageKey, matchType and gbif_rank are
#' # appended, so the name column is whichever rank hierarchy_df carried.
#' head(keys[, c("usageKey", "matchType", "gbif_rank")])
#'
#' # Review match quality before using the keys: a FUZZY or HIGHERRANK match
#' # resolves to a DIFFERENT taxon, and fetch_gbif_occurrences() drops an NA
#' # key silently, so an unresolved taxon would vanish without a word.
#' keys[!keys$matchType %in% "EXACT", ]
#'
#' # Pass the usageKey COLUMN, not the table: fetch_gbif_occurrences() coerces
#' # its `keys` argument with as.integer(), which a data frame cannot satisfy.
#' valid_keys <- keys$usageKey[!is.na(keys$usageKey)]
#' }
#'
#' @importFrom dplyr bind_rows bind_cols
#' @export

get_keys_from_context <- function(hierarchy_df, return_keys = FALSE, cache_dir = NULL) {
  if (!is.logical(return_keys) || length(return_keys) != 1L || is.na(return_keys)) {
    stop("get_keys_from_context: 'return_keys' must be TRUE or FALSE.")
  }
  if (!is.null(cache_dir) && (!is.character(cache_dir) || length(cache_dir) != 1L || is.na(cache_dir))) {
    stop("get_keys_from_context: 'cache_dir' must be NULL or a single directory path.")
  }
  if (!is.null(cache_dir)) dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  # --- Dependency check -------------------------------------------------------
  if (!requireNamespace("rgbif", quietly = TRUE)) {
    stop(
      "get_keys_from_context: package 'rgbif' is required.\n",
      "Install it with: install.packages('rgbif')"
    )
  }

  # --- Input checks -----------------------------------------------------------
  if (!is.data.frame(hierarchy_df)) {
    stop("get_keys_from_context: 'hierarchy_df' must be a dataframe.")
  }
  if (nrow(hierarchy_df) == 0) {
    stop("get_keys_from_context: 'hierarchy_df' has zero rows.")
  }

  valid_ranks <- c(
    "kingdom", "phylum", "class", "order",
    "family", "genus", "species"
  )

  rank_cols_present <- names(hierarchy_df)[
    tolower(names(hierarchy_df)) %in% valid_ranks
  ]

  if (length(rank_cols_present) == 0) {
    stop(
      "get_keys_from_context: no rank columns found in 'hierarchy_df'.\n",
      "Expected column names (case-insensitive): ",
      paste(valid_ranks, collapse = ", ")
    )
  }

  ranks_not_found <- setdiff(valid_ranks, tolower(names(hierarchy_df)))
  if (length(ranks_not_found) > 0L) {
    warning(
      "get_keys_from_context: the following rank columns were not found in ",
      "'hierarchy_df' (case-insensitive): ",
      paste(ranks_not_found, collapse = ", "),
      ". Rows lacking all present rank values will return matchType = 'NO_DATA'.",
      call. = FALSE
    )
  }

  # --- Process each row -------------------------------------------------------
  message(sprintf(
    "get_keys_from_context: resolving %d taxon row(s) against GBIF backbone...",
    nrow(hierarchy_df)
  ))

  row_list <- split(hierarchy_df, seq_len(nrow(hierarchy_df)))

  results <- dplyr::bind_rows(
    lapply(row_list, .process_gbif_row, valid_ranks = valid_ranks,
           return_keys = return_keys, cache_dir = cache_dir)
  )
  if (return_keys) results <- .gkfc_ensure_key_columns(results)

  n_recovered <- sum(results$matchType == "LOOKUP_RECOVERED", na.rm = TRUE)
  message(sprintf(
    "get_keys_from_context: done. %d matched (%d EXACT, %d FUZZY, %d NONE/ERROR%s).",
    sum(!is.na(results$usageKey)),
    sum(results$matchType == "EXACT", na.rm = TRUE),
    sum(results$matchType == "FUZZY", na.rm = TRUE),
    sum(results$matchType %in% c("NONE", "NO_DATA", "ERROR"), na.rm = TRUE),
    if (n_recovered > 0L) sprintf(", %d LOOKUP_RECOVERED", n_recovered) else ""
  ))

  results$accepted_rank <- .gkfc_accepted_ranks(results, TaxaTools::taxaid_gbif_taxonomy(), cache_dir)
  out <- dplyr::bind_cols(hierarchy_df, results)
  # accepted_rank just before verbatim_usageKey, which stays the LAST column (S6b 4b)
  out[c(setdiff(names(out), c("accepted_rank", "verbatim_usageKey")), "accepted_rank", "verbatim_usageKey")]
}

# accepted_rank (col-pool-families, 12-17): the rank of the usage usageKey points to. gbif_rank is the MATCHED usage's rank; for a
# synonym usageKey is the accepted key, whose rank can differ (Oxudercidae, FAMILY, synonym of the SUBFAMILY Oxudercinae: a FAMILY
# filter on gbif_rank let a subfamily key through in Mugu COL-A). An accepted match reuses gbif_rank (no request); a synonym is
# looked up once (.gkfc_accepted_rank); a failed lookup is NA with a classed warning, never the matched rank. With cache_dir
# (v1b) an answered lookup is cached (key: taxonomy + accepted key; the rows' TTL), so a frozen rerun asks GBIF nothing.
.gkfc_accepted_ranks <- function(results, taxonomy, cache_dir = NULL) {
  rk <- toupper(as.character(results$gbif_rank))
  uk <- as.character(results$usageKey); vk <- as.character(results$verbatim_usageKey)
  rk[is.na(uk)] <- NA_character_
  syn <- which(!is.na(uk) & !is.na(vk) & uk != vk)
  if (!length(syn)) return(rk)
  looked <- vapply(unique(uk[syn]), function(k) .gkfc_accepted_rank_cached(k, taxonomy, cache_dir), character(1))
  rk[syn] <- unname(looked[uk[syn]])
  miss <- syn[is.na(rk[syn])]
  if (length(miss)) {
    warning(structure(class = c("taxaid_gkfc_accepted_rank_unknown", "warning", "condition"), list(
      message = sprintf("get_keys_from_context: the rank of %d accepted key(s) could not be read (%s); accepted_rank is NA for them.",
                        length(unique(uk[miss])), paste(utils::head(unique(uk[miss]), 5L), collapse = ", ")),
      call = NULL)))
  }
  rk
}


# ------------------------------------------------------------------------------
# Internal helper -- not exported
# ------------------------------------------------------------------------------

# Cache hits served by .process_gbif_row() since the last reset; read by lookup_gbif_taxa().
# Lifetime of a get_keys_from_context() cache row, in days: verify_taxon_names()'s cache_ttl_days default.
.GKFC_CACHE_TTL_DAYS <- 365
.gkfc_state <- new.env(parent = emptyenv())
.gkfc_state$cache_hits <- 0L

#' Resolve one row of a hierarchy dataframe against the GBIF backbone
#'
#' @param row A one-row dataframe (one element from split(hierarchy_df, ...)).
#' @param valid_ranks Character vector of recognised rank names (lowercase).
#' @return A one-row dataframe with columns usageKey, matchType, gbif_rank.
#' @noRd

.process_gbif_row <- function(row, valid_ranks, return_keys = FALSE, cache_dir = NULL) {
  # Identify which rank columns are present in this row
  present_cols <- names(row)[tolower(names(row)) %in% valid_ranks]

  # Build a clean named list: lowercase rank -> trimmed value (omit NAs/blanks)
  rank_values <- list()
  for (col in present_cols) {
    val <- row[[col]]
    if (length(val) == 1 && !is.na(val) && nzchar(trimws(val))) {
      rank_values[[tolower(col)]] <- trimws(as.character(val))
    }
  }

  if (length(rank_values) == 0) {
    return(data.frame(
      usageKey = NA_character_,
      matchType = "NO_DATA",
      gbif_rank = NA_character_,
      verbatim_usageKey = NA_character_,
      stringsAsFactors = FALSE
    ))
  }

  # Find the most specific rank present (species is most specific)
  rank_order <- rev(valid_ranks) # species first in search order
  target_rank <- NULL
  target_name <- NULL

  for (r in rank_order) {
    if (r %in% names(rank_values)) {
      target_rank <- r
      target_name <- rank_values[[r]]
      break
    }
  }

  # Build API call args: context is all ranks except the target itself
  api_args <- rank_values
  api_args[[target_rank]] <- NULL # remove self-reference from context
  api_args$name <- target_name
  api_args$rank <- toupper(target_rank)
  api_args$verbose <- FALSE
  api_args$checklistKey <- TaxaTools::taxaid_gbif_taxonomy() # the session taxonomy, whatever rgbif's default checklist
  .gbif_require_checklist_rgbif("get_keys_from_context")

  # Cache: keyed on the whole request plus return_keys; a hit skips the call
  ckey <- NULL
  if (!is.null(cache_dir)) {
    ckey <- list(request = api_args[setdiff(sort(names(api_args)), "verbose")], return_keys = isTRUE(return_keys),
                 version = "get_keys_from_context_v2") # v2 (S6b 4b): usageKey is the ACCEPTED key; v1 rows are re-resolved
    cpath <- file.path(cache_dir, paste0(.cache_hash(ckey), "_gbif_keys.rds"))
    if (file.exists(cpath)) {
      hit <- tryCatch(readRDS(cpath), error = function(e) NULL)
      # a row older than .GKFC_CACHE_TTL_DAYS, or with no written_at, is asked again: a backbone revision must reach it
      age <- if (!is.null(hit) && inherits(hit$written_at, "POSIXct")) as.numeric(difftime(Sys.time(), hit$written_at, units = "days")) else NA_real_
      # provenance (S6b 4a): a row from another taxonomy is a miss (no record = Backbone); from another COL release it is
      # used with a once-per-session warning (a snapshot: a rerun must reproduce its keys and so its downloads)
      if (!is.null(hit) && identical(hit$key, ckey) && is.data.frame(hit$row) && !is.na(age) && age <= .GKFC_CACHE_TTL_DAYS &&
          TaxaTools::taxaid_check_key_provenance(hit$provenance, "get_keys_from_context cache", "snapshot", api_args$checklistKey)) {
        .gkfc_state$cache_hits <- .gkfc_state$cache_hits + 1L   # counted for lookup_gbif_taxa(); output unchanged
        # A row cached before keys were character (S6b) holds integer keys: convert on read, so an
        # integer key never reaches a join with a character one.
        return(.gkfc_character_keys(hit$row, api_args$checklistKey))
      }
    }
  }

  # Call GBIF backbone with full context
  tryCatch(
    {
      record <- do.call(rgbif::name_backbone, api_args)
      # [[ ]] not $: rgbif returns a tibble and omits usageKey/rank for
      # matchType "NONE"; tibble's $ warns "Unknown or uninitialised column"
      # on every such miss (9 in one production run), [[ ]] is silent.
      usage_key <- record[["usageKey"]]
      if (is.null(usage_key) || length(usage_key) == 0) usage_key <- NA_character_

      # S6b 4b: a synonym's OWN key retrieves only the records filed under the synonym (~0.2% for Sardinops caeruleus),
      # so usageKey is the ACCEPTED key; the key GBIF matched is kept in verbatim_usageKey. rgbif returns the same
      # columns (usageKey, acceptedUsageKey, status) under the Backbone (v1) and the Catalogue of Life (v2 match).
      own_key <- .gbif_taxon_key(usage_key, "get_keys_from_context", api_args$checklistKey)
      first <- function(f) { v <- record[[f]]; if (is.null(v) || !length(v)) NA else v[[1L]] }
      result <- data.frame(
        usageKey = TaxaTools::taxaid_gbif_accepted_key(own_key, .gbif_taxon_key(first("acceptedUsageKey"), "get_keys_from_context",
                                                                               api_args$checklistKey), first("status")),
        matchType = as.character(record$matchType %||% NA_character_),
        gbif_rank = as.character(record[["rank"]] %||% NA_character_),
        verbatim_usageKey = own_key,
        stringsAsFactors = FALSE
      )

      # --- HIGHERRANK recovery via name_lookup() ---
      # When name_backbone() resolves to a rank much coarser than expected
      # (e.g. Cyprinidae -> Animalia), try name_lookup() to find the correct
      # key at the expected rank. This handles deprecated/split taxa that
      # name_backbone() fails to resolve.
      result <- .recover_higherrank(result, target_name, target_rank, valid_ranks,
        context = rank_values, taxonomy = api_args$checklistKey
      )
      recovery_failed <- isTRUE(attr(result, "recovery_failed"))   # read before cbind(), which drops it
      attr(result, "recovery_failed") <- NULL
      # a LOOKUP_RECOVERED row is a new answer (the recovery votes over accepted keys): it is its own verbatim key
      if (!"verbatim_usageKey" %in% names(result)) result$verbatim_usageKey <- result$usageKey
      if (return_keys) result <- cbind(result, .gkfc_key_columns(record, result, api_args$checklistKey))
      if (!is.null(ckey) && !identical(result$matchType, "ERROR") && !recovery_failed) {
        saveRDS(list(key = ckey, row = result, written_at = Sys.time(),
                     provenance = TaxaTools::taxaid_key_provenance(api_args$checklistKey)), cpath)
      }

      result
    },
    error = function(e) {
      if (inherits(e, "taxaid_gbif_key_not_backbone")) stop(e)
      warning(sprintf(
        "get_keys_from_context: API call failed for '%s' -- %s",
        target_name, .redact_gbif_secrets(conditionMessage(e))
      ), call. = FALSE)
      data.frame(
        usageKey = NA_character_,
        matchType = "ERROR",
        gbif_rank = NA_character_,
        verbatim_usageKey = NA_character_,
        stringsAsFactors = FALSE
      )
    }
  )
}


#' Recover from HIGHERRANK resolution via name_lookup()
#'
#' When name_backbone() resolves a name to a drastically coarser rank
#' (e.g. family -> kingdom), attempts recovery by searching GBIF's
#' name_lookup() for the name at the expected rank. Uses the nubKey
#' (GBIF backbone key) from search results.
#'
#' \strong{Homonym context:} \code{name_lookup()} is queried by name and rank
#' only -- it does not accept the kingdom/phylum/class context that
#' \code{name_backbone()} used. Without narrowing, a cross-kingdom homonym
#' (e.g. \emph{Alaria}, both a brown alga and a trematode worm -- the example
#' this was verified against) could have its majority-vote \code{nubKey}
#' come from the wrong kingdom entirely. When \code{context$kingdom} is
#' available (from the same row's own hierarchy columns), hits are narrowed
#' to that kingdom before voting. This is a real narrowing, not a guaranteed
#' fix: GBIF's own per-record \code{kingdom} field is inconsistently
#' populated across the checklist datasets \code{name_lookup()} searches, and
#' distinct kingdoms occasionally collapse to the same backbone
#' \code{nubKey} regardless (a GBIF backbone data-quality issue, confirmed
#' live for the \emph{Alaria} case -- both kingdoms' hits voted for the same
#' key there). Rows with no kingdom context fall back to the previous
#' unfiltered majority vote, consistent with this function's documented
#' \code{@details} that context-free rows are the ones at risk of homonym
#' errors.
#'
#' @param result One-row data.frame from name_backbone() (usageKey, matchType, gbif_rank).
#' @param target_name Character. The taxon name that was queried.
#' @param target_rank Character (lowercase). The expected rank (e.g. "family").
#' @param valid_ranks Character vector of rank names from coarsest to finest.
#' @param context Named list of the row's own higher-rank values (e.g.
#'   \code{list(kingdom = "Animalia")}), used to narrow \code{name_lookup()}
#'   hits by kingdom when available. Default \code{list()} (no narrowing).
#' @return The original result if no recovery needed/possible, or an updated
#'   result with the recovered key and matchType = "LOOKUP_RECOVERED".
#' @noRd
.recover_higherrank <- function(result, target_name, target_rank, valid_ranks,
                                context = list(), taxonomy = TaxaTools::taxaid_gbif_taxonomy()) {
  if (is.na(result$matchType) || result$matchType != "HIGHERRANK") {
    return(result)
  }

  # Check rank distance: is the resolved rank much coarser than expected?
  rank_hierarchy <- toupper(valid_ranks)
  expected_pos <- match(toupper(target_rank), rank_hierarchy)
  resolved_pos <- match(toupper(result$gbif_rank), rank_hierarchy)

  if (is.na(expected_pos) || is.na(resolved_pos)) {
    return(result)
  }
  if (resolved_pos >= expected_pos - 1L) {
    return(result)
  } # allow 1-level coarsening

  # Rank jump is too large -- attempt recovery via name_lookup()
  recovered <- tryCatch(
    {
      lookup <- if (identical(taxonomy, .gbif_backbone_checklist())) {
        .gbif_quiet_backbone_notice(rgbif::name_lookup(
          query = target_name,
          rank  = toupper(target_rank),
          limit = 20L
        ))
      } else {
        # COL (S6b step 3): the same vote over ChecklistBank usages of the release GBIF serves; a synonym
        # votes for its accepted id, which plays the role name_lookup's nubKey plays for the Backbone
        .col <- TaxaTools::taxaid_col_search(target_name, rank = target_rank, limit = 20L)$result
        list(data = data.frame(nubKey = .col$accepted_id, rank = .col$rank, kingdom = .col$kingdom, stringsAsFactors = FALSE))
      }

      if (is.null(lookup$data) || nrow(lookup$data) == 0L) {
        return(result)
      }

      hits <- lookup$data

      # Filter to rows at the correct rank with a nubKey (GBIF backbone key)
      if (!"rank" %in% names(hits) || !"nubKey" %in% names(hits)) {
        return(result)
      }
      hits <- hits[!is.na(hits$rank) & toupper(hits$rank) == toupper(target_rank), ]
      hits <- hits[!is.na(hits$nubKey), ]

      if (nrow(hits) == 0L) {
        return(result)
      }

      # Narrow to the row's own kingdom, when supplied and present in the
      # lookup results, before voting -- see @details above.
      if (!is.null(context$kingdom) && "kingdom" %in% names(hits)) {
        kingdom_hits <- hits[
          !is.na(hits$kingdom) & tolower(hits$kingdom) == tolower(context$kingdom),
        ]
        if (nrow(kingdom_hits) > 0L) hits <- kingdom_hits
      }

      # Use the most common nubKey (consensus across checklist datasets)
      nub_counts <- table(hits$nubKey)
      best_nub <- .gbif_taxon_key(names(which.max(nub_counts)), "get_keys_from_context", taxonomy)

      message(sprintf(
        "  get_keys_from_context: '%s' resolved to %s via name_backbone; recovered %s key %s via name_lookup.",
        target_name, result$gbif_rank, toupper(target_rank), best_nub
      ))

      data.frame(
        usageKey = best_nub,
        matchType = "LOOKUP_RECOVERED",
        gbif_rank = toupper(target_rank),
        stringsAsFactors = FALSE
      )
    },
    error = function(e) {
      warning(sprintf(
        "get_keys_from_context: name_lookup recovery failed for '%s' -- %s",
        target_name, .redact_gbif_secrets(conditionMessage(e))
      ), call. = FALSE)
      # the HIGHERRANK row is still returned, but marked: a failed recovery is not an answer, so it is never cached
      attr(result, "recovery_failed") <- TRUE
      result
    }
  )

  recovered
}


# ------------------------------------------------------------------------------
# return_keys = TRUE: GBIF's own identifiers from the same name_backbone record
# ------------------------------------------------------------------------------
.GKFC_RANKS <- c("kingdom", "phylum", "class", "order", "family", "genus", "species")
.GKFC_KEY_COLUMNS <- c("gbif_acceptedUsageKey", "gbif_status", "gbif_synonym", "gbif_canonicalName",
                       as.vector(rbind(paste0("gbif_", .GKFC_RANKS, "Key"), paste0("gbif_", .GKFC_RANKS))))

#' One row of identifier columns from a name_backbone record ([[ ]]: absent fields are NULL, not warnings)
#' @noRd
.gkfc_key_columns <- function(record, result, taxonomy = .gbif_backbone_checklist()) {
  g <- function(f, as) { v <- tryCatch(record[[f]], error = function(e) NULL); if (is.null(v) || !length(v)) as(NA) else as(v[[1L]]) }
  key <- function(v) .gbif_taxon_key(v, "get_keys_from_context", taxonomy)
  out <- list(gbif_acceptedUsageKey = g("acceptedUsageKey", key), gbif_status = g("status", as.character),
              gbif_synonym = g("synonym", as.logical), gbif_canonicalName = g("canonicalName", as.character))
  for (r in .GKFC_RANKS) {
    out[[paste0("gbif_", r, "Key")]] <- g(paste0(r, "Key"), key)
    out[[paste0("gbif_", r)]] <- g(r, as.character)
  }
  # A LOOKUP_RECOVERED key replaced the record's usageKey; the record's other fields describe
  # the HIGHERRANK answer, not the recovered taxon, so they are not reported for it.
  if (identical(result$matchType, "LOOKUP_RECOVERED")) out[] <- lapply(out, function(v) v[NA_integer_][1L])
  as.data.frame(out, stringsAsFactors = FALSE)[.GKFC_KEY_COLUMNS]
}

#' Key columns of a (possibly old, integer-keyed) cached row as character Backbone keys
#' @noRd
.gkfc_character_keys <- function(row, taxonomy = .gbif_backbone_checklist()) {
  kc <- intersect(c("usageKey", grep("Key$", .GKFC_KEY_COLUMNS, value = TRUE)), names(row))
  for (cc in kc) row[[cc]] <- .gbif_taxon_key(row[[cc]], "get_keys_from_context", taxonomy)
  row
}

.GKFC_SYNONYM_STATUS <- c("SYNONYM", "HETEROTYPIC_SYNONYM", "HOMOTYPIC_SYNONYM", "PROPARTE_SYNONYM", "AMBIGUOUS_SYNONYM", "MISAPPLIED")

#' Every row gets every identifier column (NA where the row has none: NO_DATA, ERROR, NONE)
#' @noRd
.gkfc_ensure_key_columns <- function(results) {
  int <- grepl("Key$", .GKFC_KEY_COLUMNS)
  for (i in seq_along(.GKFC_KEY_COLUMNS)) {
    cc <- .GKFC_KEY_COLUMNS[i]
    if (!cc %in% names(results)) results[[cc]] <- if (cc == "gbif_synonym") NA else NA_character_
  }
  # A COL (v2) record has no `synonym` field: take the flag from the status where the record gave none (fresh and cached rows)
  fill <- is.na(results$gbif_synonym) & !is.na(results$gbif_status)
  results$gbif_synonym[fill] <- toupper(results$gbif_status[fill]) %in% .GKFC_SYNONYM_STATUS
  results[, c(setdiff(names(results), .GKFC_KEY_COLUMNS), .GKFC_KEY_COLUMNS), drop = FALSE]
}

.gkfc_accepted_rank_cached <- function(key, taxonomy, cache_dir) {
  if (is.null(cache_dir)) return(.gkfc_accepted_rank(key, taxonomy))
  cpath <- file.path(cache_dir, paste0(.cache_hash(list("gkfc_accepted_rank_v1", taxonomy, key)), "_gbif_accepted_rank.rds"))
  if (file.exists(cpath)) {
    hit <- tryCatch(readRDS(cpath), error = function(e) NULL)
    age <- if (!is.null(hit) && inherits(hit$written_at, "POSIXct")) as.numeric(difftime(Sys.time(), hit$written_at, units = "days")) else NA_real_
    if (!is.null(hit) && identical(hit$key, key) && identical(hit$taxonomy, taxonomy) && !is.na(age) && age <= .GKFC_CACHE_TTL_DAYS &&
        is.character(hit$rank) && length(hit$rank) == 1L && !is.na(hit$rank)) return(hit$rank)
  }
  r <- .gkfc_accepted_rank(key, taxonomy)
  if (!is.na(r)) saveRDS(list(key = key, taxonomy = taxonomy, rank = r, written_at = Sys.time()), cpath)   # NA is never cached
  r
}

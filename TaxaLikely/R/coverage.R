utils::globalVariables(c(
  "group", "total", "in_reference", "has_seqs_not_in_ref", "has_predicted_only",
  "unreferenced", "is_complete",
  "constraint_applied", "is_forbidden", "join_name", "join_rank", "join_status",
  "score_likelihood", "score_likelihood_mean"
))

# Internal helper: normalise species strings to "Genus species" (first 2 words)
.first_two_words <- function(x) {
  vapply(strsplit(trimws(x), "\\s+"), function(w) {
    paste(w[seq_len(min(2L, length(w)))], collapse = " ")
  }, character(1L))
}

# Internal helper: stamp a census result. ONE clock read, with the date
# derived from it -- two reads (Sys.Date() and Sys.time()) can disagree
# across midnight, reporting a date the time does not fall in. Used by
# every return path so none can omit the stamp or drift from another.
.stamp_census <- function(x, oldest, resumed) {
  t_now <- Sys.time()
  attr(x, "census_time") <- t_now
  # tz is REQUIRED: as.Date() on a POSIXct converts in UTC, so without it the
  # date reads as tomorrow for the whole local evening -- a worse error than
  # the midnight race that two clock reads could hit. "" asks R for the
  # machine's current zone, which is what a reader of a census date means.
  #
  # What "" does NOT do, measured rather than assumed: where the zone cannot
  # be resolved -- TZ naming a zone the OS does not know -- R falls back to
  # UTC here and issues no warning, so the date is the UTC date again. No
  # argument can do better, because the OS cannot supply an offset it does
  # not have. Nor is the case reliably detectable from Sys.timezone(): where
  # TZ names a zone the OS does not know it returns that unknown NAME, not
  # NA, so a guard testing for NA misses it. It CAN return NA, where TZ is
  # unset and the system zone cannot be determined -- so neither value is a
  # dependable signal. The authoritative stamp in that situation is
  # census_time, which is exact on any machine.
  attr(x, "census_date") <- as.Date(t_now, tz = "")
  attr(x, "census_oldest_query_time") <- oldest
  attr(x, "census_resumed") <- isTRUE(resumed)
  x
}

# Internal helper: build deterministic checkpoint path for audit_barcode_coverage()
# Signature encodes genera (count + sum of nchar), barcode_term, len_range, max_date,
# target_rank, and exclude_predicted so that changed parameters start fresh
# without collisions.
#' @noRd
.coverage_checkpoint_path <- function(genera, barcode_term, len_range,
                                      max_date, target_rank, cache_dir,
                                      exclude_predicted = TRUE) {
  # len_range is always TaxaTools::resolve_barcode_lengths()'s c(min_bp, max_bp)
  # output by construction at this internal helper's one call site, but
  # guard explicitly anyway -- a malformed len_range would otherwise silently
  # build a checkpoint filename missing its length component (len_range[2L]
  # recycling to NA) rather than failing clearly.
  stopifnot(is.numeric(len_range), length(len_range) == 2L, !anyNA(len_range))
  safe_bc <- gsub("[^A-Za-z0-9]", "_", paste(barcode_term, collapse = "_"))
  date_sfx <- gsub("[^0-9A-Za-z]", "", if (is.null(max_date)) "X" else max_date)
  n_gen <- length(genera)
  gen_sum <- sum(nchar(genera))
  # exclude_predicted must be part of the key: .audit_one_genus_reverse()
  # computes DIFFERENT unreferenced_names / has_seqs_not_in_ref values under
  # each setting, and it is the finished record -- not the raw NCBI response --
  # that gets checkpointed. Without this, re-running with the flag flipped
  # silently reused records computed under the other setting. Same
  # cache-staleness class already fixed for fetch_ncbi_reference_sequences()'s
  # rank_system/keep_out_of_range keys.
  pred_sfx <- if (isTRUE(exclude_predicted)) "xp1" else "xp0"
  # _v3: exclude_predicted added to the key (v2 records now include
  # has_predicted_only / predicted_only_names fields); older checkpoints are
  # incompatible and will be ignored automatically.
  file.path(
    cache_dir,
    sprintf(
      "coverage_%s_%s_d%s_n%d_s%d_l%d_%d_%s_v3_ckpt.rds",
      target_rank, safe_bc, date_sfx,
      n_gen, gen_sum,
      len_range[1L], len_range[2L], pred_sfx
    )
  )
}


# ==============================================================================
# MODULE G: REFERENCE COVERAGE AUDIT
# ==============================================================================

#' Audit reference database taxonomic completeness via NCBI taxonomy
#'
#' For each group at `target_rank` (e.g., each genus) in the reference
#' database, queries the NCBI taxonomy database to count how many accepted
#' species exist, then compares with the species present in your reference.
#' Returns a census summary and a vector of unreferenced species -- taxa known to
#' exist at NCBI but absent from your reference.
#'
#' Unreferenced species inform the H2 (unreferenced species) hypothesis: genera
#' with many unreferenced species have higher H2 probability mass.  Fully-sampled
#' genera can have their H2
#' hypothesis suppressed via [apply_coverage_constraints()].
#'
#' @section Scope:
#' This function is designed for DNA sequence reference databases and queries
#' NCBI taxonomy to enumerate described species. It is not appropriate for
#' acoustic or image reference data, where coverage is determined by whether a
#' species appears in the model training set rather than in NCBI.
#' For barcode-specific coverage (checking NCBI nucleotide for sequence
#' availability), use [audit_barcode_coverage()] instead.
#'
#' @param reference_df Data frame containing at least two columns: one named
#'   `target_rank` (e.g., `"genus"`) and one named `"species"`.
#' @param target_rank Character scalar -- the rank to audit (default `"genus"`).
#'   Must be a column in `reference_df`.
#' @param ncbi_api_key Optional NCBI API key string (increases rate limit from
#'   3 to 10 requests/second).  Can also be set via the `ENTREZ_KEY`
#'   environment variable before calling this function.
#'
#' @return A named list:
#'   \describe{
#'     \item{`census`}{Data frame with one row per group: `group`, `total`
#'       (true species count per NCBI), `have` (in reference), `missing_count`,
#'       and `is_complete` (logical).}
#'     \item{`unreferenced`}{Character vector of species names present at NCBI but
#'       absent from the reference.}
#'   }
#'
#' @note Requires an internet connection and the `rentrez` package.  NCBI
#'   enforces rate limits (3 req/s without an API key; 10 req/s with one).
#'   Wrap the call in `tryCatch()` for batch processing of large databases.
#'
#' @seealso [apply_coverage_constraints()]
#'
#' @note For a fully runnable, non-`\dontrun{}` demonstration (including how
#'   `reference_df` is derived), see `inst/example_function_inputs.R`
#'   Section 7 in the package source.
#'
#' @examples
#' \dontrun{
#' cov <- audit_reference_coverage(reference_df, target_rank = "genus")
#' cov$census
#' cov$unreferenced
#' }
#'
#' @importFrom dplyr bind_rows filter pull
#' @export
audit_reference_coverage <- function(reference_df,
                                     target_rank = "genus",
                                     ncbi_api_key = NULL) {
  if (!is.data.frame(reference_df)) {
    stop("reference_df must be a data frame")
  }
  names(reference_df) <- tolower(names(reference_df))
  target_rank <- tolower(target_rank)

  if (!target_rank %in% names(reference_df)) {
    stop(sprintf("Column '%s' not found in reference_df", target_rank))
  }
  if (!"species" %in% names(reference_df)) {
    stop("Column 'species' not found in reference_df")
  }

  groups <- unique(stats::na.omit(reference_df[[target_rank]]))
  groups <- groups[nchar(trimws(groups)) > 0L]

  if (length(groups) == 0L) {
    warning(sprintf(
      "No valid groups found in column '%s'. Census skipped.",
      target_rank
    ))
    return(list(
      census = data.frame(
        group = character(), total = integer(),
        have = integer(), missing_count = integer(),
        is_complete = logical(), stringsAsFactors = FALSE
      ),
      unreferenced = character(0L)
    ))
  }

  if (!requireNamespace("rentrez", quietly = TRUE)) {
    stop("Package 'rentrez' is required for audit_reference_coverage(). Install with: install.packages('rentrez')")
  }

  if (!is.null(ncbi_api_key)) {
    rentrez::set_entrez_key(ncbi_api_key)
  }

  message(sprintf(
    "Auditing %d %s group(s) against NCBI taxonomy...",
    length(groups), target_rank
  ))

  full_census <- vector("list", length(groups))
  names(full_census) <- groups

  for (i in seq_along(groups)) {
    grp <- groups[i]
    rec <- list(
      group = grp, total = NA_integer_, have = NA_integer_,
      missing_count = NA_integer_, missing_names = character(0L)
    )

    tryCatch(
      {
        # Step 1: resolve genus name to a disambiguated NCBI taxonomy UID.
        # .genus_taxid() (not a raw entrez_search()) so a name colliding
        # with an unrelated NCBI lineage doesn't silently resolve to
        # whichever node NCBI happens to list first -- see that function's
        # own header comment. lineage_terms comes from whatever higher-rank
        # columns reference_df already carries beyond target_rank/species.
        lineage_terms <- .lineage_terms_for_group(reference_df, target_rank, grp)
        genus_uid <- .genus_taxid(grp, rank = target_rank, lineage_terms = lineage_terms)

        if (!is.na(genus_uid)) {
          # Step 2: find all species-rank taxa in this genus's NCBI subtree
          sp_res <- rentrez::entrez_search(config = .net_config(),
            db     = "taxonomy",
            term   = sprintf("txid%s[Subtree] AND species[Rank]", genus_uid),
            retmax = 10000L
          )

          true_sp <- character(0L)
          if (length(sp_res$ids) > 0L) {
            sp_summ <- rentrez::entrez_summary(config = .net_config(), db = "taxonomy", id = sp_res$ids)
            # entrez_summary returns a single esummary or a list of them
            if (inherits(sp_summ, "esummary")) {
              true_sp <- sp_summ$scientificname
            } else {
              true_sp <- vapply(sp_summ, `[[`, character(1L), "scientificname")
            }
          }

          we_have <- reference_df |>
            dplyr::filter(.data[[target_rank]] == grp) |>
            dplyr::pull(species) |>
            unique()

          # Normalise to "Genus species" (first two words) before comparing
          clean_true <- .first_two_words(true_sp)
          clean_have <- .first_two_words(we_have)
          missing <- setdiff(clean_true, clean_have)

          rec <- list(
            group         = grp,
            total         = length(clean_true),
            have          = length(clean_have),
            missing_count = length(missing),
            missing_names = missing
          )
        }
      },
      error = function(e) NULL
    )

    full_census[[i]] <- rec
  }

  census_df <- dplyr::bind_rows(lapply(full_census, function(x) {
    data.frame(
      group = x$group,
      total = x$total,
      have = x$have,
      missing_count = x$missing_count,
      is_complete = !is.na(x$missing_count) && x$missing_count == 0L,
      stringsAsFactors = FALSE
    )
  }))

  all_unreferenced <- unlist(lapply(full_census, `[[`, "missing_names"))
  all_unreferenced <- all_unreferenced[!is.na(all_unreferenced) & nchar(all_unreferenced) > 0L]
  names(all_unreferenced) <- NULL

  list(census = census_df, unreferenced = all_unreferenced)
}


# ==============================================================================
# MODULE G2: BARCODE-SPECIFIC COVERAGE AUDIT
# ==============================================================================

#' Identify unreferenced species for barcode-based taxonomic assignment
#'
#' An **unreferenced species** is a described taxon that has **no barcode sequence**
#' for the target marker in any reference database.  Because TaxaMatch can
#' only return taxa that have reference sequences, an unreferenced species can never
#' appear as a named match candidate -- even if it is the true source of the
#' observed sequence.  Adding unreferenced species as explicit hypotheses lets
#' their geographic plausibility be weighed alongside the named match
#' candidates.
#'
#' **Example:** a 12S eDNA read from *Fundulus parvipinnis* (no reference
#' sequence) matches most closely to *Fundulus lima* (has reference).
#' Without unreferenced species insertion, *F. parvipinnis* can never be the top hypothesis.
#' With unreferenced species insertion, the LLM recognises that *F. parvipinnis* is the
#' native Southern California congener and ranks it above *F. lima*.
#'
#' ## Unreferenced species definition
#' For each genus represented in `match_df`, the function:
#' \enumerate{
#'   \item Retrieves all described species in the genus (from NCBI taxonomy,
#'     or from a user-supplied `species_list`).
#'   \item Removes species already in `match_df` -- these have reference
#'     sequences by definition and are skipped (skip-list optimisation).
#'   \item For each remaining species, queries NCBI nucleotide with
#'     `retmax = 0` (count only) to check whether a barcode sequence exists.
#'   \item Species with **count = 0** are unreferenced.
#'   \item Species with **count > 0** but absent from `match_df` represent a
#'     reference completeness gap (reported separately in the census).
#' }
#'
#' ## Species list completeness
#' NCBI taxonomy is the default species source but is not exhaustive: some
#' described species appear only in GBIF, FishBase, WoRMS, or other
#' authorities.  Species absent from the chosen source are also unreferenced but
#' will be missed.  Supply a more complete list via `species_list` when
#' taxonomic completeness is critical (e.g. well-studied vertebrate genera).
#'
#' @param match_df Data frame with at least a `target_rank` column (e.g.
#'   `"genus"`) and a `"species"` column.  Species present in `match_df` are
#'   treated as a **skip-list**: they have reference sequences by definition
#'   and are excluded from the barcode-count queries.  Pass the actual match
#'   object (e.g. `match_obj` / `match_obj_restored` from
#'   [restore_suppressed_candidates()]) here -- **not** a length-curated
#'   `reference_df` built for [build_sequence_matrix()]/[train_likelihood_model()].
#'   A species whose only reference sequence is a long record (e.g. a complete
#'   mitogenome) is routinely dropped from a length-curated training set even
#'   though BLAST matched it correctly; passing that curated set here makes
#'   `audit_barcode_coverage()` report the species "unreferenced" despite it
#'   already being a specific_candidate. See `Details`.
#' @param barcode_term Character scalar or vector.  One or more marker search
#'   terms (e.g. `"12S"`, `c("12S", "MiFish")`).  Multiple terms are OR-ed.
#' @param species_list Optional character vector of binomial species names.
#'   If supplied, used instead of the NCBI taxonomy query to determine which
#'   species exist in each genus.  Useful when GBIF, FishBase, or WoRMS
#'   provides more complete coverage than NCBI taxonomy for your taxon group.
#'   Invalid names (sp., cf., uncultured, etc.) are silently dropped.
#' @param min_len Integer or NULL.  Minimum sequence length (`SLEN` filter).
#'   NULL uses a barcode-specific default (see Details).
#' @param max_len Integer or NULL.  Maximum sequence length.  NULL uses the
#'   barcode-specific default.
#' @param max_date Optional character scalar.  Restricts unreferenced species detection to
#'   sequences present in NCBI on or before this date, embedded as a
#'   `[PDAT]` range in the query term.  Format: `"YYYY"`, `"YYYY/MM"`, or
#'   `"YYYY/MM/DD"`.  NULL uses the current state of GenBank.  Set this to
#'   match the build date of your reference library.
#' @param target_rank Character scalar.  Rank column in `match_df` (default
#'   `"genus"`).
#' @param cache_dir Directory for per-genus checkpoints.  Default:
#'   `tools::R_user_dir("TaxaLikely", "cache")`.  Pass `NULL` to disable
#'   checkpointing.  If a checkpoint from a previous interrupted run is found
#'   (matched by call signature), processing resumes automatically from where
#'   it stopped.  The checkpoint is deleted on clean completion.
#' @param ncbi_api_key Optional NCBI API key.  Raises the rate limit from 3
#'   to 10 requests per second.  Can also be set via `ENTREZ_KEY` environment
#'   variable (`Sys.setenv(ENTREZ_KEY = "your_key")`; confirm with
#'   `Sys.getenv("ENTREZ_KEY")`).
#'
#' @details
#' ## Length defaults by barcode
#' \describe{
#'   \item{MiFish / 12S}{100--600 bp}
#'   \item{Teleo}{50--300 bp}
#'   \item{16S}{100--700 bp}
#'   \item{COI}{300--900 bp}
#'   \item{CytB}{200--900 bp}
#'   \item{ITS2}{100--600 bp}
#'   \item{ITS}{100--900 bp}
#'   \item{rbcL}{400--800 bp}
#'   \item{matK}{600--1100 bp}
#'   \item{18S}{100--2000 bp}
#'   \item{trnL}{10--300 bp}
#'   \item{(unrecognised)}{100--2000 bp (fallback, with message)}
#' }
#'
#' ## Common mistake: passing a length-curated reference instead of the match object
#' `match_df` must represent every species with a *usable* reference
#' sequence, independent of amplicon length -- because BLAST itself is not
#' length-constrained. Confirmed example: a 12S BLAST hit for
#' \emph{Mustelus mosis} against accession with `subject_length` 16755bp
#' (a complete mitogenome) and `alignment_length` 174bp -- a correct
#' `specific_candidate` H1. That same accession is routinely excluded from a
#' `reference_df` built for [build_sequence_matrix()], since aligning a
#' 16.7kb mitogenome against ~170bp barcode fragments would corrupt the
#' pairwise-distance training set. If that length-curated `reference_df` is
#' then reused as `match_df` here, \emph{M. mosis} has no entry in the
#' skip-list, the barcode-length-restricted NCBI query correctly finds no
#' short-format sequence for it, and it is reported unreferenced --
#' contradicting the match object where it is already a named H1 candidate.
#' Symptom: a species appears in both `match_obj$taxon_name` and this
#' function's `$unreferenced` output. Fix: pass the match object, not the
#' training reference.
#'
#' ## API strategy (reverse search)
#' Species enumeration uses the NCBI taxonomy subtree (three taxonomy API
#' calls per genus) when `species_list` is NULL.  Barcode availability is
#' checked via a **reverse search**: one genus-level NCBI nucleotide query
#' (capped at `max_nuccore` hits) followed by a batched `entrez_summary`
#' on the nuccore records to retrieve title and taxid simultaneously, then
#' a batched taxonomy `entrez_summary` to resolve species names.  This
#' requires only ~4 fixed API calls per genus regardless of how many
#' candidate species exist, and is substantially faster than per-species
#' `retmax = 0` queries for species-rich genera.  The date filter is
#' embedded directly in the query term as a `[PDAT]` range.  Sequences
#' with a `"PREDICTED:"` title prefix (typically `XR_`/`XM_` RefSeq
#' accessions) are classified separately; see `exclude_predicted`.
#'
#' @return A named list:
#' \describe{
#'   \item{`census`}{Data frame, one row per genus: `group`, `total`
#'     (described species), `in_reference` (in `match_df`),
#'     `has_seqs_not_in_ref` (experimental barcode sequences exist in NCBI
#'     but not in the reference -- a completeness gap),
#'     `has_predicted_only` (only computationally predicted sequences found;
#'     `NA` when classification was not performed),
#'     `unreferenced` (no barcode sequences found; when `exclude_predicted
#'     = TRUE` (default), predicted-only species are included here),
#'     `is_complete` (TRUE when both gaps are zero), and `lookup_failed`
#'     (TRUE when NCBI could not be asked about this group; its species are
#'     then absent from `unreferenced`, `is_complete` is FALSE, and the group
#'     is named in `attr(x, "lookup_failures")` -- see `on_lookup_failure`).}
#'   \item{`unreferenced`}{Character vector of unreferenced species names, for
#'     [expand_unreferenced_hypotheses()]'s `unreferenced_df`.}
#' }
#' `attr(x, "census_date")` and `attr(x, "census_time")` record when the
#' census was taken. They matter because this result is NOT reproducible from
#' its own inputs: every group's `total` comes from a live NCBI query, so the
#' same call on a different day can return different numbers as the backbone
#' gains and loses described species. Two runs that disagree are therefore
#' not evidence of a changed argument until their census dates are compared.
#' The resume checkpoint cannot answer this -- it is deleted on clean
#' completion -- so the date is recorded on the result itself.
#'
#' `attr(x, "census_time")` is when the audit FINISHED, which is not the same
#' as how old its numbers are. A resumed audit serves groups from a checkpoint
#' that may be days or weeks old, so a finish stamp on its own hides exactly
#' the drift the stamp exists to expose. Two further attributes answer the age
#' question directly:
#' \itemize{
#'   \item{`attr(x, "census_oldest_query_time")`}{The earliest per-group query
#'     time contributing to this census -- the age of its oldest number. `NA`
#'     when any contributing group came from a checkpoint written before
#'     per-group times were recorded: an unknown age is reported as unknown
#'     rather than inheriting the finish time, and a warning names how many
#'     groups were affected. It is NOT the oldest of the groups that happen to
#'     carry a time, because an unstamped group could be older still.}
#'   \item{`attr(x, "census_resumed")`}{`TRUE` when any group was served from
#'     a checkpoint rather than queried in this run.}
#' }
#' `census_date` is derived from `census_time` in the machine's local time
#' zone rather than read from the clock separately, so the two cannot disagree
#' across midnight. On a machine whose time zone cannot be resolved, R falls
#' back to UTC, so `census_date` can then be the UTC date, which is up to a
#' day off the local one -- ahead of it west of UTC, behind it east.
#' `census_time` is exact either way and is the value to compare two censuses
#' on.
#'
#' @note Requires an internet connection and the `rentrez` package.  NCBI
#'   enforces rate limits (3 req/s without an API key; 10 req/s with one).
#'
#' @param max_nuccore Integer.  Maximum NCBI nucleotide IDs fetched per genus
#'   for the reverse barcode check.  Default 5000; increase for extremely
#'   sequence-rich genera if some represented species are suspected to be missed.
#' @param exclude_predicted Logical.  If \code{TRUE} (default), computationally
#'   predicted sequences (NCBI title prefix \code{"PREDICTED:"}, typically
#'   \code{XR_} and \code{XM_} RefSeq accessions) are excluded from the barcode
#'   check.  Predicted sequences are absent from curated databases (SILVA, PR2,
#'   MIDORI) used by metabarcoding labs and do not represent experimentally
#'   validated barcodes -- counting them inflates \code{has_seqs_not_in_ref} and
#'   incorrectly suppresses unreferenced-species hypotheses for those taxa.
#'   Set \code{FALSE} only if you explicitly need to count predicted sequences.
#'   Mirrors the \code{blacklist_regex = "predicted"} default in
#'   [fetch_ncbi_reference_sequences()].
#' @param on_lookup_failure \code{"warn"} (default) or \code{"error"}. What to
#'   do when NCBI could not be asked about one or more groups (a failed
#'   search, a failed summary batch, or a failed taxid resolution). Such a
#'   group is reported with \code{lookup_failed = TRUE} in the census, is
#'   never checkpointed, and contributes nothing to \code{unreferenced} --
#'   so the returned set is INCOMPLETE, not a census. \code{"warn"} names the
#'   groups in one consolidated warning and message and attaches them as
#'   \code{attr(x, "lookup_failures")}; \code{"error"} stops instead, which
#'   suits an unattended run whose downstream steps would otherwise cache a
#'   truncated set as if it were complete. Same shape as
#'   [fetch_ncbi_reference_sequences()]'s \code{on_count_failure}.
#'
#' @seealso [audit_reference_coverage()], [apply_coverage_constraints()]
#'
#' @note For a fully runnable, non-`\dontrun{}` demonstration (including how
#'   `match_obj` is derived), see `inst/example_function_inputs.R` Section 7
#'   in the package source.
#'
#' @examples
#' \dontrun{
#' # match_obj is a match object (e.g. TaxaMatch::standardize_match_data()
#' # output), NOT a length-curated reference_df -- see "Common mistake" above.
#' cov <- audit_barcode_coverage(
#'   match_obj,
#'   barcode_term = "MiFishU",
#'   target_rank  = "genus",
#'   max_date     = "2024/06/01"
#' )
#' cov$census
#' cov$unreferenced
#' }
#'
#' @importFrom cli cli_progress_bar cli_progress_update cli_progress_done
#' @importFrom dplyr bind_rows filter pull
#' @export
audit_barcode_coverage <- function(match_df,
                                   barcode_term,
                                   species_list = NULL,
                                   min_len = NULL,
                                   max_len = NULL,
                                   max_date = NULL,
                                   target_rank = "genus",
                                   cache_dir = tools::R_user_dir("TaxaLikely", "cache"),
                                   ncbi_api_key = NULL,
                                   max_nuccore = 5000L,
                                   exclude_predicted = TRUE,
                                   on_lookup_failure = c("warn", "error")) {
  .audit_barcode_coverage_impl(
    match_df = match_df, barcode_term = barcode_term, species_list = species_list,
    min_len = min_len, max_len = max_len, max_date = max_date,
    target_rank = target_rank, cache_dir = cache_dir,
    ncbi_api_key = ncbi_api_key, max_nuccore = max_nuccore,
    exclude_predicted = exclude_predicted,
    on_lookup_failure = on_lookup_failure
  )
}


# ==============================================================================
# INTERNAL HELPERS -- reverse-search audit implementation
# ==============================================================================

# Resolve NCBI taxonomy UID for a genus name. Returns NA_character_ on
# failure OR on an unresolved homonym -- a genus name is not a key, NCBI can
# hold several nodes sharing one name in unrelated lineages (confirmed live:
# `"Vertebrata"[Genus]` returns 2 ids, a red-algal genus AND the vertebrate
# clade; `"Lobophora"[Genus]` also returns 2, a moth genus and a brown
# alga), and the old `res$ids[1L]` here picked whichever NCBI listed first
# with no disambiguation. Delegates to TaxaTools::resolve_ncbi_taxid(),
# which tries `rank` first (when supplied) and then containment in
# `lineage_terms` (the caller's own known higher-rank names for `grp`, e.g.
# its family/class/phylum) -- an ambiguous or not-found result becomes
# NA_character_ either way, matching every existing caller's contract.
#' @noRd
.genus_taxid <- function(grp, rank = NULL, lineage_terms = NULL) {
  search_grp <- gsub("-", " ", grp) # handle hyphenated genera (e.g. Pseudo-nitzschia)
  failed <- FALSE
  res <- tryCatch(
    TaxaTools::resolve_ncbi_taxid(search_grp, rank = rank, lineage_terms = lineage_terms),
    error = function(e) {
      failed <<- TRUE
      list(taxid = NA_character_)
    }
  )
  # A request that could not be made is not a genus NCBI does not hold. The
  # flag rides on the NA value only when the request failed, so every caller
  # keeps its `is.na()` contract (and a resolved taxid stays a bare string)
  # while audit_barcode_coverage() can tell the two apart.
  if (failed) structure(NA_character_, lookup_failed = TRUE) else res$taxid
}

# Extract the caller's own known higher-rank lineage terms for one group --
# whatever standard rank columns (other than `target_rank` itself) the
# caller's own data already carries, e.g. family/order/class/phylum/kingdom.
# This is exactly the lineage a real homonym would disagree with, and it
# costs no extra API call: the caller already has it. Returns character(0)
# when no such column is present or the group has no matching rows -- a
# genus-taxid lookup with no lineage to check against still tries `rank`
# alone, per resolve_ncbi_taxid()'s own documented behaviour.
#' @noRd
.lineage_terms_for_group <- function(df, target_rank, grp) {
  if (!target_rank %in% names(df)) {
    return(character(0L))
  }
  rank_cols <- setdiff(
    intersect(c("kingdom", "phylum", "class", "order", "family", "genus"), names(df)),
    target_rank
  )
  if (length(rank_cols) == 0L) {
    return(character(0L))
  }
  rows <- df[!is.na(df[[target_rank]]) & df[[target_rank]] == grp, rank_cols, drop = FALSE]
  if (nrow(rows) == 0L) {
    return(character(0L))
  }
  terms <- unique(unlist(rows, use.names = FALSE))
  terms[!is.na(terms) & nzchar(trimws(terms))]
}

# "Reverse" barcode check: reverse in the sense of which direction the
# search runs, not a biology term. The naive ("forward") approach checks one
# species at a time: for each candidate species, ask NCBI "does a barcode
# sequence exist for you?" (N searches). This function instead runs ONE
# broad genus-level nuccore search (every barcode-length sequence for the
# whole genus, in one query) and then works backward from those results,
# resolving each hit's taxid to a species name to see which candidates got
# covered -- one genus-level nuccore search + batched elink to taxonomy +
# batched taxonomy summary.
#
# Replaces N per-species entrez_search calls with O(ceil(n_ids / 200)) elink
# calls regardless of how many candidate species exist.  The efficiency gain is
# largest for species-rich genera (Ulva, Chlamydomonas, Symbiodinium...).
#
# Returns list(sp_with_seqs, sp_unreferenced) where both are character vectors
# drawn from `candidates`.
#' @noRd
.reverse_barcode_check <- function(genus_uid, candidates,
                                   barcode_clause, len_range, date_clause,
                                   max_nuccore = 5000L) {
  empty <- list(
    sp_with_seqs = character(0L),
    sp_predicted_only = character(0L),
    sp_unreferenced = candidates
  )
  if (is.na(genus_uid) || length(candidates) == 0L) {
    return(.flag_failed(empty, isTRUE(attr(genus_uid, "lookup_failed"))))
  }

  # `empty` reads as "every candidate is unreferenced". That is the right
  # answer when NCBI holds no sequences for the genus and the WRONG answer
  # when NCBI could not be asked, so a failed search or a failed summary
  # batch (a silently partial sequence list) is flagged on the result.
  batch_failed <- FALSE

  # Step 1: one nuccore search for the entire genus -- no predicted filter.
  # We classify experimental vs. predicted from the Title field in Step 2,
  # so a single search covers both categories without an extra API call.
  nuc_res <- tryCatch(
    rentrez::entrez_search(config = .net_config(),
      db = "nuccore",
      term = sprintf(
        "txid%s[Organism:exp] AND %s AND %d:%d[SLEN]%s",
        genus_uid, barcode_clause,
        len_range[1L], len_range[2L], date_clause
      ),
      retmax = max_nuccore
    ),
    error = function(e) NULL
  )
  if (is.null(nuc_res)) {
    return(.flag_failed(empty, TRUE))
  }
  if (length(nuc_res$ids) == 0L) {
    return(empty)
  }
  Sys.sleep(.ncbi_delay())

  # Step 2: nuccore summaries -> {title, taxid} per record.
  # title prefix "PREDICTED:" identifies computationally-annotated sequences
  # (XR_/XM_ RefSeq accessions) that are absent from curated barcode databases.
  # taxid links each sequence record to a species without a separate elink call.
  nuc_batches <- split(nuc_res$ids, ceiling(seq_along(nuc_res$ids) / 200L))
  nuc_summ_flat <- unlist(lapply(nuc_batches, function(batch) {
    Sys.sleep(.ncbi_delay())
    s <- tryCatch(rentrez::entrez_summary(config = .net_config(), db = "nuccore", id = batch),
      error = function(e) {
        batch_failed <<- TRUE
        NULL
      }
    )
    if (is.null(s)) {
      return(list())
    }
    if (inherits(s, "esummary")) list(s) else as.list(s)
  }), recursive = FALSE)
  if (length(nuc_summ_flat) == 0L) {
    return(.flag_failed(empty, batch_failed))
  }

  titles <- vapply(
    nuc_summ_flat,
    function(s) s[["title"]] %||% NA_character_, character(1L)
  )
  taxids <- vapply(
    nuc_summ_flat,
    function(s) as.character(s[["taxid"]] %||% NA_character_),
    character(1L)
  )
  # !is.na(titles) guard: startsWith(NA, ...) returns NA, and `taxids[NA]`
  # yields a literal NA_character_ ELEMENT rather than dropping the row -- so
  # a single NCBI esummary record with no title (real, for suppressed/stub
  # accessions) put an NA id into `all_taxids`, which then failed the entire
  # 200-id taxonomy batch it landed in. That batch's tryCatch returns NULL
  # silently, so up to 200 taxids' species were reported unreferenced with no
  # warning. A record with no title is not evidence of a PREDICTED sequence.
  is_pred <- !is.na(titles) & startsWith(toupper(trimws(titles)), "PREDICTED")

  taxids_exp <- unique(taxids[!is_pred & !is.na(taxids)])
  taxids_pred <- unique(taxids[is_pred & !is.na(taxids)])
  taxids_pred_only <- setdiff(taxids_pred, taxids_exp)

  all_taxids <- unique(c(taxids_exp, taxids_pred_only))
  if (length(all_taxids) == 0L) {
    return(.flag_failed(empty, batch_failed))
  }
  Sys.sleep(.ncbi_delay())

  # Step 3: taxonomy names for relevant taxids (batched to avoid 414)
  tax_batches <- split(all_taxids, ceiling(seq_along(all_taxids) / 200L))
  tax_summ_flat <- unlist(lapply(tax_batches, function(batch) {
    Sys.sleep(.ncbi_delay())
    s <- tryCatch(rentrez::entrez_summary(config = .net_config(), db = "taxonomy", id = batch),
      error = function(e) {
        batch_failed <<- TRUE
        NULL
      }
    )
    if (is.null(s)) {
      return(list())
    }
    if (inherits(s, "esummary")) list(s) else as.list(s)
  }), recursive = FALSE)

  .sp_names <- function(taxid_vec, summ_list) {
    uid_map <- vapply(
      summ_list, function(s) as.character(s[["uid"]] %||% NA),
      character(1L)
    )
    nms <- vapply(summ_list, function(s) {
      if (!is.null(s[["rank"]]) && s[["rank"]] == "species") {
        s[["scientificname"]]
      } else {
        NA_character_
      }
    }, character(1L))
    matched <- nms[uid_map %in% taxid_vec]
    raw <- .first_two_words(unique(matched[!is.na(matched)]))
    raw[TaxaTools::is_plausible_binomial(raw)]
  }

  sp_exp <- .sp_names(taxids_exp, tax_summ_flat)
  sp_pred_only <- setdiff(.sp_names(taxids_pred_only, tax_summ_flat), sp_exp)

  .flag_failed(list(
    sp_with_seqs      = intersect(candidates, sp_exp),
    sp_predicted_only = intersect(candidates, sp_pred_only),
    sp_unreferenced   = setdiff(candidates, union(sp_exp, sp_pred_only))
  ), batch_failed)
}

# Enumerate species under a genus via NCBI taxonomy subtree.
#' @noRd
.ncbi_species_enumerate <- function(genus_uid, grp = NA_character_, warn_on_error = TRUE) {
  if (is.na(genus_uid)) {
    return(.flag_failed(character(0L), isTRUE(attr(genus_uid, "lookup_failed"))))
  }
  # A failed search, or a failed summary batch (which would otherwise leave a
  # silently TRUNCATED species list), is reported on the value as
  # attr "lookup_failed" so the census can refuse to treat it as an answer.
  batch_failed <- FALSE
  out <- tryCatch(
    {
      sp_res <- rentrez::entrez_search(config = .net_config(),
        db     = "taxonomy",
        term   = sprintf("txid%s[Subtree] AND species[Rank]", genus_uid),
        retmax = 10000L
      )
      if (length(sp_res$ids) == 0L) {
        character(0L)
      } else {
        Sys.sleep(.ncbi_delay())
        batches <- split(sp_res$ids, ceiling(seq_along(sp_res$ids) / 200L))
        sp_flat <- unlist(lapply(batches, function(b) {
          Sys.sleep(.ncbi_delay())
          s <- tryCatch(rentrez::entrez_summary(config = .net_config(), db = "taxonomy", id = b),
            error = function(e) {
              batch_failed <<- TRUE
              NULL
            }
          )
          if (is.null(s)) {
            return(list())
          }
          if (inherits(s, "esummary")) list(s) else as.list(s)
        }), recursive = FALSE)
        raw <- vapply(sp_flat, `[[`, character(1L), "scientificname")
        raw <- .first_two_words(unique(raw[!is.na(raw)]))
        raw[TaxaTools::is_plausible_binomial(raw)]
      }
    },
    error = function(e) {
      batch_failed <<- TRUE
      if (warn_on_error) {
        warning(sprintf(
          "NCBI taxonomy query failed for '%s': %s",
          grp, conditionMessage(e)
        ))
      }
      character(0L)
    }
  )
  .flag_failed(out, batch_failed)
}

# Attach attr "lookup_failed" only when a request failed, so an answered value
# stays a plain vector/list and `isTRUE(attr(x, "lookup_failed"))` reads both.
#' @noRd
.flag_failed <- function(x, failed) {
  if (isTRUE(failed)) attr(x, "lookup_failed") <- TRUE
  x
}

# Per-genus inner loop body for audit_barcode_coverage(): species enumeration
# (NCBI taxonomy subtree) + reverse barcode check + record assembly. Returns
# a census record list.
#' @noRd
.audit_one_genus_reverse <- function(grp, match_df, target_rank,
                                     species_list,
                                     barcode_clause, len_range, date_clause,
                                     max_nuccore, exclude_predicted = TRUE) {
  rec <- list(
    group = grp, total = NA_integer_, in_reference = NA_integer_,
    has_seqs_not_in_ref = NA_integer_, unreferenced_count = NA_integer_,
    unreferenced_names = character(0L), lookup_failed = FALSE
  )

  # Reference skip-list
  ref_sp <- tryCatch(
    {
      x <- match_df |>
        dplyr::filter(.data[[target_rank]] == grp) |>
        dplyr::pull(species) |>
        unique()
      .first_two_words(x[TaxaTools::is_plausible_binomial(x)])
    },
    error = function(e) character(0L)
  )

  # Get NCBI genus UID (needed for reverse barcode check in all paths).
  # lineage_terms comes from match_df's own declared taxonomy for this
  # group -- whatever the caller already knows about it -- so a name
  # colliding with an unrelated NCBI lineage doesn't get silently resolved
  # to the wrong one (see .genus_taxid()'s own header comment).
  lineage_terms <- .lineage_terms_for_group(match_df, target_rank, grp)
  genus_uid <- .genus_taxid(grp, rank = target_rank, lineage_terms = lineage_terms)
  Sys.sleep(.ncbi_delay())

  # Species enumeration
  all_sp <- character(0L)

  # 1. User-supplied list takes priority
  if (!is.null(species_list)) {
    all_sp <- species_list[startsWith(species_list, paste0(grp, " "))]
  }

  # 2. Primary source: NCBI taxonomy subtree. Warns on failure -- this is the
  # only species-enumeration source, so a query failure here is worth
  # surfacing to the caller.
  if (length(all_sp) == 0L) {
    all_sp <- .ncbi_species_enumerate(genus_uid, grp = grp, warn_on_error = TRUE)
  }

  if (length(all_sp) == 0L) {
    # NA record; the caller will not checkpoint it. Distinguish "NCBI holds
    # no species for this genus" from "NCBI could not be asked".
    rec$lookup_failed <- isTRUE(attr(genus_uid, "lookup_failed")) ||
      isTRUE(attr(all_sp, "lookup_failed"))
    return(rec)
  }

  candidates <- setdiff(all_sp, ref_sp)
  message(sprintf(
    "  '%s': %d described, %d in ref, %d candidates",
    grp, length(all_sp), length(ref_sp), length(candidates)
  ))

  # Reverse barcode check
  bc <- .reverse_barcode_check(
    genus_uid, candidates, barcode_clause,
    len_range, date_clause, max_nuccore
  )

  # When exclude_predicted = TRUE (default), predicted-only species have no
  # experimentally-validated barcode and are treated as unreferenced for the
  # purpose of hypothesis expansion -- they can appear as candidates because
  # they are absent from curated BLAST databases.  When FALSE, they are
  # counted as has_seqs_not_in_ref (suppressed from expansion).
  if (exclude_predicted) {
    unreferenced_names <- c(bc$sp_unreferenced, bc$sp_predicted_only)
  } else {
    unreferenced_names <- bc$sp_unreferenced
  }

  list(
    group = grp,
    total = length(all_sp),
    in_reference = length(ref_sp),
    has_seqs_not_in_ref = length(bc$sp_with_seqs) +
      if (!exclude_predicted) length(bc$sp_predicted_only) else 0L,
    has_predicted_only = length(bc$sp_predicted_only),
    predicted_only_names = bc$sp_predicted_only,
    unreferenced_count = length(unreferenced_names),
    unreferenced_names = unreferenced_names,
    lookup_failed = isTRUE(attr(genus_uid, "lookup_failed")) ||
      isTRUE(attr(all_sp, "lookup_failed")) || isTRUE(attr(bc, "lookup_failed"))
  )
}


# Shared scaffolding for audit_barcode_coverage().
# Handles validation, checkpoint, progress bar, and output assembly. Split
# out from audit_barcode_coverage() itself so the exported function's body
# stays a thin, readable pass-through of its own documented arguments.
#' @noRd
.audit_barcode_coverage_impl <- function(match_df, barcode_term, species_list,
                                         min_len, max_len, max_date,
                                         target_rank, cache_dir, ncbi_api_key,
                                         max_nuccore,
                                         exclude_predicted = TRUE,
                                         on_lookup_failure = c("warn", "error")) {
  on_lookup_failure <- match.arg(on_lookup_failure)
  # ---- Input validation ------------------------------------------------------
  if (!is.data.frame(match_df)) {
    stop("match_df must be a data frame")
  }
  if (!is.character(barcode_term) || length(barcode_term) == 0L ||
    any(is.na(barcode_term)) || any(!nzchar(trimws(barcode_term)))) {
    stop("barcode_term must be a non-empty character vector with no NA values")
  }
  if (!is.null(max_date)) {
    if (!is.character(max_date) || length(max_date) != 1L || is.na(max_date)) {
      stop("max_date must be a single character string or NULL")
    }
    if (!grepl("^\\d{4}(/\\d{2}(/\\d{2})?)?$", trimws(max_date))) {
      stop("max_date must be in YYYY, YYYY/MM, or YYYY/MM/DD format")
    }
  }
  if (!is.null(species_list)) {
    if (!is.character(species_list) || length(species_list) == 0L) {
      stop("species_list must be a character vector or NULL")
    }
    # Truncate to "Genus species" first, then check plausibility on the
    # truncated result -- matches every other is_plausible_binomial() call
    # site in this file (.reverse_barcode_check()'s .sp_names(),
    # .ncbi_species_enumerate(), .audit_one_genus_reverse()'s ref_sp), which
    # all check the already-truncated form rather than the raw string. A
    # single trimws() up front (not one before AND one after truncation).
    species_list <- .first_two_words(trimws(species_list))
    species_list <- unique(species_list[TaxaTools::is_plausible_binomial(species_list)])
  }
  if (!requireNamespace("rentrez", quietly = TRUE)) {
    stop("Package 'rentrez' is required. Install with: install.packages('rentrez')")
  }

  names(match_df) <- tolower(names(match_df))
  target_rank <- tolower(target_rank)
  if (!target_rank %in% names(match_df)) {
    stop(sprintf("Column '%s' not found in match_df", target_rank))
  }
  if (!"species" %in% names(match_df)) {
    stop("Column 'species' not found in match_df")
  }

  if (!is.null(ncbi_api_key)) rentrez::set_entrez_key(ncbi_api_key)

  len_range <- TaxaTools::resolve_barcode_lengths(barcode_term, min_len, max_len)
  term_label <- paste(barcode_term, collapse = "/")
  # Lengths resolve from the caller's own term (a primer variant carries the
  # tighter, correct window), but the SEARCH must target the marker: a query
  # for "COI-Folmer[All Fields]" matches no GenBank record at all, and this
  # function would then report every species as having no barcode -- silently,
  # since "no sequences" is a legitimate result here, not an error. That
  # inflates `unreferenced` and feeds apply_coverage_constraints() a fiction.
  search_term <- TaxaTools::resolve_barcode_marker(barcode_term)
  barcode_clause <- if (length(search_term) == 1L) {
    sprintf("%s[All Fields]", search_term)
  } else {
    sprintf("(%s)", paste(sprintf("%s[All Fields]", search_term), collapse = " OR "))
  }
  # 1900 as the lower bound is a "no meaningful floor" sentinel (predates
  # GenBank's own 1982 founding), matching fetch.R's .build_search_term()
  # min_date default of "1900/01/01" -- this function has no min_date
  # argument of its own, so it always uses the same sentinel rather than an
  # arbitrary literal that could silently exclude a genuinely early record.
  date_clause <- if (!is.null(max_date)) {
    sprintf(" AND (1900/01/01[PDAT] : %s[PDAT])", trimws(max_date))
  } else {
    ""
  }

  genera <- unique(stats::na.omit(match_df[[target_rank]]))
  genera <- genera[nchar(trimws(genera)) > 0L]
  if (length(genera) == 0L) {
    warning(sprintf("No valid groups in column '%s'. Census skipped.", target_rank))
    empty <- list(
      census = data.frame(
        group = character(), total = integer(),
        in_reference = integer(), has_seqs_not_in_ref = integer(),
        unreferenced = integer(), is_complete = logical(),
        stringsAsFactors = FALSE
      ),
      unreferenced = character(0L)
    )
    # Every return path carries the stamp. Nothing was queried here, so the
    # oldest contributing time is NA rather than "now".
    return(.stamp_census(empty, oldest = .POSIXct(NA_real_), resumed = FALSE))
  }

  # ---- Checkpoint --------------------------------------------------------------
  checkpoint_path <- NULL
  prior_census <- list()
  if (!is.null(cache_dir)) {
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    checkpoint_path <- .coverage_checkpoint_path(genera, barcode_term, len_range,
      max_date, target_rank, cache_dir,
      exclude_predicted = exclude_predicted
    )
    if (file.exists(checkpoint_path)) {
      prior_census <- readRDS(checkpoint_path)
      n_done <- sum(genera %in% names(prior_census))
      message(sprintf(
        "  Resuming: %d/%d %s(s) done.",
        n_done, length(genera), target_rank
      ))
    }
  }

  t_start <- proc.time()[["elapsed"]]
  message(sprintf(
    "Auditing %d %s(s) (barcode: '%s', length: %d-%d bp)...",
    length(genera), target_rank, term_label,
    len_range[1L], len_range[2L]
  ))

  # ---- Per-genus loop --------------------------------------------------------
  full_census <- vector("list", length(genera))
  names(full_census) <- genera
  any_resumed <- FALSE

  pb <- cli::cli_progress_bar("Auditing genera", total = length(genera))

  for (i in seq_along(genera)) {
    cli::cli_progress_update(id = pb)
    grp <- genera[i]

    if (grp %in% names(prior_census)) {
      full_census[[i]] <- prior_census[[grp]]
      any_resumed <- TRUE
      next
    }

    rec <- .audit_one_genus_reverse(
      grp = grp, match_df = match_df, target_rank = target_rank,
      species_list = species_list,
      barcode_clause = barcode_clause, len_range = len_range,
      date_clause = date_clause, max_nuccore = max_nuccore,
      exclude_predicted = exclude_predicted
    )

    # Stamped before checkpointing, so a resumed record carries the time ITS
    # query ran rather than the time the audit later finished.
    rec$queried_at <- Sys.time()
    full_census[[i]] <- rec

    # Only checkpoint complete (non-NA) records the service actually answered
    # -- a record built on a failed request would otherwise be served as an
    # answer on every resumed run.
    if (!is.na(rec$total) && !isTRUE(rec$lookup_failed) && !is.null(checkpoint_path)) {
      prior_census[[grp]] <- rec
      saveRDS(prior_census, checkpoint_path)
    }

    if (i < length(genera)) Sys.sleep(.ncbi_delay())
  }
  cli::cli_progress_done(id = pb)

  elapsed <- proc.time()[["elapsed"]] - t_start
  message(sprintf("Completed in %.1f min.", elapsed / 60))

  if (!is.null(checkpoint_path) && file.exists(checkpoint_path)) {
    file.remove(checkpoint_path)
  }

  # ---- Assemble output -------------------------------------------------------
  census_df <- dplyr::bind_rows(lapply(full_census, function(x) {
    data.frame(
      group = x$group,
      total = x$total,
      in_reference = x$in_reference,
      has_seqs_not_in_ref = x$has_seqs_not_in_ref,
      has_predicted_only = x$has_predicted_only %||% NA_integer_,
      unreferenced = x$unreferenced_count,
      is_complete = !isTRUE(x$lookup_failed) &&
        !is.na(x$has_seqs_not_in_ref) &&
        !is.na(x$unreferenced_count) &&
        x$has_seqs_not_in_ref == 0L &&
        x$unreferenced_count == 0L,
      lookup_failed = isTRUE(x$lookup_failed),
      stringsAsFactors = FALSE
    )
  }))

  # A genus whose NCBI lookup failed contributes nothing to `unreferenced`
  # (or, had the reverse barcode check failed silently, every candidate):
  # either way the set is not an answer. Name them, every time, so a caller
  # never caches a partial result as a complete one.
  failed_groups <- census_df$group[census_df$lookup_failed]
  answered <- full_census[!vapply(full_census, function(x) isTRUE(x$lookup_failed), logical(1L))]
  all_unreferenced <- unlist(lapply(answered, `[[`, "unreferenced_names"))
  all_unreferenced <- all_unreferenced[!is.na(all_unreferenced) &
    nchar(all_unreferenced) > 0L]
  names(all_unreferenced) <- NULL
  out <- list(census = census_df, unreferenced = all_unreferenced)
  attr(out, "lookup_failures") <- failed_groups
  # When this census was taken, because it is not reproducible from its own
  # inputs. Every group's totals come from a live NCBI query, so the same
  # arguments on a different day can return different numbers -- observed on a
  # 12S run where three genera's totals moved (one genus 87 -> 88, another
  # 1 -> 2) with no change to the call, which was enough to move one export
  # row's primary taxon. Without a date on the result, a reader comparing two
  # runs cannot tell a drifted backbone from a changed argument. The resume
  # checkpoint is deleted on clean completion, so it cannot answer this either.
  # The age of the OLDEST contributing query, not of the finish: a resumed
  # audit reuses groups counted days or weeks earlier, and a finish stamp
  # alone hides exactly the drift it exists to expose. If ANY contributing
  # record has no queried_at -- a checkpoint written before the field existed
  # -- the oldest is UNKNOWN, not the oldest of those that happen to carry
  # one, because the unstamped record could be the older.
  q_num <- vapply(full_census, function(r) {
    if (is.null(r$queried_at)) NA_real_ else as.numeric(r$queried_at)
  }, numeric(1L))
  n_unstamped <- sum(is.na(q_num))
  if (n_unstamped > 0L) {
    oldest_q <- .POSIXct(NA_real_)
    warning(sprintf(paste0(
      "audit_barcode_coverage: %d of %d group(s) came from a checkpoint ",
      "written before per-group query times were recorded, so the age of ",
      "this census is UNKNOWN: attr(x, 'census_oldest_query_time') is NA. ",
      "Delete the checkpoint and re-run for a census whose age is known."
    ), n_unstamped, length(q_num)), call. = FALSE)
  } else {
    oldest_q <- .POSIXct(min(q_num))
  }
  out <- .stamp_census(out, oldest = oldest_q,
                       resumed = isTRUE(any_resumed) || n_unstamped > 0L)
  if (length(failed_groups) > 0L) {
    msg <- sprintf(
      "audit_barcode_coverage: NCBI lookup FAILED for %d of %d %s(s) (%s%s). Their species are absent from $unreferenced, so this result is INCOMPLETE and must not be cached or treated as a census; re-run once NCBI answers (failed groups are not checkpointed). attr(x, \"lookup_failures\") names them.",
      length(failed_groups), nrow(census_df), target_rank,
      paste(utils::head(failed_groups, 8L), collapse = ", "),
      if (length(failed_groups) > 8L) ", ..." else ""
    )
    message(msg)
    if (identical(on_lookup_failure, "error")) stop(msg, call. = FALSE)
    warning(msg, call. = FALSE)
  }
  out
}


# ==============================================================================
# audit_acoustic_coverage()
# ==============================================================================

#' Audit Acoustic Reference Coverage for a Species List
#'
#' Checks which plausible species at a site are absent from an acoustic
#' classifier's known species list (e.g., BirdNET's built-in list or a
#' custom Xeno-canto model).  A species absent from the reference can never
#' appear as a scored candidate -- it is an **unreferenced species** in the
#' acoustic context.
#'
#' This is the acoustic analog of [audit_barcode_coverage()], but far simpler:
#' no NCBI API calls are needed.  Coverage is determined by a plain set
#' membership check against `reference_species`.
#'
#' @section Scope:
#' Designed for acoustic (bird sound) and image (camera trap) data where the
#' classifier has a fixed known species list.  For DNA eDNA data, use
#' [audit_barcode_coverage()] instead (barcode sequence availability in NCBI
#' is the relevant coverage concept, not presence in a classifier list).
#'
#' @param plausible_species Character vector. Species expected to occur at the
#'   sampling site (e.g., from an LLM call, GBIF query, or expert list).
#'   Should be binomial scientific names.
#' @param reference_species Character vector. Species in the classifier's known
#'   list (e.g., the BirdNET species list, or the set of species used to train
#'   a custom Xeno-canto model).  Names are matched case-insensitively after
#'   trimming whitespace.
#' @param match_df Data frame or `NULL`. Optional.  If supplied, species already
#'   present in the match data (i.e., confirmed candidates from the classifier)
#'   are annotated as `in_match_data = TRUE` in the census output.  Use
#'   `TaxaMatch::standardize_match_data()` output or raw
#'   `TaxaMatch::read_birdnet_output()` output.
#'   The species column is auto-detected from `"species"` or `"taxon_name"`.
#'   Default `NULL`.
#' @param xc_recordings Logical. If `TRUE`, queries the Xeno-canto v3 API for
#'   the number of recordings available for each species in `plausible_species`
#'   and adds an `n_recordings` column to the census. Requires an internet
#'   connection, a registered Xeno-canto API key set via the `XC_API_KEY`
#'   environment variable (register at xeno-canto.org/explore/api), and adds
#'   approximately 1 second per species. Default `FALSE`.
#'
#' @return A named list with two components:
#'   \describe{
#'     \item{`census`}{Data frame with one row per entry in `plausible_species`:
#'       \describe{
#'         \item{`species`}{Species name (from `plausible_species`).}
#'         \item{`in_reference`}{Logical. `TRUE` if the species is in
#'           `reference_species`.}
#'         \item{`unreferenced`}{Logical. `TRUE` if the species is absent from
#'           `reference_species` (can never appear as a candidate detection).}
#'         \item{`in_match_data`}{Logical.  `TRUE` if the species appeared in
#'           `match_df`.  `NA` when `match_df = NULL`.}
#'         \item{`n_recordings`}{Integer. Number of Xeno-canto recordings for
#'           the species. `NA` when `xc_recordings = FALSE` or the query fails.
#'           Even a species present in the BirdNET list may be poorly classified
#'           if it has very few training recordings.}
#'       }}
#'     \item{`unreferenced`}{Character vector of species names absent from
#'       `reference_species`.  Reshape into
#'       [expand_unreferenced_hypotheses()]'s `unreferenced_df` to build H2
#'       hypotheses for these species.}
#'   }
#'
#' @seealso [audit_barcode_coverage()], [apply_coverage_constraints()]
#'
#' @examples
#' plausible <- c(
#'   "Turdus migratorius", "Setophaga petechia",
#'   "Limosa fedoa", "Selasphorus calliope"
#' )
#' birdnet_list <- c(
#'   "Turdus migratorius", "Setophaga petechia",
#'   "Turdus merula", "Corvus brachyrhynchos"
#' )
#'
#' result <- audit_acoustic_coverage(plausible, birdnet_list)
#' result$census
#' result$unreferenced # c("Limosa fedoa", "Selasphorus calliope")
#'
#' @export
audit_acoustic_coverage <- function(plausible_species,
                                    reference_species,
                                    match_df = NULL,
                                    xc_recordings = FALSE) {
  # ---- validate inputs -------------------------------------------------------
  if (!is.character(plausible_species) || length(plausible_species) == 0L) {
    stop("audit_acoustic_coverage: 'plausible_species' must be a non-empty character vector.",
      call. = FALSE
    )
  }
  if (!is.character(reference_species) || length(reference_species) == 0L) {
    stop("audit_acoustic_coverage: 'reference_species' must be a non-empty character vector.",
      call. = FALSE
    )
  }
  if (!is.logical(xc_recordings) || length(xc_recordings) != 1L || is.na(xc_recordings)) {
    stop("audit_acoustic_coverage: 'xc_recordings' must be TRUE or FALSE.", call. = FALSE)
  }

  # ---- normalise for matching (trim + lowercase) -----------------------------
  plausible_norm <- trimws(plausible_species)
  reference_norm <- trimws(tolower(reference_species))

  in_ref <- tolower(plausible_norm) %in% reference_norm

  # ---- match_df annotation ---------------------------------------------------
  in_match <- rep(NA, length(plausible_norm))
  if (!is.null(match_df)) {
    if (!is.data.frame(match_df)) {
      stop("audit_acoustic_coverage: 'match_df' must be a data frame or NULL.",
        call. = FALSE
      )
    }
    sp_col <- if ("taxon_name" %in% names(match_df)) {
      "taxon_name"
    } else if ("species" %in% names(match_df)) {
      "species"
    } else {
      NULL
    }
    if (is.null(sp_col)) {
      warning("audit_acoustic_coverage: 'match_df' has no 'taxon_name' or 'species' ",
        "column -- 'in_match_data' will be NA.",
        call. = FALSE
      )
    } else {
      match_sp <- trimws(tolower(unique(match_df[[sp_col]])))
      in_match <- as.logical(tolower(plausible_norm) %in% match_sp)
    }
  }

  # ---- Xeno-canto recording counts (optional) --------------------------------
  n_rec <- rep(NA_integer_, length(plausible_norm))
  if (xc_recordings) {
    message(sprintf(
      "audit_acoustic_coverage: querying Xeno-canto for %d species (1s per query)...",
      length(plausible_norm)
    ))
    for (i in seq_along(plausible_norm)) {
      n_rec[[i]] <- .xc_recording_count(plausible_norm[[i]])
      Sys.sleep(1)
    }
  }

  # ---- build census data frame -----------------------------------------------
  census_df <- data.frame(
    species = plausible_norm,
    in_reference = in_ref,
    unreferenced = !in_ref,
    in_match_data = in_match,
    n_recordings = n_rec,
    stringsAsFactors = FALSE
  )

  unreferenced_sp <- plausible_norm[!in_ref]

  n_plausible <- length(plausible_norm)
  n_in_ref <- sum(in_ref)
  n_unreferenced <- sum(!in_ref)

  message(sprintf(
    paste0(
      "audit_acoustic_coverage: %d plausible species checked; ",
      "%d in reference (%.0f%%), %d unreferenced."
    ),
    n_plausible, n_in_ref,
    100 * n_in_ref / n_plausible,
    n_unreferenced
  ))

  list(census = census_df, unreferenced = unreferenced_sp)
}


#' Apply taxonomic completeness constraints to likelihood results
#'
#' Suppresses or relabels the `"unreferenced_species"` hypothesis for genera
#' confirmed to be fully sampled in the reference database.  If a genus has
#' no unsampled species, a new undescribed species from that genus is
#' impossible -- so the `"unreferenced_species"` likelihood should either be
#' zeroed (hard constraint) or relabeled to capture the alternative biology.
#'
#' **Behaviour modes** (controlled by `constraint_behavior`):
#'
#' - `"relabel"` (default): `hypothesis_type` is changed from
#'   `"unreferenced_species"` to `"unresolved_species"`; the likelihoods are
#'   left as they are.  The row's weight is not removed here but MOVED later:
#'   `TaxaAssign::compute_posterior()` passes a relabeled row's posterior to
#'   the genus's referenced species in the same observation, in proportion to
#'   their own posteriors, so the genus keeps exactly the mass it had and
#'   only its split among the referenced species changes.  That is the
#'   elimination the census licenses: a genus every one of whose species is
#'   referenced has no unsequenced congener for this row to stand for, so
#'   what the sequence attributes to "an unsequenced member of this genus"
#'   belongs to its sequenced members.  Moving the weight (rather than
#'   zeroing it here) keeps it inside the genus: zeroing the likelihood and
#'   renormalising over every hypothesis would hand the placeholder's share
#'   to the OTHER genera and families in the observation as well.  (Grass
#'   carp, *Ctenopharyngodon idella*, at Great Lakes: the placeholder held
#'   0.51 of the posterior against the species' 0.41; moved, the species
#'   holds 0.93 and resolves; zeroed, it held 0.85 and the call fell to the
#'   family.)  The posterior step needs the `constraint_applied` column this
#'   function adds and a `genus` column (or a species binomial) on the rows;
#'   a consensus run on these likelihoods WITHOUT that step sees the
#'   placeholder at its full weight.  Ambiguity AMONG
#'   the referenced species is carried by their own rows and by the
#'   consensus's rank walk, not by this placeholder.
#'
#' - `"zero"`: `score_likelihood`, `score_likelihood_mean` and
#'   `score_likelihood_sd` are multiplied by `penalty_factor` (default
#'   0.0 = hard zero) and the `hypothesis_type` is left as it was.  The
#'   placeholder's share is then renormalised over every hypothesis in the
#'   observation, inside and outside the genus.  The SD is scaled too so the
#'   Monte Carlo path of `TaxaAssign::compute_posterior()` honours the zero
#'   (a zero mean with a positive SD still draws positive likelihoods).
#'   Either way, see the "Census confidence" section below: the
#'   census is an NCBI-query estimate, and a lookup that FAILED is reported
#'   as `lookup_failed`/incomplete (never complete), so a failure can only
#'   leave a placeholder in play, never remove a real one.
#'
#' @section Census confidence:
#' `census_result$status` (built from `audit_barcode_coverage()`'s
#' `is_complete`) reflects what an NCBI taxonomy-tree query returned for the
#' genus, not a verified, ground-truth-complete species enumeration.  A
#' genus can look "complete" because of a query gap rather than genuine
#' completeness -- e.g. a recently described species not yet indexed in NCBI
#' taxonomy, an unresolved synonym, or a taxonomic renaming the query missed
#' (`audit_barcode_coverage()`'s own docs already note the `species_list`
#' parameter exists specifically to supply a more complete enumeration, e.g.
#' from FishBase, when this is a concern). `constraint_behavior = "zero"`
#' treats `status == "complete"` as certain and permanently discards the
#' `"unreferenced_species"` hypothesis for that genus -- a genuinely novel
#' detection in a falsely-"complete" genus is then deterministically
#' misassigned, with no way for downstream evidence to recover it. `"relabel"`
#' (the default) is deliberately conservative instead: it never destroys
#' likelihood mass, only changes how the hypothesis is labeled, so a
#' mistaken census can, at worst, cost genus-level resolution rather than
#' create a wrong answer with no exit.
#'
#' @param likelihood_df Data frame returned by [evaluate_likelihoods()].
#' @param census_result Data frame with columns `taxon_name` (the group name,
#'   e.g. genus label), `rank` (e.g. `"genus"`), and `status` (`"complete"` or
#'   `"closed"` for fully-sampled groups; any other value leaves the
#'   hypothesis untouched).
#'
#'   To build this from `audit_barcode_coverage()`:
#'   ```r
#'   cov <- audit_barcode_coverage(match_df, barcode_term = "12S", target_rank = "genus")
#'   census_result <- dplyr::mutate(
#'     cov$census,
#'     taxon_name = group,
#'     rank       = "genus",
#'     status     = ifelse(is_complete, "complete", "incomplete")
#'   )
#'   ```
#'
#' @param penalty_factor Numeric in \[0, 1\] (default `0.0`).  Multiplier
#'   applied to `score_likelihood`, `score_likelihood_mean` and
#'   `score_likelihood_sd` for constrained hypotheses when
#'   `constraint_behavior = "zero"`.  Ignored when
#'   `constraint_behavior = "relabel"` (the default), whose weight is moved
#'   at posterior time instead.
#' @param constraint_behavior Character scalar: `"relabel"` (default) or
#'   `"zero"`.  See Details above and "Census confidence" below.
#'
#' @return `likelihood_df` with an added `constraint_applied` column and
#'   updated likelihood and/or `hypothesis_type` columns:
#'   \describe{
#'     \item{`"zero"` mode}{`score_likelihood`, `score_likelihood_mean` and
#'       `score_likelihood_sd` multiplied by `penalty_factor`;
#'       `constraint_applied` set to `"census_closed_genus"`.}
#'     \item{`"relabel"` mode}{`hypothesis_type` changed to
#'       `"unresolved_species"`, likelihoods unchanged, `constraint_applied`
#'       set to `"census_closed_genus_relabeled"` -- the marker
#'       `TaxaAssign::compute_posterior()` reads to move the row's posterior
#'       onto the genus's referenced species.}
#'   }
#'   Rows not meeting the constraint have `constraint_applied = NA`.
#'
#' @seealso [audit_barcode_coverage()], [audit_reference_coverage()],
#'   [evaluate_likelihoods()]
#'
#' @note For a fully runnable, non-`\dontrun{}` demonstration (including how
#'   `result`/`cov` are derived), see `inst/example_function_inputs.R`
#'   Section 7 in the package source.
#'
#' @examples
#' \dontrun{
#' constrained <- apply_coverage_constraints(
#'   result$likelihoods,
#'   census_result = cov
#' )
#' table(constrained$constraint_applied, useNA = "ifany")
#' }
#'
#' @importFrom dplyr bind_rows filter left_join mutate select
#' @export
apply_coverage_constraints <- function(likelihood_df,
                                       census_result,
                                       penalty_factor = 0.0,
                                       constraint_behavior = c("relabel", "zero")) {
  constraint_behavior <- match.arg(constraint_behavior)

  if (!is.data.frame(likelihood_df)) {
    stop("likelihood_df must be a data frame")
  }
  if (!is.data.frame(census_result)) {
    stop("census_result must be a data frame -- see ?apply_coverage_constraints for format")
  }
  needed <- c("taxon_name", "rank", "status")
  missing_cols <- setdiff(needed, names(census_result))
  if (length(missing_cols) > 0L) {
    stop(sprintf(
      "census_result is missing required columns: %s",
      paste(missing_cols, collapse = ", ")
    ))
  }
  if (!is.numeric(penalty_factor) || length(penalty_factor) != 1L ||
    is.na(penalty_factor) || penalty_factor < 0 || penalty_factor > 1) {
    stop("penalty_factor must be a single numeric value in [0, 1]")
  }

  needed_lik <- c(
    "hypothesis_type", "taxon_name", "taxon_name_rank",
    "score_likelihood", "score_likelihood_mean"
  )
  missing_lik <- setdiff(needed_lik, names(likelihood_df))
  if (length(missing_lik) > 0L) {
    stop(sprintf(
      "likelihood_df is missing required columns: %s",
      paste(missing_lik, collapse = ", ")
    ))
  }

  cen_clean <- census_result |>
    dplyr::mutate(
      join_name   = tolower(taxon_name),
      join_rank   = tolower(rank),
      join_status = tolower(status)
    ) |>
    dplyr::select(join_name, join_rank, join_status)

  inf_clean <- likelihood_df |>
    dplyr::mutate(
      join_name = tolower(taxon_name),
      join_rank = tolower(taxon_name_rank)
    )

  merged <- dplyr::left_join(inf_clean, cen_clean,
    by = c("join_name", "join_rank")
  )

  if (constraint_behavior == "relabel") {
    # The relabeled row keeps its place in the table and its likelihood. Its
    # weight is MOVED, not removed, at posterior time: compute_posterior()
    # reads constraint_applied and passes the row's posterior to the genus's
    # referenced species in the observation, so the genus keeps its mass and
    # only the split changes (the elimination the census licenses). Zeroing
    # the likelihood here instead renormalised the share over every
    # hypothesis in the observation and took it OUT of the genus
    # (Ctenopharyngodon idella at Great Lakes: genus 0.925 -> 0.848, species
    # 0.85 < 0.90, the call fell to the family).
    result <- merged |>
      dplyr::mutate(
        is_forbidden = hypothesis_type == "unreferenced_species" &
          !is.na(join_status) & join_status %in% c("complete", "closed"),
        hypothesis_type = ifelse(is_forbidden, "unresolved_species", hypothesis_type),
        constraint_applied = ifelse(is_forbidden,
          "census_closed_genus_relabeled", NA_character_
        )
      ) |>
      dplyr::select(-join_name, -join_rank, -join_status, -is_forbidden)
  } else {
    result <- merged |>
      dplyr::mutate(
        is_forbidden = hypothesis_type == "unreferenced_species" &
          !is.na(join_status) & join_status %in% c("complete", "closed"),
        score_likelihood = ifelse(is_forbidden,
          score_likelihood * penalty_factor,
          score_likelihood
        ),
        score_likelihood_mean = ifelse(is_forbidden,
          score_likelihood_mean * penalty_factor,
          score_likelihood_mean
        ),
        # The SD too: a zero mean with a positive SD still draws positive
        # likelihoods on compute_posterior()'s truncated-normal path, so the
        # Monte Carlo posterior_mean would ignore the zero the point estimate
        # honours.
        score_likelihood_sd = if ("score_likelihood_sd" %in% names(merged)) {
          ifelse(is_forbidden, score_likelihood_sd * penalty_factor, score_likelihood_sd)
        } else {
          NULL
        },
        constraint_applied = ifelse(is_forbidden,
          "census_closed_genus", NA_character_
        )
      ) |>
      dplyr::select(-join_name, -join_rank, -join_status, -is_forbidden)
  }

  result
}


# ==============================================================================
# .xc_recordings_raw() / .xc_recording_count() / .xc_recording_locations()
# -- internal helpers
# ==============================================================================

#' Query Xeno-canto v3 API and return the raw parsed response body
#'
#' Shared HTTP call behind \code{.xc_recording_count()} (reads
#' \code{numRecordings}) and \code{.xc_recording_locations()} (reads the
#' \code{recordings} array's \code{lat}/\code{lng}/\code{cnt} fields) --
#' extracted so the per-recording location fields the v3 API already returns
#' aren't fetched and then silently discarded a second time. Returns the
#' parsed JSON body (a list), or \code{NULL} on any failure (missing
#' \code{httr2}, missing \code{XC_API_KEY}, non-200 response, or unparseable
#' body). Xeno-canto v3 requires an application-scoped API key (register at
#' xeno-canto.org/explore/api) via the \code{XC_API_KEY} environment variable,
#' and tag-based query syntax (\code{gen:Genus sp:species type:call}) rather
#' than v2's free-text query. Xeno-canto's v2 endpoint
#' (\code{api/2/recordings}) is fully removed (404 unconditionally).
#' @noRd
.xc_recordings_raw <- function(species_name) {
  if (!requireNamespace("httr2", quietly = TRUE)) {
    warning(
      ".xc_recordings_raw: 'httr2' is required for Xeno-canto queries. ",
      "Install with: install.packages('httr2')",
      call. = FALSE
    )
    return(NULL)
  }

  xc_key <- Sys.getenv("XC_API_KEY")
  if (!nzchar(xc_key)) {
    warning(
      ".xc_recordings_raw: Xeno-canto v3 requires a registered API key. ",
      "Register at xeno-canto.org/explore/api and set ",
      "Sys.setenv(XC_API_KEY = \"your_key\") (or add XC_API_KEY to ~/.Renviron).",
      call. = FALSE
    )
    return(NULL)
  }

  parts <- strsplit(trimws(species_name), "\\s+")[[1L]]
  genus <- parts[1L]
  species <- if (length(parts) >= 2L) parts[2L] else ""

  req <- httr2::request("https://xeno-canto.org/api/3/recordings") |>
    httr2::req_url_query(
      query = sprintf("gen:%s sp:%s type:call", genus, species),
      key   = xc_key
    ) |>
    httr2::req_error(is_error = function(resp) FALSE)

  resp <- tryCatch(httr2::req_perform(.net_req(req)), error = function(e) NULL)
  if (is.null(resp) || httr2::resp_status(resp) != 200L) {
    return(NULL)
  }

  tryCatch(httr2::resp_body_json(resp), error = function(e) NULL)
}


#' Query Xeno-canto v3 API for the number of recordings for one species
#'
#' Returns an integer count, or \code{NA_integer_} on error or no match.
#' @noRd
.xc_recording_count <- function(species_name) {
  body <- .xc_recordings_raw(species_name)
  if (is.null(body) || is.null(body[["numRecordings"]])) {
    return(NA_integer_)
  }
  suppressWarnings(as.integer(body[["numRecordings"]]))
}


#' Query Xeno-canto v3 API for per-recording locations for one species
#'
#' Returns a data frame with one row per recording: \code{species},
#' \code{xc_id} (Xeno-canto's own catalog number), \code{lat}, \code{lon},
#' \code{country}. Xeno-canto's \code{lat}/\code{lng}/\code{cnt} fields are
#' already plain decimal-degree/text strings (no DMS parsing needed, unlike
#' GenBank's \code{lat_lon} qualifier). \code{xc_id} is Xeno-canto's own
#' catalog number, not a \code{build_site_table()}-ready \code{observation_id}
#' -- mapping XC recordings to a caller's own BirdNET observation naming
#' convention is left to the caller. Returns a 0-row (but correctly typed)
#' data frame on any failure or when the species has no recordings.
#' @noRd
.xc_recording_locations <- function(species_name) {
  empty <- data.frame(
    species = character(0L), xc_id = character(0L),
    lat = numeric(0L), lon = numeric(0L),
    country = character(0L), stringsAsFactors = FALSE
  )

  body <- .xc_recordings_raw(species_name)
  if (is.null(body) || is.null(body[["recordings"]]) ||
    length(body[["recordings"]]) == 0L) {
    return(empty)
  }

  recs <- body[["recordings"]]
  do.call(rbind, lapply(recs, function(r) {
    data.frame(
      species = species_name,
      xc_id = as.character(r[["id"]] %||% NA_character_),
      lat = suppressWarnings(as.numeric(r[["lat"]] %||% NA_character_)),
      lon = suppressWarnings(as.numeric(r[["lng"]] %||% NA_character_)),
      country = as.character(r[["cnt"]] %||% NA_character_),
      stringsAsFactors = FALSE
    )
  }))
}


#' Fetch per-recording locations from Xeno-canto for one or more species
#'
#' Thin looping wrapper around \code{.xc_recording_locations()} -- same
#' 1-second-per-species rate limit \code{\link{audit_acoustic_coverage}}
#' already uses for its own Xeno-canto queries. Unlike
#' \code{audit_acoustic_coverage(xc_recordings = TRUE)}, which only keeps a
#' per-species recording *count*, this returns the per-recording
#' \code{lat}/\code{lon} the Xeno-canto v3 API already provides in the same
#' response body.
#'
#' @param species_names Character vector of binomial species names (e.g.
#'   \code{"Turdus migratorius"}).
#' @param verbose Logical. Print progress messages. Default \code{TRUE}.
#'
#' @return A data frame with one row per recording, across all requested
#'   species: \code{species}, \code{xc_id} (Xeno-canto's own catalog number),
#'   \code{lat}, \code{lon}, \code{country}.
#'
#' @details
#' \code{xc_id} is Xeno-canto's own catalog number, not a
#' \code{\link[TaxaMatch]{build_site_table}}-ready \code{observation_id}.
#' Mapping a Xeno-canto recording to a caller's own BirdNET
#' \code{observation_id} convention (\code{"\{file_stem\}_\{start\}-\{end\}"},
#' per \code{TaxaMatch::read_birdnet_output()}) is a harness/study-design
#' concern, not something this function attempts.
#'
#' @seealso \code{\link{audit_acoustic_coverage}}
#'
#' @examples
#' \dontrun{
#' locs <- fetch_xc_recording_locations(c("Turdus migratorius", "Setophaga petechia"))
#' }
#'
#' @export
fetch_xc_recording_locations <- function(species_names, verbose = TRUE) {
  if (!is.character(species_names) || length(species_names) == 0L) {
    stop("fetch_xc_recording_locations: 'species_names' must be a non-empty character vector.",
      call. = FALSE
    )
  }

  if (verbose) {
    message(sprintf(
      "fetch_xc_recording_locations: querying Xeno-canto for %d species (1s per query)...",
      length(species_names)
    ))
  }

  res <- vector("list", length(species_names))
  for (i in seq_along(species_names)) {
    res[[i]] <- .xc_recording_locations(species_names[[i]])
    Sys.sleep(1)
  }

  out <- do.call(rbind, res)
  if (is.null(out)) {
    out <- data.frame(
      species = character(0L), xc_id = character(0L),
      lat = numeric(0L), lon = numeric(0L),
      country = character(0L), stringsAsFactors = FALSE
    )
  }
  out
}


# ==============================================================================
# .inat_species_info() -- internal helper
# ==============================================================================

#' Query iNaturalist taxa API for observation count and taxon metadata
#'
#' Returns a list with \code{taxon_id}, \code{matched_name}, \code{rank},
#' \code{n_observations}, \code{found} (logical). All fields \code{NA}/FALSE
#' when the taxon is not found or the request fails.
#' @noRd
.inat_species_info <- function(species_name, api_token = "") {
  if (!requireNamespace("httr2", quietly = TRUE)) {
    # Self-identify by the exported caller (audit_inat_coverage), not this
    # internal (.noRd, unexported) helper's own name -- a user has no way to
    # look up ".inat_species_info" and the message would otherwise reference
    # a function they never called directly.
    warning(
      "audit_inat_coverage: 'httr2' is required for iNaturalist queries. ",
      "Install with: install.packages('httr2')",
      call. = FALSE
    )
    return(list(
      taxon_id = NA_integer_, matched_name = NA_character_,
      rank = NA_character_, n_observations = NA_integer_,
      found = FALSE
    ))
  }

  empty <- list(
    taxon_id = NA_integer_, matched_name = NA_character_,
    rank = NA_character_, n_observations = NA_integer_,
    found = FALSE
  )

  req <- httr2::request("https://api.inaturalist.org/v1/taxa") |>
    httr2::req_url_query(
      q        = trimws(species_name),
      rank     = "species",
      per_page = 1L
    ) |>
    httr2::req_error(is_error = function(resp) FALSE)

  if (nzchar(api_token)) {
    req <- req |> httr2::req_headers(Authorization = paste("Bearer", api_token))
  }

  resp <- tryCatch(httr2::req_perform(.net_req(req)), error = function(e) NULL)
  if (is.null(resp)) {
    return(empty)
  }

  status <- httr2::resp_status(resp)
  if (status == 401L) {
    stop(
      "audit_inat_coverage: iNaturalist API returned 401 Unauthorized. ",
      "Check your INAT_API_TOKEN or omit api_token to query without authentication."
    )
  }
  if (status != 200L) {
    return(empty)
  }

  body <- tryCatch(httr2::resp_body_json(resp), error = function(e) NULL)
  if (is.null(body) || length(body[["results"]]) == 0L) {
    return(empty)
  }

  r <- body[["results"]][[1L]]
  list(
    taxon_id = as.integer(r[["id"]] %||% NA_integer_),
    matched_name = as.character(r[["name"]] %||% NA_character_),
    rank = as.character(r[["rank"]] %||% NA_character_),
    n_observations = as.integer(r[["observations_count"]] %||% NA_integer_),
    found = TRUE
  )
}


# ==============================================================================
# audit_inat_coverage()
# ==============================================================================

#' Audit iNaturalist Reference Coverage for a Species List
#'
#' For each species in \code{species_list}, queries the iNaturalist taxa API
#' to retrieve the global observation count and determine whether the species
#' is likely present in iNaturalist's computer vision (CV) training data.
#' Species with fewer than \code{cv_threshold} observations are treated as
#' \strong{unreferenced} for the image classification pathway -- they can never
#' appear as CV candidates and must be handled as undetected taxa in
#' \code{TaxaAssign::join_priors()}.
#'
#' This is the image analog of \code{\link{audit_barcode_coverage}}: both
#' functions take a list of prior species, identify which lack classifier
#' references, and return the unreferenced set for downstream handling.
#' Unlike \code{audit_barcode_coverage()}, no authentication is required
#' (the iNaturalist taxa API is publicly accessible); the optional
#' \code{api_token} only relaxes rate limits.
#'
#' @param species_list Character vector. Species names to check (typically
#'   the set of prior taxa, or prior taxa absent from the match object).
#'   Non-binomial names are silently skipped.
#' @param match_df Data frame or \code{NULL}. Optional. If supplied, species
#'   already present in the image match data are annotated as
#'   \code{in_match_data = TRUE}. The species column is auto-detected from
#'   \code{"taxon_name"} or \code{"species"}. Default \code{NULL}.
#' @param cv_threshold Integer. Minimum global observation count on iNaturalist
#'   for a species to be considered present in the CV training data.
#'   Default \code{100L}. The exact iNaturalist threshold is not publicly
#'   documented; 100 research-grade observations is a widely cited approximation.
#'   Species below this threshold are flagged \code{cv_model_included = FALSE}
#'   and included in \code{$unreferenced}.
#' @param api_token Character. Optional iNaturalist API token. When provided,
#'   increases the API rate limit. Defaults to \code{INAT_API_TOKEN} environment
#'   variable; pass \code{api_token = ""} to query without authentication.
#' @param verbose Logical. If \code{TRUE}, prints a progress line for each
#'   species. Default \code{FALSE}.
#' @return A named list with two components:
#'   \describe{
#'     \item{\code{census}}{Data frame with one row per entry in
#'       \code{species_list}, containing: \code{species}, \code{taxon_id},
#'       \code{matched_name} (iNat accepted name), \code{n_observations}
#'       (global iNat count), \code{in_inat} (logical; species found in iNat),
#'       \code{cv_model_included} (logical; \code{n_observations >=
#'       cv_threshold}), \code{unreferenced} (logical; \code{TRUE} when absent
#'       from iNat or below the CV threshold), \code{in_match_data} (logical;
#'       \code{NA} when \code{match_df = NULL}).}
#'     \item{\code{unreferenced}}{Character vector of species either not found
#'       in iNaturalist or below \code{cv_threshold}. Pass to
#'       \code{TaxaLikely::unreferenced_candidates()} to build H2/H3 hypotheses.}
#'   }
#' @details
#' \strong{Rate limiting:} A 0.3-second pause is inserted between API calls.
#' For 100 species, expect approximately 30 seconds.
#'
#' \strong{CV threshold interpretation:} \code{cv_model_included = FALSE} means
#' the species is too rare on iNaturalist for the CV model to have learned a
#' reliable image signature. Such species are photographed too infrequently for
#' training. In practice, marine invertebrates, algae, and many protists fall
#' below this threshold even when present on iNat, while common birds and
#' butterflies almost always exceed it.
#'
#' \strong{Backbone note:} iNaturalist uses its own taxonomy; matched names
#' may differ from GBIF. After retrieving results, run
#' \code{TaxaMatch::convert_taxonomy_backbone()} if you need GBIF-aligned names.
#' @seealso \code{\link{audit_barcode_coverage}},
#'   \code{\link{audit_acoustic_coverage}},
#'   \code{\link{apply_coverage_constraints}}
#' @examples
#' \dontrun{
#' cov <- audit_inat_coverage(c("Calidris mauri", "Limosa fedoa"))
#' cov$census
#' cov$unreferenced
#' }
#' @export
audit_inat_coverage <- function(species_list,
                                match_df = NULL,
                                cv_threshold = 100L,
                                api_token = Sys.getenv("INAT_API_TOKEN"),
                                verbose = FALSE) {
  # ---- validate ---------------------------------------------------------------
  if (!is.character(species_list) || length(species_list) == 0L) {
    stop("audit_inat_coverage: 'species_list' must be a non-empty character vector.",
      call. = FALSE
    )
  }
  cv_threshold <- as.integer(cv_threshold)
  if (is.na(cv_threshold) || cv_threshold < 0L) {
    stop("audit_inat_coverage: 'cv_threshold' must be a non-negative integer.",
      call. = FALSE
    )
  }
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("audit_inat_coverage: 'verbose' must be TRUE or FALSE.", call. = FALSE)
  }

  species_list <- unique(trimws(species_list))
  species_list <- species_list[nzchar(species_list)]
  n <- length(species_list)

  if (n == 0L) {
    message("audit_inat_coverage: no valid species names supplied.")
    return(list(
      census = data.frame(
        species = character(0), taxon_id = integer(0),
        matched_name = character(0), n_observations = integer(0),
        in_inat = logical(0), cv_model_included = logical(0),
        unreferenced = logical(0), in_match_data = logical(0),
        stringsAsFactors = FALSE
      ),
      unreferenced = character(0)
    ))
  }

  # ---- match_df annotation ---------------------------------------------------
  match_sp_set <- NULL
  if (!is.null(match_df)) {
    if (!is.data.frame(match_df)) {
      stop("audit_inat_coverage: 'match_df' must be a data frame or NULL.",
        call. = FALSE
      )
    }
    sp_col <- if ("taxon_name" %in% names(match_df)) {
      "taxon_name"
    } else if ("species" %in% names(match_df)) {
      "species"
    } else {
      NULL
    }
    if (!is.null(sp_col)) {
      match_sp_set <- trimws(tolower(unique(match_df[[sp_col]])))
    }
  }

  # ---- query iNat taxa API per species ---------------------------------------
  message(sprintf(
    "audit_inat_coverage: querying iNaturalist for %d species (0.3s per query)...",
    n
  ))

  rows <- vector("list", n)
  for (i in seq_len(n)) {
    nm <- species_list[[i]]
    if (verbose) message(sprintf("  [%d/%d] %s", i, n, nm))

    info <- .inat_species_info(nm, api_token = api_token)
    Sys.sleep(0.3)

    in_inat <- info$found
    n_obs <- info$n_observations
    cv_included <- in_inat && !is.na(n_obs) && n_obs >= cv_threshold
    unref <- !cv_included
    in_match <- if (is.null(match_sp_set)) {
      NA
    } else {
      tolower(nm) %in% match_sp_set
    }

    rows[[i]] <- data.frame(
      species           = nm,
      taxon_id          = info$taxon_id,
      matched_name      = info$matched_name,
      n_observations    = n_obs,
      in_inat           = in_inat,
      cv_model_included = cv_included,
      unreferenced      = unref,
      in_match_data     = in_match,
      stringsAsFactors  = FALSE
    )
  }

  census_df <- do.call(rbind, rows)

  n_in <- sum(census_df$cv_model_included, na.rm = TRUE)
  n_unref <- sum(census_df$unreferenced, na.rm = TRUE)
  message(sprintf(
    paste0(
      "audit_inat_coverage: %d species checked; ",
      "%d likely in CV model (%.0f%%), %d unreferenced."
    ),
    n, n_in, 100 * n_in / n, n_unref
  ))

  unreferenced_sp <- census_df$species[census_df$unreferenced]
  list(census = census_df, unreferenced = unreferenced_sp)
}

# ==============================================================================
# review_flagged_accessions() -- LLM second-look reviewer for
# evaluate_reference_accessions()'s flagged/borderline output.
#
# Design answers this implementation follows (what the LLM sees, what it
# outputs, cost/scale scoping, package placement) -- summarized in this
# function's own roxygen below rather than re-derived here.
#
# This function has a persistent, accession-keyed cache (same cache_dir
# default/convention as evaluate_reference_accessions()/
# investigate_flagged_accession()): without one, every call would re-review
# its ENTIRE in-scope set from scratch,
# including accessions already reviewed (a real, avoidable LLM API cost).
# Keyed on accession + a content fingerprint of the review-relevant input
# columns (not a TTL): unlike evaluate_reference_accessions()'s
# "insufficient_independent_evidence may genuinely change as NCBI adds
# deposits" case, an LLM review of a FIXED input is deterministic enough
# that the right invalidation signal is "did the input actually change,"
# not "has enough time passed" -- so a cache hit here never goes stale on
# its own, but a re-evaluated accession whose hierarchy_flag/diagnostics
# changed correctly gets a fresh review.
# ==============================================================================

#' Columns from `evaluate_reference_accessions()`'s output that actually
#' shape the LLM prompt (see `.build_accession_review_prompt()`) -- the set
#' `.accession_review_fingerprint()` hashes to detect a genuine input change
#' versus a re-run with identical facts.
#' @noRd
.ACCESSION_REVIEW_RELEVANT_COLS <- c(
  "listed_taxon", "hierarchy_flag", "finest_common_rank", "best_agreeing_pident",
  "best_disagreeing_pident", "best_disagreeing_taxon", "congruent_evidence_exists_anywhere",
  "congruent_evidence_best_pident", "taxonomy_resolution_source", "listed_taxon_is_species",
  "n_independent_top_matches", "n_top_matches_available",
  "frac_independent_below_min_congruent_rank"
)

#' Local-corroboration columns that also shape the prompt
#'
#' Kept OUT of `.ACCESSION_REVIEW_RELEVANT_COLS` and folded into the
#' fingerprint only where NON-NA, so an existing review cache built before
#' these columns existed keeps its fingerprints for every row that has no
#' local evidence -- adding them unconditionally would have re-reviewed every
#' cached accession once for a column reading "NA".
#' @noRd
.ACCESSION_REVIEW_LOCAL_COLS <- c(
  "local_n_independent_conspecific", "local_best_independent_pident"
)

#' Build a Per-Row Content Fingerprint for Cache Invalidation
#'
#' A plain concatenated string, not a cryptographic hash -- this cache never
#' leaves the machine that wrote it, so collision-resistance beyond "two
#' genuinely different rows produce two different strings" buys nothing, and
#' avoids adding a `digest` dependency for a one-off same-process comparison.
#' Only columns actually present in `df` are used (silently skipped when
#' absent, matching this file's own optional-upstream-column convention) --
#' always includes at least `listed_taxon`/`hierarchy_flag`, both required
#' by `review_flagged_accessions()` itself.
#' @noRd
.accession_review_fingerprint <- function(df, data_type = "sequence") {
  cols <- intersect(.ACCESSION_REVIEW_RELEVANT_COLS, names(df))
  if (length(cols) == 0L) {
    return(rep(NA_character_, nrow(df)))
  }
  parts <- lapply(cols, function(cn) paste0(cn, "=", as.character(df[[cn]])))
  fp <- do.call(paste, c(parts, sep = "|"))
  for (cn in intersect(.ACCESSION_REVIEW_LOCAL_COLS, names(df))) {
    has <- !is.na(df[[cn]])
    fp[has] <- paste0(fp[has], "|", cn, "=", as.character(df[[cn]][has]))
  }
  # An image or sound review is a different question from a sequence review of
  # the same id: its key carries the data type and the profile columns its
  # prompt shows. Sequence fingerprints are unchanged, so existing caches hit.
  if (!identical(data_type, "sequence")) {
    fp <- paste0(fp, "|data_type=", data_type)
    for (cn in intersect(.ITEM_REVIEW_PROFILE_COLS, names(df))) {
      has <- !is.na(df[[cn]])
      fp[has] <- paste0(fp[has], "|", cn, "=", as.character(df[[cn]][has]))
    }
  }
  fp
}

#' Columns an image or sound item review shows, beyond the sequence ones
#' @noRd
.ITEM_REVIEW_PROFILE_COLS <- c(
  "in_profile_partners", "top_labels", "profile_summary", "independence_group"
)

#' Review vocabulary per data type
#'
#' Sequences keep their five categories (cached verdicts stay valid);
#' `"systematic_confusion"` is accepted for a sequence as a synonym of
#' `"poor_marker_resolution"`. Images and sounds use four.
#' @noRd
.review_explanations <- function(data_type = "sequence") {
  if (identical(data_type, "sequence")) {
    c(
      "genuine_mislabel", "poor_marker_resolution",
      "sister_family_thin_coverage",
      "hybrid_or_specimen_code_artifact", "uncertain"
    )
  } else {
    c("genuine_mislabel", "systematic_confusion", "poor_item_quality", "uncertain")
  }
}

#' Load the Persistent Accession-Review Cache
#'
#' Mirrors `.load_reference_accession_cache()`'s exact schema-mismatch
#' handling (discard the whole file, warn, start fresh) -- see that
#' function's own roxygen for why a partial/patched read is unsafe.
#' @noRd
.load_accession_review_cache <- function(cache_dir) {
  empty <- data.frame(
    accession = character(0L), input_fingerprint = character(0L),
    accession_likely_explanation = character(0L),
    accession_review_confidence = character(0L),
    accession_review_comment = character(0L),
    reviewed_at = as.POSIXct(character(0L)),
    stringsAsFactors = FALSE
  )
  if (is.null(cache_dir)) {
    return(empty)
  }
  path <- file.path(cache_dir, "accession_review_cache.rds")
  if (!file.exists(path)) {
    return(empty)
  }
  cached <- tryCatch(readRDS(path), error = function(e) NULL)
  if (is.null(cached) || !is.data.frame(cached)) {
    return(empty)
  }
  missing_cols <- setdiff(names(empty), names(cached))
  if (length(missing_cols) > 0L) {
    warning(sprintf(
      paste0(
        "review_flagged_accessions(): cache at %s predates this package version ",
        "(missing column(s): %s) -- starting a fresh cache. Every previously-cached ",
        "review will be recomputed once."
      ),
      path, paste(missing_cols, collapse = ", ")
    ), call. = FALSE)
    return(empty)
  }
  cached
}

#' Persist the Accession-Review Cache
#' @noRd
.save_accession_review_cache <- function(cache_dir, cache_df) {
  if (is.null(cache_dir)) {
    return(invisible(NULL))
  }
  if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(cache_dir, "accession_review_cache.rds")
  saveRDS(cache_df, path)
  invisible(NULL)
}

#' LLM Second-Look Review of Flagged Reference Accessions
#'
#' Sends `evaluate_reference_accessions()`'s flagged/borderline rows to an LLM
#' for a free-text second look -- the same "narrative-judgment layer added ON
#' TOP of statistical flags, never replacing them, never auto-acting" pattern
#' `TaxaFlag::review_assignments()` already established for posterior
#' taxonomic assignments. The LLM
#' never re-decides `hierarchy_flag` -- it adds what the statistical check
#' structurally cannot: recognizing a known hybrid-cross name (e.g.
#' `"Ctenopharyngodon idella x Megalobrama amblycephala"`, a known Chinese
#' aquaculture hybrid), an informal specimen code (e.g. `"Serranidae sp.
#' JL-2015"`), or a taxonomic-literature fact (a recent species split or
#' synonymy) that would explain an apparent disagreement.
#'
#' @section Prompt content, lifted from the evaluation guide, not re-derived:
#' The prompt teaches the LLM `inst/reference_accession_evaluation_guide.md`'s
#' own 5-category decision framework (genuine mislabel / poor marker
#' resolving power / sister-family-thin-coverage artifact / hybrid-cross or
#' specimen-code artifact / non-species-resolved partner) using that guide's
#' own worked real examples (`Stereolepis doederleini`, `Abylopsis
#' eschscholtzii`, `NC_028197`/`"Serranidae sp. JL-2015"`) -- the same
#' reasoning a careful human reviewer already applies by hand. Keep the guide
#' updated (and this function's prompt in sync with it) if real usage
#' surfaces a case class the guide doesn't yet cover.
#'
#' @section What the LLM outputs -- and does NOT output:
#' A free-text `accession_review_comment` plus two small structured fields
#' (`accession_likely_explanation`, `accession_review_confidence`) -- never a
#' re-decided `hierarchy_flag`, and this function never calls
#' [remove_incongruent_references()] or otherwise mutates the evaluation
#' itself. This follows this ecosystem's own caution around a `trusted_rank`-
#' style mechanism (`TaxaLikely::evaluate_likelihoods()`) that once
#' recomputed/overrode an existing categorical verdict and was removed after
#' a real ~30% mismatch between the hypothesis it was
#' computed for and the one that actually won downstream:
#' a mechanism that recomputes/overrides an existing categorical verdict is
#' exactly the shape that broke there. A human reads
#' `accession_review_comment` before acting on it.
#'
#' @section Package placement:
#' Lives in TaxaMatch, not TaxaFlag, deliberately. Every other reference-
#' accession-quality function ([evaluate_reference_accessions()],
#' [investigate_flagged_accession()], `check_marker_mismatch()`,
#' [flag_incongruent_references()], [remove_incongruent_references()])
#' already lives here and operates on this same output shape.
#' TaxaMatch -> TaxaFlag is not currently a dependency edge in this
#' ecosystem -- `TaxaFlag::review_assignments()` reviews post-assignment
#' DETECTIONS (a structurally later pipeline stage, downstream of
#' TaxaAssign); this reviews pre-assignment REFERENCE DATABASE quality,
#' upstream of TaxaExpect/TaxaAssign entirely. No new dependency is needed
#' to place it here either way: this function calls `TaxaTools::call_api()`
#' the exact same way `review_assignments()` does, and TaxaMatch already
#' depends on TaxaTools for several other reasons (`is_plausible_binomial()`,
#' `clean_taxon_names()`, `verify_taxon_names()`, `standard_ranks`).
#'
#' @section Scope (cost control):
#' Only reviews rows matching `hierarchy_flags`/`include_non_species_resolved`
#' -- not the whole evaluated population. On the real GreatLakes Goal-2
#' population this reentry prompt was written against, the default scope
#' selects 8 + 17 + 57 = 82 of 1,183 accessions (~7%), a tractable LLM batch
#' size -- see the reentry prompt's own "Cost/scale" discussion.
#'
#' @param evaluated_df Data frame -- [evaluate_reference_accessions()]'s own
#'   output. Must contain `accession`, `listed_taxon`, `hierarchy_flag`, one
#'   row per accession. Every other column used in the prompt
#'   (`finest_common_rank`, `best_agreeing_pident`, `best_disagreeing_pident`,
#'   `best_disagreeing_taxon`, `congruent_evidence_exists_anywhere`,
#'   `congruent_evidence_best_pident`, `taxonomy_resolution_source`,
#'   `listed_taxon_is_species`, `n_independent_top_matches`,
#'   `n_top_matches_available`, `frac_independent_below_min_congruent_rank`)
#'   is optional -- silently omitted from the prompt when absent, matching
#'   `TaxaFlag::review_assignments()`'s established convention for optional
#'   upstream columns. A duplicated `accession` value triggers a `warning()`
#'   (see Details) rather than an error, since a caller may have joined this
#'   onto a match object by mistake.
#' @param hierarchy_flags Character vector of `hierarchy_flag` values to
#'   review. Default `c("incongruent", "insufficient_independent_evidence")`.
#' @param include_non_species_resolved Logical (default `TRUE`). Also review
#'   any row with `listed_taxon_is_species == FALSE`, regardless of
#'   `hierarchy_flag` -- a structurally different, orthogonal problem the
#'   evaluation guide documents separately (see its own "listed_taxon_is_
#'   species = FALSE" section). Silently ignored if `listed_taxon_is_species`
#'   is absent from `evaluated_df`.
#' @param local_min_overlap Numeric in (0, 1] or `NULL` (default). The
#'   `min_overlap` [corroborate_references_locally()] was run with, quoted in
#'   the prompt's local-corroboration line ("best identity X% over >= 80% of
#'   the amplicon"). `NULL` reads it from
#'   `attr(evaluated_df, "local_corroboration_params")` when
#'   [score_reference_labels()] left one there, and otherwise words the line
#'   without a number. Only matters when `evaluated_df` carries
#'   `local_n_independent_conspecific`/`local_best_independent_pident`.
#' @param cache_dir Character or `NULL`. Default
#'   `tools::R_user_dir("TaxaMatch", "cache")` (same default/convention as
#'   [evaluate_reference_accessions()] and `investigate_flagged_accession()`).
#'   Persistent, accession-keyed cache of LLM reviews -- an accession already
#'   reviewed with UNCHANGED inputs (see `@section Caching` below) is served
#'   from cache instead of making a real LLM call. Set `NULL` to disable
#'   caching entirely (every call re-reviews every in-scope accession).
#' @param llm_fn Function. LLM provider function with signature
#'   `function(prompt_str, ...)`. Default `TaxaTools::call_api`.
#'   \strong{Known footgun:} `call_api()`'s provider auto-detection is set up
#'   by TaxaTools's own `.onAttach()`, which only runs via
#'   `library(TaxaTools)` -- a fully-namespaced call (`TaxaTools::`
#'   everywhere, no `library()`) never triggers it, and `call_api()` silently
#'   falls back to degraded/uniform output rather than erroring. Pass
#'   `llm_fn` explicitly if every review comes back suspiciously uniform,
#'   e.g. `function(p) TaxaTools::call_api(p, provider = "anthropic")`.
#' @param taxa_per_call Integer. Maximum accessions per LLM call. Default
#'   `10L`.
#' @param max_tokens Integer or `NULL`. Forwarded as
#'   `llm_fn(prompt, max_tokens = max_tokens)` whenever supplied. Default
#'   `NULL` -- `llm_fn`'s own default applies.
#' @param max_retries Integer (default `2L`). A truncated, empty, or
#'   unparseable batch response is automatically split in half and retried
#'   (a smaller batch requests a proportionally shorter response) up to this
#'   many times, matching `review_assignments()`'s own retry mechanism.
#' @param pause_seconds Numeric (default `1`). Seconds to pause between LLM
#'   calls.
#' @param verbose Logical (default `TRUE`). Print progress messages.
#' @param data_type `"sequence"` (default), `"image"` or `"acoustic"`. The
#'   sequence review is unchanged. For an image or sound validation table
#'   (the reference-consistency table of
#'   `TaxaLikely::train_likelihood_model(expected_confusion =
#'   "phylogeny_or_profile")`, with its `species` column named
#'   `listed_taxon`), the prompt is a modality guide that judges a flagged
#'   item against its species' measured confusion profile, and the
#'   categories are `"genuine_mislabel"`, `"systematic_confusion"` (mimicry,
#'   convergence, a cryptic pair: the label is right), `"poor_item_quality"`
#'   (the label is right; the item is uninformative) and `"uncertain"`.
#'   Optional columns shown when present: `top_labels`, `profile_summary`,
#'   `in_profile_partners`, `independence_group`. The cache key carries the
#'   data type, so a sequence verdict is never served for an image item. A
#'   `"systematic_confusion"` verdict is written to the confusion-pairs store
#'   with [confusion_pairs_from_review()]; a label error goes the existing
#'   way ([resolve_review_overrides()], [remove_incongruent_references()]).
#'   For a sequence, `"systematic_confusion"` is accepted as a synonym of
#'   `"poor_marker_resolution"`.
#'
#' @return `evaluated_df` with 4 columns appended (`NA` for out-of-scope
#'   rows):
#' \describe{
#'   \item{`accession_likely_explanation`}{One of `"genuine_mislabel"`,
#'     `"poor_marker_resolution"`, `"sister_family_thin_coverage"`,
#'     `"hybrid_or_specimen_code_artifact"`, `"uncertain"` (images and sounds:
#'     `"genuine_mislabel"`, `"systematic_confusion"`, `"poor_item_quality"`,
#'     `"uncertain"`) -- the LLM's own
#'     categorization of WHY the accession was flagged, never a re-decided
#'     `hierarchy_flag`.}
#'   \item{`accession_review_confidence`}{`"high"` / `"moderate"` / `"low"`.}
#'   \item{`accession_review_comment`}{Free-text note, or `NA`.}
#'   \item{`accession_review_cache_hit`}{Logical. `TRUE` if this row's review
#'     was read from `cache_dir` rather than freshly generated this call
#'     (always `FALSE`, never `NA`, for an in-scope row when
#'     `cache_dir = NULL`). `NA` for an out-of-scope row.}
#' }
#' Also carries `attr(result, "llm_prompts")` -- a named list of the exact
#' prompt string sent for each LLM call actually made this call (named by
#' batch number, with an `"a"`/`"b"` suffix per retry sub-batch split),
#' matching `review_assignments()`'s own convention. A batch entirely served
#' from cache makes no LLM call at all and so has no entry here.
#'
#' Also carries `attr(result, "unreviewed_accessions")`, the accessions that
#' were in scope but came back with no verdict, and
#' `attr(result, "n_unreviewed_accessions")`, their count. Both are set on
#' every return path, including when nothing was in scope. A non-zero count
#' is the only signal that a screen asked and got nothing back: the appended
#' columns carry `NA` for an accession that went unreviewed and for an
#' out-of-scope row alike, so `NA` alone cannot tell "not reviewed" from
#' "reviewed and found acceptable". These are what `on_unreviewed` governs the
#' reporting of; they are recorded whichever value it takes.
#'
#' @section Caching:
#' An in-scope accession is served from `cache_dir` instead of a real LLM
#' call when a cached review exists AND its stored content fingerprint
#' (built from `listed_taxon`/`hierarchy_flag`/`finest_common_rank`/the
#' identity diagnostics/`taxonomy_resolution_source`/
#' `listed_taxon_is_species`/the independence-filtering counts -- see
#' `.accession_review_fingerprint()`) matches the CURRENT row in
#' `evaluated_df`. Re-running [evaluate_reference_accessions()] on an
#' accession and getting a genuinely different verdict or diagnostic value
#' therefore triggers a fresh review automatically -- the cache never masks
#' a real change, unlike a plain accession-keyed or TTL-based cache would.
#' The cache is written incrementally, once per LLM batch actually sent
#' (matching [evaluate_reference_accessions()]'s own per-chunk cache-write
#' design) -- an interruption partway through a large review run only loses
#' whatever batch was still in flight, not every batch completed so far.
#'
#' @seealso [evaluate_reference_accessions()] for the columns this function
#'   reads, `TaxaFlag::review_assignments()` for the precedent this follows,
#'   `inst/reference_accession_evaluation_guide.md` for the full guide this
#'   function's prompt is built from.
#'
#' @examples
#' \dontrun{
#' ev <- evaluate_reference_accessions(accs, cache_dir = "ref_eval_cache")
#' reviewed <- review_flagged_accessions(ev, cache_dir = "ref_eval_cache")
#' table(reviewed$accession_likely_explanation)
#' }
#'
#' @export
#' @param on_unreviewed Character. What to do when accessions in scope come
#'   back with no review verdict: \code{"warn"} (default) reports them and
#'   continues, \code{"error"} stops the run, \code{"ignore"} is silent. The
#'   residue is recorded on the result either way, in
#'   \code{attr(result, "unreviewed_accessions")} and
#'   \code{attr(result, "n_unreviewed_accessions")}. A production run wants
#'   \code{"error"}: an accession with no verdict carries \code{NA} in every
#'   \code{accession_review_} column, which reads as "not reviewed" rather
#'   than "reviewed and found acceptable", so a screen that silently failed
#'   looks the same as one that found nothing wrong. Note the interaction with
#'   \code{cache_dir}: with the default persistent cache, the batches that did
#'   succeed are already cached when \code{"error"} stops the run, so a re-run
#'   pays only for the residue -- but under \code{cache_dir = NULL} an error
#'   discards every verdict the run had already paid for.
review_flagged_accessions <- function(evaluated_df,
                                      hierarchy_flags = c("incongruent", "insufficient_independent_evidence"),
                                      include_non_species_resolved = TRUE,
                                      cache_dir = tools::R_user_dir("TaxaMatch", "cache"),
                                      llm_fn = getOption("TaxaID.llm_fn", TaxaTools::call_api),
                                      taxa_per_call = 10L,
                                      max_tokens = NULL,
                                      max_retries = 2L,
                                      pause_seconds = 1,
                                      verbose = TRUE,
                                      local_min_overlap = NULL,
                                      on_unreviewed = c("warn", "error", "ignore"),
                                      data_type = c("sequence", "image", "acoustic")) {
  if (!is.data.frame(evaluated_df)) {
    stop("'evaluated_df' must be a data frame.", call. = FALSE)
  }
  on_unreviewed <- match.arg(on_unreviewed)
  data_type <- match.arg(data_type)
  if (is.null(local_min_overlap)) {
    lp <- attr(evaluated_df, "local_corroboration_params")
    if (is.list(lp) && is.numeric(lp$min_overlap)) local_min_overlap <- lp$min_overlap
  }
  if (!is.null(local_min_overlap) &&
    (!is.numeric(local_min_overlap) || length(local_min_overlap) != 1L ||
      is.na(local_min_overlap) || local_min_overlap <= 0 || local_min_overlap > 1)) {
    stop("local_min_overlap must be NULL or a single number in (0, 1].", call. = FALSE)
  }

  required_cols <- c("accession", "listed_taxon", "hierarchy_flag")
  missing_req <- setdiff(required_cols, names(evaluated_df))
  if (length(missing_req) > 0L) {
    stop(sprintf(
      "'evaluated_df' is missing required column(s): %s",
      paste(missing_req, collapse = ", ")
    ), call. = FALSE)
  }

  if (!is.character(hierarchy_flags) || length(hierarchy_flags) == 0L) {
    stop("'hierarchy_flags' must be a non-empty character vector.", call. = FALSE)
  }

  if (anyDuplicated(evaluated_df$accession) != 0L) {
    warning(paste0(
      "review_flagged_accessions(): 'accession' has duplicate values in ",
      "'evaluated_df' -- expected one row per accession (evaluate_reference_",
      "accessions()'s own output shape). If this is a match object joined via ",
      "flag_incongruent_references(), reduce to unique accessions first (e.g. ",
      "evaluated_df[!duplicated(evaluated_df$accession), ]) before calling this ",
      "function -- review output is only written to the FIRST row per accession ",
      "otherwise."
    ), call. = FALSE)
  }

  in_scope <- evaluated_df$hierarchy_flag %in% hierarchy_flags
  if (isTRUE(include_non_species_resolved) && "listed_taxon_is_species" %in% names(evaluated_df)) {
    in_scope <- in_scope | evaluated_df$listed_taxon_is_species %in% FALSE
  }

  n_scope <- sum(in_scope)
  # Unique accessions, not rows: one accession can hold several evaluated rows,
  # so a row count as the denominator understates the unreviewed fraction.
  n_scope_acc <- length(unique(evaluated_df$accession[in_scope]))
  if (verbose) {
    message(sprintf(
      "review_flagged_accessions(): %d of %d row(s) in scope for LLM review.",
      n_scope, nrow(evaluated_df)
    ))
  }

  evaluated_df$accession_likely_explanation <- NA_character_
  evaluated_df$accession_review_confidence <- NA_character_
  evaluated_df$accession_review_comment <- NA_character_
  evaluated_df$accession_review_cache_hit <- NA

  if (n_scope == 0L) {
    # Set on every return path, so a caller never has to test whether the
    # attribute exists before reading it: nothing was in scope, so nothing
    # went unreviewed.
    attr(evaluated_df, "llm_prompts") <- list()
    attr(evaluated_df, "unreviewed_accessions") <- character(0L)
    attr(evaluated_df, "n_unreviewed_accessions") <- 0L
    return(evaluated_df)
  }

  review_batch <- evaluated_df[in_scope, , drop = FALSE]
  review_batch <- review_batch[!duplicated(review_batch$accession), , drop = FALSE]
  review_batch$.fingerprint <- .accession_review_fingerprint(review_batch, data_type = data_type)

  # ---- Split into cache hits (unchanged inputs since last review) and rows
  # that genuinely need a fresh LLM call -----------------------------------
  cache <- .load_accession_review_cache(cache_dir)
  cache_match <- match(
    paste(review_batch$accession, review_batch$.fingerprint),
    paste(cache$accession, cache$input_fingerprint)
  )
  is_cache_hit <- !is.na(cache_match)

  cached_out <- if (any(is_cache_hit)) {
    ch <- cache[cache_match[is_cache_hit], , drop = FALSE]
    data.frame(
      accession = review_batch$accession[is_cache_hit],
      accession_likely_explanation = ch$accession_likely_explanation,
      accession_review_confidence = ch$accession_review_confidence,
      accession_review_comment = ch$accession_review_comment,
      accession_review_cache_hit = TRUE,
      stringsAsFactors = FALSE
    )
  } else {
    NULL
  }

  needs_review <- review_batch[!is_cache_hit, , drop = FALSE]

  if (verbose) {
    message(sprintf(
      "  %d of %d in-scope accession(s) from cache, %d to review.",
      sum(is_cache_hit), nrow(review_batch), nrow(needs_review)
    ))
  }

  prompt_log <- new.env(parent = emptyenv())
  fresh_out <- NULL

  if (nrow(needs_review) > 0L) {
    n_acc <- nrow(needs_review)
    tpc <- min(taxa_per_call, n_acc)
    batch_idx <- split(seq_len(n_acc), ceiling(seq_len(n_acc) / tpc))
    n_batches <- length(batch_idx)

    if (verbose) {
      message(sprintf("  %d LLM call(s) needed (taxa_per_call = %d).", n_batches, taxa_per_call))
    }

    batch_results <- vector("list", n_batches)

    for (b in seq_along(batch_idx)) {
      acc_batch <- needs_review[batch_idx[[b]], , drop = FALSE]

      if (verbose) {
        message(sprintf(
          "  Calling LLM (batch %d/%d, %d accession(s))...",
          b, n_batches, nrow(acc_batch)
        ))
      }

      batch_out <- .review_accession_batch_with_retry(
        acc_batch, llm_fn, max_tokens, verbose, pause_seconds,
        batch_label = as.character(b), max_retries = max_retries, prompt_log = prompt_log,
        local_min_overlap = local_min_overlap, data_type = data_type
      )
      batch_out$accession_review_cache_hit <- FALSE
      batch_results[[b]] <- batch_out

      # ---- Incremental cache write: persist THIS batch's reviews now,
      # matching evaluate_reference_accessions()'s own per-chunk design --
      # an interruption partway through a large review run only loses
      # whatever batch was still in flight. A row with NA accession_likely_
      # explanation never got a real LLM answer (a hard llm_fn error, an
      # unparseable response, or an accession the LLM omitted entirely --
      # unlike accession_review_comment, this field is never legitimately
      # null by prompt design) -- excluded from the cache write so a future
      # call retries it instead of treating a failure as a permanent verdict.
      fp_for_batch <- acc_batch$.fingerprint[match(batch_out$accession, acc_batch$accession)]
      new_cache_rows <- data.frame(
        accession = batch_out$accession, input_fingerprint = fp_for_batch,
        accession_likely_explanation = batch_out$accession_likely_explanation,
        accession_review_confidence = batch_out$accession_review_confidence,
        accession_review_comment = batch_out$accession_review_comment,
        reviewed_at = Sys.time(),
        stringsAsFactors = FALSE
      )
      new_cache_rows <- new_cache_rows[!is.na(new_cache_rows$accession_likely_explanation), ,
        drop = FALSE
      ]
      if (nrow(new_cache_rows) > 0L) {
        # Supersede on the PAIR the lookup keys on, not on the accession. One
        # accession can be screened under two different inputs -- a mitogenome
        # carries several markers, and each marker's screen fingerprints
        # different columns -- and evicting by accession alone deleted the
        # other marker's verdict, which the lookup above could then never hit.
        # The result was an accession re-asked on every run, at a fresh LLM
        # call each time and with no guarantee the verdict came back the same.
        # Rows left behind under a superseded fingerprint are unreachable
        # rather than wrong, and their number is bounded by the distinct
        # inputs an accession has been screened under.
        cache_key_new <- paste(new_cache_rows$accession, new_cache_rows$input_fingerprint)
        cache <- cache[!(paste(cache$accession, cache$input_fingerprint) %in% cache_key_new), ,
          drop = FALSE
        ]
        cache <- rbind(cache, new_cache_rows)
        .save_accession_review_cache(cache_dir, cache)
      }

      if (b < n_batches) Sys.sleep(pause_seconds)
    }

    fresh_out <- do.call(rbind, batch_results)
  }

  review_out <- do.call(rbind, Filter(Negate(is.null), list(cached_out, fresh_out)))
  rownames(review_out) <- NULL

  if (verbose) {
    message(sprintf(
      "  Review complete. %d accession(s) reviewed (%d from cache, %d fresh).",
      nrow(review_out), sum(is_cache_hit), nrow(needs_review)
    ))
  }

  # A plain match()-based single-row update -- safe because 'accession' in
  # evaluated_df is required to be unique (checked above, warned otherwise).
  idx <- match(review_out$accession, evaluated_df$accession)
  evaluated_df$accession_likely_explanation[idx] <- review_out$accession_likely_explanation
  evaluated_df$accession_review_confidence[idx] <- review_out$accession_review_confidence
  evaluated_df$accession_review_comment[idx] <- review_out$accession_review_comment
  evaluated_df$accession_review_cache_hit[idx] <- review_out$accession_review_cache_hit

  attr(evaluated_df, "llm_prompts") <- as.list(prompt_log)

  # Rows that were in scope for review and came back with no verdict. Every
  # failure path above -- a failing llm_fn, an empty or unparseable response, a
  # response missing the accession field, and an accession the model simply
  # omitted -- fills NA defaults and carries on, so without this the run ends
  # looking successful and the screen's verdict is silently absent rather than
  # negative. These accessions are never written to the cache, so re-running
  # recovers them.
  reviewed_acc <- review_batch$accession
  unreviewed_acc <- reviewed_acc[
    is.na(evaluated_df$accession_likely_explanation[match(reviewed_acc, evaluated_df$accession)])
  ]
  attr(evaluated_df, "unreviewed_accessions") <- unreviewed_acc
  attr(evaluated_df, "n_unreviewed_accessions") <- length(unreviewed_acc)

  if (length(unreviewed_acc) > 0L && !identical(on_unreviewed, "ignore")) {
    what_happened <- sprintf(paste0(
      "%d of %d accession(s) in scope have NO LLM review verdict (budget: up ",
      "to %d re-ask(s) per batch; a batch stops early when a re-ask recovers ",
      "nothing, so the per-batch messages above report what each actually ",
      "spent):\n  %s"
    ), length(unreviewed_acc), n_scope_acc, max_retries,
    paste(utils::head(unreviewed_acc, 10L), collapse = "\n  ")
    )
    if (length(unreviewed_acc) > 10L) {
      what_happened <- paste0(
        what_happened,
        sprintf("\n  ... and %d more", length(unreviewed_acc) - 10L)
      )
    }
    what_to_do <- paste0(
      "\nThese rows carry NA in every accession_review_ column, which reads as\n",
      "  \"not reviewed\" and not as \"reviewed and found acceptable\". No verdict\n",
      "  means NO override: resolve_review_overrides() returns only accessions\n",
      "  with an affirmative keep explanation, so removal -- if it is enabled --\n",
      "  decides on the screen's own verdict, as if the review had never run.\n",
      "  Under the default gate = \"action\" that means an accession goes only if\n",
      "  its reference_action is \"remove\"; an \"insufficient_independent_evidence\"\n",
      "  flag alone removes nothing unless remove_insufficient_evidence = TRUE.\n",
      "  Re-running normally recovers them (an unreviewed accession is never\n",
      "  cached). They are named here and in\n",
      "  attr(result, \"unreviewed_accessions\")."
    )
    stop_advice <- paste0(
      "\n  To continue past this instead of stopping, use on_unreviewed =\n",
      "  \"warn\" (the default) or \"ignore\"."
    )
    if (identical(on_unreviewed, "error")) {
      stop(paste0(what_happened, what_to_do, stop_advice), call. = FALSE)
    }
    warning(paste0(what_happened, what_to_do), call. = FALSE)
    # warning() is deferred to the end of the run under Rscript, so this is
    # the only timely signal; a pointer, not a second copy of the list.
    if (verbose) {
      message(sprintf(
        "\n!! %d accession(s) in scope have NO LLM review verdict -- see the warning for the list, or attr(result, \"unreviewed_accessions\").\n",
        length(unreviewed_acc)
      ))
    }
  }

  evaluated_df
}


# ==============================================================================
# Internal helpers
# ==============================================================================

#' Build LLM Prompt for a Batch of Flagged-Accession Second-Look Reviews
#'
#' Lifts its explanatory content directly from
#' `inst/reference_accession_evaluation_guide.md` -- the same 5-category
#' decision framework and worked real examples a human reviewer already
#' uses, not re-derived from scratch. Keep in sync with that guide if it's
#' updated.
#' @noRd
.build_accession_review_prompt <- function(acc_batch, local_min_overlap = NULL, data_type = "sequence") {
  if (!identical(data_type, "sequence")) {
    return(.build_item_review_prompt(acc_batch, data_type))
  }
  guide_block <- paste0(
    "You are an expert molecular systematist doing a second-look review of ",
    "flagged NCBI reference accessions for a DNA barcode reference-database ",
    "quality-control pipeline (TaxaMatch::evaluate_reference_accessions()).\n\n",
    "BACKGROUND: for each accession, the pipeline BLASTs its own deposited ",
    "sequence against a broad NCBI database, keeps independent hits (not from ",
    "the same submission batch), and asks whether the closest independent hits ",
    "agree with the accession's own listed taxon at family rank or finer. ",
    "hierarchy_flag = \"incongruent\" means most of the closest independent ",
    "evidence DISAGREES -- but this can mean several structurally different ",
    "things, which is exactly what you are being asked to help distinguish:\n\n",
    "1. GENUINE MISLABEL (real problem): best_disagreeing_pident is very high ",
    "(~98-100%) and congruent_evidence_exists_anywhere is false (or true but at ",
    "much lower identity than the disagreeing hit) -- the deposited sequence is ",
    "nearly identical to something in a completely different family/order.\n",
    "2. POOR MARKER RESOLVING POWER (not a mislabel -- correctly flagged, just ",
    "for a different reason): best_disagreeing_pident is high AND several real, ",
    "taxonomically diverse independent hits disagree (not just one), often at ",
    "moderate-to-high identity (~93-96%) -- the marker/amplicon genuinely ",
    "doesn't discriminate this lineage well from several unrelated families. ",
    "Real example: Stereolepis doederleini's amplicon-trimmed 12S region ",
    "doesn't discriminate it from 4 unrelated families at 94.9-95.9% identity -- ",
    "a correctly-earned flag, not a mislabel.\n",
    "3. SISTER-FAMILY OR THIN-COVERAGE ARTIFACT (weak signal, likely not a ",
    "mislabel): finest_common_rank reports a real coarser agreement (e.g. ",
    "\"order\") rather than being entirely absent, and best_disagreeing_pident ",
    "is only moderate (~85-92%) -- the closest independent hits are a sister ",
    "clade within the same order, at an identity level unremarkable for a ",
    "conserved/poorly-resolving marker with thin database coverage at the ",
    "listed rank.\n",
    "4. HYBRID-CROSS OR INFORMAL-SPECIMEN-CODE ARTIFACT: listed_taxon may be a ",
    "nomenclatural hybrid formula (e.g. \"Ctenopharyngodon idella x ",
    "Megalobrama amblycephala\", a known Chinese aquaculture hybrid) or an ",
    "informal specimen code standing in for a real species name (e.g. ",
    "\"Serranidae sp. JL-2015\", a family name plus a specimen code, not a real ",
    "binomial) -- best_disagreeing_taxon may itself be one of these. ",
    "Recognizing either from taxonomic knowledge is exactly the kind of thing ",
    "you can add that the statistical check alone cannot.\n\n",
    "Your job is NOT to override hierarchy_flag or decide whether to remove the ",
    "accession -- a human reads your comment before acting on it. Bring any real ",
    "taxonomic-literature knowledge you have (known hybrid crosses, recent ",
    "species splits/synonymies, informal specimen-code conventions) that the ",
    "numeric columns alone can't capture.\n"
  )

  acc_lines <- vapply(seq_len(nrow(acc_batch)), function(i) {
    row <- acc_batch[i, ]
    add_if <- function(col, fmt) {
      if (col %in% names(row) && !is.na(row[[col]])) sprintf(fmt, row[[col]]) else NULL
    }
    parts <- c(
      sprintf("listed_taxon=\"%s\"", row$listed_taxon),
      sprintf("hierarchy_flag=%s", row$hierarchy_flag),
      add_if("finest_common_rank", "finest_common_rank=%s"),
      add_if("best_agreeing_pident", "best_agreeing_pident=%.1f"),
      add_if("best_disagreeing_pident", "best_disagreeing_pident=%.1f"),
      add_if("best_disagreeing_taxon", "best_disagreeing_taxon=\"%s\""),
      add_if("congruent_evidence_exists_anywhere", "congruent_evidence_exists_anywhere=%s"),
      add_if("congruent_evidence_best_pident", "congruent_evidence_best_pident=%.1f"),
      add_if("taxonomy_resolution_source", "taxonomy_resolution_source=%s"),
      add_if("listed_taxon_is_species", "listed_taxon_is_species=%s"),
      add_if("n_independent_top_matches", "n_independent_top_matches=%d"),
      add_if("n_top_matches_available", "n_top_matches_available=%d"),
      add_if(
        "frac_independent_below_min_congruent_rank",
        "frac_independent_below_min_congruent_rank=%.2f"
      )
    )
    # Local corroboration: one additive line when the columns
    # are present and populated -- the caller's own reference set is
    # evidence the BLAST diagnostics above cannot see (the
    # primer-inclusive blind spot).
    local_line <- NULL
    if (all(.ACCESSION_REVIEW_LOCAL_COLS %in% names(row)) &&
      !is.na(row$local_n_independent_conspecific) &&
      !is.na(row$local_best_independent_pident)) {
      overlap_txt <- if (!is.null(local_min_overlap) && is.finite(local_min_overlap)) {
        sprintf("over >= %d%% of the amplicon", as.integer(round(100 * local_min_overlap)))
      } else {
        "over the required amplicon overlap"
      }
      local_line <- sprintf(
        "local reference set: %d independent conspecific(s), best identity %.1f%% %s",
        as.integer(row$local_n_independent_conspecific),
        row$local_best_independent_pident, overlap_txt
      )
    }
    sprintf(
      "- accession=%s: %s", row$accession,
      paste(c(unlist(parts), local_line), collapse = ", ")
    )
  }, character(1))

  paste0(
    guide_block, "\n",
    "TASK: review each flagged accession below and return a JSON array with one ",
    "object per accession. Return ONLY the JSON array -- no markdown fences, no ",
    "explanation before or after.\n\n",
    "Each object must have these fields:\n",
    "  \"accession\": the exact accession as provided,\n",
    "  \"accession_likely_explanation\": one of \"genuine_mislabel\", ",
    "\"poor_marker_resolution\", \"sister_family_thin_coverage\", ",
    "\"hybrid_or_specimen_code_artifact\", \"uncertain\",\n",
    "  \"accession_review_confidence\": one of \"high\", \"moderate\", \"low\",\n",
    "  \"accession_review_comment\": a brief free-text note (1-3 sentences), or null\n\n",
    "GUIDELINES:\n",
    "- If listed_taxon_is_species is false, that's a separate, orthogonal problem ",
    "(the reference can't discriminate at species level regardless of ",
    "hierarchy_flag) -- say so plainly in the comment rather than forcing it into ",
    "one of the 4 disagreement categories above.\n",
    "- Be conservative with \"genuine_mislabel\" -- only use it when the identity ",
    "and pattern genuinely point that way, not just because hierarchy_flag is ",
    "\"incongruent\".\n",
    "- If uncertain, use \"uncertain\" with \"low\" or \"moderate\" confidence ",
    "rather than forcing a specific category.\n\n",
    "ACCESSIONS TO REVIEW:\n",
    paste(acc_lines, collapse = "\n")
  )
}


#' Build the LLM prompt for a batch of image or sound reference items
#'
#' The modality guide for `review_flagged_accessions(data_type = "image" |
#' "acoustic")`. A flagged item's label is judged against its species'
#' measured confusion profile: a systematic resemblance (mimicry, convergent
#' calls, a cryptic pair) means the label is right; a one-off departure is a
#' mislabel or an uninformative item. Optional columns are shown when present:
#' `top_labels`, `profile_summary`, `in_profile_partners`,
#' `independence_group` (see `.ITEM_REVIEW_PROFILE_COLS`).
#' @noRd
.build_item_review_prompt <- function(acc_batch, data_type = c("image", "acoustic")) {
  data_type <- match.arg(data_type)
  item_word <- if (data_type == "image") "image" else "recording"
  guide_block <- paste0(
    "You are an expert taxonomist and naturalist doing a second-look review of ",
    "flagged reference ", item_word, "s in a labelled validation set used to calibrate an ",
    if (data_type == "image") "image classifier" else "acoustic classifier (e.g. a bird-song recognizer)",
    " (TaxaLikely::train_likelihood_model(expected_confusion = \"phylogeny_or_profile\")).\n\n",
    "BACKGROUND: each ", item_word, " has a listed species (its label) and the classifier's top ",
    "returned labels with scores. The screen asks whether those top labels agree with the listed ",
    "species: either related (same family or finer) or in that species' MEASURED CONFUSION ",
    "PROFILE, i.e. labels that several independent other ", item_word, "s of the same species ",
    "also score as. hierarchy_flag = \"incongruent\" means most of this ", item_word, "'s top labels ",
    "are neither. For images and sounds, similarity does not follow relatedness reliably, so a ",
    "flag can mean structurally different things:\n\n",
    "1. GENUINE MISLABEL: this ", item_word, " is not the listed species. Its top labels match ",
    "what another species looks or sounds like, and the listed species' other ", item_word,
    "s do not score that way (the departure is one-off, not in the profile).\n",
    "2. SYSTEMATIC CONFUSION (the label is right): the listed species is known to resemble the ",
    "labels it scores as: Batesian or Muellerian mimicry (a hoverfly scored as a wasp), vocal ",
    "mimicry (a mockingbird scored as the species it imitates), convergent calls or plumage, or a ",
    "cryptic pair. Use your knowledge of such resemblances; the profile summary says how often the ",
    "listed species' other ", item_word, "s do the same.\n",
    "3. POOR ITEM QUALITY (the label is right): the ", item_word, " is uninformative ",
    if (data_type == "image") "(blurred, distant, partial, the wrong life stage or sex, several animals in frame)" else "(noisy, faint, clipped, overlapping songs, a call rather than the song)",
    ", so its scores say little about its identity.\n",
    "4. UNCERTAIN: none of the above can be told apart from the information given.\n\n",
    "Your job is NOT to decide removal -- a person reads your comment before acting on it.\n"
  )
  acc_lines <- vapply(seq_len(nrow(acc_batch)), function(i) {
    row <- acc_batch[i, ]
    add_if <- function(col, fmt) {
      if (col %in% names(row) && !is.na(row[[col]])) sprintf(fmt, row[[col]]) else NULL
    }
    parts <- c(
      sprintf("listed_taxon=\"%s\"", row$listed_taxon),
      sprintf("hierarchy_flag=%s", row$hierarchy_flag),
      add_if("top_labels", "top_labels=[%s]"),
      add_if("best_disagreeing_taxon", "best_disagreeing_label=\"%s\""),
      add_if("best_disagreeing_pident", "best_disagreeing_score=%.1f%%"),
      add_if("best_agreeing_pident", "best_agreeing_score=%.1f%%"),
      add_if("n_independent_top_matches", "n_top_labels=%d"),
      add_if("frac_independent_below_min_congruent_rank", "frac_top_labels_out_of_profile=%.2f"),
      add_if("profile_summary", "species_profile=[%s]"),
      add_if("in_profile_partners", "measured_confusion_partners=\"%s\""),
      add_if("independence_group", "session=%s")
    )
    sprintf("- accession=%s: %s", row$accession, paste(unlist(parts), collapse = ", "))
  }, character(1))
  cats <- .review_explanations(data_type)
  paste0(
    guide_block, "\n",
    "TASK: review each flagged ", item_word, " below and return a JSON array with one ",
    "object per item. Return ONLY the JSON array -- no markdown fences, no ",
    "explanation before or after.\n\n",
    "Each object must have these fields:\n",
    "  \"accession\": the exact accession (item id) as provided,\n",
    "  \"accession_likely_explanation\": one of ",
    paste0("\"", cats, "\"", collapse = ", "), ",\n",
    "  \"accession_review_confidence\": one of \"high\", \"moderate\", \"low\",\n",
    "  \"accession_review_comment\": a brief free-text note (1-3 sentences), or null\n\n",
    "GUIDELINES:\n",
    "- Use \"systematic_confusion\" only for a resemblance you can name (the complex, the ",
    "model species, the shared call), or one the species profile shows; say which in the comment.\n",
    "- Be conservative with \"genuine_mislabel\" -- a departure the profile already shows is ",
    "not one.\n",
    "- If uncertain, use \"uncertain\" with \"low\" or \"moderate\" confidence.\n\n",
    "ITEMS TO REVIEW:\n",
    paste(acc_lines, collapse = "\n")
  )
}


#' Call LLM for One Accession-Review Batch, Retrying Smaller Sub-batches on
#' Truncation/Failure
#'
#' Mirrors `TaxaFlag::review_assignments()`'s
#' `.review_batch_with_retry()`/`.parse_review_response()` design exactly
#' (same retry-by-halving strategy, same reasoning for why a hard `llm_fn`
#' error is never retried this way) -- see that function's own roxygen for
#' the full rationale. Not shared code (TaxaMatch must not depend on
#' TaxaFlag, matching this ecosystem's documented dependency direction), but
#' deliberately the same shape.
#' @noRd
.review_accession_batch_with_retry <- function(acc_batch, llm_fn, max_tokens, verbose,
                                               pause_seconds, batch_label, max_retries,
                                               depth = 0L, prompt_log = NULL,
                                               local_min_overlap = NULL, data_type = "sequence") {
  prompt <- .build_accession_review_prompt(acc_batch, local_min_overlap = local_min_overlap, data_type = data_type)
  if (!is.null(prompt_log)) assign(batch_label, prompt, envir = prompt_log)

  call_error <- NULL
  raw <- tryCatch(
    if (is.null(max_tokens)) llm_fn(prompt) else llm_fn(prompt, max_tokens = max_tokens),
    error = function(e) {
      call_error <<- conditionMessage(e)
      NULL
    }
  )

  if (!is.null(call_error)) {
    warning(sprintf(
      "LLM call failed for accession-review batch %s: %s. Using NA defaults.",
      batch_label, call_error
    ), call. = FALSE)
    result <- .parse_accession_review_response(NULL, acc_batch, data_type = data_type)
    attr(result, "status") <- NULL
    attr(result, "pending_warnings") <- NULL
    return(result)
  }

  parsed <- .parse_accession_review_response(raw, acc_batch, data_type = data_type)
  status <- attr(parsed, "status")
  pending <- attr(parsed, "pending_warnings")

  can_retry <- status %in% c("truncated", "failed") &&
    depth < max_retries && nrow(acc_batch) > 1L

  if (can_retry) {
    if (verbose) {
      message(sprintf(
        "  Accession-review batch %s %s (%d accession(s)) -- retrying as smaller sub-batches...",
        batch_label, if (status == "failed") "returned no usable content" else "was truncated",
        nrow(acc_batch)
      ))
    }
    mid <- ceiling(nrow(acc_batch) / 2)
    left <- acc_batch[seq_len(mid), , drop = FALSE]
    right <- acc_batch[(mid + 1L):nrow(acc_batch), , drop = FALSE]

    left_result <- .review_accession_batch_with_retry(
      left, llm_fn, max_tokens, verbose, pause_seconds,
      paste0(batch_label, "a"), max_retries, depth + 1L, prompt_log,
      local_min_overlap = local_min_overlap, data_type = data_type
    )
    Sys.sleep(pause_seconds)
    right_result <- .review_accession_batch_with_retry(
      right, llm_fn, max_tokens, verbose, pause_seconds,
      paste0(batch_label, "b"), max_retries, depth + 1L, prompt_log,
      local_min_overlap = local_min_overlap, data_type = data_type
    )
    return(rbind(left_result, right_result))
  }

  for (w in pending) warning(w, call. = FALSE)
  attr(parsed, "status") <- NULL
  attr(parsed, "pending_warnings") <- NULL
  parsed
}


#' Parse LLM Accession-Review Response
#'
#' Never calls `warning()` directly -- returns the parsed result with two
#' attributes (`status`, `pending_warnings`) so
#' `.review_accession_batch_with_retry()` can decide whether to retry with a
#' smaller batch before emitting anything. Mirrors
#' `TaxaFlag::review_assignments()`'s `.parse_review_response()`.
#' @noRd
.parse_accession_review_response <- function(response, acc_batch, data_type = "sequence") {
  expected_acc <- acc_batch$accession

  make_default <- function(accessions = expected_acc) {
    data.frame(
      accession = accessions,
      accession_likely_explanation = NA_character_,
      accession_review_confidence = NA_character_,
      accession_review_comment = NA_character_,
      stringsAsFactors = FALSE
    )
  }

  .with_status <- function(result, status, pending_warnings = character(0)) {
    attr(result, "status") <- status
    attr(result, "pending_warnings") <- pending_warnings
    result
  }

  if (is.null(response) || !nzchar(trimws(response))) {
    return(.with_status(
      make_default(), "failed",
      "Empty LLM response. Returning NA defaults."
    ))
  }

  cleaned <- trimws(response)

  if (grepl("```", cleaned)) {
    fenced <- sub("(?s).*?```(?:json)?\\s*", "", cleaned, perl = TRUE)
    fenced <- sub("(?s)\\s*```.*", "", fenced, perl = TRUE)
    fenced <- trimws(fenced)
  } else {
    fenced <- cleaned
  }

  parsed <- tryCatch(
    jsonlite::fromJSON(fenced, simplifyDataFrame = TRUE),
    error = function(e) NULL
  )

  if (is.null(parsed) || !is.data.frame(parsed)) {
    arr_str <- sub("(?s).*?(\\[\\s*\\{[\\s\\S]*\\}\\s*\\]).*", "\\1", cleaned, perl = TRUE)
    parsed <- tryCatch(
      jsonlite::fromJSON(arr_str, simplifyDataFrame = TRUE),
      error = function(e) NULL
    )
  }

  if (is.null(parsed) || !is.data.frame(parsed)) {
    parsed <- .recover_truncated_accession_json(fenced)
  }

  if (is.null(parsed) || !is.data.frame(parsed) || nrow(parsed) == 0L) {
    n <- nchar(trimws(response))
    tail_str <- if (n > 200L) substr(trimws(response), max(1L, n - 200L), n) else trimws(response)
    return(.with_status(make_default(), "failed", sprintf(
      paste0(
        "Could not parse LLM accession-review response as JSON. Returning NA defaults.\n",
        "  Response length: %d chars; ends with: ...%s"
      ),
      n, tail_str
    )))
  }

  pending <- character(0)
  status <- "complete"

  n_recovered <- nrow(parsed)
  n_expected <- length(expected_acc)
  if (n_recovered < n_expected) {
    status <- "truncated"
    pending <- c(pending, sprintf(
      "LLM accession-review response was truncated. Recovered %d of %d accessions from partial JSON.",
      n_recovered, n_expected
    ))
  }

  if (!"accession" %in% names(parsed)) {
    return(.with_status(
      make_default(), "failed",
      "LLM accession-review response missing 'accession' field. Returning NA defaults."
    ))
  }

  .safe_col <- function(df, col_name) {
    if (col_name %in% names(df)) {
      vals <- as.character(df[[col_name]])
      vals[vals %in% c("null", "NULL", "NA")] <- NA_character_
      vals
    } else {
      rep(NA_character_, nrow(df))
    }
  }

  valid_explanations <- .review_explanations(data_type)

  result <- data.frame(
    accession = as.character(parsed$accession),
    accession_likely_explanation = .safe_col(parsed, "accession_likely_explanation"),
    accession_review_confidence = .safe_col(parsed, "accession_review_confidence"),
    accession_review_comment = .safe_col(parsed, "accession_review_comment"),
    stringsAsFactors = FALSE
  )

  # One vocabulary for both modalities: for a sequence, "systematic_confusion"
  # (the label is right; the marker cannot separate the pair) is the existing
  # "poor_marker_resolution", so the rank sanity check of
  # resolve_review_overrides() still applies to it.
  if (identical(data_type, "sequence")) {
    syn <- result$accession_likely_explanation %in% "systematic_confusion"
    result$accession_likely_explanation[syn] <- "poor_marker_resolution"
  }
  # An LLM occasionally invents a category outside the requested enum --
  # normalised to "uncertain" rather than left as free-form text a caller
  # would have to defensively re-validate before using this column in a
  # table/filter.
  bad_explanation <- !is.na(result$accession_likely_explanation) &
    !result$accession_likely_explanation %in% valid_explanations
  if (any(bad_explanation)) {
    result$accession_likely_explanation[bad_explanation] <- "uncertain"
  }

  # Normalise trailing punctuation/whitespace before exact-matching back to
  # the requested accessions -- mirrors review_assignments()'s own
  # taxon-name normalisation, applied to accession strings instead.
  .norm <- function(x) toupper(trimws(gsub("[.,;:]+$", "", trimws(x))))
  expected_norm <- .norm(expected_acc)

  unmatched_idx <- which(!result$accession %in% expected_acc)
  if (length(unmatched_idx) > 0L) {
    result_norm <- .norm(result$accession)
    remapped <- character(0)
    for (i in unmatched_idx) {
      hit <- which(expected_norm == result_norm[i])
      if (length(hit) == 1L) {
        remapped <- c(remapped, sprintf("'%s' -> '%s'", result$accession[i], expected_acc[hit]))
        result$accession[i] <- expected_acc[hit]
      }
    }
    if (length(remapped) > 0L) {
      pending <- c(pending, sprintf(
        "LLM returned %d accession(s) that required normalised matching: %s",
        length(remapped), paste(remapped, collapse = "; ")
      ))
    }
  }

  missing_acc <- setdiff(expected_acc, result$accession)
  if (length(missing_acc) > 0L) {
    pending <- c(pending, sprintf(
      "LLM omitted %d accession(s). Filling with NA defaults: %s",
      length(missing_acc), paste(missing_acc, collapse = ", ")
    ))
    result <- rbind(result, make_default(missing_acc))
  }

  result <- result[result$accession %in% expected_acc, , drop = FALSE]
  result <- result[!duplicated(result$accession), , drop = FALSE]

  .with_status(result, status, pending)
}


#' Recover Parseable Objects from Truncated Accession-Review JSON Array
#' @noRd
.recover_truncated_accession_json <- function(text) {
  if (is.null(text) || !nzchar(trimws(text))) {
    return(NULL)
  }

  arr_start <- regexpr("\\[", text)
  if (arr_start < 0L) {
    return(NULL)
  }

  text_from_arr <- substring(text, arr_start)
  brace_positions <- gregexpr("\\}", text_from_arr)[[1]]
  if (brace_positions[1] < 0L) {
    return(NULL)
  }

  for (i in rev(seq_along(brace_positions))) {
    candidate <- paste0(substring(text_from_arr, 1L, brace_positions[i]), "\n]")
    parsed <- tryCatch(
      jsonlite::fromJSON(candidate, simplifyDataFrame = TRUE),
      error = function(e) NULL
    )
    if (is.data.frame(parsed) && nrow(parsed) > 0L) {
      return(parsed)
    }
  }

  NULL
}

#' Derive Removal Overrides from an LLM Second-Look Review
#'
#' Bridges [review_flagged_accessions()]'s LLM-based second-look verdicts to
#' [remove_incongruent_references()]'s `override_accessions` argument,
#' automating a "remove everything flagged by default, but let a specific
#' reviewed explanation override that default for the one accession it
#' actually applies to" pipeline -- rather than choosing between removing
#' every flagged accession (including real, correctly-labeled records the
#' raw BLAST verdict can't distinguish from a genuine mislabel) or removing
#' nothing until every flag has been manually reviewed.
#'
#' @section Real motivating case:
#' A real GreatLakes match-candidate screen flagged `Stereolepis
#' doederleini` (`LC649807`) `hierarchy_flag = "incongruent"`. A separate,
#' earlier investigation into this exact accession found it is very likely
#' a correctly-labeled record with genuinely poor marker resolution at this
#' rank, not a real mislabel -- exactly the ambiguity
#' [remove_incongruent_references()]'s own `@section Use
#' flag_incongruent_references() first` documents. This function is the
#' automated version of applying that finding: run
#' [review_flagged_accessions()] once, and any accession the LLM
#' categorizes as something other than a genuine mislabel is kept, without
#' needing a human to individually re-decide each one every time the
#' pipeline re-runs.
#'
#' @param review_result Data frame. Output of [review_flagged_accessions()]
#'   (must have `accession`, `accession_likely_explanation`,
#'   `accession_review_confidence` columns).
#' @param keep_explanations Character vector (default
#'   `c("poor_marker_resolution", "sister_family_thin_coverage",
#'   "hybrid_or_specimen_code_artifact", "systematic_confusion",
#'   "poor_item_quality")`; the last two are the image and sound categories,
#'   which a sequence review never returns) -- the
#'   `accession_likely_explanation` values that should override an automatic
#'   removal. Deliberately excludes `"uncertain"` from the default: an LLM
#'   verdict that is ITSELF uncertain should not automatically override a
#'   hard BLAST-based `"incongruent"` flag -- pass `"uncertain"` explicitly
#'   if you want to trust it too. `"genuine_mislabel"` is never included
#'   (that verdict CONFIRMS removal, it never overrides it).
#' @param resolution_rank Character or `NULL` (default `"order"`). A
#'   `"poor_marker_resolution"` or `"sister_family_thin_coverage"` explanation
#'   only overrides a removal when the accession still agrees with its hits
#'   at this rank or finer (`finest_common_rank`): a marker's resolving power
#'   can only fail between close relatives. `NULL` disables the check, which
#'   is also skipped when `review_result` has no `finest_common_rank` column.
#'   It applies to the two sequence categories only: an image or sound item
#'   reviewed `"systematic_confusion"` (a mimic) shares nothing finer than
#'   order or class with its model by construction, so no rank bound applies.
#' @param min_confidence Character vector (default `c("high", "moderate")`).
#'   Only a `accession_review_confidence` value in this set is trusted as an
#'   override -- a `"low"`-confidence review falls through to removal
#'   (the same conservative-default behavior as an unreviewed accession),
#'   even if its `accession_likely_explanation` is in `keep_explanations`.
#'
#' @return Character vector of accessions to pass directly as
#'   `remove_incongruent_references(override_accessions = ...)`.
#'
#' @seealso [review_flagged_accessions()], [remove_incongruent_references()]
#'
#' @examples
#' \dontrun{
#' evaluation <- evaluate_reference_accessions(accessions_to_screen)
#' review <- review_flagged_accessions(evaluation, llm_fn = my_llm_fn)
#' overrides <- resolve_review_overrides(review)
#' match_df_clean <- remove_incongruent_references(match_df, evaluation,
#'   override_accessions = overrides
#' )
#' }
#'
#' @export
resolve_review_overrides <- function(review_result,
                                     keep_explanations = c(
                                       "poor_marker_resolution",
                                       "sister_family_thin_coverage",
                                       "hybrid_or_specimen_code_artifact",
                                       "systematic_confusion",
                                       "poor_item_quality"
                                     ),
                                     min_confidence = c("high", "moderate"),
                                     resolution_rank = "order") {
  if (!is.data.frame(review_result)) {
    stop("review_result must be a data frame.", call. = FALSE)
  }
  needed <- c("accession", "accession_likely_explanation", "accession_review_confidence")
  missing_cols <- setdiff(needed, names(review_result))
  if (length(missing_cols) > 0L) {
    stop(sprintf(
      "review_result is missing required columns: %s",
      paste(missing_cols, collapse = ", ")
    ), call. = FALSE)
  }
  if (!is.character(keep_explanations) || length(keep_explanations) == 0L) {
    stop("keep_explanations must be a non-empty character vector.", call. = FALSE)
  }
  if (!is.character(min_confidence) || length(min_confidence) == 0L) {
    stop("min_confidence must be a non-empty character vector.", call. = FALSE)
  }
  if ("genuine_mislabel" %in% keep_explanations) {
    stop(
      "keep_explanations cannot include \"genuine_mislabel\" -- that verdict ",
      "confirms removal, it never overrides it.",
      call. = FALSE
    )
  }

  if (!is.null(resolution_rank) &&
    (!is.character(resolution_rank) || length(resolution_rank) != 1L ||
      !resolution_rank %in% TaxaTools::standard_ranks)) {
    stop(sprintf(
      "resolution_rank must be NULL or one of: %s",
      paste(TaxaTools::standard_ranks, collapse = ", ")
    ), call. = FALSE)
  }

  keep_mask <- !is.na(review_result$accession_likely_explanation) &
    review_result$accession_likely_explanation %in% keep_explanations &
    !is.na(review_result$accession_review_confidence) &
    review_result$accession_review_confidence %in% min_confidence

  # A resolution-limit explanation ("the marker cannot separate these") is
  # only possible between close relatives. If the accession shares nothing
  # finer than class with its disagreeing hits, no marker limit explains it,
  # whatever the reviewer said. Real case: nine Lutjanus johnii 12S records
  # (KF578442-50) reviewed as "poor_marker_resolution" at moderate confidence
  # while sharing only class with their hits, and 80-85% identical to both
  # L. johnii mitogenomes. Applied only when finest_common_rank is present.
  resolution_limited <- review_result$accession_likely_explanation %in%
    c("poor_marker_resolution", "sister_family_thin_coverage")
  if (!is.null(resolution_rank) && "finest_common_rank" %in% names(review_result)) {
    ranks <- TaxaTools::standard_ranks
    shared_idx <- match(review_result$finest_common_rank, ranks)
    close_enough <- !is.na(shared_idx) & shared_idx >= match(resolution_rank, ranks)
    keep_mask <- keep_mask & (!resolution_limited | close_enough)
  }

  unique(review_result$accession[keep_mask])
}

# ==============================================================================
# assign_scores()
# ==============================================================================

utils::globalVariables(c(
  "score_norm", "score_softmax",
  "score_likelihood", "score_likelihood_mean",
  "score_likelihood_sd", "score_method"
))

#' Assign score_likelihood values to a hypotheses data frame
#'
#' Converts raw match scores (or absence of scores) into the
#' \code{score_likelihood} column required by \code{TaxaAssign::compute_posterior()}.
#' Works on the expanded hypotheses data frame produced by
#' [unreferenced_candidates()].
#'
#' @details
#' \strong{score_type values:}
#' \describe{
#'   \item{\code{"none"}}{No score column available.  All rows receive
#'     \code{score_likelihood = 1.0} (uniform / degenerate likelihoods).
#'     Posteriors are proportional to priors.}
#'   \item{\code{"direct"}}{Passes \code{score_col} through unchanged as
#'     \code{score_likelihood}.  Rows with \code{NA} scores receive
#'     \code{score_likelihood = 1.0}.  Intended for use after
#'     [restore_suppressed_candidates()], which pre-imputes scores for
#'     restored rows.  No per-observation aggregation is performed.}
#'   \item{\code{"probability"}}{Neural-net scores already on a 0-1 scale
#'     (e.g., BirdNET confidences, which are per-class scores, not a softmax
#'     over one label set; iNaturalist CV scores divided by 100).
#'     H1 scores are ratio-normalized (\eqn{/} max) so the best candidate
#'     always receives \code{score_likelihood = 1.0}.  H2/H3 receive the
#'     median H1 \code{score_likelihood} among same-genus (H2) or same-family
#'     (H3) candidates; overall median as fallback. With
#'     \code{unreferenced_evidence = "residual"}, H1 keeps its raw score and
#'     H2/H3 get the classifier's residual mass instead (see that argument).}
#'   \item{\code{"similarity_softmax"}}{Similarity scores (0-100 or 0-1) with
#'     no trained statistical model available.  Scores are normalized to (0,1)
#'     via \code{.normalize_scores()}, exponentiated
#'     (\eqn{e^{sharpness \times score_{norm}}}), then ratio-normalized.
#'     H2/H3 are anchored at the median softmax-normalized score of same-genus
#'     (H2) or same-family (H3) H1 candidates.}
#'   \item{\code{"similarity"}}{Similarity scores destined for the
#'     bivariate-normal model.  This function only adds \code{score_norm} to
#'     H1 rows and sets \code{score_method = "similarity"}; it does
#'     \strong{not} write \code{score_likelihood}.  In practice this
#'     pathway is not how the bivariate-normal model is actually reached --
#'     every real caller trains a model with [train_likelihood_model()] and
#'     calls [evaluate_likelihoods()] directly on the original \code{match_df}
#'     (see that function's own \code{@param match_df}), which internally
#'     performs the same logit transform / H1 selection this \code{score_type}
#'     value stages.  \code{score_type = "similarity"} is retained as a
#'     documented, tested contract of this function, not as a recommended
#'     entry point.}
#' }
#'
#' \strong{Normalization convention:} all \code{score_likelihood} values are
#' likelihood \emph{ratios} (divided by the maximum H1 likelihood), not
#' probabilities.  H2/H3 rows are added after H1 normalization so that H1
#' values are unaffected by the number of unreferenced hypotheses.
#' \code{TaxaAssign::compute_posterior()} normalizes posteriors, so the
#' absolute scale of likelihoods does not matter.
#'
#' @param hypotheses_df Data frame produced by [unreferenced_candidates()].
#'   Must contain \code{observation_id} and \code{hypothesis_type}.  For all
#'   \code{score_type} values except \code{"none"}, must also contain the
#'   column named by \code{score_col} for \code{"specific_candidate"} rows.
#' @param score_type Character scalar. One of \code{"none"}, \code{"direct"},
#'   \code{"probability"}, \code{"similarity_softmax"}, or
#'   \code{"similarity"}.
#' @param score_col Character. Name of the raw score column in
#'   \code{hypotheses_df} (default \code{"score_original"}).  Ignored when
#'   \code{score_type = "none"}.
#' @param score_sharpness Positive numeric (default \code{0.1}).  Exponent
#'   scaling factor for \code{score_type = "similarity_softmax"} only.
#'   Larger values create sharper discrimination between candidates; smaller
#'   values produce more uniform likelihoods.
#' @param unreferenced_evidence \code{"median"} (default) or \code{"residual"}.
#'   How unreferenced hypotheses (H2, \code{"unreferenced_species"}; H3,
#'   \code{"unreferenced_genus"}) are scored on the \code{"probability"} and
#'   \code{"similarity_softmax"} paths. \code{"median"}: each gets the median
#'   likelihood ratio of its listed relatives (same genus for H2, same family
#'   for H3; the observation median as fallback), as described above. Evidence
#'   can then at most tie an unreferenced taxon with a listed one, and the
#'   classifier's absolute confidence is not used.
#'   \code{"residual"} (\code{score_type = "probability"} only): listed taxa
#'   keep their raw scores, and every H2 and H3 row of an observation gets
#'   \eqn{r = 1 - \sum p}, the classifier's own probability that the answer
#'   is not on its list. A low-confidence observation then moves posterior
#'   mass to unreferenced and coarser hypotheses, and a confident one does not.
#'   An observation with no H2 or H3 rows is scored exactly as under
#'   \code{"median"}.
#'   \strong{\code{"residual"} assumes the scores are softmax shares over ONE
#'   full label set, returned truncated. That is your assertion:} the function
#'   only checks that no score exceeds 1 and that an observation's scores sum
#'   to at most 1. Per-class scores (BirdNET and other multi-label detectors,
#'   whose scores are not a softmax over one label set) that happen to sum
#'   below 1 are NOT caught and give wrong posteriors; such outputs must use
#'   \code{"median"}. iNaturalist
#'   \code{vision_score / 100} is believed to qualify, but this is unverified
#'   (iNaturalist does not document it). Do not use \code{"residual"} on
#'   \code{combined_score}, which is geography-weighted and unbounded.
#'
#' @return For \code{score_type = "similarity"}: the input data frame with
#'   \code{score_norm} (H1 rows only) and \code{score_method = "similarity"}
#'   added.  See the \code{"similarity"} entry under \code{@details} above --
#'   real callers use [evaluate_likelihoods()] directly instead of continuing
#'   from this output.
#'
#'   For all other \code{score_type} values: a data frame with one row per
#'   \code{observation_id} x hypothesis (H1 aggregated to one row per
#'   \code{taxon_name}, H2/H3 unchanged), with columns
#'   \code{score_likelihood}, \code{score_likelihood_mean} (= point estimate),
#'   \code{score_likelihood_sd} (= 0), and \code{score_method} added.
#'
#' @seealso [unreferenced_candidates()], [evaluate_likelihoods()]
#'
#' @note For a fully runnable, non-`\dontrun{}` demonstration (including where
#'   `match_df`/`hyp_df` come from), see `inst/example_function_inputs.R`
#'   Section 3 in the package source.
#'
#' @examples
#' \dontrun{
#' # No-score pathway (morphology IDs: no label set, so rings = "auto" gives the anchor rings)
#' hyp_df <- unreferenced_candidates(match_df)
#' liks <- assign_scores(hyp_df, score_type = "none")
#' # head(liks[, c("observation_id", "taxon_name", "score_likelihood")])
#'
#' # Probability pathway (BirdNET multi-candidate; the label list makes rings = "auto" all_ranks)
#' hyp_df <- unreferenced_candidates(match_df, reference_species = birdnet_labels)
#' liks <- assign_scores(hyp_df, score_type = "probability")
#' }
#'
#' @importFrom dplyr bind_rows
#' @importFrom stats median
#' @export
assign_scores <- function(hypotheses_df,
                          score_type,
                          score_col = "score_original",
                          score_sharpness = 0.1,
                          unreferenced_evidence = c("median", "residual")) {
  # ---- validate ---------------------------------------------------------------
  if (!is.data.frame(hypotheses_df)) {
    stop("`hypotheses_df` must be a data frame.", call. = FALSE)
  }
  valid_types <- c("none", "direct", "probability", "similarity_softmax", "similarity")
  if (!is.character(score_type) || length(score_type) != 1L ||
    !score_type %in% valid_types) {
    stop(sprintf(
      "`score_type` must be one of: %s.",
      paste(valid_types, collapse = ", ")
    ), call. = FALSE)
  }
  if (!is.numeric(score_sharpness) || length(score_sharpness) != 1L ||
    is.na(score_sharpness) || score_sharpness <= 0) {
    stop("`score_sharpness` must be a single positive number.", call. = FALSE)
  }
  unreferenced_evidence <- match.arg(unreferenced_evidence)
  use_residual <- identical(unreferenced_evidence, "residual")
  if (use_residual && !identical(score_type, "probability")) {
    stop(
      "`unreferenced_evidence = \"residual\"` needs score_type = \"probability\" ",
      "(scores that are softmax shares over one label set); use \"median\".",
      call. = FALSE
    )
  }

  names(hypotheses_df) <- tolower(names(hypotheses_df))

  required <- c("observation_id", "hypothesis_type")
  missing_cols <- setdiff(required, names(hypotheses_df))
  if (length(missing_cols) > 0L) {
    stop(sprintf(
      "`hypotheses_df` is missing required column(s): %s",
      paste(missing_cols, collapse = ", ")
    ), call. = FALSE)
  }

  # ---- "none" pathway ---------------------------------------------------------
  if (score_type == "none") {
    # Warn if score column exists with non-NA values -- user may have passed
    # wrong score_type
    if (score_col %in% names(hypotheses_df)) {
      h1_scores <- hypotheses_df[[score_col]][
        hypotheses_df$hypothesis_type == "specific_candidate"
      ]
      if (any(!is.na(h1_scores))) {
        warning(sprintf(
          paste0(
            "assign_scores: score_type = 'none' but column '%s' contains non-NA values. ",
            "Scores will be ignored. If this is unintentional, change score_type."
          ),
          score_col
        ), call. = FALSE)
      }
    }
    hypotheses_df$score_likelihood <- 1.0
    hypotheses_df$score_likelihood_mean <- 1.0
    hypotheses_df$score_likelihood_sd <- 0.0
    hypotheses_df$score_method <- "none"
    return(hypotheses_df)
  }

  # ---- "direct" pathway -------------------------------------------------------
  # Passes the score column through unchanged as score_likelihood.
  # NA rows receive 1.0 (non-discriminating).
  # Intended for use after restore_suppressed_candidates(), where original rows
  # carry their real scores and restored rows carry pre-imputed scores.
  if (score_type == "direct") {
    if (!score_col %in% names(hypotheses_df)) {
      stop(sprintf("`score_col` '%s' not found in `hypotheses_df`.", score_col),
        call. = FALSE
      )
    }
    sc <- hypotheses_df[[score_col]]
    hypotheses_df$score_likelihood <- ifelse(is.na(sc), 1.0, sc)
    hypotheses_df$score_likelihood_mean <- hypotheses_df$score_likelihood
    hypotheses_df$score_likelihood_sd <- 0.0
    hypotheses_df$score_method <- "direct"
    return(hypotheses_df)
  }

  # ---- score column required for all other types -----------------------------
  if (!score_col %in% names(hypotheses_df)) {
    stop(sprintf("`score_col` '%s' not found in `hypotheses_df`.", score_col),
      call. = FALSE
    )
  }

  # ---- score column validations ----------------------------------------------
  is_h1 <- hypotheses_df$hypothesis_type == "specific_candidate"
  h1_scores <- hypotheses_df[[score_col]][is_h1]

  # ---- auto-detect score scale (data-type neutral: no caller config needed) --
  # A score system is either already-normalized [0,1] (probability-like), a
  # percent-identity style [0,100] scale (e.g. BLAST -- capped at 100 by
  # construction, can never exceed it), or genuinely unbounded (e.g.
  # iNaturalist's combined_score, observed up to ~3000 on real data). Only
  # the first two have a natural fixed ceiling; forcing an unbounded score
  # through a fixed 0-100 divisor compresses nearly all of it into a narrow
  # low range, collapsing similarity_softmax's discrimination between
  # candidates almost entirely regardless of score_sharpness (confirmed on
  # real camera-trap image data: every candidate ended up within ~0.1% of
  # each other in score_likelihood, independent of which one iNat actually
  # favored). Detected ONCE per call from the global max across all
  # specific_candidate rows, not per observation, so every observation in
  # one dataset is treated consistently -- a dataset is either percent-
  # identity-style or it isn't, that's a property of the score system, not
  # of any one query's particular values.
  .max_h1 <- suppressWarnings(max(h1_scores, na.rm = TRUE))
  .unbounded_scale <- is.finite(.max_h1) && .max_h1 > 100
  if (.unbounded_scale && score_type %in% c("similarity", "similarity_softmax")) {
    message(sprintf(
      paste0(
        "assign_scores: max %s value (%.1f) exceeds 100 -- treating as an unbounded score ",
        "scale and normalizing each observation against its own candidate range, not a ",
        "fixed 0-100 divisor."
      ),
      score_col, .max_h1
    ))
  }

  if (score_type %in% c("similarity", "similarity_softmax")) {
    if (all(is.na(h1_scores))) {
      stop(sprintf(
        "score_type = '%s' but all `score_original` values for specific_candidate rows are NA.",
        score_type
      ), call. = FALSE)
    }
    if (score_type == "similarity" && !all(is.na(h1_scores)) &&
      max(h1_scores, na.rm = TRUE) <= 1) {
      message(
        "assign_scores: score_type = 'similarity' and all scores appear to be on the 0-1 ",
        "scale. .normalize_scores() will treat max value as 1.0. ",
        "If scores are percent identity (0-100), this may affect normalization."
      )
    }
  }

  if (score_type == "probability") {
    if (use_residual && any(h1_scores > 1, na.rm = TRUE)) {
      stop(
        "assign_scores: unreferenced_evidence = 'residual' needs scores in [0, 1] ",
        "(softmax shares; divide percentages by 100).",
        call. = FALSE
      )
    }
    if (any(h1_scores > 1, na.rm = TRUE)) {
      warning(
        "assign_scores: score_type = 'probability' but some scores > 1. ",
        "Probability scores should be in [0, 1]. Check scale.",
        call. = FALSE
      )
    }
  }

  # ---- "similarity" pathway: add score_norm only, no score_likelihood --------
  if (score_type == "similarity") {
    hypotheses_df$score_norm <- NA_real_
    hypotheses_df$score_norm[is_h1] <- .normalize_scores(
      h1_scores,
      bounds = if (.unbounded_scale) range(h1_scores, na.rm = TRUE) else NULL
    )
    hypotheses_df$score_method <- "similarity"
    return(hypotheses_df)
  }

  # ---- "probability" and "similarity_softmax": per-observation processing ----
  obs_ids <- unique(hypotheses_df$observation_id[!is.na(hypotheses_df$observation_id)])
  result_list <- vector("list", length(obs_ids))
  n_dropped <- 0L
  dropped_types <- character(0)

  for (oi in seq_along(obs_ids)) {
    sid <- obs_ids[oi]
    obs_rows <- hypotheses_df[
      !is.na(hypotheses_df$observation_id) &
        hypotheses_df$observation_id == sid, ,
      drop = FALSE
    ]

    # %in%, not ==: `==` yields NA (not FALSE) for a row whose
    # hypothesis_type is NA, and `df[NA, ]` INSERTS an all-NA phantom row
    # rather than dropping it -- so a single NA hypothesis_type manufactured
    # one fully-NA output row per hypothesis group, two of which carried a
    # likelihood of 1.0. A NA
    # hypothesis_type is reachable (a caller-supplied hypotheses_df can
    # legitimately carry one), and a row with an unknown hypothesis type
    # belongs to none of the four
    # groups, which is exactly what %in% gives.
    h1_mask <- obs_rows$hypothesis_type %in% "specific_candidate"
    h2_mask <- obs_rows$hypothesis_type %in% "unreferenced_species"
    h3_mask <- obs_rows$hypothesis_type %in% "unreferenced_genus"
    # Rings at any coarser rank (rings = "all_ranks" in unreferenced_candidates(),
    # or a caller's own): carried and valued from their own clade, never dropped.
    hx_mask <- !h1_mask & !h2_mask & !h3_mask &
      startsWith(ifelse(is.na(obs_rows$hypothesis_type), "", obs_rows$hypothesis_type), "unreferenced_")
    drop_mask <- !h1_mask & !h2_mask & !h3_mask & !hx_mask

    h1_rows <- obs_rows[h1_mask, , drop = FALSE]
    h2_rows <- obs_rows[h2_mask, , drop = FALSE]
    h3_rows <- obs_rows[h3_mask, , drop = FALSE]
    hx_rows <- obs_rows[hx_mask, , drop = FALSE]

    if (nrow(h1_rows) == 0L) {
      # No H1 -- pass through unchanged (will have NA score_likelihood).
      # sd is NA here too, not 0: 0 would claim "a known point estimate with
      # zero uncertainty," but there is no estimate at all in this branch.
      obs_rows$score_likelihood <- NA_real_
      obs_rows$score_likelihood_mean <- NA_real_
      obs_rows$score_likelihood_sd <- NA_real_
      obs_rows$score_method <- score_type
      result_list[[oi]] <- obs_rows
      next
    }
    if (any(drop_mask)) {
      n_dropped <- n_dropped + sum(drop_mask)
      dropped_types <- c(dropped_types, as.character(obs_rows$hypothesis_type[drop_mask]))
    }

    # ---- aggregate H1 by taxon_name (median score across accessions) ----------
    taxa <- unique(h1_rows$taxon_name)
    h1_agg_list <- vector("list", length(taxa))
    for (ti in seq_along(taxa)) {
      # %in% for the same NA-index reason as the hypothesis_type masks above:
      # an H1 row with an NA taxon_name otherwise both produced a phantom
      # all-NA aggregate row AND silently dropped that row's real score from
      # every aggregate (`NA == "Sp A"` is NA, so the row joins no group).
      tx_rows <- h1_rows[h1_rows$taxon_name %in% taxa[ti], , drop = FALSE]
      agg_row <- tx_rows[1L, , drop = FALSE]
      agg_row[[score_col]] <- stats::median(tx_rows[[score_col]], na.rm = TRUE)
      h1_agg_list[[ti]] <- agg_row
    }
    h1_agg <- dplyr::bind_rows(h1_agg_list)

    # ---- compute H1 score_likelihood -------------------------------------------
    sc <- h1_agg[[score_col]]

    # "residual" applies only where there is an unreferenced row to score.
    residual_here <- use_residual && (nrow(h2_rows) > 0L || nrow(h3_rows) > 0L || nrow(hx_rows) > 0L)
    if (residual_here) {
      sum_sc <- sum(sc, na.rm = TRUE)
      if (sum_sc > 1 + 1e-6) {
        stop(sprintf(
          paste0(
            "assign_scores: observation '%s' has scores summing to %.4f > 1. ",
            "unreferenced_evidence = 'residual' needs softmax scores over one label set; use 'median'."
          ),
          sid, sum_sc
        ), call. = FALSE)
      }
      residual_r <- max(0, 1 - sum_sc)
    }

    if (score_type == "probability" && residual_here) {
      # Raw scores, on the same scale as the residual r given to H2/H3 below.
      h1_agg$score_likelihood <- sc
    } else if (score_type == "probability") {
      max_sc <- max(sc, na.rm = TRUE)
      if (is.na(max_sc) || max_sc == 0) max_sc <- 1
      h1_agg$score_likelihood <- sc / max_sc
    } else { # "similarity_softmax"
      sc_norm <- .normalize_scores(
        sc,
        bounds = if (.unbounded_scale) range(sc, na.rm = TRUE) else NULL
      )
      sc_softmax <- exp(score_sharpness * sc_norm)
      max_ss <- max(sc_softmax, na.rm = TRUE)
      if (is.na(max_ss) || max_ss == 0) max_ss <- 1
      h1_agg$score_norm <- sc_norm
      h1_agg$score_softmax <- sc_softmax
      h1_agg$score_likelihood <- sc_softmax / max_ss
    }

    h1_agg$score_likelihood_mean <- h1_agg$score_likelihood
    h1_agg$score_likelihood_sd <- 0.0
    h1_agg$score_method <- score_type

    h1_lik_vec <- h1_agg$score_likelihood
    genus_col <- if ("genus" %in% names(h1_agg)) "genus" else NULL
    family_col <- if ("family" %in% names(h1_agg)) "family" else NULL

    # ---- H2: median of congener (same genus) H1 likelihoods -------------------
    if (nrow(h2_rows) > 0L) {
      h2_rows$score_likelihood <- NA_real_
      h2_rows$score_likelihood_mean <- NA_real_
      h2_rows$score_likelihood_sd <- 0.0
      h2_rows$score_method <- score_type
      for (ri in seq_len(nrow(h2_rows))) {
        h2_genus <- if (!is.null(genus_col)) h2_rows[[genus_col]][ri] else NA_character_
        if (!is.na(h2_genus) && !is.null(genus_col)) {
          congener_idx <- !is.na(h1_agg[[genus_col]]) &
            tolower(h1_agg[[genus_col]]) == tolower(h2_genus)
          anchor <- if (any(congener_idx)) {
            stats::median(h1_lik_vec[congener_idx], na.rm = TRUE)
          } else {
            stats::median(h1_lik_vec, na.rm = TRUE)
          }
        } else {
          anchor <- stats::median(h1_lik_vec, na.rm = TRUE)
        }
        h2_rows$score_likelihood[ri] <- anchor
        h2_rows$score_likelihood_mean[ri] <- anchor
      }
      if (score_type == "similarity_softmax") {
        h2_rows$score_norm <- NA_real_
        h2_rows$score_softmax <- NA_real_
      }
    }

    # ---- H3: median of same-family H1 likelihoods ----------------------------
    if (nrow(h3_rows) > 0L) {
      h3_rows$score_likelihood <- NA_real_
      h3_rows$score_likelihood_mean <- NA_real_
      h3_rows$score_likelihood_sd <- 0.0
      h3_rows$score_method <- score_type
      for (ri in seq_len(nrow(h3_rows))) {
        h3_family <- if (!is.null(family_col)) h3_rows[[family_col]][ri] else NA_character_
        if (!is.na(h3_family) && !is.null(family_col)) {
          fam_idx <- !is.na(h1_agg[[family_col]]) &
            tolower(h1_agg[[family_col]]) == tolower(h3_family)
          anchor <- if (any(fam_idx)) {
            stats::median(h1_lik_vec[fam_idx], na.rm = TRUE)
          } else {
            stats::median(h1_lik_vec, na.rm = TRUE)
          }
        } else {
          anchor <- stats::median(h1_lik_vec, na.rm = TRUE)
        }
        h3_rows$score_likelihood[ri] <- anchor
        h3_rows$score_likelihood_mean[ri] <- anchor
      }
      if (score_type == "similarity_softmax") {
        h3_rows$score_norm <- NA_real_
        h3_rows$score_softmax <- NA_real_
      }
    }

    # ---- coarser rings: median of the candidates sharing the ring's own value --
    # The ring's rank is its taxon_name_rank (the finest rank it carries); the
    # per-clade rule the genus and family rings follow, applied at that rank.
    if (nrow(hx_rows) > 0L) {
      hx_rows$score_likelihood <- NA_real_
      hx_rows$score_likelihood_mean <- NA_real_
      hx_rows$score_likelihood_sd <- 0.0
      hx_rows$score_method <- score_type
      for (ri in seq_len(nrow(hx_rows))) {
        rk <- tolower(as.character(hx_rows$taxon_name_rank[ri]))
        val <- if (!is.na(rk) && rk %in% names(hx_rows)) as.character(hx_rows[[rk]][ri]) else NA_character_
        anchor <- stats::median(h1_lik_vec, na.rm = TRUE)
        if (!is.na(val) && rk %in% names(h1_agg)) {
          cl_idx <- !is.na(h1_agg[[rk]]) & tolower(h1_agg[[rk]]) == tolower(val)
          if (any(cl_idx)) anchor <- stats::median(h1_lik_vec[cl_idx], na.rm = TRUE)
        }
        hx_rows$score_likelihood[ri] <- anchor
        hx_rows$score_likelihood_mean[ri] <- anchor
      }
      if (score_type == "similarity_softmax") {
        hx_rows$score_norm <- NA_real_
        hx_rows$score_softmax <- NA_real_
      }
    }

    if (residual_here) {
      # Every unreferenced row gets the classifier's mass on unlisted taxa.
      if (nrow(h2_rows) > 0L) {
        h2_rows$score_likelihood <- residual_r
        h2_rows$score_likelihood_mean <- residual_r
      }
      if (nrow(h3_rows) > 0L) {
        h3_rows$score_likelihood <- residual_r
        h3_rows$score_likelihood_mean <- residual_r
      }
      if (nrow(hx_rows) > 0L) {
        hx_rows$score_likelihood <- residual_r
        hx_rows$score_likelihood_mean <- residual_r
      }
    }

    # A ring is not a restored candidate: fill a missing marker with FALSE so
    # posterior_consensus(bar_restored_species = TRUE) sees no NA on it.
    if ("is_restored" %in% names(obs_rows)) {
      for (nm in c("h2_rows", "h3_rows", "hx_rows")) {
        rr <- get(nm)
        if (nrow(rr) > 0L && anyNA(rr$is_restored)) {
          rr$is_restored[is.na(rr$is_restored)] <- FALSE
          assign(nm, rr)
        }
      }
    }

    obs_out <- if (nrow(hx_rows) > 0L) {
      dplyr::bind_rows(h1_agg, h2_rows, h3_rows, hx_rows)
    } else {
      dplyr::bind_rows(h1_agg, h2_rows, h3_rows)
    }
    # Label only observations actually scored by the residual rule; one with no
    # H2/H3 rows is scored by the median rule and keeps score_method = score_type.
    if (residual_here) obs_out$score_method <- paste0(score_type, "+residual")
    result_list[[oi]] <- obs_out
  }

  if (n_dropped > 0L) {
    message(sprintf(
      paste0(
        "assign_scores: %d row(s) of hypothesis_type %s dropped: neither a ",
        "specific_candidate nor an unreferenced_<rank> ring."
      ),
      n_dropped, paste(sort(unique(ifelse(is.na(dropped_types), "NA", dropped_types))), collapse = ", ")
    ))
  }
  dplyr::bind_rows(result_list)
}

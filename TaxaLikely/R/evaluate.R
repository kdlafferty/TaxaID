utils::globalVariables(c(
  "p_med", "p_b", "best_identity", "score_logit", "gap_logit", "p_norm",
  "raw_likelihood", "raw_likelihood_cov", "raw_likelihood_evidence",
  "score_likelihood", "score_likelihood_mean", "score_likelihood_sd",
  "score_likelihood_cov", "score_likelihood_evidence",
  "hypothesis_type", "taxon_name", "taxon_name_rank",
  "observation_id", "Query_ID",
  ".data", "rank_score", "best_rank_score",
  "coverage",
  "is_restored", ".genus", ".all_restored", "h2_delta_source", "ring_member_clades", "ring_lca_status",
  "species_confusion_risk", "genus_confusion_risk", "family_confusion_risk",
  "own_rank_confusion_risk"
))

# ==============================================================================
# MODULE D: INFERENCE
# ==============================================================================

#' Evaluate H1/H2/H3 likelihoods for a single query
#'
#' Core inference function.  Given one query's candidate rows and a trained
#' model, computes likelihood ratios for:
#' * **H1 (specific_candidate):** a known species present in the reference DB.
#' * **H2 (unreferenced_species):** an unsampled species in a represented genus.
#' * **H3 (unreferenced_genus):** an unsampled species in an unrepresented genus.
#'
#' Uses a 2D bivariate normal over `(score_logit, gap_logit)` unless there is
#' only one candidate taxon, in which case a 1D normal over `score_logit` only
#' is used (gap is artificial when no competitor exists).
#'
#' @param candidate_df Data frame of match rows for **one** `observation_id`.
#'   Required columns: `taxon_name`, `score`.  Taxonomy columns matching
#'   `rank_system` are used for hierarchical lookup fallback and for deriving
#'   H2/H3 taxon labels via `TaxaTools::create_taxon_names()`.
#' @param model_params Named list of class `"taxa_model_params"` returned by
#'   [train_likelihood_model()].
#' @param rank_system Character vector of rank names **coarse to fine**
#'   (e.g., `c("family", "genus", "species")`).
#' @param ratio_threshold Numeric (default `0`, which retains every specific
#'   candidate).  Minimum likelihood ratio
#'   relative to the best hypothesis; specific candidates below this are dropped.
#'   The generic `unreferenced_species`/`unreferenced_genus` rows are always
#'   retained.
#' @param min_match_threshold Numeric (default `0.50`).  Raw score below which
#'   a candidate receives likelihood 0 regardless of the model prediction.
#' @param alpha Numeric (default `0.001`).  Score-outlier p-value cutoff, ONE-SIDED
#'   (low side only): H1 candidates whose query score is anomalously LOW relative to the
#'   species' own score distribution (univariate normal) receive likelihood 0.  An
#'   anomalously HIGH score (e.g. a literal 100% match) is never rejected by this test --
#'   H2/H3 model missing-species/genus hypotheses via a leftward shift of H1's own mean,
#'   so a score far ABOVE H1's mean fits every alternative hypothesis strictly worse, not
#'   better; there is no hypothesis for a rejected H1 to hand its likelihood mass to that
#'   explains a near-perfect match. (Prior to this being made one-sided, the test was
#'   two-sided and could hard-zero H1 for exactly the evidence that most strongly supports
#'   it -- see `train_likelihood_model()`'s "Non-monotonic score->likelihood shape"
#'   section for the analysis that found this.) The gap feature is NOT included in this
#'   test -- a small gap (confusable congener present) correctly lowers the bivariate H1
#'   density but should not cause the candidate to be rejected as an outlier.  The default
#'   0.001 (1-in-1000 threshold, ~3.3 sigma on the low side) drops genuinely inconsistent
#'   cross-family BLAST hits (e.g. freshwater taxa at 91-93% in a marine sample) while
#'   retaining legitimate borderline H1s (e.g. a coastal species at 99% with a tight
#'   per-species distribution).  H1-intrinsic: no comparison to H2/H3 densities.
#' @param n_sims Integer (default `0`).  Number of Monte Carlo simulations for
#'   `score_likelihood_mean` and `score_likelihood_sd`.  `0` = deterministic only.
#' @param score_bounds Optional `c(min, max)` for score normalization.
#' @param logit_epsilon Logit clipping value (default `1e-4`).
#' @param max_gap_ceiling Gap cap (default `5.0`).  Caps gap at 5 logit units
#'   (roughly the gap between 99.3% and 50% identity) to prevent extreme
#'   outliers from dominating model estimates.
#' @param min_coverage Numeric or `NULL`.  When not `NULL` and a `coverage`
#'   column is present in `candidate_df`, candidate rows whose coverage is
#'   below this threshold are dropped before score aggregation.  See
#'   [evaluate_likelihoods()] for details.
#' @return A data frame with columns `hypothesis_type`, `taxon_name`,
#'   `taxon_name_rank`, `score_likelihood`, `score_likelihood_mean`,
#'   `score_likelihood_sd`, `score_likelihood_cov`, `h2_delta_source`
#'   (`"genus_specific"` or `"global_fallback"` for `unreferenced_species`/
#'   `unreferenced_genus` rows; `NA` for `specific_candidate` rows),
#'   sorted by `score_likelihood_mean` descending.
#'
#' @noRd
.evaluate_one_query <- function(candidate_df,
                                model_params,
                                rank_system,
                                ratio_threshold = 0,
                                min_match_threshold = 0.50,
                                alpha = 0.001,
                                n_sims = 0,
                                score_bounds = NULL,
                                logit_epsilon = 1e-4,
                                max_gap_ceiling = NULL,
                                min_coverage = NULL,
                                evidence_col = NULL,
                                evidence_max_ratio = 1,
                                verbose = FALSE,
                                h1_clamp = TRUE) {
  names(candidate_df) <- tolower(names(candidate_df))
  rank_cols <- tolower(rank_system) # coarse to fine
  # Rank immediately coarser than the finest (species) -- genus, by this
  # package's rank_system convention. Used to look up a genus-specific H2
  # delta in model_params$H2_Lookup when available.
  genus_rank_col <- if (length(rank_cols) >= 2L) rank_cols[length(rank_cols) - 1L] else NA_character_
  # Rank two coarser than the finest -- family, by convention. Used for the
  # genus_confusion_risk/family_confusion_risk columns (see
  # model_params$Confusion_Risk_Curves and .lookup_confusion_risk_value()).
  family_rank_col <- if (length(rank_cols) >= 3L) rank_cols[length(rank_cols) - 2L] else NA_character_

  score_col <- if ("p_match" %in% names(candidate_df)) {
    "p_match"
  } else if ("score_original" %in% names(candidate_df)) {
    "score_original"
  } else if ("score" %in% names(candidate_df)) {
    "score"
  } else {
    stop("candidate_df must have a 'score_original', 'score', or 'p_match' column")
  }

  # ---- 0. COVERAGE FILTER (optional) ----------------------------------------
  # Drop candidates whose alignment/detection coverage is below min_coverage.
  # This implements the qcovs pre-filter for DNA (analogous to galaxy-tool-lca),
  # and the bbox-area pre-filter for images, without changing the model itself.
  # NA coverage is treated as fully covered (1.0) -- no penalty for missing data.
  if (!is.null(min_coverage) && "coverage" %in% names(candidate_df)) {
    cov_vals <- candidate_df[["coverage"]]
    keep <- is.na(cov_vals) | cov_vals >= min_coverage
    n_dropped <- sum(!keep)
    if (n_dropped > 0L) {
      candidate_df <- candidate_df[keep, , drop = FALSE]
      if (verbose) {
        message(sprintf(
          "  Coverage filter (>= %.2f): dropped %d candidate row(s)",
          min_coverage, n_dropped
        ))
      }
    }
  }

  # Score transform: read from the model itself rather than
  # requiring the caller to track/re-supply it -- a model trained with
  # score_transform = "sqrt_mismatch" must be evaluated with the identical
  # transform, since H1/H2/H3 are compared via density ratios at one shared
  # point (see train_likelihood_model()'s own score_transform documentation).
  # Every model_params object built by the current train_likelihood_model()
  # carries this field; one without it cannot be evaluated safely -- reading
  # it as "logit" would silently pick the more fragile of the two transforms
  # (see train_likelihood_model()'s "Non-monotonic score->likelihood shape"
  # section) with no signal to the caller that a guess was made.
  if (is.null(model_params$Score_Transform)) {
    stop(paste0(
      "model_params has no Score_Transform field. train_likelihood_model() ",
      "always records which transform (\"logit\" or \"sqrt_mismatch\") H1/H2/H3 ",
      "were fit under, so this model_params object cannot be evaluated. ",
      "Retrain with train_likelihood_model(), e.g. ",
      "train_likelihood_model(score_transform = \"sqrt_mismatch\")."
    ), call. = FALSE)
  }
  score_transform <- model_params$Score_Transform
  max_gap_ceiling <- .resolve_gap_ceiling(max_gap_ceiling, score_transform)

  # H1_Lookup's n_obs_species column is likewise unconditional in every
  # model train_likelihood_model() builds (see its H1_Lookup construction) --
  # a non-empty H1_Lookup missing it can only be a model_params object from
  # before that field existed, and the Monte Carlo mean-uncertainty estimate
  # below (see .calc_likelihoods()'s used_tau_sq1) depends on it being real.
  # An EMPTY or absent H1_Lookup is a different, genuinely current case (no
  # species-level training data at all) and is not an error here.
  if (!is.null(model_params$H1_Lookup) && nrow(model_params$H1_Lookup) > 0L &&
    !("n_obs_species" %in% names(model_params$H1_Lookup))) {
    stop(paste0(
      "model_params$H1_Lookup has no n_obs_species column. ",
      "train_likelihood_model() always records this, so this model_params ",
      "object cannot be evaluated. Retrain with train_likelihood_model()."
    ), call. = FALSE)
  }

  global_mu <- as.numeric(model_params$H1_Global_Mu)
  global_sigma <- as.matrix(model_params$H1_Sigma)
  dimnames(global_sigma) <- list(c("score_logit", "gap_logit"), c("score_logit", "gap_logit"))
  model_sd_score <- sqrt(global_sigma[1L, 1L])

  h2_delta <- model_params$H2$delta
  h3_delta <- model_params$H3$delta
  h2_sigma <- as.matrix(model_params$H2$sigma)
  h3_sigma <- as.matrix(model_params$H3$sigma)
  dimnames(h2_sigma) <- list(c("score_logit", "gap_logit"), c("score_logit", "gap_logit"))
  dimnames(h3_sigma) <- list(c("score_logit", "gap_logit"), c("score_logit", "gap_logit"))

  # ---- 1. FEATURE PREP: median score per taxon_name --------------------------
  existing_rank_cols <- intersect(rank_cols, names(candidate_df))

  cand <- candidate_df |>
    dplyr::mutate(p_norm = .normalize_scores(.data[[score_col]],
      bounds = score_bounds
    )) |>
    dplyr::group_by(taxon_name) |>
    dplyr::summarise(
      p_med = stats::median(p_norm, na.rm = TRUE),
      dplyr::across(
        dplyr::any_of("coverage"),
        ~ stats::median(.x, na.rm = TRUE)
      ),
      dplyr::across(
        dplyr::any_of(evidence_col),
        ~ stats::median(.x, na.rm = TRUE)
      ),
      dplyr::across(dplyr::any_of(existing_rank_cols), dplyr::first),
      dplyr::across(dplyr::any_of("is_restored"), ~ any(.x %in% TRUE)),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      score_logit = .transform_p(p_med, score_transform, logit_epsilon)
    )

  # Lineage columns COARSER than rank_system that candidate_df carries (e.g.
  # phylum and kingdom when rank_system starts at class). Read ONLY to name an
  # outer ring at its tied candidates' lowest common rank (the ring rows
  # below); no likelihood and no other column uses them.
  lca_extra_cols <- local({
    lad <- TaxaTools::standard_ranks
    k <- match(rank_cols[1L], lad)
    if (is.na(k) || k <= 1L) character(0) else intersect(lad[seq_len(k - 1L)], names(candidate_df))
  })
  cand_extra <- if (length(lca_extra_cols) > 0L) {
    candidate_df |>
      dplyr::group_by(taxon_name) |>
      dplyr::summarise(dplyr::across(dplyr::all_of(lca_extra_cols), dplyr::first), .groups = "drop") |>
      as.data.frame()
  } else {
    NULL
  }

  if (nrow(cand) == 0L) {
    return(data.frame(
      hypothesis_type = character(0),
      taxon_name = character(0),
      taxon_name_rank = character(0),
      raw_likelihood = numeric(0),
      raw_likelihood_cov = numeric(0),
      raw_likelihood_evidence = numeric(0),
      score_likelihood = numeric(0),
      score_likelihood_mean = numeric(0),
      score_likelihood_sd = numeric(0),
      score_likelihood_cov = numeric(0),
      score_likelihood_evidence = numeric(0),
      species_confusion_risk = numeric(0),
      genus_confusion_risk = numeric(0),
      family_confusion_risk = numeric(0),
      own_rank_confusion_risk = numeric(0),
      ring_member_clades = character(0),
      ring_lca_status = character(0),
      best_identity = numeric(0),
      stringsAsFactors = FALSE
    ))
  }

  is_singleton <- nrow(cand) == 1L
  if (is_singleton) {
    # Single-candidate queries use 1D mode with artificial max gap.
    # H2/H3 likelihoods may be inflated relative to H1 because the gap
    # dimension (which normally separates H1 from H2/H3) is uninformative.
    # Interpret H2/H3 results with caution for singleton queries.
  }

  # ---- 2. GAP PER CANDIDATE (vectorized) ------------------------------------
  all_scores <- cand$score_logit
  n_cand <- length(all_scores)
  if (n_cand <= 1L) {
    cand$gap_logit <- max_gap_ceiling
  } else {
    sorted <- sort(all_scores, decreasing = TRUE)
    # For each candidate: gap = score - max(others).
    # max(others) = sorted[1] unless this candidate IS sorted[1], then sorted[2].
    cand$gap_logit <- pmin(
      ifelse(all_scores >= sorted[1L] - .Machine$double.eps * 100,
        all_scores - sorted[2L],
        all_scores - sorted[1L]
      ),
      max_gap_ceiling
    )
  }

  # ---- 3. LINEAGE MATRIX for hierarchical lookup fallback -------------------
  # finest rank -> column 1, coarser ranks -> subsequent columns
  lineage_mat <- if (length(existing_rank_cols) > 0L) {
    as.data.frame(cand[, rev(existing_rank_cols), drop = FALSE])
  } else {
    data.frame(matrix(NA_character_, nrow = nrow(cand), ncol = 1L))
  }

  # ---- 4. LIKELIHOOD CALCULATOR (shared by point-estimate and MC sims) ------
  # mu_override/delta_override: when supplied, replace the
  # trained H1 mean_score / H2 delta with a caller-supplied value for this
  # call only -- used by the Monte Carlo section below to resample the
  # TRAINED MEAN by its own estimation uncertainty (how much reference data
  # calibrated it), rather than resampling the query's observed score. NULL
  # (default) reproduces the point-estimate behavior exactly. used_mu1/
  # used_sigma1/used_tau_sq1/used_h2_delta/used_h2_tau_sq are always returned
  # (whether or not an override was supplied) so the calling code can read
  # back exactly which values this call resolved -- letting the MC section
  # reuse the point-estimate pass's own resolution instead of re-deriving it.
  #
  # used_tau_sq1/used_h2_tau_sq (variance of the trained mean / H2 delta):
  # shrinkage-consistent, not naive sigma^2/n. When a
  # species/genus-specific estimate exists, it was itself computed as a
  # shrinkage blend `w*local + (1-w)*global`, `w = n/(n+prior_weight)` -- so
  # its own uncertainty is `w^2 * sigma^2/n`, NOT the naive `sigma^2/n` a
  # directly-observed (unshrunk) mean would have. This recovers the naive SE
  # as n grows (w -> 1) and correctly shrinks toward near-zero as n -> 0
  # (w -> 0): with almost no local data, the estimate is almost entirely the
  # well-known global/pooled value, and shrinkage is precisely the mechanism
  # that makes relying on that value legitimate, not a reason to doubt it
  # further. For a candidate with NO local estimate at all (no species/genus-
  # specific entry -- not a shrinkage blend, a pure fallback to the global/
  # pooled value), uncertainty is `sigma^2/prior_weight`: prior_weight is
  # this codebase's own definition of "the equivalent sample size of the
  # prior" (used identically for the shrinkage weight itself), NOT the true
  # pooled training count (`Stats$n_h1_pooled`/`n_h2_pooled`) -- found
  # necessary empirically: using the true pooled count (in the thousands)
  # made a candidate with ZERO local data look MORE confidently known than
  # one with substantial (but imperfect) local data, exactly backwards from
  # the intent, since a large pooled count reflects how precisely the
  # GLOBAL AVERAGE is known, not how safely it transfers to something never
  # directly observed.
  .calc_likelihoods <- function(s_vec, g_vec, p_raw, taxa_names, use_1d,
                                cov_vec = NULL, genus_vec = NULL, evidence_vec = NULL,
                                family_vec = NULL, restored_vec = NULL,
                                mu_override = NULL, delta_override = NULL) {
    h1_vals <- numeric(length(s_vec))
    used_mu1 <- rep(NA_real_, length(s_vec))
    used_sigma1 <- rep(NA_real_, length(s_vec))
    used_tau_sq1 <- rep(NA_real_, length(s_vec))
    has_lookup <- !is.null(model_params$H1_Lookup) &&
      nrow(model_params$H1_Lookup) > 0L
    # n_obs_species is validated present whenever H1_Lookup is non-empty (see
    # the schema check near the top of .evaluate_one_query()), so a non-empty
    # H1_Lookup always carries it.
    has_n_info <- has_lookup
    prior_weight_val <- if (has_n_info) {
      (model_params$Stats$prior_weight %||% 10)
    } else {
      NA_real_
    }

    for (i in seq_along(s_vec)) {
      if (p_raw[i] < min_match_threshold) next # leave h1_vals[i] = 0

      use_mu <- global_mu
      use_sigma <- global_sigma
      n_i <- NA_real_ # species-specific n_obs_species, if matched
      matched_local <- FALSE

      if (has_lookup) {
        idx <- match(taxa_names[i], model_params$H1_Lookup$lookup_key)
        if (is.na(idx) && ncol(lineage_mat) > 0L) {
          for (r_name in unlist(lineage_mat[i, ])) {
            if (!is.na(r_name)) {
              idx <- match(r_name, model_params$H1_Lookup$lookup_key)
              if (!is.na(idx)) break
            }
          }
        }
        if (!is.na(idx)) {
          sp_score <- model_params$H1_Lookup$mu_score[idx]
          sp_gap <- model_params$H1_Lookup$mu_gap[idx]
          sp_var <- model_params$H1_Lookup$sigma_score[idx]
          use_mu <- c(sp_score, sp_gap)
          # Floor at global sigma: species-specific sigma is estimated from
          # reference-vs-reference pairs and can be artificially tight for
          # well-sampled species whose references are nearly identical clones.
          # Real query-vs-reference scores span a wider range. Never allow a
          # per-species sigma tighter than the global sigma so that legitimate
          # eDNA queries at slightly sub-perfect scores still receive non-zero
          # H1 likelihoods.
          if (!is.na(sp_var) && sp_var > 0) {
            use_sigma[1L, 1L] <- max(sp_var, global_sigma[1L, 1L])
          }
          if (has_n_info) {
            n_i <- model_params$H1_Lookup$n_obs_species[idx]
            matched_local <- TRUE
          }
        } else if (verbose) {
          message(sprintf(
            "  Taxon '%s': no species-specific params; using global mean",
            taxa_names[i]
          ))
        }
      }

      # Coverage inflation: widen sigma_score for low-coverage candidates.
      # Grounded in binomial sampling: SE(logit(score)) is proportional to 1/sqrt(N_aligned)
      # and N_aligned = coverage * N_total, so sigma_eff = sigma / sqrt(coverage).
      # Only activates when coverage < 1; does not affect H2/H3 sigmas.
      if (!is.null(cov_vec) && !is.na(cov_vec[i]) &&
        cov_vec[i] > 0 && cov_vec[i] < 1) {
        use_sigma[1L, 1L] <- use_sigma[1L, 1L] / sqrt(cov_vec[i])
      }

      # Evidence-quantity inflation/deflation: unlike coverage above, this can
      # be symmetric in principle -- an observation with MORE supporting
      # evidence than the model's calibration baseline (evidence_vec[i] > 1)
      # would TIGHTEN sigma, not just widen it. Capped at evidence_max_ratio
      # (default 1: never tighten, only widen) because uncapped tightening was
      # found to crash H1 to zero for a real, correctly-identified, high-depth
      # observation whose score wasn't EXACTLY at the trained mean (real
      # biological/technical variability doesn't vanish just because evidence
      # is abundant) -- the same failure mode `calibrate_query_noise()`'s
      # rejected flat sigma correction hit, re-triggered per-observation.
      # evidence_vec here is that raw per-candidate quantity (e.g. DNA read
      # depth, image detection count, acoustic recording duration) already
      # divided by calibrate_query_noise()'s "reference_evidence" baseline, so
      # a ratio of 1.0 means "typical" and is a no-op. Grounded in the same
      # binomial-sampling argument as the coverage inflation above
      # (SE(logit(score)) propto 1/sqrt(N)), applied to N = evidentiary
      # quantity rather than alignment overlap fraction.
      #
      # Crossover gate: unconditional rescaling was
      # tested on real 12S data and found net negative even at this capped,
      # widen-only default -- 27 helped, 2053 hurt; see
      # evaluate_likelihoods()'s own @details for the full record. For a Gaussian
      # with variance V, rescaling V by a factor c (c > 1 widens, c < 1
      # tightens) changes the log-density at a point z = (x-mean)/sqrt(V)
      # standard deviations away by exactly:
      #   delta = -0.5*log(c) + 0.5*z^2*(1 - 1/c)
      # (elementary: both densities integrate to 1, so widening must lower the
      # peak while raising the tails, and vice versa for tightening -- this is
      # that tradeoff made explicit and exact, not an approximation).
      # Applying the rescale only when delta >= 0 means it is applied only
      # where it provably does not lower the density relative to leaving
      # sigma alone -- for widening (c > 1), that is the tail (z large); for
      # tightening (c < 1, reachable only if a caller sets
      # evidence_max_ratio > 1), that is near the mean (z small) -- exactly
      # the region symmetric widening was missing sigma correction for, and
      # exactly why unconditional rescaling hurts the common case of a
      # low-depth observation that is still a close, correct match: it pays
      # the peak-lowering cost everywhere while only the tail region ever
      # benefits.
      #
      # z is standardized against whatever sigma is already in effect at this
      # point (after the species-lookup floor and coverage inflation above,
      # if either applied) -- not a separately-computed "clean" baseline --
      # so this gate composes correctly with those earlier adjustments rather
      # than re-deriving its own notion of the per-species distribution.
      #
      # For multi-candidate (bivariate) queries this uses the SCORE-ONLY
      # marginal z, not the true joint bivariate crossover (which would also
      # depend on the score/gap covariance term this code never modifies) --
      # deliberately consistent with the outlier alpha-test just below, which
      # already treats score as the sole outlier criterion for the documented
      # reason that gap should inform relative weighting, not admissibility.
      # For singleton (1D) queries the density actually evaluated below IS
      # exactly this univariate form, so the gate is exact there, not an
      # approximation.
      if (!is.null(evidence_vec) && !is.na(evidence_vec[i]) && evidence_vec[i] > 0) {
        widen_ratio <- min(evidence_vec[i], evidence_max_ratio)
        if (!isTRUE(all.equal(widen_ratio, 1))) {
          var_scale <- 1 / sqrt(widen_ratio)
          z_sq <- (s_vec[i] - use_mu[1L])^2 / use_sigma[1L, 1L]
          delta_logdensity <- -0.5 * log(var_scale) +
            0.5 * z_sq * (1 - 1 / var_scale)
          if (delta_logdensity > 0) {
            use_sigma[1L, 1L] <- use_sigma[1L, 1L] * var_scale
          }
        }
      }

      # Record what this call resolved (species floor + coverage + evidence,
      # whichever applied) BEFORE any mu_override -- this is what the point-
      # estimate pass reports back to the Monte Carlo section below so it
      # knows what mean/variance to build a resampling distribution around.
      used_mu1[i] <- use_mu[1L]
      used_sigma1[i] <- use_sigma[1L, 1L]
      if (has_n_info) {
        used_tau_sq1[i] <- if (matched_local) {
          w_i <- n_i / (n_i + prior_weight_val)
          w_i^2 * use_sigma[1L, 1L] / n_i
        } else {
          use_sigma[1L, 1L] / prior_weight_val
        }
      }

      # Mean-uncertainty override: substitutes a simulated draw
      # of the trained mean for this candidate, used only by the Monte Carlo
      # section's resampling loop -- NULL (default) for the point estimate.
      if (!is.null(mu_override) && !is.na(mu_override[i])) {
        use_mu[1L] <- mu_override[i]
      }

      # Upper-tail clamp: a score ABOVE this taxon's H1 mean is never
      # penalised. The density's score term is evaluated at min(score, mean),
      # so H1 is non-decreasing in the score. Only the H1 density uses s_eval;
      # the gap term, the low-side outlier test below and the H2/H3 rings keep
      # the raw score (their means sit below H1's, so a high score must keep
      # counting against them).
      s_eval <- if (h1_clamp) min(s_vec[i], use_mu[1L]) else s_vec[i]
      if (use_1d) {
        h1_vals[i] <- stats::dnorm(s_eval,
          mean = use_mu[1L],
          sd   = sqrt(use_sigma[1L, 1L])
        )
      } else {
        x_pt <- c(s_eval, g_vec[i])
        # Outlier filter: ONE-SIDED (low side only) score-only normal test,
        # calibrated against real 12S data (see this parameter's own
        # @param alpha docs for the real Cyprinidae/coastal-species numbers
        # that calibration was based on). One-sided because a two-sided
        # version is incoherent for the high side: H2/H3's
        # own means sit BELOW H1's by construction (they model a missing-
        # species/genus hypothesis via a leftward shift), so a query score
        # anomalously ABOVE H1's mean fits every available alternative
        # hypothesis strictly worse, not better -- there is nothing for a
        # rejected H1 to hand its likelihood mass to that explains a
        # near-perfect match. A two-sided test could hard-zero the
        # best-fitting hypothesis on exactly the evidence that most strongly
        # supports it. Verified this never actually fires on any current
        # production model (see the model_params$Score_Transform docs above
        # and train_likelihood_model()'s own "Non-monotonic score->likelihood
        # shape" section for the full record), but is a real, structural gap
        # independent of how rarely it fires in practice. The low side keeps
        # the identical z-score/alpha calibration; the high side has no
        # rejection at all.
        # The gap measures how well-separated
        # H1 is from alternatives -- a small gap (confusable congener
        # present) is correctly handled by the bivariate density below, which
        # returns a lower H1 value. Including the gap in the outlier check
        # unfairly rejects legitimate H1 candidates whose gap is small purely
        # because a closely-scoring reference is present (e.g. a well-matched
        # species in a speciose family). The score alone determines whether
        # the query is consistent with this species' identity; the gap
        # informs the relative weight.
        z_score <- (s_vec[i] - use_mu[1L]) / sqrt(use_sigma[1L, 1L])
        p_val_low_side <- stats::pnorm(z_score)
        if (p_val_low_side >= alpha) {
          h1_vals[i] <- mvtnorm::dmvnorm(x_pt,
            mean  = as.numeric(use_mu),
            sigma = use_sigma
          )
        }
      }
    }

    # ---- Anchors for the unreferenced rings --------------------------------
    # Every ring is VALUED and NAMED at one anchor candidate chosen by
    # .pick_anchor(). A genus ring (H2) is anchored on the best candidate of
    # that genus, a family ring (H3) on the best candidate of that family, the
    # coarser rings (order and above) on the best candidate of the whole unit.
    # Only candidates with a usable genus (non-missing, non-blank, not a
    # placeholder such as "unclassified") are eligible; a unit with none keeps
    # a single ring per tier anchored over all candidates.
    .usable <- function(v) {
      !is.na(v) & nzchar(trimws(as.character(v))) & !.is_placeholder_rank(v)
    }
    n_c <- length(s_vec)
    has_tax <- if (!is.null(genus_vec)) .usable(genus_vec) else rep(FALSE, n_c)
    fam_ok <- if (!is.null(family_vec)) has_tax & .usable(family_vec) else rep(FALSE, n_c)

    # Deterministic anchor over a set of candidate indices: highest transformed
    # score (ties within 1e-9); then a real BLAST hit over a restored row;
    # then the highest H1 density (relative 1e-9); then the highest raw
    # identity (1e-9). Only a final exact tie falls to the FIRST in candidate
    # order, which is the sole order-dependent step.
    top <- function(v, tol) {
      v[is.na(v)] <- -Inf
      v >= max(v) - tol
    }
    # The candidates an anchor is chosen AMONG: the top transformed score
    # (ties within 1e-9), then a real BLAST hit over a restored row. They
    # share the score; only the H1 density and raw identity separate them
    # after this. .pick_anchor() and the outer-ring label (unit_tied below)
    # both use this one set, so the two cannot drift apart.
    .tied_set <- function(idx) {
      if (length(idx) <= 1L) {
        return(idx)
      }
      idx <- idx[top(s_vec[idx], 1e-9)]
      if (length(idx) > 1L && !is.null(restored_vec)) {
        r <- restored_vec[idx] %in% TRUE
        if (any(r) && any(!r)) idx <- idx[!r]
      }
      idx
    }
    .pick_anchor <- function(idx) {
      if (length(idx) <= 1L) {
        return(idx)
      }
      idx <- .tied_set(idx)
      if (length(idx) > 1L) {
        hv <- h1_vals[idx]
        idx <- idx[top(hv, abs(max(hv, na.rm = TRUE)) * 1e-9)]
      }
      if (length(idx) > 1L) idx <- idx[top(p_raw[idx], 1e-9)]
      idx[1L]
    }

    unit_pool <- if (any(has_tax)) which(has_tax) else seq_len(n_c)
    unit_anchor <- .pick_anchor(unit_pool)
    # The candidates tied with the unit anchor (same transformed score, after
    # the real-hit-over-restored step). When they disagree on the clade an
    # outer ring is named for, the ring is named at their lowest common rank
    # (see the ring rows in .evaluate_one_query()).
    unit_tied <- .tied_set(unit_pool)
    zero_all <- length(unit_anchor) == 0L || all(s_vec == 0)
    if (length(unit_anchor) == 0L) unit_anchor <- 1L

    # Delta resampled for the genus of anchor `a` (Monte Carlo); NULL otherwise.
    .ovr <- function(a) {
      if (is.null(delta_override)) {
        return(NULL)
      }
      g <- if (!is.null(genus_vec) && .usable(genus_vec[a])) as.character(genus_vec[a]) else NA_character_
      if (!is.na(g) && g %in% names(delta_override)) delta_override[[g]] else delta_override[[1L]]
    }

    h2_gap_mu <- model_params$H2$gap_mean %||% 0
    h3_gap_mu <- model_params$H3$gap_mean %||% 0

    # Per-genus H2 delta AND variance (see train_likelihood_model()'s
    # "Per-genus delta shrinkage" section): prefer the anchor candidate's own
    # genus-specific estimates when the model has one; otherwise the pooled
    # global values. used_h2_delta/used_h2_tau_sq record what was resolved
    # BEFORE delta_override (see this function's header comment), read by the
    # Monte Carlo section to build its resampling distribution. H2/H3 mean
    # anchor: the ANCHOR'S OWN resolved species mean (used_mu1[a], species
    # floor applied, mu_override not yet), falling back to global_mu.
    .resolve_h2 <- function(a) {
      g <- if (!is.null(genus_vec)) genus_vec[a] else NA
      d <- h2_delta
      sg <- h2_sigma
      src <- "global_fallback"
      n_used <- NA_real_
      matched <- FALSE
      q_id <- model_params$H2$q_identical %||% 0
      lk <- model_params$H2_Lookup
      if (!is.null(genus_vec) && !is.null(lk) && nrow(lk) > 0L && !is.na(g)) {
        gi <- match(g, lk$genus)
        # A lookup row whose delta is not finite, or whose variance is not a
        # positive finite number, cannot value a ring (an NA gives an NA
        # density; a zero variance an infinite one, which turns the unit's
        # normalisation into NaN): such a genus falls back to the pooled values.
        if (!is.na(gi) && (!is.finite(lk$delta_shrunk[gi]) ||
          ("var_shrunk" %in% names(lk) && !(is.finite(lk$var_shrunk[gi]) && lk$var_shrunk[gi] > 0)))) {
          gi <- NA_integer_
        }
        if (!is.na(gi)) {
          d <- lk$delta_shrunk[gi]
          src <- "genus_specific"
          n_used <- lk$n_pairs[gi]
          matched <- TRUE
          if ("var_shrunk" %in% names(lk)) sg[1L, 1L] <- lk$var_shrunk[gi]
          if ("q_identical" %in% names(lk) && is.finite(lk$q_identical[gi])) q_id <- lk$q_identical[gi]
        }
      }
      tau <- if (has_n_info) {
        if (matched) {
          w_h2 <- n_used / (n_used + prior_weight_val)
          w_h2^2 * sg[1L, 1L] / n_used
        } else {
          sg[1L, 1L] / prior_weight_val
        }
      } else {
        NA_real_
      }
      o <- .ovr(a)
      list(
        delta = d, tau_sq = tau, src = src, sigma = sg, q_id = q_id,
        d_use = if (is.null(o)) d else o,
        mu = if (!is.na(used_mu1[a])) used_mu1[a] else global_mu[1L]
      )
    }
    .dens <- function(a, mean_s, gap_mu, sig) {
      if (use_1d) {
        stats::dnorm(s_vec[a], mean = mean_s, sd = sqrt(sig[1L, 1L]))
      } else {
        mvtnorm::dmvnorm(c(s_vec[a], g_vec[a]), mean = c(mean_s, gap_mu), sigma = sig)
      }
    }
    # H2 at anchor a: shifted Gaussian, mixed with the anchor's own H1 density
    # at weight q_identical (an unsequenced congener with an IDENTICAL barcode
    # scores against the anchor as a conspecific would).
    .h2_at <- function(a) {
      rs <- .resolve_h2(a)
      v <- .dens(a, rs$mu - rs$d_use, h2_gap_mu, rs$sigma)
      if (isTRUE(rs$q_id > 0)) v <- rs$q_id * h1_vals[a] + (1 - rs$q_id) * v
      c(rs, list(val = v))
    }
    # H3 at anchor a: that anchor's genus delta plus the global H3 offset.
    .h3_at <- function(a) {
      rs <- .resolve_h2(a)
      d3 <- rs$d_use + (h3_delta - h2_delta)
      c(rs, list(val = .dens(a, rs$mu - d3, h3_gap_mu, h3_sigma)))
    }

    # Genus rings (H2)
    g_chr <- if (!is.null(genus_vec)) as.character(genus_vec) else rep(NA_character_, n_c)
    f_chr <- if (!is.null(family_vec)) as.character(family_vec) else rep(NA_character_, n_c)
    h2_keys <- unique(g_chr[has_tax])
    h2_anchor <- if (length(h2_keys) > 0L) {
      vapply(h2_keys, function(g) .pick_anchor(which(has_tax & g_chr == g)), integer(1))
    } else {
      unit_anchor
    }
    if (length(h2_keys) == 0L) h2_keys <- NA_character_
    h2_res <- lapply(h2_anchor, .h2_at)
    # Family rings (H3): the same rule one rank up.
    h3_keys <- unique(f_chr[fam_ok])
    h3_anchor <- if (length(h3_keys) > 0L) {
      vapply(h3_keys, function(f) .pick_anchor(which(fam_ok & f_chr == f)), integer(1))
    } else {
      unit_anchor
    }
    if (length(h3_keys) == 0L) h3_keys <- NA_character_
    h3_res <- lapply(h3_anchor, .h3_at)

    # Outer rings (order, class): the unit anchor, each ring's shift applied on
    # top of whichever H2 shift was resolved for that anchor's genus.
    u_res <- .resolve_h2(unit_anchor)
    ring_vals <- vapply(model_params$Rings %||% list(), function(R) {
      .dens(unit_anchor, u_res$mu - (u_res$d_use + (R$delta - h2_delta)), 0, R$sigma)
    }, numeric(1))

    h2_val <- stats::setNames(vapply(h2_res, `[[`, numeric(1), "val"), h2_keys)
    h3_val <- stats::setNames(vapply(h3_res, `[[`, numeric(1), "val"), h3_keys)
    if (zero_all) {
      h2_val[] <- 0
      h3_val[] <- 0
      ring_vals[] <- 0
    }

    list(
      h1 = h1_vals, h2 = h2_val, h3 = h3_val, rings = ring_vals,
      h2_anchor = unname(h2_anchor), h3_anchor = unname(h3_anchor),
      unit_anchor = unit_anchor, unit_tied = unit_tied,
      h2_delta_source = stats::setNames(vapply(h2_res, `[[`, character(1), "src"), h2_keys),
      h3_delta_source = stats::setNames(vapply(h3_res, `[[`, character(1), "src"), h3_keys),
      ring_delta_source = u_res$src,
      used_mu1 = used_mu1, used_sigma1 = used_sigma1, used_tau_sq1 = used_tau_sq1,
      used_h2_delta = stats::setNames(vapply(h2_res, `[[`, numeric(1), "delta"), h2_keys),
      used_h2_tau_sq = stats::setNames(vapply(h2_res, `[[`, numeric(1), "tau_sq"), h2_keys)
    )
  }

  # ---- 5. POINT ESTIMATE ----------------------------------------------------
  genus_vec <- if (!is.na(genus_rank_col) && genus_rank_col %in% names(cand)) {
    cand[[genus_rank_col]]
  } else {
    NULL
  }

  family_vec <- if (!is.na(family_rank_col) && family_rank_col %in% names(cand)) {
    cand[[family_rank_col]]
  } else {
    NULL
  }
  # A real BLAST hit outranks a restored row at an equal score when choosing
  # a ring's anchor (see .pick_anchor() in .calc_likelihoods()).
  restored_vec <- if ("is_restored" %in% names(cand)) cand$is_restored %in% TRUE else NULL

  primary <- .calc_likelihoods(cand$score_logit, cand$gap_logit,
    cand$p_med, cand$taxon_name,
    use_1d = is_singleton, genus_vec = genus_vec,
    family_vec = family_vec, restored_vec = restored_vec
  )

  # Coverage-adjusted point estimate: inflate sigma_score by 1/coverage for
  # each candidate taxon. When coverage is absent or all = 1, identical to
  # primary. H2/H3 sigmas are global fixed parameters and are not inflated.
  has_coverage <- "coverage" %in% names(cand)
  primary_cov <- .calc_likelihoods(cand$score_logit, cand$gap_logit,
    cand$p_med, cand$taxon_name,
    use_1d = is_singleton,
    cov_vec = if (has_coverage) cand$coverage else NULL,
    genus_vec = genus_vec, family_vec = family_vec, restored_vec = restored_vec
  )

  # Evidence-adjusted point estimate: scale sigma_score by 1/sqrt(evidence_ratio)
  # for each candidate taxon, where evidence_ratio = the candidate's own raw
  # evidence quantity (e.g. DNA read depth) divided by model_params$Query_
  # Calibration$reference_evidence (a baseline set once, in bulk, by
  # calibrate_query_noise() -- never re-derived here, so this works
  # identically for a single-observation call as for a large batch). NULL
  # (no-op, identical to primary) when evidence_col isn't supplied, isn't
  # present in candidate_df, or the model was never calibrated with a
  # reference_evidence baseline -- never guessed.
  reference_evidence <- model_params$Query_Calibration$reference_evidence
  has_evidence <- !is.null(evidence_col) && evidence_col %in% names(cand) &&
    !is.null(reference_evidence) && !is.na(reference_evidence) && reference_evidence > 0
  primary_evidence <- .calc_likelihoods(
    cand$score_logit, cand$gap_logit, cand$p_med, cand$taxon_name,
    use_1d = is_singleton,
    evidence_vec = if (has_evidence) cand[[evidence_col]] / reference_evidence else NULL,
    genus_vec = genus_vec, family_vec = family_vec, restored_vec = restored_vec
  )

  # Build result rows for H1
  df_h1 <- cand |>
    dplyr::mutate(
      hypothesis_type = "specific_candidate",
      raw_likelihood = primary$h1,
      raw_likelihood_cov = primary_cov$h1,
      raw_likelihood_evidence = primary_evidence$h1
    )

  # Build the unreferenced rows. Each ring is named at the SAME anchor
  # candidate that valued it (primary$h2_anchor / h3_anchor / unit_anchor, all
  # chosen by .pick_anchor() inside .calc_likelihoods()): one genus ring
  # (unreferenced_species) per usable genus, one family ring
  # (unreferenced_genus) per usable family, and one row per coarser ring for
  # the unit anchor. A unit with no usable genus keeps a single ring per tier,
  # named by the nearest real rank of the unit anchor.
  finest <- if (length(rank_cols) >= 1L) rank_cols[length(rank_cols)] else NULL
  second <- if (length(rank_cols) >= 2L) rank_cols[length(rank_cols) - 1L] else NULL

  # A placeholder rank value ("unk_family") names no taxon; blank it so the
  # rows are named by the nearest real rank, not by the placeholder.
  .anchor_row <- function(a) {
    br <- cand[a, , drop = FALSE]
    for (rc in intersect(rank_cols, names(br))) {
      if (is.character(br[[rc]]) && .is_placeholder_rank(br[[rc]])) {
        br[[rc]] <- NA_character_
      }
    }
    br
  }
  .ring_row <- function(a, blank, type, val, src) {
    rw <- .anchor_row(a)
    for (bc in intersect(blank, names(rw))) rw[[bc]] <- NA_character_
    rw <- TaxaTools::create_taxon_names(rw, rank_cols)
    rw$hypothesis_type <- type
    # H2/H3 sigmas are global fixed values: no coverage or evidence inflation.
    rw$raw_likelihood <- val
    rw$raw_likelihood_cov <- val
    rw$raw_likelihood_evidence <- val
    rw$h2_delta_source <- src
    rw
  }

  # Derive H2 taxon_name: finest rank NA -> create_taxon_names picks genus.
  # Derive H3 taxon_name: two finest ranks NA -> create_taxon_names picks family.
  h2_rows_l <- lapply(seq_along(primary$h2), function(k) {
    .ring_row(primary$h2_anchor[k], finest, "unreferenced_species",
      primary$h2[[k]], primary$h2_delta_source[[k]])
  })
  h3_rows_l <- lapply(seq_along(primary$h3), function(k) {
    .ring_row(primary$h3_anchor[k], c(finest, second), "unreferenced_genus",
      primary$h3[[k]], primary$h3_delta_source[[k]])
  })
  # row taxon_name of each ring, for the Monte Carlo mapping back to a ring
  h2_row_names <- vapply(h2_rows_l, function(r) as.character(r$taxon_name[1L]), character(1))
  h3_row_names <- vapply(h3_rows_l, function(r) as.character(r$taxon_name[1L]), character(1))

  # Outer ring rows: named by the unit anchor's own order (class); skipped
  # when the anchor has no real value at that rank.
  #
  # Tied anchors across clades. The unit anchor is chosen among the candidates
  # tied on the top transformed score (primary$unit_tied); after the score,
  # only the H1 density and raw identity separate them. When those tied
  # candidates hold two or more real values at a ring's rank, the ring's
  # clade is not determined by the read: it is named at the tied candidates'
  # lowest common rank instead (lineage at and above it kept, finer ranks NA,
  # coarser lineage columns of candidate_df included in the search), and
  # ring_member_clades lists the tied values at the ring's own rank, and
  # ring_lca_status says what was done: "lca" (named at the common rank) or
  # "anchor_fallback" (no rank among the available lineage columns is common
  # to them: the ring keeps the anchor's label, flagged, its members listed,
  # for a registry or a caller to name at their common ancestor). The
  # ring's VALUE is unchanged: it is still evaluated at the tie-broken anchor,
  # which shares the tied candidates' score.
  unit_row <- .anchor_row(primary$unit_anchor)
  tied <- primary$unit_tied
  lca_ladder <- c(lca_extra_cols, rank_cols) # coarse to fine
  # values of the tied candidates at `col`; all_real = TRUE returns NULL when
  # any tied candidate lacks a real value there (a common rank must hold for
  # EVERY tied candidate, not just those that carry the rank)
  .tied_values <- function(col, all_real = FALSE) {
    v <- if (col %in% names(cand)) {
      cand[[col]][tied]
    } else if (!is.null(cand_extra) && col %in% names(cand_extra)) {
      cand_extra[[col]][match(cand$taxon_name[tied], cand_extra$taxon_name)]
    } else {
      character(0)
    }
    v <- as.character(v)
    ok <- !is.na(v) & nzchar(trimws(v)) & !.is_placeholder_rank(v)
    if (all_real && (length(v) == 0L || !all(ok))) {
      return(NULL)
    }
    sort(unique(v[ok]))
  }
  ring_rows <- list()
  for (ri in seq_along(model_params$Rings %||% list())) {
    R <- model_params$Rings[[ri]]
    if (!R$rank %in% rank_cols || !R$rank %in% names(unit_row)) next
    v <- unit_row[[R$rank]]
    if (is.na(v) || .is_placeholder_rank(v)) next
    finer <- rank_cols[seq_along(rank_cols) > match(R$rank, rank_cols)]
    rw <- .ring_row(
      primary$unit_anchor, finer, R$hypothesis_type,
      primary$rings[ri], primary$ring_delta_source
    )
    rw$ring_member_clades <- NA_character_
    rw$ring_lca_status <- NA_character_
    members <- if (length(tied) > 1L) .tied_values(R$rank) else character(0)
    if (length(members) > 1L) {
      above <- rev(lca_ladder[seq_len(match(R$rank, lca_ladder) - 1L)]) # finest first
      lca_rank <- NA_character_
      lca_name <- NA_character_
      for (cr in above) {
        cv <- .tied_values(cr, all_real = TRUE)
        if (length(cv) == 1L) {
          lca_rank <- cr
          lca_name <- cv
          break
        }
      }
      rw$ring_member_clades <- paste(members, collapse = "|")
      if (is.na(lca_rank)) {
        # no common rank among the available columns: keep the anchor's label (flagged)
        rw$ring_lca_status <- "anchor_fallback"
      } else {
        for (bc in intersect(rank_cols, names(rw))) {
          if (match(bc, lca_ladder) > match(lca_rank, lca_ladder)) rw[[bc]] <- NA_character_
        }
        if (lca_rank %in% names(rw)) rw[[lca_rank]] <- lca_name
        rw$ring_lca_status <- "lca"
        rw$.lca_name <- lca_name
        rw$.lca_rank <- lca_rank
      }
    }
    ring_rows[[length(ring_rows) + 1L]] <- rw
  }

  res <- dplyr::bind_rows(c(list(df_h1), h2_rows_l, h3_rows_l, ring_rows))

  # Re-derive taxon_name for H1 rows too (ensures consistency with TaxaTools)
  res <- TaxaTools::create_taxon_names(res, rank_cols)
  # a tied-anchor ring named at the common rank keeps that name, which can lie
  # above rank_system (candidate_df's coarser lineage)
  if (!"ring_member_clades" %in% names(res)) res$ring_member_clades <- NA_character_
  if (!"ring_lca_status" %in% names(res)) res$ring_lca_status <- NA_character_
  lca_k <- which(res$ring_lca_status %in% "lca")
  if (length(lca_k) > 0L) {
    res$taxon_name[lca_k] <- res$.lca_name[lca_k]
    res$taxon_name_rank[lca_k] <- res$.lca_rank[lca_k]
  }

  # ---- CONFUSION-RISK COLUMNS ------------------------------------------------
  # species_confusion_risk/genus_confusion_risk/family_confusion_risk: a
  # model-independent, score-ONLY diagnostic of the risk that the raw match
  # score is equally well explained by a confusable relative at the rank a
  # hypothesis resolved to (P(a real congener/confamilial/cross-family pair
  # would score this high or higher), read off model_params$
  # Confusion_Risk_Curves -- see .lookup_confusion_risk_value()'s own header
  # for why HIGHER values mean MORE confusable, i.e. WEAKER evidence for the
  # call, matching this ecosystem's existing high=concern convention, e.g.
  # TaxaFlag::flag_contaminant()'s contaminant_score). Evaluated per row at
  # THAT row's own genus/family (H2 rows retain genus; H3 rows retain family
  # only) and its own observed score (each ring's anchor p_med, i.e. the
  # anchor's score) -- res still carries genus_rank_col/family_rank_col
  # columns at this point (only nulled by create_taxon_names for
  # taxon_name/taxon_name_rank purposes, not the raw taxonomy columns
  # themselves). NA whenever the model has no Confusion_Risk_Curves for that
  # tier, or this row's own genus/family is NA (H3 rows always lack a genus;
  # family_confusion_risk only needs family, present for all three hypothesis
  # types when rank_system carries one at all).
  confusion_risk_curves <- model_params$Confusion_Risk_Curves
  n_res <- nrow(res)
  genus_vals_res <- if (!is.na(genus_rank_col) && genus_rank_col %in% names(res)) {
    res[[genus_rank_col]]
  } else {
    rep(NA_character_, n_res)
  }
  family_vals_res <- if (!is.na(family_rank_col) && family_rank_col %in% names(res)) {
    res[[family_rank_col]]
  } else {
    rep(NA_character_, n_res)
  }
  obs_pct_res <- res$p_med * 100

  res$species_confusion_risk <- if (!is.null(confusion_risk_curves) && !is.null(confusion_risk_curves$species)) {
    vapply(seq_len(n_res), function(i) {
      if (is.na(genus_vals_res[i])) {
        return(NA_real_)
      }
      .lookup_confusion_risk_value(
        obs_pct_res[i], genus_vals_res[i],
        confusion_risk_curves$species$fpr_by_genus_shrunk,
        confusion_risk_curves$species$fpr_pooled
      )
    }, numeric(1))
  } else {
    rep(NA_real_, n_res)
  }

  res$genus_confusion_risk <- if (!is.null(confusion_risk_curves) && !is.null(confusion_risk_curves$genus)) {
    vapply(seq_len(n_res), function(i) {
      if (is.na(family_vals_res[i])) {
        return(NA_real_)
      }
      .lookup_confusion_risk_value(
        obs_pct_res[i], family_vals_res[i],
        confusion_risk_curves$genus$fpr_by_family_shrunk,
        confusion_risk_curves$genus$fpr_pooled
      )
    }, numeric(1))
  } else {
    rep(NA_real_, n_res)
  }

  res$family_confusion_risk <- if (!is.null(confusion_risk_curves) && !is.null(confusion_risk_curves$family)) {
    vapply(seq_len(n_res), function(i) {
      .lookup_confusion_risk_value(obs_pct_res[i], NA_character_, NULL, confusion_risk_curves$family$fpr_pooled)
    }, numeric(1))
  } else {
    rep(NA_real_, n_res)
  }

  res_agg <- res |>
    dplyr::group_by(hypothesis_type, taxon_name, taxon_name_rank) |>
    dplyr::summarise(
      raw_likelihood = max(raw_likelihood, na.rm = TRUE),
      raw_likelihood_cov = max(raw_likelihood_cov, na.rm = TRUE),
      raw_likelihood_evidence = max(raw_likelihood_evidence, na.rm = TRUE),
      species_confusion_risk = dplyr::first(species_confusion_risk),
      genus_confusion_risk = dplyr::first(genus_confusion_risk),
      family_confusion_risk = dplyr::first(family_confusion_risk),
      # Anchor/own score on the percent scale; read back below for the unit's
      # best raw identity (specific_candidate rows only).
      .p_med_pct = dplyr::first(p_med) * 100,
      # NA for specific_candidate rows (only H2/H3 rows carry this);
      # each unreferenced_species/unreferenced_genus group has a
      # single row, so first() is unambiguous.
      h2_delta_source = dplyr::first(h2_delta_source),
      ring_member_clades = dplyr::first(ring_member_clades),
      ring_lca_status = dplyr::first(ring_lca_status),
      .groups = "drop"
    )

  # own_rank_confusion_risk: convenience column pointing at whichever of the
  # three *_confusion_risk values matches this row's OWN resolved rank
  # (species_confusion_risk for specific_candidate, genus_confusion_risk for
  # unreferenced_species, family_confusion_risk for unreferenced_genus) --
  # species_confusion_risk/genus_confusion_risk/family_confusion_risk
  # themselves are always populated (where computable) for every row
  # regardless of hypothesis_type, so a reviewer can also see e.g. "resolved
  # to species, but genus_confusion_risk is also high."
  res_agg$own_rank_confusion_risk <- dplyr::case_when(
    res_agg$hypothesis_type == "specific_candidate" ~ res_agg$species_confusion_risk,
    res_agg$hypothesis_type == "unreferenced_species" ~ res_agg$genus_confusion_risk,
    res_agg$hypothesis_type == "unreferenced_genus" ~ res_agg$family_confusion_risk,
    TRUE ~ NA_real_
  )

  # ---- 6. NORMALISE TO LIKELIHOOD RATIOS ------------------------------------
  max_lik <- max(res_agg$raw_likelihood, na.rm = TRUE)
  max_lik_cov <- max(res_agg$raw_likelihood_cov, na.rm = TRUE)
  max_lik_evidence <- max(res_agg$raw_likelihood_evidence, na.rm = TRUE)
  if (max_lik == 0 || is.na(max_lik)) max_lik <- 1
  if (max_lik_cov == 0 || is.na(max_lik_cov)) max_lik_cov <- 1
  if (max_lik_evidence == 0 || is.na(max_lik_evidence)) max_lik_evidence <- 1

  res_agg <- res_agg |>
    dplyr::mutate(
      score_likelihood          = raw_likelihood / max_lik,
      score_likelihood_cov      = raw_likelihood_cov / max_lik_cov,
      score_likelihood_evidence = raw_likelihood_evidence / max_lik_evidence
    ) |>
    dplyr::filter(
      score_likelihood >= ratio_threshold |
        hypothesis_type != "specific_candidate"
    )

  # ---- 7. MONTE CARLO SIMULATION (optional) ---------------------------------
  # score_likelihood_mean/score_likelihood_sd represent genuine uncertainty in
  # the LIKELIHOOD ESTIMATE ITSELF -- driven by how much reference data
  # calibrated each candidate's trained mean (H1: n_obs_species; H2: n_pairs
  # behind its genus-specific delta, or prior_weight when no genus-specific
  # delta exists) -- not, as an earlier design did, by resampling the query's
  # own OBSERVED score around the population's overall spread (a different
  # quantity: how sensitive the density is to where the query happens to
  # land, not how confidently the species' own mean is known). Each simulated
  # draw perturbs the CANDIDATE'S TRAINED MEAN by its own (shrinkage-
  # consistent -- see .calc_likelihoods()'s used_tau_sq1/used_h2_tau_sq
  # comment) estimation uncertainty and evaluates the query's real, fixed
  # observed point against that draw -- so a poorly-referenced species, and
  # H2/H3 (which borrow rather than observe), correctly get a wider
  # score_likelihood_sd, while well-referenced species converge toward the
  # deterministic point estimate as n grows. Reuses primary_evidence's own
  # per-candidate resolved mean/variance (species floor + evidence gate,
  # whichever applied) rather than re-deriving them, so a low-depth
  # candidate's already-widened sigma also widens its mean uncertainty here at
  # no extra cost.
  #
  # Falls back to resampling the observed score by the global population
  # sigma when H1_Lookup carries no species-level data at all (a model with
  # no species observed at training time). n_obs_species itself is validated
  # present whenever H1_Lookup is non-empty (see the schema check near the
  # top of .evaluate_one_query()), so that is not a separate case here.
  has_n_info <- !is.null(model_params$H1_Lookup) &&
    nrow(model_params$H1_Lookup) > 0L

  if (n_sims > 0L && nrow(res_agg) > 0L) {
    sim_mat <- matrix(NA_real_, nrow = nrow(res_agg), ncol = n_sims)

    # Pre-compute index mapping: res_agg row -> cand row(s) for H1 lookup
    h1_idx_map <- vector("list", nrow(res_agg))
    h2_rows <- integer(0L)
    h3_rows <- integer(0L)
    h2_keys_mc <- integer(0L)
    h3_keys_mc <- integer(0L)
    .ring_key <- function(nm, row_names) {
      k <- match(nm, row_names)
      if (is.na(k)) 1L else k
    }
    ring_types <- vapply(model_params$Rings %||% list(), function(R) R$hypothesis_type, character(1))
    ring_rows_mc <- lapply(ring_types, function(x) integer(0L))
    for (r in seq_len(nrow(res_agg))) {
      ht <- res_agg$hypothesis_type[r]
      if (ht == "specific_candidate") {
        h1_idx_map[[r]] <- which(cand$taxon_name == res_agg$taxon_name[r])
      } else if (ht == "unreferenced_species") {
        # genus ring: map the row back to its genus (position in primary$h2)
        h2_rows <- c(h2_rows, r)
        h2_keys_mc <- c(h2_keys_mc, .ring_key(res_agg$taxon_name[r], h2_row_names))
      } else if (ht %in% ring_types) {
        k <- match(ht, ring_types)
        ring_rows_mc[[k]] <- c(ring_rows_mc[[k]], r)
      } else {
        h3_rows <- c(h3_rows, r)
        h3_keys_mc <- c(h3_keys_mc, .ring_key(res_agg$taxon_name[r], h3_row_names))
      }
    }

    nc <- nrow(cand)

    if (has_n_info) {
      # SD of the TRAINED MEAN/delta itself (not of the observed score),
      # already shrinkage-consistent -- see .calc_likelihoods()'s
      # used_tau_sq1/used_h2_tau_sq comment for the derivation. Falls back to
      # 0 (no added uncertainty, matching the point estimate exactly) only
      # when genuinely unknown -- conservative, not a guess.
      mean_sd1 <- sqrt(primary_evidence$used_tau_sq1)
      mean_sd1[is.na(mean_sd1)] <- 0
      h2_delta_sd <- sqrt(primary$used_h2_tau_sq)
      h2_delta_sd[is.na(h2_delta_sd)] <- 0

      for (sim_i in seq_len(n_sims)) {
        mu_sim <- stats::rnorm(nc, mean = primary_evidence$used_mu1, sd = mean_sd1)
        # one resampled delta PER GENUS ring, each with its own variance
        delta_sim <- stats::setNames(
          stats::rnorm(length(primary$used_h2_delta),
            mean = primary$used_h2_delta, sd = h2_delta_sd
          ),
          names(primary$used_h2_delta)
        )

        sim_res <- .calc_likelihoods(cand$score_logit, cand$gap_logit,
          cand$p_med, cand$taxon_name,
          use_1d = is_singleton, genus_vec = genus_vec,
          family_vec = family_vec, restored_vec = restored_vec,
          mu_override = mu_sim, delta_override = delta_sim
        )

        iter_liks <- numeric(nrow(res_agg))
        for (r in seq_len(nrow(res_agg))) {
          m <- h1_idx_map[[r]]
          if (!is.null(m) && length(m) > 0L) iter_liks[r] <- max(sim_res$h1[m])
        }
        if (length(h2_rows) > 0L) iter_liks[h2_rows] <- sim_res$h2[h2_keys_mc]
        if (length(h3_rows) > 0L) iter_liks[h3_rows] <- sim_res$h3[h3_keys_mc]
        for (k in seq_along(ring_rows_mc)) {
          if (length(ring_rows_mc[[k]]) > 0L) iter_liks[ring_rows_mc[[k]]] <- sim_res$rings[k]
        }

        iter_max <- max(iter_liks, na.rm = TRUE)
        if (iter_max == 0 || is.na(iter_max)) iter_max <- 1
        sim_mat[, sim_i] <- iter_liks / iter_max
      }
    } else {
      # No species-level H1_Lookup data at all: resample the observed score
      # by the global population sigma instead.
      for (sim_i in seq_len(n_sims)) {
        sim_scores <- stats::rnorm(nc, mean = cand$score_logit, sd = model_sd_score)

        if (nc <= 1L) {
          sim_gaps <- max_gap_ceiling
        } else {
          ss <- sort(sim_scores, decreasing = TRUE)
          sim_gaps <- pmin(
            ifelse(sim_scores >= ss[1L] - .Machine$double.eps * 100,
              sim_scores - ss[2L],
              sim_scores - ss[1L]
            ),
            max_gap_ceiling
          )
        }

        sim_res <- .calc_likelihoods(sim_scores, sim_gaps,
          cand$p_med, cand$taxon_name,
          use_1d = is_singleton, genus_vec = genus_vec,
          family_vec = family_vec, restored_vec = restored_vec
        )

        iter_liks <- numeric(nrow(res_agg))
        for (r in seq_len(nrow(res_agg))) {
          m <- h1_idx_map[[r]]
          if (!is.null(m) && length(m) > 0L) {
            iter_liks[r] <- max(sim_res$h1[m])
          }
        }
        if (length(h2_rows) > 0L) iter_liks[h2_rows] <- sim_res$h2[h2_keys_mc]
        if (length(h3_rows) > 0L) iter_liks[h3_rows] <- sim_res$h3[h3_keys_mc]
        for (k in seq_along(ring_rows_mc)) {
          if (length(ring_rows_mc[[k]]) > 0L) iter_liks[ring_rows_mc[[k]]] <- sim_res$rings[k]
        }

        iter_max <- max(iter_liks, na.rm = TRUE)
        if (iter_max == 0 || is.na(iter_max)) iter_max <- 1
        sim_mat[, sim_i] <- iter_liks / iter_max
      }
    }

    res_agg$score_likelihood_mean <- rowMeans(sim_mat, na.rm = TRUE)
    res_agg$score_likelihood_sd <- apply(sim_mat, 1L, stats::sd, na.rm = TRUE)
  } else {
    res_agg$score_likelihood_mean <- res_agg$score_likelihood
    res_agg$score_likelihood_sd <- 0
  }

  # Final filter on mean (after simulation). Same exemption as the point-
  # estimate filter above: only specific candidates are dropped. The generic
  # unreferenced rows are the channel that lets a poorly-referenced source
  # compete once the prior is applied; dropping them here, on the likelihood
  # alone, would remove hypotheses that can win on the posterior.
  res_agg <- dplyr::filter(
    res_agg,
    score_likelihood_mean >= ratio_threshold |
      hypothesis_type != "specific_candidate"
  )

  # Unit-level best raw identity (percent scale): the maximum of the
  # per-taxon median scores (p_med) over the specific_candidate rows that
  # survive; NA when none do. Repeated on every row.
  spec_pct <- res_agg$.p_med_pct[res_agg$hypothesis_type == "specific_candidate"]
  spec_pct <- spec_pct[is.finite(spec_pct)]
  res_agg$best_identity <- if (length(spec_pct) > 0L) max(spec_pct) else NA_real_

  res_agg |>
    dplyr::select(
      hypothesis_type, taxon_name, taxon_name_rank,
      raw_likelihood, raw_likelihood_cov, raw_likelihood_evidence,
      score_likelihood, score_likelihood_mean, score_likelihood_sd,
      score_likelihood_cov, score_likelihood_evidence, h2_delta_source,
      species_confusion_risk, genus_confusion_risk, family_confusion_risk,
      own_rank_confusion_risk, ring_member_clades, ring_lca_status, best_identity
    ) |>
    dplyr::arrange(dplyr::desc(score_likelihood_mean))
}

#' Absolute-fit columns for a vector of unit best identities
#'
#' @param best_identity Numeric, percent scale (one value per row).
#' @param thresholds Named numeric (species/genus/family subset, NAs removed),
#'   on the same percent scale.
#' @return Data frame with `best_identity`, `best_identity_rank`,
#'   `poor_absolute_fit`.
#' @noRd
.absolute_fit_columns <- function(best_identity, thresholds) {
  n <- length(best_identity)
  rank_out <- rep(NA_character_, n)
  poor <- rep(NA, n)
  if (length(thresholds) > 0L) {
    tol <- 1e-8
    # finest first
    ord <- intersect(c("species", "genus", "family"), names(thresholds))
    for (i in seq_len(n)) {
      b <- best_identity[i]
      if (is.na(b)) next
      hit <- ord[b >= thresholds[ord] - tol]
      rank_out[i] <- if (length(hit) > 0L) hit[[1L]] else NA_character_
      poor[i] <- length(hit) == 0L
    }
  }
  data.frame(
    best_identity = best_identity,
    best_identity_rank = rank_out,
    poor_absolute_fit = as.logical(poor),
    stringsAsFactors = FALSE
  )
}

#' Truncate a character vector of observation_ids for a warning message
#'
#' Shows up to the first 5 ids, then a "... (N more)" summary -- shared by
#' both `evaluate_likelihoods()` $unresolved warnings (coverage-zeroed and
#' coarser-than-rank_system) so the two stay formatted identically.
#'
#' @param ids Character vector of observation_ids.
#' @return A single formatted string.
#' @noRd
.format_id_list <- function(ids) {
  if (length(ids) <= 5L) {
    paste(ids, collapse = ", ")
  } else {
    paste0(
      paste(ids[1:5], collapse = ", "),
      sprintf(", ... (%d more)", length(ids) - 5L)
    )
  }
}

#' Convert match scores to likelihoods for all queries
#'
#' Applies the trained likelihood model to every `observation_id` in the match
#' object and returns a tidy data frame suitable for input to
#' `TaxaAssign::compute_posterior()`.
#'
#' For each query the function:
#' \enumerate{
#'   \item Groups candidates by `taxon_name` and takes the median score
#'     across references (robust to outlier accessions and sample-size bias).
#'   \item Logit-transforms and computes the gap relative to the runner-up
#'     taxon.
#'   \item Looks up species-specific parameters from the model (with
#'     hierarchical fallback to genus, then global mean).
#'   \item Evaluates H1/H2/H3 likelihoods and normalises to ratios.
#' }
#'
#' @param match_df Data frame in the canonical match-object format (output of
#'   `TaxaMatch::standardize_match_data()` or user-supplied).  Must contain
#'   `observation_id`, `score_original` (or `p_match` or `score`),
#'   `taxon_name`, `taxon_name_rank`,
#'   and taxonomy columns matching `rank_system`.
#' @param model_params Object of class `"taxa_model_params"` from
#'   [train_likelihood_model()]. The scale H1/H2/H3 were trained on
#'   (`model_params$Score_Transform`, `"logit"` or `"sqrt_mismatch"`) is read
#'   automatically -- callers do not supply or track it separately.
#'   `evidence_col`/`min_coverage` work identically regardless of
#'   `Score_Transform`: their `SE(transform(score)) propto 1/sqrt(N)`
#'   justification holds (with a different, `p`-dependent proportionality
#'   constant) for either scale, confirmed via the delta method.
#' @param rank_system Character vector of rank names **coarse to fine**
#'   (e.g., `c("family", "genus", "species")`). Default `NULL` auto-detects
#'   from columns in `match_df`.
#' @param ratio_threshold Minimum likelihood ratio to retain a specific
#'   candidate (default `0`, which retains every one).  Specific candidates
#'   with likelihood ratio below the threshold are dropped; the generic
#'   `unreferenced_species`/`unreferenced_genus` rows are always retained,
#'   because their prior can make them competitive on the posterior even when
#'   their likelihood is small.  This removes noise hypotheses that would
#'   not meaningfully affect posterior probabilities.  Note: the per-species
#'   sigma floor (see Details) ensures that well-sampled species with
#'   artificially tight training distributions still clear this threshold at
#'   realistic query scores, so the default `0.01` is appropriate for most
#'   sequence/image/acoustic workflows.
#' @param min_match_threshold Minimum raw score to consider a candidate
#'   (default `0.50`).  Queries whose best candidate scores below 50% identity
#'   are considered unmatchable and routed to the `$unresolved` output for
#'   re-evaluation with a coarser `rank_system`.
#' @param alpha Mahalanobis p-value cutoff for outlier rejection (default
#'   `0.001`).  See `.evaluate_one_query()` for full description.
#' @param n_sims Monte Carlo simulations per query (default `0` = point
#'   estimate only).
#' @param score_bounds Optional `c(min, max)` for score normalization.
#' @param logit_epsilon Logit clipping value (default `1e-4`).
#' @param max_gap_ceiling Gap cap (default `5.0`).  Caps gap at 5 logit units
#'   (roughly the gap between 99.3% and 50% identity) to prevent extreme
#'   outliers from dominating model estimates.
#' @param min_coverage Numeric or `NULL` (default `NULL`).  When not `NULL`
#'   and the match object contains a `coverage` column (e.g., BLAST `qcovs`
#'   divided by 100, or bounding-box area from
#'   `TaxaMatch::read_animl_output(bbox_cols=)`), candidate rows below this
#'   threshold are dropped **before** per-taxon score aggregation.  A
#'   `coverage` column can be added to any match object via the `coverage_col`
#'   parameter of `TaxaMatch::standardize_match_data()`.
#'
#'   Typical values: `0.8` (80% query coverage) for DNA BLAST results.
#'   `NA` coverage values are always retained (treated as fully covered).
#'   When `coverage` is absent from `match_df`, this parameter is silently
#'   ignored.
#'
#'   \strong{Every candidate below threshold:} when
#'   `min_coverage` drops EVERY candidate row for a given `observation_id`,
#'   that observation is routed to `$unresolved` (with a named warning)
#'   instead of erroring -- the same degrade-gracefully convention already
#'   used for the coarser-than-`rank_system` case above. Confirmed to hit
#'   195/800 (24.4%) of real test queries in a real production A/B
#'   comparison at a Youden's-J-calibrated `min_coverage`.
#'   Re-run `evaluate_likelihoods()` on `$unresolved` with
#'   a lower (or `NULL`) `min_coverage` to resolve these queries.
#' @param evidence_col Character or `NULL` (default `NULL`). Name of a column
#'   in `match_df` giving each candidate's raw evidence quantity (e.g. DNA read
#'   depth, image detection count, acoustic recording duration -- whatever is
#'   appropriate for the data type). When supplied, `H1` sigma is rescaled by
#'   a factor `1/sqrt(evidence_ratio)`, where `evidence_ratio` is this
#'   quantity divided by `model_params$Query_Calibration$reference_evidence`
#'   -- a baseline set once, in bulk, by [calibrate_query_noise()]`(evidence_col=)`.
#'   Unlike `min_coverage`/coverage inflation above, this is symmetric: an
#'   observation with *more* evidence than the baseline tightens sigma, not
#'   just widens it for less. The rescale is only ever **applied** when doing
#'   so is provably non-decreasing for the density at the query's own
#'   (pre-rescale) standardized distance from the species mean -- see
#'   `@section Evidence-based sigma rescaling` below for the exact criterion
#'   and why it replaced an earlier unconditional version. Produces
#'   `score_likelihood_evidence`, a parallel point-estimate column (no Monte
#'   Carlo variant, matching `score_likelihood_cov`'s own precedent) --
#'   identical to `score_likelihood` when `evidence_col` is absent, not
#'   present in a given candidate row, the model was never calibrated with a
#'   `reference_evidence` baseline, or the gate criterion below isn't met;
#'   never guessed. Works identically for a single-observation `match_df` as
#'   for a large batch, since the baseline is read from `model_params`, not
#'   re-derived from `match_df` itself.
#' @param evidence_max_ratio Numeric (default `1`). Caps how much
#'   `evidence_ratio` may *tighten* sigma (values above this are clipped to
#'   it before the `1/sqrt()` scaling); widening for `evidence_ratio < 1` is
#'   never capped. Default `1` means evidence never tightens sigma at all,
#'   only widens -- found necessary empirically: an uncapped ratio crashed a
#'   real, correctly-identified, high-depth observation's `H1` likelihood to
#'   exactly 0 (its score wasn't precisely at the trained mean, and real
#'   variability doesn't vanish just because evidence is abundant). Raise
#'   above `1` only after validating on your own data -- the gate described in
#'   `@section Evidence-based sigma rescaling` protects the tightening
#'   direction using the same criterion as widening, but has not itself been
#'   validated against real over-tightening cases the way the widen-only
#'   default has been.
#' @param verbose Logical (default `FALSE`). When `TRUE`, prints a message
#'   each time a species falls back to global parameters (no species-specific
#'   lookup entry found).
#' @param h1_clamp Logical (default `TRUE`). When `TRUE`, the H1 (species)
#'   density's score term is evaluated at `min(score, mu_score)`: a score above
#'   the taxon's trained H1 mean is scored as if it sat at the mean, so H1
#'   never decreases as the match improves. The gap term, the low-side outlier
#'   test (`alpha`) and the unreferenced rings (H2/H3) use the raw score. The
#'   clamp acts at evaluation time on any trained model; no retraining is
#'   needed. It matters where a taxon's H1 mean sits well below a true match,
#'   typically a species trained on very few divergent reference pairs (for
#'   example one mislabelled reference), where the unclamped bivariate normal
#'   ranks a 100% match below a much weaker match to a congener. `FALSE`
#'   reproduces the unclamped density exactly.
#' @param confusion_profile `NULL` (default, auto), `TRUE` or `FALSE`. Image
#'   and sound only. `TRUE` adds, for each observation, one row per species M
#'   of the model's measured `Confusion_Lookup` whose partner label L is a
#'   candidate of the observation and which is not itself a candidate (a
#'   mimic the classifier scores as its model). `TRUE` requires a model
#'   trained on a classifier validation table with
#'   `train_likelihood_model(expected_confusion = "phylogeny_or_profile")`
#'   (its default `"auto"` choice for such a table; the model carries
#'   `Evidence_Type = "classifier"` and `Confusion_Lookup`); any other model
#'   aborts. `NULL` is `TRUE` when the model is a classifier model whose
#'   `Confusion_Lookup` has at least one usable row (a non-missing
#'   `mean_score`, direction `"a_to_b"` or `"both"`), else `FALSE`; one
#'   message says which, for classifier models only. A sequence model never
#'   carries the classifier mark, so for it `NULL` is `FALSE`, silently, and
#'   the output is that of `FALSE` exactly. `FALSE` is off. An added row's
#'   rank columns (lineage) are the mimic's own row anywhere in the call
#'   (`likelihoods`, then `match_df`); otherwise its genus is the binomial's
#'   first word, its coarser ranks are its partner's when the two share that
#'   genus, and `NA` when they do not (counted in a message; fill them with
#'   [TaxaTools::fill_higher_ranks()]), as [add_mimic_candidates()] does. See
#'   `@section Measured confusion profiles`.
#' @param name_groups `NULL` (default) or the run's name groups
#'   ([TaxaTools::taxaid_name_links()], or a data frame with `name` and
#'   `candidate`). Read only when `confusion_profile` is `TRUE` (given, or
#'   chosen by the `NULL` auto default): the lookup's
#'   `taxon_a`/`taxon_b` meet the candidates by their candidate label
#'   ([TaxaTools::taxaid_name_label()]), so a partner held under a synonym
#'   gets its profile row (with `confusion_partner` the candidate's own name)
#'   and a mimic present under a synonym is not added a second time.
#'
#' @section Measured confusion profiles:
#' With `confusion_profile = TRUE` (or the default `NULL` on a classifier
#' model with a measured lookup), M's row is valued at the density of L's
#' observed transformed score under M's measured profile on L (the mean and
#' variance of M's validation items' scores on L), in place of L's own H1
#' score density: `score_likelihood(M) = score_likelihood(L) *
#' N(s_L; mu_ML, var_ML) / N(s_L; mu_L, var_L)`, with `mu_L`/`var_L` L's
#' trained H1 score mean and variance (floored at the global variance, as H1
#' is). M is then a referenced species in evidence space: its reference is
#' its validation items. Its row is `hypothesis_type = "specific_candidate"`
#' with `evidence_source = "confusion_profile"` and `confusion_partner = L`
#' (both columns are added to every row only when the option is on); an
#' observation whose ratios then exceed 1 is renormalised to its maximum.
#' Sequence models never carry the classifier mark, so the default `NULL` is
#' `FALSE` for them and their output is unchanged. Matching is by name (case
#' ignored), or through `name_groups` when given; a message counts the lookup
#' partners that match no candidate in any observation, the sign of a partner
#' listed under another name than the candidates carry.
#'
#' @return A named list with two components:
#'   \describe{
#'     \item{`$likelihoods`}{Data frame with one row per `observation_id` x taxon
#'       hypothesis, suitable for input to `TaxaAssign::compute_posterior()`:
#'       `observation_id`, `taxon_name`, `taxon_name_rank`, `hypothesis_type`
#'       (`"specific_candidate"`, `"unreferenced_species"`, or `"unreferenced_genus"`),
#'       `raw_likelihood`, `raw_likelihood_cov`, `raw_likelihood_evidence` (the
#'       bivariate-normal density -- `mvtnorm::dmvnorm()` over `(score_logit,
#'       gap_logit)` jointly -- BEFORE ratio-normalization against the best
#'       candidate in the same observation; `score_likelihood` etc. below are
#'       each `raw_likelihood / max(raw_likelihood)` within that observation.
#'       Because `score_likelihood` is always exactly 1.0 for a candidate with
#'       no real competitor, it cannot say whether a "winning" match is
#'       actually a good absolute fit -- `raw_likelihood` can, and is
#'       comparable across observations within one trained model/marker in a
#'       way the ratio never was; not calibration-free in an absolute sense
#'       (still evaluated against `H1_Lookup`'s calibrated or uncalibrated
#'       mu/sigma), but a within-marker relative comparison such as "above or
#'       below this marker's own median" sidesteps that),
#'       `score_likelihood`, `score_likelihood_mean`, `score_likelihood_sd`,
#'       `score_likelihood_cov`, `score_likelihood_evidence`, `h2_delta_source`
#'       (`"genus_specific"` or `"global_fallback"` for
#'       `unreferenced_species`/`unreferenced_genus` rows; `NA` for
#'       `specific_candidate` rows), plus the `*_confusion_risk` columns
#'       described under \strong{Confusion risk} below, plus the unit-level
#'       `best_identity` (numeric, percent), `best_identity_rank` (character)
#'       and `poor_absolute_fit` (logical) flag columns described under
#'       \strong{Absolute fit}. The thresholds used are in
#'       `attr($likelihoods, "rank_thresholds_used")` (named numeric).}
#'     \item{`$unresolved`}{Rows from `match_df` for any `observation_id` that
#'       produced no usable likelihoods (empty data frame if none).  Pass to
#'       a second call of `evaluate_likelihoods()` with a coarser
#'       `rank_system` to recover these queries.}
#'   }
#'
#' @details
#' \strong{Three hypotheses:}
#' For each query, three types of hypothesis are evaluated:
#' \itemize{
#'   \item \strong{H1 (specific_candidate):} The query comes from a known species
#'     in the reference database. The model predicts what a true match to this
#'     species looks like based on reference-vs-reference scores.
#'   \item \strong{H2 (unreferenced_species):} The query comes from a species not
#'     in the reference database, but whose genus is represented. The model
#'     shifts the H1 score distribution downward (by \code{H2$delta} logit
#'     units, or by a genus-specific shrunk delta from
#'     \code{model_params$H2_Lookup} when the anchor candidate's genus has
#'     real congener data -- see \code{h2_delta_source} below) to predict
#'     what a sister-species match looks like. There is one such row per
#'     distinct genus among the unit's candidates, named by the genus.
#'   \item \strong{H3 (unreferenced_genus):} The query comes from a genus not in
#'     the reference database at all. The score distribution is shifted further
#'     downward (by \code{H3$delta}). There is one such row per distinct family
#'     among the unit's candidates, named by the family.
#' }
#'
#' \strong{Ring anchors:} Every unreferenced row is valued and named at the
#' same anchor candidate. The anchor of a set of candidates is the one with the
#' highest transformed score; ties (within 1e-9) are broken by a real
#' reference hit over a restored row, then by the highest H1 density, then by
#' the highest raw identity; only a final exact tie keeps the first candidate
#' in the table, and that is the only order-dependent step. Each genus ring
#' (H2) is anchored on the best candidate of that genus and uses that genus's
#' own H2 delta, variance and identical-barcode weight; each family ring (H3)
#' is anchored on the best candidate of that family, so a unit whose
#' candidates span several families gets one family ring per family, each at
#' its own family's anchor. The coarser rings (order and above) stay one per
#' unit, anchored on the best candidate of the whole unit. Only candidates with
#' a usable genus (not missing, blank or a placeholder such as
#' "unclassified") are eligible; a unit with none keeps a single ring per tier
#' anchored over all its candidates and named by the nearest real rank.
#'
#' \strong{Features:}
#' \itemize{
#'   \item \strong{score_logit:} The raw match score (e.g., percent identity),
#'     normalised to 0-1 and logit-transformed. The logit maps the bounded
#'     score onto the real line, allowing Gaussian modelling.
#'   \item \strong{gap_logit:} The difference between the best within-taxon
#'     logit score and the best cross-taxon logit score. A large gap means the
#'     top candidate is much better than any alternative -- strong evidence for
#'     that identification. When only one candidate taxon exists, the gap is
#'     not computed (1D model used instead).
#' }
#'
#' \strong{Per-species sigma floor:}
#' When a species is found in \code{H1_Lookup}, its per-species
#' \code{sigma_score} (score variance) is used in place of the global
#' \code{H1_Sigma[1,1]}.  The per-species estimate can be artificially small
#' for well-sampled species whose reference sequences are nearly identical
#' (many accessions from the same voucher or population); such a tight
#' distribution would reject realistic query scores of any kind (sequence,
#' image, or acoustic) that fall slightly below the near-perfect reference
#' mean, giving the species a near-zero H1 likelihood so that
#' \code{ratio_threshold} silently drops it.  To prevent this,
#' \code{evaluate_likelihoods()} floors the per-species sigma at the global
#' \code{H1_Sigma[1,1]}: species-specific sigma is used only when it is
#' \emph{larger} than global.  This has negligible impact on discrimination
#' between closely related species because the global sigma (SD
#' \eqn{\approx \sqrt{H1\_Sigma[1,1]}}) still spans the logit range
#' corresponding to a few percent identity difference.
#'
#' \strong{Coverage-adjusted likelihood (`score_likelihood_cov`):}
#' When the match object contains a `coverage` column (e.g., BLAST `qcovs / 100`
#' or bounding-box area), a parallel point estimate `score_likelihood_cov` is
#' computed alongside `score_likelihood`.  For each specific candidate, the H1
#' `sigma_score` is widened by \eqn{1 / \sqrt{\text{coverage}}} before
#' evaluating the likelihood -- grounded in binomial sampling theory where
#' \eqn{SE(\text{logit}(\hat{p})) \propto 1 / \sqrt{N_{\text{aligned}}}} and
#' \eqn{N_{\text{aligned}} = \text{coverage} \times N_{\text{total}}}.  H2 and
#' H3 sigmas are global fixed parameters and are not inflated.  When coverage is
#' absent or equals 1 for all candidates, `score_likelihood_cov` is identical to
#' `score_likelihood`.  Pass to `TaxaAssign::compute_posterior()` instead of
#' `score_likelihood` to apply the coverage adjustment; compare the two columns
#' to identify queries where coverage meaningfully shifts the likelihood ratios.
#'
#' \strong{Evidence-based sigma rescaling (`score_likelihood_evidence`) and its
#' crossover gate:} Rescaling every candidate's H1 `sigma_score` whenever
#' `evidence_ratio < 1` (widening for low-evidence candidates, like the
#' coverage adjustment above) is net negative, even capped at
#' `evidence_max_ratio = 1`. A Gaussian must integrate to 1, so widening its
#' variance lowers its peak while raising its tails. For a variance rescaled
#' by a factor \eqn{c} (\eqn{c > 1} widens, \eqn{c < 1} tightens), the
#' log-density at a point \eqn{z} standard deviations from the species mean
#' changes by exactly:
#' \deqn{\Delta = -\tfrac{1}{2}\log(c) + \tfrac{1}{2}z^2\left(1 - \tfrac{1}{c}\right)}
#' which is non-negative only when \eqn{z} is large enough (for widening) or
#' small enough (for tightening) that the tail/peak tradeoff pays for itself.
#' Most low-evidence observations are still decent, close-to-mean matches
#' (small \eqn{z}), so unconditional widening pays the peak-lowering cost far
#' more often than it collects the tail-raising benefit.
#' `evaluate_likelihoods()` therefore computes \eqn{\Delta} directly (using
#' \eqn{z} standardized against whatever sigma is already in effect after the
#' per-species floor and coverage inflation) and applies the evidence rescale
#' only when \eqn{\Delta > 0}, i.e. only where it cannot lower the candidate's
#' H1 density relative to leaving sigma untouched. This is an exact,
#' closed-form condition, not a heuristic threshold, and it degrades to a
#' no-op as `evidence_ratio` approaches 1. One caveat for multi-candidate
#' queries: the gate uses the score-only marginal \eqn{z}, not the exact
#' bivariate `(score_logit, gap_logit)` crossover (only `sigma_score` is
#' rescaled; the gap variance and score/gap covariance are untouched, so the
#' true joint crossover also depends on the correlation term), consistent with
#' the score-only outlier test described above. Candidates sitting right at
#' the gate's decision boundary can therefore see a small decrease in H1
#' density. For singleton (1D) queries the gate is exact.
#'
#' \strong{Genus-specific H2/H3 delta (`h2_delta_source`):}
#' `H2$delta`/`H3$delta` are single values pooled across every genus seen
#' during training. When `train_likelihood_model()` found at least one real
#' congener pair for a ring's anchor candidate's genus,
#' `evaluate_likelihoods()` instead uses a genus-specific delta
#' (`model_params$H2_Lookup`, shrunk toward the pooled value by how many
#' congener pairs were available) and marks the row
#' `h2_delta_source = "genus_specific"`. Rows marked `"global_fallback"`
#' (including every row when the genus has only one referenced species, or
#' when the model was trained without genus information) used the pooled
#' constant, the cruder approximation -- treat
#' `unreferenced_species`/`unreferenced_genus` likelihoods on those rows with
#' more caution. This correction only adjusts the shift's \emph{magnitude}
#' for the correct genus; it does not address the case where the true taxon's
#' nearest relative in evidence space (visual or acoustic
#' mimicry/convergence) is not its nearest phylogenetic relative -- see
#' `inst/TaxaLikely_supplemental_methods.md`.
#'
#' \strong{H2/H3 mean anchor and genus-specific variance:} H2's mean is
#' `(that ring's anchor candidate's own resolved species mean) - delta`, not
#' `H1_Global_Mu - delta`: a referenced species whose own trained mean sits
#' above or below the population average is real information about how
#' conserved or variable that lineage is, and an unreferenced sister species
#' should inherit it. When a genus-specific `H2_Lookup` entry exists, its own
#' shrunk congener variance (`var_shrunk`) is used for H2's sigma in place of
#' the pooled global value, since genera whose species are hard to tell apart
#' (small delta) also tend to show more consistent divergence (lower
#' variance); otherwise both fall back to the pooled global values. See
#' `train_likelihood_model()`'s `score_transform` documentation for why this
#' requires `"sqrt_mismatch"` rather than the plain logit scale to be
#' correctly signed.
#'
#' \strong{Monte Carlo uncertainty (`score_likelihood_mean`/`score_likelihood_sd`):}
#' Represents uncertainty in the likelihood estimate itself, driven by how
#' much reference data calibrated the trained mean being evaluated
#' (`H1_Lookup$n_obs_species` for a specific candidate; `H2_Lookup$n_pairs`
#' for a genus-specific H2/H3 delta, or `Stats$n_h2_pooled` when no
#' genus-specific delta exists), not by resampling the query's own observed
#' score. Each of the `n_sims` draws perturbs the candidate's trained mean by
#' its own estimation uncertainty (`Var(mean) ~= sigma^2/n`) and evaluates the
#' query's real, fixed observed point against that draw. Practical
#' consequence: a poorly-referenced species gets a wider `score_likelihood_sd`
#' than a well-referenced one for the identical observed score, and
#' `unreferenced_species`/`unreferenced_genus` rows -- which borrow a shifted
#' mean rather than being directly observed -- are systematically wider than
#' `specific_candidate` rows. The draws reuse whichever per-candidate sigma
#' the evidence-adjusted point estimate already resolved (species floor +
#' evidence gate, when applicable), so a low-depth candidate's evidence-widened
#' sigma also widens its mean uncertainty. Falls back to a score-resampling
#' approach when `model_params$H1_Lookup` is empty or absent (no
#' species-level training data).
#'
#' @section Confusion risk:
#' `species_confusion_risk`/`genus_confusion_risk`/`family_confusion_risk` are
#' a score-only, model-free diagnostic, not a second application of this
#' function's trained bivariate-normal likelihood. Each answers, at its own
#' rank: given this row's raw match score and its own genus (for
#' `species_confusion_risk`) or family (for `genus_confusion_risk`), how
#' often would a REAL congener/confamilial pair score this high or higher in
#' the training reference database? They are read off
#' `model_params$Confusion_Risk_Curves` (genus-/family-equal-weighted,
#' Empirical-Bayes-shrunk curves computed once by `train_likelihood_model()`;
#' see its `Confusion_Risk_Curves` documentation for how the curves are
#' built).
#'
#' **Higher means MORE confusable, i.e. WEAKER evidence for the rank in
#' question**, matching the high=concern convention of risk-style metrics
#' (e.g. `TaxaFlag::flag_contaminant()`'s `contaminant_score`), not the
#' higher-is-better convention of `score_likelihood`/`posterior_mean`/
#' `confidence_score`. These are one-sided tail probabilities (p-value-like
#' for the null "this is just a confusable relative"):
#' `species_confusion_risk = 0.97` means a real congener would score this high
#' 97% of the time too (weak evidence the species call is correct), while
#' `0.02` means a real congener almost never scores this high (strong
#' evidence). `family_confusion_risk` has no grouping variable (a single,
#' ungrouped cross-family rate) since no rank exists above family to
#' equal-weight by. `own_rank_confusion_risk` points at whichever of the
#' three matches this row's `hypothesis_type` (`species_confusion_risk` for
#' `specific_candidate`, `genus_confusion_risk` for `unreferenced_species`,
#' `family_confusion_risk` for `unreferenced_genus`), but all three are
#' populated for every row (where computable), so a reviewer can also see
#' e.g. "resolved to species, but genus_confusion_risk is also high."
#'
#' Purely informational: never zeroes a likelihood or changes which
#' hypothesis wins. `NA` when `model_params$Confusion_Risk_Curves` lacks the
#' relevant tier (e.g. `rank_system` too short) or this row's own
#' genus/family is unresolved (e.g. `unreferenced_genus` rows have no genus,
#' so `species_confusion_risk` is always `NA` there). See
#' `TaxaAssign::posterior_consensus()`'s `winner_*_confusion_risk` and
#' `winner_own_rank_confusion_risk` pass-through for how a downstream
#' consumer reads these off the winning row.
#'
#' @section Absolute fit:
#' `best_identity`, `best_identity_rank` and `poor_absolute_fit` are a flag
#' only: they never change a likelihood or which hypothesis wins.
#' `score_likelihood` is normalised to the unit's maximum, so the best
#' hypothesis always scores 1 however poor the match itself is (an 86%
#' identity alignment can be called at 0.998 when it is the best of a bad
#' set). These columns report the match on its own, absolute scale.
#'
#' `best_identity` is the unit's best raw match identity among its
#' `specific_candidate` rows: the maximum of the per-taxon median scores
#' computed for the likelihoods, on the percent scale (0-100, whether the
#' input scores were 0-100 or 0-1). `best_identity_rank` is the finest rank
#' (species, then genus, then family) whose marker-specific identity
#' threshold `best_identity` reaches (`>=`), `NA` when it reaches none.
#' `poor_absolute_fit` is `TRUE` when `best_identity` reaches no rank
#' threshold and `FALSE` when it reaches at least one. The thresholds are the
#' per-rank Youden's J values of [compute_rank_thresholds()], derived from
#' `model_params$Confusion_Risk_Curves`, and are recorded in
#' `attr(result$likelihoods, "rank_thresholds_used")`.
#'
#' All three are unit-level, repeated on every row of the unit's table. All
#' three are `NA` for a unit with no `specific_candidate` row. If the model's
#' stored curves cannot give thresholds (a model object from before they were
#' stored), `best_identity_rank` and `poor_absolute_fit` are `NA` for every
#' unit and one message says so.
#'
#' @section Pair-coverage check:
#' On every call, `.check_pair_coverage_floor()` compares `match_df`'s own
#' alignment-coverage floor against `model_params$Stats$min_pair_coverage`
#' (the floor `train_likelihood_model(min_pair_coverage=)` was trained
#' under). It reads `attr(match_df, "report_params")$min_query_coverage`
#' when present (set by `TaxaMatch::blast_sequences()`), else falls back to
#' the observed minimum of `match_df$query_coverage`; a value greater than 1
#' is treated as a 0-100 percentage and normalised to 0-1. It warns only
#' when the match object's floor sits more than 0.01 below the model's own
#' `min_pair_coverage`, i.e. when inference is asked to evaluate the gap
#' feature on lower-coverage hits than the model was trained on. The check is
#' one-directional: a match object with a STRICTER coverage floor than
#' training never warns. It is silently skipped when `model_params` was
#' trained with no coverage floor, or when neither `report_params` nor a
#' `query_coverage` column is available on `match_df`.
#'
#' @references
#' Somervuo, P., Koskela, S., Pennanen, J., Nilsson, R.H. and Ovaskainen, O.
#' (2016). Unbiased probabilistic taxonomic classification for DNA barcoding.
#' \emph{Bioinformatics}, 32(19), 2920--2927.
#' \doi{10.1093/bioinformatics/btw346}
#'
#' Efron, B. and Morris, C. (1973). Stein's estimation rule and its
#' competitors -- an empirical Bayes approach. \emph{Journal of the American
#' Statistical Association}, 68(341), 117--130.
#' \doi{10.1080/01621459.1973.10481350}
#'
#' @seealso [train_likelihood_model()], [filter_top_hypotheses()]
#'
#' @note For a fully runnable, non-`\dontrun{}` demonstration (including how
#'   `match_df`/`model` are derived), see `inst/example_function_inputs.R`
#'   Section 6 in the package source.
#'
#' @examples
#' \dontrun{
#' result <- evaluate_likelihoods(
#'   match_df, model,
#'   rank_system = c("family", "genus", "species"),
#'   n_sims = 1000
#' )
#' head(result$likelihoods)
#' nrow(result$unresolved)
#' }
#'
#' @importFrom cli cli_progress_bar cli_progress_update cli_progress_done
#' @importFrom dplyr any_of arrange bind_rows desc filter group_by group_split mutate
#' @importFrom dplyr n_distinct n_groups select summarise ungroup across first
#' @importFrom mvtnorm dmvnorm
#' @importFrom stats dnorm mahalanobis pchisq rnorm sd
#' @export
evaluate_likelihoods <- function(match_df,
                                 model_params,
                                 rank_system = NULL,
                                 ratio_threshold = 0,
                                 min_match_threshold = 0.50,
                                 alpha = 0.001,
                                 n_sims = 0L,
                                 score_bounds = NULL,
                                 logit_epsilon = 1e-4,
                                 max_gap_ceiling = NULL,
                                 min_coverage = NULL,
                                 evidence_col = NULL,
                                 evidence_max_ratio = 1,
                                 verbose = FALSE,
                                 h1_clamp = TRUE,
                                 confusion_profile = NULL,
                                 name_groups = NULL) {
  if (!is.data.frame(match_df)) {
    stop("match_df must be a data frame")
  }
  if (!is.logical(h1_clamp) || length(h1_clamp) != 1L || is.na(h1_clamp)) {
    stop("h1_clamp must be a single TRUE or FALSE", call. = FALSE)
  }
  if (!inherits(model_params, "taxa_model_params")) {
    stop("model_params must be a 'taxa_model_params' object from train_likelihood_model()")
  }
  if (!is.null(confusion_profile) &&
    (!is.logical(confusion_profile) || length(confusion_profile) != 1L || is.na(confusion_profile))) {
    stop("confusion_profile must be NULL (auto) or a single TRUE or FALSE", call. = FALSE)
  }
  if (is.null(confusion_profile)) {
    confusion_profile <- .resolve_confusion_profile_auto(model_params)
  }
  if (confusion_profile) {
    if (!identical(model_params$Evidence_Type, "classifier")) {
      stop(paste0(
        "confusion_profile = TRUE needs a model trained on a classifier validation table ",
        "(model_params$Evidence_Type = \"classifier\"); this model is not one. Measured confusion ",
        "profiles are for image and sound classifiers; a sequence model has none."
      ), call. = FALSE)
    }
    if (!is.data.frame(model_params$Confusion_Lookup)) {
      stop(paste0(
        "confusion_profile = TRUE needs model_params$Confusion_Lookup: train with ",
        "train_likelihood_model(expected_confusion = \"phylogeny_or_profile\")."
      ), call. = FALSE)
    }
  }
  if (!is.null(name_groups)) TaxaTools::taxaid_name_label(character(0), name_groups) # validates the groups

  # These two schema checks are repeated (rather than left solely to
  # .evaluate_one_query()) because the per-query loop below wraps each
  # query's call in tryCatch() to isolate one bad OBSERVATION from the rest
  # of the batch -- but model_params is fixed for the whole batch, so a
  # missing Score_Transform/n_obs_species would otherwise be caught there
  # and reported as N identical per-query warnings while the call "succeeds"
  # with zero real results, exactly the silent-drop-at-the-batch-level this
  # is meant to prevent. Checked here so the whole call stops once, before
  # a single query is attempted.
  if (is.null(model_params$Score_Transform)) {
    stop(paste0(
      "model_params has no Score_Transform field. train_likelihood_model() ",
      "always records which transform (\"logit\" or \"sqrt_mismatch\") H1/H2/H3 ",
      "were fit under, so this model_params object cannot be evaluated. ",
      "Retrain with train_likelihood_model(), e.g. ",
      "train_likelihood_model(score_transform = \"sqrt_mismatch\")."
    ), call. = FALSE)
  }
  if (!is.null(model_params$H1_Lookup) && nrow(model_params$H1_Lookup) > 0L &&
    !("n_obs_species" %in% names(model_params$H1_Lookup))) {
    stop(paste0(
      "model_params$H1_Lookup has no n_obs_species column. ",
      "train_likelihood_model() always records this, so this model_params ",
      "object cannot be evaluated. Retrain with train_likelihood_model()."
    ), call. = FALSE)
  }

  # Train/inference coverage check: the model's pair-coverage
  # floor (train_likelihood_model(min_pair_coverage=)) must not be looser than
  # what the match object admits, or the gap feature is evaluated on hits the
  # model never saw the like of. The floor the match object was built under
  # is read from blast_sequences()'s report_params when present, else
  # estimated as the observed minimum query_coverage.
  .check_pair_coverage_floor(match_df, model_params)

  # evidence_col/min_coverage's sigma-modulation
  # mechanisms (the crossover gate and the coverage inflation) apply
  # identically regardless of score_transform. Derived via the delta method
  # and checked numerically:
  # for ANY reasonable transform of a binomial proportion, SE(transform(p_hat))
  # scales as 1/sqrt(N) with a p-dependent (not N-dependent) proportionality
  # constant -- the ratio of logit's and sqrt_mismatch's own SE
  # formulas is exactly constant across N. The crossover gate's own math
  # (evaluate.R, "Evidence-based sigma rescaling") is already fully
  # scale-agnostic (pure Gaussian peak-vs-tail tradeoff on a standardized z),
  # so neither mechanism is transform-specific. The coverage
  # inflation (`min_coverage`) is an ungated, unconditional widen (unlike the
  # crossover-gate treatment `evidence_col` gets) --
  # that is a separate, already-documented limitation
  # equally present on both scales.

  # Auto-detect rank_system from match_df columns
  # This 14-rank ladder is deliberately NOT TaxaTools::standard_ranks (7
  # ranks -- too coarse, missing e.g. subphylum/superclass/suborder) or
  # TaxaTools::extended_ranks (21 ranks -- has domain/subkingdom/superorder/
  # superfamily/subfamily/tribe/subgenus/subspecies/variety/form instead of
  # this function's infraclass/cohort/suborder/infraorder). Not consolidated
  # onto one shared TaxaTools constant, since the three lists
  # have genuinely different rank sets (not just duplicated identical
  # values, unlike fetch.R's `.crabs_std_hierarchy`, which aliases
  # `TaxaTools::standard_ranks` directly). Reconciling all three into one
  # canonical extended-rank list
  # would mean widening a shared, exported TaxaTools constant and checking
  # every downstream consumer's auto-detection behavior for a change.
  if (is.null(rank_system)) {
    canonical <- c(
      "kingdom", "phylum", "subphylum", "superclass", "class",
      "subclass", "infraclass", "cohort", "order", "suborder",
      "infraorder", "family", "genus", "species"
    )
    rank_system <- canonical[canonical %in% tolower(names(match_df))]
    if (length(rank_system) < 2L) {
      stop(
        "Could not auto-detect rank_system from match_df columns. ",
        "Found: ", paste(names(match_df), collapse = ", "),
        ". Supply rank_system explicitly.",
        call. = FALSE
      )
    }
  }

  if (!is.character(rank_system) || length(rank_system) == 0L) {
    stop("rank_system must be a non-empty character vector (coarse to fine)")
  }

  # A model can offer an unreferenced hypothesis at a rank only where it holds
  # a ring, and the ring rows below are built by iterating model_params$Rings,
  # skipping any ring whose rank this call does not carry. So a rank this call
  # adds BEYOND the trained set gets no ring and nothing says so: a silently
  # short ladder on a deeper evaluation. Here is the only place both rank
  # systems are in hand. It matters most on the auto-detection branch above,
  # where rank_system comes from match_df's own columns and the caller never
  # chose it, so the mismatch can arise without anyone naming a rank.
  trained_rs <- model_params$Rank_System
  if (is.null(trained_rs)) {
    message(
      "model_params records no Rank_System, so the rank system this model was ",
      "fitted on cannot be checked against this call's rank_system (",
      paste(rank_system, collapse = "/"), ")."
    )
  }

  # Which of THIS call's ranks could carry a ring at all: train.R fits one per
  # rank at position 1..n-3 of the rank system it was given (its ring_codes are
  # letters[4:n], mapped back to rank_system[n - k + 1]), so every rank but the
  # last three. Read positionally, exactly as train.R writes it, rather than by
  # naming family -- a check that spells the rule differently from the code can
  # disagree with it.
  n_rs <- length(rank_system)
  ring_eligible <- if (n_rs >= 4L) tolower(rank_system[seq_len(n_rs - 3L)]) else character(0)

  # Rings is the authoritative answer to "where can this model express an
  # unreferenced hypothesis", and it is not the rank system: train.R skips a
  # ring whose rank has fewer than 3 groups supplying matches, so a rank can be
  # trained and still have none. Asking Rings catches both the rank that was
  # never trained and the rank that was trained and skipped; Rank_System alone
  # sees only the first, and the second is the likelier one.
  fitted_ring_ranks <- tolower(vapply(
    model_params$Rings %||% list(),
    function(R) as.character(R$rank)[[1L]],
    character(1L)
  ))
  no_ring <- setdiff(ring_eligible, fitted_ring_ranks)
  if (length(no_ring) > 0L) {
    warning(sprintf(paste0(
      "this model holds no ring at %s, so it can express no unreferenced ",
      "hypothesis there and the ladder stops at %s. A ring is fitted only ",
      "where at least 3 groups supply matches, so a rank can be trained and ",
      "still have none -- the data decide, and retraining on a deeper ",
      "rank_system does not guarantee one.%s"
    ),
    paste(no_ring, collapse = "/"),
    if (length(setdiff(ring_eligible, no_ring)) > 0L) {
      paste(setdiff(ring_eligible, no_ring), collapse = "/")
    } else {
      "the three finest ranks"
    },
    if (is.null(trained_rs)) {
      ""
    } else {
      sprintf(" Trained on: %s.", paste(trained_rs, collapse = "/"))
    }),
    call. = FALSE)
  }

  # A rank the model never saw that could not have carried a ring anyway: the
  # H1/H2/H3 lookups are keyed on the finest ranks, so this is a different
  # defect from a missing ring and gets its own report. Ring-eligible ranks are
  # excluded because the check above already names them, more precisely.
  if (!is.null(trained_rs)) {
    untrained <- setdiff(
      setdiff(tolower(rank_system), tolower(trained_rs)),
      ring_eligible
    )
    if (length(untrained) > 0L) {
      warning(sprintf(paste0(
        "rank_system includes %s, which this model was not trained on ",
        "(trained: %s). No ring can be fitted at a rank among the three ",
        "finest, so retraining is the only way to model it."
      ),
      paste(untrained, collapse = "/"), paste(trained_rs, collapse = "/")),
      call. = FALSE)
    }
  }

  names(match_df) <- tolower(names(match_df))
  if (!is.null(evidence_col)) evidence_col <- tolower(evidence_col)

  if (!"observation_id" %in% names(match_df)) {
    stop("match_df must have an 'observation_id' column")
  }
  if (anyNA(match_df$observation_id)) {
    stop("match_df$observation_id contains NA values; all rows must have a valid observation_id")
  }

  n_queries <- dplyr::n_distinct(match_df$observation_id)
  message(sprintf("Evaluating likelihoods for %d unique queries...", n_queries))

  query_groups <- dplyr::group_split(dplyr::group_by(match_df, observation_id))

  start_time <- proc.time()[["elapsed"]]
  results <- vector("list", length(query_groups))
  n_failed <- 0L
  # observation_ids whose ENTIRE candidate set was
  # dropped by min_coverage (or any other upstream filter inside
  # .evaluate_one_query()) before a single hypothesis could be evaluated need
  # special handling here: .evaluate_one_query() already degrades gracefully
  # -- it returns a correctly-shaped, zero-row data frame rather than
  # erroring (see its own
  # "if (nrow(cand) == 0L) return(...)" branch) -- but
  # `result$observation_id <- sid` cannot be run unconditionally against
  # a zero-row target ("replacement has 1 row, data has 0"), since `sid` has
  # length 1 and there are 0 rows to receive it. At the calibrated
  # min_coverage threshold used in a real production comparison
  # (coverage_filter_ab_comparison.R in the TaxaID_dev repository), this hit 195/800 (24.4%)
  # of real test queries. Routed to $unresolved instead, below -- the SAME
  # graceful-degrade convention this function already uses for the
  # coarser-than-rank_system NA-taxon-name case just below (not a new
  # mechanism) -- rather than option (a) (silently falling back to
  # unfiltered candidates), because min_coverage is a caller-chosen quality
  # gate: silently ignoring it for exactly the observations where it would
  # have mattered most (every candidate too low-quality) is the wrong
  # default. A caller who wants graceful fallback instead of $unresolved can
  # already get it by re-running evaluate_likelihoods() on $unresolved with
  # min_coverage = NULL.
  zero_row_sids <- character(0L)

  pb <- cli::cli_progress_bar("Evaluating queries", total = length(query_groups))
  for (i in seq_along(query_groups)) {
    cli::cli_progress_update(id = pb)
    chunk <- query_groups[[i]]
    sid <- chunk$observation_id[1L]
    result <- tryCatch(
      .evaluate_one_query(
        candidate_df = chunk,
        model_params = model_params,
        rank_system = rank_system,
        ratio_threshold = ratio_threshold,
        min_match_threshold = min_match_threshold,
        alpha = alpha,
        n_sims = n_sims,
        score_bounds = score_bounds,
        logit_epsilon = logit_epsilon,
        max_gap_ceiling = max_gap_ceiling,
        min_coverage = min_coverage,
        evidence_col = evidence_col,
        evidence_max_ratio = evidence_max_ratio,
        verbose = verbose,
        h1_clamp = h1_clamp
      ),
      error = function(e) {
        warning(sprintf("Query '%s' failed: %s", sid, conditionMessage(e)))
        NULL
      }
    )
    if (is.null(result)) {
      n_failed <- n_failed + 1L
      # Deliberately only the FIRST failure, and never one per query: this loop
      # runs once per observation_id (tens of thousands on a real run), so a
      # message each time would bury the console. The first tells the operator
      # mid-run that something is failing; the total is reported after the loop.
      if (n_failed == 1L) {
        message(sprintf(
          "evaluate_likelihoods: observation_id '%s' produced no usable likelihoods; further failures are counted, not printed.",
          sid
        ))
      }
    } else if (nrow(result) == 0L) {
      zero_row_sids <- c(zero_row_sids, sid)
    } else {
      result$observation_id <- sid
      results[[i]] <- result
    }
  }

  cli::cli_progress_done(id = pb)
  elapsed <- round(proc.time()[["elapsed"]] - start_time, 1L)
  message(sprintf("Evaluation complete in %.1f seconds.", elapsed))

  if (n_failed > 0L) {
    message(sprintf(
      "evaluate_likelihoods: %d of %d observation_id(s) produced no usable likelihoods.",
      n_failed, length(query_groups)
    ))
    warning(sprintf(
      "evaluate_likelihoods: %d of %d observation_id(s) produced no usable likelihoods.",
      n_failed, length(query_groups)
    ))
  }

  if (length(zero_row_sids) > 0L) {
    show_ids <- .format_id_list(zero_row_sids)
    warning(sprintf(
      paste0(
        "%d observation_id(s) had EVERY candidate row filtered out by ",
        "min_coverage = %s and produced no usable likelihoods; returned in ",
        "$unresolved: %s. Re-run evaluate_likelihoods() on $unresolved with ",
        "a lower min_coverage (or min_coverage = NULL) to resolve them."
      ),
      length(zero_row_sids), format(min_coverage), show_ids
    ))
  }

  out <- dplyr::bind_rows(results)
  # `results` is a list of NULL entries whenever EVERY observation either
  # errored or had every candidate row filtered out
  # by min_coverage -- dplyr::bind_rows() on an all-NULL list returns a
  # 0-row, 0-column tibble, which the dplyr::select() call below cannot
  # operate on ("Column `taxon_name` doesn't exist"). Give it the same shape
  # .evaluate_one_query()'s own empty-candidate-set return already uses (see
  # its "if (nrow(cand) == 0L) return(...)" branch), so the rest of this
  # function proceeds exactly as it would for a partially-empty batch.
  if (!("taxon_name" %in% names(out))) {
    out <- data.frame(
      observation_id = character(0L),
      hypothesis_type = character(0L),
      taxon_name = character(0L),
      taxon_name_rank = character(0L),
      raw_likelihood = numeric(0L),
      raw_likelihood_cov = numeric(0L),
      raw_likelihood_evidence = numeric(0L),
      score_likelihood = numeric(0L),
      score_likelihood_mean = numeric(0L),
      score_likelihood_sd = numeric(0L),
      score_likelihood_cov = numeric(0L),
      score_likelihood_evidence = numeric(0L),
      h2_delta_source = character(0L),
      species_confusion_risk = numeric(0L),
      genus_confusion_risk = numeric(0L),
      family_confusion_risk = numeric(0L),
      own_rank_confusion_risk = numeric(0L),
      ring_member_clades = character(0L),
      ring_lca_status = character(0L),
      best_identity = numeric(0L),
      stringsAsFactors = FALSE
    )
  }
  unresolved <- match_df[integer(0L), ] # zero-row copy; populated below if needed

  # Identify rows where taxon_name resolved to NA (occurs when all taxonomy
  # columns are NA, e.g. reference identified only at a rank coarser than
  # rank_system specifies).  Rows are always dropped from $likelihoods.
  # observation_ids with NO surviving rows are returned in $unresolved with a warning.
  # A tied-anchor ring always carries a name (its common rank, or the anchor's label when it falls back), so one with
  # ring_member_clades set and no name is an internal inconsistency; it is never dropped with the NA-name rows below,
  # which would remove its likelihood without a trace.
  lca_na <- is.na(out$taxon_name) & !is.na(out$ring_member_clades)
  if (any(lca_na)) {
    stop(sprintf(
      "Internal inconsistency: %d tied-anchor ring row(s) in %d observation(s) have no name (ring_member_clades e.g. '%s'); not dropping them.",
      sum(lca_na), length(unique(out$observation_id[lca_na])), out$ring_member_clades[which(lca_na)[1L]]
    ), call. = FALSE)
  }
  n_fb <- sum(out$ring_lca_status %in% "anchor_fallback")
  if (n_fb > 0L) {
    message(sprintf(
      paste0(
        "evaluate_likelihoods: %d ring row(s) in %d observation(s) keep their anchor's label (ring_lca_status ",
        "\"anchor_fallback\"): the candidates tied with the ring anchor share no rank in rank_system or in match_df's ",
        "coarser lineage columns; ring_member_clades lists them."
      ),
      n_fb, length(unique(out$observation_id[out$ring_lca_status %in% "anchor_fallback"]))
    ))
  }
  na_name <- is.na(out$taxon_name)
  all_na_sids <- character(0L)
  if (any(na_name)) {
    sids_with_na <- unique(out$observation_id[na_name])
    sids_with_good <- unique(out$observation_id[!na_name])
    all_na_sids <- setdiff(sids_with_na, sids_with_good)

    if (length(all_na_sids) > 0L) {
      show_ids <- .format_id_list(all_na_sids)
      warning(sprintf(
        paste0(
          "%d observation_id(s) produced no usable likelihoods and are returned in ",
          "$unresolved: %s. These queries likely matched references identified ",
          "only at a coarser rank than rank_system specifies. Re-run ",
          "evaluate_likelihoods() on $unresolved with a rank_system that ",
          "includes the coarser rank, and re-run audit_reference_coverage() ",
          "with target_rank set to match."
        ),
        length(all_na_sids), show_ids
      ))
    }

    out <- out[!na_name, ]
  }

  # Union both sources of unresolved observation_ids (coverage-zeroed +
  # coarser-than-rank_system) into one final $unresolved -- they are
  # mutually exclusive in practice (a coverage-zeroed observation_id never
  # contributes a row to `out` at all, so it can never also appear in
  # na_name), but unioned defensively rather than assumed disjoint.
  unresolved_sids <- union(zero_row_sids, all_na_sids)
  if (length(unresolved_sids) > 0L) {
    unresolved <- match_df[match_df$observation_id %in% unresolved_sids, ]
  }

  likelihoods <- dplyr::select(
    out, observation_id, taxon_name, taxon_name_rank,
    hypothesis_type,
    raw_likelihood, raw_likelihood_cov, raw_likelihood_evidence,
    score_likelihood,
    score_likelihood_mean, score_likelihood_sd,
    score_likelihood_cov, score_likelihood_evidence,
    h2_delta_source,
    species_confusion_risk, genus_confusion_risk, family_confusion_risk,
    own_rank_confusion_risk, ring_member_clades, ring_lca_status, best_identity
  )

  # ---- ABSOLUTE-FIT COLUMNS ---------------------------------------------------
  # best_identity (unit-level, set per unit above) is compared with the
  # per-rank Youden's J thresholds from the stored curves; see @section
  # "Absolute fit". Flag only: no likelihood is touched.
  rank_thr <- .rank_thresholds_from_curves(model_params$Confusion_Risk_Curves)
  rank_thr <- rank_thr[!is.na(rank_thr)]
  if (length(rank_thr) == 0L) {
    message(
      "evaluate_likelihoods: model_params$Confusion_Risk_Curves has no usable ",
      "true/false-positive curves (model trained before they were stored, or ",
      "too few ranks); best_identity_rank and poor_absolute_fit are NA."
    )
  }
  likelihoods <- cbind(
    likelihoods[, setdiff(names(likelihoods), "best_identity"), drop = FALSE],
    .absolute_fit_columns(likelihoods$best_identity, rank_thr)
  )
  attr(likelihoods, "rank_thresholds_used") <- rank_thr

  if (confusion_profile) {
    likelihoods <- .add_confusion_profile_rows(likelihoods, match_df, model_params,
      score_bounds = score_bounds, logit_epsilon = logit_epsilon, name_groups = name_groups
    )
  }

  # Propagate is_restored from match_df when present.
  # For each (observation_id, taxon_name), is_restored = TRUE only when ALL
  # corresponding match_df rows are restored (i.e. added by
  # restore_suppressed_candidates()).  H2/H3 rows (unreferenced_*) are not in
  # match_df and receive is_restored = FALSE.
  if ("is_restored" %in% names(match_df)) {
    restored_per_taxon <- match_df |>
      dplyr::filter(!is.na(taxon_name)) |>
      dplyr::group_by(observation_id, taxon_name) |>
      dplyr::summarise(is_restored = all(is_restored == TRUE), .groups = "drop")
    likelihoods <- dplyr::left_join(likelihoods, restored_per_taxon,
      by = c("observation_id", "taxon_name")
    )
    likelihoods$is_restored[is.na(likelihoods$is_restored)] <- FALSE
  }

  list(likelihoods = likelihoods, unresolved = unresolved)
}

#' Keep only the finest-rank specific candidates per query
#'
#' After `evaluate_likelihoods()`, each query may have specific candidates at
#' multiple ranks (e.g., both species- and genus-level hits).  This function
#' retains only the finest-rank specific candidates -- coarser candidates are
#' redundant when a finer-rank hit exists -- while keeping all
#' `"unreferenced_species"` and `"unreferenced_genus"` rows.
#'
#' \strong{is_restored preservation:}
#' When the `$likelihoods` data frame contains an `is_restored` column
#' (propagated by [evaluate_likelihoods()] from [restore_suppressed_candidates()]),
#' a coarser-rank row (e.g., genus) is \emph{preserved} instead of dropped when
#' every finer-rank row for the same genus in the same observation has
#' `is_restored = TRUE`.  This situation arises in post-LCA / post-consensus
#' workflows: the genus row is a real LCA-collapsed identification, and the
#' species rows were added purely by restoration (not original BLAST hits).
#' Preserving the genus row allows [TaxaAssign::join_priors()] to expand it into
#' named species hypotheses -- including locally-expected species absent from the
#' reference library.  The all-restored species rows are simultaneously dropped
#' to prevent double-counting after expansion.
#'
#' @param likelihood_df Data frame -- the `$likelihoods` component of the list
#'   returned by [evaluate_likelihoods()].
#' @param rank_system Character vector of rank names **coarse to fine**.
#'   Used to assign numeric rank scores for comparison. Default `NULL`
#'   auto-detects from the `taxon_name_rank` values in `likelihood_df`.
#'
#' @return Filtered version of `likelihood_df`.
#'
#' @seealso [evaluate_likelihoods()]
#'
#' @note For a fully runnable, non-`\dontrun{}` demonstration, see
#'   `inst/example_function_inputs.R` Section 6 in the package source.
#'
#' @examples
#' \dontrun{
#' result <- evaluate_likelihoods(match_df, model)
#' filtered <- filter_top_hypotheses(result$likelihoods)
#' }
#'
#' @importFrom dplyr filter group_by mutate select ungroup
#' @export
filter_top_hypotheses <- function(likelihood_df, rank_system = NULL) {
  if (!is.data.frame(likelihood_df)) {
    stop("likelihood_df must be a data frame")
  }
  needed <- c("observation_id", "taxon_name_rank", "hypothesis_type")
  missing_cols <- setdiff(needed, names(likelihood_df))
  if (length(missing_cols) > 0L) {
    stop(sprintf(
      "likelihood_df is missing required columns: %s",
      paste(missing_cols, collapse = ", ")
    ))
  }

  # Auto-detect rank_system from taxon_name_rank values
  if (is.null(rank_system)) {
    canonical <- TaxaTools::standard_ranks
    observed <- unique(tolower(likelihood_df$taxon_name_rank))
    observed <- observed[!is.na(observed)]
    rank_system <- canonical[canonical %in% observed]
    if (length(rank_system) == 0L) {
      rank_system <- c("family", "genus", "species")
    }
    message(
      "filter_top_hypotheses: auto-detected rank_system: ",
      paste(rank_system, collapse = ", ")
    )
  }

  # Numeric rank score: finest rank = highest number
  rank_scores <- stats::setNames(
    seq_along(rank_system),
    tolower(rank_system)
  )

  non_specific <- dplyr::filter(
    likelihood_df,
    hypothesis_type != "specific_candidate"
  )
  specific <- dplyr::filter(
    likelihood_df,
    hypothesis_type == "specific_candidate"
  )

  if (nrow(specific) == 0L) {
    warning("filter_top_hypotheses: no specific_candidate rows found. Returning only unreferenced hypotheses.")
    return(non_specific)
  }

  # Warn about unknown rank values (will get NA rank_score and be dropped)
  unknown_ranks <- setdiff(tolower(unique(specific$taxon_name_rank)), names(rank_scores))
  if (length(unknown_ranks) > 0L) {
    warning(sprintf(
      paste0(
        "filter_top_hypotheses: taxon_name_rank value(s) not in rank_system: %s. These ",
        "rows will be dropped. Ensure rank_system includes all ranks present in your data."
      ),
      paste(unknown_ranks, collapse = ", ")
    ))
  }

  # Score all specific rows and identify the finest rank per observation
  specific_scored <- specific |>
    dplyr::mutate(rank_score = rank_scores[tolower(taxon_name_rank)]) |>
    dplyr::filter(!is.na(rank_score)) |>
    dplyr::group_by(observation_id) |>
    dplyr::mutate(best_rank_score = max(rank_score, na.rm = TRUE)) |>
    dplyr::ungroup()

  finest_rows <- dplyr::filter(specific_scored, rank_score == best_rank_score)
  coarser_rows <- dplyr::filter(specific_scored, rank_score < best_rank_score)

  # When is_restored is present: preserve coarser (e.g. genus) rows whose
  # entire set of finest-rank (e.g. species) rows in the same observation are
  # ALL restored by restore_suppressed_candidates().  Those restored species
  # rows are then dropped to avoid double-counting when join_priors() expands
  # the preserved genus row into per-species hypotheses via expansion_taxonomy.
  #
  # Pre-consensus observations whose species rows are a mix of original BLAST
  # hits and restored candidates are unaffected (some is_restored = FALSE ->
  # genus row still dropped, species rows kept -- existing behaviour).
  if ("is_restored" %in% names(specific_scored) && nrow(coarser_rows) > 0L) {
    # sub(" .*$", "", taxon_name) below takes the first whitespace-delimited
    # token of finest_rows$taxon_name as its genus, on the assumption that
    # taxon_name at the finest observed rank always begins with the genus
    # name -- true for this package's own genus/species convention (a
    # species-rank taxon_name is always a "Genus species" binomial per
    # TaxaTools::create_taxon_names()/is_plausible_binomial()'s shared
    # convention) and degrades safely when the finest rank IS genus (a
    # single-word string with no space is returned unchanged by sub()).
    # Not verified against every possible custom rank_system a caller could
    # supply (e.g. a rank finer than species whose own column doesn't store
    # a full trinomial) -- this branch is only reached via the DNA/BLAST
    # restore_suppressed_candidates() pathway, which in every real workflow
    # this package ships uses family/genus/species specifically.

    # Per (observation_id, genus): are ALL finest-rank rows for that genus restored?
    genus_all_restored <- finest_rows |>
      dplyr::mutate(.genus = sub(" .*$", "", taxon_name)) |>
      dplyr::group_by(observation_id, .genus) |>
      dplyr::summarise(.all_restored = all(is_restored == TRUE), .groups = "drop")

    # Join status onto coarser rows (match genus taxon_name against .genus key)
    coarser_checked <- coarser_rows |>
      dplyr::left_join(genus_all_restored,
        by = c("observation_id", "taxon_name" = ".genus")
      )

    preserved_coarser <- dplyr::filter(
      coarser_checked,
      !is.na(.all_restored) & .all_restored
    ) |>
      dplyr::select(-rank_score, -best_rank_score, -.all_restored)

    if (nrow(preserved_coarser) > 0L) {
      # Drop the all-restored finest-rank rows whose genus row is now preserved;
      # they will be covered by join_priors() expansion of the genus row.
      preserved_genera <- preserved_coarser |>
        dplyr::select(observation_id, taxon_name) |>
        dplyr::rename(.genus = taxon_name)

      finest_rows <- finest_rows |>
        dplyr::mutate(.genus = sub(" .*$", "", taxon_name)) |>
        dplyr::anti_join(preserved_genera, by = c("observation_id", ".genus")) |>
        dplyr::select(-.genus, -rank_score, -best_rank_score)
    } else {
      preserved_coarser <- NULL
      finest_rows <- dplyr::select(finest_rows, -rank_score, -best_rank_score)
    }
  } else {
    preserved_coarser <- NULL
    finest_rows <- dplyr::select(finest_rows, -rank_score, -best_rank_score)
  }

  dplyr::bind_rows(finest_rows, preserved_coarser, non_specific)
}


#' Warn when the match object admits lower coverage than the model's pair floor
#' @noRd
.check_pair_coverage_floor <- function(match_df, model_params) {
  floor_tr <- model_params$Stats$min_pair_coverage
  if (is.null(floor_tr) || is.na(floor_tr)) {
    return(invisible(NULL))
  }
  obs <- attr(match_df, "report_params")$min_query_coverage
  src <- "blast_sequences(min_query_coverage = )"
  if (is.null(obs) && "query_coverage" %in% names(match_df)) {
    obs <- suppressWarnings(min(match_df$query_coverage, na.rm = TRUE))
    src <- "the observed minimum query_coverage in match_df"
  }
  if (is.null(obs) || !is.finite(obs)) {
    return(invisible(NULL))
  }
  if (obs > 1) obs <- obs / 100
  if (obs < floor_tr - 0.01) {
    warning(sprintf(
      paste0(
        "match_df admits hits down to %.2f alignment coverage (%s) but model_params was ",
        "trained with min_pair_coverage = %.2f -- the gap feature is being evaluated on ",
        "lower-coverage hits than it was trained on. Retrain with ",
        "train_likelihood_model(min_pair_coverage = %.2f), or raise the match object's ",
        "coverage floor (TaxaMatch::blast_sequences(min_query_coverage = %d))."
      ),
      obs, src, floor_tr, obs, as.integer(round(floor_tr * 100))
    ), call. = FALSE)
  }
  invisible(NULL)
}


# Placeholder rank labels that name no taxon: "unk_family", "unk_order"
# (reference-database fillers), "incertae sedis", "unclassified X".
# Mirrors TaxaAssign's helper of the same name.
.is_placeholder_rank <- function(x) {
  x <- trimws(as.character(x))
  !is.na(x) & grepl(
    "^unk_[a-z]+$|^incertae[ _]sedis\\b|^unclassified\\b|^unknown$",
    x,
    ignore.case = TRUE, perl = TRUE
  )
}


# confusion_profile = NULL (the default, auto): TRUE iff the model is a classifier
# model (Evidence_Type "classifier") whose Confusion_Lookup has at least one row
# .add_confusion_profile_rows() can use (non-NA mean_score, direction "a_to_b" or
# "both"); else FALSE. A sequence model (no Evidence_Type) returns FALSE with no
# message, so its run is the explicit-FALSE run byte for byte; a classifier model
# gets one message line naming the choice.
.resolve_confusion_profile_auto <- function(model_params) {
  if (!identical(model_params$Evidence_Type, "classifier")) {
    return(FALSE)
  }
  lk <- model_params$Confusion_Lookup
  n_usable <- if (is.data.frame(lk) && all(c("mean_score", "direction") %in% names(lk))) {
    sum(!is.na(lk$mean_score) & lk$direction %in% c("a_to_b", "both"))
  } else {
    0L
  }
  if (n_usable > 0L) {
    message(sprintf(paste0(
      "evaluate_likelihoods: confusion_profile = NULL (auto) chose TRUE: classifier model with %d ",
      "usable measured Confusion_Lookup row(s); pass confusion_profile = FALSE to turn it off."
    ), n_usable))
    return(TRUE)
  }
  message(paste0(
    "evaluate_likelihoods: confusion_profile = NULL (auto) chose FALSE: the classifier model has no ",
    "usable Confusion_Lookup row (train with expected_confusion = \"auto\" or \"phylogeny_or_profile\")."
  ))
  FALSE
}

# confusion_profile = TRUE (classifier models only; the auto choice when one has a lookup): one row per
# Confusion_Lookup species M whose partner label L is a candidate of the
# observation and which is not itself one. M's score_likelihood swaps L's own H1
# score density for M's measured profile density at L's observed score:
#   lik(M) = lik(L) * N(s_L; mu_ML, var_ML) / N(s_L; mu_L, var_L).
# The best partner wins when several L give the same M. The observation is
# renormalised to its maximum when a profile row exceeds 1. Adds
# evidence_source ("model" / "confusion_profile") and confusion_partner.
.add_confusion_profile_rows <- function(likelihoods, match_df, model_params,
                                        score_bounds = NULL, logit_epsilon = 1e-4, name_groups = NULL) {
  # name_groups: lookup names meet candidate names by their candidate label (TaxaTools::taxaid_name_label),
  # so a synonym split neither drops a profile row nor adds a mimic already present; NULL compares names as given
  lab <- if (is.null(name_groups)) identity else function(x) TaxaTools::taxaid_name_label(x, name_groups)
  likelihoods$evidence_source <- rep("model", nrow(likelihoods))
  likelihoods$confusion_partner <- rep(NA_character_, nrow(likelihoods))
  lk <- model_params$Confusion_Lookup
  lk <- lk[!is.na(lk$mean_score) & lk$direction %in% c("a_to_b", "both"), , drop = FALSE]
  if (nrow(lk) == 0L || nrow(likelihoods) == 0L) {
    message("evaluate_likelihoods: confusion_profile = TRUE but the model's Confusion_Lookup has no usable row; no rows added.")
    return(likelihoods)
  }
  tr <- model_params$Score_Transform
  g_var <- as.numeric(model_params$H1_Sigma[1L, 1L])
  g_mu <- as.numeric(model_params$H1_Global_Mu[1L])
  score_col <- intersect(c("p_match", "score_original", "score"), names(match_df))[1L]
  if (is.na(score_col)) {
    message("evaluate_likelihoods: confusion_profile = TRUE but match_df has no score column; no rows added.")
    return(likelihoods)
  }
  # partners that meet no candidate anywhere: a partner listed under another name than the candidates gets no row
  is_c <- likelihoods$hypothesis_type %in% "specific_candidate"
  all_c <- unique(lab(likelihoods$taxon_name[is_c]))
  ub <- unique(lk$taxon_b)
  n_un <- sum(!lab(ub) %in% all_c)
  if (n_un > 0L) {
    message(sprintf(paste0(
      "evaluate_likelihoods: confusion_profile: %d of %d Confusion_Lookup partner name(s) (taxon_b) match no candidate ",
      "in any observation%s; a partner held there under another name gets no profile row%s."),
      n_un, length(ub), if (is.null(name_groups)) "" else " after name_groups",
      if (is.null(name_groups)) " (pass name_groups from TaxaTools::taxaid_name_links() to join synonyms)" else ""))
  }
  # lineage of an added mimic row (review rc1 F8), by the rule add_mimic_candidates() uses: the mimic's own row
  # anywhere in the call (likelihoods first, then match_df); else its genus from the binomial, with the partner's
  # coarser ranks when the two share that genus, and NA above genus otherwise (counted in a message). Without it the
  # row belonged to no family-or-coarser node while its weight was in every node's total.
  rank_cols <- intersect(TaxaTools::extended_ranks, names(likelihoods))
  g_i <- match("genus", rank_cols)
  coarser <- if (is.na(g_i)) rank_cols else rank_cols[seq_along(rank_cols) < g_i]
  finer <- if (is.na(g_i)) character(0) else rank_cols[seq_along(rank_cols) > g_i]
  lin_src <- list(likelihoods, match_df)
  own_lineage <- function(M) {
    for (src in lin_src) {
      rc <- intersect(rank_cols, names(src))
      if (!length(rc) || is.null(src$taxon_name)) next
      hit <- which(!is.na(src$taxon_name) & lab(src$taxon_name) == lab(M))
      if (!length(hit)) next
      if ("genus" %in% rc) hit <- c(hit[!is.na(src$genus[hit])], hit[is.na(src$genus[hit])])
      return(lapply(stats::setNames(rc, rc), function(r) src[[r]][hit[1L]]))
    }
    NULL
  }
  n_no_lineage <- 0L
  added <- list()
  for (sid in unique(likelihoods$observation_id)) {
    q <- match_df[match_df$observation_id == sid & !is.na(match_df$taxon_name), , drop = FALSE]
    if (nrow(q) == 0L) next
    p_norm <- .normalize_scores(q[[score_col]], bounds = score_bounds)
    p_med <- tapply(p_norm, q$taxon_name, stats::median, na.rm = TRUE)
    here <- likelihoods[likelihoods$observation_id == sid, , drop = FALSE]
    cands <- here$taxon_name[here$hypothesis_type %in% "specific_candidate"]
    cand_lab <- lab(cands)
    rows <- lk[lab(lk$taxon_b) %in% cand_lab & !lab(lk$taxon_a) %in% lab(here$taxon_name), , drop = FALSE]
    if (nrow(rows) == 0L) next
    best <- list()
    for (j in seq_len(nrow(rows))) {
      M <- rows$taxon_a[j]
      # L: the candidate's own name (the lookup's partner name, or its synonym in this observation)
      L <- cands[match(lab(rows$taxon_b[j]), cand_lab)]
      if (!L %in% names(p_med)) next
      sL <- .transform_p(p_med[[L]], tr, logit_epsilon)
      k <- match(L, model_params$H1_Lookup$lookup_key)
      if (is.na(k)) k <- match(rows$taxon_b[j], model_params$H1_Lookup$lookup_key)
      mu_L <- if (!is.na(k)) model_params$H1_Lookup$mu_score[k] else g_mu
      var_L <- max(if (!is.na(k)) model_params$H1_Lookup$sigma_score[k] else g_var, g_var)
      var_M <- if (is.finite(rows$var_score[j]) && rows$var_score[j] > 0) rows$var_score[j] else g_var
      ratio <- stats::dnorm(sL, rows$mean_score[j], sqrt(var_M)) / stats::dnorm(sL, mu_L, sqrt(var_L))
      Lrow <- here[here$taxon_name == L & here$hypothesis_type %in% "specific_candidate", , drop = FALSE][1L, ]
      val <- Lrow$score_likelihood * ratio
      if (!is.finite(val)) next
      km <- lab(M) # one row per mimic taxon, whichever of its names the lookup lists
      if (is.null(best[[km]]) || val > best[[km]]$val) {
        best[[km]] <- list(val = val, L = L, raw = Lrow$raw_likelihood * ratio, M = M)
      }
    }
    for (km in names(best)) {
      b <- best[[km]]
      nr <- here[0L, , drop = FALSE][NA_integer_, , drop = FALSE]
      nr$observation_id <- sid
      nr$taxon_name <- b$M
      nr$taxon_name_rank <- "species"
      nr$hypothesis_type <- "specific_candidate"
      nr$raw_likelihood <- b$raw
      nr$score_likelihood <- b$val
      nr$score_likelihood_mean <- b$val
      nr$score_likelihood_sd <- 0
      nr$evidence_source <- "confusion_profile"
      nr$confusion_partner <- b$L
      if (length(rank_cols)) {
        own <- own_lineage(b$M)
        if (!is.null(own)) {
          for (r in names(own)) nr[[r]] <- own[[r]]
        } else {
          g_to <- if (grepl(" ", b$M, fixed = TRUE)) sub(" .*$", "", b$M) else NA_character_
          Lrow <- here[here$taxon_name == b$L, , drop = FALSE][1L, ]
          g_from <- if (!is.na(g_i)) as.character(Lrow$genus) else NA_character_
          same_genus <- !is.na(g_to) && !is.na(g_from) && tolower(g_to) == tolower(g_from)
          if (!is.na(g_i)) nr$genus <- g_to
          for (r in finer) nr[[r]] <- if (r == "species") b$M else NA_character_
          if (same_genus) {
            for (r in coarser) nr[[r]] <- Lrow[[r]]
          } else if (length(coarser)) {
            n_no_lineage <- n_no_lineage + 1L
          }
        }
      }
      added[[length(added) + 1L]] <- nr
    }
  }
  if (length(added) == 0L) {
    return(likelihoods)
  }
  if (n_no_lineage > 0L) {
    message(sprintf(paste0(
      "evaluate_likelihoods: confusion_profile: %d added confusion-profile row(s) have no lineage above genus (the mimic ",
      "is not in this call and its partner is another genus), so they join no family or coarser node; fill them with ",
      "TaxaTools::fill_higher_ranks(), or add the mimic to match_df."), n_no_lineage))
  }
  out <- dplyr::bind_rows(likelihoods, added)
  mx <- stats::ave(out$score_likelihood, out$observation_id, FUN = function(v) max(v, na.rm = TRUE))
  over <- is.finite(mx) & mx > 1
  if (any(over)) {
    out$score_likelihood[over] <- out$score_likelihood[over] / mx[over]
    out$score_likelihood_mean[over] <- out$score_likelihood_mean[over] / mx[over]
  }
  out <- out[order(match(out$observation_id, unique(likelihoods$observation_id))), , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "rank_thresholds_used") <- attr(likelihoods, "rank_thresholds_used")
  message(sprintf(
    "evaluate_likelihoods: confusion_profile added %d measured-profile row(s) in %d observation(s).",
    length(added), length(unique(vapply(added, function(r) as.character(r$observation_id), character(1))))
  ))
  out
}

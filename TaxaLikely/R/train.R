utils::globalVariables(c(
  "p_norm", "p_b", "score_logit", "id_x", "id_y",
  "max_foreign_score", "raw_gap", "gap_logit", "rank_category", "N_Obs",
  "rank_code_a.x", "rank_code_a", "rank_code_b",
  "median_self_match", "max_foreign_match", "n_self_neighbors",
  "integrity_gap", "error_type", "identifier",
  "species.x", "species.y", "p_match",
  "mu_score", "mu_gap", "sigma_score", "lookup_key", "rank",
  "score_logit_mean", "gap_logit_mean", "score_logit_var",
  "n_obs_species", "shrunk_mu_score", "shrunk_mu_gap", "shrunk_sigma",
  "w", "species", "max_congener_score", "max_confamilial_score",
  "h2_gap_obs", "h3_gap_obs", "v", "max_ring_d_score", "max_ring_e_score", "partner_species", "genus", "ident", "n_species_cong", "same_genus", "same_family", "gap", "best_p", "top1", "top2",
  "top1_genus", "top1_family", "own_genus", "own_family", "delta_emp", "n_pairs", "delta_shrunk",
  "mean_cong", "var_cong", "var_shrunk",
  "median_foreign_match", "n_foreign_pairs", "n_foreign_taxa", "species_x",
  "coverage", "foreign_match_coverage", "median_self_coverage",
  "pair_ok", "has_ok", "self_fallback", "w_score", "w_gap"
))

# ==============================================================================
# MODULE C: TRAINING ENGINE (Empirical Bayes Shrinkage)
# ==============================================================================

#' Prepare within-species training pairs from a pairwise distance matrix
#'
#' Takes the output of `build_sequence_matrix()` and produces the H1 training
#' data set used by `train_likelihood_model()`.  For each reference sequence the
#' function:
#' \enumerate{
#'   \item Normalises raw scores to (0, 1) then logit-transforms them.
#'   \item Computes the \emph{gap}: best within-species logit score minus the
#'     best cross-species logit score for the same query sequence.
#'   \item Retains the single best within-species match per query (reduces bias
#'     from variable per-species sequence counts).
#'   \item Adds \emph{singleton} rows (sequences with no within-species
#'     neighbours) with a fixed high gap.
#' }
#'
#' Taxonomy columns are renamed to `rank_code_a` ... `rank_code_z` so
#' that downstream training code does not depend on rank-name strings.
#' `rank_code_a` always corresponds to the finest rank (the last element of
#' `rank_system`).
#'
#' @param raw_df Data frame of pairwise match scores from
#'   `build_sequence_matrix()`.  Must contain `id_x`, `id_y`, and `p_match`,
#'   plus taxonomy columns for each rank in
#'   `rank_system` with `.x` and `.y` suffixes (e.g., `species.x`, `genus.x`).
#' @param rank_system Character vector of rank names ordered **coarse to fine**
#'   (e.g., `c("family", "genus", "species")`).  The finest rank (last element)
#'   is used as the primary grouping unit for H1 pairs.
#' @param score_bounds Optional length-2 numeric vector `c(min, max)`.  Passed
#'   to `.normalize_scores()`.  If `NULL` (default) the scale is auto-detected.
#' @param logit_epsilon Numeric scalar.  Clipping applied before logit to
#'   prevent infinite values (default `1e-4`).
#' @param max_gap_ceiling Numeric scalar.  Cap on `gap_logit` to prevent extreme
#'   outliers from dominating training (default `5.0`).  In logit space, 5.0
#'   corresponds roughly to the gap between 99.3% and 50% identity --
#'   differences larger than this are capped to prevent extreme outliers from
#'   dominating model estimates.  `NULL` resolves per `score_transform` via
#'   `.resolve_gap_ceiling()`.
#' @param score_transform Character, `"sqrt_mismatch"` (default) or `"logit"`.
#'   Which scale scores/gaps are transformed onto before training -- see
#'   `train_likelihood_model()`'s own `@param score_transform` for the full
#'   explanation (this internal function is always called with the same value
#'   the caller passed there).
#' @return A data frame with one row per query sequence containing:
#'   \describe{
#'     \item{`id_x`}{Query sequence identifier.}
#'     \item{`rank_code_a`, ...}{Generalized rank columns (finest = `a`).}
#'     \item{`score_logit`}{Logit-transformed normalized best within-species
#'       match score.}
#'     \item{`gap_logit`}{Score gap (capped at `max_gap_ceiling`).}
#'     \item{`rank_category`}{`"1_Known_Species"` or `"Singleton"`.}
#'     \item{`N_Obs`}{Number of within-species PAIRS for this taxon (O(k^2)
#'       for k reference sequences, since every ordered pair within
#'       `max_dist` survives `build_sequence_matrix()`). Diagnostic only --
#'       NOT the N used for Empirical Bayes shrinkage in
#'       `train_likelihood_model()`, which instead counts rows of this data
#'       frame per species (one row per SEQUENCE, since the `group_by(id_x)
#'       |> slice_max()` step above already collapses each sequence's many
#'       pairs down to its single best within-species match before this
#'       column is even computed). Kept for possible future use as a
#'       pair-density diagnostic; not currently read by any downstream
#'       function.}
#'     \item{`max_congener_score`}{Best cross-species match restricted to a
#'       true congener (same genus, different species). `NA` when the query's
#'       genus has no other referenced species. Used by
#'       `train_likelihood_model()` to estimate a genus-specific H2 delta.}
#'   }
#'
#' @noRd
# References per block for the training-data passes; see .id_blocks().
.train_block_size <- function() {
  b <- getOption("TaxaLikely.train_block_ids") %||% 5000L
  b <- suppressWarnings(as.integer(b))
  if (length(b) != 1L || is.na(b) || b < 1L) {
    stop("option TaxaLikely.train_block_ids must be a positive integer (references per block).", call. = FALSE)
  }
  b
}

# Row indices of a pair table in blocks of whole references: every row of an
# id_x falls in exactly one block, blocks follow the ids' sorted (C-locale,
# NA last) order, and rows keep their original order inside a block, so
# per-reference group-wise results bound across blocks equal the unblocked
# ones row for row (including first-row-on-ties choices).
.id_blocks <- function(ids, block_size = .train_block_size()) {
  u <- sort(unique(ids), method = "radix", na.last = TRUE)
  if (length(u) <= block_size) return(list(seq_along(ids)))
  b <- (match(ids, u) - 1L) %/% block_size
  unname(split(seq_along(ids), b))
}

.prep_training_data <- function(raw_df,
                                rank_system,
                                score_bounds = NULL,
                                logit_epsilon = 1e-4,
                                max_gap_ceiling = NULL,
                                score_transform = "sqrt_mismatch",
                                min_pair_coverage = NULL) {
  max_gap_ceiling <- .resolve_gap_ceiling(max_gap_ceiling, score_transform)
  if (!is.data.frame(raw_df)) {
    stop("raw_df must be a data frame")
  }
  if (!is.character(rank_system) || length(rank_system) == 0L) {
    stop("rank_system must be a non-empty character vector")
  }

  names(raw_df) <- tolower(names(raw_df))
  rank_system <- tolower(rank_system)

  # Validate rank columns exist (with .x/.y suffixes from build_sequence_matrix)
  x_cols <- paste0(rank_system, ".x")
  missing_x <- setdiff(x_cols, names(raw_df))
  if (length(missing_x) > 0L) {
    stop(sprintf(
      paste0(
        "rank_system columns not found in raw_df: %s. Expected columns with '.x'/'.y' ",
        "suffixes (e.g., '%s'). Check that rank_system matches the taxonomy columns in ",
        "your reference matrix."
      ),
      paste(missing_x, collapse = ", "), x_cols[1]
    ))
  }

  # "raw_score" was the standalone Universal_Biological_Classifier scripts'
  # column name, never produced by build_sequence_matrix() -- p_match is the
  # only current name, and a raw_df built by anything else is out of scope.
  if (!"p_match" %in% names(raw_df)) {
    stop(
      "raw_df has no 'p_match' column. Expected the output of ",
      "build_sequence_matrix(), which always produces 'p_match'.",
      call. = FALSE
    )
  }
  raw_df$p_norm <- .normalize_scores(raw_df[["p_match"]], bounds = score_bounds)

  # ---- ALIGNMENT-COVERAGE FLOOR ON PAIR SELECTION --------------------------
  # pair_ok marks a pair as eligible to DEFINE a reference's best foreign /
  # congener / conspecific match. It never removes a pair from the data and
  # never removes a reference from training (see the self-side fallback in
  # STEP 4). See train_likelihood_model()'s "Alignment-coverage floor" section
  # for why: a 100%-identity hit over 4% of the sequence is not a foreign
  # match any query can ever produce, yet without this floor it defined 86% of
  # references' "best foreign match" on real 12S data.
  if (!is.null(min_pair_coverage) && !"coverage" %in% names(raw_df)) {
    message(
      "min_pair_coverage: raw_df has no 'coverage' column (build_sequence_matrix() ",
      "supplies one); the pair-coverage floor is not applied."
    )
    min_pair_coverage <- NULL
  }
  raw_df$pair_ok <- if (is.null(min_pair_coverage)) {
    TRUE
  } else {
    !is.na(raw_df$coverage) & raw_df$coverage >= min_pair_coverage
  }

  # ---- STEP 1: GENERALISE TAXONOMY COLUMNS ----------------------------------
  # Rename rank columns to rank_code_a/b/c... (finest rank -> code_a).
  # Applied separately to .x and .y suffix sets, then recombined.
  .generalize_ranks <- function(df_sub, ranks) {
    present <- intersect(ranks, names(df_sub))
    if (length(present) == 0L) {
      return(df_sub)
    }
    # rev(present): last element of ranks (finest) -> code_a
    codes <- paste0("rank_code_", letters[seq_along(present)])
    rename_map <- stats::setNames(rev(present), codes)
    dplyr::rename(df_sub, !!rename_map)
  }

  df_x <- raw_df |>
    dplyr::select(dplyr::ends_with(".x")) |>
    dplyr::rename_with(~ sub("\\.x$", "", .x)) |>
    .generalize_ranks(rank_system) |>
    dplyr::rename_with(~ paste0(., ".x"))

  df_y <- raw_df |>
    dplyr::select(dplyr::ends_with(".y")) |>
    dplyr::rename_with(~ sub("\\.y$", "", .x)) |>
    .generalize_ranks(rank_system) |>
    dplyr::rename_with(~ paste0(., ".y"))

  if (!"rank_code_a.x" %in% names(df_x)) {
    stop("Taxonomy generalisation failed -- ensure input columns match rank_system")
  }

  df_combined <- dplyr::bind_cols(
    dplyr::select(raw_df, id_x, id_y, p_norm, pair_ok),
    df_x, df_y
  )

  # ---- STEP 2: SCORE TRANSFORM -----------------------------------------------
  # noise floor: scores below 1% identity are treated as random noise and
  # replaced with this floor value, on whichever scale score_transform picks.
  # Named "_transformed", not "_logit", because this value is computed via
  # .transform_p() and so lives on score_transform's own scale -- calling it
  # "_logit" would be a wrong/misleading name whenever score_transform =
  # "sqrt_mismatch".
  noise_floor_transformed <- .transform_p(0.01, score_transform, logit_epsilon)

  df_logit <- df_combined |>
    dplyr::mutate(
      score_logit = .transform_p(p_norm, score_transform, logit_epsilon)
    )

  # ---- STEPS 3-5 PER BLOCK OF REFERENCES ------------------------------------
  # Every statistic below is a property of one reference (id_x): its best
  # foreign / congener / confamilial / ring match, its gap draws, its best
  # conspecific pair, its singleton row. So the pairs are processed in blocks
  # of references (all of a reference's rows in one block, blocks contiguous in
  # the sorted id order dplyr groups by) and the per-block results are bound:
  # identical output, with full-matrix temporaries replaced by block-sized
  # ones (the full COI matrix otherwise needed > 17 GB here). The one quantity
  # that spans references, species_counts (N_Obs), is counted per block and
  # summed, then joined: exact because N_Obs is a ROW count, additive over
  # disjoint blocks. A DISTINCT count (e.g. n_distinct(partner)) would not be:
  # a partner reached from two blocks would be counted twice. Block size: getOption("TaxaLikely.train_block_ids"), default
  # 5000 references; the output does not depend on it.
  .one_block <- function(df_logit) {
    # ---- STEP 3: FOREIGN STATS (max cross-species logit score per id_x) -------
    foreign_stats <- df_logit |>
      dplyr::select(dplyr::any_of(c("id_x", "score_logit", "pair_ok", "rank_code_a.x", "rank_code_a.y"))) |>
      dplyr::filter(
        !is.na(.data[["rank_code_a.x"]]),
        !is.na(.data[["rank_code_a.y"]])
      ) |>
      dplyr::group_by(id_x) |>
      dplyr::summarise(
        # Only a pair passing the coverage floor may define the best foreign
        # match. A reference whose every cross-species pair is a short overlap
        # has NO usable foreign comparison and falls to the noise floor below --
        # exactly as a reference with no foreign pair at all always has. It does
        # NOT fall back to the unfiltered maximum, which would reinstate the
        # very artifact the floor removes.
        max_foreign_score = suppressWarnings(
          max(
            score_logit[.data[["rank_code_a.x"]] != .data[["rank_code_a.y"]] & pair_ok],
            -Inf
          )
        ),
        n_foreign_unqualified = as.integer(
          is.infinite(max(score_logit[.data[["rank_code_a.x"]] != .data[["rank_code_a.y"]] & pair_ok], -Inf)) &
            any(.data[["rank_code_a.x"]] != .data[["rank_code_a.y"]])
        ),
        .groups = "drop"
      ) |>
      dplyr::mutate(
        max_foreign_score = ifelse(
          is.infinite(max_foreign_score), noise_floor_transformed, max_foreign_score
        )
      )

    # ---- STEP 3B: CONGENER STATS (best same-genus, different-species match) ---
    # max_foreign_score above is the best match to ANY other species, in any
    # genus. That mixes true congeners in with distant, unrelated matches, so it
    # cannot tell "this genus has tight congeneric divergence" apart from "this
    # sequence's closest relative in the whole database happens to be distant."
    # max_congener_score restricts to real congeners (same genus, different
    # species) and is left NA -- not floored -- when the query's genus has no
    # other referenced species at all, so train_likelihood_model() can tell
    # "no local congener data exists for this genus" apart from "a real
    # congener match was observed and it was distant." Used to estimate a
    # genus-specific H2 delta (see H2_Lookup below); requires rank_code_b to be
    # present.
    #
    # rank_code_b is PURELY POSITIONAL, not semantic: rank_code_a is always
    # rank_system's LAST (finest) element, rank_code_b its second-to-last, and
    # so on (.generalize_ranks() above renames by position via rev(present)).
    # "Genus" here is a documented CONVENTION, not an enforced guarantee --
    # true whenever rank_system's finest two elements are ("...", "genus",
    # "species"), which is this ecosystem's own standard rank_system and how
    # every real production workflow calls this package. A
    # caller supplying a non-standard rank_system whose second-finest rank
    # ISN'T genus (e.g. one ending "...genus, species, subspecies", finest =
    # subspecies) would silently get max_congener_score/H2_Lookup keyed on
    # THAT rank instead (e.g. same-species-different-subspecies) with no
    # error or warning -- there is no runtime check enforcing "genus"
    # specifically, by design (this package's rank_system is deliberately
    # flexible, not hardcoded to a fixed taxonomic ladder).
    has_genus_code <- all(c("rank_code_b.x", "rank_code_b.y") %in% names(df_logit))
    congener_stats <- if (has_genus_code) {
      df_logit |>
        dplyr::select(dplyr::any_of(c("id_x", "score_logit", "pair_ok", paste0("rank_code_", rep(c("a", "b"), each = 2), c(".x", ".y"))))) |>
        dplyr::filter(
          !is.na(.data[["rank_code_a.x"]]), !is.na(.data[["rank_code_a.y"]]),
          !is.na(.data[["rank_code_b.x"]]), !is.na(.data[["rank_code_b.y"]])
        ) |>
        dplyr::group_by(id_x) |>
        dplyr::summarise(
          max_congener_score = suppressWarnings(
            max(score_logit[
              .data[["rank_code_b.x"]] == .data[["rank_code_b.y"]] &
                .data[["rank_code_a.x"]] != .data[["rank_code_a.y"]] &
                pair_ok
            ], -Inf)
          ),
          .groups = "drop"
        ) |>
        dplyr::mutate(
          max_congener_score = ifelse(is.infinite(max_congener_score),
            NA_real_, max_congener_score
          )
        )
    } else {
      NULL
    }

    # ---- STEP 3C: CONFAMILIAL STATS (best same-family, different-genus match) --
    # The H3 analogue of max_congener_score: the closest match to a species of
    # ANOTHER genus in the SAME family (rank_code_c is the third-finest rank,
    # conventionally family). Measures how well an unsequenced genus of the
    # family would score, which the H3 likelihood needs. NA when the sequence's
    # family has no other referenced genus.
    has_family_code <- has_genus_code &&
      all(c("rank_code_c.x", "rank_code_c.y") %in% names(df_logit))
    confamilial_stats <- if (has_family_code) {
      df_logit |>
        dplyr::select(dplyr::any_of(c("id_x", "score_logit", "pair_ok", paste0("rank_code_", rep(c("b", "c"), each = 2), c(".x", ".y"))))) |>
        dplyr::filter(
          !is.na(.data[["rank_code_b.x"]]), !is.na(.data[["rank_code_b.y"]]),
          !is.na(.data[["rank_code_c.x"]]), !is.na(.data[["rank_code_c.y"]])
        ) |>
        dplyr::group_by(id_x) |>
        dplyr::summarise(
          max_confamilial_score = suppressWarnings(
            max(score_logit[
              .data[["rank_code_c.x"]] == .data[["rank_code_c.y"]] &
                .data[["rank_code_b.x"]] != .data[["rank_code_b.y"]] &
                pair_ok
            ], -Inf)
          ),
          .groups = "drop"
        ) |>
        dplyr::mutate(
          max_confamilial_score = ifelse(is.infinite(max_confamilial_score),
            NA_real_, max_confamilial_score
          )
        )
    } else {
      NULL
    }

    # ---- STEP 3E: OUTER RINGS (every rank coarser than family) -----------------
    # For each rank coarser than the third-finest (rank_code_d = order,
    # rank_code_e = class, rank_code_f = phylum, ... under the standard
    # rank_system; as many as the rank_system carries), the best match to a
    # partner in the same group at that rank but a different group one rank
    # finer: e.g. another family of the same order. Measures how an unsequenced
    # family (order) would score, for the outer rings. Which rings exist is left
    # to the data (see OUTER RINGS below), not to a fixed list of ranks.
    ring_codes <- if (length(rank_system) >= 4L) letters[4:length(rank_system)] else character(0)
    ring_stats <- NULL
    for (L in ring_codes) {
      prevL <- letters[match(L, letters) - 1L]
      cx <- paste0("rank_code_", L, c(".x", ".y"))
      px <- paste0("rank_code_", prevL, c(".x", ".y"))
      if (!all(c(cx, px) %in% names(df_logit))) next
      rs_L <- df_logit |>
        dplyr::select(dplyr::all_of(c("id_x", "score_logit", "pair_ok", cx, px))) |>
        dplyr::filter(
          !is.na(.data[[cx[1]]]), !is.na(.data[[cx[2]]]),
          !is.na(.data[[px[1]]]), !is.na(.data[[px[2]]])
        ) |>
        dplyr::group_by(id_x) |>
        dplyr::summarise(
          v = suppressWarnings(max(score_logit[
            .data[[cx[1]]] == .data[[cx[2]]] & .data[[px[1]]] != .data[[px[2]]] & pair_ok
          ], -Inf)),
          .groups = "drop"
        ) |>
        dplyr::mutate(v = ifelse(is.infinite(v), NA_real_, v))
      names(rs_L)[2] <- paste0("max_ring_", L, "_score")
      ring_stats <- if (is.null(ring_stats)) rs_L else dplyr::full_join(ring_stats, rs_L, by = "id_x")
    }

    # ---- STEP 3D: UNSEQUENCED-RELATIVE GAPS -------------------------------------
    # The query feature `gap` is (best match) - (second-best match). If the
    # source were an unsequenced congener (H2), its candidates would be every
    # referenced species except its own: so for each reference, drop its own
    # species and take the best and second-best partner species. When the best
    # is a congener, top1 - top2 is an H2 gap draw. Dropping the reference's own
    # genus the same way gives an H3 (unsequenced-genus) draw when the best
    # remaining partner is confamilial. Capped like the H1 gap.
    gap_stats <- NULL
    if (has_family_code) {
      per_partner <- df_logit |>
        dplyr::select(dplyr::any_of(c("id_x", "score_logit", "pair_ok", paste0("rank_code_", rep(c("a", "b", "c"), each = 2), c(".x", ".y"))))) |>
        dplyr::filter(
          pair_ok,
          !is.na(.data[["rank_code_a.x"]]), !is.na(.data[["rank_code_a.y"]]),
          .data[["rank_code_a.x"]] != .data[["rank_code_a.y"]]
        ) |>
        dplyr::group_by(id_x, partner_species = .data[["rank_code_a.y"]]) |>
        dplyr::summarise(
          best_p = max(score_logit),
          top1_genus = .data[["rank_code_b.y"]][1L],
          top1_family = .data[["rank_code_c.y"]][1L],
          own_genus = .data[["rank_code_b.x"]][1L],
          own_family = .data[["rank_code_c.x"]][1L],
          .groups = "drop"
        )
      .top2_gap <- function(pp) {
        pp |>
          dplyr::group_by(id_x) |>
          dplyr::arrange(dplyr::desc(best_p), .by_group = TRUE) |>
          dplyr::summarise(
            top1 = best_p[1L],
            top2 = if (dplyr::n() > 1L) best_p[2L] else NA_real_,
            same_genus = top1_genus[1L] == own_genus[1L],
            same_family = top1_family[1L] == own_family[1L],
            .groups = "drop"
          ) |>
          dplyr::mutate(gap = pmin(ifelse(is.na(top2), max_gap_ceiling, top1 - top2), max_gap_ceiling))
      }
      g2 <- .top2_gap(per_partner)
      g3 <- .top2_gap(per_partner[!is.na(per_partner$top1_genus) &
        per_partner$top1_genus != per_partner$own_genus, , drop = FALSE])
      gap_stats <- dplyr::full_join(
        g2 |> dplyr::transmute(id_x, h2_gap_obs = ifelse(same_genus %in% TRUE, gap, NA_real_)),
        g3 |> dplyr::transmute(id_x, h3_gap_obs = ifelse(same_family %in% TRUE, gap, NA_real_)),
        by = "id_x"
      )
    }

    # ---- STEP 4: H1 PAIRS (same taxon, different sequence IDs) ----------------
    h1_pairs <- df_logit |>
      dplyr::filter(
        !is.na(.data[["rank_code_a.x"]]),
        !is.na(.data[["rank_code_a.y"]]),
        .data[["rank_code_a.x"]] == .data[["rank_code_a.y"]],
        id_x != id_y
      ) |>
      dplyr::left_join(foreign_stats, by = "id_x")

    h1_pairs <- if (!is.null(congener_stats)) {
      dplyr::left_join(h1_pairs, congener_stats, by = "id_x")
    } else {
      dplyr::mutate(h1_pairs, max_congener_score = NA_real_)
    }
    h1_pairs <- if (!is.null(confamilial_stats)) {
      dplyr::left_join(h1_pairs, confamilial_stats, by = "id_x")
    } else {
      dplyr::mutate(h1_pairs, max_confamilial_score = NA_real_)
    }
    if (!is.null(ring_stats)) h1_pairs <- dplyr::left_join(h1_pairs, ring_stats, by = "id_x")
    h1_pairs <- if (!is.null(gap_stats)) {
      dplyr::left_join(h1_pairs, gap_stats, by = "id_x")
    } else {
      dplyr::mutate(h1_pairs, h2_gap_obs = NA_real_, h3_gap_obs = NA_real_)
    }

    h1_pairs <- h1_pairs |>
      dplyr::mutate(
        raw_gap       = score_logit - max_foreign_score,
        gap_logit     = pmin(raw_gap, max_gap_ceiling),
        rank_category = "1_Known_Species"
      )

    species_counts <- h1_pairs |>
      dplyr::group_by(rank_code_a.x) |>
      dplyr::summarise(N_Obs = dplyr::n(), .groups = "drop")

    # Self side: prefer a conspecific pair that passes the coverage floor; when
    # a reference has none, fall back to its best conspecific pair regardless
    # (self_fallback = TRUE), so a species is NEVER dropped from training by the
    # floor -- the cost the archived whole-matrix coverage filter paid.
    df_h1 <- h1_pairs |>
      dplyr::group_by(id_x) |>
      dplyr::mutate(has_ok = any(pair_ok)) |>
      dplyr::filter(!has_ok | pair_ok) |>
      dplyr::mutate(self_fallback = !has_ok) |>
      dplyr::slice_max(score_logit, n = 1L, with_ties = FALSE) |>
      dplyr::ungroup() |>
      dplyr::select(-has_ok)

    # ---- STEP 5: SINGLETONS ---------------------------------------------------
    trained_ids <- unique(h1_pairs$id_x)
    all_ids <- unique(df_logit$id_x)
    missing_ids <- setdiff(all_ids, trained_ids)

    # Singletons are sequences absent from h1_pairs (no within-species
    # neighbours). No matrix builder in this ecosystem emits self-match rows
    # (id_x == id_y): .decipher_align_pairs() drops the diagonal unconditionally.
    # Each singleton takes its best cross-species row; the
    # mutate() below then anchors max_foreign_score to the noise-floor global
    # and the gap to max_gap_ceiling (rank_category "Singleton").
    df_singletons <- df_logit |>
      dplyr::filter(id_x %in% missing_ids) |>
      dplyr::group_by(id_x) |>
      dplyr::slice_max(score_logit, n = 1L, with_ties = FALSE) |>
      dplyr::ungroup()

    df_singletons <- df_singletons |>
      dplyr::mutate(
        max_foreign_score  = noise_floor_transformed,
        max_congener_score = NA_real_,
        max_confamilial_score = NA_real_,
        h2_gap_obs = NA_real_,
        h3_gap_obs = NA_real_,
        gap_logit          = max_gap_ceiling,
        rank_category      = "Singleton",
        N_Obs              = 1L,
        self_fallback      = FALSE,
        n_foreign_unqualified = 0L
      )

    list(h1 = df_h1, counts = species_counts, single = df_singletons)
  }

  blocks <- .id_blocks(df_logit$id_x)
  parts <- if (length(blocks) == 1L) {
    list(.one_block(df_logit))
  } else {
    lapply(blocks, function(ix) .one_block(df_logit[ix, , drop = FALSE]))
  }
  species_counts <- dplyr::bind_rows(lapply(parts, `[[`, "counts")) |>
    dplyr::group_by(rank_code_a.x) |>
    dplyr::summarise(N_Obs = sum(N_Obs), .groups = "drop")
  df_h1 <- dplyr::bind_rows(lapply(parts, `[[`, "h1")) |>
    dplyr::left_join(species_counts, by = "rank_code_a.x")
  df_singletons <- dplyr::bind_rows(lapply(parts, `[[`, "single"))
  rm(parts)

  # ---- COMBINE + STRIP .x SUFFIXES ------------------------------------------
  dplyr::bind_rows(df_h1, df_singletons) |>
    dplyr::rename_with(~ sub("\\.x$", "", .x), dplyr::ends_with(".x"))
}


#' Train the hierarchical likelihood model on reference-vs-reference scores
#'
#' Fits an Empirical Bayes model using pairwise within-species match scores
#' (from `build_sequence_matrix()`) to learn species-specific score
#' distributions.  Per-species parameters are shrunk toward a global mean,
#' with shrinkage strength inversely proportional to the number of observations
#' for that species.  Optionally uses `lme4` random intercepts per taxonomic
#' rank for more robust estimation.
#'
#' @section Model structure:
#' For each candidate hypothesis the model uses a 2-dimensional multivariate
#' normal distribution over `(score_logit, gap_logit)`:
#' * **H1 (known species):** species-specific mean with shrinkage; global
#'   covariance matrix.
#' * **H2 (missing species):** H1 mean shifted left by `H2$delta` --
#'   approximately what a sister species looks like. `H2$delta` is a single
#'   value pooled across every genus in the training set; where a genus has
#'   real congener pairs in the reference, `H2_Lookup` provides a
#'   genus-specific delta that `evaluate_likelihoods()` prefers when
#'   available (see "Per-genus delta shrinkage").
#' * **H3 (missing genus):** H1 mean shifted further left by `H3$delta`.
#'
#' @section Memory:
#' The per-reference training passes (each reference's best foreign,
#' congener, confamilial and ring match, its gap draws, its best conspecific
#' pair, and the confusion-risk curves' per-reference best match) are
#' computed in blocks of whole references, so their temporaries scale with
#' the block rather than the whole pair table. The output is identical for
#' any block size. The rate curves by species, genus and family span
#' references and are computed once, on the combined per-reference results.
#' The species pair counts (`N_Obs`) are counted per block and summed, which
#' is exact because row counts add over disjoint blocks. Block size:
#' `options(TaxaLikely.train_block_ids =)`, references per block, default
#' 5000.
#'
#' @section Marker validation scope:
#' The continuous bivariate-normal form (as opposed to a discrete "100% match
#' or nothing" rule) was validated empirically for the 12S and 18S markers
#' only: 100% rules were unreliable at the congeneric level, and the
#' bivariate-normal form captured the real score distribution well for those
#' two markers. Nothing in this function checks that the same form fits a
#' different marker (e.g. COI, 16S, cytb, rbcL, matK, trnL, all trainable
#' here via `trim_to_amplicon()`) before fitting it. Check
#' `build_sequence_matrix()` output for a new marker before trusting this
#' model there: the two properties the Gaussian form assumes are
#' logit-normality of the transformed scores and the H1/H2 spike ratio.
#'
#' @section Per-genus delta shrinkage:
#' The pooled `H2$delta` treats every genus identically, a poor approximation
#' for genera whose real congeneric divergence is far from the training-set
#' average, most consequentially cryptic species complexes, where true
#' divergence is much smaller than the pooled estimate and the pooled delta
#' overstates confidence in the known-species hypothesis. Where a genus has
#' at least one real congener pair in the reference database, `H2_Lookup`
#' stores a genus-specific delta shrunk toward the pooled value by
#' `n_pairs / (n_pairs + prior_weight)` (the same Empirical Bayes form used
#' for per-species means). A genus with only one referenced species (no
#' congener pairs) gets no `H2_Lookup` row and falls back to the pooled
#' `H2$delta` unchanged; local divergence cannot be estimated from a single
#' species and none is invented.
#'
#' This says nothing about whether an unreferenced congener is plausible in
#' the first place (a prior-side question, answered by \code{TaxaExpect} from
#' occurrence/richness data), only about how far its likelihood should be
#' shifted from a known match \emph{if} one exists. Nor does it address a
#' query whose true relatives are absent from the reference for reasons
#' unrelated to sequence divergence (e.g. an unreferenced acoustic or visual
#' mimic in the acoustic and image pathways, where evidence similarity need
#' not track phylogeny); see `inst/TaxaLikely_supplemental_methods.md`.
#'
#' @section Unsequenced-genus likelihood (H3):
#' `H3` is the hypothesis that the query comes from a genus of the anchor's
#' family that has no reference sequence. Its score distribution is measured
#' the way `H2`'s is: for each reference, its best match to a species of
#' another genus in the same family (rank_code_c, conventionally family). The
#' mean is family-equal-weighted (mean of family means), so one heavily
#' sequenced family cannot set it, and the shift is kept at least as large as
#' the pooled `H2` shift so an unsequenced genus is never assumed to match
#' better than an unsequenced congener. The variance uses the same
#' family-equal weights (mean within-family variance plus the variance of
#' family means); depending on the marker this can sharpen or widen `H3`, so
#' species calls can become somewhat more or less confident. With fewer than
#' 3 families supplying such matches, the shift falls back to the `H2` shift
#' plus 2.0 transform units; `Stats$h3_source` records which was used.
#'
#' Two sampling effects bear on the measured value, in opposite directions.
#' Pairs below `build_sequence_matrix()`'s identity floor (`max_dist`) are
#' never stored, so a very poor confamilial match cannot be observed, which
#' pushes the estimate up; `Stats$h3_share_near_floor` reports how much of
#' the pool sits in the lowest 5 percent of its observed range (3 to 8
#' percent on real 12S, 18S and COI data, so this effect is small). And under
#' `build_sequence_matrix(by_genus = TRUE)` each genus is aligned against a
#' random sample of other genera's single representatives, so most
#' confamilial pairs are never computed and the stored best is the best
#' against one sampled genus rather than every referenced genus of the
#' family. That pushes the estimate down. The measured similarity is
#' therefore a lower bound: an unsequenced genus probably matches more
#' closely than `H3` assumes, so `H3` still loses somewhat too easily to a
#' referenced candidate and calls keep some residual overconfidence.
#'
#' @section Pseudo-data anchoring:
#' When `anchor_perfect = TRUE`, synthetic "perfect match" observations are
#' injected into the H1 training data before fitting the global mean. This
#' softens the **perfection penalty**, a pathology where a 100% match
#' receives a *lower* likelihood than the training mean (e.g., 98.5%) because
#' the Gaussian density peaks at the mean, by nudging the *global* (pooled)
#' mean upward, diluted by however much real training data exists. It does
#' **not** force any individual species' own `H1_Lookup$mu_score` to the
#' ceiling (the anchor rows are excluded from per-species estimation before
#' shrinkage) and does **not**, on its own, guarantee a monotonically
#' increasing density toward 100% for any given species; see "Non-monotonic
#' score->likelihood shape" for the property the model actually needs (and
#' checks automatically). The number of anchor points is 10% of the H1
#' training rows (minimum 5), enough to nudge the pooled mean without
#' overwhelming real data; a species with abundant real data is essentially
#' unaffected.
#'
#' Adding `n0` synthetic rows at a target value is mathematically equivalent
#' to a `Normal(target, sigma^2/n0)` prior on the mean with its closed-form
#' posterior mean, the same `w = N/(N+prior_weight)` Empirical Bayes
#' shrinkage form used throughout this model (see `prior_weight`), so the
#' correction runs on the same estimation machinery as everything else.
#'
#' @section Non-monotonic score->likelihood shape:
#' A trained species' H1 density is a Gaussian (or bivariate normal, jointly
#' with gap) on the transformed score, and a Gaussian is unimodal by
#' construction: it peaks at that species' own fitted `mu_score`, not
#' necessarily at the transformed value of a perfect (100%) match. Since
#' `mu_score` is estimated from real reference-pair comparisons (essentially
#' never *exactly* 100% identical even for the correct species, owing to
#' intraspecific variation and sequencing/assembly noise) and real
#' query-time scores run below the training-only mean on top of that (see
#' `calibrate_query_noise()`), it is normal for a species' H1 density to peak
#' at an intermediate score and decline as score approaches 100%. **This is
#' not itself a sign of overfitting or a bug.**
#'
#' What matters for a Bayesian classifier is whether the **H1-vs-H2
#' likelihood ratio** stays monotone at the ceiling, i.e. whether a better
#' score is ever *weaker* evidence for the known-species hypothesis than for
#' the missing-species alternative. Two Gaussians with different means and
#' variances can cross twice, so this is checked directly at the end of
#' training via an internal `.check_score_ratio_monotonicity()`, using the
#' same inference-time sigma floor `evaluate_likelihoods()` applies. A
#' `warning()` is raised if any species' ratio turns over before the ceiling,
#' or if any species' perfect-match point sits more than 2 floored standard
#' deviations from its own fitted mean; both symptoms are recorded in
#' `Stats` (`mlr_violations` and `max_ceiling_z`).
#'
#' Both checks describe the unclamped density. [evaluate_likelihoods()]
#' evaluates H1's score term at `min(score, mu_score)` by default
#' (`h1_clamp = TRUE`), so at evaluation H1 does not decline above a species'
#' own mean and the H1-vs-H2 ratio cannot turn over between that mean and a
#' perfect match. The warnings still identify species whose fitted mean sits
#' far from a perfect match, which is worth inspecting (for example, a
#' species trained on one divergent, possibly mislabelled reference pair).
#'
#' Under `score_transform = "logit"`, the transformed value of a perfect
#' match is not fixed by real data but set by `logit_epsilon` (a
#' numerical-hygiene constant), and the default sits only about one order of
#' magnitude from a value that would make every perfect match implausible
#' under every species' own fitted distribution. `"sqrt_mismatch"` has no
#' such fragility (a perfect match maps to exactly `0`, the finite edge of
#' its range, with no free parameter) and is the more robust choice for any
#' new training run near this boundary.
#'
#' @param raw_df Data frame of pairwise match scores, as returned by
#'   `build_sequence_matrix()`.  Passed through `.prep_training_data()`.
#' @param rank_system Character vector of rank names, **coarse to fine**
#'   (e.g., `c("family", "genus", "species")`). Default `NULL` auto-detects
#'   from the `.x`-suffixed columns in `raw_df`.
#' @param score_bounds Optional `c(min, max)` for score normalization.
#' @param min_observed_sigma Numeric or `NULL` (default).  Numerical floor on
#'   the score variances (pooled and per species).  `NULL` resolves to `0.01`
#'   transform units squared (`0.01` in logit space, rescaled for
#'   `"sqrt_mismatch"`), a guard against degenerate zero-variance estimates,
#'   not a noise model: the spread is estimated from the reference pairs,
#'   per-species estimates are shrunk toward the pooled one, and the extra
#'   scatter of field queries is measured by [calibrate_query_noise()]. A
#'   floor of `1.0` unit^2 was measured at 5-8x the real within-species
#'   variance on 12S, 18S and COI, flattening every likelihood ratio.
#' @param prior_weight Numeric.  Equivalent pseudo-sample size for Empirical
#'   Bayes shrinkage toward the global mean.  Controls how strongly
#'   species-specific estimates are regularized.  A value of 10 means each
#'   species estimate is pulled toward the global mean as if 10 additional
#'   observations at the global mean had been added.  Higher values produce
#'   more conservative (less species-specific) estimates; lower values trust
#'   per-species data more but risk overfitting for species with few
#'   references.  Default `10.0`.
#' @param min_pair_coverage Numeric in (0, 1] or `NULL` (default `0.8`).  The
#'   alignment-coverage floor a reference-vs-reference pair must meet before it
#'   may DEFINE a reference's best foreign match, best congener match, or best
#'   conspecific match (`coverage` column from [build_sequence_matrix()]).
#'   Must equal the coverage floor the match object was built under --
#'   `TaxaMatch::blast_sequences(min_query_coverage = 80)` is `0.8` here --
#'   so that training and inference see the same pair population;
#'   [evaluate_likelihoods()]'s check against the match object is
#'   one-directional -- it warns only when the match object admits LOWER
#'   coverage than this model's own floor (a 0.01 tolerance), never the
#'   other way around.  This is NOT a data filter: no pair is removed from the
#'   data and no species is ever dropped (a reference with no qualifying
#'   conspecific pair falls back to its best one).  `NULL` disables the
#'   floor; a `raw_df` without a `coverage` column skips it with a message.
#'   See the "Alignment-coverage floor" section.
#' @param shrinkage `"empirical_bayes"` (default) or `"fixed"`.  How each
#'   species' H1 mean score and mean gap are shrunk toward the global mean.
#'   `"fixed"` is the original `N / (N + prior_weight)` weight.
#'   `"empirical_bayes"` estimates the real between-species variance of the
#'   means (`tau^2`, method of moments, per dimension) and weights each
#'   species by `tau^2 / (tau^2 + sigma^2 / N)`: no signal beyond noise
#'   collapses every species to the global mean, real signal lets
#'   well-referenced species keep more of their own.  The estimate is
#'   reported in `Stats$tau2_score`/`Stats$tau2_gap` and the per-species
#'   weights in `H1_Lookup$shrink_w_score`/`shrink_w_gap`.  Variance
#'   shrinkage always uses the fixed weight.  Needs at least 3 species;
#'   otherwise falls back to `"fixed"` with a message.
#' @param use_hierarchy Logical (default `TRUE`).  If `TRUE` and `lme4` is
#'   available, fits random intercepts per rank level to stabilize estimates
#'   across the taxonomic hierarchy.
#' @param anchor_perfect Logical (default `TRUE`).  If `TRUE`, injects
#'   synthetic perfect-match observations into the H1 training data to
#'   prevent the perfection penalty (see section below).
#' @param logit_epsilon Numeric.  Logit-clipping value (default `1e-4`).
#'   Used only when `score_transform = "logit"`.
#' @param max_gap_ceiling Numeric or `NULL` (default).  Gap cap.  `NULL`
#'   resolves to `5.0` for `score_transform = "logit"` (roughly the gap
#'   between 99.3% and 50% identity, in logit units) or `0.6234` for
#'   `"sqrt_mismatch"` (the same 99.3%-vs-50% reference gap on that scale) --
#'   prevents extreme outliers from dominating model estimates either way.
#' @param score_transform Character, `"sqrt_mismatch"` (default) or `"logit"`.
#'   The scale H1/H2/H3 are all modeled on -- must be shared across all three
#'   hypotheses, since they are compared via density ratios at the same
#'   observed point (a valid likelihood ratio requires one consistent scale;
#'   mixing transforms across hypotheses would need an explicit
#'   change-of-variables correction that this package does not implement).
#'   `"logit"` (`log(p/(1-p))`) is a standard scale. `"sqrt_mismatch"`
#'   (`-sqrt(1-p)`) exists because real 12S congener data
#'   showed `"logit"` gives a genuinely backwards answer for one of the
#'   package's more novel claims: whether a genus's species are hard to tell
#'   apart (small, consistent divergence) or easy to tell apart (larger,
#'   more variable divergence). On the raw match-proportion scale, tight
#'   genera show lower congener-score variance, as expected -- but under
#'   `"logit"`, this can reverse sign, because nearly all real barcode
#'   matches sit close to 100% identity, exactly where logit's derivative
#'   diverges fastest. `"sqrt_mismatch"` treats divergence as a rare-event
#'   count (few mismatches out of many aligned bases -- the regime real data
#'   is actually in), for which square-root is the classical
#'   variance-stabilizing transform; it recovers the correct qualitative
#'   ordering where `"logit"` does not. Both transforms take a match
#'   proportion in `[0, 1]`, so either accepts an image classifier's or an
#'   acoustic recogniser's score, but the comparison between them was derived
#'   and tested on sequence identities alone: neither has been tested on image
#'   or sound scores, and the rare-event argument for `"sqrt_mismatch"` is an
#'   argument about mismatched bases. Treat the default as a sequence result.
#'   See `evaluate_likelihoods()`'s own
#'   documentation for the full empirical derivation, including why
#'   several other standard transforms (probit, complementary log-log) were
#'   checked and rejected. `"sqrt_mismatch"` is bounded to `[-1, 0]` rather
#'   than unbounded like `"logit"` -- a Gaussian fit to it is technically an
#'   approximation for that reason, but a mild one in practice, since real
#'   observations concentrate near 0 (good matches), far from the -1
#'   boundary. **Not yet ported to this scale**: `calibrate_query_noise()`
#'   and `evaluate_likelihoods()`'s `evidence_col`/`min_coverage` mechanisms
#'   all assume `"logit"` internally and will error rather than silently
#'   produce wrong numbers if combined with a `"sqrt_mismatch"`-trained model.
#' @param exclude_reference_suspects Logical (default `TRUE`). `TRUE` drops
#'   every pair involving a reference the reference-consistency table marks
#'   `suspect` before fitting; excluded references remain candidates at
#'   evaluation. `FALSE` attaches the table as a report only and fits on all
#'   of `raw_df`. See
#'   `@section Reference-consistency table`.
#' @param expected_confusion `"auto"` (default), `"phylogeny"` or
#'   `"phylogeny_or_profile"`. What the reference-consistency screen expects
#'   a correctly labelled reference to score as. `"auto"` is
#'   `"phylogeny_or_profile"` for a table marked
#'   `attr(, "evidence_type") = "classifier"` (one message says so) and
#'   `"phylogeny"`, silently, for any other table, so a sequence library is
#'   fitted exactly as with `"phylogeny"`. `"phylogeny"` is the
#'   sequence rule, unchanged: a hit sharing no rank at or finer than family
#'   with the label counts against it. `"phylogeny_or_profile"` is for a
#'   classifier validation table only ([classifier_validation_to_raw_df()],
#'   which marks its output `attr(, "evidence_type") = "classifier"`; any
#'   other table aborts): a label `L` that several independent OTHER items of
#'   the same species also score as is that species' measured confusion
#'   partner and counts FOR the label. A hoverfly whose images regularly
#'   score as a wasp is then in profile, not a mislabel. See
#'   `@section Expected confusion (classifier tables)`.
#'
#' @section Alignment-coverage floor on pair selection:
#' The H1 gap feature is `score - max_foreign_score`, and `max_foreign_score`
#' is taken over every cross-species pair a reference has.  A pairwise
#' alignment between a short deposit and an unrelated sequence can be 100%
#' identical over a few percent of the sequence and then be the "best foreign
#' match", pushing most training gaps to `<= 0` and the global expected gap
#' negative. At inference every BLAST candidate has query coverage >= 80, so
#' a perfect match with a real positive gap would read as atypical while a
#' 96% match with a negative gap read as typical, producing spurious H1
#' near-ties.
#'
#' `min_pair_coverage` restricts which pair may define the foreign, congener
#' and conspecific maxima to pairs at or above the inference-side floor.
#' It is train/inference distribution matching for one feature, not a data
#' quality filter: it removes no pair and drops no species.
#'
#' @section Reference-consistency table:
#' Training reports how consistent each reference's label is with the other
#' references in `raw_df`, as `attr(result, "reference_consistency")`. It is
#' built from the library's own pairs only (no BLAST, no network), with the
#' reference screen's own functions from TaxaMatch, at that screen's own
#' defaults:
#' \itemize{
#'   \item `local_tier` from `TaxaMatch::corroborate_references_locally()`
#'     (`"singleton"`, `"same_batch_only"`, `"disagree"`, `"corroborated"`);
#'   \item the hierarchy-congruence vote over each reference's closest
#'     independent partners (the vote `TaxaMatch::evaluate_reference_accessions()`
#'     runs on BLAST hits), at its default `min_congruent_rank`, giving
#'     `hierarchy_flag` by its `min_independent_partners` and
#'     `hierarchy_incongruent_threshold` defaults;
#'   \item `label_confidence` and `reference_action` from
#'     `TaxaMatch::score_reference_labels()`, including its local
#'     corroboration veto.
#' }
#' Pairs below `0.8` coverage are not counted, as in
#' `corroborate_references_locally()`. The same vote is also run at species
#' rank, for `best_disagreeing_pident_species` and
#' `best_disagreeing_taxon_species`.
#'
#' **The pair rule.** A species with exactly two references, both
#' `"disagree"`, cannot say which one is wrong from its two members alone.
#' Its suspect is the member whose best disagreeing species (species-rank
#' vote) is matched at a strictly higher identity than its partner's, AND is
#' carried by at least two of that member's independent, species-resolved
#' voting partners (`pair_rule_support`). If neither condition singles one
#' out, neither member is a suspect.
#'
#' `suspect` is `reference_action == "remove"` or the pair rule. By default
#' (`exclude_reference_suspects = TRUE`), every pair involving a suspect is
#' dropped from `raw_df` before fitting, and the table marks those references
#' `excluded`. With `exclude_reference_suspects = FALSE` the table is a report
#' only: the model is fitted on all of `raw_df`, and the returned list is the
#' same as without the table. The table is always computed on the full
#' `raw_df`. Exclusion is the default because most users will not run a
#' separate reference screen before training, and on held-out data
#' (leave-species-out and leave-genus-out folds on two fish 12S libraries)
#' no cell's mean log score (the log posterior of the true identity) is more
#' than 0.01 below fitting on everything.
#'
#' A flag is not a verdict. A deep within-species split or a cryptic species
#' looks the same as a mislabel from inside the library, and a species whose
#' references all carry the same wrong name is invisible here. The full
#' screen (`TaxaMatch::evaluate_reference_accessions()`) sees deposits
#' outside the library and remains the arbiter; the table is a cheap first
#' filter that also reaches references never matched by a query. When
#' `raw_df` lacks `coverage` or a family/species column the table has no
#' rows and its `"status"` attribute says why.
#'
#' The table's expectation is phylogenetic, a sequence rule: do not pass an
#' image or sound classifier table with `expected_confusion = "phylogeny"`;
#' the default `"auto"` does not (see
#' `@section Expected confusion (classifier tables)`).
#'
#' @section Expected confusion (classifier tables):
#' The reference-consistency screen's expectation is phylogenetic, and it is
#' built for sequences, where similarity follows relatedness and a reference
#' whose closest independent matches lie outside its family is most likely
#' mislabelled. Image and sound classifiers break that premise (mimics,
#' convergent calls), so a classifier table must NOT be screened with
#' `expected_confusion = "phylogeny"`: every hoverfly image that scores as a
#' wasp would be marked `suspect` and, by default, dropped. The default
#' `"auto"` picks `"phylogeny_or_profile"` for a table marked
#' `evidence_type = "classifier"`, with one message; such a table passed
#' with an explicit `"phylogeny"` gets a message saying so.
#'
#' Under `"phylogeny_or_profile"` the screen's vote, thresholds and verdict
#' arithmetic are unchanged; three things differ. (a) Independence is the
#' table's own `independence_group` column (an observation, photographer- or
#' recording-session id), not the GenBank submission-batch rule. (b) A label
#' `L` counts as agreeing with an item of species `X` when at least
#' `min_independent_partners` (the screen's default, 3) independent OTHER
#' items of `X` hold `L` in their top `top_n` labels. (c) Those (X, L) pairs
#' are returned as `result$Confusion_Lookup` (and a model trained on a
#' classifier table carries `result$Evidence_Type = "classifier"`; both are
#' what `evaluate_likelihoods(confusion_profile = TRUE)` reads), a `TaxaMatch` confusion-pairs
#' table (`source = "measured"`, `n_items`, Jeffreys `share`, and the mean
#' and variance of X's transformed score on L), which
#' `TaxaMatch::write_confusion_pairs()` can store and
#' [add_mimic_candidates()] can read. A species with fewer than
#' `min_independent_partners` independent items can declare neither a pair
#' nor an error: its items read `"insufficient_independent_evidence"` and are
#' never suspects. A single item of `X` that scores as something none of
#' `X`'s other items do stays out of profile and is flagged as before.
#'
#' @return A named list (class `"taxa_model_params"`) with slots:
#'   \describe{
#'     \item{`H1_Lookup`}{Data frame with per-species parameters: `lookup_key`,
#'       `rank`, `mu_score`, `mu_gap`, `sigma_score`, `n_obs_species` (number of
#'       within-species reference sequences trained on -- used by
#'       `evaluate_likelihoods()` to weight the Monte Carlo uncertainty of the
#'       trained mean; see that function's own documentation).}
#'     \item{`H1_Global_Mu`}{Named numeric vector: `score_logit`, `gap_logit`.}
#'     \item{`H1_Sigma`}{2x2 covariance matrix for the global H1 distribution.}
#'     \item{`Score_Transform`}{Character, `"logit"` or `"sqrt_mismatch"` --
#'       the scale this model's H1/H2/H3 parameters were fit on. Read
#'       automatically by `evaluate_likelihoods()`; callers should not need
#'       to track or re-supply it.}
#'     \item{`Rank_System`}{Character, coarse to fine: the `rank_system` this
#'       model was fitted on, as supplied. `evaluate_likelihoods()` compares
#'       it with the `rank_system` of each call and warns about a rank the
#'       call adds, which can carry no ring and so no unreferenced
#'       hypothesis. It records what was ASKED for, not what the data
#'       supported: `Rings` is the list of rings actually fitted, and a rank
#'       named here can still have none.}
#'     \item{`H2`}{List with `delta` and `sigma` for the missing-species
#'       hypothesis (pooled across all genera).}
#'     \item{`H3`}{List with `delta` and `sigma` for the missing-genus
#'       hypothesis.}
#'     \item{`H2_Lookup`}{Data frame (or `NULL`) with per-genus `H2` delta and
#'       variance estimates: `genus`, `n_pairs`, `delta_shrunk`, `var_shrunk`.
#'       See "Per-genus delta shrinkage" section below.}
#'     \item{`Confusion_Risk_Curves`}{List (or `NULL`) of genus-/family-equal-
#'       weighted, Empirical-Bayes-shrunk per-rank score curves, read by
#'       `evaluate_likelihoods()` to compute its `species_confusion_risk`/
#'       `genus_confusion_risk`/`family_confusion_risk` output columns -- a
#'       model-independent, score-only diagnostic of the risk that the raw
#'       match score is equally well explained by a confusable congener/
#'       confamilial/cross-family relative at the rank a hypothesis resolved
#'       to, distinct from this model's own trained bivariate-normal
#'       likelihood. `NULL` when `rank_system` has fewer than 2 levels or the
#'       required taxonomy columns aren't usable (`species_confusion_risk`/
#'       `genus_confusion_risk`/`family_confusion_risk` are then simply `NA`,
#'       never an error). See
#'       `.compute_rank_score_curves()`'s own documentation for the exact
#'       structure, and `compute_rank_thresholds()` for the sibling function
#'       that derives `TaxaAssign::score_consensus()`'s `rank_thresholds`
#'       from the same underlying curves.}
#'     \item{`Stats`}{List of diagnostics:
#'       \describe{
#'         \item{`AIC_Score`}{From the `lme4` hierarchy fit, when it succeeded;
#'           `NA` otherwise.}
#'         \item{`n_species`}{Number of species with at least one H1
#'           (within-species) training pair.}
#'         \item{`n_singletons`}{Number of reference sequences with no
#'           within-species neighbour, trained via the `"Singleton"` pathway
#'           (see `.prep_training_data()`).}
#'         \item{`n_anchors`}{Number of synthetic perfect-match pseudo-
#'           observations injected via `anchor_perfect`; `0` when disabled.}
#'         \item{`n_h1_pooled`}{Total sequences behind the global H1 mean
#'           (informational only; NOT used as the Monte Carlo uncertainty
#'           fallback -- see `prior_weight` below).}
#'         \item{`n_h2_pooled`}{Foreign-match count behind the pooled global
#'           `H2` delta, `NA` when too few foreign matches existed to estimate
#'           one (also informational only).}
#'         \item{`prior_weight`}{The same value passed to this call -- what
#'           `evaluate_likelihoods()` actually uses as the equivalent sample
#'           size for candidates with no species/genus-specific reference data
#'           at all: the true pooled sample size (`n_h1_pooled`/`n_h2_pooled`)
#'           reflects how well the GLOBAL average is known, not how
#'           confidently that average applies to a candidate we have zero
#'           direct data for, so using it directly would understate
#'           uncertainty exactly where it should be largest.}
#'         \item{`shrinkage`}{`"empirical_bayes"` or `"fixed"` -- which
#'           shrinkage-weight formula was actually used for the per-species H1
#'           means (see the `shrinkage` parameter).}
#'         \item{`tau2_score`, `tau2_gap`}{Method-of-moments estimates of the
#'           between-species variance of the H1 score/gap means (used only
#'           under `shrinkage = "empirical_bayes"`; both `NA` under
#'           `"fixed"`). These carry NO standard error: with K non-singleton
#'           species, the sampling SD of the between-species variance estimate
#'           is roughly `var * sqrt(2/(K-1))`, so a true tau/sigma up to about
#'           0.2-0.3 is statistically indistinguishable from 0 at K ~= 40 and
#'           gets truncated to exactly 0. A value of `0` therefore means "not
#'           detectable at this species count," not "genuinely absent."}
#'         \item{`min_pair_coverage`}{The coverage floor actually applied (see
#'           the `min_pair_coverage` parameter), or `NA_real_` when `raw_df`
#'           carried no `coverage` column and the floor was skipped entirely.}
#'         \item{`n_self_fallback`}{Number of references whose best conspecific
#'           pair fell below `min_pair_coverage`, so they fell back to their
#'           best conspecific pair regardless -- a reference is never dropped
#'           from training by the floor.}
#'         \item{`n_foreign_unqualified`}{Number of references with no
#'           qualifying foreign pair clearing `min_pair_coverage`, routed to
#'           the noise-floor global rather than an unfiltered (and
#'           potentially coverage-inflated) maximum.}
#'         \item{`mlr_violations`}{Character vector of species names failing
#'           the monotone-likelihood-ratio check against their genus's H2
#'           alternative (see `.check_score_ratio_monotonicity()`); empty
#'           (length 0) when none violate it.}
#'         \item{`max_ceiling_z`, `max_ceiling_z_species`}{The largest
#'           floored-sigma distance, across every trained species, between a
#'           perfect match and that species' own fitted score mean, and which
#'           species it belongs to.}
#'         \item{`h1_bimodality`}{The result of running `.bimodality_check()`
#'           on this model's own real H1 training scores (raw
#'           percent identity, real within-species pairs only -- computed
#'           BEFORE any `anchor_perfect` pseudo-observations are appended, so
#'           a synthetic anchor spike can never manufacture a false second
#'           mode). A list with `n`, `bic_1`, `bic_2`, `delta_bic`, `weights`,
#'           `means`, `sds`, `quantum` (the estimated
#'           identity-per-mismatch spacing, or `NA` when the scores don't
#'           look discretely comb-shaped), `flag`, and `explanation` -- see
#'           that function's own docs and `calibrate_query_noise()`'s
#'           "Bimodality diagnostic" and "Percent identity is discrete, not
#'           continuous" `@section`s for the full mechanism and thresholds.
#'           This function
#'           only RECORDS the result on the model, it does not warn -- see
#'           `@section H1 bimodality (recorded, not warned)` below.}
#'       }
#'     }
#'   }
#'   `attr(result, "reference_consistency")` is a data frame, one row per
#'   reference in `raw_df`: `accession`, `species`, `n_references` (references
#'   of that species), `local_tier`, `n_independent_conspecific`,
#'   `best_independent_pident`, `hierarchy_flag`, `n_independent_top_matches`,
#'   `frac_independent_below_min_congruent_rank`, `best_disagreeing_pident`,
#'   `best_disagreeing_taxon`, `label_confidence`, `reference_action`,
#'   `best_disagreeing_pident_species`, `best_disagreeing_taxon_species`,
#'   `pair_rule_support`, `pair_rule_suspect`, `suspect` and `excluded`. See
#'   `@section Reference-consistency table`.
#'
#' @section H1 bimodality (recorded, not warned):
#' `Stats$h1_bimodality` runs the same two-component-normal-vs-BIC check
#' `calibrate_query_noise()` uses (see its "Bimodality diagnostic" and
#' "Percent identity is discrete, not continuous" sections for the method and
#' thresholds) on this model's own real H1 training scores, so a saved
#' `lik_model` carries the evidence whether or not `calibrate_query_noise()`
#' is ever called on it. Percent identity is discrete, not continuous, and
#' every reference-based dataset has a structural spike at or near 100%
#' identity (identical or near-identical duplicate deposits of the same
#' sequence under different accessions); that spike alone is not evidence of
#' a second population. A reference cannot match ITSELF here --
#' `.decipher_align_pairs()` drops the diagonal unconditionally, so no
#' `id_x == id_y` row ever reaches training -- so duplicate deposits are the
#' whole of this effect, not one cause among two.
#' `.bimodality_check()` therefore estimates the identity quantum from the
#' data and smooths over it before fitting, requires the minority component
#' to hold real mass, and requires the two fitted means to be separated by
#' more than a few quanta.
#'
#' H1 training pairs come from `build_sequence_matrix()`'s
#' reference-vs-reference alignments, whose length varies pair to pair, so
#' their quantum grid is a mixture of many overlaid quanta and the estimated
#' `quantum` is much finer than for the single-query-length scores
#' `calibrate_query_noise()` sees. The quanta-separation guard therefore does
#' little here, and `Stats$h1_bimodality$flag` can read `TRUE` for training
#' data that simply has this "spike at 100" shape; a very small `quantum` is
#' the visible signal that a flagged split may be this artifact.
#'
#' This function deliberately does NOT `warning()` on a flag:
#' `calibrate_query_noise()` is where a single offset/line is actually
#' applied to inference-time scores, so the warning belongs there. **This is
#' a diagnostic only**: it never changes H1's fitted mean/sigma, and training
#' is never refused when the flag is `TRUE`. The remedy for genuinely mixed
#' sequencing platforms or markers is to train and calibrate them separately;
#' this package does not do that for you.
#'
#' @references
#' Efron, B. and Morris, C. (1973). Stein's estimation rule and its
#' competitors -- an empirical Bayes approach. \emph{Journal of the American
#' Statistical Association}, 68(341), 117--130.
#' \doi{10.1080/01621459.1973.10481350}
#'
#' Somervuo, P., Koskela, S., Pennanen, J., Nilsson, R.H. and Ovaskainen, O.
#' (2016). Unbiased probabilistic taxonomic classification for DNA barcoding.
#' \emph{Bioinformatics}, 32(19), 2920--2927.
#' \doi{10.1093/bioinformatics/btw346}
#'
#' Genz, A. and Bretz, F. (2009). \emph{Computation of Multivariate Normal
#' and t Probabilities}. Lecture Notes in Statistics. Springer-Verlag,
#' Heidelberg. ISBN 978-3-642-01688-2.
#'
#' Hebert, P.D.N., Cywinska, A., Ball, S.L. and deWaard, J.R. (2003).
#' Biological identifications through DNA barcodes. \emph{Proceedings of
#' the Royal Society of London B}, 270(1512), 313--321.
#' \doi{10.1098/rspb.2002.2218}
#'
#' @seealso [evaluate_likelihoods()], [interpret_model()]
#'
#' @note For a fully runnable, non-`\dontrun{}` demonstration (including how
#'   `reference_df` is derived), see `inst/example_function_inputs.R`
#'   Section 2 in the package source.
#'
#' @examples
#' \dontrun{
#' ref_matrix <- build_sequence_matrix(reference_df,
#'   rank_system = c("family", "genus", "species")
#' )
#' model <- train_likelihood_model(ref_matrix,
#'   rank_system = c("family", "genus", "species")
#' )
#' interpret_model(model)
#' }
#'
#' @importFrom dplyr bind_rows distinct ends_with filter group_by left_join mutate n
#' @importFrom dplyr rename_with select slice_max summarise ungroup case_when
#' @importFrom stats median setNames var lm coef
#' @export
train_likelihood_model <- function(raw_df,
                                   rank_system = NULL,
                                   score_bounds = NULL,
                                   min_observed_sigma = NULL,
                                   prior_weight = 10.0,
                                   use_hierarchy = TRUE,
                                   anchor_perfect = TRUE,
                                   logit_epsilon = 1e-4,
                                   max_gap_ceiling = NULL,
                                   score_transform = "sqrt_mismatch",
                                   min_pair_coverage = 0.8,
                                   shrinkage = c("empirical_bayes", "fixed"),
                                   exclude_reference_suspects = TRUE,
                                   expected_confusion = c("auto", "phylogeny", "phylogeny_or_profile")) {
  score_transform <- match.arg(score_transform, c("logit", "sqrt_mismatch"))
  shrinkage <- match.arg(shrinkage)
  expected_confusion <- match.arg(expected_confusion)
  is_classifier <- identical(attr(raw_df, "evidence_type"), "classifier")
  # "auto" (the default): the profile rule for a classifier validation table, the
  # sequence rule otherwise. A sequence table resolves to "phylogeny" silently, so
  # its fit is the explicit-"phylogeny" fit byte for byte.
  if (expected_confusion == "auto") {
    expected_confusion <- if (is_classifier) "phylogeny_or_profile" else "phylogeny"
    if (is_classifier) {
      message(
        "train_likelihood_model: expected_confusion = \"auto\" chose \"phylogeny_or_profile\" ",
        "(raw_df is a classifier validation table); pass expected_confusion = \"phylogeny\" for the sequence rule."
      )
    }
  }
  if (expected_confusion == "phylogeny_or_profile" && !is_classifier) {
    stop(paste0(
      "expected_confusion = \"phylogeny_or_profile\" is for classifier validation tables only, ",
      "and raw_df is not marked as one (attr(raw_df, \"evidence_type\") is not \"classifier\"). ",
      "For sequences a profile would excuse a shared mislabel; build classifier tables with ",
      "classifier_validation_to_raw_df()."
    ), call. = FALSE)
  }
  if (expected_confusion == "phylogeny" && is_classifier) {
    message(
      "train_likelihood_model: raw_df is a classifier table but expected_confusion = \"phylogeny\": ",
      "the reference screen will read expected resemblance (mimics, shared calls) as mislabels. ",
      "Pass expected_confusion = \"phylogeny_or_profile\"."
    )
  }
  if (!is.null(min_pair_coverage) &&
    (!is.numeric(min_pair_coverage) || length(min_pair_coverage) != 1L ||
      is.na(min_pair_coverage) || min_pair_coverage <= 0 || min_pair_coverage > 1)) {
    stop("min_pair_coverage must be NULL or a single number in (0, 1]")
  }
  max_gap_ceiling <- .resolve_gap_ceiling(max_gap_ceiling, score_transform)
  if (is.null(min_observed_sigma)) {
    # A numerical guard only, far below any real within-species variance; the
    # spread itself comes from the data, and field-query noise from
    # calibrate_query_noise(). (A floor of 1.0 transform unit^2 was 5-8x the
    # real within-species variance on 12S, 18S and COI.)
    min_observed_sigma <- 0.01 * .transform_unit_ratio(score_transform)^2
  }
  if (!is.data.frame(raw_df)) {
    stop("raw_df must be a data frame")
  }
  if (!is.logical(exclude_reference_suspects) || length(exclude_reference_suspects) != 1L ||
    is.na(exclude_reference_suspects)) {
    stop("exclude_reference_suspects must be a single TRUE or FALSE", call. = FALSE)
  }
  # A table thinned by build_sequence_matrix(pair_retention = "best_per_partner")
  # reproduces this function's per-sequence maxima exactly only under the
  # coverage floor it was thinned with (or NULL). The attribute survives
  # dplyr operations but not base-R row subsetting, so this can only warn
  # when it is still there.
  pr <- attr(raw_df, "pair_retention")
  if (is.list(pr) && !identical(pr$policy, "all") &&
    !is.null(min_pair_coverage) &&
    !isTRUE(all.equal(pr$min_pair_coverage, min_pair_coverage))) {
    warning(sprintf(paste0(
      "raw_df was thinned with pair_retention = \"%s\" under ",
      "min_pair_coverage = %s, but this call uses min_pair_coverage = %.2f: the ",
      "best foreign/congener pair per reference is only exact at the build-time ",
      "floor (or NULL). Rebuild the matrix with the same floor."
    ), pr$policy, if (is.null(pr$min_pair_coverage)) "NULL" else sprintf("%.2f", pr$min_pair_coverage),
    min_pair_coverage), call. = FALSE)
  }

  # Auto-detect rank_system from .x-suffixed columns in raw_df
  if (is.null(rank_system)) {
    x_cols <- grep("\\.x$", tolower(names(raw_df)), value = TRUE)
    x_cols <- sub("\\.x$", "", x_cols)
    # Keep only recognised taxonomy ranks, in canonical coarse-to-fine order
    canonical <- c(
      "kingdom", "phylum", "subphylum", "superclass", "class",
      "subclass", "infraclass", "cohort", "order", "suborder",
      "infraorder", "family", "genus", "species"
    )
    rank_system <- canonical[canonical %in% x_cols]
    if (length(rank_system) < 2L) {
      stop(
        "Could not auto-detect rank_system from raw_df columns. ",
        "Found .x columns: ", paste(x_cols, collapse = ", "),
        ". Supply rank_system explicitly.",
        call. = FALSE
      )
    }
    message(sprintf(
      "Auto-detected rank_system: %s",
      paste(rank_system, collapse = ", ")
    ))
  }

  if (!is.character(rank_system) || length(rank_system) == 0L) {
    stop("rank_system must be a non-empty character vector (coarse to fine)")
  }
  if (!is.numeric(prior_weight) || length(prior_weight) != 1L || prior_weight <= 0) {
    stop("prior_weight must be a positive numeric scalar")
  }
  if (!is.logical(use_hierarchy) || length(use_hierarchy) != 1L || is.na(use_hierarchy)) {
    stop("use_hierarchy must be TRUE or FALSE")
  }
  if (!is.logical(anchor_perfect) || length(anchor_perfect) != 1L || is.na(anchor_perfect)) {
    stop("anchor_perfect must be TRUE or FALSE")
  }

  # Reference-consistency table (see @section "Reference-consistency table"),
  # always computed on the full raw_df. By default (exclude_reference_suspects
  # = TRUE) every pair involving a suspect is dropped (dplyr::filter keeps
  # raw_df's attributes); FALSE trains on raw_df as-is (report only).
  ref_consistency <- if (expected_confusion == "phylogeny") {
    .reference_consistency(raw_df, rank_system)
  } else {
    .reference_consistency(raw_df, rank_system,
      expected_confusion = expected_confusion,
      score_transform = score_transform
    )
  }
  confusion_lookup <- attr(ref_consistency, "confusion_lookup")
  attr(ref_consistency, "confusion_lookup") <- NULL
  raw_clean <- raw_df
  if (exclude_reference_suspects && nrow(ref_consistency) > 0L && any(ref_consistency$suspect)) {
    drop_ids <- ref_consistency$accession[ref_consistency$suspect]
    raw_clean <- dplyr::filter(raw_df, !(as.character(id_x) %in% drop_ids | as.character(id_y) %in% drop_ids))
    ref_consistency$excluded <- ref_consistency$suspect
    message(sprintf(
      "exclude_reference_suspects: dropped %d reference(s) (%d pair(s)) before fitting.",
      length(drop_ids), nrow(raw_df) - nrow(raw_clean)
    ))
  }

  # ---- CONFUSION-RISK CURVES ---------------------------------------------
  # Genus-/family-equal-weighted, Empirical-Bayes-shrunk per-rank score curves
  # (score_floor_roc_sweep.R in the TaxaID_dev repository's reference implementation, made
  # real via .compute_rank_score_curves()) -- computed once at training time
  # and stored below, not recomputed from a raw seq_matrix on every inference
  # call. Feeds evaluate_likelihoods()'s species_confusion_risk/
  # genus_confusion_risk/family_confusion_risk columns. NULL when rank_system
  # is too short (< 2 levels) or the required taxonomy columns aren't usable
  # -- those three output columns are then simply NA, never an error.
  confusion_risk_curves <- tryCatch(
    .compute_rank_score_curves(raw_clean, rank_system, prior_weight = prior_weight),
    error = function(e) {
      warning(sprintf(
        paste0(
          "Failed to compute confusion-risk curves (%s); species_confusion_risk/",
          "genus_confusion_risk/family_confusion_risk will be unavailable."
        ),
        conditionMessage(e)
      ))
      NULL
    }
  )

  message("Preparing training data...")
  train_df <- .prep_training_data(
    raw_df          = raw_clean,
    rank_system     = rank_system,
    score_bounds    = score_bounds,
    logit_epsilon   = logit_epsilon,
    max_gap_ceiling = max_gap_ceiling,
    score_transform = score_transform,
    min_pair_coverage = min_pair_coverage
  )
  floor_applied <- !is.null(min_pair_coverage) && "coverage" %in% tolower(names(raw_clean))
  n_self_fallback <- sum(train_df$self_fallback %in% TRUE)
  n_foreign_unqualified <- sum(train_df$n_foreign_unqualified %in% 1L)
  if (floor_applied) {
    message(sprintf(
      paste0(
        "Pair-coverage floor %.2f: %d reference(s) had no qualifying foreign pair ",
        "(noise floor); %d fell back to an unqualified conspecific pair (kept in training)."
      ),
      min_pair_coverage, n_foreign_unqualified, n_self_fallback
    ))
  }

  if (nrow(train_df) == 0L) {
    stop(paste0(
      "Training data is empty after preprocessing. Check that raw_df contains valid ",
      "pairwise match scores and that rank_system columns are present."
    ))
  }

  h1_data <- dplyr::filter(train_df, rank_category == "1_Known_Species")
  n_species <- dplyr::n_distinct(h1_data$rank_code_a)
  n_singletons <- sum(train_df$rank_category == "Singleton")

  if (nrow(h1_data) == 0L) {
    stop(paste0(
      "No H1 (within-species) pairs found -- cannot train model. All sequences may ",
      "be singletons (only one per species in the reference database)."
    ))
  }

  # ---- BIMODALITY DIAGNOSTIC ----------------------------------------------
  # Runs on h1_data$p_norm (raw percent identity, real pairs only) BEFORE the
  # pseudo-data anchor rows are appended below -- anchor rows are synthetic
  # perfect-match pseudo-observations with no p_norm value of their own, so
  # including them here would risk manufacturing a spurious second mode out
  # of injected data rather than reporting a real, measured one. Recorded
  # only -- see calibrate_query_noise()'s own "Bimodality diagnostic" section
  # for why the WARNING lives there instead of here (this function only
  # trains a model; calibrate_query_noise() is the place a single, possibly
  # wrong, offset/line is actually about to be applied at inference time).
  h1_bimodality <- .bimodality_check(h1_data$p_norm * 100)

  # ---- PSEUDO-DATA ANCHORING ------------------------------------------------
  # Anchoring is a form of informative pseudo-data, analogous to Bayesian
  # prior pseudo-counts. The 10% fraction nudges the global mean by ~0.5
  # logit units without overwhelming real data. For markers with very few
  # reference sequences (<50 total), anchoring has a larger relative effect;
  # inspect interpret_model() output to verify anchors did not distort the
  # H1 landscape.
  # Without anchoring, the H1 mean sits at the training average
  # (e.g., logit(0.985)) and a perfect 100% match falls in the tail.
  n_anchors <- 0L
  if (anchor_perfect) {
    perfect_logit <- .transform_p(1, score_transform, logit_epsilon)
    real_pos_gaps <- h1_data$gap_logit[h1_data$gap_logit > 0]
    if (length(real_pos_gaps) == 0L || all(is.na(real_pos_gaps))) {
      anchor_gap <- max_gap_ceiling
      if (all(is.na(real_pos_gaps))) {
        warning("All positive gaps are NA; using max_gap_ceiling for anchor gap.")
      }
    } else {
      # 95th percentile of positive within-species gaps: represents "typical
      # good separation" for anchor pseudo-data.
      anchor_gap <- stats::quantile(real_pos_gaps, 0.95, na.rm = TRUE)
    }
    # Anchor count: max(5, 10% of training rows). 5 ensures anchoring even
    # for tiny datasets; 10% prevents dilution of real data.
    n_anchors <- max(5L, ceiling(nrow(h1_data) * 0.10))

    anchor_rows <- data.frame(
      score_logit   = rep(perfect_logit, n_anchors),
      gap_logit     = rep(as.numeric(anchor_gap), n_anchors),
      rank_category = "1_Known_Species",
      N_Obs         = 1L
    )
    # Fill taxonomy_code columns with placeholder so lme4 doesn't error
    code_cols_pre <- names(h1_data)[grepl("^rank_code_", names(h1_data))]
    for (cc in code_cols_pre) anchor_rows[[cc]] <- "ANCHOR_PERFECT"

    h1_data <- dplyr::bind_rows(h1_data, anchor_rows)
    message(sprintf(
      "Anchoring: injected %d perfect-match pseudo-observations",
      n_anchors
    ))
  }

  # ---- GLOBAL PRIOR ---------------------------------------------------------
  global_mu_score <- mean(h1_data$score_logit, na.rm = TRUE)
  global_mu_gap <- mean(h1_data$gap_logit, na.rm = TRUE)
  global_var_score <- max(
    stats::var(h1_data$score_logit, na.rm = TRUE),
    min_observed_sigma
  )
  global_var_gap <- max(
    stats::var(h1_data$gap_logit, na.rm = TRUE),
    min_observed_sigma
  )
  global_cov <- tryCatch(
    stats::cov(cbind(score_logit = h1_data$score_logit, gap_logit = h1_data$gap_logit)),
    error = function(e) {
      warning("Covariance estimation failed (likely too few observations). Using diagonal fallback.")
      matrix(c(global_var_score, 0, 0, global_var_gap), 2, 2,
        dimnames = list(c("score_logit", "gap_logit"), c("score_logit", "gap_logit"))
      )
    }
  )
  if (any(!is.finite(global_cov))) {
    warning("Non-finite values in covariance matrix. Using diagonal fallback.")
    global_cov <- matrix(c(global_var_score, 0, 0, global_var_gap), 2, 2,
      dimnames = list(c("score_logit", "gap_logit"), c("score_logit", "gap_logit"))
    )
  }
  diag(global_cov) <- pmax(diag(global_cov), min_observed_sigma)

  # ---- OPTIONAL lme4 HIERARCHY ----------------------------------------------
  lmer_mu_score <- NULL
  lmer_mu_gap <- NULL
  aic_score <- NA_real_

  # sort(): .generalize_ranks() renames rank columns IN PLACE, so `train_df`'s
  # own column order is rank_system's own coarse-to-fine order -- i.e.
  # rank_code_c, rank_code_b, rank_code_a for c("family", "genus", "species").
  # Every use of `code_cols` below assumes the OPPOSITE (finest first), so that
  # `code_cols[-1L]` means "every rank above the finest" and `code_cols[-1L][1]`
  # means the second-finest rank (genus). Without the sort, `code_cols[-1L]`
  # dropped the COARSEST rank and wrongly included the finest one -- fitting
  # `(1 | genus) + (1 | species)` instead of the intended
  # `(1 | genus) + (1 | family)`, and (for any rank_system that is not exactly
  # three levels) reading the wrong column as "genus" when counting genera with
  # congener data. Sorting is safe because the codes are assigned by position
  # (a = finest, b = second-finest, ...), so alphabetical order IS fine-to-coarse
  # order.
  code_cols <- sort(names(train_df)[grepl("^rank_code_[a-z]$", names(train_df))])

  # Early exit: lme4 hierarchy is uninformative with too few species
  if (use_hierarchy && n_species < 10L) {
    message(sprintf(
      "Skipping lme4 hierarchy: only %d species (need >= 10).",
      n_species
    ))
    use_hierarchy <- FALSE
  }

  if (use_hierarchy && length(code_cols) >= 2L &&
    requireNamespace("lme4", quietly = TRUE)) {
    # Random intercepts for each rank level above species (code_b, code_c, ...)
    random_terms <- paste0("(1 | ", code_cols[-1L], ")", collapse = " + ")
    formula_score <- stats::as.formula(
      sprintf("score_logit ~ 1 + %s", random_terms)
    )
    formula_gap <- stats::as.formula(
      sprintf("gap_logit ~ 1 + %s", random_terms)
    )
    tryCatch(
      {
        fit_score <- lme4::lmer(formula_score,
          data = h1_data,
          control = lme4::lmerControl(optimizer = "bobyqa")
        )
        fit_gap <- lme4::lmer(formula_gap,
          data = h1_data,
          control = lme4::lmerControl(optimizer = "bobyqa")
        )
        lmer_mu_score <- lme4::fixef(fit_score)[["(Intercept)"]]
        lmer_mu_gap <- lme4::fixef(fit_gap)[["(Intercept)"]]
        aic_score <- stats::AIC(fit_score)
      },
      error = function(e) {
        message(sprintf(
          "lme4 fit failed (%s) -- falling back to global mean",
          conditionMessage(e)
        ))
      }
    )
  }

  mu_score_global <- if (!is.null(lmer_mu_score)) lmer_mu_score else global_mu_score
  mu_gap_global <- if (!is.null(lmer_mu_gap)) lmer_mu_gap else global_mu_gap

  # ---- PER-SPECIES LOOKUP WITH SHRINKAGE ------------------------------------
  message("Fitting per-species parameters with Empirical Bayes shrinkage...")
  species_params <- h1_data |>
    dplyr::group_by(rank_code_a) |>
    dplyr::summarise(
      n_obs_species = dplyr::n(),
      score_logit_mean = mean(score_logit, na.rm = TRUE),
      gap_logit_mean = mean(gap_logit, na.rm = TRUE),
      score_logit_var = max(stats::var(score_logit, na.rm = TRUE),
        min_observed_sigma,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      # Empirical Bayes shrinkage: w = N / (N + prior_weight).
      # James-Stein / Efron-Morris (1973) shrinkage estimator for Normal means.
      # prior_weight is the "equivalent sample size" of the prior: with
      # N = prior_weight observations, species and global means get equal weight.
      w = n_obs_species / (n_obs_species + prior_weight),
      # Variance shrinkage via linear combination is an approximation to the
      # inverse-chi-squared posterior. Adequate for typical barcode reference
      # sizes (3-20 sequences per species).
      #
      # shrunk_sigma stores the shrunk VARIANCE itself, with no sqrt() applied
      # -- consistent with `global_var_score`/`H1_Sigma` (always true
      # variances) and with every downstream consumer's own expectation: the
      # species floor comparison against `H1_Sigma` (a true covariance
      # matrix), the outlier chi-squared test, `dnorm(sd = sqrt(...))`, and
      # `dmvnorm(sigma = ...)` all treat this slot as a VARIANCE and apply
      # their own sqrt() (or use it directly as a covariance diagonal entry)
      # on top. Storing an SD-shaped number here instead would be evaluated
      # against a variance equal to the FOURTH root of the intended shrunk
      # variance -- systematically tighter (overconfident) than the training
      # data actually supports, and the distortion is larger the smaller the
      # natural scale of the variance (a ~3-6x effect at the ~0.01-0.1 scale
      # `"sqrt_mismatch"` variances take, versus ~15-25% at the ~1.5-2.5 scale
      # `"logit"` variances take).
      shrunk_sigma = w * score_logit_var + (1 - w) * global_var_score
    )

  # ---- MEAN SHRINKAGE WEIGHTS -----------------------------------------
  # "fixed": the original w = N / (N + prior_weight) for both dimensions.
  # "empirical_bayes": the normal-normal EB weight w_i = tau^2 / (tau^2 +
  # sigma^2 / n_i), with tau^2 (the real between-species variance of the
  # means) estimated by method of moments from the species means themselves,
  # separately for score and gap. When the species means spread no more than
  # their own sampling noise, tau^2 -> 0 and every species collapses to the
  # global mean; when they carry real structure, well-referenced species keep
  # more of their own mean. A weighted average between two finite means can
  # never leave the interval between them, so this cannot produce an absurd
  # value. The anchor pseudo-species is excluded from the tau^2 estimate (its
  # mean is the perfect score by construction). Variance shrinkage
  # (shrunk_sigma) stays on the fixed weight, unchanged.
  sp_real <- species_params$rank_code_a != "ANCHOR_PERFECT"
  tau2_score <- NA_real_
  tau2_gap <- NA_real_
  if (shrinkage == "empirical_bayes" && sum(sp_real) >= 3L) {
    .eb_w <- function(means, n, s2) {
      tau2 <- max(0, stats::var(means[sp_real], na.rm = TRUE) - mean(s2 / n[sp_real]))
      list(tau2 = tau2, w = tau2 / (tau2 + s2 / n))
    }
    es <- .eb_w(species_params$score_logit_mean, species_params$n_obs_species, global_var_score)
    eg <- .eb_w(species_params$gap_logit_mean, species_params$n_obs_species, global_var_gap)
    species_params$w_score <- es$w
    species_params$w_gap <- eg$w
    tau2_score <- es$tau2
    tau2_gap <- eg$tau2
    message(sprintf(
      paste0(
        "Empirical Bayes mean shrinkage: tau/sigma = %.2f (score), %.2f (gap); ",
        "species weight on own mean %.2f-%.2f (score), %.2f-%.2f (gap)."
      ),
      sqrt(tau2_score / global_var_score), sqrt(tau2_gap / global_var_gap),
      min(es$w[sp_real]), max(es$w[sp_real]), min(eg$w[sp_real]), max(eg$w[sp_real])
    ))
  } else {
    if (shrinkage == "empirical_bayes") {
      message("Empirical Bayes mean shrinkage needs >= 3 species; using the fixed prior_weight shrinkage.")
      shrinkage <- "fixed"
    }
    species_params$w_score <- species_params$w
    species_params$w_gap <- species_params$w
  }
  species_params <- dplyr::mutate(
    species_params,
    shrunk_mu_score = w_score * score_logit_mean + (1 - w_score) * mu_score_global,
    shrunk_mu_gap = w_gap * gap_logit_mean + (1 - w_gap) * mu_gap_global
  )

  # Remove anchor pseudo-species from lookup
  species_params <- dplyr::filter(
    species_params,
    rank_code_a != "ANCHOR_PERFECT"
  )

  H1_Lookup <- tibble::tibble(
    lookup_key     = species_params$rank_code_a,
    rank           = rank_system[length(rank_system)],
    mu_score       = species_params$shrunk_mu_score,
    mu_gap         = species_params$shrunk_mu_gap,
    sigma_score    = species_params$shrunk_sigma,
    n_obs_species  = species_params$n_obs_species,
    shrink_w_score = species_params$w_score,
    shrink_w_gap   = species_params$w_gap
  )

  # ---- H2 / H3 PARAMETERS ---------------------------------------------------
  # H2 delta AND variance are estimated from real CONGENER comparisons
  # (max_congener_score: same-genus, different-species matches) wherever
  # possible -- both the pooled default and the per-genus shrinkage below use
  # this same, more specific population, rather than max_foreign_score
  # (matches to ANY other species in ANY genus -- a broader, noisier
  # population): a genus with NO congener data of its own would otherwise
  # fall back to a variance estimated from a subtly different, less relevant
  # reference population than genera that DID have local data. Confirmed
  # empirically to matter: the congener-only pooled variance is 5.91 on real
  # 12S data, versus 9.58 for a foreign-sourced pooled variance.
  # H3 delta = H2 delta + 2.0 (one additional rank step away, unscaled here --
  # see note at H3's own definition below for why this offset itself still
  # needs a transform-aware equivalent).
  # Both sigma slots are 2x2 matrices for compatibility with dmvnorm.
  unit_ratio <- .transform_unit_ratio(score_transform)

  # Default H2 delta: 3 logit units ~ 95% vs 50% on the probability scale (or
  # the transform_unit_ratio-rescaled equivalent) -- a reasonable default for
  # typical barcode markers (COI, 12S) before any real congener data is seen.
  # Marker-specific tuning is handled automatically when sufficient congener
  # data exists (see empirical override below).
  h2_delta_val <- 3.0 * unit_ratio
  h2_var <- 1.0 * unit_ratio^2 # default before empirical override
  H2_Lookup <- NULL
  n_h2_pooled <- NA_integer_ # sample size behind h2_delta_val, for SE-of-delta use at inference
  noise_floor_congener <- .transform_p(0.007, score_transform, logit_epsilon)

  if (nrow(h1_data) > 5L && "max_congener_score" %in% names(train_df)) {
    h2_source_all <- train_df[train_df$rank_category == "1_Known_Species", ]

    # Pooled default population: real congener comparisons only, filtered the
    # same way the old max_foreign_score pool was (drop extreme low-identity
    # outliers below the ~0.7% noise floor) so this remains comparable in
    # spirit to the previous default.
    congener_keep <- !is.na(h2_source_all$max_congener_score) &
      h2_source_all$max_congener_score > noise_floor_congener
    congener_df <- h2_source_all[congener_keep, , drop = FALSE]
    congener_pool <- congener_df$max_congener_score

    if (length(congener_pool) > 2L) {
      n_h2_pooled <- length(congener_pool)

      # ---- OPTIONAL lme4 HIERARCHY FOR THE POOLED CONGENER MEAN -------------
      # Mirrors the H1_Global_Mu hierarchy fit above, for the identical reason:
      # a naive row-weighted mean(congener_pool) is dominated by whichever
      # genus contributes the most reference sequences to this pool. Confirmed
      # as a real, measurable (not hypothetical) bias on real 12S data:
      # Sebastes is only 7% of congener_pool rows (the per-sequence "best
      # congener match" collapse above already dilutes its much larger ~31%
      # share of raw pairwise comparisons), but its congeners are so close to
      # indistinguishable (its own genus-specific delta hits the 0.5-unit
      # floor) that including it row-weighted still pulls the pooled mean
      # toward "congeners are more competitive than a typical genus" by
      # ~8-9% relative to a genus-equal-weighted estimate. A random-intercept
      # model absorbs this the same way it already does for H1_Global_Mu --
      # the fixed intercept estimates the population-average GENUS mean, not
      # the row-weighted pooled mean. Falls back to the naive pooled mean
      # under the same conditions H1's own hierarchy fit already falls back
      # under (use_hierarchy = FALSE, too few rank levels, lme4 unavailable,
      # too few genera, or non-convergence) -- same graceful-degradation
      # contract as H1, never a hard requirement.
      lmer_h2_mean <- NULL
      if (use_hierarchy && length(code_cols) >= 2L &&
        requireNamespace("lme4", quietly = TRUE)) {
        genus_col_h2 <- code_cols[-1L][1]
        n_genera_h2 <- length(unique(congener_df[[genus_col_h2]]))
        if (n_genera_h2 >= 10L) {
          random_terms_h2 <- paste0("(1 | ", code_cols[-1L], ")", collapse = " + ")
          formula_h2 <- stats::as.formula(
            sprintf("max_congener_score ~ 1 + %s", random_terms_h2)
          )
          tryCatch(
            {
              fit_h2 <- lme4::lmer(formula_h2,
                data = congener_df,
                control = lme4::lmerControl(optimizer = "bobyqa")
              )
              lmer_h2_mean <- lme4::fixef(fit_h2)[["(Intercept)"]]
            },
            error = function(e) {
              message(sprintf(
                "lme4 fit failed for pooled H2 delta (%s) -- falling back to row-weighted mean",
                conditionMessage(e)
              ))
            }
          )
        } else {
          message(sprintf(
            "Skipping lme4 hierarchy for pooled H2 delta: only %d genera with congener data (need >= 10).",
            n_genera_h2
          ))
        }
      }
      congener_pool_mean <- if (!is.null(lmer_h2_mean)) {
        lmer_h2_mean
      } else {
        mean(congener_pool, na.rm = TRUE)
      }

      # Minimum H1-H2 separation ensures unreferenced-species hypothesis is
      # always distinguishable from known-species hypothesis (rescaled from
      # the original 0.5-logit-unit floor -- an ad hoc choice to begin with,
      # kept proportionally consistent across transforms via unit_ratio
      # rather than invented fresh per scale).
      h2_delta_val <- max(0.5 * unit_ratio, mu_score_global - congener_pool_mean)
      # Minimum H2 variance (rescaled from the original 0.1-logit-unit^2
      # floor) prevents degenerate zero-variance estimates when few congener
      # matches exist. Left row-weighted/naive, matching H1's own
      # global_var_score above -- the hierarchy fit only ever corrects the
      # MEAN (both here and for H1), not the variance.
      h2_var <- max(stats::var(congener_pool, na.rm = TRUE), 0.1 * unit_ratio^2)

      # ---- PER-GENUS DELTA + VARIANCE SHRINKAGE (Empirical Bayes, same form
      # as H1) ----------------------------------------------------------
      # h2_delta_val/h2_var above pool cross-species divergence across every
      # genus in the training set, so a genus with unusually tight
      # (cryptic-like) or unusually loose congeneric divergence gets the
      # exact same constants as every other genus -- the model has no way to
      # tell them apart. Where a genus has real congener pairs in the
      # reference (max_congener_score -- NA when the genus has no second
      # referenced species at all), shrink a genus-specific delta AND
      # variance toward the pooled values with the identical
      # w = n / (n + prior_weight) form used for H1 species means above.
      # Genera with no congener data (monotypic in the reference database,
      # regardless of how many species the genus has in nature) simply get
      # no lookup row and fall back to the pooled defaults unchanged -- there
      # is no local information to borrow, and none is invented.
      #
      # Genus-specific variance matters directionally, not just in
      # magnitude: on the raw match-proportion scale, a tight genus (species
      # hard to tell apart, e.g. Sardinops: mean congener similarity 99.9%)
      # has ~0 congener variance, while a loose genus (e.g. Symphurus: mean
      # 90.5%) has real, much larger variance -- confirmed on real 12S
      # congener data (Pearson r = -0.55 between per-genus mean similarity
      # and variance). This is exactly why H2/H3 rely on the score_transform
      # choice above too: under plain logit, this relationship reverses sign
      # (genuinely tight genera can appear MORE variable), an artifact of
      # logit's diverging derivative near p=1 where nearly all real barcode
      # matches sit.
      if ("rank_code_b" %in% names(h2_source_all)) {
        genus_h2 <- h2_source_all |>
          dplyr::filter(!is.na(rank_code_b), !is.na(max_congener_score)) |>
          dplyr::group_by(rank_code_b) |>
          dplyr::summarise(
            n_pairs    = dplyr::n(),
            mean_cong  = mean(max_congener_score, na.rm = TRUE),
            var_cong   = stats::var(max_congener_score, na.rm = TRUE),
            .groups    = "drop"
          ) |>
          dplyr::mutate(
            delta_emp = mu_score_global - mean_cong,
            w = n_pairs / (n_pairs + prior_weight),
            delta_shrunk = pmax(0.5 * unit_ratio, w * delta_emp + (1 - w) * h2_delta_val),
            # var_cong is NA for genera with exactly 1 congener pair (no
            # within-genus variance to estimate) -- shrinkage then reduces to
            # the pooled value entirely (w * NA would propagate NA, so treat
            # the local term as absent rather than undefined).
            var_shrunk = ifelse(
              is.na(var_cong),
              h2_var,
              w * var_cong + (1 - w) * h2_var
            )
          )
        if (nrow(genus_h2) > 0L) {
          H2_Lookup <- tibble::tibble(
            genus        = genus_h2$rank_code_b,
            n_pairs      = genus_h2$n_pairs,
            delta_shrunk = genus_h2$delta_shrunk,
            var_shrunk   = genus_h2$var_shrunk
          )
        }
      }
    }
  }

  # ---- H2/H3 GAP, MEASURED --------------------------------------------------
  # The gap feature under H2 (H3) is measured from references with their own
  # species (genus) dropped -- see STEP 3D in .prep_training_data(). With fewer
  # than 10 draws the earlier assumption (mean 0, unit variance) is kept and
  # Stats$h2_gap_source / h3_gap_source say so.
  .gap_fit <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) >= 10L) {
      list(mean = mean(x), var = max(stats::var(x), 0.1 * unit_ratio^2),
        n = length(x), source = "measured")
    } else {
      list(mean = 0, var = 1.0 * unit_ratio^2, n = length(x), source = "assumed")
    }
  }
  known <- train_df[train_df$rank_category == "1_Known_Species", , drop = FALSE]
  h2_gap <- .gap_fit(if ("h2_gap_obs" %in% names(known)) known$h2_gap_obs else numeric(0))
  h3_gap <- .gap_fit(if ("h3_gap_obs" %in% names(known)) known$h3_gap_obs else numeric(0))
  # A gap needs each reference's runner-up partner SPECIES. A thinned pair
  # table (build_sequence_matrix(pair_retention =)) keeps it only for some
  # strata: "best_per_partner" keeps every congener species and the best of
  # each other family, which recovers the H2 runner-up exactly but not the H3
  # one; "best2_per_partner" keeps the top two species of each out-of-genus
  # family as well, which recovers the H3 runner-up too, because it is either
  # a second species of the reference's own family or another family's best;
  # "best_per_class" keeps neither. Where it is not exact the earlier
  # assumption is kept, so a thinned table trains the same model as "all"
  # wherever it can.
  retention <- attr(raw_df, "pair_retention")$policy %||% "all"
  .assumed <- function(why) list(mean = 0, var = 1.0 * unit_ratio^2, n = 0L, source = why)
  h3_exact <- c("all", "best2_per_partner")
  if (retention == "best_per_class") h2_gap <- .assumed("assumed (pair_retention = best_per_class)")
  if (!retention %in% h3_exact) h3_gap <- .assumed(sprintf("assumed (pair_retention = %s)", retention))

  # ---- IDENTICAL-BARCODE CONGENERS ------------------------------------------
  # Some congeners share an identical barcode; a query from such an unsequenced
  # congener scores against the anchor like a conspecific, which a single
  # shifted Gaussian cannot represent. q_identical is the share of species
  # (with congener data) whose references mostly have an identical congener
  # (best congener score at >= 99.9 percent identity). Counting species, not
  # references, keeps one mislabelled accession from setting it. Per genus it
  # is shrunk toward the pooled share with prior_weight pseudo-species.
  q_identical <- 0
  q_lookup <- NULL
  if ("max_congener_score" %in% names(known) && "rank_code_b" %in% names(known)) {
    ident_thr <- .transform_p(0.999, score_transform, logit_epsilon)
    kc <- known[!is.na(known$max_congener_score), , drop = FALSE]
    if (nrow(kc) > 0L) {
      sp <- kc |>
        dplyr::group_by(genus = .data[["rank_code_b"]], species = .data[["rank_code_a"]]) |>
        dplyr::summarise(ident = mean(max_congener_score >= ident_thr) >= 0.5, .groups = "drop")
      q_identical <- mean(sp$ident)
      q_lookup <- sp |>
        dplyr::group_by(genus) |>
        dplyr::summarise(
          n_species_cong = dplyr::n(),
          q_identical = (sum(ident) + prior_weight * q_identical) / (dplyr::n() + prior_weight),
          .groups = "drop"
        )
    }
  }
  if (!is.null(H2_Lookup) && !is.null(q_lookup)) {
    H2_Lookup$q_identical <- q_lookup$q_identical[match(H2_Lookup$genus, q_lookup$genus)]
    H2_Lookup$q_identical[is.na(H2_Lookup$q_identical)] <- q_identical
  }

  h2_sigma_mat <- matrix(c(h2_var, 0, 0, h2_gap$var), ncol = 2L)
  rownames(h2_sigma_mat) <- colnames(h2_sigma_mat) <- c("score_logit", "gap_logit")
  H2 <- list(delta = h2_delta_val, sigma = h2_sigma_mat, gap_mean = h2_gap$mean,
    q_identical = q_identical)

  # ---- H3: MEASURED FROM CONFAMILIAL PAIRS -----------------------------------
  # H3 is "the source is an unsequenced genus of the anchor's family". Its
  # score distribution is measured the way H2's is: from each reference's best
  # match to a species of ANOTHER genus in the SAME family
  # (max_confamilial_score). The mean is family-equal-weighted (mean of family
  # means) so one heavily sequenced family cannot set it. The H3 shift is kept
  # at least as large as the pooled H2 shift, so the rings stay nested (an
  # unsequenced genus is never assumed to match better than an unsequenced
  # congener). When fewer than 3 families supply confamilial matches, the
  # earlier rule (H2 shift + 2.0 transform units, unit variance) is used and
  # Stats$h3_source says so. As at inference, the shift is applied on top of
  # whichever H2 shift is selected for the anchor's genus.
  h3_delta_val <- h2_delta_val + 2.0 * unit_ratio
  h3_var <- 1.0 * unit_ratio^2
  h3_source <- "heuristic"
  n_h3_pooled <- NA_integer_
  n_h3_families <- NA_integer_
  h3_share_near_floor <- NA_real_
  if ("max_confamilial_score" %in% names(train_df)) {
    fam_col <- if ("rank_code_c" %in% names(train_df)) "rank_code_c" else NULL
    h3_src <- train_df[train_df$rank_category == "1_Known_Species" &
      !is.na(train_df$max_confamilial_score) &
      train_df$max_confamilial_score > noise_floor_congener, , drop = FALSE]
    fam_ids <- if (!is.null(fam_col)) h3_src[[fam_col]] else rep("all", nrow(h3_src))
    n_fam <- length(unique(fam_ids[!is.na(fam_ids)]))
    if (nrow(h3_src) > 2L && n_fam >= 3L) {
      fam_means <- tapply(h3_src$max_confamilial_score, fam_ids, mean, na.rm = TRUE)
      confam_mean <- mean(fam_means, na.rm = TRUE)
      h3_delta_val <- max(h2_delta_val, mu_score_global - confam_mean)
      # Variance on the same family-equal weights as the mean (law of total
      # variance: mean within-family variance + variance of family means), so
      # a heavily sequenced family can set neither the centre nor the spread.
      fam_within <- tapply(h3_src$max_confamilial_score, fam_ids, function(v) {
        v <- v[!is.na(v)]
        if (length(v) > 1L) mean((v - mean(v))^2) else 0
      })
      h3_var_fe <- mean(fam_within, na.rm = TRUE) +
        mean((fam_means - confam_mean)^2, na.rm = TRUE)
      h3_var <- max(h3_var_fe, 0.1 * unit_ratio^2)
      h3_source <- "measured"
      n_h3_pooled <- nrow(h3_src)
      n_h3_families <- n_fam
      # Reference pairs below the matrix builder's identity floor are never
      # stored, so a confamilial match that poor cannot be observed. Report how
      # much of the pool sits near the lowest observed value as a check on that
      # censoring.
      lo <- min(h3_src$max_confamilial_score, na.rm = TRUE)
      span <- diff(range(h3_src$max_confamilial_score, na.rm = TRUE))
      h3_share_near_floor <- mean(h3_src$max_confamilial_score <= lo + 0.05 * span)
    }
  }
  h3_sigma_mat <- matrix(c(h3_var, 0, 0, h3_gap$var), ncol = 2L)
  rownames(h3_sigma_mat) <- colnames(h3_sigma_mat) <- c("score_logit", "gap_logit")
  H3 <- list(delta = h3_delta_val, sigma = h3_sigma_mat, gap_mean = h3_gap$mean)

  # ---- OUTER RINGS: MEASURED THE SAME WAY AS H3 -----------------------------
  # One ring per rank coarser than family that the rank_system carries (order
  # -> "an unsequenced family of this order", class -> "an unsequenced order
  # of this class", phylum -> "an unsequenced class of this phylum", ...),
  # typed unreferenced_<the rank one finer>, from each reference's best match
  # to another group one rank finer inside the same group
  # (max_ring_<code>_score). Group-equal weighted mean and variance; each
  # ring's shift is at least the previous ring's, so the rings stay nested.
  # The data decide which rings exist: a ring with fewer than 3 groups
  # supplying matches is not built (e.g. a kingdom ring when every reference
  # shares one kingdom). Gap: the earlier assumption (mean 0, unit variance).
  Rings <- list()
  prev_delta <- h3_delta_val
  ring_codes <- if (length(rank_system) >= 4L) letters[4:length(rank_system)] else character(0)
  for (L in ring_codes) {
    vcol <- paste0("max_ring_", L, "_score")
    gcol <- paste0("rank_code_", L)
    if (!vcol %in% names(train_df) || !gcol %in% names(train_df)) next
    src <- train_df[train_df$rank_category == "1_Known_Species" &
      !is.na(train_df[[vcol]]) & train_df[[vcol]] > noise_floor_congener, , drop = FALSE]
    grp <- src[[gcol]]
    n_grp <- length(unique(grp[!is.na(grp)]))
    if (nrow(src) < 3L || n_grp < 3L) next
    g_means <- tapply(src[[vcol]], grp, mean, na.rm = TRUE)
    r_mean <- mean(g_means, na.rm = TRUE)
    g_within <- tapply(src[[vcol]], grp, function(v) {
      v <- v[!is.na(v)]
      if (length(v) > 1L) mean((v - mean(v))^2) else 0
    })
    r_var <- max(mean(g_within, na.rm = TRUE) + mean((g_means - r_mean)^2, na.rm = TRUE),
      0.1 * unit_ratio^2)
    r_delta <- max(prev_delta, mu_score_global - r_mean)
    rk <- rank_system[length(rank_system) - match(L, letters) + 1L]
    child_rk <- rank_system[length(rank_system) - match(L, letters) + 2L]
    r_sigma <- matrix(c(r_var, 0, 0, 1.0 * unit_ratio^2), ncol = 2L)
    rownames(r_sigma) <- colnames(r_sigma) <- c("score_logit", "gap_logit")
    Rings[[rk]] <- list(
      rank = rk, hypothesis_type = paste0("unreferenced_", child_rk), delta = r_delta,
      sigma = r_sigma, n = nrow(src), n_groups = n_grp
    )
    prev_delta <- r_delta
  }

  # ---- NON-MONOTONICITY / MONOTONE-LIKELIHOOD-RATIO DIAGNOSTIC --------------
  # This check exists because the fitted score->likelihood relationship can
  # peak at an intermediate score rather than at a perfect (100%) match --
  # see this function's own "Non-monotonic score->likelihood shape" @section
  # below for the full analysis and why a peaked-below-the-ceiling H1
  # DENSITY is expected and not itself a problem. What DOES matter for a
  # Bayesian classifier is whether the H1-vs-H2 LIKELIHOOD RATIO stays
  # monotone (a better score is never weaker evidence for the known-species
  # hypothesis than a worse one) -- checked here directly rather than
  # assumed, per-species, at the transformed value of a perfect match. Uses
  # the SAME inference-time sigma floor evaluate_likelihoods() applies
  # (max(sigma_species, global_sigma)) -- checking the raw, unfloored
  # sigma_score would overstate how severe any violation actually is at
  # inference time.
  species_genus <- if ("rank_code_b" %in% names(h1_data)) {
    stats::setNames(h1_data$rank_code_b, h1_data$rank_code_a)
  } else {
    NULL
  }
  mlr_check <- .check_score_ratio_monotonicity(
    H1_Lookup       = H1_Lookup,
    global_sigma1   = global_cov[1L, 1L],
    H2              = H2,
    H2_Lookup       = H2_Lookup,
    species_genus   = species_genus,
    score_transform = score_transform,
    logit_epsilon   = logit_epsilon
  )
  if (length(mlr_check$violations) > 0L) {
    warning(sprintf(paste0(
      "%d of %d species have a non-monotone H1-vs-H2 likelihood ratio at a perfect ",
      "match: this species' own fitted score distribution is wide enough, relative to ",
      "its genus's H2 (missing-species) distribution, that a literal 100%% identity ",
      "match would be RELATIVELY WEAKER evidence for the known-species hypothesis than ",
      "a slightly lower score would be. Affected species are in model_params$Stats$",
      "mlr_violations. This does not necessarily make any single likelihood value ",
      "wrong, but the 'more identity is always at least as much evidence' property does ",
      "not hold for these species and is worth inspecting directly (e.g. via ",
      "interpret_model()). This describes the unclamped density: ",
      "evaluate_likelihoods(h1_clamp = TRUE), the default, holds H1 flat above each ",
      "species' mean."
    ), length(mlr_check$violations), nrow(H1_Lookup)), call. = FALSE)
  }
  if (isTRUE(mlr_check$max_z > 2)) {
    warning(sprintf(paste0(
      "Species '%s' has its fitted score mean %.2f SD (floored sigma) away from a ",
      "perfect match -- the H1 density has already substantially decayed by the time a ",
      "query reaches 100%% identity for this species. A small gap here is expected and ",
      "harmless (real production models typically run well under 1 SD); a value this ",
      "large is worth checking against score_transform (\"logit\" is the more fragile ",
      "of the two -- see this function's \"Non-monotonic score->likelihood shape\" ",
      "@section) and against how many reference sequences this species has. ",
      "evaluate_likelihoods(h1_clamp = TRUE), the default, does not let H1 decay ",
      "above the mean, but a mean this far from a perfect match still deserves a look."
    ), mlr_check$max_z_species, mlr_check$max_z), call. = FALSE)
  }

  message(sprintf(
    "Model trained: %d species, %d singletons. Global mu_score=%.2f, mu_gap=%.2f",
    n_species, n_singletons, mu_score_global, mu_gap_global
  ))

  model <- structure(
    list(
      H1_Lookup = H1_Lookup,
      H1_Global_Mu = c(score_logit = mu_score_global, gap_logit = mu_gap_global),
      H1_Sigma = global_cov,
      H2 = H2,
      H3 = H3,
      H2_Lookup = H2_Lookup,
      Rings = Rings,
      Confusion_Risk_Curves = confusion_risk_curves,
      Score_Transform = score_transform,
      Rank_System = rank_system,
      Stats = list(
        AIC_Score = aic_score,
        n_species = n_species,
        n_singletons = n_singletons,
        n_anchors = n_anchors,
        n_h1_pooled = sum(species_params$n_obs_species),
        n_h2_pooled = n_h2_pooled,
        h3_source = h3_source,
        h2_gap_source = h2_gap$source, n_h2_gap = h2_gap$n,
        h3_gap_source = h3_gap$source, n_h3_gap = h3_gap$n,
        q_identical = q_identical,
        n_h3_pooled = n_h3_pooled,
        n_h3_families = n_h3_families,
        h3_share_near_floor = h3_share_near_floor,
        prior_weight = prior_weight,
        shrinkage = shrinkage,
        tau2_score = tau2_score,
        tau2_gap = tau2_gap,
        min_pair_coverage = if (floor_applied) min_pair_coverage else NA_real_,
        n_self_fallback = n_self_fallback,
        n_foreign_unqualified = n_foreign_unqualified,
        mlr_violations = mlr_check$violations,
        max_ceiling_z = mlr_check$max_z,
        max_ceiling_z_species = mlr_check$max_z_species,
        h1_bimodality = h1_bimodality
      )
    ),
    class = "taxa_model_params"
  )
  # Only classifier tables carry the mark (sequence models are unchanged); it is
  # what evaluate_likelihoods(confusion_profile = TRUE) requires.
  if (is_classifier) model$Evidence_Type <- "classifier"
  if (expected_confusion == "phylogeny_or_profile") {
    model$Confusion_Lookup <- if (is.null(confusion_lookup)) TaxaMatch::as_confusion_pairs(
      data.frame(taxon_a = character(0), taxon_b = character(0)), source = "measured"
    ) else confusion_lookup
  }
  attr(model, "reference_consistency") <- ref_consistency
  model
}

#' Check H1-vs-H2 log-likelihood-ratio monotonicity at a perfect match
#'
#' For each species, checks whether the H1 (known-species) density remains at
#' least as strong, relative to its genus's H2 (missing-species) alternative,
#' as the score improves all the way to a perfect match -- the
#' monotone-likelihood-ratio (MLR) property that actually matters for a
#' Bayesian classifier, as distinct from whether the H1 density's own PEAK
#' sits at the ceiling (it need not -- see train_likelihood_model()'s
#' "Non-monotonic score->likelihood shape" @section). For two univariate
#' normals sharing an evaluation point x, `log(f1(x)/f2(x))` has derivative
#' `(mu1 - x)/sigma1 + (x - mu2)/sigma2`; evaluated at the transformed value
#' of a perfect match, a positive value means the ratio is still increasing
#' there (a better score at the ceiling is still relatively stronger evidence
#' for H1), a negative value means it has already turned over.
#'
#' @param H1_Lookup Data frame with `lookup_key`, `mu_score`, `sigma_score`.
#' @param global_sigma1 Numeric. Global H1 score variance, used as the same
#'   inference-time floor `evaluate_likelihoods()` applies to `sigma_score`.
#' @param H2 List with `delta` (pooled) and `sigma` (2x2, `[1,1]` used).
#' @param H2_Lookup Data frame with `genus`, `delta_shrunk`, `var_shrunk`, or
#'   `NULL` if no genus had a real congener pair.
#' @param species_genus Named character vector (species -> genus), or `NULL`
#'   if the training data had no genus-level rank column.
#' @param score_transform,logit_epsilon Passed to `.transform_p()` to compute
#'   the transformed value of a perfect (100%) match.
#'
#' @return List with `violations` (character vector of species names whose
#'   ratio turns over before the ceiling), `max_z` (largest per-species
#'   distance, in floored SDs, from `mu_score` to the perfect-match point),
#'   and `max_z_species` (the species attaining it).
#' @noRd
.check_score_ratio_monotonicity <- function(H1_Lookup, global_sigma1, H2, H2_Lookup,
                                            species_genus, score_transform,
                                            logit_epsilon) {
  if (nrow(H1_Lookup) == 0L) {
    return(list(violations = character(0), max_z = NA_real_, max_z_species = NA_character_))
  }

  perfect_x <- .transform_p(1, score_transform, logit_epsilon)

  mu1 <- H1_Lookup$mu_score
  sigma1 <- pmax(H1_Lookup$sigma_score, global_sigma1)
  genus <- if (!is.null(species_genus)) {
    unname(species_genus[H1_Lookup$lookup_key])
  } else {
    rep(NA_character_, nrow(H1_Lookup))
  }

  h2_delta <- rep(H2$delta, nrow(H1_Lookup))
  h2_var <- rep(H2$sigma[1L, 1L], nrow(H1_Lookup))
  if (!is.null(H2_Lookup) && nrow(H2_Lookup) > 0L) {
    m <- match(genus, H2_Lookup$genus)
    has_local <- !is.na(m)
    h2_delta[has_local] <- H2_Lookup$delta_shrunk[m[has_local]]
    h2_var[has_local] <- H2_Lookup$var_shrunk[m[has_local]]
  }
  mu2 <- mu1 - h2_delta

  slope_at_ceiling <- (mu1 - perfect_x) / sigma1 + (perfect_x - mu2) / h2_var
  z_at_ceiling <- (perfect_x - mu1) / sqrt(sigma1)

  violated <- !is.na(slope_at_ceiling) & slope_at_ceiling < 0
  best_i <- if (all(is.na(z_at_ceiling))) NA_integer_ else which.max(z_at_ceiling)

  list(
    violations    = H1_Lookup$lookup_key[violated],
    max_z         = if (is.na(best_i)) NA_real_ else z_at_ceiling[best_i],
    max_z_species = if (is.na(best_i)) NA_character_ else H1_Lookup$lookup_key[best_i]
  )
}

#' Assign Habitat to Points Using Biological Consensus
#'
#' Infers the habitat of each sampling point from the weighted habitat
#' affinities of the species present there. Each species contributes its
#' habitat weight vector (produced by \code{\link{parse_hierarchical_habitat_response}})
#' to a per-point sum; the habitat with the highest summed weight is assigned,
#' provided it meets a minimum consensus threshold.
#'
#' This is a fallback method for when spatial polygon layers are unavailable.
#'
#' @param occurrence_data A dataframe of occurrence records. Must contain columns named
#'   by \code{point_id_col} and \code{taxon_col}.
#' @param habitats_df A dataframe giving habitat weights for each species.
#'   Must contain a column named by \code{taxon_col}, one numeric column per
#'   habitat in the scheme, and optionally \code{Other_weight} and
#'   \code{habitat_best_guess}. Produced by
#'   \code{\link{parse_hierarchical_habitat_response}}.
#' @param habitat_cols Character vector naming the habitat weight columns in
#'   \code{habitats_df}. If \code{NULL} (default), all numeric columns other
#'   than \code{taxon_col} are used. Supply explicitly when the dataframe
#'   contains non-habitat numeric columns. \code{"Other_weight"} is always
#'   treated as a valid habitat column and propagated to \code{main_habitat}
#'   when it wins the consensus vote.
#' @param point_id_col Character. Name of the point identifier column in
#'   \code{occurrence_data}. Default \code{"point_id"}.
#' @param taxon_col Character. Name of the taxon name column in both
#'   \code{occurrence_data} and \code{habitats_df}. Default \code{"taxon_name"}.
#' @param weight_by_abundance Logical. If \code{FALSE} (default), each species
#'   contributes equally to the point score regardless of how many occurrence
#'   records it has at that point. If \code{TRUE}, species are weighted by
#'   their record count at the point, so abundant species have more influence.
#'   Default \code{FALSE} is recommended because record abundance in occurrence
#'   datasets is strongly influenced by sampling effort rather than true
#'   ecological dominance.
#' @param threshold Numeric in (0, 1]. Minimum habitat weight fraction for
#'   a habitat to be classified as biologically relevant at a point. At 0.3,
#'   a habitat must receive at least 30% of the species-weighted votes to
#'   be assigned. Lower values include more marginal habitats; higher values
#'   restrict assignment to clearly dominant habitats. For transitional areas
#'   (e.g., estuaries), a lower threshold (0.2) may better capture mixed
#'   habitats. Default \code{0.3}. Points where no habitat reaches the
#'   threshold receive \code{main_habitat = "Uncertain"} -- a named sentinel,
#'   not \code{NA}; see the \code{main_habitat} entry under Value. Note: the
#'   default is lower
#'   than in the single-habitat version because weight is now spread across
#'   multiple habitats per species; a threshold of 0.5 may be too strict
#'   for generalist communities.
#' @param min_species_weight Numeric in \code{[0, 1)}. Per-species weight floor.
#'   Any weight assigned to a habitat column by a species that is greater than
#'   zero but less than this value is set to zero before the consensus
#'   calculation. Default \code{0.0} (no floor, all weights used). Set to e.g.
#'   \code{0.1} to suppress LLM hedging weights -- small non-zero values the
#'   LLM assigns to vaguely plausible habitats that dilute the signal from
#'   the species' actual primary habitat(s). Has no effect when using the
#'   two-stage IUCN pipeline with the commit-at-confident-level prompt, which
#'   already discourages sub-0.1 weights by instruction.
#' @param habitat_tree Optional \code{\link{habitat_tree}}. \code{habitats_df} then
#'   holds ABSOLUTE node ratings, one column per node id plus \code{Other_weight}
#'   (as \code{build_habitat_lookup(habitat_tree =)} returns them), and each point
#'   gets the DEEPEST node its assemblage resolves, with one \code{threshold} at
#'   every level. Level 1: the realm shares of the species present (each species
#'   counted once, or by its record count), the argmax taken over the realms the
#'   point's zone admits; inadmissible realms keep their share in the denominator
#'   (no renormalisation), so a minority never labels a point, and below
#'   \code{threshold} the point is \code{"Uncertain"} (level 0). Deeper: a child whose
#'   \code{point_rule} names the point's zone is taken by geography
#'   (\code{"zone:marine_deep"} matches \code{marine_deep} and
#'   \code{marine_abyssal}); otherwise the conditional shares among the admissible
#'   children (child sum / parent sum) resolve the child reaching \code{threshold},
#'   else the point stops at the parent. Admissible: a node's (or its nearest
#'   ancestor's) \code{admissible_zones}, else its realm's rule (marine: not inland;
#'   freshwater and terrestrial: inland or coastal); every node when the zone is
#'   unknown. Adds \code{habitat_path}, \code{habitat_level},
#'   \code{habitat_source} (\code{"geography"}, \code{"consensus"},
#'   \code{"single_species"}, or \code{"single_species+geography"} when a
#'   one-species point also took a level from geography), \code{habitat_conflict} (TRUE when an inadmissible
#'   node, or a sibling of a geography label, held \code{threshold} or more) and
#'   \code{n_species_at_point}; \code{main_habitat_prop} and
#'   \code{main_habitat_breadth} are at the resolved level; the
#'   \code{habitat_proportions} attribute holds every node and \code{Other} as shares
#'   of the point's total. Default \code{NULL}: the flat rule, unchanged.
#' @param zones Optional \code{\link{habitat_point_zones}} output for these points,
#'   joined on \code{decimalLongitude} / \code{decimalLatitude} (which
#'   \code{occurrence_data} must then carry). \code{NULL} (default): no geography,
#'   the assemblage alone decides. Only with \code{habitat_tree}.
#'
#' @return The input \code{occurrence_data} with four additional columns:
#' \describe{
#'   \item{main_habitat}{Character. The winning habitat label at each point,
#'     or \code{"Uncertain"} if no habitat reached \code{threshold}.
#'     \strong{Not \code{NA}}: \code{NA} in a \code{main_habitat} column
#'     already means \emph{habitat-agnostic, matches any habitat} on the prior
#'     side, where \code{TaxaExpect::generate_domestic_food_priors()} sets it
#'     deliberately and \code{TaxaAssign::join_priors()} reads it to build the
#'     wildcard tier for domestic and food taxa. An unplaceable occurrence
#'     would otherwise be indistinguishable from a chicken and inherit those
#'     semantics by accident, rather than being routed to the evidence branch
#'     and still counted as regionally present.
#'     \code{"Other"} appears here when the \code{Other_weight} column wins,
#'     signalling that the community at this point does not fit the scheme.}
#'   \item{habitat_best_guess}{Character. Non-empty only when
#'     \code{main_habitat = "Other"} (or when the leading habitat is listed
#'     but Other_weight is substantial). Concatenates the unique
#'     \code{habitat_best_guess} values from all species at the point that
#'     contributed weight to \code{Other_weight}, separated by \code{"; "}.
#'     Use this to decide whether the habitat scheme needs extending.}
#'   \item{main_habitat_prop}{Numeric, 0 to 1. The proportion attained by the
#'     leading habitat at that point. Populated \strong{regardless of}
#'     \code{threshold}, so it is defined for points where
#'     \code{main_habitat} is \code{NA} -- which is what makes it useful.}
#'   \item{main_habitat_breadth}{Numeric. Levins' niche breadth of the point's
#'     consensus vector, in effective number of habitats: \code{1} is an
#'     unambiguous point, higher means a genuinely mixed assemblage.
#'     \code{"Other"} is excluded from the calculation. See Details.}
#' }
#'
#' The full per-point consensus vector is attached as
#' \code{attr(result, "habitat_proportions")}: one row per point, one column
#' per habitat (including \code{Other}).
#'
#' @details
#' \strong{Reading an NA habitat:} two very different points can both come back
#' as \code{main_habitat = NA} -- one clearly Marine at 0.28, just
#' under a 0.3 threshold, and one genuinely mixed at 0.35 / 0.33 / 0.32. The
#' first has an unambiguous signal the threshold rejected; the second has no
#' signal to have. \code{main_habitat_prop} separates them and
#' \code{main_habitat_breadth} quantifies the spread, both defined for points
#' the threshold rejected. A point with a high \code{main_habitat_prop} and a
#' breadth near 1 is a candidate for a lower \code{threshold}; a point with
#' breadth near the number of habitats is genuinely ambiguous and wants a
#' reviewer, not a different cutoff.
#'
#' \strong{How weighted consensus works:}
#' For each point, the function joins occurrence records to the habitat weight
#' table. Each matched species contributes its full weight vector (one value
#' per habitat column). If \code{weight_by_abundance = FALSE}, each species
#' counts once; if \code{TRUE}, its weights are multiplied by its record count
#' at the point. Column sums are normalised to proportions. The habitat with
#' the largest proportion is assigned if it meets \code{threshold}.
#'
#' \strong{Other_weight:} Treated as a regular habitat column named
#' \code{"Other"} throughout the computation. When it wins, \code{main_habitat}
#' is set to \code{"Other"} and \code{habitat_best_guess} is populated from the
#' \code{habitat_best_guess} column in \code{habitats_df}.
#'
#' \strong{Species not in lookup table:} Silently ignored -- they reduce the
#' effective species count, making consensus harder to reach. Check coverage
#' before running:
#' \preformatted{
#' mean(unique(occurrence_data$taxon_name) %in% habitats_df$taxon_name)
#' }
#'
#' @seealso \code{\link{parse_hierarchical_habitat_response}},
#'   \code{\link{build_habitat_prompt}}, \code{TaxaExpect::estimate_kernel_priors()}
#'
#' @importFrom dplyr n_distinct
#' @export
#'
#' @examples
#' # occurrence_data: one row per detection, with a point identifier and taxon
#' occurrence_data <- data.frame(
#'   point_id   = c("pt1", "pt1", "pt2"),
#'   taxon_name = c("Sebastes mystinus", "Gadus morhua", "Oncorhynchus mykiss")
#' )
#'
#' # hab_weights: species-by-habitat weight table, e.g. from
#' # parse_hierarchical_habitat_response()
#' hab_weights <- data.frame(
#'   taxon_name = c("Sebastes mystinus", "Gadus morhua", "Oncorhynchus mykiss"),
#'   Marine = c(1.0, 1.0, 0.5),
#'   Freshwater = c(0.0, 0.0, 0.5),
#'   Terrestrial = c(0.0, 0.0, 0.0),
#'   Other_weight = c(0.0, 0.0, 0.0),
#'   habitat_best_guess = c("", "", "")
#' )
#'
#' result <- assign_habitat_biological(
#'   occurrence_data     = occurrence_data,
#'   habitats_df         = hab_weights,
#'   threshold           = 0.3,
#'   weight_by_abundance = FALSE
#' )
#'
#' # Points with no consensus
#' result[result$main_habitat == "Uncertain", "point_id"]
#'
#' \dontrun{
#' # Points where the scheme did not fit (dplyr shown for real workflows)
#' result |>
#'   dplyr::filter(main_habitat == "Other") |>
#'   dplyr::distinct(point_id, habitat_best_guess)
#' }
assign_habitat_biological <- function(occurrence_data,
                                      habitats_df,
                                      habitat_cols = NULL,
                                      point_id_col = "point_id",
                                      taxon_col = "taxon_name",
                                      weight_by_abundance = FALSE,
                                      threshold = 0.3,
                                      min_species_weight = 0.0,
                                      habitat_tree = NULL,
                                      zones = NULL) {
  # ---------------------------------------------------------------------------
  # Input checks
  # ---------------------------------------------------------------------------
  if (!is.data.frame(occurrence_data)) {
    stop("assign_habitat_biological: 'occurrence_data' must be a dataframe.")
  }
  if (!is.data.frame(habitats_df)) {
    stop("assign_habitat_biological: 'habitats_df' must be a dataframe.")
  }

  missing_data <- setdiff(c(point_id_col, taxon_col), names(occurrence_data))
  if (length(missing_data) > 0) {
    stop(
      "assign_habitat_biological: column(s) not found in 'occurrence_data': ",
      paste(missing_data, collapse = ", ")
    )
  }

  if (!taxon_col %in% names(habitats_df)) {
    stop(
      "assign_habitat_biological: taxon column '", taxon_col,
      "' not found in 'habitats_df'."
    )
  }

  if (!is.logical(weight_by_abundance) || length(weight_by_abundance) != 1L ||
    is.na(weight_by_abundance)) {
    stop("assign_habitat_biological: 'weight_by_abundance' must be TRUE or FALSE.")
  }

  if (!is.numeric(threshold) || threshold <= 0 || threshold > 1) {
    stop(
      "assign_habitat_biological: 'threshold' must be numeric in (0, 1]. ",
      "Got: ", threshold
    )
  }

  if (!is.numeric(min_species_weight) || length(min_species_weight) != 1L ||
    is.na(min_species_weight) || min_species_weight < 0 || min_species_weight >= 1) {
    stop(
      "assign_habitat_biological: 'min_species_weight' must be numeric in [0, 1). ",
      "Got: ", min_species_weight
    )
  }

  # A tree takes its own path (the deepest-resolved-level rule, SPEC_habitat_tree_v1.1 section 3); the flat path below is
  # unchanged (test-assign_habitat_biological_tree.R flat pin).
  if (!is.null(zones) && is.null(habitat_tree)) {
    stop("assign_habitat_biological: 'zones' is used only with a 'habitat_tree'.")
  }
  if (!is.null(habitat_tree)) {
    return(.assign_habitat_tree(occurrence_data, habitats_df, point_id_col, taxon_col, weight_by_abundance, threshold,
                                min_species_weight, habitat_tree, zones))
  }

  # ---------------------------------------------------------------------------
  # Identify habitat weight columns
  # ---------------------------------------------------------------------------
  hab_cols_info <- .detect_habitat_cols(habitats_df, habitat_cols, taxon_col,
    caller = "assign_habitat_biological"
  )
  habitats_df <- hab_cols_info$habitats_df
  habitat_cols <- hab_cols_info$habitat_cols
  has_best_guess <- hab_cols_info$has_best_guess

  # ---------------------------------------------------------------------------
  # Coverage report
  # ---------------------------------------------------------------------------
  data_taxa <- unique(occurrence_data[[taxon_col]])
  lookup_taxa <- unique(habitats_df[[taxon_col]])
  n_covered <- sum(data_taxa %in% lookup_taxa)
  pct_covered <- 100 * n_covered / length(data_taxa)

  message(sprintf(
    "assign_habitat_biological: %d of %d species (%.0f%%) found in lookup table.",
    n_covered, length(data_taxa), pct_covered
  ))

  if (n_covered == 0) {
    warning(
      "assign_habitat_biological: no species in 'occurrence_data' matched any entry in ",
      "'habitats_df'. All points will receive main_habitat = NA. ",
      "Check that 'taxon_col' refers to the same name format in both inputs.",
      call. = FALSE
    )
  }

  # ---------------------------------------------------------------------------
  # Build a clean weight matrix from habitats_df
  # Keep only: taxon_col, habitat weight cols, habitat_best_guess (if present)
  # ---------------------------------------------------------------------------
  keep_cols <- c(taxon_col, habitat_cols, if (has_best_guess) "habitat_best_guess")
  weights_clean <- habitats_df[, intersect(keep_cols, names(habitats_df)),
    drop = FALSE
  ]

  # Coerce weight columns to numeric; replace NA with 0
  for (hc in habitat_cols) {
    weights_clean[[hc]] <- suppressWarnings(as.numeric(weights_clean[[hc]]))
    weights_clean[[hc]][is.na(weights_clean[[hc]])] <- 0
  }

  # Apply per-species weight floor: zero out weights below min_species_weight.
  # This eliminates LLM hedging (e.g. 0.05 on a vaguely plausible habitat)
  # before weights enter the consensus calculation.
  if (min_species_weight > 0) {
    n_zeroed <- 0L
    for (hc in habitat_cols) {
      below_floor <- weights_clean[[hc]] > 0 &
        weights_clean[[hc]] < min_species_weight
      n_zeroed <- n_zeroed + sum(below_floor, na.rm = TRUE)
      weights_clean[[hc]][below_floor] <- 0
    }
    if (n_zeroed > 0L) {
      message(sprintf(
        "assign_habitat_biological: zeroed %d per-species weight(s) below min_species_weight = %.2f.",
        n_zeroed, min_species_weight
      ))
    }
  }

  # ---------------------------------------------------------------------------
  # Compute per-species contribution weight at each point
  # ---------------------------------------------------------------------------
  # Step 1: join occurrence_data to weight table on taxon_col
  joined <- merge(
    occurrence_data[, unique(c(point_id_col, taxon_col)), drop = FALSE],
    weights_clean,
    by = taxon_col,
    all.x = FALSE # drop unmatched occurrences (taxa not in lookup)
  )

  if (nrow(joined) == 0) {
    # No matches at all -- return occurrence_data with NA columns appended
    result <- occurrence_data
    result[["main_habitat"]] <- NA_character_
    result[["habitat_best_guess"]] <- NA_character_
    message(
      "assign_habitat_biological: 0 of ", dplyr::n_distinct(occurrence_data[[point_id_col]]),
      " site(s) assigned a habitat (no species matched lookup table)."
    )
    return(result)
  }

  # Step 2: optionally scale each species' weight vector by record count
  if (weight_by_abundance) {
    # Count records per point x taxon
    rec_counts <- aggregate(
      rep(1L, nrow(joined)),
      by   = joined[, c(point_id_col, taxon_col), drop = FALSE],
      FUN  = sum
    )
    names(rec_counts)[names(rec_counts) == "x"] <- ".n_records"
    joined <- merge(joined, rec_counts, by = c(point_id_col, taxon_col))
    for (hc in habitat_cols) {
      joined[[hc]] <- joined[[hc]] * joined[[".n_records"]]
    }
    joined[[".n_records"]] <- NULL
  } else {
    # De-duplicate to one row per point x taxon (equal species weight)
    joined <- joined[!duplicated(joined[, c(point_id_col, taxon_col)]), ,
      drop = FALSE
    ]
  }

  # Step 3: sum weight columns across species within each point
  point_sums <- aggregate(
    joined[, habitat_cols, drop = FALSE],
    by = joined[, point_id_col, drop = FALSE],
    FUN = sum,
    na.rm = TRUE
  )

  # Step 4: normalise rows to proportions and find the winning habitat
  weight_mat <- as.matrix(point_sums[, habitat_cols, drop = FALSE])
  row_totals <- rowSums(weight_mat, na.rm = TRUE)
  # Avoid divide-by-zero for points where all weights are 0
  row_totals[row_totals == 0] <- NA_real_
  prop_mat <- weight_mat / row_totals

  best_idx <- max.col(prop_mat, ties.method = "first")
  best_prop <- prop_mat[cbind(seq_len(nrow(prop_mat)), best_idx)]
  best_hab <- habitat_cols[best_idx]

  # Apply threshold.
  #
  # The unassigned value is the NAMED sentinel, not NA. NA in a main_habitat
  # column already means "habitat-agnostic, matches ANY habitat" on the prior
  # side -- generate_domestic_food_priors() sets it deliberately and
  # join_priors() reads it to build the wildcard tier for domestic and food
  # taxa. Leaving occurrence-side NA here made an unplaceable point
  # indistinguishable from a chicken, so it inherited the wildcard semantics by
  # accident instead of being routed to the evidence branch.
  best_hab[is.na(best_prop) | best_prop < threshold] <- .HABITAT_UNCERTAIN

  # ---------------------------------------------------------------------------
  # Point-level consensus diagnostics.
  #
  # main_habitat_prop and main_habitat_breadth exist so that two very
  # different points do not come back identically as main_habitat = NA:
  #   - "clearly Marine at 0.28" -- an unambiguous signal just under threshold
  #   - "genuinely mixed 0.35 / 0.33 / 0.32" -- no signal to have
  # main_habitat_prop separates them, and main_habitat_breadth says how spread
  # the point's assemblage is. BOTH are populated regardless of the threshold,
  # so they describe points the threshold rejected -- that is the point of them.
  #
  # "Other" is excluded from the breadth calculation for the same reason
  # Other_weight is excluded at taxon level: it measures failure to place taxa
  # in the scheme, not a genuinely broad assemblage. It IS retained in the
  # habitat_proportions attribute, which is the raw consensus vector.
  # ---------------------------------------------------------------------------
  .check_habitat_sentinel_free(habitat_cols, "assign_habitat_biological")

  breadth_cols <- setdiff(habitat_cols, "Other")
  prop_df <- as.data.frame(prop_mat, stringsAsFactors = FALSE)
  names(prop_df) <- habitat_cols
  site_breadth <- .compute_habitat_breadth(prop_df, breadth_cols)

  site_habitats <- data.frame(
    point_id_col_placeholder = point_sums[[point_id_col]],
    main_habitat             = best_hab,
    main_habitat_prop        = as.numeric(best_prop),
    main_habitat_breadth     = site_breadth,
    stringsAsFactors         = FALSE
  )
  names(site_habitats)[1] <- point_id_col

  # ---------------------------------------------------------------------------
  # Populate habitat_best_guess for points where Other wins or contributes
  # ---------------------------------------------------------------------------
  best_guess_col <- character(nrow(site_habitats))

  if (has_best_guess && "Other" %in% habitat_cols) {
    # For each point where Other_weight > 0 in any contributing species,
    # collect the unique non-blank habitat_best_guess strings.
    other_contributors <- joined[
      joined[["Other"]] > 0 &
        !is.na(joined[["Other"]]), ,
      drop = FALSE
    ]

    if (nrow(other_contributors) > 0) {
      # Aggregate free-text guesses per point
      pt_guesses <- tapply(
        other_contributors[["habitat_best_guess"]],
        other_contributors[[point_id_col]],
        function(x) {
          vals <- unique(trimws(x[!is.na(x) & nzchar(trimws(x))]))
          if (length(vals) == 0L) "" else paste(vals, collapse = "; ")
        }
      )
      # Map into site_habitats order
      matched <- match(site_habitats[[point_id_col]], names(pt_guesses))
      best_guess_col <- ifelse(
        is.na(matched), "",
        as.character(pt_guesses[matched])
      )
      best_guess_col[is.na(best_guess_col)] <- ""
    }
  }

  site_habitats[["habitat_best_guess"]] <- best_guess_col

  # ---------------------------------------------------------------------------
  # Merge back onto original occurrence_data and report
  # ---------------------------------------------------------------------------
  # Drop any pre-existing main_habitat / habitat_best_guess columns in occurrence_data
  occurrence_data[["main_habitat"]] <- NULL
  occurrence_data[["habitat_best_guess"]] <- NULL
  occurrence_data[["main_habitat_prop"]] <- NULL
  occurrence_data[["main_habitat_breadth"]] <- NULL

  result <- merge(occurrence_data, site_habitats, by = point_id_col, all.x = TRUE)

  # Full per-point consensus vector, one row per point. Kept as an attribute
  # rather than columns because it is one value PER HABITAT per point and the
  # result is one row per OCCURRENCE -- widening it would repeat the same vector
  # across every record at a location. review_spatial_flags() reads this to
  # offer a reviewer only the habitats actually hypothesised at the point being
  # reviewed, rather than the whole scheme.
  prop_out <- cbind(
    stats::setNames(
      data.frame(point_sums[[point_id_col]], stringsAsFactors = FALSE),
      point_id_col
    ),
    prop_df
  )
  attr(result, "habitat_proportions") <- prop_out

  n_sites <- dplyr::n_distinct(occurrence_data[[point_id_col]])
  # .is_habitat_unassigned(), NOT !is.na(). This function's own sentinel is the
  # string "Uncertain", which passes !is.na() -- so a bare NA test would count
  # every unassigned point as ASSIGNED and report "0 site(s) unassigned" while
  # the result held Uncertain rows. This line is how a reader learns whether
  # the threshold is doing anything, so a wrong count here is worse than no
  # count: it is the diagnostic that was trusted to catch the last two bugs in
  # this function.
  n_assigned <- dplyr::n_distinct(
    result[[point_id_col]][!.is_habitat_unassigned(result[["main_habitat"]])]
  )
  n_unassigned <- n_sites - n_assigned
  n_other <- dplyr::n_distinct(
    result[[point_id_col]][
      !is.na(result[["main_habitat"]]) & result[["main_habitat"]] == "Other"
    ]
  )

  message(sprintf(
    paste0(
      "assign_habitat_biological: %d of %d site(s) assigned a habitat ",
      "(threshold = %.2f). %d site(s) left '%s'. %d site(s) assigned 'Other' ",
      "(scheme may need extending -- check habitat_best_guess column)."
    ),
    n_assigned, n_sites, threshold, n_unassigned, .HABITAT_UNCERTAIN, n_other
  ))

  result
}


# ==============================================================================
# Internal: detect habitat weight columns in habitats_df
# ==============================================================================

#' Detect habitat weight columns and rename Other_weight to Other
#'
#' Shared logic used by \code{assign_habitat_biological()} and
#' \code{consensus_habitat()}.
#' @param habitats_df Data frame from \code{parse_hierarchical_habitat_response()}.
#' @param habitat_cols User-supplied column names or \code{NULL} for auto-detect.
#' @param taxon_col Name of the taxon column.
#' @param caller Character string for error messages.
#' @return A list with elements \code{habitats_df} (modified),
#'   \code{habitat_cols}, \code{has_other_weight}, \code{has_best_guess}.
#' @noRd
.detect_habitat_cols <- function(habitats_df, habitat_cols, taxon_col, caller) {
  # Rename Other_weight -> Other for uniform treatment throughout.
  has_other_weight <- "Other_weight" %in% names(habitats_df)
  if (has_other_weight) {
    names(habitats_df)[names(habitats_df) == "Other_weight"] <- "Other"
  }

  has_best_guess <- "habitat_best_guess" %in% names(habitats_df)

  if (!is.null(habitat_cols)) {
    habitat_cols <- sub("^Other_weight$", "Other", habitat_cols)
    missing_hc <- setdiff(habitat_cols, names(habitats_df))
    if (length(missing_hc) > 0) {
      stop(
        caller, ": habitat_cols not found in 'habitats_df': ",
        paste(missing_hc, collapse = ", ")
      )
    }
  } else if (!is.null(attr(habitats_df, "habitat_cols")) &&
    all(sub("^Other_weight$", "Other", attr(habitats_df, "habitat_cols")) %in%
      names(habitats_df))) {
    # DECLARED weight columns, recorded by the function that built this table.
    #
    # Preferred over scanning column types, because scanning silently absorbs any
    # numeric column added later. That is not hypothetical: `habitat_breadth` is
    # numeric, on the same table, and on the scale of "effective number of
    # habitats" (up to ~4) rather than 0-1 -- so it outweighs every real habitat
    # and wins the argmax. A generalist would be assigned
    # main_habitat = "habitat_breadth", with no error and a plausible-looking
    # result. Caught before release by a peer session reading its own run log.
    habitat_cols <- sub(
      "^Other_weight$", "Other",
      attr(habitats_df, "habitat_cols")
    )
    habitat_cols <- intersect(habitat_cols, names(habitats_df))
    message(sprintf(
      paste0(
        "%s: using the %d declared habitat weight column(s) recorded on ",
        "'habitats_df': %s."
      ),
      caller, length(habitat_cols), paste(habitat_cols, collapse = ", ")
    ))
  } else {
    exclude_cols <- c(
      taxon_col,
      if (has_best_guess) "habitat_best_guess",
      if ("ecoregion_best_guess" %in% names(habitats_df)) {
        "ecoregion_best_guess"
      },
      "Habitat",
      # Derived diagnostics that live alongside the weights but are NOT weights.
      # A hand-assembled table carries no declared-columns attribute, so this
      # fallback still has to exclude them by name.
      "habitat_breadth"
    )
    numeric_cols <- names(habitats_df)[
      vapply(habitats_df, is.numeric, logical(1))
    ]
    habitat_cols <- setdiff(numeric_cols, exclude_cols)
    if (length(habitat_cols) == 0) {
      stop(
        caller, ": no numeric habitat weight columns found in ",
        "'habitats_df'. Ensure parse_hierarchical_habitat_response() produced ",
        "a weighted output, or supply 'habitat_cols' explicitly."
      )
    }
    message(sprintf(
      paste0(
        "%s: 'habitat_cols' not supplied -- using all %d numeric column(s) ",
        "in 'habitats_df' as habitat weights: %s. Supply 'habitat_cols' ",
        "explicitly if 'habitats_df' contains other numeric columns."
      ),
      caller, length(habitat_cols), paste(habitat_cols, collapse = ", ")
    ))
  }

  list(
    habitats_df = habitats_df,
    habitat_cols = habitat_cols,
    has_other_weight = has_other_weight,
    has_best_guess = has_best_guess
  )
}


# ==============================================================================
# consensus_habitat()
# ==============================================================================

#' Compute Assemblage-Level Consensus Habitat
#'
#' Summarises per-species habitat weights into a single consensus habitat (and
#' optionally ecoregion) for the entire assemblage. Each species contributes
#' equally. Useful for inferring site-level habitat context from a list of
#' candidate taxon names when occurrence records or spatial data are unavailable.
#'
#' @param habitats_df A dataframe of per-species habitat weights, as produced by
#'   \code{\link{parse_hierarchical_habitat_response}}. Must contain a column
#'   named by \code{taxon_col} and one or more numeric habitat weight columns.
#' @param habitat_cols Character vector naming the habitat weight columns. If
#'   \code{NULL} (default), auto-detected (all numeric columns except
#'   \code{taxon_col} and text columns).
#' @param taxon_col Character. Name of the taxon name column. Default
#'   \code{"taxon_name"}.
#' @param threshold Numeric in (0, 1]. Minimum habitat weight fraction for
#'   a habitat to be classified as biologically relevant. At 0.3, a habitat
#'   must receive at least 30% of the species-weighted votes to be assigned.
#'   Lower values include more marginal habitats; higher values restrict
#'   assignment to clearly dominant habitats. For transitional areas (e.g.,
#'   estuaries), a lower threshold (0.2) may better capture mixed habitats.
#'   Default \code{0.3}.
#' @param habitat_tree Optional \code{\link{habitat_tree}}: the deepest-level rule of
#'   \code{\link{assign_habitat_biological}} over the whole assemblage at one site
#'   (each taxon once; \code{habitats_df} with absolute node ratings). Below
#'   \code{threshold} \code{main_habitat} is \code{NA}, as for the flat rule. Adds
#'   \code{habitat_path}, \code{habitat_level} and \code{habitat_conflict}.
#' @param zones Optional one-row \code{\link{habitat_point_zones}} table for the site
#'   (only with \code{habitat_tree}); \code{NULL}: the assemblage alone decides.
#'
#' @return A one-row data frame with columns:
#' \describe{
#'   \item{main_habitat}{Character. The consensus habitat, or \code{NA} if none
#'     reached \code{threshold}. \strong{Deliberately \code{NA}, and
#'     deliberately unlike \code{\link{assign_habitat_biological}}}, which
#'     returns the sentinel \code{"Uncertain"} for the same condition. See
#'     Details.}
#'   \item{ecoregion}{Character. The modal \code{ecoregion_best_guess} value
#'     across species, or \code{NA} if the column is absent.}
#'   \item{habitat_best_guess}{Character. Concatenated free-text guesses when
#'     \code{"Other"} wins, otherwise \code{NA}.}
#' }
#' The full habitat proportion vector is attached as
#' \code{attr(result, "habitat_proportions")}.
#'
#' @details
#' \strong{Why this returns \code{NA} when
#' \code{\link{assign_habitat_biological}} returns \code{"Uncertain"}.}
#' The two functions compute the same quantity at different scales, and only
#' one of them feeds the occurrence table. \code{assign_habitat_biological()}
#' labels \emph{occurrence points}, where \code{NA} was already taken: on the
#' prior side \code{NA} in a \code{main_habitat} column means
#' \emph{habitat-agnostic, matches any habitat} (the domestic/food wildcard
#' tier built by \code{TaxaExpect::generate_domestic_food_priors()} and read by
#' \code{TaxaAssign::join_priors()}). A point whose habitat could not be
#' determined is not habitat-agnostic, so it needed its own sentinel.
#'
#' \code{consensus_habitat()} returns a \emph{site-level scalar} consumed by
#' \code{TaxaAssign::build_context()}, which never reaches the prior join and
#' so never had the collision. Changing it would not fix a bug; it would
#' introduce one. \code{build_context()} tests its LLM synthesis result with a
#' bare \code{is.na()} and falls back to this function's value when synthesis
#' fails, then writes the result into \code{ctx$main_habitat}, which is
#' rendered into a prompt and used to resolve a site. Were this function to
#' return \code{"Uncertain"}, that fallback would hand the literal string to
#' all of it, and a site would be resolved against an "Uncertain" stratum.
#'
#' So the divergence is load-bearing, not an oversight. Anyone changing it must
#' change \code{TaxaAssign::build_context()}'s fallback in the same commit.
#'
#' @seealso \code{\link{assign_habitat_biological}},
#'   \code{\link{parse_hierarchical_habitat_response}},
#'   \code{\link{build_habitat_prompt}}
#'
#' @export
#'
#' @examples
#' hab_weights <- data.frame(
#'   taxon_name = c("Sebastes mystinus", "Gadus morhua", "Oncorhynchus mykiss"),
#'   Marine = c(1.0, 1.0, 0.5),
#'   Freshwater = c(0.0, 0.0, 0.5),
#'   Terrestrial = c(0.0, 0.0, 0.0),
#'   Other_weight = c(0.0, 0.0, 0.0),
#'   habitat_best_guess = c("", "", "")
#' )
#' consensus_habitat(hab_weights)
consensus_habitat <- function(habitats_df,
                              habitat_cols = NULL,
                              taxon_col = "taxon_name",
                              threshold = 0.3,
                              habitat_tree = NULL,
                              zones = NULL) {
  # --- Input checks ---
  if (!is.data.frame(habitats_df)) {
    stop("consensus_habitat: 'habitats_df' must be a dataframe.")
  }
  if (!taxon_col %in% names(habitats_df)) {
    stop(
      "consensus_habitat: taxon column '", taxon_col,
      "' not found in 'habitats_df'."
    )
  }
  if (!is.numeric(threshold) || length(threshold) != 1L ||
    is.na(threshold) || threshold <= 0 || threshold > 1) {
    stop("consensus_habitat: 'threshold' must be numeric in (0, 1].")
  }
  if (!is.null(zones) && is.null(habitat_tree)) stop("consensus_habitat: 'zones' is used only with a 'habitat_tree'.")
  if (!is.null(habitat_tree)) {
    # the assign_habitat_biological() tree rule over the whole assemblage at ONE site; NA (not "Uncertain") below threshold
    if (!is.null(zones) && (!is.data.frame(zones) || nrow(zones) != 1L)) {
      stop("consensus_habitat: 'zones' must be a one-row habitat_point_zones() table (one site).")
    }
    tx <- unique(as.character(habitats_df[[taxon_col]]))
    occ <- data.frame(.site = "site", taxon_name = tx, stringsAsFactors = FALSE)
    names(occ)[2] <- taxon_col
    if (!is.null(zones)) { occ$decimalLongitude <- zones$decimalLongitude; occ$decimalLatitude <- zones$decimalLatitude }
    a <- .assign_habitat_tree(occ, habitats_df, ".site", taxon_col, FALSE, threshold, 0, habitat_tree, zones)
    a <- a[1L, , drop = FALSE]
    mh <- if (a$main_habitat %in% .HABITAT_UNCERTAIN) NA_character_ else a$main_habitat
    eco <- NA_character_
    if ("ecoregion_best_guess" %in% names(habitats_df)) {
      ev <- trimws(habitats_df[["ecoregion_best_guess"]]); ev <- ev[!is.na(ev) & nzchar(ev)]
      if (length(ev)) eco <- names(which.max(table(ev)))
    }
    out <- data.frame(main_habitat = mh, ecoregion = eco,
                      habitat_best_guess = if (nzchar(a$habitat_best_guess %||% "")) a$habitat_best_guess else NA_character_,
                      habitat_path = a$habitat_path, habitat_level = a$habitat_level, habitat_conflict = a$habitat_conflict,
                      stringsAsFactors = FALSE)
    attr(out, "habitat_proportions") <- attr(a, "habitat_proportions")
    return(out)
  }

  # --- Detect habitat columns ---
  hab_cols_info <- .detect_habitat_cols(habitats_df, habitat_cols, taxon_col,
    caller = "consensus_habitat"
  )
  habitats_df <- hab_cols_info$habitats_df
  habitat_cols <- hab_cols_info$habitat_cols

  # --- De-duplicate to one row per taxon ---
  habitats_df <- habitats_df[!duplicated(habitats_df[[taxon_col]]), , drop = FALSE]

  # --- Sum habitat weights across all taxa ---
  col_sums <- colSums(habitats_df[, habitat_cols, drop = FALSE], na.rm = TRUE)
  total <- sum(col_sums)

  if (total == 0) {
    props <- rep(0, length(habitat_cols))
    names(props) <- habitat_cols
    main_habitat <- NA_character_
  } else {
    props <- col_sums / total
    best_idx <- which.max(props)
    # NA here, NOT .HABITAT_UNCERTAIN, and that asymmetry with
    # assign_habitat_biological() is deliberate -- see @details. This value is a
    # SITE-LEVEL scalar for TaxaAssign::build_context(), not an occurrence
    # label, so it never meets the prior-side wildcard meaning of NA that forced
    # the sentinel there. build_context() falls back to this value when its LLM
    # synthesis fails and writes it straight into ctx$main_habitat; returning a
    # literal "Uncertain" would make a site resolve against an Uncertain
    # stratum. Change this only together with that fallback.
    main_habitat <- if (props[best_idx] >= threshold) {
      habitat_cols[best_idx]
    } else {
      NA_character_
    }
  }

  # --- Ecoregion: modal non-blank value ---
  ecoregion <- NA_character_
  if ("ecoregion_best_guess" %in% names(habitats_df)) {
    eco_vals <- trimws(habitats_df[["ecoregion_best_guess"]])
    eco_vals <- eco_vals[!is.na(eco_vals) & nzchar(eco_vals)]
    if (length(eco_vals) > 0) {
      eco_counts <- table(eco_vals)
      ecoregion <- names(which.max(eco_counts))
    }
  }

  # --- habitat_best_guess when Other wins ---
  best_guess <- NA_character_
  if ("habitat_best_guess" %in% names(habitats_df) &&
    !is.na(main_habitat) && main_habitat == "Other") {
    guesses <- trimws(habitats_df[["habitat_best_guess"]])
    guesses <- unique(guesses[!is.na(guesses) & nzchar(guesses)])
    if (length(guesses) > 0) best_guess <- paste(guesses, collapse = "; ")
  }

  result <- data.frame(
    main_habitat       = main_habitat,
    ecoregion          = ecoregion,
    habitat_best_guess = best_guess,
    stringsAsFactors   = FALSE
  )
  attr(result, "habitat_proportions") <- props
  result
}


# ==============================================================================
# Point labelling with a habitat tree (SPEC_habitat_tree_v1.1 step 6, section 3) -- internal
# ==============================================================================

#' Is `node` admissible in physical zone `zone`? (NA zone: every node.)
#' @noRd
.tree_node_admissible <- function(tr, node, zone) {
  if (is.na(zone)) return(TRUE)
  i <- match(node, tr$node_id)
  while (!is.na(i)) {
    az <- tr$admissible_zones[i]
    if (!is.na(az)) return(zone %in% trimws(strsplit(az, "|", fixed = TRUE)[[1]]))
    i <- match(tr$parent_id[i], tr$node_id)
  }
  realm <- tr$realm[match(node, tr$node_id)]
  if (realm == "marine") zone != "inland" else zone %in% c("inland", "coastal")
}

#' Does a node's point_rule name this zone? ("zone:marine_deep" covers marine_abyssal: deeper than the neritic depth.)
#' @noRd
.tree_rule_matches <- function(rule, zone) {
  if (is.na(rule) || is.na(zone) || !startsWith(rule, "zone:")) return(FALSE)
  z <- sub("^zone:", "", rule)
  zone == z || (z == "marine_deep" && zone == "marine_abyssal")
}

#' @noRd
.assign_habitat_tree <- function(occurrence_data, habitats_df, point_id_col, taxon_col, weight_by_abundance, threshold,
                                 min_species_weight, habitat_tree, zones) {
  caller <- "assign_habitat_biological"
  tr <- as_habitat_tree(habitat_tree)
  nodes <- tr$node_id
  miss <- setdiff(nodes, names(habitats_df))
  if (length(miss)) stop(sprintf("%s: 'habitats_df' lacks node column(s) of habitat_tree: %s. Pass a build_habitat_lookup(habitat_tree =) table.",
                                 caller, paste(utils::head(miss, 10), collapse = ", ")), call. = FALSE)
  other_col <- if ("Other_weight" %in% names(habitats_df)) "Other_weight" else if ("Other" %in% names(habitats_df)) "Other" else NA_character_
  has_best_guess <- "habitat_best_guess" %in% names(habitats_df)
  W <- data.frame(.taxon = as.character(habitats_df[[taxon_col]]), stringsAsFactors = FALSE)
  for (k in nodes) W[[k]] <- suppressWarnings(as.numeric(habitats_df[[k]]))
  W$Other <- if (is.na(other_col)) 0 else suppressWarnings(as.numeric(habitats_df[[other_col]]))
  W$.guess <- if (has_best_guess) as.character(habitats_df$habitat_best_guess) else ""
  wcols <- c(nodes, "Other")
  for (k in wcols) { v <- W[[k]]; v[is.na(v)] <- 0; if (min_species_weight > 0) v[v > 0 & v < min_species_weight] <- 0; W[[k]] <- v }
  W <- W[!duplicated(W$.taxon), , drop = FALSE]

  data_taxa <- unique(occurrence_data[[taxon_col]])
  n_cov <- sum(data_taxa %in% W$.taxon)
  message(sprintf("%s: %d of %d species (%.0f%%) found in lookup table.", caller, n_cov, length(data_taxa),
                  100 * n_cov / max(1L, length(data_taxa))))

  # point zones
  pts_orig <- unique(occurrence_data[[point_id_col]])
  pts <- as.character(pts_orig)
  zone_of <- stats::setNames(rep(NA_character_, length(pts)), pts)
  if (!is.null(zones)) {
    need <- c("decimalLongitude", "decimalLatitude")
    if (!all(need %in% names(occurrence_data))) stop(sprintf("%s: with 'zones', 'occurrence_data' needs %s.", caller, paste(need, collapse = " and ")), call. = FALSE)
    if (!all(c(need, "physical_zone") %in% names(zones))) stop(sprintf("%s: 'zones' must be habitat_point_zones() output (decimalLongitude, decimalLatitude, physical_zone).", caller), call. = FALSE)
    first <- occurrence_data[!duplicated(occurrence_data[[point_id_col]]), c(point_id_col, need), drop = FALSE]
    zk <- paste(zones$decimalLongitude, zones$decimalLatitude)
    zm <- match(paste(first$decimalLongitude, first$decimalLatitude), zk)
    zone_of[as.character(first[[point_id_col]])] <- as.character(zones$physical_zone[zm])
    if (any(is.na(zm))) message(sprintf("%s: %d point(s) not in 'zones' (or with missing coordinates): no geography for them.", caller, sum(is.na(zm))))
  }

  # per point x taxon contributions
  occ <- data.frame(.pt = as.character(occurrence_data[[point_id_col]]), .taxon = as.character(occurrence_data[[taxon_col]]), stringsAsFactors = FALSE)
  occ <- occ[occ$.taxon %in% W$.taxon, , drop = FALSE]
  if (weight_by_abundance) {
    occ$.n <- 1
    occ <- stats::aggregate(.n ~ .pt + .taxon, data = occ, FUN = sum)
  } else {
    occ <- occ[!duplicated(occ[, c(".pt", ".taxon")]), , drop = FALSE]; occ$.n <- rep(1, nrow(occ))
  }
  wi <- match(occ$.taxon, W$.taxon)
  lvl1 <- nodes[tr$level == 1L]
  rows <- lapply(pts, function(pt) {
    j <- which(occ$.pt == pt)
    blank <- list(main_habitat = NA_character_, habitat_path = NA_character_, habitat_level = NA_integer_, habitat_source = NA_character_,
                  habitat_conflict = NA, n_species_at_point = 0L, main_habitat_prop = NA_real_, main_habitat_breadth = NA_real_,
                  habitat_best_guess = NA_character_, props = stats::setNames(rep(NA_real_, length(wcols)), wcols))
    if (!length(j)) return(blank)
    S <- colSums(as.matrix(W[wi[j], wcols, drop = FALSE]) * occ$.n[j])
    total <- sum(S[c(lvl1, "Other")])
    nsp <- length(unique(occ$.taxon[j]))
    gs <- W$.guess[wi[j]][W$Other[wi[j]] > 0]
    gs <- unique(trimws(gs[!is.na(gs) & nzchar(trimws(gs))]))
    out <- list(main_habitat = .HABITAT_UNCERTAIN, habitat_path = NA_character_, habitat_level = 0L,
                habitat_source = if (nsp == 1L) "single_species" else "consensus", habitat_conflict = FALSE,
                n_species_at_point = as.integer(nsp), main_habitat_prop = NA_real_, main_habitat_breadth = NA_real_,
                habitat_best_guess = if (length(gs)) paste(gs, collapse = "; ") else "",
                props = if (total > 0) S / total else stats::setNames(rep(NA_real_, length(wcols)), wcols))
    if (total <= 0) return(out)
    z <- zone_of[[pt]]
    breadth <- function(v) { v <- v[v > 0]; if (!length(v)) NA_real_ else 1 / sum((v / sum(v))^2) }
    p1 <- S[lvl1] / total
    adm <- vapply(lvl1, function(n) .tree_node_admissible(tr, n, z), NA)
    if (any(!adm & p1 >= threshold)) out$habitat_conflict <- TRUE
    out$main_habitat_breadth <- breadth(S[lvl1])
    if (!any(adm)) return(out)
    best <- lvl1[adm][which.max(p1[adm])]
    out$main_habitat_prop <- unname(p1[[best]])
    if (p1[[best]] < threshold) return(out)
    cur <- best; path <- best; lev <- 1L; geo <- FALSE
    repeat {
      kids <- nodes[tr$parent_id %in% cur]
      if (!length(kids) || S[[cur]] <= 0) break
      cond <- S[kids] / S[[cur]]
      g <- kids[vapply(kids, function(k) .tree_rule_matches(tr$point_rule[match(k, nodes)], z) && .tree_node_admissible(tr, k, z), NA)]
      if (length(g)) {
        g <- g[1L]
        if (any(cond[setdiff(kids, g)] >= threshold)) out$habitat_conflict <- TRUE
        cur <- g; geo <- TRUE
      } else {
        akid <- kids[vapply(kids, function(k) .tree_node_admissible(tr, k, z), NA)]
        if (any(cond[setdiff(kids, akid)] >= threshold)) out$habitat_conflict <- TRUE
        if (!length(akid)) break
        b <- akid[which.max(cond[akid])]
        if (cond[[b]] < threshold) break
        cur <- b
      }
      path <- c(path, cur); lev <- lev + 1L
      out$main_habitat_prop <- unname(cond[[cur]]); out$main_habitat_breadth <- breadth(S[kids])
    }
    out$main_habitat <- cur; out$habitat_path <- paste(path, collapse = " > "); out$habitat_level <- lev
    if (geo) out$habitat_source <- if (nsp == 1L) "single_species+geography" else "geography"
    out
  })
  site <- data.frame(.pt = pts_orig, stringsAsFactors = FALSE)
  for (k in c("main_habitat", "habitat_path", "habitat_level", "habitat_source", "habitat_conflict", "n_species_at_point",
              "main_habitat_prop", "main_habitat_breadth", "habitat_best_guess")) {
    site[[k]] <- unlist(lapply(rows, `[[`, k), use.names = FALSE)
  }
  names(site)[1] <- point_id_col
  drop <- c("main_habitat", "habitat_best_guess", "main_habitat_prop", "main_habitat_breadth", "habitat_path", "habitat_level",
            "habitat_source", "habitat_conflict", "n_species_at_point")
  for (k in drop) occurrence_data[[k]] <- NULL
  result <- merge(occurrence_data, site, by = point_id_col, all.x = TRUE)
  pm <- do.call(rbind, lapply(rows, `[[`, "props"))
  hp <- cbind(stats::setNames(data.frame(pts_orig, stringsAsFactors = FALSE), point_id_col), as.data.frame(pm, stringsAsFactors = FALSE))
  hp <- hp[vapply(rows, function(r) r$n_species_at_point > 0L, NA), , drop = FALSE]
  rownames(hp) <- NULL
  attr(result, "habitat_proportions") <- hp
  n_unc <- sum(site$main_habitat %in% .HABITAT_UNCERTAIN)
  message(sprintf("%s (tree): %d of %d site(s) assigned a habitat node (threshold = %.2f); %d '%s'; %d with a habitat_conflict.",
                  caller, sum(!is.na(site$main_habitat)) - n_unc, nrow(site), threshold, n_unc, .HABITAT_UNCERTAIN,
                  sum(site$habitat_conflict %in% TRUE)))
  result
}

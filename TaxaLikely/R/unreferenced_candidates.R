# ==============================================================================
# unreferenced_candidates()
# ==============================================================================

#' Add unreferenced taxon placeholder rows to a match object
#'
#' Given a canonical match object (one row per `observation_id` x reference
#' accession or classifier label), adds placeholder rows ("rings") for taxon
#' hypotheses absent from the reference set:
#' \itemize{
#'   \item \code{"unreferenced_species"} -- a genus ring: some species of this
#'     genus that is not in the reference set.
#'   \item \code{"unreferenced_genus"} -- a family ring: some genus of this
#'     family that is not in the reference set.
#'   \item under \code{rings = "all_ranks"} only, coarser rings typed
#'     \code{paste0("unreferenced_", <the rank one finer>)} (an order ring is
#'     \code{"unreferenced_family"}), the convention a trained model's outer
#'     rings use.
#' }
#'
#' @section Which rings are built (`rings`):
#' In plain words: when a classifier label may be a species that is not in
#' your reference set, TaxaID adds "unreferenced" hypotheses: another species
#' of the same genus, of the same family, and so on up. By default it adds
#' the rings next to the best label (`"anchor"`). If you give
#' `reference_species` (the species your classifier or reference actually
#' covers), it adds rings at every rank (`"all_ranks"`), because it can then
#' tell which relatives are missing. You can set `rings = "all_ranks"`,
#' `"anchor"` or `"per_clade"` explicitly; a message says which mode was
#' used and why.
#' \describe{
#'   \item{`"per_clade"`}{One genus ring per distinct usable genus among the
#'     observation's `specific_candidate` rows and one family ring per
#'     distinct usable family, each anchored on that clade's best-scoring
#'     member (highest median `score_original` per taxon, first row if no
#'     scores). This is the structure [evaluate_likelihoods()] builds for a
#'     trained model. No ring above family is built: without a trained model
#'     there is no measured value for how an unreferenced species of another
#'     family scores. Usable = non-missing, non-blank and not a placeholder
#'     such as `"unclassified"`.}
#'   \item{`"anchor"`}{The rows of TaxaLikely 1.0 (and of every call before
#'     30 Dec 2026): one genus ring and one family ring per observation,
#'     both from the observation's single best candidate.}
#'   \item{`"all_ranks"`}{One ring per distinct usable clade at EVERY rank of
#'     `rank_system` coarser than the finest, each anchored on that clade's
#'     best candidate. A plausible unreferenced species with no relative
#'     among the candidates is then still reachable, through the ring at its
#'     lowest common rank with them; with the label set known,
#'     `TaxaAssign::add_unreferenced_prior_mass()` gives each ring the prior
#'     mass of exactly the species missing from it. The cost: a coarse ring
#'     valued at its clade's median competes on prior mass alone, so the
#'     prior decides such calls. Every row carries `rings_mode =
#'     "all_ranks"`, and `TaxaAssign::posterior_consensus()` counts the
#'     calls that land on a ring at order or coarser. On a
#'     family/genus/species `rank_system` it builds the same rings as
#'     `"per_clade"`.}
#'   \item{`"auto"` (default)}{`"all_ranks"` when `reference_species` is
#'     supplied, `"anchor"` when it is not (Kevin Lafferty, 30 Dec 2026), so
#'     a call that passes no label set gives the same rows as before. The
#'     choice and its reason are printed. Any explicit value is used as
#'     given; when it differs from the auto choice, a message names that
#'     choice.}
#' }
#' The genus and family rings take the hypothesis types
#' `"unreferenced_species"` and `"unreferenced_genus"` in every mode, so
#' nothing downstream sees a new type except the coarser `"all_ranks"` rings.
#' Inputs: `rings` needs nothing more; `"all_ranks"` and `"per_clade"` read
#' the rank columns of `match_df` (family and coarser rings need family and
#' coarser columns). Cost: one row per ring; `"all_ranks"` adds at most one
#' row per observation per clade per rank.
#'
#' @section Valuation and the sister-species tie:
#' [assign_scores()] values each ring from its OWN clade (the median ratio of
#' the candidates sharing the ring's genus, family or coarser value), so a
#' ring seeded by a weak candidate is weak and one seeded by the top match is
#' strong. With no trained model an unreferenced congener of a listed
#' species takes that relative's value: the evidence cannot separate them,
#' and the prior decides. That is an assumption, not a measurement (sister
#' species can sound or look different). A labelled validation set scored by
#' the classifier measures it: see [classifier_validation_to_raw_df()] and
#' [train_likelihood_model()].
#'
#' @section Referenced names:
#' `TaxaAssign::add_unreferenced_prior_mass()` needs `referenced_names`, the
#' species the label set holds. The result carries
#' `attr(result, "referenced_names")` and
#' `attr(result, "referenced_names_source")`: `reference_species` itself
#' when supplied (`"reference_species"`), otherwise the species labels
#' observed as candidates anywhere in `match_df` (`"observed_labels"`), which
#' is a LOWER bound on the label set: a genus counts as referenced only if
#' one of its species was returned somewhere in the dataset.
#'
#' The expanded data frame is passed to [assign_scores()] to obtain
#' \code{score_likelihood} values.
#'
#' @param match_df Data frame. Canonical match object from
#'   \code{TaxaMatch::standardize_match_data()} or equivalent. Must contain
#'   \code{observation_id}, \code{taxon_name}, and \code{taxon_name_rank}.
#'   Taxonomy columns matching \code{rank_system} (e.g., \code{family},
#'   \code{genus}, \code{species}) are used to derive ring taxon names.
#'   Classifier readers supply genus only; add family and coarser columns
#'   with \code{TaxaTools::fill_higher_ranks()} first, or only genus rings
#'   can be built.
#'   A \code{score_original} column is optional; when present it identifies
#'   the best anchor candidate.
#' @param rank_system Character vector of rank names \strong{coarse to fine}
#'   (e.g., \code{c("family", "genus", "species")}).  When \code{NULL}
#'   (default), auto-detected from column names using
#'   \code{TaxaTools::extended_ranks}.  At least two ranks are required.
#' @param rings One of \code{"auto"} (default), \code{"per_clade"},
#'   \code{"anchor"}, \code{"all_ranks"}. See the section above.
#' @param reference_species Character vector or \code{NULL} (default). The
#'   label set: every species the reference library or the classifier can
#'   return (the same vector [audit_acoustic_coverage()] takes). Decides
#'   \code{rings = "auto"} (supplied: \code{"all_ranks"}; \code{NULL}:
#'   \code{"anchor"}) and becomes \code{attr(result,
#'   "referenced_names")}.
#' @return A data frame with the same columns as \code{match_df}, plus
#'   \code{hypothesis_type} (\code{"specific_candidate"} for original rows;
#'   a ring type for added rows) and \code{rings_mode} (the mode actually
#'   used, on every row). Added rows have
#'   \code{score_original = NA} and, when \code{match_df} carries
#'   \code{is_restored}, \code{is_restored = FALSE} (a ring is not a
#'   restored candidate, whichever candidate anchors it).
#'   Attributes `referenced_names` and `referenced_names_source` as above.
#'
#' @seealso [assign_scores()], [expand_unreferenced_hypotheses()]
#'
#' @note For a fully runnable, non-`\dontrun{}` demonstration (including how
#'   `match_df` is derived), see `inst/example_function_inputs.R` Section 3
#'   in the package source.
#'
#' @examples
#' \dontrun{
#' # Expand a match object before assign_scores()
#' hyp_df <- unreferenced_candidates(
#'   match_df,
#'   rank_system = c("family", "genus", "species"),
#'   reference_species = label_set
#' )
#' table(hyp_df$hypothesis_type)
#' # specific_candidate  unreferenced_species  unreferenced_genus
#' }
#'
#' @importFrom TaxaTools create_taxon_names extended_ranks
#' @importFrom dplyr bind_rows
#' @importFrom stats median
#' @export
unreferenced_candidates <- function(match_df,
                                    rank_system = NULL,
                                    rings = c("auto", "per_clade", "anchor", "all_ranks"),
                                    reference_species = NULL) {
  # ---- validate ---------------------------------------------------------------
  if (!is.data.frame(match_df)) {
    stop("`match_df` must be a data frame.", call. = FALSE)
  }
  rings_explicit <- !missing(rings)
  rings <- match.arg(rings)
  if (!is.null(reference_species)) {
    if (!is.character(reference_species)) {
      stop("`reference_species` must be NULL or a character vector of species names.", call. = FALSE)
    }
    reference_species <- unique(trimws(reference_species[!is.na(reference_species)]))
    reference_species <- reference_species[nzchar(reference_species)]
    if (length(reference_species) == 0L) {
      stop("`reference_species` holds no species name; pass NULL when the label set is unknown.",
        call. = FALSE
      )
    }
  }
  names(match_df) <- tolower(names(match_df))

  required <- c("observation_id", "taxon_name", "taxon_name_rank")
  missing_cols <- setdiff(required, names(match_df))
  if (length(missing_cols) > 0L) {
    stop(sprintf(
      "`match_df` is missing required column(s): %s",
      paste(missing_cols, collapse = ", ")
    ), call. = FALSE)
  }

  # ---- auto-detect rank_system ------------------------------------------------
  if (is.null(rank_system)) {
    canonical <- TaxaTools::extended_ranks
    df_lower <- tolower(names(match_df))
    found_lower <- intersect(canonical, df_lower)
    rank_system <- names(match_df)[match(found_lower, df_lower)]
    if (length(rank_system) < 2L) {
      stop(
        "Could not auto-detect `rank_system` (need >= 2 rank columns). ",
        "Supply it explicitly, e.g. rank_system = c(\"family\", \"genus\", \"species\").",
        call. = FALSE
      )
    }
    message(sprintf(
      "unreferenced_candidates: detected rank_system: %s",
      paste(rank_system, collapse = ", ")
    ))
  } else {
    if (!is.character(rank_system) || length(rank_system) < 2L) {
      stop("`rank_system` must be a character vector with at least 2 ranks.",
        call. = FALSE
      )
    }
  }
  rank_cols <- tolower(rank_system)

  # ---- resolve rings = "auto" -------------------------------------------------
  # One fact about the inputs decides it: is the label set known? (Kevin 12-30, review rc1 F4 "#4 b": all_ranks
  # only when it is; without it the pre-12-30 anchor rows, so existing calls are unchanged.)
  auto_choice <- if (is.null(reference_species)) "anchor" else "all_ranks"
  if (rings == "auto") {
    rings <- auto_choice
    if (rings == "all_ranks") {
      message(
        "unreferenced_candidates: rings = \"auto\" chose \"all_ranks\" because reference_species was supplied (",
        length(reference_species), " species): with the label set known, the species missing from it can be ",
        "told apart, so a ring is added at every rank above species. Pass rings = \"anchor\" for the one ring ",
        "per rank next to the best candidate."
      )
    } else {
      message(
        "unreferenced_candidates: rings = \"auto\" chose \"anchor\" because no reference_species was supplied: ",
        "the label set is unknown, so only the rings next to the best candidate are added (the rows before ",
        "30 Dec 2026). Supply reference_species (the species your classifier or reference covers) for rings at ",
        "every rank, or pass rings explicitly."
      )
    }
  } else if (rings_explicit && rings != auto_choice) {
    message(sprintf(
      "unreferenced_candidates: rings = \"%s\" given and used; auto would choose \"%s\" (%s).",
      rings, auto_choice, if (is.null(reference_species)) "no reference_species" else "reference_species supplied"
    ))
  }

  # ---- mark original rows as specific_candidate ------------------------------
  if (nrow(match_df) == 0L) {
    message("unreferenced_candidates: `match_df` has no rows; no rings added.")
    if (!"hypothesis_type" %in% names(match_df)) match_df$hypothesis_type <- character(0)
    match_df$rings_mode <- character(0)
    attr(match_df, "referenced_names") <- if (is.null(reference_species)) character(0) else reference_species
    attr(match_df, "referenced_names_source") <- if (is.null(reference_species)) "observed_labels" else "reference_species"
    return(match_df)
  }
  if (!"hypothesis_type" %in% names(match_df)) {
    match_df$hypothesis_type <- "specific_candidate"
  } else {
    is_na_ht <- is.na(match_df$hypothesis_type)
    if (any(is_na_ht)) {
      match_df$hypothesis_type[is_na_ht] <- "specific_candidate"
    }
  }

  finest <- rank_cols[length(rank_cols)]
  second <- if (length(rank_cols) >= 2L) rank_cols[length(rank_cols) - 1L] else NULL
  has_score <- "score_original" %in% names(match_df)
  has_restored <- "is_restored" %in% names(match_df)

  # A ring is never a restored candidate, whichever candidate anchors it.
  .ring_row_clean <- function(row) {
    if (has_score) row$score_original <- NA_real_
    if (has_restored) row$is_restored <- FALSE
    for (cc in intersect(c("restoration_basis", "restored_score_source", "mimic_of", "mimic_source"), names(row))) {
      row[[cc]] <- NA_character_
    }
    row
  }
  # Anchor among a set of candidate rows: highest median score_original per
  # taxon, first row of that taxon; first row if no scores. `legacy` keeps the
  # 1.0 selection (`==`) byte for byte for rings = "anchor".
  .anchor_of <- function(rows, legacy = FALSE) {
    if (has_score && !all(is.na(rows$score_original))) {
      by_taxon <- tapply(
        rows$score_original, rows$taxon_name,
        function(x) stats::median(x, na.rm = TRUE)
      )
      best_taxon <- names(which.max(by_taxon))
      sel <- if (legacy) rows$taxon_name == best_taxon else rows$taxon_name %in% best_taxon
      rows[sel, , drop = FALSE][1L, ]
    } else {
      rows[1L, , drop = FALSE]
    }
  }
  .usable <- function(v) {
    !is.na(v) & nzchar(trimws(as.character(v))) & !.is_placeholder_rank(v)
  }

  obs_ids <- unique(match_df$observation_id[!is.na(match_df$observation_id)])
  extra_rows <- list()

  if (rings == "anchor") {
    # ---- TaxaLikely 1.0 rows: two rings from the observation's best candidate ----
    for (sid in obs_ids) {
      h1_rows <- match_df[
        !is.na(match_df$observation_id) &
          match_df$observation_id == sid &
          match_df$hypothesis_type == "specific_candidate", ,
        drop = FALSE
      ]
      if (nrow(h1_rows) == 0L) next
      anchor_row <- .anchor_of(h1_rows, legacy = TRUE)

      # H2: unreferenced_species -- finest rank -> NA
      if (finest %in% names(anchor_row)) {
        row_h2 <- anchor_row
        row_h2[[finest]] <- NA_character_
        ec <- intersect(rank_cols, names(row_h2))
        row_h2 <- TaxaTools::create_taxon_names(row_h2, ec)
        row_h2$hypothesis_type <- "unreferenced_species"
        extra_rows[[length(extra_rows) + 1L]] <- .ring_row_clean(row_h2)
      }

      # H3: unreferenced_genus -- two finest ranks -> NA
      if (!is.null(second) && second %in% names(anchor_row)) {
        row_h3 <- anchor_row
        if (finest %in% names(row_h3)) row_h3[[finest]] <- NA_character_
        row_h3[[second]] <- NA_character_
        ec <- intersect(rank_cols, names(row_h3))
        row_h3 <- TaxaTools::create_taxon_names(row_h3, ec)
        row_h3$hypothesis_type <- "unreferenced_genus"
        extra_rows[[length(extra_rows) + 1L]] <- .ring_row_clean(row_h3)
      }
    }
  } else {
    # ---- per_clade / all_ranks: one ring per (observation, rank, clade) -------
    n_r <- length(rank_cols)
    ring_idx <- if (rings == "per_clade") {
      seq.int(max(1L, n_r - 2L), n_r - 1L) # the two ranks above the finest
    } else {
      seq_len(n_r - 1L) # every rank coarser than the finest
    }
    ring_idx <- ring_idx[rank_cols[ring_idx] %in% names(match_df)]
    .ring_type <- function(i) {
      if (i == n_r - 1L) {
        "unreferenced_species"
      } else if (i == n_r - 2L) {
        "unreferenced_genus"
      } else {
        paste0("unreferenced_", rank_cols[i + 1L])
      }
    }
    family_possible <- n_r >= 3L && rank_cols[n_r - 2L] %in% names(match_df)
    if (!family_possible) {
      message(
        "unreferenced_candidates: genus rings only: family and coarser rings need a ",
        "family (or coarser) column in match_df and rank_system ",
        "(TaxaTools::fill_higher_ranks() adds them for classifier output)."
      )
    }
    for (sid in obs_ids) {
      h1_rows <- match_df[
        !is.na(match_df$observation_id) &
          match_df$observation_id == sid &
          match_df$hypothesis_type == "specific_candidate", ,
        drop = FALSE
      ]
      if (nrow(h1_rows) == 0L) next
      for (i in rev(ring_idx)) { # genus rings first, then family, then coarser
        r <- rank_cols[i]
        v <- as.character(h1_rows[[r]])
        ok <- .usable(v)
        if (!any(ok)) next
        clades <- unique(v[ok])
        finer <- rank_cols[seq_len(n_r) > i]
        for (cl in clades) {
          anchor_row <- .anchor_of(h1_rows[ok & v == cl, , drop = FALSE])
          rw <- anchor_row
          for (fc in intersect(finer, names(rw))) rw[[fc]] <- NA_character_
          ec <- intersect(rank_cols, names(rw))
          rw <- TaxaTools::create_taxon_names(rw, ec)
          rw$hypothesis_type <- .ring_type(i)
          extra_rows[[length(extra_rows) + 1L]] <- .ring_row_clean(rw)
        }
      }
    }
  }

  out <- if (length(extra_rows) > 0L) {
    dplyr::bind_rows(match_df, extra_rows)
  } else {
    match_df
  }
  out$rings_mode <- rings

  # ---- referenced names: the label set, or its observed lower bound ----------
  if (!is.null(reference_species)) {
    attr(out, "referenced_names") <- reference_species
    attr(out, "referenced_names_source") <- "reference_species"
  } else {
    cand <- match_df[match_df$hypothesis_type %in% "specific_candidate", , drop = FALSE]
    sp <- if (finest %in% names(cand)) {
      as.character(cand[[finest]])
    } else {
      as.character(cand$taxon_name[cand$taxon_name_rank %in% finest])
    }
    sp <- unique(trimws(sp[!is.na(sp) & nzchar(trimws(sp))]))
    attr(out, "referenced_names") <- sort(sp)
    attr(out, "referenced_names_source") <- "observed_labels"
    if (rings == "all_ranks") {
      message(sprintf(
        paste0(
          "unreferenced_candidates: no label set supplied; the %d species label(s) returned as ",
          "candidates are a LOWER bound on it (attr(result, \"referenced_names\")), to pass as ",
          "referenced_names to TaxaAssign::add_unreferenced_prior_mass()."
        ),
        length(sp)
      ))
    }
  }
  out
}

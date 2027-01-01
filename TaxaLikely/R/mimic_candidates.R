# ==============================================================================
# add_mimic_candidates()
# ==============================================================================

#' Add the listed look-alikes of each candidate as restored candidate rows
#'
#' The fallback for a known resemblance across clades, which no relatedness
#' ring can reach: a Batesian mimic and its model (a hoverfly that a
#' classifier scores as a wasp), a vocal mimic, a cryptic pair, two taxa a
#' marker cannot separate. Given a confusion-pairs table (the
#' `TaxaMatch::as_confusion_pairs()` schema: the user's own pairs, reviewed
#' pairs from `TaxaMatch::confusion_pairs_from_review()`, or a model's
#' measured `Confusion_Lookup`), each observation that holds taxon A as a
#' candidate and does not hold its listed partner B gets one row for B.
#'
#' @section Score:
#' B gets A's score. By definition the classifier or marker cannot separate
#' the pair, so the evidence is tied and the prior decides between them.
#' (A measured confusion profile is the measured version of this tie; until
#' evaluation reads one, the tie is used for every source.)
#'
#' @section The restore contract:
#' The added rows are restored candidates: `is_restored = TRUE`,
#' `restoration_basis = "user_mimic"`, `restored_score_source =
#' "imputed_partner"`, `mimic_of` = A and `mimic_source` = the pair's
#' `source`. Existing rows get `is_restored = FALSE` when the column was
#' absent. So `calibrate_query_noise()` never trains on them, and
#' `TaxaAssign::posterior_consensus(bar_restored_species = TRUE)` bars B from
#' the species call: a tie backs off to the pair's common node. Without the
#' bar (its default) B can win the species call through the prior alone.
#' With the bar, a cross-genus partner still forms its own genus node, so a
#' genus call can name B's genus on tied evidence and the prior.
#'
#' @section Lineage of an added row:
#' B's rank columns are taken from a row where B is itself a candidate
#' anywhere in `match_obj`; otherwise its genus is the binomial's first word,
#' the coarser ranks are A's when the two share that genus, and `NA` when
#' they do not (counted in a message; fill them with
#' `TaxaTools::fill_higher_ranks()` before calling).
#'
#' @section Names:
#' Pairs are matched to candidates by name (case and surrounding blanks
#' ignored). With `name_groups` they are matched by candidate label
#' ([TaxaTools::taxaid_name_label()]), so a pair listed under a synonym of a
#' candidate's name meets it, and a partner already present under a synonym
#' is not added again. The added row keeps the pair's name for the partner.
#'
#' @param match_obj Data frame: candidates, one row per `observation_id` x
#'   taxon (before [unreferenced_candidates()] / [assign_scores()] or
#'   [evaluate_likelihoods()]). Must contain `observation_id_col` and
#'   `taxon_name`. If it carries `hypothesis_type`, only
#'   `"specific_candidate"` rows seed partners.
#' @param mimic_pairs Confusion-pairs data frame (at least `taxon_a`,
#'   `taxon_b`; `direction` defaults to `"both"`, `source` to `"user"`), or
#'   `NULL` (the function returns `match_obj` unchanged, with a message).
#' @param score_col Character. The score column copied from A to B. Default
#'   `"score_original"`.
#' @param observation_id_col Character. Default `"observation_id"`.
#' @param data_type `NULL` (default: use every row) or the run's data type
#'   (`"sequence"`, `"image"`, `"acoustic"`): rows of `mimic_pairs` whose
#'   `data_type` is set and differs are ignored, with a count message.
#' @param verbose Logical (default `TRUE`).
#' @param name_groups `NULL` (default: names as given, case ignored) or the
#'   run's name groups ([TaxaTools::taxaid_name_links()], or a data frame with
#'   `name` and `candidate`); see `@section Names`.
#' @return `match_obj` with the partner rows appended and the restore
#'   columns described above. `attr(result, "n_mimic_rows_added")` counts
#'   them. With no pair or no row to act on, `match_obj` is returned
#'   unchanged (identical), with a message.
#' @seealso `TaxaMatch::as_confusion_pairs()`, `TaxaMatch::read_confusion_pairs()`,
#'   [unreferenced_candidates()], [expand_unreferenced_hypotheses()]
#'   (its `unreferenced_unreachable` attribute lists the species no ring can
#'   reach, the usual candidates for a pair)
#' @examples
#' m <- data.frame(observation_id = "IMG_1", taxon_name = "Vespula alpha",
#'   taxon_name_rank = "species", genus = "Vespula", family = "Vespidae",
#'   species = "Vespula alpha", score_original = 0.9)
#' add_mimic_candidates(m, data.frame(taxon_a = "Vespula alpha", taxon_b = "Syrphus mimicus"))
#' @export
add_mimic_candidates <- function(match_obj,
                                 mimic_pairs,
                                 score_col = "score_original",
                                 observation_id_col = "observation_id",
                                 data_type = NULL,
                                 verbose = TRUE,
                                 name_groups = NULL) {
  lab <- if (is.null(name_groups)) identity else function(x) TaxaTools::taxaid_name_label(x, name_groups)
  if (!is.null(name_groups)) lab(character(0)) # validates the groups
  .say <- function(...) if (isTRUE(verbose)) message(...)
  if (!is.data.frame(match_obj)) stop("match_obj must be a data frame.", call. = FALSE)
  if (is.null(mimic_pairs)) {
    .say("add_mimic_candidates: no mimic_pairs; match_obj returned unchanged.")
    return(match_obj)
  }
  need <- c(observation_id_col, "taxon_name")
  miss <- setdiff(need, names(match_obj))
  if (length(miss) > 0L) {
    stop(sprintf("match_obj is missing column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
  }
  if (!score_col %in% names(match_obj)) {
    stop(sprintf("score_col '%s' not found in match_obj.", score_col), call. = FALSE)
  }
  if (!is.null(data_type) && (!is.character(data_type) || length(data_type) != 1L ||
    !data_type %in% c("sequence", "image", "acoustic"))) {
    stop("data_type must be NULL or one of \"sequence\", \"image\", \"acoustic\".", call. = FALSE)
  }
  pairs <- TaxaMatch::as_confusion_pairs(mimic_pairs)
  if (!is.null(data_type)) {
    off <- !is.na(pairs$data_type) & pairs$data_type != data_type
    if (any(off)) {
      message(sprintf(
        "add_mimic_candidates: %d pair row(s) for another data_type (not \"%s\") ignored.",
        sum(off), data_type
      ))
      pairs <- pairs[!off, , drop = FALSE]
    }
  }

  if (nrow(pairs) == 0L || nrow(match_obj) == 0L) {
    .say(sprintf(
      "add_mimic_candidates: %s; match_obj returned unchanged.",
      if (nrow(pairs) == 0L) "no mimic pairs apply" else "match_obj has no rows"
    ))
    return(match_obj)
  }
  # restore columns, FALSE/NA on the rows already there
  if (!"is_restored" %in% names(match_obj)) match_obj$is_restored <- rep(FALSE, nrow(match_obj))
  for (cc in c("restoration_basis", "restored_score_source", "mimic_of", "mimic_source")) {
    if (!cc %in% names(match_obj)) match_obj[[cc]] <- rep(NA_character_, nrow(match_obj))
  }

  # directed edges: when `from` is a candidate, add `to`
  ab <- pairs$direction %in% c("both", "a_to_b")
  ba <- pairs$direction %in% c("both", "b_to_a")
  edges <- data.frame(
    from = c(pairs$taxon_a[ab], pairs$taxon_b[ba]),
    to = c(pairs$taxon_b[ab], pairs$taxon_a[ba]),
    source = c(pairs$source[ab], pairs$source[ba]),
    stringsAsFactors = FALSE
  )
  ek <- paste(tolower(lab(edges$from)), tolower(lab(edges$to)), sep = "\r")
  edges$source <- vapply(ek, function(k) paste(sort(unique(edges$source[ek == k])), collapse = "|"), character(1), USE.NAMES = FALSE)
  edges <- edges[!duplicated(ek), , drop = FALSE]

  rank_cols <- intersect(TaxaTools::extended_ranks, names(match_obj))
  finer_than_genus <- if ("genus" %in% rank_cols) rank_cols[seq_along(rank_cols) > match("genus", rank_cols)] else character(0)
  coarser_than_genus <- if ("genus" %in% rank_cols) rank_cols[seq_along(rank_cols) < match("genus", rank_cols)] else rank_cols
  is_cand <- if ("hypothesis_type" %in% names(match_obj)) {
    match_obj$hypothesis_type %in% "specific_candidate" | is.na(match_obj$hypothesis_type)
  } else {
    rep(TRUE, nrow(match_obj))
  }
  name_lc <- tolower(trimws(lab(as.character(match_obj$taxon_name))))
  oid <- as.character(match_obj[[observation_id_col]])
  added <- list()
  n_no_lineage <- 0L
  for (sid in unique(oid[is_cand & !is.na(oid)])) {
    rows_i <- which(is_cand & oid %in% sid)
    here <- unique(name_lc[rows_i])
    for (e in seq_len(nrow(edges))) {
      f <- tolower(trimws(lab(edges$from[e])))
      t <- tolower(trimws(lab(edges$to[e])))
      if (!f %in% here || t %in% here) next
      fr <- rows_i[name_lc[rows_i] == f]
      sc <- suppressWarnings(stats::median(as.numeric(match_obj[[score_col]][fr]), na.rm = TRUE))
      best <- fr[order(-ifelse(is.na(match_obj[[score_col]][fr]), -Inf, match_obj[[score_col]][fr]))][1L]
      nr <- match_obj[best, , drop = FALSE]
      nr$taxon_name <- edges$to[e]
      if ("taxon_name_rank" %in% names(nr)) nr$taxon_name_rank <- "species"
      if ("species" %in% names(nr)) nr$species <- edges$to[e]
      nr[[score_col]] <- if (is.finite(sc)) sc else NA_real_
      # lineage: B's own row anywhere, else the binomial genus (+ A's coarser ranks if same genus)
      own <- which(name_lc == t & is_cand)
      if (length(own) > 0L) {
        for (rc in rank_cols) nr[[rc]] <- match_obj[[rc]][own[1L]]
      } else if (length(rank_cols) > 0L) {
        g_to <- if (grepl(" ", edges$to[e])) sub(" .*$", "", trimws(edges$to[e])) else NA_character_
        g_from <- if ("genus" %in% rank_cols) as.character(nr$genus) else NA_character_
        same_genus <- !is.na(g_to) && !is.na(g_from) && tolower(g_to) == tolower(g_from)
        if ("genus" %in% rank_cols) nr$genus <- g_to
        for (rc in setdiff(finer_than_genus, "species")) nr[[rc]] <- NA_character_
        if (!same_genus && length(coarser_than_genus) > 0L) {
          for (rc in coarser_than_genus) nr[[rc]] <- NA_character_
          n_no_lineage <- n_no_lineage + 1L
        }
      }
      nr$is_restored <- TRUE
      nr$restoration_basis <- "user_mimic"
      nr$restored_score_source <- "imputed_partner"
      nr$mimic_of <- as.character(match_obj$taxon_name[best])
      nr$mimic_source <- edges$source[e]
      added[[length(added) + 1L]] <- nr
      here <- c(here, t)
    }
  }
  n_add <- length(added)
  out <- if (n_add > 0L) dplyr::bind_rows(match_obj, added) else match_obj
  if (n_no_lineage > 0L) {
    message(sprintf(
      "add_mimic_candidates: %d added row(s) have no lineage above genus (partner never a candidate, different genus); fill it with TaxaTools::fill_higher_ranks().",
      n_no_lineage
    ))
  }
  .say(sprintf(
    "add_mimic_candidates: %d partner row(s) added from %d pair row(s); each takes its partner's score (tied evidence: the prior decides).",
    n_add, nrow(pairs)
  ))
  attr(out, "n_mimic_rows_added") <- n_add
  out
}

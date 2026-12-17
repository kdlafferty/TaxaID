# Local records for habitat_site_weights(): within r km of any site location,
# and coordinate uncertainty <= 1000 r m or missing.
.local_records <- function(occ, r, sites) {
  ll <- c("decimalLatitude", "decimalLongitude")
  if (!all(ll %in% names(occ))) {
    stop("local_radius_km needs decimalLatitude and decimalLongitude in occurrence_data.")
  }
  if (!is.data.frame(sites) || !all(ll %in% names(sites)) || nrow(sites) < 1L ||
      !all(is.finite(as.numeric(sites$decimalLatitude))) || !all(is.finite(as.numeric(sites$decimalLongitude)))) {
    stop("site_coords must be a data frame with finite decimalLatitude and decimalLongitude, one row per site location.")
  }
  la <- as.numeric(occ$decimalLatitude)
  lo <- as.numeric(occ$decimalLongitude)
  d <- rep(Inf, length(la))
  for (i in seq_len(nrow(sites))) {
    la0 <- as.numeric(sites$decimalLatitude[i])
    lo0 <- as.numeric(sites$decimalLongitude[i])
    di <- 6371 * sqrt((pi / 180 * (la - la0))^2 + (pi / 180 * (lo - lo0) * cos(pi / 180 * la0))^2)
    d <- pmin(d, di)
  }
  uc <- "coordinateUncertaintyInMeters"
  if (uc %in% names(occ)) {
    u <- suppressWarnings(as.numeric(occ[[uc]]))
  } else {
    message("habitat_site_weights: occurrence_data has no coordinateUncertaintyInMeters column; every record is treated as having no stated uncertainty.")
    u <- rep(NA_real_, length(la))
  }
  !is.na(d) & d <= r & (is.na(u) | u <= 1000 * r)
}

#' Per-record site weights from a habitat lookup
#'
#' The weight a taxon's occurrence records carry in a site prior: its
#' affinity for the site's own habitat parts. For each taxon, `p_site` is the
#' sum of its `site_parts` scores in `habitat_lookup`, and the weight is
#' `max(p_site, f)`. The floor `f` is `floor` when given, else
#' `min(0.05, smallest positive p_site in the lookup)`, so a taxon scored 0 at
#' the site's parts keeps a small weight rather than none. A taxon with no
#' score -- no lookup row, or a missing value in any of its site parts -- gets
#' the median `p_site` over the scored taxa that have a record in
#' `site_habitat` (`missing = "median"`), or 1 (`missing = "one"`, kept for
#' sensitivity analysis).
#'
#' Pass the result as a column of `occurrence_data` to
#' `TaxaExpect::estimate_kernel_priors()` and
#' `TaxaExpect::calibrate_kernel_bandwidth()` through their `site_weight_col`.
#'
#' **Inputs; behaviour without them.** Needs a habitat lookup with part
#' columns and the names of the site's parts. Without them no weights are
#' computed and the prior is unweighted. Any dataset that supplies a lookup
#' is weighted: a taxon with partial affinity for the site's parts has its
#' in-stratum records down-weighted. Cost: one pass over the records.
#'
#' **Local records.** With `local_radius_km` and `site_coords`, a record
#' within `local_radius_km` of ANY site location keeps weight 1 whatever its
#' taxon's score: a species recorded at the site is local by definition, and
#' short-distance bleed from adjacent habitat is kept. Pass every sample
#' location of the run; with none, the study centroid as a one-row data frame.
#' Distance is equirectangular, in km. A record counts as local only when its
#' `coordinateUncertaintyInMeters` is at most `1000 * local_radius_km` or
#' missing; a record with no coordinates is not local. Without these
#' arguments the weights do not depend on coordinates. Cost: one distance per
#' record and site location.
#'
#' @param occurrence_data Data frame of occurrence records, with `taxon_col`
#'   and `habitat_col`.
#' @param habitat_lookup Data frame from [build_habitat_lookup()] (optionally
#'   after [apply_habitat_overrides()]), one row per taxon, with `taxon_col`
#'   and the `site_parts` columns.
#' @param site_parts Character. The lookup columns that make up the site's
#'   habitat (for example an estuary site's lagoon and stream-mouth parts).
#' @param site_habitat Character. The site stratum label in `habitat_col`,
#'   used only to choose the taxa the median is taken over.
#' @param floor `NULL` (default: derived as above) or a number in `[0, 1]`.
#' @param missing `"median"` (default) or `"one"`: the weight of a taxon with
#'   no score.
#' @param taxon_col,habitat_col Column names in `occurrence_data`;
#'   `taxon_col` is also the lookup's taxon column.
#' @param local_radius_km `NULL` (default: no local rule) or a positive
#'   number: the radius, in km, within which a record keeps weight 1. Needs
#'   `site_coords`, and `decimalLatitude` and `decimalLongitude` in
#'   `occurrence_data`; `coordinateUncertaintyInMeters` is used when present
#'   (when absent, every record is treated as having no stated uncertainty,
#'   with a message).
#' @param site_coords `NULL` (default) or a data frame with
#'   `decimalLatitude` and `decimalLongitude`, one row per site location.
#' @param site_mix `NULL` (default) or a data frame with columns `node_id`
#'   (habitat tree nodes, internal nodes allowed) and `share` (>= 0, summing to
#'   1). With a mix, pass `site_parts = NULL`: `p_site` is the share-weighted sum
#'   of the taxon's ABSOLUTE node ratings (a [build_habitat_lookup()] table built
#'   with `habitat_tree`), and `site_habitat` may be several nodes, a record being
#'   in the stratum when its `habitat_col` node lies at or under one of them
#'   ([habitat_matches()]). An internal node with share 1 gives exactly the old
#'   sum over its tips. The floor, median and local rules are unchanged.
#' @return A numeric vector, one weight per row of `occurrence_data`, with
#'   attributes `f` (the floor used), `median`, `taxa_no_score` (occurring
#'   taxa with no score) and `table` (per occurring taxon: `p_site`, `weight`
#'   and the `rule` that set it: `"score"`, `"floor"`, `"missing_median"` or
#'   `"missing_one"`). With the local rule, `table` gains `n_local` (each
#'   taxon's local records) and the vector gains attribute `local` (one
#'   logical per record).
#' @examples
#' lk <- data.frame(taxon_name = c("a", "b"), Estuary = c(0.6, 0), Reef = c(0.4, 1))
#' occ <- data.frame(taxon_name = c("a", "b", "c"), main_habitat = "Estuary")
#' habitat_site_weights(occ, lk, "Estuary", "Estuary")
#' @seealso [apply_habitat_overrides()]
#' @export
habitat_site_weights <- function(occurrence_data,
                                 habitat_lookup,
                                 site_parts,
                                 site_habitat,
                                 floor = NULL,
                                 missing = c("median", "one"),
                                 taxon_col = "taxon_name",
                                 habitat_col = "main_habitat",
                                 local_radius_km = NULL,
                                 site_coords = NULL,
                                 site_mix = NULL) {
  missing <- match.arg(missing)
  if (!is.data.frame(occurrence_data) || !all(c(taxon_col, habitat_col) %in% names(occurrence_data))) {
    stop(sprintf("occurrence_data must be a data frame with columns '%s' and '%s'.", taxon_col, habitat_col))
  }
  if (!is.data.frame(habitat_lookup) || !taxon_col %in% names(habitat_lookup)) {
    stop(sprintf("habitat_lookup must be a data frame with column '%s'.", taxon_col))
  }
  if (!is.null(site_mix)) {
    if (!is.null(site_parts)) stop("habitat_site_weights: give site_parts OR site_mix, not both (pass site_parts = NULL with a mix).")
    if (!is.data.frame(site_mix) || !all(c("node_id", "share") %in% names(site_mix)) || nrow(site_mix) < 1L) {
      stop("habitat_site_weights: site_mix must be a data frame with columns node_id and share, at least one row.")
    }
    sh <- suppressWarnings(as.numeric(site_mix$share))
    if (anyNA(sh) || any(sh < 0)) stop("habitat_site_weights: every site_mix share must be a number >= 0.")
    if (abs(sum(sh) - 1) > 1e-6) stop(sprintf("habitat_site_weights: site_mix shares must sum to 1 (they sum to %.4g).", sum(sh)))
    unk <- setdiff(as.character(site_mix$node_id), names(habitat_lookup))
    if (length(unk)) stop(sprintf("habitat_site_weights: site_mix node(s) not in habitat_lookup: %s", paste(unk, collapse = ", ")))
  } else if (!is.character(site_parts) || length(site_parts) < 1L || !all(site_parts %in% names(habitat_lookup))) {
    stop(sprintf("site_parts not found in habitat_lookup: %s",
                 paste(setdiff(site_parts, names(habitat_lookup)), collapse = ", ")))
  }
  if (!is.null(floor) && (!is.numeric(floor) || length(floor) != 1L || is.na(floor) || floor < 0 || floor > 1)) {
    stop("floor must be NULL or a single number in [0, 1].")
  }
  if (is.null(local_radius_km) != is.null(site_coords)) {
    stop("local_radius_km and site_coords must be given together.")
  }
  if (!is.null(local_radius_km) && (!is.numeric(local_radius_km) || length(local_radius_km) != 1L ||
                                    !is.finite(local_radius_km) || local_radius_km <= 0)) {
    stop("local_radius_km must be NULL or a single positive number (km).")
  }
  lk_tx <- as.character(habitat_lookup[[taxon_col]])
  if (anyDuplicated(lk_tx)) {
    stop(sprintf("habitat_lookup has duplicate taxa: %s", paste(unique(lk_tx[duplicated(lk_tx)]), collapse = ", ")))
  }
  if (is.null(site_mix)) {
    m <- as.matrix(habitat_lookup[, site_parts, drop = FALSE])
    storage.mode(m) <- "double"
    p_site <- stats::setNames(rowSums(m), lk_tx) # NA when any site part is NA: no score
  } else {
    # p_site = sum(share x absolute node rating); NA when any mixed node is NA (no score)
    m <- as.matrix(habitat_lookup[, as.character(site_mix$node_id), drop = FALSE])
    storage.mode(m) <- "double"
    p_site <- stats::setNames(as.numeric(m %*% sh), lk_tx)
  }
  pos <- p_site[is.finite(p_site) & p_site > 0]
  f <- if (!is.null(floor)) floor else min(0.05, if (length(pos)) min(pos) else 0.05)

  tx <- as.character(occurrence_data[[taxon_col]])
  occ_tx <- unique(tx[!is.na(tx)])
  in_st <- unique(tx[if (is.null(site_mix)) {
    as.character(occurrence_data[[habitat_col]]) %in% site_habitat
  } else {
    habitat_matches(occurrence_data[[habitat_col]], site_habitat)   # by ancestry: tree node ids are hierarchical
  }])
  scored_in <- intersect(in_st, names(p_site)[is.finite(p_site)])
  med <- if (length(scored_in)) stats::median(p_site[scored_in]) else NA_real_
  if (missing == "median" && is.na(med) && any(!occ_tx %in% names(p_site)[is.finite(p_site)])) {
    stop("habitat_site_weights: no scored taxon has a record in site_habitat, so the median for unscored taxa is undefined.")
  }

  ps <- unname(p_site[occ_tx])
  has <- is.finite(ps)
  w_tx <- ifelse(has, pmax(ps, f), if (missing == "median") med else 1)
  rule <- ifelse(!has, paste0("missing_", missing), ifelse(ps >= f, "score", "floor"))
  tab <- data.frame(taxon_name = occ_tx, p_site = ps, weight = w_tx, rule = rule, stringsAsFactors = FALSE)
  w <- unname(stats::setNames(w_tx, occ_tx)[tx])
  if (anyNA(w)) stop("habitat_site_weights: occurrence_data has records with a missing taxon name.")
  loc <- NULL
  if (!is.null(local_radius_km)) {
    loc <- .local_records(occurrence_data, local_radius_km, site_coords)
    w[loc] <- 1
    tab$n_local <- as.integer(vapply(occ_tx, function(t) sum(loc & tx == t), numeric(1)))
    message(sprintf("habitat_site_weights: %d of %d records within %.4g km of a site location keep weight 1.",
                    sum(loc), length(loc), local_radius_km))
  }
  message(sprintf(
    "habitat_site_weights: %d taxa; floor f = %.4g; %d at the floor; %d with no score at weight %.4g (%s).",
    length(occ_tx), f, sum(rule == "floor"), sum(!has), if (missing == "median") med else 1, missing
  ))
  attr(w, "f") <- f
  attr(w, "median") <- med
  attr(w, "taxa_no_score") <- occ_tx[!has]
  attr(w, "table") <- tab
  if (!is.null(loc)) attr(w, "local") <- loc
  w
}

#' Apply analyst habitat overrides to a habitat lookup
#'
#' Sets named part weights for named taxa after the LLM, logged, without
#' touching the LLM cache. For each overridden taxon, the listed parts take
#' the override weights, and the taxon's unlisted parts (`Other_weight`
#' included) are rescaled proportionally to fill `1 - sum(listed)`. If the
#' unlisted parts sum to 0, the whole remainder goes to `Other_weight`. The
#' overridden rows' compound labels are re-derived from their parts with the
#' package's own rule, and their `habitat_breadth` recomputed. Other rows are
#' returned unchanged.
#'
#' The overrides file is a general input: the same function and CSV format
#' serve every dataset. Decide every override before the run that uses it,
#' pin the file, and disclose the rows.
#'
#' **Inputs; behaviour without them.** With `overrides = NULL` or zero rows,
#' the lookup is returned identical(). Cost: negligible.
#'
#' @param lookup Data frame from [build_habitat_lookup()].
#' @param overrides Data frame with columns `taxon_name`, `part`, `weight`,
#'   `reason`, `decided_by` and `date`, one row per (taxon, part), or `NULL`.
#' @param compounds `NULL` or a named list (compound label -> part labels),
#'   as declared in the habitat scheme. Compounds are not overridable parts.
#' @param compound_rule `"sum"` (default, capped at 1) or `"max"`, as in
#'   [build_habitat_lookup()].
#' @param part_cols `NULL` (default: the lookup's `habitat_cols` attribute
#'   minus the compounds) or the part columns, `Other_weight` included.
#' @param habitat_tree `NULL` (default: the lookup's `habitat_tree` attribute,
#'   if any) or a [habitat_tree()]. With a tree, the parts are its tips (the
#'   lookup's `habitat_cols`), an internal node is not overridable, and every
#'   internal node of an overridden row is re-derived as the sum of its tips.
#' @return The lookup with the overrides applied. Attribute `overrides`: one
#'   row per override with `old_weight` and `new_weight`. One message per
#'   overridden taxon.
#' @examples
#' lk <- data.frame(taxon_name = "a", Estuary = 0.5, Reef = 0.5, Other_weight = 0)
#' ov <- data.frame(taxon_name = "a", part = "Estuary", weight = 0.05, reason = "tide pools",
#'                  decided_by = "analyst", date = "2026-12-02")
#' apply_habitat_overrides(lk, ov, part_cols = c("Estuary", "Reef", "Other_weight"))
#' @seealso [habitat_site_weights()]
#' @export
apply_habitat_overrides <- function(lookup,
                                    overrides,
                                    compounds = NULL,
                                    compound_rule = c("sum", "max"),
                                    part_cols = NULL,
                                    habitat_tree = NULL) {
  compound_rule <- match.arg(compound_rule)
  if (is.null(overrides) || (is.data.frame(overrides) && nrow(overrides) == 0L)) return(lookup)
  need <- c("taxon_name", "part", "weight", "reason", "decided_by", "date")
  if (!is.data.frame(overrides) || !all(need %in% names(overrides))) {
    stop(sprintf("overrides must have columns %s; missing: %s", paste(need, collapse = ", "),
                 paste(setdiff(need, names(overrides)), collapse = ", ")))
  }
  hcols <- attr(lookup, "habitat_cols")
  if (is.null(part_cols)) {
    if (is.null(hcols)) {
      stop("apply_habitat_overrides: the lookup carries no 'habitat_cols' attribute; pass part_cols.")
    }
    part_cols <- setdiff(hcols, names(compounds))
  }
  if (!all(part_cols %in% names(lookup))) {
    stop(sprintf("part_cols not in the lookup: %s", paste(setdiff(part_cols, names(lookup)), collapse = ", ")))
  }
  ov_tx <- as.character(overrides$taxon_name)
  ov_part <- as.character(overrides$part)
  ov_w <- as.numeric(overrides$weight)
  bad_tx <- setdiff(ov_tx, as.character(lookup$taxon_name))
  if (length(bad_tx)) stop(sprintf("apply_habitat_overrides: taxa not in the lookup: %s", paste(bad_tx, collapse = ", ")))
  bad_p <- setdiff(ov_part, part_cols)
  if (length(bad_p)) {
    stop(sprintf("apply_habitat_overrides: not an overridable part (parts: %s): %s",
                 paste(part_cols, collapse = " | "), paste(bad_p, collapse = ", ")))
  }
  if (anyNA(ov_w) || any(ov_w < 0 | ov_w > 1)) stop("apply_habitat_overrides: every override weight must be in [0, 1].")
  if (anyDuplicated(paste(ov_tx, ov_part, sep = "\r"))) stop("apply_habitat_overrides: a (taxon, part) pair is listed twice.")

  out <- lookup
  log <- list()
  for (t in unique(ov_tx)) {
    i <- which(as.character(out$taxon_name) == t)
    if (length(i) != 1L) stop(sprintf("apply_habitat_overrides: taxon %s has %d lookup rows (need 1).", t, length(i)))
    j <- which(ov_tx == t)
    listed <- ov_part[j]
    rem <- 1 - sum(ov_w[j])
    if (rem < -1e-9) stop(sprintf("apply_habitat_overrides: %s: listed weights sum to %.4g > 1.", t, sum(ov_w[j])))
    rem <- max(rem, 0)
    unl <- setdiff(part_cols, listed)
    old <- vapply(part_cols, function(p) as.numeric(out[[p]][i]), numeric(1))
    su <- sum(old[unl], na.rm = TRUE)
    for (k in seq_along(j)) out[[listed[k]]][i] <- ov_w[j[k]]
    if (su > 0) {
      for (p in unl) out[[p]][i] <- if (is.na(old[[p]])) 0 else old[[p]] * rem / su
    } else {
      for (p in unl) out[[p]][i] <- 0
      if (!"Other_weight" %in% names(out)) {
        stop(sprintf("apply_habitat_overrides: %s: the unlisted parts sum to 0 and the lookup has no Other_weight to take the remainder.", t))
      }
      out[["Other_weight"]][i] <- out[["Other_weight"]][i] + rem
    }
    log[[length(log) + 1L]] <- data.frame(
      taxon_name = t, part = listed, old_weight = unname(old[listed]), new_weight = ov_w[j],
      reason = as.character(overrides$reason[j]), decided_by = as.character(overrides$decided_by[j]),
      date = as.character(overrides$date[j]), stringsAsFactors = FALSE
    )
    message(sprintf("apply_habitat_overrides: %s: %s (reason: %s; decided by %s, %s)", t,
                    paste(sprintf("%s %.3g -> %.3g", listed, old[listed], ov_w[j]), collapse = "; "),
                    paste(unique(overrides$reason[j]), collapse = " / "),
                    paste(unique(overrides$decided_by[j]), collapse = " / "),
                    paste(unique(overrides$date[j]), collapse = " / ")))
  }
  rows <- which(as.character(out$taxon_name) %in% ov_tx)
  # a tree lookup: every internal node of an overridden row is re-derived as the sum of its tips
  tr <- habitat_tree %||% attr(lookup, "habitat_tree")
  if (!is.null(tr)) {
    tr <- as_habitat_tree(tr)
    tips <- tr$node_id[!tr$node_id %in% tr$parent_id]
    for (nd in setdiff(tr$node_id, tips)) {
      if (!nd %in% names(out)) next
      under <- intersect(tips[startsWith(tips, paste0(nd, "."))], names(out))
      out[[nd]][rows] <- rowSums(as.matrix(out[rows, under, drop = FALSE]))
    }
  }
  if (length(compounds)) {
    sub <- .derive_compound_weights(out[rows, , drop = FALSE], compounds, compound_rule)
    for (cn in names(compounds)) out[[cn]][rows] <- sub[[cn]]
  }
  if ("habitat_breadth" %in% names(out)) {
    bcols <- setdiff(if (is.null(hcols)) c(part_cols, names(compounds)) else hcols, "Other_weight")
    out$habitat_breadth[rows] <- .compute_habitat_breadth(out[rows, , drop = FALSE], bcols)
  }
  attr(out, "overrides") <- do.call(rbind, log)
  out
}

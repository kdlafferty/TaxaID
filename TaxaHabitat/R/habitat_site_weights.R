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

# A site mix's checks (site_mix or declared_mix); returns it as node_id (character) + share (numeric).
.check_site_mix <- function(mix, lookup, what) {
  if (!is.data.frame(mix) || !all(c("node_id", "share") %in% names(mix)) || nrow(mix) < 1L) {
    stop(sprintf("habitat_site_weights: %s must be a data frame with columns node_id and share, at least one row.", what))
  }
  sh <- suppressWarnings(as.numeric(mix$share))
  if (anyNA(sh) || any(sh < 0)) stop(sprintf("habitat_site_weights: every %s share must be a number >= 0.", what))
  if (abs(sum(sh) - 1) > 1e-6) stop(sprintf("habitat_site_weights: %s shares must sum to 1 (they sum to %.4g).", what, sum(sh)))
  unk <- setdiff(as.character(mix$node_id), names(lookup))
  if (length(unk)) stop(sprintf("habitat_site_weights: %s node(s) not in habitat_lookup: %s", what, paste(unk, collapse = ", ")))
  data.frame(node_id = as.character(mix$node_id), share = sh, stringsAsFactors = FALSE)
}

# The habitat tips of a tree lookup: its part_cols attribute, else the tips of its habitat_tree attribute.
.lookup_tips <- function(lookup) {
  tips <- attr(lookup, "part_cols")
  if (is.null(tips) && !is.null(attr(lookup, "habitat_tree"))) {
    tr <- as_habitat_tree(attr(lookup, "habitat_tree"))
    tips <- tr$node_id[!tr$node_id %in% tr$parent_id]
  }
  tips <- as.character(tips)
  if (!length(tips) || !all(tips %in% names(lookup))) {
    stop("habitat_site_weights: the local default mix (site_parts = NULL, site_mix = NULL) needs a tree habitat lookup whose tips ",
         "are its columns (attribute 'part_cols' or 'habitat_tree', as build_habitat_lookup(habitat_tree =) writes them).")
  }
  tips
}

# The smoothed local default mix (SPEC_floor_f_r4 s.3): each species with >= 1 local record counts once; its tip vector is
# normalised to 1; share = (sum v + 1/K) / (n + 1). n = the local species with a usable vector (no NA tip, sum > 0).
.local_default_mix <- function(lookup, lk_tx, tx, loc, tips) {
  lsp <- sort(unique(tx[loc & !is.na(tx)]))
  v <- as.matrix(lookup[match(lsp, lk_tx), tips, drop = FALSE])
  storage.mode(v) <- "double"
  rs <- rowSums(v)
  ok <- !is.na(rs) & rs > 0
  vn <- v[ok, , drop = FALSE] / rs[ok]
  n <- sum(ok)
  list(mix = data.frame(node_id = tips, share = unname((colSums(vn) + 1 / length(tips)) / (n + 1)), stringsAsFactors = FALSE),
       n_species = as.integer(n))
}

# The q05 floor statistic (SPEC_floor_default_fK_r2): over LOCAL RECORDS, each record's species score h (p_site / max_share);
# records whose species has no usable score are excluded and counted.
.floor_q05 <- function(h, tx, loc) {
  if (is.null(loc)) return(list(q05 = NA_real_, n_records = 0L, n_excluded = 0L, n_species = 0L))
  rt <- tx[loc]
  hr <- unname(h[rt])
  ok <- is.finite(hr)
  list(q05 = if (any(ok)) unname(stats::quantile(hr[ok], 0.05, type = 7, names = FALSE)) else NA_real_,
       n_records = sum(ok), n_excluded = sum(!ok), n_species = length(unique(rt[ok])))
}

#' Per-record site weights from a habitat lookup
#'
#' The weight a taxon's occurrence records carry in a site prior: its
#' affinity for the site's own habitat. Three ways to give the site's habitat:
#'
#' * **`site_parts`** (flat lookup): `p_site` is the sum of the taxon's
#'   `site_parts` scores in `habitat_lookup`, and the weight is
#'   `max(p_site, f)`. The floor `f` is `floor` when given, else
#'   `min(0.05, smallest positive p_site in the lookup)`.
#' * **`site_mix`** (tree lookup; a user or declared mix): `p_site` is the
#'   share-weighted sum of the taxon's absolute node ratings, and the weight is
#'   normalised by the mix's largest share: `min(max(p_site / max_share, f), 1)`.
#'   `p_site / max_share` means the same thing under every mix, so one `f`
#'   does too; a one-node mix has `max_share` 1 and keeps the old weight.
#' * **Neither** (`site_parts = NULL`, `site_mix = NULL`): the smoothed local
#'   default mix. Each species with at least one local record (see below)
#'   counts once; its tip vector is normalised to 1, and a tip's share is
#'   `(sum v + 1/K) / (n + 1)`, K the lookup's tips and n the local species
#'   with a usable vector. With n >= 20 that mix is used; else `declared_mix`
#'   when given; else no habitat weighting (every record at weight 1). The
#'   weight is then as for `site_mix`.
#'
#' **The floor with a mix.** `f` is `floor` when given ("user"). Otherwise it
#' is the site's own: q05 is the 5th percentile (type 7), over the LOCAL
#' records, of each record's species score `p_site / max_share` under the mix
#' applied (records whose species has no usable score are excluded and
#' counted). With at least 50 such records, `f = min(q05, 0.30)` ("site q05" or
#' "cap 0.30"); with fewer, or without the local rule's arguments,
#' `f = 0.30` ("fallback 0.30 (n < 50)"). A taxon fully rated to one habitat
#' scores that habitat's share relative to the largest, so q05 is the weight
#' below which only 5% of the real local records fall: a habitat not recorded
#' locally gets about the benefit of the doubt the rarest recorded habitats get,
#' and one vagrant record does not set it. Limits: q05 is relative to the
#' lookup's tip split; the cap 0.30 and the fallback come from two fish eDNA
#' datasets; with the smoothed local mix the floor usually reaches the cap.
#'
#' A taxon with no score -- no lookup row, or a missing value in any of its
#' site parts or mix nodes -- gets the median score (on the same scale as the
#' weight) over the scored taxa that have a record in `site_habitat`
#' (`missing = "median"`; floored and capped at 1 with a mix), or 1
#' (`missing = "one"`, kept for sensitivity analysis).
#'
#' Pass the result as a column of `occurrence_data` to
#' `TaxaExpect::estimate_kernel_priors()` and
#' `TaxaExpect::calibrate_kernel_bandwidth()` through their `site_weight_col`.
#'
#' **Inputs; behaviour without them.** Needs a habitat lookup and the site's
#' parts, or a mix, or (for the local default) a tree lookup with the local
#' rule's arguments. Without a lookup no weights are computed and the prior is
#' unweighted. The local default and the site floor need only habitat-tagged
#' occurrence records with coordinates; no sequences. Cost: one pass over the
#' records, plus one distance per record and site location with the local rule.
#'
#' **Local records.** With `local_radius_km` and `site_coords`, a record
#' within `local_radius_km` of ANY site location keeps weight 1 whatever its
#' taxon's score: a species recorded at the site is local by definition, and
#' short-distance bleed from adjacent habitat is kept. The same records make
#' the local default mix and the site floor. Pass every sample location of the
#' run; with none, the study centroid as a one-row data frame. Distance is
#' equirectangular, in km. A record counts as local only when its
#' `coordinateUncertaintyInMeters` is at most `1000 * local_radius_km` or
#' missing; a record with no coordinates is not local. Without these
#' arguments the weights do not depend on coordinates.
#'
#' @param occurrence_data Data frame of occurrence records, with `taxon_col`
#'   and `habitat_col`.
#' @param habitat_lookup Data frame from [build_habitat_lookup()] (optionally
#'   after [apply_habitat_overrides()]), one row per taxon, with `taxon_col`
#'   and the `site_parts` columns.
#' @param site_parts Character. The lookup columns that make up the site's
#'   habitat (for example an estuary site's lagoon and stream-mouth parts), or
#'   `NULL` with a mix or for the local default mix.
#' @param site_habitat Character. The site stratum label in `habitat_col`,
#'   used only to choose the taxa the median is taken over.
#' @param floor `NULL` (default: derived as above) or a number in `[0, 1]`,
#'   the user's floor, which overrides the derived one.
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
#'   1): the user's or a declared mix, used as given. With a mix, pass
#'   `site_parts = NULL`: `p_site` is the share-weighted sum of the taxon's
#'   ABSOLUTE node ratings (a [build_habitat_lookup()] table built with
#'   `habitat_tree`), and `site_habitat` may be several nodes, a record being in
#'   the stratum when its `habitat_col` node lies at or under one of them
#'   ([habitat_matches()]). An internal node with share 1 gives exactly the old
#'   sum over its tips.
#' @param declared_mix `NULL` (default) or a mix in the same form as
#'   `site_mix`: used only with `site_parts = NULL` and `site_mix = NULL`, when
#'   the local default mix has fewer than 20 species.
#' @return A numeric vector, one weight per row of `occurrence_data`, with
#'   attributes `f` (the floor used; `NA` without weighting), `median`,
#'   `taxa_no_score` (occurring taxa with no score), `table` (per occurring
#'   taxon: `p_site`, `weight` and the `rule` that set it: `"score"`,
#'   `"floor"`, `"missing_median"`, `"missing_one"` or `"no_mix"`; with a mix
#'   also `h = p_site / max_share`), `mix` (the mix used, or `NULL`) and
#'   `floor`, a one-row data frame: `f`, `f_how` (`"site q05"`, `"cap 0.30"`,
#'   `"fallback 0.30 (n < 50)"`, `"user"`, `"old rule (no mix)"` or
#'   `"none (weight 1)"`), `q05`, `mix_source` (`"site_parts"`, `"user"`,
#'   `"local"`, `"declared"` or `"realm stratum at weight 1"`), `n_records`,
#'   `n_excluded` and `n_species` (the local records q05 is taken over),
#'   `n_mix_species` (the species the local default mix counted),
#'   `max_share` and `f_eff = f x max_share`. With the local rule, `table`
#'   gains `n_local` (each taxon's local records) and the vector gains
#'   attribute `local` (one logical per record).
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
                                 site_mix = NULL,
                                 declared_mix = NULL) {
  missing <- match.arg(missing)
  if (!is.data.frame(occurrence_data) || !all(c(taxon_col, habitat_col) %in% names(occurrence_data))) {
    stop(sprintf("occurrence_data must be a data frame with columns '%s' and '%s'.", taxon_col, habitat_col))
  }
  if (!is.data.frame(habitat_lookup) || !taxon_col %in% names(habitat_lookup)) {
    stop(sprintf("habitat_lookup must be a data frame with column '%s'.", taxon_col))
  }
  if (!is.null(site_mix) && !is.null(site_parts)) {
    stop("habitat_site_weights: give site_parts OR site_mix, not both (pass site_parts = NULL with a mix).")
  }
  if (!is.null(declared_mix) && !is.null(site_parts)) {
    stop("habitat_site_weights: declared_mix is the fallback of the local default mix; pass site_parts = NULL with it.")
  }
  if (!is.null(site_mix)) site_mix <- .check_site_mix(site_mix, habitat_lookup, "site_mix")
  if (!is.null(declared_mix)) declared_mix <- .check_site_mix(declared_mix, habitat_lookup, "declared_mix")
  parts_path <- !is.null(site_parts)
  if (parts_path && (!is.character(site_parts) || length(site_parts) < 1L || !all(site_parts %in% names(habitat_lookup)))) {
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
  tx <- as.character(occurrence_data[[taxon_col]])
  if (anyNA(tx)) stop("habitat_site_weights: occurrence_data has records with a missing taxon name.")
  occ_tx <- unique(tx)
  loc <- if (!is.null(local_radius_km)) .local_records(occurrence_data, local_radius_km, site_coords) else NULL

  # the mix used: site_parts (no mix) | user site_mix | local default (n >= 20) | declared_mix | none (weight 1)
  mix <- NULL
  n_mix_sp <- NA_integer_
  if (parts_path) {
    mix_source <- "site_parts"
  } else if (!is.null(site_mix)) {
    mix <- site_mix
    mix_source <- "user"
  } else {
    n_mix_sp <- 0L
    if (!is.null(loc)) {
      lm <- .local_default_mix(habitat_lookup, lk_tx, tx, loc, .lookup_tips(habitat_lookup))
      n_mix_sp <- lm$n_species
    }
    if (n_mix_sp >= 20L) {
      mix <- lm$mix
      mix_source <- "local"
    } else if (!is.null(declared_mix)) {
      mix <- declared_mix
      mix_source <- "declared"
    } else {
      mix_source <- "realm stratum at weight 1"
    }
  }

  if (mix_source == "realm stratum at weight 1") {   # no habitat weighting: every record at weight 1
    w <- rep(1, length(tx))
    tab <- data.frame(taxon_name = occ_tx, p_site = NA_real_, weight = 1, rule = "no_mix", stringsAsFactors = FALSE)
    if (!is.null(loc)) tab$n_local <- as.integer(vapply(occ_tx, function(t) sum(loc & tx == t), numeric(1)))
    message(sprintf("habitat_site_weights: %d taxa; no site_parts or site_mix, %d local species (< 20) and no declared_mix: every record at weight 1.",
                    length(occ_tx), n_mix_sp))
    attr(w, "f") <- NA_real_
    attr(w, "median") <- NA_real_
    attr(w, "taxa_no_score") <- character(0)
    attr(w, "table") <- tab
    attr(w, "mix") <- NULL
    attr(w, "floor") <- data.frame(f = NA_real_, f_how = "none (weight 1)", q05 = NA_real_, mix_source = mix_source,
                                   n_records = NA_integer_, n_excluded = NA_integer_, n_species = NA_integer_,
                                   n_mix_species = n_mix_sp, max_share = NA_real_, f_eff = NA_real_, stringsAsFactors = FALSE)
    if (!is.null(loc)) attr(w, "local") <- loc
    return(w)
  }

  if (parts_path) {
    m <- as.matrix(habitat_lookup[, site_parts, drop = FALSE])
    storage.mode(m) <- "double"
    p_site <- stats::setNames(rowSums(m), lk_tx) # NA when any site part is NA: no score
    max_share <- NA_real_
    h <- p_site
  } else {
    # p_site = sum(share x absolute node rating); NA when any mixed node is NA (no score); h = p_site / max_share (s.1)
    m <- as.matrix(habitat_lookup[, mix$node_id, drop = FALSE])
    storage.mode(m) <- "double"
    p_site <- stats::setNames(as.numeric(m %*% mix$share), lk_tx)
    max_share <- max(mix$share)
    h <- p_site / max_share
  }

  q <- list(q05 = NA_real_, n_records = NA_integer_, n_excluded = NA_integer_, n_species = NA_integer_)
  if (parts_path) {
    pos <- p_site[is.finite(p_site) & p_site > 0]
    f <- if (!is.null(floor)) floor else min(0.05, if (length(pos)) min(pos) else 0.05)
    f_how <- if (!is.null(floor)) "user" else "old rule (no mix)"
  } else {
    q <- .floor_q05(h, tx, loc)
    if (!is.null(floor)) {
      f <- floor
      f_how <- "user"
    } else if (q$n_records < 50L) {
      f <- 0.30
      f_how <- "fallback 0.30 (n < 50)"
    } else if (q$q05 < 0.30) {
      f <- q$q05
      f_how <- "site q05"
    } else {
      f <- 0.30
      f_how <- "cap 0.30"
    }
  }

  in_st <- unique(tx[if (parts_path) {
    as.character(occurrence_data[[habitat_col]]) %in% site_habitat
  } else {
    habitat_matches(occurrence_data[[habitat_col]], site_habitat)   # by ancestry: tree node ids are hierarchical
  }])
  scored_in <- intersect(in_st, names(h)[is.finite(h)])
  med <- if (length(scored_in)) stats::median(h[scored_in]) else NA_real_
  if (missing == "median" && is.na(med) && any(!occ_tx %in% names(h)[is.finite(h)])) {
    stop("habitat_site_weights: no scored taxon has a record in site_habitat, so the median for unscored taxa is undefined.")
  }

  hs <- unname(h[occ_tx])
  has <- is.finite(hs)
  w_miss <- if (missing == "median") med else 1
  w_tx <- if (parts_path) {
    ifelse(has, pmax(hs, f), w_miss)
  } else {
    ifelse(has, pmin(pmax(hs, f), 1), if (missing == "median") min(max(med, f), 1) else 1)
  }
  rule <- ifelse(!has, paste0("missing_", missing), ifelse(hs >= f, "score", "floor"))
  tab <- data.frame(taxon_name = occ_tx, p_site = unname(p_site[occ_tx]), weight = w_tx, rule = rule, stringsAsFactors = FALSE)
  if (!parts_path) tab$h <- hs
  w <- unname(stats::setNames(w_tx, occ_tx)[tx])
  if (!is.null(loc)) {
    w[loc] <- 1
    tab$n_local <- as.integer(vapply(occ_tx, function(t) sum(loc & tx == t), numeric(1)))
    message(sprintf("habitat_site_weights: %d of %d records within %.4g km of a site location keep weight 1.",
                    sum(loc), length(loc), local_radius_km))
  }
  if (parts_path) {
    message(sprintf(
      "habitat_site_weights: %d taxa; floor f = %.4g; %d at the floor; %d with no score at weight %.4g (%s).",
      length(occ_tx), f, sum(rule == "floor"), sum(!has), w_miss, missing
    ))
  } else {
    message(sprintf(
      "habitat_site_weights: %d taxa; mix %s (%d nodes, max_share %.4g); floor f = %.4g (%s; q05 %s over %d local records of %d species, %d excluded); %d at the floor; %d with no score at weight %.4g (%s).",
      length(occ_tx), mix_source, nrow(mix), max_share, f, f_how, if (is.na(q$q05)) "NA" else sprintf("%.4g", q$q05),
      q$n_records, q$n_species, q$n_excluded, sum(rule == "floor"), sum(!has),
      if (missing == "median") min(max(med, f), 1) else 1, missing
    ))
  }
  attr(w, "f") <- f
  attr(w, "median") <- med
  attr(w, "taxa_no_score") <- occ_tx[!has]
  attr(w, "table") <- tab
  if (!is.null(mix)) attr(w, "mix") <- mix
  attr(w, "floor") <- data.frame(f = f, f_how = f_how, q05 = q$q05, mix_source = mix_source,
                                 n_records = q$n_records, n_excluded = q$n_excluded, n_species = q$n_species,
                                 n_mix_species = n_mix_sp, max_share = max_share,
                                 f_eff = if (parts_path) f else f * max_share, stringsAsFactors = FALSE)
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

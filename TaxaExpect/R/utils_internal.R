# ==============================================================================
# Shared internal helpers used by multiple exported functions in this
# package: beta_mean()/beta_sd(), the genus/family/order/class/phylum
# rank-column vector used to join taxonomy onto proxy prior rows, and the
# equirectangular-approximation distance formula shared by the kernel-prior
# machinery.
# ==============================================================================

#' Approximate planar distance in km between two lat/lon points
#'
#' The equirectangular approximation
#' \code{111 * sqrt(dlat^2 + (dlon * cos(ref_lat))^2)} used throughout this
#' package's kernel machinery: cheap, vectorized, and accurate enough at the
#' spatial scales these kernels operate over (lambda_km on the order of tens
#' to a few hundred km) -- it is NOT a substitute for a true geodesic
#' distance at scales where the flat-earth/small-angle assumption breaks
#' down (roughly, more than a few hundred km, or near the poles where a
#' degree of longitude is a very different physical distance depending on
#' exactly which latitude the \code{cos()} is evaluated at).
#'
#' Longitude difference is wrapped to \code{(-180, 180]} before the formula
#' is applied, so a pair straddling the antimeridian is measured as the
#' short way around, not the long way: lon 179.9 and lon -179.9 are ~22 km
#' apart in reality (and under this wrap), not the ~40,000 km a naive
#' \code{lon1 - lon2} would compute. Without the wrap, a kernel weight
#' \code{exp(-d_km / lambda_km)} on a real antimeridian pair underflows to
#' effectively zero (a record right next to the site reads as having none of
#' its evidence), or, at a small enough \code{lambda_km}, every weight in
#' the whole call underflows to exactly zero and the caller has no evidence
#' left to work with at all.
#'
#' @param lat1,lon1,lat2,lon2 Numeric (vectorized; must be mutually
#'   conformable, i.e. recyclable against each other the way any vectorized
#'   arithmetic in R is). Degrees.
#' @param ref_lat Numeric (vectorized; conformable with the above). The
#'   latitude, in degrees, at which the longitude-degree-to-km conversion
#'   factor \code{cos(ref_lat)} is evaluated. Callers differ on what they
#'   pass here (the site's own latitude, a block's reference latitude, ...);
#'   this function does not choose one for you, to keep every call site's
#'   existing behaviour identical away from the antimeridian.
#' @return Numeric vector of approximate distances in km.
#' @noRd
.approx_distance_km <- function(lat1, lon1, lat2, lon2, ref_lat) {
  dlat <- lat1 - lat2
  dlon <- ((lon1 - lon2 + 180) %% 360) - 180
  111 * sqrt(dlat^2 + (dlon * cos(ref_lat * pi / 180))^2)
}

#' Beta distribution mean from alpha/beta
#' @param a,b Numeric vectors. Beta shape parameters.
#' @return Numeric vector.
#' @noRd
.beta_mean <- function(a, b) a / (a + b)

#' Beta distribution SD from alpha/beta
#' @param a,b Numeric vectors. Beta shape parameters.
#' @return Numeric vector.
#' @noRd
.beta_sd <- function(a, b) sqrt((a * b) / ((a + b)^2 * (a + b + 1)))

#' Rank columns used to join taxonomy onto anonymous/named proxy prior rows
#'
#' Deliberately excludes \code{kingdom} (rarely useful for grouping proxy
#' rows) and \code{species} (proxy rows never carry a species-level identity
#' -- either \code{taxon_name} is NA (dark-diversity proxies) or the row's
#' species-level name IS \code{taxon_name} already, not a separate rank
#' column). Ordered finest to coarsest, matching the order both consumers
#' use.
#' @noRd
.dark_diversity_rank_cols <- c("genus", "family", "order", "class", "phylum")

#' Record weights for the habitat stratum, counting unplaceable records
#'
#' The stratum filter every kernel-path function shares. With
#' `habitat_levels = NULL` (and `habitat_weights = NULL`) a record is kept
#' only when its habitat label equals `site_habitat`, at weight 1. With both
#' supplied, a record whose label is a no-verdict marker (`NA`, `""`,
#' `"Uncertain"`, `"Unknown"`, `"Unassigned"`, any case) is UNPLACEABLE and
#' is kept at its taxon's own probability of occupying `site_habitat`, read
#' from `habitat_weights[[site_habitat]]`. A record in a different declared
#' habitat is excluded, and so is `"Other"`, which
#' `TaxaHabitat::assign_habitat_biological()` emits as a PLACED verdict
#' (none of the scheme's habitats). A label that is none of these is
#' excluded too and named in a warning, because exclusion is the direction
#' that cannot add weight by mistake.
#'
#' Two different things stop a taxon contributing, and they are counted
#' separately because an analyst can act on one and not the other. A taxon
#' with NO weight -- absent from `habitat_weights[[site_habitat]]`, so its
#' weight reads `NA` -- is counted in `$n_no_weight`: that is a gap in the
#' lookup. A taxon whose weight is present and EXACTLY 0 is counted in
#' `$n_zero_weight`: that is the lookup answering, and the answer is zero.
#' Both are dropped by `keep` (`w > 0`), so neither reaches the kernel.
#'
#' @param hab Character vector of habitat labels, one per record.
#' @param taxa Character vector of taxon names, one per record.
#' @param site_habitat,habitat_levels,habitat_weights As documented on
#'   [estimate_kernel_priors()].
#' @param caller Character. Function name for messages.
#' @return A list: `keep` (logical, per record), `weight` (numeric, per
#'   record; 1 for stratum records, the taxon weight for unplaceable ones,
#'   0 otherwise), `lookup` (the two-column weight table actually used, or
#'   `NULL`), `n_unplaceable` (records counted), `n_no_weight` (unplaceable
#'   records left out for want of a weight), `n_taxa_no_weight`,
#'   `n_zero_weight` (unplaceable records whose taxon carries an explicit
#'   weight of 0) and `n_taxa_zero_weight`.
#' @noRd
.habitat_record_weights <- function(hab, taxa, site_habitat, habitat_levels,
                                    habitat_weights, caller, habitat_tree = NULL, site_mix = NULL) {
  if (!is.null(site_mix) && is.null(habitat_tree)) {
    stop(sprintf("%s: `site_mix` names habitat tree nodes; it needs `habitat_tree`.", caller), call. = FALSE)
  }
  if (!is.null(habitat_tree)) {
    return(.habitat_record_weights_tree(hab, taxa, site_habitat, habitat_weights, caller, habitat_tree, site_mix))
  }
  hab <- as.character(hab)
  in_stratum <- !is.na(hab) & hab == site_habitat
  if (is.null(habitat_levels) && is.null(habitat_weights)) {
    return(list(keep = in_stratum, weight = as.numeric(in_stratum), lookup = NULL,
                n_unplaceable = 0L, n_no_weight = 0L, n_taxa_no_weight = 0L,
                n_zero_weight = 0L, n_taxa_zero_weight = 0L))
  }
  if (is.null(habitat_levels) || is.null(habitat_weights)) {
    stop(sprintf(
      "%s: supply `habitat_levels` and `habitat_weights` together, or neither. Unplaceable-habitat records are counted only at their taxon's habitat weight, never at full weight.",
      caller), call. = FALSE)
  }
  if (!is.character(habitat_levels) || length(habitat_levels) == 0L ||
      anyNA(habitat_levels) || !all(nzchar(trimws(habitat_levels)))) {
    stop(sprintf("%s: `habitat_levels` must be a non-empty character vector of the scheme's habitat names.", caller), call. = FALSE)
  }
  if (!site_habitat %in% habitat_levels) {
    stop(sprintf("%s: site_habitat '%s' is not one of `habitat_levels` (%s).",
                 caller, site_habitat, paste(habitat_levels, collapse = ", ")), call. = FALSE)
  }
  if (!is.data.frame(habitat_weights) || !"taxon_name" %in% names(habitat_weights) ||
      !site_habitat %in% names(habitat_weights)) {
    stop(sprintf(
      "%s: `habitat_weights` must be a data frame with a `taxon_name` column and a '%s' column (TaxaHabitat::build_habitat_lookup() output).",
      caller, site_habitat), call. = FALSE)
  }
  lk <- habitat_weights[!duplicated(habitat_weights$taxon_name), c("taxon_name", site_habitat), drop = FALSE]
  hv <- as.numeric(lk[[site_habitat]])
  if (any(!is.na(hv) & (hv < 0 | hv > 1))) {
    stop(sprintf("%s: `habitat_weights[['%s']]` has value(s) outside [0, 1].", caller, site_habitat), call. = FALSE)
  }
  hab_key <- tolower(trimws(hab))
  no_verdict <- c("uncertain", "unknown", "unassigned", "na", "")
  unplaceable <- (is.na(hab) | hab_key %in% no_verdict) & !(hab %in% habitat_levels)
  # "Other" is assign_habitat_biological()'s placed verdict: excluded, no
  # warning. Anything else that is neither declared nor a no-verdict marker
  # is excluded as well, and named, so a scheme that forgot a label its
  # classifier emits is told rather than silently fed or starved.
  odd <- unique(hab[!is.na(hab) & !unplaceable & !(hab %in% habitat_levels) & hab_key != "other"])
  if (length(odd)) {
    warning(sprintf(
      "%s: %d habitat label(s) are neither in `habitat_levels` nor a no-verdict marker and are EXCLUDED: %s. If any is a real habitat, add it to `habitat_levels`; if it means 'could not be placed', relabel it 'Uncertain'.",
      caller, length(odd), paste(utils::head(odd, 10), collapse = ", ")), call. = FALSE)
  }
  h <- hv[match(as.character(taxa), lk$taxon_name)]
  w <- ifelse(in_stratum, 1, ifelse(unplaceable & !is.na(h), h, 0))
  no_w <- unplaceable & is.na(h)
  # An explicit weight of exactly 0 fell in NEITHER bucket: not `no_w` (the
  # weight is present), and not `n_unplaceable` (that requires h > 0). `keep`
  # drops it, so it was honoured in the arithmetic and invisible in the report.
  zero_w <- unplaceable & !is.na(h) & h == 0
  list(keep = w > 0, weight = w, lookup = lk,
       n_unplaceable = sum(unplaceable & !is.na(h) & h > 0),
       n_no_weight = sum(no_w), n_taxa_no_weight = length(unique(taxa[no_w])),
       n_zero_weight = sum(zero_w),
       n_taxa_zero_weight = length(unique(taxa[zero_w])))
}

#' Validate a site_mix (node_id, share >= 0 summing to 1) against the columns of a weight table
#' @noRd
.check_site_mix <- function(site_mix, cols, caller) {
  if (!is.data.frame(site_mix) || !all(c("node_id", "share") %in% names(site_mix)) || nrow(site_mix) < 1L) {
    stop(sprintf("%s: `site_mix` must be a data frame with columns node_id and share, at least one row.", caller), call. = FALSE)
  }
  sh <- suppressWarnings(as.numeric(site_mix$share))
  if (anyNA(sh) || any(sh < 0)) stop(sprintf("%s: every `site_mix` share must be a number >= 0.", caller), call. = FALSE)
  if (abs(sum(sh) - 1) > 1e-6) stop(sprintf("%s: `site_mix` shares must sum to 1 (they sum to %.4g).", caller, sum(sh)), call. = FALSE)
  unk <- setdiff(as.character(site_mix$node_id), cols)
  if (length(unk)) stop(sprintf("%s: `site_mix` node(s) with no column in the habitat weights: %s.", caller, paste(unk, collapse = ", ")),
                        call. = FALSE)
  list(nodes = as.character(site_mix$node_id), share = sh)
}

#' The nodes a habitat label names: a node id; the last node of a " > " habitat_path; or each node of a "+"-joined site key
#' (habitat_site_key()). NA -> character(0).
#' @noRd
.label_nodes <- function(label) {
  if (is.na(label)) return(character(0))
  strsplit(sub("^.* > ", "", label), "+", fixed = TRUE)[[1]]
}

#' THE tree stratum rule (one place): a label lies under the site when EVERY node it names lies at or under one of the site's
#' nodes. `site` is a node vector or a "+" site key. Used by .habitat_record_weights_tree(), generate_uncertain_habitat_evidence()
#' and apply_undetected_evidence().
#' @noRd
.key_under <- function(labels, site) {
  sn <- unlist(strsplit(as.character(site), "+", fixed = TRUE))
  vapply(as.character(labels), function(k) {
    n <- .label_nodes(k)
    length(n) > 0L && all(TaxaHabitat::habitat_matches(n, sn))
  }, NA, USE.NAMES = FALSE)
}

#' A label is PLACED in a tree when every node it names is a node of the tree.
#' @noRd
.label_placed <- function(labels, tree_nodes) {
  vapply(as.character(labels), function(k) { n <- .label_nodes(k); length(n) > 0L && all(n %in% tree_nodes) }, NA, USE.NAMES = FALSE)
}

#' .habitat_record_weights() with a habitat tree (SPEC_habitat_tree_v1.1 step 8a)
#'
#' In the stratum: the record's node (a node id, or the last node of a " > " habitat_path) lies at or under one of the
#' `site_habitat` nodes. Placed labels are the tree's nodes; no-verdict markers are unplaceable; "Other" is excluded silently;
#' anything else is excluded and named. An unplaceable record weighs sum(share x r) with `site_mix`, else the SUM of its
#' ratings at the site nodes after dropping any site node that lies under another (a node already holds the sum of its tips).
#' @noRd
.habitat_record_weights_tree <- function(hab, taxa, site_habitat, habitat_weights, caller, habitat_tree, site_mix) {
  tr <- TaxaHabitat::as_habitat_tree(habitat_tree)
  if (!is.character(site_habitat) || length(site_habitat) == 0L || anyNA(site_habitat)) {
    stop(sprintf("%s: `site_habitat` must be one or more node ids of `habitat_tree`.", caller), call. = FALSE)
  }
  unk <- setdiff(site_habitat, tr$node_id)
  if (length(unk)) stop(sprintf("%s: site_habitat node(s) not in `habitat_tree`: %s.", caller, paste(unk, collapse = ", ")), call. = FALSE)
  hab <- as.character(hab)
  in_stratum <- .key_under(hab, site_habitat)   # node id, " > " path, or a "+" site key (step 8c)
  if (is.null(habitat_weights)) {
    return(list(keep = in_stratum, weight = as.numeric(in_stratum), lookup = NULL,
                n_unplaceable = 0L, n_no_weight = 0L, n_taxa_no_weight = 0L,
                n_zero_weight = 0L, n_taxa_zero_weight = 0L))
  }
  if (!is.data.frame(habitat_weights) || !"taxon_name" %in% names(habitat_weights)) {
    stop(sprintf("%s: `habitat_weights` must be a data frame with a `taxon_name` column (TaxaHabitat::build_habitat_lookup() output).",
                 caller), call. = FALSE)
  }
  lk0 <- habitat_weights[!duplicated(habitat_weights$taxon_name), , drop = FALSE]
  if (!is.null(site_mix)) {
    mx <- .check_site_mix(site_mix, names(lk0), caller)
    m <- as.matrix(lk0[, mx$nodes, drop = FALSE]); storage.mode(m) <- "double"
    hv <- as.numeric(m %*% mx$share)
  } else {
    top <- unique(site_habitat[!vapply(site_habitat, function(n) any(startsWith(n, paste0(setdiff(site_habitat, n), "."))), NA)])
    miss <- setdiff(top, names(lk0))
    if (length(miss)) stop(sprintf("%s: site_habitat node(s) with no column in `habitat_weights`: %s.", caller, paste(miss, collapse = ", ")),
                           call. = FALSE)
    m <- as.matrix(lk0[, top, drop = FALSE]); storage.mode(m) <- "double"
    hv <- rowSums(m)
  }
  if (any(!is.na(hv) & (hv < -1e-9 | hv > 1 + 1e-9))) {
    stop(sprintf("%s: the site weight from `habitat_weights` is outside [0, 1] for some taxa.", caller), call. = FALSE)
  }
  lk <- data.frame(taxon_name = lk0$taxon_name, site_weight = hv, stringsAsFactors = FALSE)
  hab_key <- tolower(trimws(hab))
  placed <- .label_placed(hab, tr$node_id)
  unplaceable <- (is.na(hab) | hab_key %in% c("uncertain", "unknown", "unassigned", "na", "")) & !placed
  odd <- unique(hab[!is.na(hab) & !unplaceable & !placed & hab_key != "other"])
  if (length(odd)) {
    warning(sprintf(
      "%s: %d habitat label(s) are neither nodes of `habitat_tree` nor a no-verdict marker and are EXCLUDED: %s.",
      caller, length(odd), paste(utils::head(odd, 10), collapse = ", ")), call. = FALSE)
  }
  h <- hv[match(as.character(taxa), lk$taxon_name)]
  w <- ifelse(in_stratum, 1, ifelse(unplaceable & !is.na(h), h, 0))
  no_w <- unplaceable & is.na(h)
  zero_w <- unplaceable & !is.na(h) & h == 0
  list(keep = w > 0, weight = w, lookup = lk,
       n_unplaceable = sum(unplaceable & !is.na(h) & h > 0),
       n_no_weight = sum(no_w), n_taxa_no_weight = length(unique(taxa[no_w])),
       n_zero_weight = sum(zero_w), n_taxa_zero_weight = length(unique(taxa[zero_w])))
}

#' Validate a site_weight_col argument
#'
#' `NULL`, or the name of one numeric column of `occurrence_data` whose values
#' lie in `[0, 1]` with no `NA` (estimate_kernel_priors(),
#' calibrate_kernel_bandwidth()).
#' @noRd
.chk_site_weight_col <- function(occurrence_data, site_weight_col) {
  if (is.null(site_weight_col)) return(invisible(NULL))
  if (!is.character(site_weight_col) || length(site_weight_col) != 1L ||
    is.na(site_weight_col) || !site_weight_col %in% names(occurrence_data)) {
    stop("site_weight_col must be NULL or the name of a column in occurrence_data.")
  }
  sw <- occurrence_data[[site_weight_col]]
  if (!is.numeric(sw) || anyNA(sw) || any(sw < 0) || any(sw > 1)) {
    stop(sprintf("site_weight_col '%s' must be numeric, in [0, 1] and non-NA.", site_weight_col))
  }
  invisible(NULL)
}

# The one label of a kernel fit's site (12-18 audit): the recorded site key (habitat_site_key() under a tree), else -- for a fit made
# before site_key was recorded -- the key of several nodes or the single habitat name. Used wherever a fit's site is LABELLED or
# written into main_habitat; never the raw site_habitat vector.
.site_label_of <- function(p) {
  if (!is.null(p$site_key)) return(p$site_key)
  sh <- p$site_habitat
  if (length(sh) > 1L) habitat_site_key(sh) else sh
}

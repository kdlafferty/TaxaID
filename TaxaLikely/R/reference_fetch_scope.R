# reference_fetch_scope.R
# TaxaLikely package
#
# Which genera or families a reference fetch asks NCBI for: the taxa the
# matches hit (the default), or those plus every taxon in the site prior.

# Accepted prior_branch labels; the same set as TaxaAssign's .PRIOR_BRANCH_LEVELS
# (TaxaLikely cannot import TaxaAssign, which depends on it).
.FETCH_SCOPE_BRANCHES <- c("kernel_estimated", "resident_undetected", "transport")

#' Choose the Taxa a Reference Fetch Covers
#'
#' Builds the `taxa` vector for [fetch_ncbi_reference_sequences()]. With
#' `scope = "hits"` it returns the distinct, non-missing, non-empty values of
#' `match_df[[rank]]` in the order they first appear: the list the workflow
#' template has always fetched. With `scope = "pool"` it adds the genus or
#' family of every species in the site prior table, so that a species the
#' prior expects is referenced even when no read matched its genus or family.
#'
#' The pool's taxa come after the hits, sorted, each once. A pool species is
#' placed in its genus or family by `taxonomy`. At `rank = "genus"`, a binomial
#' whose genus `taxonomy` leaves missing or empty takes the first word of its
#' name, and a `taxonomy` genus that differs from that word is kept and counted.
#' A family is never inferred. A species still without a taxon is listed in a
#' message and in the report, and adds nothing.
#'
#' Inputs needed: a match table carrying a `genus` or `family` column. For
#' `"pool"`, also a prior table and a lineage table. Without a prior table
#' the result is the `"hits"` list. The function makes no network call;
#' a larger pool means more NCBI queries in the fetch that follows.
#'
#' @param match_df Data frame of matches with a column named by `rank`.
#' @param priors Data frame of prior rows (for example the `$priors` element
#'   of `TaxaExpect::estimate_kernel_priors()`), with a column named by
#'   `taxon_col`, or `NULL`.
#' @param scope `"hits"` (default) or `"pool"`.
#' @param rank `"genus"` (default) or `"family"`: the rank of the returned
#'   taxa.
#' @param in_stratum_only Logical. `TRUE` keeps only pool rows whose
#'   `prior_branch` is `"kernel_estimated"`, dropping `"resident_undetected"`
#'   and `"transport"` rows. Any other `prior_branch` value stops.
#' @param taxonomy Data frame with a column named by `taxon_col` and a column
#'   named by `rank`, one lineage per species. Required for `"pool"` when
#'   `priors` is given.
#' @param taxon_col Column of `priors` and `taxonomy` holding the species
#'   name. Default `"taxon_name"`.
#' @return Character vector of taxa at `rank`. With `scope = "pool"` and a
#'   prior table, `attr(, "report")` is a data frame with one row per hit
#'   taxon (`from = "hits"`, `status = "hit"`) and one per distinct pool
#'   species (`from = "pool"`), columns `taxon`, `from`, `species`, `status`,
#'   `lineage`; a pool `status` is `"added"`, `"already_in_hits"`,
#'   `"unmapped"` or `"not_kernel_estimated"`, and `lineage` is `"taxonomy"`,
#'   `"genus_from_binomial"` or `NA`. The report's attribute `lineage_counts`
#'   gives `genus_from_binomial` and `genus_disagrees_binomial`.
#' @seealso [fetch_ncbi_reference_sequences()]
#' @examples
#' m <- data.frame(genus = c("Sebastes", "Atherinops", "Sebastes"))
#' reference_fetch_scope(m)
#' pr <- data.frame(taxon_name = c("Sebastes carnatus", "Girella nigricans"),
#'                  prior_branch = "kernel_estimated")
#' tx <- data.frame(taxon_name = c("Sebastes carnatus", "Girella nigricans"),
#'                  genus = c("Sebastes", "Girella"))
#' reference_fetch_scope(m, priors = pr, scope = "pool", taxonomy = tx)
#' @export
reference_fetch_scope <- function(match_df, priors = NULL, scope = c("hits", "pool"),
                                  rank = c("genus", "family"), in_stratum_only = FALSE,
                                  taxonomy = NULL, taxon_col = "taxon_name") {
  scope <- match.arg(scope)
  rank <- match.arg(rank)
  if (!is.logical(in_stratum_only) || length(in_stratum_only) != 1L || is.na(in_stratum_only)) {
    stop("in_stratum_only must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.data.frame(match_df) || !rank %in% names(match_df)) {
    stop("match_df must be a data frame with a '", rank, "' column", call. = FALSE)
  }
  hits <- unique(match_df[[rank]])
  hits <- hits[!is.na(hits) & nchar(hits) > 0L]
  if (scope == "hits" || is.null(priors)) {
    return(hits)
  }

  if (!is.data.frame(priors)) {
    stop("priors must be a data frame (pass the $priors element of a prior fit), or NULL", call. = FALSE)
  }
  if (!taxon_col %in% names(priors)) {
    stop("priors has no '", taxon_col, "' column (taxon_col)", call. = FALSE)
  }
  if (is.null(taxonomy)) {
    stop("scope = \"pool\" with priors needs taxonomy: a lineage table placing each prior species ",
         "in its ", rank, call. = FALSE)
  }
  if (!is.data.frame(taxonomy) || !all(c(taxon_col, rank) %in% names(taxonomy))) {
    stop("taxonomy must be a data frame with '", taxon_col, "' and '", rank, "' columns", call. = FALSE)
  }
  tx <- unique(data.frame(sp = as.character(taxonomy[[taxon_col]]), tx = as.character(taxonomy[[rank]]),
                          stringsAsFactors = FALSE))
  tx <- tx[!is.na(tx$sp) & !is.na(tx$tx) & nchar(tx$tx) > 0L, , drop = FALSE]
  dup <- unique(tx$sp[duplicated(tx$sp)])
  if (length(dup)) {
    stop("taxonomy gives more than one ", rank, " for: ", paste(dup, collapse = ", "), call. = FALSE)
  }

  sp_all <- as.character(priors[[taxon_col]])
  keep_row <- !is.na(sp_all) & nchar(sp_all) > 0L
  kernel <- rep(TRUE, length(sp_all))
  if (in_stratum_only) {
    if (!"prior_branch" %in% names(priors)) {
      stop("in_stratum_only = TRUE needs a prior_branch column in priors", call. = FALSE)
    }
    br <- as.character(priors$prior_branch)
    bad <- setdiff(unique(br[!is.na(br)]), .FETCH_SCOPE_BRANCHES)
    if (length(bad)) {
      stop("Unrecognised prior_branch value(s): ", paste(bad, collapse = ", "),
           ". Accepted values are: ", paste(.FETCH_SCOPE_BRANCHES, collapse = ", "), call. = FALSE)
    }
    kernel <- !is.na(br) & br == "kernel_estimated"
  }
  # A species counts as in-stratum if any of its rows is kernel_estimated.
  species <- unique(sp_all[keep_row])
  sp_kernel <- vapply(species, function(s) any(kernel[keep_row & sp_all == s]), logical(1L))
  taxon <- tx$tx[match(species, tx$sp)]
  lineage <- ifelse(is.na(taxon), NA_character_, "taxonomy")
  # A binomial's genus is its first word. Where the lineage gives none (NA, empty or absent), use it; where the lineage
  # gives a different genus, keep the lineage and count the disagreement. Families are never guessed.
  n_from_binomial <- 0L; n_disagree <- 0L
  if (rank == "genus") {
    binomial <- grepl("^[A-Z][a-z-]+ [a-z-]+$", species)
    first <- sub(" .*$", "", species)
    fill <- is.na(taxon) & binomial
    n_disagree <- sum(!is.na(taxon) & binomial & taxon != first)
    taxon[fill] <- first[fill]
    lineage[fill] <- "genus_from_binomial"
    n_from_binomial <- sum(fill)
    if (n_from_binomial > 0L || n_disagree > 0L) {
      message("reference_fetch_scope(): ", n_from_binomial, " pool species took their genus from the binomial (no genus in ",
              "taxonomy); ", n_disagree, " have a taxonomy genus that differs from their binomial (taxonomy kept)")
    }
  }
  status <- dplyr::case_when(!unname(sp_kernel) ~ "not_kernel_estimated",
                             is.na(taxon) ~ "unmapped",
                             taxon %in% hits ~ "already_in_hits",
                             TRUE ~ "added")
  unmapped <- species[status == "unmapped"]
  if (length(unmapped)) {
    message("reference_fetch_scope(): ", length(unmapped), " pool species not in taxonomy, so no ", rank,
            " added for: ", paste(unmapped, collapse = ", "))
  }
  added <- sort(unique(taxon[status == "added"]), method = "radix")
  out <- c(as.character(hits), added)
  attr(out, "report") <- data.frame(
    taxon   = c(as.character(hits), taxon),
    from    = c(rep("hits", length(hits)), rep("pool", length(species))),
    species = c(rep(NA_character_, length(hits)), species),
    status  = c(rep("hit", length(hits)), unname(status)),
    lineage = c(rep(NA_character_, length(hits)), lineage),
    stringsAsFactors = FALSE)
  attr(attr(out, "report"), "lineage_counts") <- c(genus_from_binomial = as.integer(n_from_binomial),
                                                   genus_disagrees_binomial = as.integer(n_disagree))
  out
}

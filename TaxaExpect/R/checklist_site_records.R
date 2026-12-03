# Parse one checklist cell into its trimmed, non-empty comma-separated pieces.
.checklist_cell_codes <- function(cell) {
  s <- trimws(as.character(cell))
  if (length(s) != 1L || is.na(s) || !nzchar(s)) return(character(0))
  p <- trimws(strsplit(s, ",", fixed = TRUE)[[1L]])
  p[nzchar(p)]
}

#' Site records from a site species checklist
#'
#' Turns a checklist of taxa known to occur at the site into occurrence
#' records AT the site, to be bound to the regional occurrence records before
#' [estimate_kernel_priors()]. A checklist entry is evidence of presence at the
#' site, so it enters the same kernel as every other record: at the site
#' coordinates (distance 0, full kernel weight) and in the site stratum. It is
#' not a weight on the taxon's regional records, so a taxon with many regional
#' records gains no more from being listed than one with few.
#'
#' **How many records.** A taxon gets `k` site records, `k` = the number of
#' distinct independent sources listed for it over `columns` together. A cell
#' holds comma-separated source codes; each piece is trimmed and empty pieces
#' are dropped (so `"2 ,8"`, `"2, 8"` and `"10,"` parse). Every piece must be
#' a code named in `code_key`, or an integer when `code_key` has an entry
#' named `"<integer>"`; any other piece stops the run, naming the row. Codes
#' in `exclude_codes` are dropped after parsing (for example molecular
#' detections, which would be circular as prior evidence for an eDNA
#' assignment). Rows naming the same taxon pool their codes.
#'
#' **Genus entries.** A genus entry's `k` records are split equally over the
#' genus's `n` species in `pool`: each species gets `k` records at weight
#' `1/n`, so the genus as a whole gains exactly `k`, and no congener is
#' favoured. A genus with no species in `pool`, an entry at another rank, and
#' an entry with no source left after the exclusion get no record; each is
#' listed in the report with its reason.
#'
#' **Inputs; behaviour without them.** Needs a checklist whose names are
#' already matched to the occurrence names (`taxon_col`) with their rank
#' (`rank_col`), a code key, the site coordinates and stratum, and the local
#' prior pool with each species' genus. With `checklist = NULL` it returns zero
#' rows, so binding the result changes nothing. Cost: negligible.
#'
#' @param checklist A data frame with `taxon_col`, `rank_col` and the
#'   `columns` holding source codes, or `NULL`.
#' @param columns Character. The checklist columns whose codes count.
#' @param code_key Named character vector: the allowed codes and what each
#'   means (recorded in the report). An entry named `"<integer>"` admits any
#'   integer code (for example numbered published references).
#' @param exclude_codes Character. Codes dropped after parsing. Default `"M"`.
#' @param site_lat,site_lon Numeric. The site coordinates.
#' @param site_stratum Character. The site's habitat stratum (the
#'   `site_habitat` passed to [estimate_kernel_priors()]).
#' @param pool A data frame of the local prior pool's species, with
#'   `pool_taxon_col` and `pool_genus_col`.
#' @param taxon_col,rank_col Checklist column names. Ranks are
#'   `"species"` or `"genus"`; any other rank is reported and dropped.
#' @param pool_taxon_col,pool_genus_col Pool column names.
#' @param lat_col,lon_col,habitat_col Output column names, matching the
#'   occurrence data passed to [estimate_kernel_priors()].
#' @param weight_col Output column holding each record's weight (1, or `1/n`
#'   for a genus share), for [estimate_kernel_priors()]'s `site_weight_col`.
#' @return A data frame, one row per site record: `taxon_col`, `lat_col`,
#'   `lon_col`, `habitat_col`, `weight_col`, `checklist_entry` and
#'   `source_codes`. Attribute `report`: one row per checklist entry with its
#'   rank, codes kept, `k`, `n_pool_species`, the species that received
#'   records and a `status`. Attribute `code_key`: the key used.
#' @examples
#' ck <- data.frame(taxon_name = c("Leptocottus armatus", "Luciogobius"),
#'                  rank = c("species", "genus"), refs = c("2,8", "S"))
#' pool <- data.frame(taxon_name = c("Leptocottus armatus", "Luciogobius a", "Luciogobius b"),
#'                    genus = c("Leptocottus", "Luciogobius", "Luciogobius"))
#' checklist_site_records(ck, "refs", c("<integer>" = "reference", S = "seining"),
#'                        site_lat = 34.1, site_lon = -119.1, site_stratum = "Estuary",
#'                        pool = pool)
#' @seealso [estimate_kernel_priors()] (`site_weight_col`).
#' @export
checklist_site_records <- function(checklist,
                                   columns,
                                   code_key,
                                   exclude_codes = "M",
                                   site_lat,
                                   site_lon,
                                   site_stratum,
                                   pool,
                                   taxon_col = "taxon_name",
                                   rank_col = "rank",
                                   pool_taxon_col = "taxon_name",
                                   pool_genus_col = "genus",
                                   lat_col = "decimalLatitude",
                                   lon_col = "decimalLongitude",
                                   habitat_col = "main_habitat",
                                   weight_col = "site_weight") {
  .empty <- function() {
    out <- data.frame(character(0), numeric(0), numeric(0), character(0), numeric(0),
                      character(0), character(0), stringsAsFactors = FALSE)
    names(out) <- c(taxon_col, lat_col, lon_col, habitat_col, weight_col, "checklist_entry", "source_codes")
    out
  }
  if (is.null(checklist)) return(.empty())
  if (!is.data.frame(checklist)) stop("checklist must be a data frame or NULL.")
  if (!is.character(columns) || length(columns) < 1L || !all(columns %in% names(checklist))) {
    stop(sprintf("columns must name checklist columns; not found: %s",
                 paste(setdiff(columns, names(checklist)), collapse = ", ")))
  }
  for (nm in c(taxon_col, rank_col)) {
    if (!nm %in% names(checklist)) stop(sprintf("checklist is missing column '%s'.", nm))
  }
  if (!is.character(code_key) || is.null(names(code_key)) || any(!nzchar(names(code_key)))) {
    stop("code_key must be a named character vector (code -> meaning).")
  }
  if (!is.data.frame(pool) || !all(c(pool_taxon_col, pool_genus_col) %in% names(pool))) {
    stop(sprintf("pool must be a data frame with columns '%s' and '%s' (genus).", pool_taxon_col, pool_genus_col))
  }
  for (v in list(site_lat, site_lon)) {
    if (!is.numeric(v) || length(v) != 1L || is.na(v)) stop("site_lat and site_lon must be single non-NA numerics.")
  }
  if (!is.character(site_stratum) || length(site_stratum) != 1L || is.na(site_stratum)) {
    stop("site_stratum must be a single non-NA character value.")
  }

  # ---- parse every cell; a stray piece stops, naming the row ---------------
  allow_int <- "<integer>" %in% names(code_key)
  letters_ok <- setdiff(names(code_key), "<integer>")
  codes <- lapply(columns, function(cn) lapply(checklist[[cn]], .checklist_cell_codes))
  names(codes) <- columns
  bad <- character(0)
  for (cn in columns) {
    for (i in seq_len(nrow(checklist))) {
      p <- codes[[cn]][[i]]
      ok <- p %in% letters_ok | (allow_int & grepl("^[0-9]+$", p))
      if (!all(ok)) {
        bad <- c(bad, sprintf("row %d %s, column '%s': '%s' (pieces not in the key: %s)", i,
                              checklist[[taxon_col]][i], cn, checklist[[cn]][i], paste(p[!ok], collapse = ", ")))
      }
    }
  }
  if (length(bad)) {
    stop("checklist_site_records: cell(s) that do not parse under code_key:\n  ", paste(bad, collapse = "\n  "))
  }

  # ---- k per entry: distinct kept codes over the columns, rows pooled by name
  entry <- as.character(checklist[[taxon_col]])
  rank <- as.character(checklist[[rank_col]])
  ents <- unique(entry[!is.na(entry)])
  ptx <- as.character(pool[[pool_taxon_col]])
  pgen <- as.character(pool[[pool_genus_col]])
  recs <- list()
  rep_rows <- list()
  for (e in ents) {
    ix <- which(entry == e)
    all_codes <- unique(unlist(lapply(columns, function(cn) unlist(codes[[cn]][ix]))))
    kept <- setdiff(all_codes, exclude_codes)
    k <- length(kept)
    rk <- unique(rank[ix])
    rk <- if (length(rk) == 1L) rk else paste(rk, collapse = "/")
    to <- character(0)
    status <- "species"
    if (k == 0L) {
      status <- "no source left after the exclusion: no site record"
    } else if (identical(rk, "species")) {
      to <- e
    } else if (identical(rk, "genus")) {
      to <- sort(unique(ptx[!is.na(pgen) & pgen == e]))
      status <- if (length(to)) sprintf("genus split over %d pool species", length(to)) else
        "genus with no species in the pool: reported and dropped"
    } else {
      status <- sprintf("rank '%s' is neither species nor genus: reported and dropped", rk)
    }
    n_sp <- length(to)
    rep_rows[[length(rep_rows) + 1L]] <- data.frame(
      checklist_entry = e, rank = rk, codes_kept = paste(kept, collapse = ","), k = as.integer(k),
      n_pool_species = as.integer(n_sp), received = paste(to, collapse = "; "), status = status,
      stringsAsFactors = FALSE
    )
    if (k > 0L && n_sp > 0L) {
      r <- data.frame(rep(to, each = k), site_lat, site_lon, site_stratum, 1 / n_sp, e,
                      paste(kept, collapse = ","), stringsAsFactors = FALSE)
      names(r) <- names(.empty())
      recs[[length(recs) + 1L]] <- r
    }
    if (identical(rk, "genus") || status != "species") {
      message(sprintf("checklist_site_records: %s (%s, k = %d): %s%s", e, rk, k, status,
                      if (n_sp > 1L) sprintf(" (%s, weight %.3f each)", paste(to, collapse = "; "), 1 / n_sp) else ""))
    }
  }
  out <- if (length(recs)) do.call(rbind, recs) else .empty()
  rownames(out) <- NULL
  report <- if (length(rep_rows)) do.call(rbind, rep_rows) else NULL
  attr(out, "report") <- report
  attr(out, "code_key") <- code_key
  out
}

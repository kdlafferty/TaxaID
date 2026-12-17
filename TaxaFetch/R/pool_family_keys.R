# pool_family_keys() / check_pool_family_coverage() (col-pool-families, 2026-12-17).
#
# Under the Catalogue of Life an occurrence pool requested by family NAMES taken from the match lineage (or from Global
# Names) can miss whole genera: GBIF's occurrence index files records under its own COL XR classification, which splits
# and re-places families (Epinephelus: Global Names Serranidae, GBIF COL XR Epinephelidae). Mugu COL-A lost every record
# of 17 genera this way while its name-only coverage check passed. These two functions derive the family keys from the
# SAME classification the index uses, and check, by GBIF's own counts, that no genus with records in the pool's geometry
# sits outside the request.

# One GET of GBIF's v2 species-match service; returns the parsed JSON (a list). Mockable in tests.
.gbif_match_get <- function(url, timeout = 60) {
  resp <- httr2::request(url) |> httr2::req_timeout(timeout) |> httr2::req_error(is_error = function(r) FALSE) |>
    httr2::req_user_agent("TaxaID (https://github.com/DOI-USGS/TaxaID)") |> httr2::req_perform()
  st <- httr2::resp_status(resp)
  if (st != 200L) stop(sprintf("GBIF species match returned HTTP %d (%s)", st, substr(url, 1L, 120L)), call. = FALSE)
  httr2::resp_body_json(resp, simplifyVector = FALSE)
}

.gbif_query_url <- function(base, params) {
  params <- params[!vapply(params, function(v) is.null(v) || length(v) != 1L || is.na(v) || !nzchar(as.character(v)), logical(1))]
  paste0(base, "?", paste(names(params), vapply(params, function(v) utils::URLencode(as.character(v), reserved = TRUE), ""),
                          sep = "=", collapse = "&"))
}

.POOL_CONTEXT_RANKS <- c("kingdom", "phylum", "class", "order")

#' Family keys for an occurrence pool, from GBIF's own classification of each genus
#'
#' For each genus, asks GBIF's name match for the genus in the session taxonomy
#' (\code{TaxaTools::taxaid_gbif_taxonomy()}), with any kingdom / phylum / class /
#' order context given, and returns the genus key and the key and name of the
#' FAMILY that genus sits in -- in the same classification GBIF's occurrence index
#' files records under. Request the pool by these family keys, not by family names
#' from the match lineage or from Global Names: under the Catalogue of Life those
#' can name a family the index no longer uses for the genus (Epinephelus: Serranidae
#' by name, Epinephelidae in GBIF's index), and every record of the genus is then
#' missed. Then run \code{\link{check_pool_family_coverage}} on the result.
#'
#' Under the Catalogue of Life the match is GBIF's v2 species match (one request per
#' genus, \code{checklistKey} = the session checklist, \code{rank=GENUS}); the family
#' is the FAMILY entry of the returned classification (never a subfamily), and a
#' synonym genus is replaced by its accepted usage. Under the GBIF Backbone the
#' match is \code{rgbif::name_backbone()} and the family is its \code{familyKey}.
#'
#' A genus GBIF cannot place -- no match, a match above genus rank (HIGHERRANK), or
#' no family in its classification -- is KEPT, with \code{family_key = NA} and its
#' reason in \code{pool_family_status}, and reported in one warning of class
#' \code{taxaid_pool_family_unresolved}. It is never dropped silently.
#'
#' @param genus_df Data frame with a \code{genus} column; optional context columns
#'   \code{kingdom}, \code{phylum}, \code{class}, \code{order} (strongly recommended
#'   under the Catalogue of Life, which holds cross-phylum homonyms).
#' @param cache_dir Optional directory; each answered genus is cached there (keyed by
#'   the taxonomy, the genus and its context), so a rerun asks GBIF only for new genera.
#' @return \code{genus_df} (as a data frame) with columns \code{genus_key},
#'   \code{family}, \code{family_key} (character) and \code{pool_family_status}
#'   (\code{"ok"}, \code{"no_match"}, \code{"higher_rank"} or \code{"no_family"}) appended.
#' @seealso \code{\link{check_pool_family_coverage}}
#' @export
pool_family_keys <- function(genus_df, cache_dir = NULL) {
  if (!is.data.frame(genus_df)) stop("pool_family_keys: 'genus_df' must be a data frame with a 'genus' column.", call. = FALSE)
  if (!"genus" %in% names(genus_df)) stop("pool_family_keys: 'genus_df' has no 'genus' column.", call. = FALSE)
  if (!is.null(cache_dir) && (!is.character(cache_dir) || length(cache_dir) != 1L || is.na(cache_dir))) {
    stop("pool_family_keys: 'cache_dir' must be NULL or a single directory path.", call. = FALSE)
  }
  df <- as.data.frame(genus_df, stringsAsFactors = FALSE)
  rownames(df) <- NULL
  taxonomy <- TaxaTools::taxaid_gbif_taxonomy()
  ctx_cols <- intersect(.POOL_CONTEXT_RANKS, names(df))
  res <- lapply(seq_len(nrow(df)), function(i) {
    ctx <- lapply(stats::setNames(ctx_cols, ctx_cols), function(cc) { v <- as.character(df[[cc]][i]); if (is.na(v) || !nzchar(v)) NULL else v })
    .pool_family_one(as.character(df$genus[i]), ctx, taxonomy, cache_dir)
  })
  df$genus_key <- vapply(res, `[[`, "", "genus_key")
  df$family <- vapply(res, `[[`, "", "family")
  df$family_key <- vapply(res, `[[`, "", "family_key")
  df$pool_family_status <- vapply(res, `[[`, "", "status")
  bad <- df$pool_family_status != "ok"
  if (any(bad)) {
    warning(structure(class = c("taxaid_pool_family_unresolved", "warning", "condition"), list(
      message = sprintf(paste0("pool_family_keys: %d genus/genera have no family key in GBIF's classification (%s) and are not ",
                               "covered by any family request: %s. Resolve them (context columns, spelling) or request them another way."),
                        sum(bad), taxonomy, paste(sprintf("%s (%s)", df$genus[bad], df$pool_family_status[bad]), collapse = ", ")),
      call = NULL)))
  }
  df
}

.pool_family_na <- function(status, genus_key = NA_character_)
  list(genus_key = genus_key, family = NA_character_, family_key = NA_character_, status = status)

.pool_family_one <- function(genus, ctx, taxonomy, cache_dir) {
  if (is.na(genus) || !nzchar(genus)) return(.pool_family_na("no_match"))
  cpath <- NULL
  if (!is.null(cache_dir)) {
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    cpath <- file.path(cache_dir, paste0(rlang::hash(list("pool_family_keys_v1", taxonomy, genus, ctx)), "_pool_family.rds"))
    if (file.exists(cpath)) { hit <- tryCatch(readRDS(cpath), error = function(e) NULL); if (is.list(hit) && identical(hit$status, "ok")) return(hit) }
  }
  out <- if (identical(taxonomy, .gbif_backbone_checklist())) .pool_family_backbone(genus, ctx, taxonomy) else .pool_family_v2(genus, ctx, taxonomy)
  if (!is.null(cpath) && identical(out$status, "ok")) saveRDS(out, cpath)
  out
}

.pool_family_v2 <- function(genus, ctx, taxonomy) {
  url <- .gbif_query_url("https://api.gbif.org/v2/species/match",
                         c(list(scientificName = genus, checklistKey = taxonomy, rank = "GENUS"), ctx))
  m <- .gbif_match_get(url)
  mt <- toupper(as.character((m$diagnostics %||% list())$matchType %||% NA_character_))
  u <- m$usage
  if (is.null(u) || is.null(u$key) || identical(mt, "NONE")) return(.pool_family_na("no_match"))
  if (identical(mt, "HIGHERRANK") || !identical(toupper(as.character(u$rank %||% "")), "GENUS")) return(.pool_family_na("higher_rank"))
  acc <- m$acceptedUsage
  gkey <- as.character(if (!is.null(acc) && !is.null(acc$key)) acc$key else u$key)
  fam <- Filter(function(e) identical(toupper(as.character(e$rank %||% "")), "FAMILY"), m$classification %||% list())
  if (!length(fam)) return(.pool_family_na("no_family", gkey))
  list(genus_key = gkey, family = as.character(fam[[1]]$name), family_key = as.character(fam[[1]]$key), status = "ok")
}

.pool_family_backbone <- function(genus, ctx, taxonomy) {
  rec <- do.call(rgbif::name_backbone, c(list(name = genus, rank = "genus"), ctx, list(checklistKey = taxonomy)))
  f <- function(x) { v <- rec[[x]]; if (is.null(v) || !length(v)) NA else v[[1L]] }
  mt <- toupper(as.character(f("matchType")))
  own <- .gbif_taxon_key(f("usageKey"), "pool_family_keys", taxonomy)
  if (!length(own) || is.na(own) || identical(mt, "NONE")) return(.pool_family_na("no_match"))
  if (identical(mt, "HIGHERRANK") || !identical(toupper(as.character(f("rank"))), "GENUS")) return(.pool_family_na("higher_rank"))
  gkey <- TaxaTools::taxaid_gbif_accepted_key(own, .gbif_taxon_key(f("acceptedUsageKey"), "pool_family_keys", taxonomy), f("status"))
  fkey <- .gbif_taxon_key(f("familyKey"), "pool_family_keys", taxonomy)
  if (!length(fkey) || is.na(fkey)) return(.pool_family_na("no_family", gkey))
  list(genus_key = gkey, family = as.character(f("family")), family_key = fkey, status = "ok")
}

#' Check that an occurrence-pool request covers every genus GBIF holds records for
#'
#' After the pool's family keys are chosen, checks each genus from
#' \code{\link{pool_family_keys}}: it is covered when its family key (or its own
#' genus key) is among \code{requested_keys}. A genus that is not covered is asked
#' for its record count in \code{geometry} under the session taxonomy (GBIF
#' occurrence search, \code{limit = 0}, present records with coordinates); a count
#' of 0 passes (GBIF holds nothing there to miss). Any genus with records that the
#' request misses stops the run with a condition of class
#' \code{taxaid_pool_family_gap}, which lists every such genus (family, key, count)
#' and carries them as \code{$gaps}. A genus with no key (see
#' \code{pool_family_keys}) is reported as \code{"unresolved"} with a warning of
#' class \code{taxaid_pool_family_unresolved}; it is never counted as covered. A
#' failed count request stops; it never passes.
#'
#' @param pool_keys The output of \code{\link{pool_family_keys}} (columns
#'   \code{genus}, \code{genus_key}, \code{family}, \code{family_key}).
#' @param requested_keys Character vector of the taxon keys the pool is requested by.
#' @param geometry Optional WKT polygon of the pool (as given to the download); NULL
#'   counts globally.
#' @return Invisibly, \code{pool_keys} with \code{coverage} (\code{"family_requested"},
#'   \code{"genus_requested"}, \code{"none_in_geometry"} or \code{"unresolved"}) and
#'   \code{n_in_geometry} (integer; NA where no count was needed).
#' @seealso \code{\link{pool_family_keys}}
#' @export
check_pool_family_coverage <- function(pool_keys, requested_keys, geometry = NULL) {
  need <- c("genus", "genus_key", "family", "family_key")
  if (!is.data.frame(pool_keys) || !all(need %in% names(pool_keys))) {
    stop("check_pool_family_coverage: 'pool_keys' must be pool_family_keys() output with columns ", paste(need, collapse = ", "), ".", call. = FALSE)
  }
  if (!is.character(requested_keys)) stop("check_pool_family_coverage: 'requested_keys' must be a character vector of taxon keys.", call. = FALSE)
  if (!is.null(geometry) && (!is.character(geometry) || length(geometry) != 1L || is.na(geometry))) {
    stop("check_pool_family_coverage: 'geometry' must be NULL or one WKT string.", call. = FALSE)
  }
  taxonomy <- TaxaTools::taxaid_gbif_taxonomy()
  pk <- as.data.frame(pool_keys, stringsAsFactors = FALSE)
  req <- requested_keys[!is.na(requested_keys)]
  gk <- as.character(pk$genus_key); fk <- as.character(pk$family_key)
  cov <- ifelse(is.na(gk), "unresolved", ifelse(!is.na(fk) & fk %in% req, "family_requested", ifelse(gk %in% req, "genus_requested", NA_character_)))
  n <- rep(NA_integer_, nrow(pk))
  for (i in which(is.na(cov))) {
    url <- .gbif_query_url("https://api.gbif.org/v1/occurrence/search",
                           list(taxonKey = gk[i], checklistKey = taxonomy, occurrenceStatus = "PRESENT", hasCoordinate = "true",
                                geometry = geometry, limit = "0"))
    cnt <- .gbif_search_get(url)$count
    if (is.null(cnt) || length(cnt) != 1L || is.na(suppressWarnings(as.integer(cnt)))) {
      stop(sprintf("check_pool_family_coverage: GBIF returned no record count for genus %s (key %s).", pk$genus[i], gk[i]), call. = FALSE)
    }
    n[i] <- as.integer(cnt)
    cov[i] <- if (n[i] > 0L) "gap" else "none_in_geometry"
  }
  pk$coverage <- cov; pk$n_in_geometry <- n
  if (any(cov == "unresolved")) {
    warning(structure(class = c("taxaid_pool_family_unresolved", "warning", "condition"), list(
      message = sprintf("check_pool_family_coverage: %d genus/genera have no GBIF key and could not be checked: %s.",
                        sum(cov == "unresolved"), paste(pk$genus[cov == "unresolved"], collapse = ", ")),
      call = NULL)))
  }
  if (any(cov == "none_in_geometry")) {
    message(sprintf("check_pool_family_coverage: %d genus/genera outside the request hold 0 records in the geometry: %s.",
                    sum(cov == "none_in_geometry"), paste(pk$genus[cov == "none_in_geometry"], collapse = ", ")))
  }
  if (any(cov == "gap")) {
    g <- pk[cov == "gap", , drop = FALSE]; rownames(g) <- NULL
    stop(structure(class = c("taxaid_pool_family_gap", "error", "condition"), list(
      message = sprintf(paste0("check_pool_family_coverage: %d genus/genera hold records in the pool's geometry (%s) under families the ",
                               "request does not cover, so every one of their records would be missed: %s. Request these family keys."),
                        nrow(g), taxonomy, paste(sprintf("%s -> %s %s (%s record(s))", g$genus, g$family, g$family_key,
                                                         format(g$n_in_geometry, big.mark = ",", trim = TRUE)), collapse = "; ")),
      call = NULL, gaps = g)))
  }
  invisible(pk)
}

# The rank of the usage a key points to (get_keys_from_context()'s accepted_rank for a synonym): one v2 match by usageKey in
# the session taxonomy (verified 12-17: usageKey=KVLX8 -> Oxudercinae, SUBFAMILY). NA when GBIF does not answer. Mockable.
.gkfc_accepted_rank <- function(key, taxonomy) {
  m <- tryCatch(.gbif_match_get(.gbif_query_url("https://api.gbif.org/v2/species/match", list(usageKey = key, checklistKey = taxonomy))),
                error = function(e) NULL)
  r <- if (is.null(m) || is.null(m$usage)) NA_character_ else as.character(m$usage$rank %||% NA_character_)
  if (!length(r) || !nzchar(r)) NA_character_ else toupper(r)
}

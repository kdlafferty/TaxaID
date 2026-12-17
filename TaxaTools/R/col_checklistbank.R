# Catalogue of Life (COL) reads through the ChecklistBank API (S6b step 3; Kevin 4a, 12-16: httr2, no new dependency).
#
# Used only when the session taxonomy (taxaid_gbif_taxonomy()) is COL. They replace the rgbif calls that are
# Backbone-only (name_lookup, name_usage(data = "children"), name_usage(data = "vernacularNames")); under the
# Backbone those rgbif calls are kept unchanged. Results are shaped like rcol's (list(result = <tibble>, meta =
# <tibble: total, offset, limit>)), so rcol could replace these three functions later without changing callers.
#
# Which release: GBIF interprets occurrences and matches names against ONE COL XR release, named by the DOI on
# GBIF's COL dataset record (7ddf754f...). That DOI is resolved once per session to its ChecklistBank dataset key
# (doi.org handle -> checklistbank.org/dataset/<key>), so lookups here read the SAME release GBIF serves, not
# ChecklistBank's latest (12-16: GBIF served COL26.8 XR, key 316165, while the latest was COL26.11 XR, 317037).
# The release (key, alias, version, DOI) is kept for recording in outputs (S6b §5).

.CLB_BASE <- "https://api.checklistbank.org"
.col_state <- new.env(parent = emptyenv())

#' GET one ChecklistBank/GBIF/doi.org JSON resource; a non-2xx or transport failure is a classed error
#' (`taxaid_col_api_error`), never NULL
#' @noRd
.col_get_json <- function(url, query = list(), tries = 3L) {
  req <- httr2::request(url)
  if (length(query)) req <- httr2::req_url_query(req, !!!query)
  req <- httr2::req_user_agent(req, "TaxaID (https://github.com/DOI-USGS/TaxaID)")
  req <- httr2::req_timeout(req, 60)
  req <- httr2::req_retry(req, max_tries = tries)
  req <- httr2::req_error(req, is_error = function(r) FALSE)
  resp <- tryCatch(httr2::req_perform(req), error = function(e) e)
  fail <- function(msg) {
    stop(structure(class = c("taxaid_col_api_error", "error", "condition"), list(
      message = sprintf("ChecklistBank/COL request failed (%s): %s", url, msg), call = NULL
    )))
  }
  if (inherits(resp, "error")) fail(conditionMessage(resp))
  st <- httr2::resp_status(resp)
  if (st >= 300L) fail(sprintf("HTTP %d", st))
  httr2::resp_body_json(resp, simplifyVector = FALSE)
}

#' The ChecklistBank release GBIF currently serves for COL XR, resolved from GBIF's DOI once per session.
#' Returns list(key, alias, version, doi, gbif_doi). Stops (class `taxaid_col_release_unresolved`) when the
#' DOI cannot be resolved to exactly one ChecklistBank release whose own DOI is the same.
#' @noRd
.col_release <- function(refresh = FALSE) {
  if (!refresh && !is.null(.col_state$release)) return(.col_state$release)
  unresolved <- function(msg) {
    stop(structure(class = c("taxaid_col_release_unresolved", "error", "condition"), list(
      message = paste0("Could not resolve the Catalogue of Life release GBIF serves: ", msg,
                       ". Catalogue of Life lookups need it, so that they read the release GBIF matches against."),
      call = NULL
    )))
  }
  norm <- function(d) tolower(sub("^(https?://(dx\\.)?doi\\.org/|doi:)", "", trimws(as.character(d))))
  g <- .col_get_json(sprintf("https://api.gbif.org/v1/dataset/%s", taxaid_gbif_taxonomy("col")))
  gdoi <- norm(g$doi %||% "")
  if (!grepl("^10\\.48580/", gdoi)) unresolved(sprintf("GBIF's COL record carries no COL DOI (\"%s\")", gdoi))
  h <- .col_get_json(sprintf("https://doi.org/api/handles/%s", gdoi))
  urls <- vapply(Filter(function(v) identical(v$type, "URL"), h$values %||% list()),
                 function(v) as.character(v$data$value), character(1))
  m <- regmatches(urls, regexpr("checklistbank\\.org/dataset/[0-9]+", urls))
  key <- unique(sub(".*/dataset/", "", m))
  if (length(key) != 1L) unresolved(sprintf("DOI %s resolves to %d ChecklistBank datasets", gdoi, length(key)))
  rec <- .col_get_json(sprintf("%s/dataset/%s", .CLB_BASE, key))
  if (!identical(norm(rec$doi %||% ""), gdoi)) unresolved(sprintf("ChecklistBank dataset %s does not carry DOI %s", key, gdoi))
  rel <- list(key = key, alias = as.character(rec$alias %||% NA), version = as.character(rec$version %||% NA),
              doi = gdoi, gbif_doi = gdoi)
  .col_state$release <- rel
  rel
}

#' rcol-shaped result
#' @noRd
.col_result <- function(rows, total, offset = 0L, limit = NA_integer_) {
  list(result = tibble::as_tibble(rows), meta = tibble::tibble(total = as.integer(total), offset = as.integer(offset), limit = as.integer(limit)))
}

#' Name-usage search in the COL release GBIF serves (replaces rgbif::name_lookup for HIGHERRANK recovery).
#' One row per usage: id, accepted_id (the usage's own id when accepted), name, rank (upper case),
#' status, kingdom.
#' @noRd
.col_search <- function(q, rank = NULL, dataset_key = .col_release()$key, limit = 20L) {
  query <- list(q = q, type = "EXACT", limit = limit)
  if (!is.null(rank)) { query$minRank <- tolower(rank); query$maxRank <- tolower(rank) }
  b <- .col_get_json(sprintf("%s/dataset/%s/nameusage/search", .CLB_BASE, dataset_key), query)
  res <- b$result %||% list()
  rows <- data.frame(
    id = vapply(res, function(x) as.character(x$usage$id %||% x$id %||% NA), character(1)),
    accepted_id = vapply(res, function(x) as.character(x$usage$accepted$id %||% x$usage$id %||% x$id %||% NA), character(1)),
    name = vapply(res, function(x) as.character(x$usage$name$scientificName %||% NA), character(1)),
    rank = toupper(vapply(res, function(x) as.character(x$usage$name$rank %||% NA), character(1))),
    status = toupper(vapply(res, function(x) as.character(x$usage$status %||% NA), character(1))),
    kingdom = vapply(res, function(x) {
      cl <- x$classification %||% list()
      k <- Filter(function(z) identical(tolower(z$rank %||% ""), "kingdom"), cl)
      if (length(k)) as.character(k[[1]]$name) else NA_character_
    }, character(1)),
    stringsAsFactors = FALSE
  )
  .col_result(rows, b$total %||% nrow(rows), b$offset %||% 0L, limit)
}

#' Children of one COL taxon, all pages (replaces rgbif::name_usage(data = "children")). Path verified 12-16:
#' /dataset/{key}/tree/{id}/children (the /taxon/{id}/children path is 404). One row per child: key, name
#' (no authorship), rank (upper case), taxonomicStatus (upper case).
#' @noRd
.col_children <- function(id, dataset_key = .col_release()$key, limit = 1000L, page = 500L) {
  out <- list(); offset <- 0L; total <- NA_integer_
  repeat {
    b <- .col_get_json(sprintf("%s/dataset/%s/tree/%s/children", .CLB_BASE, dataset_key, utils::URLencode(id, reserved = TRUE)),
                       list(limit = page, offset = offset))
    res <- b$result %||% list()
    total <- as.integer(b$total %||% NA)
    if (length(res)) out <- c(out, res)
    offset <- offset + length(res)
    if (!length(res) || isTRUE(b$last) || length(out) >= limit || (!is.na(total) && offset >= total)) break
  }
  out <- utils::head(out, limit)
  rows <- data.frame(
    key = vapply(out, function(x) as.character(x$id %||% NA), character(1)),
    canonicalName = vapply(out, function(x) as.character(x$name %||% NA), character(1)),
    rank = toupper(vapply(out, function(x) as.character(x$rank %||% NA), character(1))),
    taxonomicStatus = .col_status_map(vapply(out, function(x) as.character(x$status %||% NA), character(1))),
    stringsAsFactors = FALSE
  )
  .col_result(rows, if (is.na(total)) nrow(rows) else total, 0L, limit)
}

#' COL taxonomic status -> the GBIF vocabulary TaxaID filters on (decided 12-16 15:13). "provisionally
#' accepted" -> DOUBTFUL, the Backbone's own "accepted but uncertain", so census defaults (status_filter =
#' "ACCEPTED") behave the same under both taxonomies. An unmapped value stops (class
#' `taxaid_col_unmapped_status`): a status TaxaID does not know must not silently drop or keep a taxon.
#' @noRd
.col_status_map <- function(x) {
  map <- c("accepted" = "ACCEPTED", "provisionally accepted" = "DOUBTFUL", "synonym" = "SYNONYM",
           "ambiguous synonym" = "SYNONYM", "misapplied" = "MISAPPLIED")
  k <- tolower(trimws(x))
  bad <- !is.na(k) & !k %in% names(map)
  if (any(bad)) {
    stop(structure(class = c("taxaid_col_unmapped_status", "error", "condition"), list(
      message = sprintf("Catalogue of Life taxonomic status not mapped for TaxaID: %s. Known: %s.",
                        paste0("\"", unique(x[bad]), "\"", collapse = ", "), paste(names(map), collapse = ", ")),
      call = NULL
    )))
  }
  out <- unname(map[k]); out[is.na(k)] <- NA_character_
  out
}

#' Rank order for descent (coarse -> fine); ranks not listed (e.g. "UNRANKED") are crossed, never kept
#' @noRd
.COL_RANK_ORDER <- c("KINGDOM", "PHYLUM", "CLASS", "ORDER", "SUPERFAMILY", "FAMILY", "SUBFAMILY", "TRIBE", "SUBTRIBE",
                     "GENUS", "SUBGENUS", "SECTION", "SUBSECTION", "SERIES", "SPECIES", "SUBSPECIES", "VARIETY", "FORM")

#' Descendants of one COL taxon at `target_rank`, crossing intermediate nodes (COL puts subfamilies, tribes and
#' unranked groups between a family and its genera, and subgenera/sections between a genus and its species; 12-16:
#' Gobiidae's 87 children were 6 subfamily + 53 unranked + 26 genus + 1 species). A child at the target rank is
#' kept; a child coarser than the target, or unranked, is descended into; a child finer than the target is not
#' (a species directly under a family is not a genus). `max_depth` caps the descent (warning, class
#' `taxaid_col_descent_capped`); a visited set guards cycles. The result carries attr "col_nodes_crossed".
#' @noRd
.col_descend <- function(id, target_rank, dataset_key = .col_release()$key, max_depth = 6L) {
  tgt <- match(toupper(target_rank), .COL_RANK_ORDER)
  if (is.na(tgt)) stop("`target_rank` must be one of: ", paste(.COL_RANK_ORDER, collapse = ", "), call. = FALSE)
  kept <- list(); crossed <- 0L; visited <- character(0); frontier <- id; depth <- 0L
  while (length(frontier)) {
    if (depth >= max_depth) {
      warning(structure(class = c("taxaid_col_descent_capped", "warning", "condition"), list(
        message = sprintf("Catalogue of Life descent below %s stopped at depth %d with %d node(s) not expanded; %s-rank taxa below them are missing.",
                          id, max_depth, length(frontier), tolower(target_rank)), call = NULL)))
      break
    }
    nxt <- character(0)
    for (f in setdiff(frontier, visited)) {
      visited <- c(visited, f)
      ch <- .col_children(f, dataset_key = dataset_key)$result
      if (!nrow(ch)) next
      pos <- match(ch$rank, .COL_RANK_ORDER)
      kept[[length(kept) + 1L]] <- ch[!is.na(pos) & pos == tgt, , drop = FALSE]
      down <- is.na(pos) | pos < tgt
      crossed <- crossed + sum(down)
      nxt <- c(nxt, ch$key[down])
    }
    frontier <- unique(nxt); depth <- depth + 1L
  }
  out <- if (length(kept)) do.call(rbind, kept) else
    data.frame(key = character(0), canonicalName = character(0), rank = character(0), taxonomicStatus = character(0))
  out <- out[!duplicated(out$key), , drop = FALSE]
  attr(out, "col_nodes_crossed") <- crossed
  out
}

#' Every species-rank usage below one COL taxon, by ONE paged search (S6b step 3b; V14: Gobiidae 4,889 usages in 5
#' requests vs 90 by tree descent). The search returns every status (V15: Gobiidae 2,142 accepted, 227 provisionally
#' accepted, 2,472 synonym, 48 ambiguous synonym), so statuses go through .col_status_map and synonyms/misapplied names
#' are DROPPED here: a synonym is never counted as a species. The genus comes from each usage's classification.
#' Stops (class `taxaid_col_search_incomplete`) when the total is missing or the rows read differ from the total, so
#' a caller can fall back to the descent instead of truncating silently.
#' @noRd
.col_species_search <- function(id, dataset_key = .col_release()$key, page = 1000L, max_pages = 200L) {
  out <- list(); offset <- 0L; total <- NA_integer_; pages <- 0L
  repeat {
    b <- .col_get_json(sprintf("%s/dataset/%s/nameusage/search", .CLB_BASE, dataset_key),
                       list(TAXON_ID = id, rank = "species", limit = page, offset = offset))
    res <- b$result %||% list(); pages <- pages + 1L
    total <- suppressWarnings(as.integer(b$total %||% NA))
    out <- c(out, res); offset <- offset + length(res)
    if (!length(res) || isTRUE(b$last) || isTRUE(offset >= total) || pages >= max_pages) break
  }
  if (is.na(total) || length(out) != total) {
    stop(structure(class = c("taxaid_col_search_incomplete", "error", "condition"), list(
      message = sprintf("ChecklistBank species search below %s read %d of %s usage(s) in %d page(s).", id, length(out),
                        if (is.na(total)) "an unknown number of" else format(total), pages),
      call = NULL
    )))
  }
  genus_of <- function(x, what) {
    g <- Filter(function(z) identical(tolower(z$rank %||% ""), "genus"), x$classification %||% list())
    if (length(g)) as.character(g[[1]][[what]] %||% NA) else NA_character_
  }
  rows <- data.frame(
    key = vapply(out, function(x) as.character(x$usage$id %||% x$id %||% NA), character(1)),
    canonicalName = vapply(out, function(x) as.character(x$usage$name$scientificName %||% NA), character(1)),
    rank = toupper(vapply(out, function(x) as.character(x$usage$name$rank %||% NA), character(1))),
    taxonomicStatus = .col_status_map(vapply(out, function(x) as.character(x$usage$status %||% NA), character(1))),
    genus_key = vapply(out, genus_of, character(1), what = "id"),
    genus = vapply(out, genus_of, character(1), what = "name"),
    stringsAsFactors = FALSE
  )
  rows <- rows[rows$rank == "SPECIES" & !rows$taxonomicStatus %in% c("SYNONYM", "MISAPPLIED"), , drop = FALSE]
  attr(rows, "n_read") <- length(out)
  rows
}

#' Species below one COL taxon: the paged search first, the tree descent as the fallback (on a search error or an
#' incomplete read). The result carries attr "col_census_path" ("search", or "descent: <reason>").
#' @noRd
.col_species_under <- function(id, dataset_key = .col_release()$key) {
  r <- tryCatch(.col_species_search(id, dataset_key = dataset_key), error = function(e) e)
  if (!inherits(r, "error")) {
    attr(r, "col_census_path") <- "search"
    return(r)
  }
  why <- gsub("\\s+", " ", conditionMessage(r))
  message(sprintf("  Catalogue of Life: species search below %s failed (%s); using the tree descent.", id, substr(why, 1L, 160L)))
  d <- .col_descend(id, "species", dataset_key = dataset_key)
  d <- d[!d$taxonomicStatus %in% c("SYNONYM", "MISAPPLIED"), , drop = FALSE]
  attr(d, "col_census_path") <- paste("descent:", substr(why, 1L, 160L))
  d
}

#' Vernacular names of one COL taxon (replaces rgbif::name_usage(data = "vernacularNames")). One row per name:
#' vernacularName, language (ISO 639-3, e.g. "eng", as GBIF uses).
#' @noRd
.col_vernacular <- function(id, dataset_key = .col_release()$key, lang = NULL) {
  b <- .col_get_json(sprintf("%s/dataset/%s/taxon/%s/vernacular", .CLB_BASE, dataset_key, utils::URLencode(id, reserved = TRUE)),
                     if (is.null(lang)) list() else list(lang = lang))
  res <- if (is.list(b) && !is.null(names(b)) && !is.null(b$result)) b$result else b
  rows <- data.frame(
    vernacularName = vapply(res, function(x) as.character(x$name %||% NA), character(1)),
    language = vapply(res, function(x) as.character(x$language %||% NA), character(1)),
    stringsAsFactors = FALSE
  )
  .col_result(rows, nrow(rows))
}


#' Catalogue of Life name search, and the COL release GBIF serves
#'
#' `taxaid_col_search()` searches the Catalogue of Life release GBIF currently
#' serves (through ChecklistBank) for a name at a rank; TaxaFetch uses it to
#' recover a key at the expected rank when GBIF's name match lands on a much
#' coarser rank. `taxaid_col_release()` reports that release.
#'
#' @param q Character. The name.
#' @param rank Character or `NULL`. Restrict to this rank (e.g. `"family"`).
#' @param limit Integer. Maximum usages returned. Default 20.
#' @return `taxaid_col_search()`: a list, `result` (a tibble: `id`,
#'   `accepted_id`, `name`, `rank`, `status`, `kingdom`) and `meta` (a tibble:
#'   `total`, `offset`, `limit`). `taxaid_col_release()`: a list, `key`
#'   (ChecklistBank dataset key), `alias`, `version`, `doi`.
#' @details Both read the network (api.gbif.org, doi.org,
#'   api.checklistbank.org; public, no key). The release is resolved from the
#'   DOI on GBIF's Catalogue of Life dataset record, once per session, so a
#'   search reads the same release GBIF matches names against. Only the
#'   release's key, alias, version and DOI are kept, for the session; nothing
#'   else from GBIF's dataset record is cached or recorded.
#' @section Disclaimer:
#' Any use of trade, firm, or product names is for descriptive purposes only
#' and does not imply endorsement by the U.S. Government. The Catalogue of Life
#' and ChecklistBank are named as data sources.
#' @export
taxaid_col_search <- function(q, rank = NULL, limit = 20L) {
  .col_search(q, rank = rank, limit = limit)
}

#' @rdname taxaid_col_search
#' @export
taxaid_col_release <- function() {
  .col_release()[c("key", "alias", "version", "doi")]
}

#' Catalogue of Life classification of taxon ids
#'
#' For each Catalogue of Life id, its own name and rank and its kingdom,
#' phylum, class, order, family and genus, read from ChecklistBank in the
#' release GBIF serves. Used where GBIF's species API cannot answer: it
#' resolves only GBIF Backbone keys.
#'
#' @param ids Character Catalogue of Life ids (e.g. occurrence-count facet keys
#'   under the Catalogue of Life). `NA` gives an `NA` row.
#' @param dataset_key The ChecklistBank release; defaults to the one GBIF serves
#'   ([taxaid_col_release()]).
#' @return A data frame with one row per id, in order: `id`, `taxon_name`,
#'   `rank` (upper case), `kingdom`, `phylum`, `class`, `order`, `family`,
#'   `genus`. Ranks the Catalogue of Life inserts between these (gigaclass,
#'   superclass, suborder, ...) are not returned. An id whose request fails
#'   (for example a COL synonym id, which `/taxon/{id}` does not serve) gives a
#'   row of `NA`; all such ids are named in ONE warning (class
#'   `taxaid_col_classification_failed`) and listed in `attr(, "failed_ids")`.
#' @details Two requests per distinct id (`/taxon/{id}` and its
#'   `/classification`, which lists ancestors only). Network: api.checklistbank.org
#'   (public, no key).
#' @section Disclaimer:
#' Any use of trade, firm, or product names is for descriptive purposes only
#' and does not imply endorsement by the U.S. Government. The Catalogue of Life
#' and ChecklistBank are named as data sources.
#' @export
taxaid_col_classification <- function(ids, dataset_key = .col_release()$key) {
  ranks <- c("kingdom", "phylum", "class", "order", "family", "genus")
  ids <- as.character(ids)
  one <- function(id) {
    tx <- .col_get_json(sprintf("%s/dataset/%s/taxon/%s", .CLB_BASE, dataset_key, utils::URLencode(id, reserved = TRUE)))
    cl <- .col_get_json(sprintf("%s/dataset/%s/taxon/%s/classification", .CLB_BASE, dataset_key, utils::URLencode(id, reserved = TRUE)))
    own_rank <- tolower(as.character(tx$name$rank %||% NA))
    own_name <- as.character(tx$name$scientificName %||% NA)
    lin <- vapply(ranks, function(r) {
      if (identical(own_rank, r)) return(own_name) # classification excludes the taxon itself
      z <- Filter(function(x) identical(tolower(x$rank %||% ""), r), cl %||% list())
      if (length(z)) as.character(z[[1]]$name) else NA_character_
    }, character(1))
    c(taxon_name = own_name, rank = toupper(own_rank), lin)
  }
  u <- unique(ids[!is.na(ids)])
  na_row <- stats::setNames(rep(NA_character_, 2L + length(ranks)), c("taxon_name", "rank", ranks))
  failed <- character(0)
  rows <- lapply(u, function(id) tryCatch(one(id), taxaid_col_api_error = function(e) { failed <<- c(failed, id); na_row }))
  names(rows) <- u
  if (length(failed)) {
    warning(structure(class = c("taxaid_col_classification_failed", "warning", "condition"), list(
      message = sprintf("taxaid_col_classification: %d id(s) could not be read from ChecklistBank and are NA (e.g. %s).",
                        length(failed), paste(utils::head(failed, 5L), collapse = ", ")), call = NULL)))
  }
  m <- do.call(rbind, lapply(ids, function(id) if (is.na(id)) na_row else rows[[id]]))
  if (is.null(m)) m <- matrix(character(0), 0L, 2L + length(ranks), dimnames = list(NULL, names(na_row)))
  out <- data.frame(id = ids, m, stringsAsFactors = FALSE, row.names = NULL)
  attr(out, "failed_ids") <- failed
  out
}

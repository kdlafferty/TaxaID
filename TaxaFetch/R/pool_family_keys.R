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
.POOL_PLACED <- c("ok", "ok_genus_key", "ok_via_species", "ok_via_species_genus_changed", "ok_fuzzy")   # every placed status: request its family_key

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
#' genus, \code{checklistKey} = the session checklist, \code{taxonRank=GENUS}: v2's rank
#' parameter -- it does not read \code{rank}, and without the rank some genera match only
#' HIGHERRANK, e.g. Epiactis); the family
#' is the FAMILY entry of the returned classification (never a subfamily), and a
#' synonym genus is replaced by its accepted usage. Under the GBIF Backbone the
#' match is \code{rgbif::name_backbone()} and the family is its \code{familyKey}.
#'
#' A genus matched EXACT whose classification has no FAMILY entry (the Catalogue of
#' Life files some genera under a subfamily only, e.g. Amphisamytha, Albinaria) is
#' requested by its OWN genus key: \code{family_key} = the genus key, \code{family = NA},
#' status \code{"ok_genus_key"}, reported in a message (an occurrence request by taxon
#' key is hierarchical, so the genus's records are covered; its siblings are not).
#'
#' A genus GBIF cannot place -- no match or a match above genus rank (HIGHERRANK) -- is
#' KEPT, with \code{family_key = NA} and its reason in \code{pool_family_status}, and
#' reported in one warning of class \code{taxaid_pool_family_unresolved}. It is never
#' dropped silently.
#'
#' A genus matched only FUZZY (GBIF matched a different spelling) is NOT placed by
#' default: status \code{"fuzzy_match"}, no keys, listed in the unresolved warning
#' and attribute -- unless a binomial in \code{species} places it (an EXACT species
#' match is tried first). A fuzzy answer is a typo corrected (\code{"Grateloupa"} ->
#' Grateloupia) or a genus the taxonomy does not hold matched to a near-homonym that
#' can sit in another family (\code{"Sebastas"} -> Sebastapistes, Scorpaenidae, when
#' Sebastes, Sebastidae, was meant); in the second case requesting its family misses
#' every record of the genus meant, and the coverage and presence checks then check
#' the wrong genus, so the loss would be silent. Not placing it turns that into a
#' warning the user resolves. Every fuzzy answer is counted in a message and listed
#' in \code{attr(, "pool_family_fuzzy")}.
#'
#' @param genus_df Data frame with a \code{genus} column; optional context columns
#'   \code{kingdom}, \code{phylum}, \code{class}, \code{order} (strongly recommended
#'   under the Catalogue of Life, which holds cross-phylum homonyms).
#' An optional \code{lineage_family} column (the family the match lineage gives the
#' genus) is used only to RETRY a genus whose first match is HIGHERRANK -- a homonym
#' inside the given kingdom/phylum (Grateloupia: several accepted genera of that name
#' in Rhodophyta under COL): the match is asked once more with \code{family} added to
#' the context, and an EXACT genus answer is kept (reported in a message). It is never
#' used on the first pass, because a lineage family name can be one the taxonomy no
#' longer uses for the genus. The column is returned unchanged.
#' An optional \code{species} column (up to 3 matched binomials of the genus,
#' separated by \code{";"}, tried in the order given; later ones are ignored) is used only
#' when the genus itself gets no genus-rank match, or only a FUZZY one: each binomial is matched in the
#' session taxonomy with the same context until one is placed; when that match is EXACT and resolves
#' to a SPECIES, the GENUS and FAMILY entries of its classification are taken --
#' status \code{"ok_via_species"}, or \code{"ok_via_species_genus_changed"} when the
#' taxonomy files the species under another genus (a rename; the new genus's key is
#' returned). Both are reported in a message. Otherwise \code{"species_unresolved"}.
#'
#' @param cache_dir Optional directory; each answered genus is cached there (keyed by
#'   the taxonomy, the genus and its context, under the corrected \code{taxonRank} request:
#'   cache key v2), so a rerun asks GBIF only for new genera. A cached genus answer is
#'   reused only when it was an EXACT or FUZZY match at GENUS rank; anything else is asked
#'   again. A cached FUZZY answer is treated as a fresh one (see \code{accept_fuzzy}).
#' @param accept_fuzzy \code{FALSE} (default) or \code{TRUE}: place a genus GBIF matched
#'   only FUZZY by that match (status \code{"ok_fuzzy"}, its family key requested). Use
#'   it after checking the fuzzy answers in \code{attr(, "pool_family_fuzzy")}.
#' @return \code{genus_df} (as a data frame) with columns \code{genus_key},
#'   \code{family}, \code{family_key} (character) and \code{pool_family_status}
#'   (\code{"ok"}, \code{"ok_genus_key"}, \code{"ok_via_species"},
#'   \code{"ok_via_species_genus_changed"}, \code{"ok_fuzzy"} (\code{accept_fuzzy = TRUE}
#'   only), \code{"no_match"}, \code{"higher_rank"}, \code{"fuzzy_match"},
#'   \code{"no_family"} (Backbone only: a matched genus with no \code{familyKey}) or
#'   \code{"species_unresolved"}) appended. Every status starting \code{"ok"} is placed:
#'   request its \code{family_key}. Attribute \code{pool_family_unresolved}: the FULL
#'   list of unplaced genera (columns \code{genus}, \code{pool_family_status}; 0 rows when
#'   none); the warning names at most 10 of them and gives the count. Attribute
#'   \code{pool_family_fuzzy}: every genus GBIF matched only FUZZY (columns \code{genus},
#'   \code{matched_name}, \code{family}, \code{family_key} of the fuzzy answer, and the
#'   \code{pool_family_status} the genus ended with; 0 rows when none).
#' @seealso \code{\link{check_pool_family_coverage}}
#' @export
pool_family_keys <- function(genus_df, cache_dir = NULL, accept_fuzzy = FALSE) {
  if (!is.data.frame(genus_df)) stop("pool_family_keys: 'genus_df' must be a data frame with a 'genus' column.", call. = FALSE)
  if (!"genus" %in% names(genus_df)) stop("pool_family_keys: 'genus_df' has no 'genus' column.", call. = FALSE)
  if (!is.null(cache_dir) && (!is.character(cache_dir) || length(cache_dir) != 1L || is.na(cache_dir))) {
    stop("pool_family_keys: 'cache_dir' must be NULL or a single directory path.", call. = FALSE)
  }
  if (!is.logical(accept_fuzzy) || length(accept_fuzzy) != 1L || is.na(accept_fuzzy)) {
    stop("pool_family_keys: 'accept_fuzzy' must be TRUE or FALSE.", call. = FALSE)
  }
  df <- as.data.frame(genus_df, stringsAsFactors = FALSE)
  rownames(df) <- NULL
  taxonomy <- TaxaTools::taxaid_gbif_taxonomy()
  ctx_cols <- intersect(.POOL_CONTEXT_RANKS, names(df))
  has_sp <- "species" %in% names(df)
  has_lf <- "lineage_family" %in% names(df)
  res <- lapply(seq_len(nrow(df)), function(i) {
    ctx <- lapply(stats::setNames(ctx_cols, ctx_cols), function(cc) { v <- as.character(df[[cc]][i]); if (is.na(v) || !nzchar(v)) NULL else v })
    out <- .pool_family_fuzzy(.pool_family_one(as.character(df$genus[i]), ctx, taxonomy, cache_dir), accept_fuzzy)
    # col-pool-context (12-30): a HIGHERRANK genus is a homonym inside the given context; retry ONCE with the lineage family
    lf <- if (has_lf) as.character(df$lineage_family[i]) else NA_character_
    if (identical(out$status, "higher_rank") && !is.na(lf) && nzchar(lf)) {
      out2 <- .pool_family_fuzzy(.pool_family_one(as.character(df$genus[i]), c(ctx, list(family = lf)), taxonomy, cache_dir), accept_fuzzy)
      if (out2$status %in% .POOL_PLACED) out <- c(out2, list(via_lineage_family = lf)) else if (!is.null(out2$fuzzy)) out <- out2
    }
    # v3 (12-17): a genus GBIF cannot place at genus rank is resolved from a matched binomial's classification;
    # col-pool-context (12-30): up to 3 binomials (';'-separated), in the order given, until one is placed.
    # review rc1 F7: a FUZZY genus answer (placed or not) is tried through the binomials too -- an EXACT species match is
    # better evidence than a different spelling -- and is kept when no binomial places the genus
    sps <- if (has_sp && !is.na(df$species[i])) trimws(strsplit(as.character(df$species[i]), ";", fixed = TRUE)[[1]]) else character(0)
    sps <- utils::head(unique(sps[nzchar(sps)]), 3L)
    fz <- out$fuzzy
    if (out$status %in% c("no_match", "higher_rank", "fuzzy_match", "ok_fuzzy") && length(sps)) {
      keep <- out
      for (sp in sps) {
        out <- .pool_family_via_species(as.character(df$genus[i]), sp, ctx, taxonomy, cache_dir)
        if (out$status %in% .POOL_PLACED) { out$via_species <- sp; break }
      }
      if (!out$status %in% .POOL_PLACED && !is.null(fz)) out <- keep
    }
    if (!is.null(fz)) out$fuzzy <- fz
    out
  })
  df$genus_key <- vapply(res, `[[`, "", "genus_key")
  df$family <- vapply(res, `[[`, "", "family")
  df$family_key <- vapply(res, `[[`, "", "family_key")
  df$pool_family_status <- vapply(res, `[[`, "", "status")
  lfam <- vapply(res, function(r) r$via_lineage_family %||% NA_character_, "")
  if (any(!is.na(lfam))) message(sprintf("pool_family_keys: %d homonym genus/genera placed by retrying with the lineage family: %s.",
                                         sum(!is.na(lfam)), paste(sprintf("%s (%s)", df$genus[!is.na(lfam)], lfam[!is.na(lfam)]), collapse = ", ")))
  gko <- df$pool_family_status %in% "ok_genus_key"
  if (any(gko)) message(sprintf("pool_family_keys: %d genus/genera have no FAMILY in the taxonomy's classification and are requested by their own genus key: %s.",
                                sum(gko), paste(df$genus[gko], collapse = ", ")))
  via <- df$pool_family_status %in% c("ok_via_species", "ok_via_species_genus_changed")
  if (any(via)) {
    nw <- vapply(res, function(r) r$new_genus %||% NA_character_, "")
    vs <- vapply(res, function(r) r$via_species %||% NA_character_, "")
    message(sprintf("pool_family_keys: %d genus/genera placed through a matched species (the genus alone gave no genus-rank match): %s.",
                    sum(via), paste(ifelse(df$pool_family_status[via] == "ok_via_species_genus_changed",
                                           sprintf("%s -> %s (genus changed: %s is filed under %s; its key is used)", df$genus[via], nw[via], vs[via], nw[via]),
                                           sprintf("%s (via %s)", df$genus[via], vs[via])), collapse = "; ")))
  }
  isfz <- vapply(res, function(r) !is.null(r$fuzzy), logical(1))
  fzv <- function(f) vapply(res[isfz], function(r) as.character(r$fuzzy[[f]] %||% NA_character_), "")
  fuzzy_tab <- data.frame(genus = as.character(df$genus[isfz]), matched_name = fzv("matched_name"), family = fzv("family"),
                          family_key = fzv("family_key"), pool_family_status = df$pool_family_status[isfz], stringsAsFactors = FALSE)
  attr(df, "pool_family_fuzzy") <- fuzzy_tab
  if (any(isfz)) {
    message(sprintf(paste0("pool_family_keys: %d genus/genera matched only FUZZY (a different spelling, possibly a genus of another family): %s. ",
                           "%s The full list is attr(<result>, \"pool_family_fuzzy\")."),
                    sum(isfz), paste(sprintf("%s -> %s (%s) [%s]", fuzzy_tab$genus, fuzzy_tab$matched_name, fuzzy_tab$family,
                                             fuzzy_tab$pool_family_status), collapse = ", "),
                    if (accept_fuzzy) "accept_fuzzy = TRUE: those left on the fuzzy answer are placed by it (ok_fuzzy); check the spelling." else
                      "They are NOT placed (fuzzy_match) unless a binomial placed them; fix the spelling, or set accept_fuzzy = TRUE to accept the fuzzy answers."))
  }
  bad <- !df$pool_family_status %in% .POOL_PLACED
  attr(df, "pool_family_unresolved") <- data.frame(genus = as.character(df$genus[bad]), pool_family_status = df$pool_family_status[bad], stringsAsFactors = FALSE)
  if (any(bad)) {
    shown <- utils::head(which(bad), 10L)
    warning(structure(class = c("taxaid_pool_family_unresolved", "warning", "condition"), list(
      message = sprintf(paste0("pool_family_keys: %d genus/genera have no family key in GBIF's classification (%s) and are not ",
                               "covered by any family request: %s%s. Resolve them (context columns, spelling) or request them another way; ",
                               "the full list is attr(<result>, \"pool_family_unresolved\")."),
                        sum(bad), taxonomy, paste(sprintf("%s (%s)", df$genus[shown], df$pool_family_status[shown]), collapse = ", "),
                        if (sum(bad) > length(shown)) sprintf(" and %d more", sum(bad) - length(shown)) else ""),
      call = NULL)))
  }
  df
}

# v3 (12-17): one match of a matched binomial in the session taxonomy, same context, no rank. Accepted only when the match is EXACT
# and the usage it resolves to (the accepted one, for a synonym) is a SPECIES; then the GENUS and FAMILY entries of its
# classification. Same genus -> ok_via_species; another genus (a rename) -> ok_via_species_genus_changed with the NEW genus's key.
# Anything else -> species_unresolved. Cached (only accepted answers) under its own key.
.pool_family_via_species <- function(genus, species, ctx, taxonomy, cache_dir) {
  cpath <- NULL
  if (!is.null(cache_dir)) {
    cpath <- file.path(cache_dir, paste0(rlang::hash(list("pool_family_species_v1", taxonomy, genus, species, ctx)), "_pool_family.rds"))
    if (file.exists(cpath)) { hit <- tryCatch(readRDS(cpath), error = function(e) NULL)
      if (is.list(hit) && hit$status %in% c("ok_via_species", "ok_via_species_genus_changed")) return(hit) }
  }
  out <- if (identical(taxonomy, .gbif_backbone_checklist())) .pool_species_backbone(genus, species, ctx, taxonomy) else .pool_species_v2(genus, species, ctx, taxonomy)
  if (!is.null(cpath) && out$status %in% c("ok_via_species", "ok_via_species_genus_changed")) saveRDS(out, cpath)
  out
}

.pool_via_result <- function(genus, gname, gkey, fname, fkey) {
  if (any(is.na(c(gname, gkey, fname, fkey))) || !nzchar(gkey) || !nzchar(fkey)) return(.pool_family_na("species_unresolved"))
  changed <- !identical(gname, genus)
  list(genus_key = gkey, family = fname, family_key = fkey, status = if (changed) "ok_via_species_genus_changed" else "ok_via_species",
       new_genus = if (changed) gname else NA_character_)
}

.pool_species_v2 <- function(genus, species, ctx, taxonomy) {
  m <- .gbif_match_get(.gbif_query_url("https://api.gbif.org/v2/species/match", c(list(scientificName = species, checklistKey = taxonomy), ctx)))
  mt <- toupper(as.character((m$diagnostics %||% list())$matchType %||% NA_character_))
  u <- m$acceptedUsage %||% m$usage
  if (!identical(mt, "EXACT") || is.null(u) || !identical(toupper(as.character(u$rank %||% "")), "SPECIES")) return(.pool_family_na("species_unresolved"))
  ent <- function(r) { e <- Filter(function(x) identical(toupper(as.character(x$rank %||% "")), r), m$classification %||% list()); if (length(e)) e[[1]] else NULL }
  g <- ent("GENUS"); f <- ent("FAMILY")
  if (is.null(g) || is.null(f)) return(.pool_family_na("species_unresolved"))
  .pool_via_result(genus, as.character(g$name), as.character(g$key), as.character(f$name), as.character(f$key))
}

.pool_species_backbone <- function(genus, species, ctx, taxonomy) {
  rec <- do.call(rgbif::name_backbone, c(list(name = species, rank = "species"), ctx, list(checklistKey = taxonomy)))
  f <- function(x) { v <- rec[[x]]; if (is.null(v) || !length(v)) NA else v[[1L]] }
  if (!identical(toupper(as.character(f("matchType"))), "EXACT") || !identical(toupper(as.character(f("rank"))), "SPECIES")) return(.pool_family_na("species_unresolved"))
  gk <- .gbif_taxon_key(f("genusKey"), "pool_family_keys", taxonomy); fk <- .gbif_taxon_key(f("familyKey"), "pool_family_keys", taxonomy)
  .pool_via_result(genus, as.character(f("genus")), if (length(gk)) gk else NA_character_, as.character(f("family")), if (length(fk)) fk else NA_character_)
}

.pool_family_na <- function(status, genus_key = NA_character_)
  list(genus_key = genus_key, family = NA_character_, family_key = NA_character_, status = status)

.pool_family_one <- function(genus, ctx, taxonomy, cache_dir) {
  if (is.na(genus) || !nzchar(genus)) return(.pool_family_na("no_match"))
  cpath <- NULL
  if (!is.null(cache_dir)) {
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    cpath <- .pool_family_cache_path(cache_dir, taxonomy, genus, ctx)
    if (file.exists(cpath)) { hit <- tryCatch(readRDS(cpath), error = function(e) NULL); if (.pool_family_cache_ok(hit)) return(hit) }
  }
  out <- if (identical(taxonomy, .gbif_backbone_checklist())) .pool_family_backbone(genus, ctx, taxonomy) else .pool_family_v2(genus, ctx, taxonomy)
  if (!is.null(cpath) && .pool_family_cache_ok(out)) saveRDS(out, cpath)
  out
}

# col-pool-context (12-30): the cache key names the corrected request (v2: taxonRank=GENUS; v1 entries were asked with rank=GENUS,
# which v2 match does not read, and are never read again). A cached answer is reused only when it is a placed genus answer
# that was an EXACT or FUZZY match at GENUS rank (fields match_type and usage_rank, written since v2); anything else is re-asked.
.pool_family_cache_path <- function(cache_dir, taxonomy, genus, ctx)
  file.path(cache_dir, paste0(rlang::hash(list("pool_family_keys_v3", taxonomy, genus, ctx)), "_pool_family.rds"))   # v3 (12-30): accepted-rank fix
.pool_family_cache_ok <- function(hit) is.list(hit) && isTRUE(hit$status %in% c("ok", "ok_genus_key")) &&
  isTRUE(toupper(as.character(hit$match_type %||% "")) %in% c("EXACT", "FUZZY")) && identical(toupper(as.character(hit$usage_rank %||% "")), "GENUS")

.pool_family_v2 <- function(genus, ctx, taxonomy) {
  url <- .gbif_query_url("https://api.gbif.org/v2/species/match",
                         c(list(scientificName = genus, checklistKey = taxonomy, taxonRank = "GENUS"), ctx))
  m <- .gbif_match_get(url)
  mt <- toupper(as.character((m$diagnostics %||% list())$matchType %||% NA_character_))
  u <- m$usage
  if (is.null(u) || is.null(u$key) || identical(mt, "NONE")) return(.pool_family_na("no_match"))
  if (identical(mt, "HIGHERRANK") || !identical(toupper(as.character(u$rank %||% "")), "GENUS")) return(.pool_family_na("higher_rank"))
  acc <- m$acceptedUsage
  gkey <- as.character(if (!is.null(acc) && !is.null(acc$key)) acc$key else u$key)
  # 12-30: a genus synonym can be accepted as another rank (COL XR: Tedania BDYF9 -> SUBGENUS Tedania (Tedania) 85KWW).
  # The genus key is then the classification's GENUS entry (BDYF8), the key occurrences carry as genusKey; with no GENUS
  # entry the genus is not placed, never keyed by the subgenus.
  if (!is.null(acc) && !is.null(acc$key) && !identical(toupper(as.character(acc$rank %||% "GENUS")), "GENUS")) {
    ge <- Filter(function(e) identical(toupper(as.character(e$rank %||% "")), "GENUS"), m$classification %||% list())
    if (!length(ge)) return(.pool_family_na("higher_rank"))
    gkey <- as.character(ge[[1]]$key)
  }
  fam <- Filter(function(e) identical(toupper(as.character(e$rank %||% "")), "FAMILY"), m$classification %||% list())
  nm <- as.character(u$name %||% NA_character_)
  if (!length(fam)) return(list(genus_key = gkey, family = NA_character_, family_key = gkey, status = "ok_genus_key", match_type = mt, usage_rank = "GENUS",
                                matched_name = nm))   # no FAMILY entry: the genus's own key
  list(genus_key = gkey, family = as.character(fam[[1]]$name), family_key = as.character(fam[[1]]$key), status = "ok", match_type = mt, usage_rank = "GENUS",
       matched_name = nm)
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
  list(genus_key = gkey, family = as.character(f("family")), family_key = fkey, status = "ok", match_type = mt, usage_rank = "GENUS",
       matched_name = as.character(f("canonicalName")))
}

# review rc1 F7: a genus matched only FUZZY (a different spelling: a typo, or a genus the taxonomy does not hold matched to a
# near-homonym that may sit in another family) is never placed silently. Applied to every genus answer, fresh or cached (an
# rc1 cache entry holds a FUZZY answer under status "ok"). Default: not placed ("fuzzy_match", no keys); accept_fuzzy = TRUE:
# placed ("ok_fuzzy"). The answer itself is kept in `fuzzy` for the pool_family_fuzzy attribute.
.pool_family_fuzzy <- function(out, accept_fuzzy) {
  if (!isTRUE(out$status %in% c("ok", "ok_genus_key")) || !identical(toupper(as.character(out$match_type %||% "")), "FUZZY")) return(out)
  fz <- list(matched_name = as.character(out$matched_name %||% NA_character_), family = as.character(out$family),
             family_key = as.character(out$family_key))
  if (accept_fuzzy) { out$status <- "ok_fuzzy"; out$fuzzy <- fz; return(out) }
  c(.pool_family_na("fuzzy_match"), list(match_type = "FUZZY", fuzzy = fz))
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
  todo <- which(is.na(cov))   # fixed once: cov is filled inside the loop
  for (j in seq_along(todo)) { i <- todo[j]
    if (j > 1L) .pool_sleep(1)   # v4 pacing: >= 1 s between successive counts
    n[i] <- .pool_count(gk[i], pk$genus[i], taxonomy, geometry, NULL, "check_pool_family_coverage")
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

# All guard waits go through here (mockable: tests make no real waits).
.pool_sleep <- function(s) Sys.sleep(s)

# GBIF's count of present, georeferenced records of one taxon key in the session taxonomy, the geometry and the year range (the
# download's own filters); limit 0. A missing or non-integer count stops: a guard never passes on a failed request.
.pool_count <- function(key, genus, taxonomy, geometry, year_range, what) {
  url <- .gbif_query_url("https://api.gbif.org/v1/occurrence/search",
                         list(taxonKey = key, checklistKey = taxonomy, occurrenceStatus = "PRESENT", hasCoordinate = "true",
                              geometry = geometry, year = year_range, limit = "0"))
  waits <- c(5, 15, 45)
  for (attempt in 1:4) {   # v4: an HTTP 429 is retried (Retry-After, else 5/15/45 s); a 4th failure stops; any other error is not retried
    res <- tryCatch(.gbif_search_get(url), taxaid_gbif_http_429 = function(e) e)
    if (!inherits(res, "taxaid_gbif_http_429")) break
    if (attempt == 4L) stop(sprintf("%s: GBIF kept rate-limiting the count for genus %s (key %s) after 4 attempts: %s", what, genus, key, .redact_gbif_secrets(conditionMessage(res))), call. = FALSE)
    w <- if (is.finite(res$retry_after %||% NA_real_)) res$retry_after else waits[attempt]
    if (w > 120) { message(sprintf("%s: GBIF asked to wait %g s (Retry-After); capped at 120 s.", what, w)); w <- 120 }
    .pool_sleep(w)
  }
  cnt <- res$count
  if (is.null(cnt) || length(cnt) != 1L || is.na(suppressWarnings(as.integer(cnt)))) {
    stop(sprintf("%s: GBIF returned no record count for genus %s (key %s).", what, genus, key), call. = FALSE)
  }
  as.integer(cnt)
}

#' Check that the downloaded occurrence pool holds every genus GBIF has records for
#'
#' The end-to-end pool guard, run on the pool AS DOWNLOADED (before any record
#' filter). \code{\link{check_pool_family_coverage}} checks the request; this checks
#' the result, so it catches a lost genus whatever the cause (a family the index
#' files elsewhere, a key that indexes no records, a predicate). Every placed genus
#' of \code{pool_keys} with no row in \code{raw_occurrences} -- matched on the raw
#' table's genus key column, \code{genusKey} in a DWCA download, whose keys are the
#' session taxonomy's -- is asked for its record count in \code{geometry} and
#' \code{year_range} (GBIF occurrence search, \code{limit = 0}, present records with
#' coordinates, i.e. the download's own filters). A count of 0 passes; any genus
#' with records stops the run with a condition of class
#' \code{taxaid_pool_genus_missing}, which lists every such genus (key, count) and
#' carries them as \code{$missing}. A genus with no key is reported as
#' \code{"unresolved"} with a warning of class \code{taxaid_pool_family_unresolved};
#' a failed count request stops.
#'
#' Known limit: only TOTAL loss is caught. A genus present in the pool with far
#' fewer rows than GBIF's count (partial loss) passes.
#'
#' @param pool_keys The output of \code{\link{pool_family_keys}} (columns
#'   \code{genus}, \code{genus_key}).
#' @param raw_occurrences The downloaded occurrence table, unfiltered.
#' @param geometry Optional WKT polygon the pool was downloaded for (NULL: global).
#' @param year_range Optional \code{"YYYY,YYYY"} the pool was downloaded for.
#' @param genus_key_col Name of the raw table's genus-key column (default \code{"genusKey"}).
#' @return Invisibly, \code{pool_keys} with \code{presence} (\code{"in_raw"},
#'   \code{"none_in_geometry"} or \code{"unresolved"}), \code{n_raw} (integer) and
#'   \code{n_in_geometry} (integer; NA where no count was needed).
#' @seealso \code{\link{pool_family_keys}}, \code{\link{check_pool_family_coverage}}
#' @export
check_pool_genus_presence <- function(pool_keys, raw_occurrences, geometry = NULL, year_range = NULL, genus_key_col = "genusKey") {
  if (!is.data.frame(pool_keys) || !all(c("genus", "genus_key") %in% names(pool_keys))) {
    stop("check_pool_genus_presence: 'pool_keys' must be pool_family_keys() output with columns genus, genus_key.", call. = FALSE)
  }
  if (!is.character(genus_key_col) || length(genus_key_col) != 1L) stop("check_pool_genus_presence: 'genus_key_col' must be one column name.", call. = FALSE)
  if (!is.data.frame(raw_occurrences) || !genus_key_col %in% names(raw_occurrences)) {
    stop(sprintf("check_pool_genus_presence: 'raw_occurrences' has no genus-key column '%s' (a DWCA download carries genusKey).", genus_key_col), call. = FALSE)
  }
  for (a in list(list(geometry, "geometry"), list(year_range, "year_range"))) {
    if (!is.null(a[[1]]) && (!is.character(a[[1]]) || length(a[[1]]) != 1L || is.na(a[[1]]))) stop(sprintf("check_pool_genus_presence: '%s' must be NULL or one string.", a[[2]]), call. = FALSE)
  }
  taxonomy <- TaxaTools::taxaid_gbif_taxonomy()
  pk <- as.data.frame(pool_keys, stringsAsFactors = FALSE)
  gk <- as.character(pk$genus_key)
  rk <- raw_occurrences[[genus_key_col]]
  rk <- if (is.numeric(rk)) format(rk[!is.na(rk)], scientific = FALSE, trim = TRUE) else trimws(as.character(rk[!is.na(rk)]))
  tab <- table(rk)
  n_raw <- ifelse(is.na(gk), NA_integer_, as.integer(tab[gk])); n_raw[!is.na(gk) & is.na(n_raw)] <- 0L
  pres <- ifelse(is.na(gk), "unresolved", ifelse(n_raw > 0L, "in_raw", NA_character_))
  n <- rep(NA_integer_, nrow(pk))
  todo <- which(is.na(pres))   # fixed once: pres is filled inside the loop
  for (j in seq_along(todo)) { i <- todo[j]
    if (j > 1L) .pool_sleep(1)   # v4 pacing: >= 1 s between successive counts
    n[i] <- .pool_count(gk[i], pk$genus[i], taxonomy, geometry, year_range, "check_pool_genus_presence")
    pres[i] <- if (n[i] > 0L) "missing" else "none_in_geometry"
  }
  pk$presence <- pres; pk$n_raw <- n_raw; pk$n_in_geometry <- n
  if (any(pres == "unresolved")) {
    warning(structure(class = c("taxaid_pool_family_unresolved", "warning", "condition"), list(
      message = sprintf("check_pool_genus_presence: %d genus/genera have no GBIF key and could not be checked: %s.",
                        sum(pres == "unresolved"), paste(pk$genus[pres == "unresolved"], collapse = ", ")),
      call = NULL)))
  }
  if (any(pres == "missing")) {
    g <- pk[pres == "missing", , drop = FALSE]; rownames(g) <- NULL
    stop(structure(class = c("taxaid_pool_genus_missing", "error", "condition"), list(
      message = sprintf(paste0("check_pool_genus_presence: %d genus/genera have NO record in the downloaded pool although GBIF holds records ",
                               "for them in its geometry and years (%s): %s. The request or the download lost them; fix it before any prior is built."),
                        nrow(g), taxonomy, paste(sprintf("%s (key %s: %s record(s))", g$genus, g$genus_key,
                                                         format(g$n_in_geometry, big.mark = ",", trim = TRUE)), collapse = "; ")),
      call = NULL, missing = g)))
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

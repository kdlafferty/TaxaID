# ==============================================================================
# name_links.R -- one taxon name across the references, the occurrence pool and
# surveys (SPEC name_links r1, 29 Dec 2026; Kevin "1y" 12-29; Fable review 12-29
# adopted).
#
# A taxon can reach the priors under different names from different inputs: the
# references carry their own taxonomy (NCBI for sequences, iNaturalist for
# images, eBird/Clements for birdsong), and the GBIF pool and surveys carry
# Catalogue of Life (COL) names. Where COL does not list two names as synonyms,
# one taxon becomes two candidates: one with references and no prior, one with a
# prior and no references.
#
# RULE. Within one run, two names are one taxon when any configured link source
# lists them as the same taxon. The groups are the connected components of a name
# graph whose edges come from (1) COL, the release GBIF serves; (2) the
# reference library's own taxonomy, the "reference authority", chosen by the
# workflow; (3) specialist checklists, asked per name when COL's answer is weak;
# (4) a decisions table. No authority is privileged and no taxon group is named
# in the code.
#
# GUARDS (each can fail; tests plant a failing and an empty case for each):
# a cross-family edge is NOT followed (names kept separate, classed warning,
# conflicts row; coordinator 12-30; families read from ONE classification per
# edge, review rc1 F2); a cross-phylum or cross-kingdom edge is NOT followed (kind cross_phylum); a
# placeholder name never makes an edge or a label (12-30); a group larger than max_group STOPS; an edge
# joining two names the reference authority holds as distinct taxa is NOT
# followed and is reported as a conflict; a chain joining two such taxa through other names
# STOPS; a "separate" decision whose names stay connected STOPS; misapplied,
# pro parte (ambiguous synonym), homonym and fuzzy answers are never followed.
# Every edge is returned with its source and source version.
# ==============================================================================

.NL_FOLLOW <- c("accepted", "provisionally accepted", "synonym")
.NL_MATCH_OK <- c("exact", "variant", "canonical")
.NL_SPECIES_LEVEL <- c("species", "subspecies", "variety", "form", "forma", "subvariety", "subform",
                       "infraspecies", "infraspecific", "infraspecific name")
.NL_ANSWER_COLS <- c("query", "source", "role", "source_version", "found", "match_type", "status",
                     "usage_name", "usage_author", "rank", "taxon_id", "accepted_name", "accepted_author",
                     "accepted_rank", "family", "lineage", "sector", "n_synonyms")
.NL_MAX_ROUNDS <- 3L
.NL_SYNONYM_STATUS <- c("synonym", "ambiguous synonym", "misapplied")

#' Classed error for name links
#' @noRd
.nl_stop <- function(class, msg, data = NULL) {
  stop(structure(class = c(class, "taxaid_name_links_error", "error", "condition"),
                 list(message = msg, call = NULL, data = data)))
}

.nl_squish <- function(x) substr(gsub("\\s+", " ", x), 1L, 200L)

#' One spelling per name: blanks squeezed, a subgenus in parentheses dropped (it is not part of the binomial)
#' @noRd
.nl_norm <- function(x) {
  x <- gsub("\\s+", " ", trimws(as.character(x)))
  sub("^(\\S+) \\([A-Z][A-Za-z-]*\\) ", "\\1 ", x)
}
.nl_key <- function(x) tolower(.nl_norm(x))
.nl_unique <- function(x) {
  x <- .nl_norm(x)
  x <- x[!is.na(x) & nzchar(x)]
  x[!duplicated(tolower(x))]
}
.nl_split_pipe <- function(x) {
  if (length(x) != 1L || is.na(x) || !nzchar(x)) character(0) else strsplit(x, "|", fixed = TRUE)[[1L]]
}

#' Rank level for the rank guard: everything at or below species is one level ("species")
#' @noRd
.nl_level <- function(rank) {
  r <- tolower(trimws(as.character(rank)))
  r[!is.na(r) & !nzchar(r)] <- NA_character_
  at_or_below <- !is.na(r) & r %in% .NL_SPECIES_LEVEL
  r[at_or_below] <- "species"
  r
}
#' Where a source gives no rank: two or more words is species level, one word is "higher" (genus or above)
#' @noRd
.nl_shape <- function(name) {
  n <- .nl_norm(name)
  out <- rep(NA_character_, length(n))
  ok <- !is.na(n)
  out[ok] <- ifelse(grepl(" ", n[ok], fixed = TRUE), "species", "higher")
  out
}
.nl_level_or_shape <- function(rank, name) {
  out <- .nl_level(rank)
  sh <- .nl_shape(name)
  out[is.na(out)] <- sh[is.na(out)]
  as.character(out)
}
#' Why a name is a placeholder, not a real Latin name (NA: it is not one). A name of two or more words must be a Latin
#' genus word followed by lowercase Latin epithets (hyphens allowed) or rank / hybrid tokens, and pass
#' is_plausible_binomial() (no sp., cf., aff., uncultured, environmental, metagenome). So "Actiniidae gen. n. sp. c
#' EB-2024", "Aus sp. 2", "Aus nr. bus", "Aus bus BOLD:AAA1234" are placeholders; a one-word name is never one.
#' @noRd
.NL_EPITHET_TOKENS <- c("subsp.", "ssp.", "var.", "subvar.", "f.", "forma", "subf.", "x", "\u00d7")
.nl_placeholder_reason <- function(x) {
  n <- .nl_norm(x)
  out <- rep(NA_character_, length(n))
  multi <- !is.na(n) & grepl(" ", n, fixed = TRUE)
  if (!any(multi)) return(out)
  tok <- vapply(strsplit(n[multi], " ", fixed = TRUE), function(w) {
    if (!grepl("^[A-Z][a-z-]+$", w[1L])) return(w[1L])
    rest <- w[-1L]
    ok <- grepl("^[a-z][a-z-]*$", rest) | tolower(rest) %in% .NL_EPITHET_TOKENS
    if (all(ok)) NA_character_ else rest[!ok][1L]
  }, character(1))
  implaus <- !is_plausible_binomial(n[multi])
  out[multi] <- ifelse(!is.na(tok), sprintf("placeholder name: \"%s\" (\"%s\" is not part of a Latin name)", n[multi], tok),
                       ifelse(implaus, sprintf("placeholder name: \"%s\" (not a plausible binomial)", n[multi]), NA_character_))
  out
}

#' The value of one rank in an answer's lineage string ("kingdom:Plantae|phylum:Rhodophyta|...")
#' @noRd
.nl_lineage_value <- function(lineage, rank) {
  out <- rep(NA_character_, length(lineage))
  pat <- paste0("(^|\\|)", rank, ":")
  h <- !is.na(lineage) & grepl(pat, lineage)
  out[h] <- trimws(sub(paste0("^(.*\\|)?", rank, ":([^|]*).*$"), "\\2", lineage[h]))
  out[!is.na(out) & !nzchar(out)] <- NA_character_
  out
}

#' Every source's placement of each asked name at one rank (followable answers only): source, key, value
#' @noRd
.nl_placements <- function(a, rank) {
  ok <- a$found & a$status %in% .NL_FOLLOW & a$match_type %in% .NL_MATCH_OK & !is.na(a$lineage) & !is.na(a$query)
  r <- a[ok, , drop = FALSE]
  v <- .nl_lineage_value(r$lineage, rank)
  keep <- !is.na(v)
  data.frame(source = r$source[keep], key = .nl_key(r$query[keep]), value = v[keep], stringsAsFactors = FALSE)
}

#' Edges whose two names sit in different phyla or kingdoms: for each edge, the first pair of placements (one of each
#' name, by any two sources) whose values differ, where EACH value is a name the other placement's source itself uses
#' somewhere in the answers -- so names one classification never uses (NCBI Bacillariophyta vs COL Ochrophyta,
#' Metazoa vs Animalia) are never compared. Phylum first, then kingdom. Returns the detail per edge (NA: none).
#' @noRd
.nl_cross_phylum <- function(from, to, answers) {
  out <- rep(NA_character_, length(from))
  for (rk in c("phylum", "kingdom")) {
    P <- .nl_placements(answers, rk)
    if (!nrow(P)) next
    voc <- lapply(split(tolower(P$value), P$source), unique)
    byk <- split(seq_len(nrow(P)), P$key)
    for (j in which(is.na(out))) {
      ia <- byk[[.nl_key(from[j])]]
      ib <- byk[[.nl_key(to[j])]]
      if (!length(ia) || !length(ib)) next
      for (x in ia) {
        for (y in ib) {
          va <- tolower(P$value[x])
          vb <- tolower(P$value[y])
          if (va != vb && va %in% voc[[P$source[y]]] && vb %in% voc[[P$source[x]]]) {
            out[j] <- sprintf("%s %s (%s) vs %s (%s)", rk, P$value[x], P$source[x], P$value[y], P$source[y])
            break
          }
        }
        if (!is.na(out[j])) break
      }
    }
  }
  out
}

.nl_level_differs <- function(a, b) {
  !is.na(a) & !is.na(b) & ((a == "species") != (b == "species") | (a != "higher" & b != "higher" & a != b))
}

# ---- answers: the one schema every source returns -------------------------------------------------------------

#' One or more answer rows (one per name per usage the source returned)
#' @noRd
.nl_answer <- function(query, source, role, version, found = FALSE, match_type = "none", status = "none",
                       usage_name = NA_character_, usage_author = NA_character_, rank = NA_character_,
                       taxon_id = NA_character_, accepted_name = NA_character_, accepted_author = NA_character_,
                       accepted_rank = NA_character_, family = NA_character_, lineage = NA_character_,
                       sector = NA_character_, n_synonyms = NA_integer_) {
  chr <- function(v) {
    v <- as.character(v)
    v[!is.na(v) & !nzchar(trimws(v))] <- NA_character_
    v
  }
  data.frame(
    query = .nl_norm(query), source = as.character(source), role = as.character(role),
    source_version = as.character(version), found = as.logical(found), match_type = tolower(chr(match_type)),
    status = tolower(chr(status)), usage_name = .nl_norm(chr(usage_name)), usage_author = chr(usage_author),
    rank = tolower(chr(rank)), taxon_id = chr(taxon_id), accepted_name = .nl_norm(chr(accepted_name)),
    accepted_author = chr(accepted_author), accepted_rank = tolower(chr(accepted_rank)), family = chr(family),
    lineage = chr(lineage), sector = chr(sector), n_synonyms = as.integer(n_synonyms),
    stringsAsFactors = FALSE
  )
}
.nl_empty_answers <- function() {
  out <- .nl_answer("x", "x", "x", "x")[0L, , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' A supplied or live lookup's answer table, checked column by column (class taxaid_name_links_bad_lookup)
#' @noRd
.nl_check_answers <- function(a, source) {
  if (is.null(a)) return(.nl_empty_answers())
  if (!is.data.frame(a)) {
    .nl_stop("taxaid_name_links_bad_lookup", sprintf("taxaid_name_links: the lookup for source \"%s\" must return a data frame.", source))
  }
  miss <- setdiff(.NL_ANSWER_COLS, names(a))
  if (length(miss)) {
    .nl_stop("taxaid_name_links_bad_lookup", sprintf(
      "taxaid_name_links: the lookup for source \"%s\" returned no column(s) %s. A lookup returns one row per name per usage with: %s.",
      source, paste(miss, collapse = ", "), paste(.NL_ANSWER_COLS, collapse = ", ")))
  }
  if (!nrow(a)) return(.nl_empty_answers())
  .nl_answer(a$query, a$source, a$role, a$source_version, a$found, a$match_type, a$status, a$usage_name,
             a$usage_author, a$rank, a$taxon_id, a$accepted_name, a$accepted_author, a$accepted_rank,
             a$family, a$lineage, a$sector, a$n_synonyms)
}

# ---- parsers (ChecklistBank, NCBI through verify_taxon_names, WoRMS through fetch_worms_attributes) ------------

.nl_sname <- function(n) {
  if (is.list(n)) n <- n$scientificName
  as.character(n %||% NA_character_)[1L]
}
.nl_sauth <- function(u) {
  a <- u$authorship
  if (is.null(a) && is.list(u$name)) a <- u$name$authorship
  as.character(a %||% NA_character_)[1L]
}
.nl_srank <- function(u) {
  r <- u$rank
  if (is.null(r) && is.list(u$name)) r <- u$name$rank
  as.character(r %||% NA_character_)[1L]
}
.nl_family_of <- function(cl) {
  z <- Filter(function(e) identical(tolower(e$rank %||% ""), "family"), cl %||% list())
  if (length(z)) as.character(z[[1L]]$name %||% NA_character_) else NA_character_
}
.nl_lineage_of <- function(cl) {
  keep <- c("kingdom", "phylum", "class", "order", "family")
  z <- Filter(function(e) tolower(e$rank %||% "") %in% keep, cl %||% list())
  if (!length(z)) return(NA_character_)
  paste(vapply(z, function(e) paste0(tolower(e$rank), ":", as.character(e$name %||% "")), character(1)), collapse = "|")
}

#' ChecklistBank /dataset/{key}/match/nameusage answer -> one answer row. For a synonym the accepted taxon is
#' usage$accepted or, as ChecklistBank returns it (verified 30 Dec on Clements), the classification entry whose id is
#' the usage's parentId. Match type "ambiguous" is a homonym hit and is never followed.
#' @noRd
.nl_parse_clb_match <- function(js, query, source, role, version) {
  type <- tolower(as.character(js$type %||% "none"))[1L]
  u <- js$usage
  if (is.null(u) || identical(type, "none")) return(.nl_answer(query, source, role, version))
  status <- tolower(as.character(u$status %||% NA_character_))[1L]
  if (identical(type, "ambiguous")) status <- "homonym"
  cl <- u$classification %||% list()
  acc <- u
  if (status %in% .NL_SYNONYM_STATUS) {
    acc <- u$accepted
    if (is.null(acc)) {
      p <- Filter(function(z) identical(as.character(z$id %||% ""), as.character(u$parentId %||% "")), cl)
      acc <- if (length(p)) p[[1L]] else list()
    }
  }
  .nl_answer(query, source, role, version, found = TRUE, match_type = type, status = status,
             usage_name = .nl_sname(u$name), usage_author = .nl_sauth(u), rank = .nl_srank(u),
             taxon_id = acc$id %||% NA_character_, accepted_name = .nl_sname(acc$name),
             accepted_author = .nl_sauth(acc), accepted_rank = .nl_srank(acc),
             family = .nl_family_of(cl), lineage = .nl_lineage_of(cl))
}

#' COL XR /nameusage/search (type EXACT) answer -> one row per usage of exactly this name. Two or more usages of
#' the name that point at different taxa outside one family are a homonym: none of them is followed.
#' @noRd
.nl_parse_col_search <- function(js, query, version) {
  q <- .nl_key(query)
  res <- Filter(function(x) identical(.nl_key(.nl_sname(x$usage$name)), q), js$result %||% list())
  if (!length(res)) return(.nl_answer(query, "col", "col", version))
  rows <- lapply(res, function(x) {
    u <- x$usage
    st <- tolower(as.character(u$status %||% NA_character_))[1L]
    acc <- if (st %in% .NL_SYNONYM_STATUS) (u$accepted %||% list()) else u
    .nl_answer(query, "col", "col", version, found = TRUE, match_type = "exact", status = st,
               usage_name = .nl_sname(u$name), usage_author = .nl_sauth(u), rank = .nl_srank(u),
               taxon_id = acc$id %||% NA_character_, accepted_name = .nl_sname(acc$name),
               accepted_author = .nl_sauth(acc), accepted_rank = .nl_srank(acc),
               family = .nl_family_of(x$classification), lineage = .nl_lineage_of(x$classification),
               sector = as.character(x$sectorDatasetKey %||% NA_character_)[1L])
  })
  out <- do.call(rbind, rows)
  n_taxa <- length(unique(stats::na.omit(out$taxon_id)))
  fams <- unique(stats::na.omit(tolower(out$family)))
  if (n_taxa > 1L && length(fams) != 1L) out$status <- rep("homonym", nrow(out))
  out
}

.nl_count_synonyms <- function(js) length(js$homotypic %||% list()) + length(js$heterotypic %||% list())

#' verify_taxon_names(backbone_id = 4, return_ids = TRUE) rows -> answer rows. NCBI files a synonym under the
#' taxid of the accepted taxon, so an asked name answered under another scientific name is a synonym of it. A fuzzy
#' correction is a different string, never a synonymy. A row the service did not answer is a failure.
#' @noRd
.nl_ncbi_rows <- function(v, version) {
  out <- .nl_empty_answers()
  failed <- character(0)
  if (is.null(v) || !nrow(v)) {
    attr(out, "failed") <- failed
    return(out)
  }
  rows <- vector("list", nrow(v))
  for (i in seq_len(nrow(v))) {
    q <- as.character(v$user_supplied_name[i])
    if (!isTRUE(v$verified[i])) {
      failed <- c(failed, q)
      next
    }
    if (!isTRUE(v$matched[i])) {
      rows[[i]] <- .nl_answer(q, "ncbi", "reference", version)
      next
    }
    fuzzy <- !is.null(v[["fuzzy_corrected"]]) && isTRUE(v[["fuzzy_corrected"]][i])
    pth <- .nl_split_pipe(as.character(v$classification_path[i]))
    rks <- tolower(.nl_split_pipe(as.character(v$classification_ranks[i])))
    fam <- NA_character_
    lin <- NA_character_
    if (length(pth) && length(pth) == length(rks)) {
      if (any(rks == "family")) fam <- pth[rks == "family"][1L]
      lin_ranks <- c("kingdom", "phylum", "class", "order", "family")
      k <- rks %in% lin_ranks
      if (any(k)) lin <- paste0(rks[k], ":", pth[k], collapse = "|")
    }
    mn <- as.character(v$matched_name[i])
    st <- if (fuzzy) "fuzzy" else if (identical(.nl_key(mn), .nl_key(q))) "accepted" else "synonym"
    rows[[i]] <- .nl_answer(q, "ncbi", "reference", version, found = TRUE, match_type = if (fuzzy) "fuzzy" else "exact",
                            status = st, usage_name = q, taxon_id = v$current_record_id[i], accepted_name = mn,
                            accepted_rank = v$matched_rank[i], family = fam, lineage = lin)
  }
  out <- do.call(rbind, c(list(out), rows))
  attr(out, "failed") <- failed
  out
}

#' fetch_worms_attributes() rows -> answer rows. worms_ambiguous (homonym records) is a homonym and is not
#' followed; "unaccepted" and "alternative representation" point at the accepted name; other statuses (nomen dubium,
#' taxon inquirendum, ...) are reported, not followed. A request that failed is a failure, not an absence.
#' @noRd
.nl_worms_rows <- function(w, version) {
  out <- .nl_empty_answers()
  failed <- as.character(attr(w, "request_failed_taxa") %||% character(0))
  if (is.null(w) || !nrow(w)) {
    attr(out, "failed") <- failed
    return(out)
  }
  lin_cols <- intersect(c("kingdom", "phylum", "class", "order", "family"), names(w))
  rows <- lapply(seq_len(nrow(w)), function(i) {
    q <- as.character(w$taxon_name[i])
    if (q %in% failed) return(NULL)
    if (isTRUE(w$fuzzy_rejected[i])) {
      return(.nl_answer(q, "worms", "specialist", version, found = TRUE, match_type = "fuzzy", status = "fuzzy"))
    }
    if (!isTRUE(w$in_worms[i])) return(.nl_answer(q, "worms", "specialist", version))
    st <- tolower(as.character(w$taxonomic_status[i]))
    st <- if (isTRUE(w$worms_ambiguous[i])) "homonym" else if (identical(st, "accepted")) "accepted" else
      if (!is.na(st) && st %in% c("unaccepted", "alternative representation", "alternate representation")) "synonym" else st
    vals <- vapply(lin_cols, function(cc) as.character(w[[cc]][i]), character(1))
    lin <- if (any(!is.na(vals))) paste0(lin_cols[!is.na(vals)], ":", vals[!is.na(vals)], collapse = "|") else NA_character_
    fam_col <- w[["family"]]
    .nl_answer(q, "worms", "specialist", version, found = TRUE, match_type = "exact", status = st, usage_name = q,
               rank = (w[["worms_rank"]] %||% NA_character_)[i], taxon_id = w$accepted_aphia_id[i],
               accepted_name = w$accepted_name[i],
               family = if (is.null(fam_col)) NA_character_ else fam_col[i], lineage = lin)
  })
  out <- do.call(rbind, c(list(out), rows))
  attr(out, "failed") <- failed
  out
}

# ---- live lookups -------------------------------------------------------------------------------------------------

.nl_col_version <- function() {
  r <- .col_release()
  sprintf("%s (ChecklistBank %s)", r$alias, r$key)
}

#' COL: one EXACT search per name in the release GBIF serves; for an accepted name with an author whose source is not
#' a general catalogue, one more request counts its synonyms (the "accepted with no synonyms" trigger)
#' @noRd
.nl_col_live <- function(names, version, general_sources) {
  key <- .col_release()$key
  failed <- character(0)
  rows <- lapply(names, function(n) tryCatch({
    js <- .col_get_json(sprintf("%s/dataset/%s/nameusage/search", .CLB_BASE, key), list(q = n, type = "EXACT", limit = 20L))
    a <- .nl_parse_col_search(js, n, version)
    need <- which(a$found & a$status %in% c("accepted", "provisionally accepted") & !is.na(a$usage_author) &
                    !(a$sector %in% general_sources) & !is.na(a$taxon_id))
    for (i in need) {
      s <- .col_get_json(sprintf("%s/dataset/%s/taxon/%s/synonyms", .CLB_BASE, key, utils::URLencode(a$taxon_id[i], reserved = TRUE)))
      a$n_synonyms[i] <- .nl_count_synonyms(s)
    }
    a
  }, taxaid_col_api_error = function(e) {
    failed <<- c(failed, n)
    NULL
  }))
  out <- do.call(rbind, c(list(.nl_empty_answers()), rows))
  attr(out, "failed") <- failed
  out
}

.nl_clb_version <- function(key) {
  d <- .col_get_json(sprintf("%s/dataset/%s", .CLB_BASE, key))
  sprintf("%s %s (ChecklistBank %s)", as.character(d$alias %||% d$title %||% key)[1L],
          as.character(d$version %||% d$issued %||% "")[1L], key)
}

#' A ChecklistBank checklist (specialist list, iNaturalist, eBird/Clements): one name match per name
#' @noRd
.nl_clb_live <- function(names, version, key, id, role) {
  failed <- character(0)
  url <- sprintf("%s/dataset/%s/match/nameusage", .CLB_BASE, key)
  rows <- lapply(names, function(n) tryCatch(
    .nl_parse_clb_match(.col_get_json(url, list(
      scientificName = n)), n, id, role, version),
    taxaid_col_api_error = function(e) {
      failed <<- c(failed, n)
      NULL
    }))
  out <- do.call(rbind, c(list(.nl_empty_answers()), rows))
  attr(out, "failed") <- failed
  out
}

#' NCBI Taxonomy's last update (einfo), the version NCBI answers are cached under
#' @noRd
.nl_ncbi_version <- function() {
  js <- .col_get_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi", list(db = "taxonomy", retmode = "json"))
  d <- js$einforesult$dbinfo
  if (!is.null(d) && is.null(d$lastupdate) && length(d)) d <- d[[1L]]
  lu <- as.character(d$lastupdate %||% NA_character_)[1L]
  if (is.na(lu)) stop("NCBI einfo returned no lastupdate", call. = FALSE)
  paste("NCBI Taxonomy", sub(" .*$", "", lu))
}

.nl_ncbi_live <- function(names, version) {
  v <- suppressMessages(verify_taxon_names(names, backbone_id = 4, return_ids = TRUE))
  .nl_ncbi_rows(v, version)
}

.nl_worms_live <- function(names, version) {
  w <- suppressMessages(fetch_worms_attributes(names, cache_dir = NULL, extras = character(0), verbose = FALSE))
  .nl_worms_rows(w, version)
}

#' A user crosswalk (name, taxon_id[, family]): names sharing a taxon_id are one taxon, the first listed is its name
#' @noRd
.nl_check_crosswalk <- function(cw) {
  if (!is.data.frame(cw) || is.null(cw[["name"]]) || is.null(cw[["taxon_id"]])) {
    .nl_stop("taxaid_name_links_bad_crosswalk", "taxaid_name_links: `crosswalk` must be a data frame with columns `name` and `taxon_id`.")
  }
  cw <- data.frame(name = .nl_norm(cw[["name"]]), taxon_id = as.character(cw[["taxon_id"]]),
                   family = if (is.null(cw[["family"]])) NA_character_ else as.character(cw[["family"]]),
                   stringsAsFactors = FALSE)
  cw <- cw[!is.na(cw$name) & nzchar(cw$name) & !is.na(cw$taxon_id), , drop = FALSE]
  nid <- vapply(split(cw$taxon_id, tolower(cw$name)), function(z) length(unique(z)), integer(1))
  bad <- names(nid)[nid > 1L]
  if (length(bad)) {
    .nl_stop("taxaid_name_links_bad_crosswalk", sprintf(
      "taxaid_name_links: %d crosswalk name(s) carry two or more taxon_id values (e.g. %s). One name, one taxon.",
      length(bad), paste(utils::head(bad, 3L), collapse = ", ")))
  }
  cw
}
.nl_crosswalk_rows <- function(names, cw, version) {
  first <- cw$name[match(cw$taxon_id, cw$taxon_id)]
  i <- match(.nl_key(names), tolower(cw$name))
  rows <- lapply(seq_along(names), function(j) {
    if (is.na(i[j])) return(.nl_answer(names[j], "crosswalk", "reference", version))
    acc <- first[i[j]]
    .nl_answer(names[j], "crosswalk", "reference", version, found = TRUE, match_type = "exact",
               status = if (identical(tolower(acc), .nl_key(names[j]))) "accepted" else "synonym",
               usage_name = names[j], taxon_id = cw$taxon_id[i[j]], accepted_name = acc, family = cw$family[i[j]])
  })
  do.call(rbind, c(list(.nl_empty_answers()), rows))
}

# ---- sources and the cache ----------------------------------------------------------------------------------------

#' The default specialist checklists, chosen per name by its higher taxon
#'
#' A specialist list is asked for a name only when the Catalogue of Life's
#' answer for it is weak (see [taxaid_name_links()]). Each row names a higher
#' taxon (`rank`, `taxon`; `rank = "any"` with `taxon = "*"` applies to every
#' name) and the list asked for names under it: `"worms"` (the World Register
#' of Marine Species REST API, through [fetch_worms_attributes()]) or
#' `"clb:<key>"` (a ChecklistBank dataset). Edit the table to add or replace
#' lists; nothing here is tied to a dataset.
#'
#' @return A data frame with `rank`, `taxon`, `source` and `label`: Fungi ->
#'   Species Fungorum (ChecklistBank 1028); Aves -> eBird/Clements
#'   (ChecklistBank 2013); any name -> WoRMS.
#' @details WoRMS is read from its own REST API, not from ChecklistBank: the
#'   ChecklistBank copy of WoRMS (dataset 2011, version 2026-12-01) holds algal
#'   genera but not algal species (checked 30 Dec 2026: Ulva lactuca,
#'   Silvetia compressa, Pterocladiella capillacea and Codium simulans all match
#'   only at genus), so it cannot link the seaweed names this exists for.
#'   AlgaeBase is on ChecklistBank only as a 2021 copy (304756) and is not used.
#' @section Disclaimer:
#' Any use of trade, firm, or product names is for descriptive purposes only
#' and does not imply endorsement by the U.S. Government. The checklists are
#' named as data sources.
#' @seealso [taxaid_name_links()]
#' @export
taxaid_specialist_sources <- function() {
  data.frame(
    rank = c("kingdom", "class", "any"),
    taxon = c("Fungi", "Aves", "*"),
    source = c("clb:1028", "clb:2013", "worms"),
    label = c("Species Fungorum", "eBird/Clements", "WoRMS"),
    stringsAsFactors = FALSE
  )
}

.nl_check_specialists <- function(s) {
  empty <- data.frame(rank = character(0), taxon = character(0), source = character(0), label = character(0),
                      stringsAsFactors = FALSE)
  if (is.null(s)) return(empty)
  if (!is.data.frame(s) || is.null(s[["rank"]]) || is.null(s[["taxon"]]) || is.null(s[["source"]])) {
    .nl_stop("taxaid_name_links_bad_specialists",
             "taxaid_name_links: `specialist_sources` must be a data frame with columns rank, taxon and source (see taxaid_specialist_sources()).")
  }
  if (!nrow(s)) return(empty)
  src <- as.character(s[["source"]])
  bad <- is.na(src) | !grepl("^(worms|clb:[0-9]+)$", src)
  if (any(bad)) {
    .nl_stop("taxaid_name_links_bad_specialists", sprintf(
      "taxaid_name_links: specialist source(s) %s not understood; use \"worms\" or \"clb:<ChecklistBank key>\".",
      paste0("\"", unique(src[bad]), "\"", collapse = ", ")))
  }
  data.frame(rank = tolower(as.character(s[["rank"]])), taxon = as.character(s[["taxon"]]), source = src,
             label = if (is.null(s[["label"]])) src else as.character(s[["label"]]), stringsAsFactors = FALSE)
}

#' Decisions: name_a, name_b, action ("lump" / "separate"), split ("even" / "own_records", lump only; default even),
#' reason (required: it goes into the output)
#' @noRd
.nl_check_decisions <- function(d) {
  empty <- data.frame(name_a = character(0), name_b = character(0), action = character(0), split = character(0),
                      reason = character(0), stringsAsFactors = FALSE)
  if (is.null(d)) return(empty)
  need <- c("name_a", "name_b", "action", "reason")
  if (!is.data.frame(d) || length(setdiff(need, names(d)))) {
    .nl_stop("taxaid_name_links_bad_decisions",
             "taxaid_name_links: `decisions` must be a data frame with columns name_a, name_b, action, reason (and optionally split).")
  }
  if (!nrow(d)) return(empty)
  out <- data.frame(
    name_a = .nl_norm(d[["name_a"]]), name_b = .nl_norm(d[["name_b"]]),
    action = tolower(trimws(as.character(d[["action"]]))),
    split = if (is.null(d[["split"]])) rep(NA_character_, nrow(d)) else tolower(trimws(as.character(d[["split"]]))),
    reason = trimws(as.character(d[["reason"]])), stringsAsFactors = FALSE
  )
  out$split[out$action == "lump" & is.na(out$split)] <- "even"
  out$split[out$action == "separate"] <- NA_character_
  bad <- is.na(out$name_a) | is.na(out$name_b) | tolower(out$name_a) == tolower(out$name_b) |
    !out$action %in% c("lump", "separate") | is.na(out$reason) | !nzchar(out$reason) |
    (out$action == "lump" & !out$split %in% c("even", "own_records"))
  if (any(bad)) {
    .nl_stop("taxaid_name_links_bad_decisions", sprintf(
      "taxaid_name_links: %d decision row(s) malformed (two different names; action lump or separate; a reason; split even or own_records for a lump). First: row %d.",
      sum(bad), which(bad)[1L]))
  }
  out
}

.nl_answer_key <- function(id, version, name) {
  list(what = "taxaid_name_link_answer", schema = 1L, source = id, version = version, name = .nl_key(name))
}
.nl_pointer_key <- function(id) list(what = "taxaid_name_link_version", schema = 1L, source = id)
.nl_cache_file <- function(cache_dir, key) file.path(cache_dir, paste0(.cache_hash(key), "_name_link.rds"))
.nl_cache_read <- function(cache_dir, key) {
  f <- .nl_cache_file(cache_dir, key)
  if (!file.exists(f)) return(NULL)
  hit <- tryCatch(readRDS(f), error = function(e) NULL)
  if (is.null(hit) || !identical(hit$key, key)) return(NULL)
  v <- hit$value
  # the date the answer was retrieved (sources such as WoRMS REST have no version, so the date is what ages)
  attr(v, "retrieved") <- as.character(hit$retrieved %||% NA_character_)[1L]
  v
}
.nl_cache_write <- function(cache_dir, key, value, retrieved = Sys.Date()) {
  saveRDS(list(key = key, value = value, retrieved = format(as.Date(retrieved))), .nl_cache_file(cache_dir, key))
  invisible(TRUE)
}
.nl_oldest <- function(a, b) {
  x <- c(a, b)
  x <- x[!is.na(x)]
  if (length(x)) min(x) else NA_character_
}

#' The configured sources: COL, the reference authority, the specialist lists. A supplied lookup replaces a source's
#' live lookup (and runs offline: it is local by contract); its version is attr(<function>, "version").
#' @noRd
.nl_sources <- function(reference_authority, crosswalk, specialist_sources, lookups, general_sources) {
  mk <- function(id, role, label, version_fun, live_fun, alias = NULL) {
    f <- lookups[[id]]
    if (is.null(f) && !is.null(alias)) f <- lookups[[alias]]
    if (!is.null(f)) {
      if (!is.function(f)) .nl_stop("taxaid_name_links_bad_lookup", sprintf("taxaid_name_links: lookups$%s must be a function(names).", id))
      ver <- as.character(attr(f, "version") %||% "supplied")[1L]
      return(list(id = id, role = role, label = label, local = TRUE, version = function() ver,
                  live = function(n, v) f(n)))
    }
    list(id = id, role = role, label = label, local = FALSE, version = version_fun, live = live_fun)
  }
  col <- mk("col", "col", "COL", .nl_col_version, function(n, v) .nl_col_live(n, v, general_sources))
  clb <- function(key, id, role, label, alias = NULL) {
    mk(id, role, label, function() .nl_clb_version(key), function(n, v) .nl_clb_live(n, v, key, id, role), alias = alias)
  }
  ref <- switch(reference_authority,
    ncbi = mk("ncbi", "reference", "NCBI", .nl_ncbi_version, .nl_ncbi_live, alias = "reference"),
    inaturalist = clb("139831", "inaturalist", "reference", "iNaturalist", alias = "reference"),
    clements = clb("2013", "clements", "reference", "eBird/Clements", alias = "reference"),
    crosswalk = {
      ver <- paste0("crosswalk ", substr(.cache_hash(list(crosswalk$name, crosswalk$taxon_id)), 1L, 8L))
      s <- mk("crosswalk", "reference", "crosswalk", function() ver, function(n, v) .nl_crosswalk_rows(n, crosswalk, v),
              alias = "reference")
      s$local <- TRUE
      s
    },
    none = NULL
  )
  spec <- lapply(unique(specialist_sources$source), function(sid) {
    rows <- specialist_sources[specialist_sources$source == sid, , drop = FALSE]
    s <- if (identical(sid, "worms")) {
      mk("worms", "specialist", rows$label[1L], function() "WoRMS REST API (unversioned)", .nl_worms_live)
    } else {
      clb(sub("^clb:", "", sid), sid, "specialist", rows$label[1L])
    }
    s$rows <- rows
    s
  })
  list(col = col, reference = ref, specialists = spec)
}

#' Ask one source for names: cached answers first (keyed by source and version), then the live lookup for the
#' rest. A source whose version cannot be read live is "down": its cached answers of the last version it had are
#' used and nothing is asked live, and the report says so. Names a source fails on are returned in $failed.
#' @noRd
.nl_run_source <- function(src, names, state, cache_dir, offline) {
  names <- .nl_unique(names)
  out <- .nl_empty_answers()
  if (!length(names)) return(list(answers = out, failed = character(0)))
  lg <- state$log[[src$id]] %||% list(source = src$id, role = src$role, label = src$label, version = NA_character_,
                                      n_asked = 0L, n_cached = 0L, n_live = 0L, n_failed = 0L,
                                      note = NA_character_, from_pointer = FALSE, version_done = FALSE,
                                      oldest_retrieved = NA_character_)
  lg$n_asked <- lg$n_asked + length(names)
  can_live <- isTRUE(src$local) || !isTRUE(offline)
  if (!isTRUE(lg$version_done)) {
    lg$version_done <- TRUE
    v <- NA_character_
    if (can_live) {
      v <- tryCatch(as.character(src$version())[1L], error = function(e) {
        lg$note <<- .nl_squish(conditionMessage(e))
        NA_character_
      })
    } else {
      lg$note <- "offline"
    }
    if (!is.na(v) && nzchar(v)) {
      if (!is.null(cache_dir)) .nl_cache_write(cache_dir, .nl_pointer_key(src$id), v)
    } else if (!is.null(cache_dir)) {
      p <- .nl_cache_read(cache_dir, .nl_pointer_key(src$id))
      if (!is.null(p)) {
        v <- as.character(p)
        lg$from_pointer <- TRUE
      }
    }
    lg$version <- if (!is.na(v) && nzchar(v)) v else NA_character_
  }
  v <- lg$version
  if (is.na(v)) {
    lg$n_failed <- lg$n_failed + length(names)
    state$log[[src$id]] <- lg
    return(list(answers = out, failed = names))
  }
  hits <- list()
  miss <- character(0)
  for (n in names) {
    h <- if (is.null(cache_dir)) NULL else .nl_cache_read(cache_dir, .nl_answer_key(src$id, v, n))
    if (is.null(h)) miss <- c(miss, n) else hits[[length(hits) + 1L]] <- h
  }
  lg$n_cached <- lg$n_cached + length(hits)
  for (h in hits) lg$oldest_retrieved <- .nl_oldest(lg$oldest_retrieved, attr(h, "retrieved"))
  failed <- character(0)
  live_rows <- list()
  if (length(miss)) {
    if (!can_live || isTRUE(lg$from_pointer)) {
      failed <- miss
    } else {
      res <- tryCatch(src$live(miss, v), error = function(e) e)
      if (inherits(res, "taxaid_name_links_bad_lookup")) stop(res)
      if (inherits(res, "error")) {
        lg$note <- .nl_squish(conditionMessage(res))
        failed <- miss
      } else {
        f_attr <- as.character(attr(res, "failed") %||% character(0))
        a <- .nl_check_answers(res, src$id)
        failed <- miss[.nl_key(miss) %in% .nl_key(f_attr)]
        a_by <- split(seq_len(nrow(a)), .nl_key(a$query))
        for (n in setdiff(miss, failed)) {
          r <- a[a_by[[.nl_key(n)]] %||% integer(0), , drop = FALSE]
          if (!nrow(r)) r <- .nl_answer(n, src$id, src$role, v)
          r$query <- rep(n, nrow(r))
          r$source <- rep(src$id, nrow(r))
          r$role <- rep(src$role, nrow(r))
          r$source_version <- rep(v, nrow(r))
          if (!is.null(cache_dir)) .nl_cache_write(cache_dir, .nl_answer_key(src$id, v, n), r)
          live_rows[[length(live_rows) + 1L]] <- r
        }
        lg$n_live <- lg$n_live + length(live_rows)
        if (length(live_rows)) lg$oldest_retrieved <- .nl_oldest(lg$oldest_retrieved, format(Sys.Date()))
      }
    }
  }
  lg$n_failed <- lg$n_failed + length(failed)
  state$log[[src$id]] <- lg
  list(answers = do.call(rbind, c(list(out), hits, live_rows)), failed = failed)
}

#' Which names get a specialist lookup: COL's source is a general catalogue, COL has the name accepted with no author
#' or with no synonyms, COL matches only a higher rank or nothing, COL's only answers are not followable (homonym,
#' misapplied, pro parte), or COL could not be asked. NA: none holds.
#' @noRd
.nl_triggers <- function(nm, col_ans, col_failed, general_sources) {
  fk <- .nl_key(col_failed)
  by_name <- split(seq_len(nrow(col_ans)), .nl_key(col_ans$query))
  vapply(nm, function(n) {
    kn <- .nl_key(n)
    if (kn %in% fk) return("col_unavailable")
    a <- col_ans[by_name[[kn]] %||% integer(0), , drop = FALSE]
    ok <- a[a$found & a$match_type %in% .NL_MATCH_OK, , drop = FALSE]
    if (!nrow(ok)) return("col_missing_or_higher_rank")
    if (!any(ok$status %in% .NL_FOLLOW)) return("col_not_followable")
    if (any(ok$sector %in% general_sources)) return("col_general_source")
    acc <- ok[ok$status %in% c("accepted", "provisionally accepted"), , drop = FALSE]
    if (nrow(acc) && any(is.na(acc$usage_author))) return("col_no_author")
    if (nrow(acc) && any(acc$n_synonyms %in% 0L)) return("col_no_synonyms")
    NA_character_
  }, character(1), USE.NAMES = FALSE)
}

.nl_specialist_applies <- function(rows, lin) {
  wild <- any(rows$taxon == "*" | rows$rank == "any")
  want <- paste0(tolower(rows$rank), ":", tolower(rows$taxon))
  vapply(strsplit(tolower(ifelse(is.na(lin), "", lin)), "|", fixed = TRUE), function(t) wild || any(want %in% trimws(t)),
         logical(1))
}

# ---- the graph --------------------------------------------------------------------------------------------------

#' Candidate edges from the answers: asked name -> accepted name (synonymy), and names the reference authority files
#' under one taxon id (same reference id). Not yet filtered.
#' @noRd
.nl_raw_edges <- function(a) {
  a <- a[a$found & !is.na(a$accepted_name), , drop = FALSE]
  s <- a[.nl_key(a$accepted_name) != .nl_key(a$query), , drop = FALSE]
  e1 <- data.frame(from = s$query, to = s$accepted_name, source = s$source, role = s$role,
                   source_version = s$source_version, kind = rep("synonymy", nrow(s)), from_status = s$status,
                   match_type = s$match_type, family = s$family,
                   level_from = .nl_level_or_shape(s$rank, s$query),
                   level_to = .nl_level_or_shape(s$accepted_rank, s$accepted_name), stringsAsFactors = FALSE)
  r <- a[a$role == "reference" & a$status %in% .NL_FOLLOW & a$match_type %in% .NL_MATCH_OK & !is.na(a$taxon_id), , drop = FALSE]
  r <- r[!.nl_level_differs(.nl_level_or_shape(r$rank, r$query), .nl_level_or_shape(r$accepted_rank, r$accepted_name)), , drop = FALSE]
  e2 <- list()
  for (id in unique(r$taxon_id)) {
    m <- r[r$taxon_id == id, , drop = FALSE]
    m <- m[order(.nl_key(m$query)), , drop = FALSE]
    m <- m[!duplicated(.nl_key(m$query)), , drop = FALSE]
    if (nrow(m) < 2L) next
    e2[[length(e2) + 1L]] <- data.frame(
      from = m$query[-1L], to = rep(m$query[1L], nrow(m) - 1L), source = m$source[-1L], role = m$role[-1L],
      source_version = m$source_version[-1L], kind = rep("same reference id", nrow(m) - 1L),
      from_status = m$status[-1L], match_type = m$match_type[-1L], family = m$family[-1L],
      level_from = .nl_level_or_shape(m$rank[-1L], m$query[-1L]),
      level_to = rep(.nl_level_or_shape(m$rank[1L], m$query[1L]), nrow(m) - 1L), stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, c(list(e1), e2))
  out <- out[!duplicated(paste(.nl_key(out$from), .nl_key(out$to), out$source, out$kind, sep = "\r")), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Why a candidate edge is not followed on its own terms (NA: it may be): match type, status at its source, rank
#' @noRd
.nl_edge_basic_reason <- function(e) {
  r <- rep(NA_character_, nrow(e))
  bad_mt <- !e$match_type %in% .NL_MATCH_OK
  r[bad_mt] <- paste("match type", e$match_type[bad_mt])
  bad_st <- is.na(r) & !e$from_status %in% .NL_FOLLOW
  r[bad_st] <- paste("status", e$from_status[bad_st])
  bad_rk <- is.na(r) & .nl_level_differs(e$level_from, e$level_to)
  r[bad_rk] <- "rank differs"
  # a placeholder name (not a real Latin name) never makes an edge (coordinator 12-30: "Actiniidae gen. n. sp. c EB-2024")
  ph <- .nl_placeholder_reason(e$from)
  pt <- .nl_placeholder_reason(e$to)
  ph[is.na(ph)] <- pt[is.na(ph)]
  bad_ph <- is.na(r) & !is.na(ph)
  r[bad_ph] <- ph[bad_ph]
  r
}

#' Reference-authority ids per name key (asked names and the accepted names they point to)
#' @noRd
.nl_ref_ids <- function(a) {
  r <- a[a$role == "reference" & a$found & a$status %in% .NL_FOLLOW & a$match_type %in% .NL_MATCH_OK & !is.na(a$taxon_id), , drop = FALSE]
  r <- r[!.nl_level_differs(.nl_level_or_shape(r$rank, r$query), .nl_level_or_shape(r$accepted_rank, r$accepted_name)), , drop = FALSE]
  k <- c(.nl_key(r$query), .nl_key(r$accepted_name))
  id <- c(r$taxon_id, r$taxon_id)
  keep <- !is.na(k)
  lapply(split(id[keep], k[keep]), unique)
}

#' COL family per name key, where COL's followable answers give exactly one
#' @noRd
.nl_col_family <- function(a) {
  ok <- a$role == "col" & a$found & a$status %in% .NL_FOLLOW & a$match_type %in% .NL_MATCH_OK
  r <- a[ok & !is.na(a$family), , drop = FALSE]
  k <- c(.nl_key(r$query), .nl_key(r$accepted_name))
  f <- c(tolower(r$family), tolower(r$family))
  keep <- !is.na(k)
  vapply(split(f[keep], k[keep]), function(z) {
    u <- unique(z)
    if (length(u) == 1L) u else NA_character_
  }, character(1))
}

#' Each source's own family per (source, asked-name key), from its followable answers for that name; NA where the
#' source gives two families for the name. Keyed paste(source, key, sep = "\r").
#' @noRd
.nl_source_family <- function(a) {
  ok <- a$found & a$status %in% .NL_FOLLOW & a$match_type %in% .NL_MATCH_OK & !is.na(a$family) & !is.na(a$query)
  r <- a[ok, , drop = FALSE]
  if (!nrow(r)) return(stats::setNames(character(0), character(0)))
  vapply(split(tolower(r$family), paste(r$source, .nl_key(r$query), sep = "\r")), function(z) {
    u <- unique(z)
    if (length(u) == 1L) u else NA_character_
  }, character(1))
}

#' Connected components (union-find) over name keys; each key's component is its smallest member key
#' @noRd
.nl_components <- function(keys, from, to) {
  parent <- stats::setNames(keys, keys)
  find <- function(x) {
    while (!identical(parent[[x]], x)) x <- parent[[x]]
    x
  }
  for (i in seq_along(from)) {
    ra <- find(from[i])
    rb <- find(to[i])
    if (!identical(ra, rb)) {
      lo <- min(ra, rb)
      hi <- max(ra, rb)
      parent[[hi]] <- lo
    }
  }
  vapply(keys, find, character(1), USE.NAMES = FALSE)
}

.nl_pair_key <- function(a, b) {
  ka <- .nl_key(a)
  kb <- .nl_key(b)
  ifelse(ka < kb, paste(ka, kb, sep = "\r"), paste(kb, ka, sep = "\r"))
}

#' The label of a set of names: COL's accepted name (author or not), if the set has one; otherwise the specialist
#' list's current name; otherwise the reference authority's name; otherwise the first name. Among several, the one
#' most answers point to, then the first alphabetically. The COL key goes with it where COL has one.
#' @noRd
.nl_label <- function(mk, a, disp) {
  a <- a[.nl_key(a$query) %in% mk & .nl_key(a$accepted_name) %in% mk, , drop = FALSE]
  # a placeholder name is never a label while the group holds a real name (coordinator 12-30)
  a <- a[is.na(.nl_placeholder_reason(a$accepted_name)), , drop = FALSE]
  real <- mk[is.na(.nl_placeholder_reason(unname(disp[mk])))]
  if (length(real)) mk <- real
  votes <- table(.nl_key(a$accepted_name))
  col_key_of <- function(name) {
    z <- a$taxon_id[a$role == "col" & .nl_key(a$accepted_name) == .nl_key(name)]
    z <- z[!is.na(z)]
    if (length(z)) z[1L] else NA_character_
  }
  pick <- function(rows) {
    k <- unique(.nl_key(rows$accepted_name))
    v <- as.integer(votes[k])
    v[is.na(v)] <- 0L
    best <- sort(k[v == max(v)])[1L]
    rows[.nl_key(rows$accepted_name) == best, , drop = FALSE][1L, ]
  }
  col <- a[a$role == "col", , drop = FALSE] # COL's accepted name, with or without an author (coordinator 12-30)
  if (nrow(col)) {
    r <- pick(col)
    return(list(label = r$accepted_name, source = "COL", col_key = r$taxon_id))
  }
  for (rl in c("specialist", "reference")) {
    s <- a[a$role == rl, , drop = FALSE]
    if (nrow(s)) {
      r <- pick(s)
      return(list(label = r$accepted_name, source = r$source, col_key = col_key_of(r$accepted_name)))
    }
  }
  lbl <- sort(unname(disp[mk]))[1L]
  list(label = lbl, source = "name", col_key = col_key_of(lbl))
}

.nl_empty_conflicts <- function() {
  data.frame(name_a = character(0), name_b = character(0), source = character(0), reference_id_a = character(0),
             reference_id_b = character(0), decided = character(0), kind = character(0), detail = character(0),
             stringsAsFactors = FALSE)
}

.nl_edge_list <- function(e, rows, n = 10L) {
  rows <- utils::head(rows, n)
  paste(sprintf("%s -> %s [%s, %s]", e$from[rows], e$to[rows], e$source[rows], e$source_version[rows]), collapse = "; ")
}

#' Link taxon names that name one taxon across sources
#'
#' Within one run, two names are one taxon when any configured link source
#' lists them as the same taxon. The groups are the connected components of a
#' name graph whose edges come from: (1) the Catalogue of Life release GBIF
#' serves (synonym -> accepted); (2) the reference library's own taxonomy, the
#' "reference authority" (`reference_authority`: NCBI for sequences,
#' iNaturalist for images, eBird/Clements for birdsong, or a user
#' `crosswalk` for any other library), where names filed under one taxon id
#' are one taxon; (3) specialist checklists (`specialist_sources`), asked for a
#' name only when the Catalogue of Life's answer is weak; (4) `decisions`.
#' Use it on every name a run joins: the occurrence pool, the reference names
#' and survey names, then route each join through [taxaid_name_label()] (or
#' [taxaid_link_names()]) and split pooled prior mass with
#' [taxaid_split_prior_mass()].
#'
#' \strong{Specialist trigger.} A name is looked up in the specialist lists
#' set for its higher taxon when ANY of these holds: the Catalogue of Life's
#' source for it is a general catalogue (`general_sources`, default ITIS,
#' ChecklistBank 2144); the Catalogue of Life has it accepted with no author;
#' it has it accepted with no synonyms; it matches only a higher rank or
#' nothing; or the Catalogue of Life could not be asked.
#'
#' \strong{Label.} The Catalogue of Life's accepted name (with or without an
#' author), if the group has one; otherwise the specialist list's current name; otherwise
#' the reference authority's name; otherwise the first name alphabetically.
#' Among several candidates the one most answers point to wins, then the first
#' alphabetically; groups holding two or more Catalogue of Life accepted names
#' with authors are allowed and listed in `report$multi_accepted`.
#'
#' \strong{Candidates.} Names linked through a decision row (a lump of taxa
#' the references keep apart, e.g. a cryptic pair) stay separate candidates
#' in one group: `k` counts them, and [taxaid_split_prior_mass()] gives each
#' 1/k of the group's pooled prior (or a share by records, `split =
#' "own_records"`).
#'
#' \strong{Guards.} An edge needs an accepted or synonym status at its
#' source and an exact (or variant) match; misapplied names, pro parte
#' (ambiguous) synonyms, homonym hits and fuzzy matches are not followed and
#' are reported. An edge joining names of different rank levels (species and
#' genus) is not followed. An edge joining two names the reference authority
#' holds as DISTINCT taxa is not followed: it is listed in `conflicts` and needs
#' a decision row. An edge between two families (e.g. a genus moved across
#' families) is not followed either. The two families are always read from ONE
#' classification: the Catalogue of Life's when it places both names, else
#' the edge source's own placement of each name (classifications name
#' families differently, e.g. NCBI Gobiidae vs COL Oxudercidae, so a COL
#' family is never compared with another source's). The names stay separate,
#' the pair is listed in `conflicts` (`kind = "cross_family"`) and an
#' undecided pair raises a warning of class `taxaid_cross_family_link`; a
#' "lump" decision row links them. A cross-family edge whose names are linked
#' anyway through another followed edge is listed with "linked through another
#' edge" in `detail` and is not warned about. An edge whose two names sit in different phyla or kingdoms (COL's "Agarum fimbriatum", a red alga, vs the kelp's Ochrophyta in WoRMS) is not followed: listed as `kind = "cross_phylum"`, warned (class `taxaid_cross_phylum_link`), linked only by a "lump" decision; any two sources' placements of the two names are compared, but only phylum or kingdom names that BOTH sources use somewhere in the run (so NCBI Bacillariophyta vs COL Ochrophyta, or Metazoa vs Animalia, are never compared). A placeholder name (not a Latin name: "Actiniidae gen. n. sp. c EB-2024", "Aus sp. 2", cf., aff., nr., voucher codes, uncultured or environmental names; see `TaxaTools::is_plausible_binomial()`) never makes an edge (reason "placeholder name: ...") and is never a group label. These stop the run (classed errors): a group of more than
#' `max_group` names (`taxaid_name_links_group_too_large`: a long chain
#' usually means a bad edge); a chain joining two reference taxa through other
#' names (`taxaid_name_links_conflict_chain`); a "separate" decision whose
#' names stay connected (`taxaid_name_links_separate_violated`). The fix for
#' each is a decision row.
#'
#' @param names Character vector of names (any rank). Blanks and `NA` are
#'   dropped; case and a subgenus in parentheses are ignored when names are
#'   compared.
#' @param reference_authority The reference library's own taxonomy:
#'   `"ncbi"` (default; sequences), `"inaturalist"` (ChecklistBank 139831),
#'   `"clements"` (eBird/Clements, ChecklistBank 2013), `"crosswalk"` (the
#'   `crosswalk` table) or `"none"`.
#' @param specialist_sources Data frame of specialist lists by higher taxon;
#'   default [taxaid_specialist_sources()]; `NULL` or 0 rows for none.
#' @param decisions `NULL` or a data frame with `name_a`, `name_b`, `action`
#'   (`"lump"` or `"separate"`), `reason` (required; it goes into the output)
#'   and optionally `split` (`"even"`, the default, or `"own_records"`, for a
#'   lump whose labels you judge reliable).
#' @param crosswalk `NULL` or, with `reference_authority = "crosswalk"`, a
#'   data frame with `name`, `taxon_id` and optionally `family`: names sharing
#'   a `taxon_id` are linked; the first name listed for an id is its name.
#' @param general_sources ChecklistBank keys of general catalogues whose
#'   entries in the Catalogue of Life trigger a specialist lookup. Default
#'   `c(ITIS = "2144")`.
#' @param max_group Integer, default 5. A group with more names stops the run.
#' @param cache_dir `NULL` (no cache) or a directory for one small `.rds` per
#'   name per source (`*_name_link.rds`, managed by [taxatools_clear_cache()]).
#'   Keys hold the source version (the Catalogue of Life release, the
#'   ChecklistBank dataset version, NCBI Taxonomy's last-update date), so a
#'   new version is a cache miss.
#' @param offline Logical, default `FALSE`. `TRUE` makes no network request:
#'   cached answers (of each source's last version) and supplied `lookups`
#'   only.
#' @param lookups `NULL` or a named list of functions `function(names)`
#'   replacing a source's network lookup (names `"col"`, `"reference"` or the
#'   reference source's id, `"worms"`, `"clb:<key>"`), each returning answer
#'   rows (see Value, `answers`) and optionally `attr(, "failed")`; the
#'   version is `attr(<function>, "version")`. For recorded answers and tests.
#' @param verbose Logical, default `TRUE`: one message with the links line.
#' @return An object of class `taxaid_name_links`, a list:
#'   \describe{
#'   \item{`names`}{One row per name (asked or reached): `name`, `asked`,
#'     `group` (its group's label), `group_label_source`, `group_col_key`,
#'     `candidate` (its candidate's label), `k` (candidates in its group),
#'     `n_members`, `reference_name`, `reference_id` (the reference
#'     authority's name and id), `family`, `split`, `split_reason`.}
#'   \item{`groups`}{One row per group: `group`, `label_source`, `col_key`,
#'     `n_members`, `members`, `k`, `candidates`, `col_accepted`, `split`,
#'     `split_reason`.}
#'   \item{`edges`}{Every candidate edge: `from`, `to`, `source`, `role`,
#'     `source_version`, `kind`, `from_status`, `match_type`, `followed`,
#'     `reason` (why not followed).}
#'   \item{`conflicts`}{Edges not followed because the reference authority
#'     holds the two names as distinct taxa (`kind = "reference"`) or because
#'     they join two families (`kind = "cross_family"`) or two phyla or kingdoms (`kind = "cross_phylum"`): `name_a`, `name_b`,
#'     `source`, `reference_id_a`, `reference_id_b`, `decided` (`NA`,
#'     `"lump"` or `"separate"`), `kind`, `detail`.}
#'   \item{`answers`}{Every answer from every source (columns `query`,
#'     `source`, `role`, `source_version`, `found`, `match_type`, `status`,
#'     `usage_name`, `usage_author`, `rank`, `taxon_id`, `accepted_name`,
#'     `accepted_author`, `accepted_rank`, `family`, `lineage`, `sector`,
#'     `n_synonyms`).}
#'   \item{`decisions`}{The decisions used.}
#'   \item{`report`}{`links_line` (e.g. `"links: COL only [live]; missing:
#'     NCBI (12 names)"`), `sources` (per source: version, names asked,
#'     cached, live, failed, `state`, `oldest_retrieved`: the retrieval date
#'     of the oldest answer used, which is what ages for an unversioned source
#'     such as the WoRMS REST API; no TTL), `multi_accepted`, `not_looked_up`
#'     (names reached after the last lookup round), `triggers`,
#'     `statuses_not_followed`, `reference_authority`.}
#'   }
#' @details Inputs: the names only; the reference authority and the
#'   specialist table have defaults. Without network, or with a source down,
#'   the run uses what it can (cached answers of the source's last version)
#'   and says which sources were missing; it never fails silently and never
#'   mixes cached and live answers without saying so (`report$sources$state`).
#'   Non-sequence data use the same code with another reference authority; no
#'   NCBI request is made unless `reference_authority = "ncbi"`. Cost: one
#'   cached lookup per name per source (the Catalogue of Life: one search, plus
#'   one synonym count for accepted names from a non-general source), three
#'   lookup rounds at most (names reached through an edge are looked up in the
#'   next round); re-runs are cache hits. No paid service is called. Network:
#'   api.checklistbank.org, api.gbif.org, doi.org, eutils.ncbi.nlm.nih.gov,
#'   marinespecies.org (public, no key).
#' @section Disclaimer:
#' Any use of trade, firm, or product names is for descriptive purposes only
#' and does not imply endorsement by the U.S. Government. The Catalogue of
#' Life, ChecklistBank, NCBI Taxonomy, WoRMS, iNaturalist and eBird/Clements
#' are named as data sources.
#' @seealso [taxaid_name_label()], [taxaid_link_names()],
#'   [taxaid_split_prior_mass()], [taxaid_split_detector()],
#'   [taxaid_specialist_sources()]
#' @export
taxaid_name_links <- function(names,
                              reference_authority = c("ncbi", "inaturalist", "clements", "crosswalk", "none"),
                              specialist_sources = taxaid_specialist_sources(),
                              decisions = NULL,
                              crosswalk = NULL,
                              general_sources = c(ITIS = "2144"),
                              max_group = 5L,
                              cache_dir = NULL,
                              offline = FALSE,
                              lookups = NULL,
                              verbose = TRUE) {
  reference_authority <- match.arg(reference_authority)
  if (is.factor(names)) names <- as.character(names)
  if (!is.null(names) && !is.character(names)) stop("`names` must be a character vector.", call. = FALSE)
  if (!is.numeric(max_group) || length(max_group) != 1L || is.na(max_group) || max_group < 2) {
    stop("`max_group` must be a single number of at least 2.", call. = FALSE)
  }
  for (a in c("offline", "verbose")) {
    v <- get(a)
    if (!is.logical(v) || length(v) != 1L || is.na(v)) stop(sprintf("`%s` must be TRUE or FALSE.", a), call. = FALSE)
  }
  if (!is.null(lookups) && (!is.list(lookups) || (length(lookups) && is.null(names(lookups))))) {
    .nl_stop("taxaid_name_links_bad_lookup", "taxaid_name_links: `lookups` must be NULL or a named list of functions.")
  }
  if (reference_authority == "crosswalk") {
    if (is.null(crosswalk)) {
      stop("reference_authority = \"crosswalk\" needs `crosswalk` (a data frame with name and taxon_id).", call. = FALSE)
    }
    crosswalk <- .nl_check_crosswalk(crosswalk)
  }
  specialist_sources <- .nl_check_specialists(specialist_sources)
  decisions <- .nl_check_decisions(decisions)
  general_sources <- as.character(general_sources)
  if (!is.null(cache_dir)) {
    if (!is.character(cache_dir) || length(cache_dir) != 1L || is.na(cache_dir)) {
      stop("`cache_dir` must be NULL or a single directory path.", call. = FALSE)
    }
    if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)
  }
  asked <- .nl_unique(names %||% character(0))
  srcs <- .nl_sources(reference_authority, crosswalk, specialist_sources, lookups %||% list(), general_sources)
  dec_version <- if (nrow(decisions)) paste0("decisions ", substr(.cache_hash(as.list(decisions)), 1L, 8L)) else NA_character_

  # ---- lookups, in rounds: names reached through an edge are asked in the next round ----
  state <- new.env(parent = emptyenv())
  state$log <- list()
  answers <- .nl_empty_answers()
  triggers <- data.frame(name = character(0), trigger = character(0), stringsAsFactors = FALSE)
  looked <- character(0)
  todo <- asked
  for (round in seq_len(.NL_MAX_ROUNDS)) {
    if (!length(todo)) break
    looked <- c(looked, todo)
    rc <- .nl_run_source(srcs$col, todo, state, cache_dir, offline)
    answers <- rbind(answers, rc$answers)
    if (!is.null(srcs$reference)) answers <- rbind(answers, .nl_run_source(srcs$reference, todo, state, cache_dir, offline)$answers)
    trg <- .nl_triggers(todo, rc$answers, rc$failed, general_sources)
    triggers <- rbind(triggers, data.frame(name = todo, trigger = trg, stringsAsFactors = FALSE))
    lin_by <- split(rc$answers$lineage, .nl_key(rc$answers$query))
    lin <- vapply(.nl_key(todo), function(k) paste(stats::na.omit(lin_by[[k]]), collapse = "|"), character(1),
                  USE.NAMES = FALSE)
    for (s in srcs$specialists) {
      app <- !is.na(trg) & .nl_specialist_applies(s$rows, lin)
      if (any(app)) answers <- rbind(answers, .nl_run_source(s, todo[app], state, cache_dir, offline)$answers)
    }
    ce <- .nl_raw_edges(answers)
    ce <- ce[is.na(.nl_edge_basic_reason(ce)), , drop = FALSE]
    nodes <- .nl_unique(c(asked, ce$from, ce$to, decisions$name_a[decisions$action == "lump"], decisions$name_b[decisions$action == "lump"]))
    todo <- nodes[!.nl_key(nodes) %in% .nl_key(looked)]
  }
  not_looked_up <- todo
  rownames(answers) <- NULL

  # ---- edges and the guards on single edges ----
  e <- .nl_raw_edges(answers)
  e$reason <- .nl_edge_basic_reason(e)
  e$followed <- is.na(e$reason)
  ref_ids <- .nl_ref_ids(answers)
  dec_key <- .nl_pair_key(decisions$name_a, decisions$name_b)
  conflicts <- .nl_empty_conflicts()
  for (i in which(e$followed & e$role != "reference")) {
    ia <- ref_ids[[.nl_key(e$from[i])]]
    ib <- ref_ids[[.nl_key(e$to[i])]]
    if (length(ia) && length(ib) && !length(intersect(ia, ib))) {
      e$followed[i] <- FALSE
      e$reason[i] <- sprintf("conflict: the reference authority holds distinct taxa (%s vs %s)",
                             paste(ia, collapse = "|"), paste(ib, collapse = "|"))
      d <- match(.nl_pair_key(e$from[i], e$to[i]), dec_key)
      conflicts <- rbind(conflicts, data.frame(
        name_a = e$from[i], name_b = e$to[i], source = e$source[i], reference_id_a = paste(ia, collapse = "|"),
        reference_id_b = paste(ib, collapse = "|"), decided = if (is.na(d)) NA_character_ else decisions$action[d],
        kind = "reference", detail = "the reference authority holds distinct taxa", stringsAsFactors = FALSE))
    }
  }
  sep_hit <- .nl_pair_key(e$from, e$to) %in% dec_key[decisions$action == "separate"]
  e$reason[sep_hit] <- ifelse(is.na(e$reason[sep_hit]), "decision: separate", paste0(e$reason[sep_hit], "; decision: separate"))
  e$followed[sep_hit] <- FALSE
  lump <- decisions[decisions$action == "lump", , drop = FALSE]
  if (nrow(lump)) {
    e <- rbind(e, data.frame(
      from = lump$name_a, to = lump$name_b, source = "decision", role = "decision", source_version = dec_version,
      kind = "decision", from_status = "decision", match_type = "decision", family = NA_character_,
      level_from = NA_character_, level_to = NA_character_, reason = NA_character_, followed = TRUE,
      stringsAsFactors = FALSE))
  }
  colfam <- .nl_col_family(answers)
  # an edge between two families is never followed: the names stay separate, the pair is listed as a conflict and
  # warned about (coordinator 12-30: a genus moved across families must not stop the run); a "lump" decision row
  # links them (decision edges are not checked: the decision is the user's)
  # families are compared in ONE classification per edge (review rc1 F2): COL's when COL places both names; else the
  # edge source's own placement of each name (its answer for that name, else the family on the edge's own row).
  # Classifications name families differently (NCBI Gobiidae vs COL Oxudercidae), so a COL family is never compared
  # with another source's family.
  fe <- which(e$followed & e$kind != "decision")
  ca <- unname(colfam[.nl_key(e$from[fe])])
  cb <- unname(colfam[.nl_key(e$to[fe])])
  both_col <- !is.na(ca) & !is.na(cb)
  srcfam <- .nl_source_family(answers)
  ef <- tolower(e$family[fe])
  sfam <- function(nm) {
    k <- paste(e$source[fe], .nl_key(nm), sep = "\r")
    f <- unname(srcfam[k])
    f[is.na(f)] <- ef[is.na(f)]
    f
  }
  fa <- ifelse(both_col, ca, sfam(e$from[fe]))
  fb <- ifelse(both_col, cb, sfam(e$to[fe]))
  xf <- !is.na(fa) & !is.na(fb) & fa != fb
  cross <- fe[xf]
  if (length(cross)) {
    e$followed[cross] <- FALSE
    e$reason[cross] <- sprintf("cross-family: %s vs %s", fa[xf], fb[xf])
    d <- match(.nl_pair_key(e$from[cross], e$to[cross]), dec_key)
    cfr <- data.frame(name_a = e$from[cross], name_b = e$to[cross], source = e$source[cross],
                      reference_id_a = NA_character_, reference_id_b = NA_character_,
                      decided = ifelse(is.na(d), NA_character_, decisions$action[d]), kind = "cross_family",
                      detail = sprintf("families %s vs %s", fa[xf], fb[xf]),
                      stringsAsFactors = FALSE)
    cfr <- cfr[!duplicated(.nl_pair_key(cfr$name_a, cfr$name_b)), , drop = FALSE]
    conflicts <- rbind(conflicts, cfr)
  }
  # an edge whose two names sit in different phyla or kingdoms (coordinator 12-30: COL's "Agarum fimbriatum" is a red
  # alga, the kelp's sources file it in Ochrophyta) is not followed either: listed as kind "cross_phylum", warned
  # about; a "lump" decision row links them
  pe <- which(e$followed & e$kind != "decision")
  xp <- .nl_cross_phylum(e$from[pe], e$to[pe], answers)
  hp <- pe[!is.na(xp)]
  if (length(hp)) {
    dp <- xp[!is.na(xp)]
    e$followed[hp] <- FALSE
    e$reason[hp] <- paste("cross-phylum:", dp)
    d <- match(.nl_pair_key(e$from[hp], e$to[hp]), dec_key)
    cpr <- data.frame(name_a = e$from[hp], name_b = e$to[hp], source = e$source[hp],
                      reference_id_a = NA_character_, reference_id_b = NA_character_,
                      decided = ifelse(is.na(d), NA_character_, decisions$action[d]), kind = "cross_phylum",
                      detail = dp, stringsAsFactors = FALSE)
    cpr <- cpr[!duplicated(.nl_pair_key(cpr$name_a, cpr$name_b)), , drop = FALSE]
    conflicts <- rbind(conflicts, cpr)
  }

  # ---- groups (all followed edges) and candidates (without decision lumps) ----
  fo <- e[e$followed, , drop = FALSE]
  nodes <- .nl_unique(c(asked, fo$from, fo$to))
  nk <- .nl_key(nodes)
  disp <- stats::setNames(nodes, nk)
  comp <- .nl_components(nk, .nl_key(fo$from), .nl_key(fo$to))
  # a cross-family edge whose names are joined anyway through another followed edge (e.g. NCBI links them in one
  # family while WoRMS's edge straddles two) is listed, but not warned about as "kept SEPARATE", which would be false
  for (kd in c("cross_family", "cross_phylum")) {
    cfi <- which(conflicts$kind == kd)
    if (!length(cfi)) next
    ga <- comp[match(.nl_key(conflicts$name_a[cfi]), nk)]
    gb <- comp[match(.nl_key(conflicts$name_b[cfi]), nk)]
    linked <- !is.na(ga) & !is.na(gb) & ga == gb & is.na(conflicts$decided[cfi])
    conflicts$detail[cfi[linked]] <- paste0(conflicts$detail[cfi[linked]], "; linked through another edge")
    und <- conflicts[cfi[is.na(conflicts$decided[cfi]) & !linked], , drop = FALSE]
    rownames(und) <- NULL
    if (nrow(und)) {
      warning(structure(class = c(paste0("taxaid_", kd, "_link"), "warning", "condition"), list(
        message = sprintf(paste0(
          "taxaid_name_links: %d name pair(s) linked by a source across two %s were kept SEPARATE: %s. ",
          "Add a decisions row (action = \"lump\") for a pair that is one taxon, or \"separate\" to record that it is not."),
          nrow(und), if (kd == "cross_family") "families" else "phyla or kingdoms",
          paste(utils::head(sprintf("%s / %s (%s; %s)", und$name_a, und$name_b, und$detail, und$source), 10L),
                collapse = "; ")),
        call = NULL, pairs = und)))
    }
  }
  nd <- fo[fo$kind != "decision", , drop = FALSE]
  cand <- .nl_components(nk, .nl_key(nd$from), .nl_key(nd$to))
  sz <- table(comp)
  big <- names(sz)[sz > max_group]
  if (length(big)) {
    mem <- vapply(big, function(g) paste(sort(nodes[comp == g]), collapse = " | "), character(1))
    .nl_stop("taxaid_name_links_group_too_large", sprintf(
      "taxaid_name_links: %d group(s) hold more than max_group = %d names, which usually means a bad edge: %s. Find the bad edge in $edges and add a decisions row (action = \"separate\"), or raise max_group if the group is right.",
      length(big), as.integer(max_group), paste(utils::head(mem, 3L), collapse = "; ")), data = mem)
  }
  sp <- decisions[decisions$action == "separate", , drop = FALSE]
  if (nrow(sp)) {
    ca <- comp[match(.nl_key(sp$name_a), nk)]
    cb <- comp[match(.nl_key(sp$name_b), nk)]
    bad <- which(!is.na(ca) & !is.na(cb) & ca == cb)
    if (length(bad)) {
      .nl_stop("taxaid_name_links_separate_violated", sprintf(
        "taxaid_name_links: %d \"separate\" decision(s) are still linked through other edges: %s. Add a \"separate\" row for the edge that joins them (see $edges).",
        length(bad), paste(sprintf("%s / %s", sp$name_a[bad], sp$name_b[bad]), collapse = "; ")), data = sp[bad, , drop = FALSE])
    }
  }
  chains <- character(0)
  for (cg in unique(cand)) {
    mem <- nk[cand == cg]
    ids <- lapply(mem, function(k) ref_ids[[k]])
    has <- which(lengths(ids) > 0L)
    if (length(has) < 2L) next
    hit <- FALSE
    for (i in has) for (j in has) if (i < j && !length(intersect(ids[[i]], ids[[j]]))) hit <- TRUE
    if (hit) chains <- c(chains, paste(sort(disp[mem]), collapse = " | "))
  }
  if (length(chains)) {
    .nl_stop("taxaid_name_links_conflict_chain", sprintf(
      "taxaid_name_links: %d group(s) join two taxa the reference authority holds as distinct, through other names: %s. Add a decisions row: \"separate\" for the wrong edge, or \"lump\" for the pair.",
      length(chains), paste(utils::head(chains, 3L), collapse = "; ")), data = chains)
  }

  # ---- labels, candidates, the tables ----
  fa_rows <- answers[answers$found & answers$match_type %in% .NL_MATCH_OK & answers$status %in% .NL_FOLLOW &
                       !is.na(answers$accepted_name), , drop = FALSE]
  # labels per component, each from the answers of its own names only (one pass over the answers)
  fqk <- .nl_key(fa_rows$query)
  mem_g <- split(nk, comp)
  mem_c <- split(nk, cand)
  rows_g <- split(seq_len(nrow(fa_rows)), comp[match(fqk, nk)])
  rows_c <- split(seq_len(nrow(fa_rows)), cand[match(fqk, nk)])
  glab <- lapply(stats::setNames(names(mem_g), names(mem_g)), function(g)
    .nl_label(mem_g[[g]], fa_rows[rows_g[[g]] %||% integer(0), , drop = FALSE], disp))
  clab <- lapply(stats::setNames(names(mem_c), names(mem_c)), function(g)
    .nl_label(mem_c[[g]], fa_rows[rows_c[[g]] %||% integer(0), , drop = FALSE], disp))
  k_of <- vapply(split(cand, comp), function(z) length(unique(z)), integer(1))
  rr <- answers[answers$role == "reference" & answers$found & answers$status %in% .NL_FOLLOW &
                  answers$match_type %in% .NL_MATCH_OK, , drop = FALSE]
  ri <- match(nk, .nl_key(rr$query))
  fam_any <- answers[answers$found & !is.na(answers$family), , drop = FALSE]
  fam <- unname(colfam[nk])
  fi <- match(nk, .nl_key(fam_any$query))
  fam[is.na(fam)] <- fam_any$family[fi][is.na(fam)]
  col_acc <- fa_rows[fa_rows$role == "col" & !is.na(fa_rows$accepted_author), , drop = FALSE]
  cak <- .nl_key(col_acc$accepted_name)
  split_of <- function(g) {
    mem <- nk[comp == g]
    d <- lump[.nl_key(lump$name_a) %in% mem | .nl_key(lump$name_b) %in% mem, , drop = FALSE]
    if (!nrow(d)) return(c(split = "even", reason = NA_character_))
    c(split = if (any(d$split == "own_records")) "own_records" else "even", reason = paste(unique(d$reason), collapse = "; "))
  }
  gsplit <- lapply(stats::setNames(unique(comp), unique(comp)), split_of)
  names_tbl <- data.frame(
    name = nodes,
    asked = nk %in% .nl_key(asked),
    group = vapply(comp, function(g) glab[[g]]$label, character(1), USE.NAMES = FALSE),
    group_label_source = vapply(comp, function(g) glab[[g]]$source, character(1), USE.NAMES = FALSE),
    group_col_key = vapply(comp, function(g) as.character(glab[[g]]$col_key), character(1), USE.NAMES = FALSE),
    candidate = vapply(cand, function(g) clab[[g]]$label, character(1), USE.NAMES = FALSE),
    k = unname(k_of[comp]),
    n_members = unname(as.integer(sz[comp])),
    reference_name = rr$accepted_name[ri],
    reference_id = rr$taxon_id[ri],
    family = fam,
    split = vapply(comp, function(g) unname(gsplit[[g]]["split"]), character(1), USE.NAMES = FALSE),
    split_reason = vapply(comp, function(g) unname(gsplit[[g]]["reason"]), character(1), USE.NAMES = FALSE),
    stringsAsFactors = FALSE
  )
  groups <- do.call(rbind, c(list(data.frame(
    group = character(0), label_source = character(0), col_key = character(0), n_members = integer(0),
    members = character(0), k = integer(0), candidates = character(0), col_accepted = character(0),
    split = character(0), split_reason = character(0), stringsAsFactors = FALSE)),
    lapply(unique(comp), function(g) {
      mem <- nk[comp == g]
      ca <- col_acc$accepted_name[cak %in% mem]
      ca <- sort(unique(ca))
      data.frame(group = glab[[g]]$label, label_source = glab[[g]]$source, col_key = as.character(glab[[g]]$col_key),
                 n_members = length(mem), members = paste(sort(disp[mem]), collapse = "|"), k = unname(k_of[g]),
                 candidates = paste(sort(unique(vapply(cand[comp == g], function(z) clab[[z]]$label, character(1)))), collapse = "|"),
                 col_accepted = if (length(ca)) paste(ca, collapse = "|") else NA_character_,
                 split = unname(gsplit[[g]]["split"]), split_reason = unname(gsplit[[g]]["reason"]),
                 stringsAsFactors = FALSE)
    })))
  rownames(groups) <- NULL

  # ---- report ----
  lg <- state$log
  sources <- do.call(rbind, c(list(data.frame(
    source = character(0), role = character(0), label = character(0), version = character(0), n_asked = integer(0),
    n_cached = integer(0), n_live = integer(0), n_failed = integer(0), state = character(0), note = character(0),
    oldest_retrieved = character(0), stringsAsFactors = FALSE)),
    lapply(lg, function(z) {
      st <- if (is.na(z$version)) "down" else if (isTRUE(z$from_pointer)) "cached (source unreachable)" else
        if (z$n_cached > 0L && z$n_live > 0L) "cached+live" else if (z$n_live > 0L) "live" else if (z$n_cached > 0L) "cached" else "no answers"
      data.frame(source = z$source, role = z$role, label = z$label, version = z$version, n_asked = as.integer(z$n_asked),
                 n_cached = as.integer(z$n_cached), n_live = as.integer(z$n_live), n_failed = as.integer(z$n_failed),
                 state = st, note = z$note, oldest_retrieved = as.character(z$oldest_retrieved %||% NA_character_),
                 stringsAsFactors = FALSE)
    })))
  rownames(sources) <- NULL
  used <- sources[(sources$n_cached + sources$n_live) > 0L, , drop = FALSE]
  tag <- function(st) paste0("[", sub(" \\(.*$", "", st), "]")
  head_txt <- if (!nrow(used)) "links: none" else if (identical(used$source, "col")) paste("links: COL only", tag(used$state)) else
    paste0("links: ", paste(sprintf("%s %s", used$label, tag(used$state)), collapse = " + "))
  miss <- sources[sources$n_failed > 0L, , drop = FALSE]
  links_line <- if (nrow(miss)) {
    paste0(head_txt, "; missing: ", paste(sprintf("%s (%d name%s)", miss$label, miss$n_failed, ifelse(miss$n_failed == 1L, "", "s")), collapse = ", "))
  } else head_txt
  nf <- answers[answers$found & !answers$status %in% .NL_FOLLOW, , drop = FALSE]
  st_tab <- if (nrow(nf)) as.data.frame(table(status = ifelse(is.na(nf$status), "NA", nf$status)), stringsAsFactors = FALSE) else
    data.frame(status = character(0), Freq = integer(0), stringsAsFactors = FALSE)
  names(st_tab) <- c("status", "n")
  st_tab$n <- as.integer(st_tab$n)
  ma <- groups[!is.na(groups$col_accepted) & grepl("|", groups$col_accepted, fixed = TRUE), c("group", "col_accepted"), drop = FALSE]
  rownames(ma) <- NULL
  if (isTRUE(verbose)) {
    message(sprintf("taxaid_name_links: %s. %d name(s) in %d group(s) of 2+ names; %d edge(s) followed, %d not; %d conflict(s) (%d reference, %d cross-family, %d cross-phylum; %d undecided; %d placeholder edge(s) not followed).",
                    links_line, sum(names_tbl$n_members > 1L), sum(groups$n_members > 1L), sum(e$followed), sum(!e$followed),
                    nrow(conflicts), sum(conflicts$kind == "reference"), sum(conflicts$kind == "cross_family"), sum(conflicts$kind == "cross_phylum"),
                    sum(is.na(conflicts$decided)), sum(grepl("^placeholder name", e$reason))))
  }
  out_cols <- c("from", "to", "source", "role", "source_version", "kind", "from_status", "match_type", "followed", "reason")
  edges <- e[, out_cols, drop = FALSE]
  rownames(edges) <- NULL
  structure(list(
    names = names_tbl, groups = groups, edges = edges, conflicts = conflicts, answers = answers, decisions = decisions,
    report = list(links_line = links_line, sources = sources, multi_accepted = ma, not_looked_up = not_looked_up,
                  triggers = triggers, statuses_not_followed = st_tab, reference_authority = reference_authority)
  ), class = c("taxaid_name_links", "list"))
}

#' @export
print.taxaid_name_links <- function(x, ...) {
  cat("<taxaid_name_links>", x$report$links_line, "\n")
  cat(sprintf("  %d name(s); %d group(s) of 2+ names; %d edge(s) followed; %d conflict(s)\n",
              nrow(x$names), sum(x$groups$n_members > 1L), sum(x$edges$followed), nrow(x$conflicts)))
  s <- x$report$sources
  s <- s[!is.na(s$oldest_retrieved), , drop = FALSE]
  if (nrow(s)) {
    cat(sprintf("  %s: version %s; oldest answer %s\n", s$label, s$version, s$oldest_retrieved), sep = "")
  }
  invisible(x)
}

# ---- using the groups ---------------------------------------------------------------------------------------------

#' The names table of a links object, or of a plain data frame (name + candidate and/or group)
#' @noRd
.nl_names_table <- function(links) {
  tbl <- if (inherits(links, "taxaid_name_links")) links$names else links
  if (!is.data.frame(tbl) || is.null(tbl[["name"]]) || (is.null(tbl[["candidate"]]) && is.null(tbl[["group"]]))) {
    .nl_stop("taxaid_name_links_bad_groups",
             "Name groups must be a taxaid_name_links() result or a data frame with `name` and `candidate` and/or `group`.")
  }
  tbl <- as.data.frame(tbl, stringsAsFactors = FALSE)
  if (is.null(tbl[["candidate"]])) tbl$candidate <- tbl[["group"]]
  if (is.null(tbl[["group"]])) tbl$group <- tbl[["candidate"]]
  k <- .nl_key(tbl[["name"]])
  lab <- paste(.nl_key(tbl[["candidate"]]), .nl_key(tbl[["group"]]), sep = "\r")
  two <- unique(k[duplicated(k) & !duplicated(paste(k, lab))])
  if (length(two)) {
    .nl_stop("taxaid_name_links_bad_groups", sprintf(
      "Name groups: %d name(s) carry two different labels (e.g. %s).", length(two), paste(utils::head(two, 3L), collapse = ", ")))
  }
  tbl[!duplicated(k), , drop = FALSE]
}

#' The label each name takes under a run's name groups
#'
#' Routes a name join through the groups of [taxaid_name_links()]: compare
#' `taxaid_name_label(a, links)` with `taxaid_name_label(b, links)` instead of
#' `a` with `b`. A name in no group comes back unchanged (`NA` stays `NA`),
#' so with no groups (`NULL` handled by the caller, or a 0-row table) a join
#' is exactly the plain name join.
#'
#' @param x Character vector of names.
#' @param links A [taxaid_name_links()] result, or a data frame with `name`
#'   and `candidate` and/or `group`.
#' @param level `"candidate"` (default): names that are one taxon to the
#'   references (synonyms) share a label, members of a decided lump keep their
#'   own; `"group"`: every name of a group shares its label (for pooling
#'   occurrences and counting a group once).
#' @return Character vector, one label per element of `x`.
#' @seealso [taxaid_name_links()], [taxaid_link_names()]
#' @export
taxaid_name_label <- function(x, links, level = c("candidate", "group")) {
  level <- match.arg(level)
  tbl <- .nl_names_table(links)
  out <- as.character(x)
  if (!length(out) || !nrow(tbl)) return(out)
  i <- match(.nl_key(out), .nl_key(tbl[["name"]]))
  hit <- !is.na(i) & !is.na(out)
  out[hit] <- as.character(tbl[[level]])[i[hit]]
  out
}

#' Relabel a table's names to their name groups
#'
#' For the occurrence pool, survey names and any table whose names should
#' meet the run's other tables: the name column takes its label
#' ([taxaid_name_label()]), the name as it arrived is kept in
#' `<name_col>_verbatim` (an existing one is kept), and the group label and
#' the reference authority's name and id are added, so every row can be traced.
#'
#' @param x Data frame.
#' @param links A [taxaid_name_links()] result (or a names table).
#' @param name_col Character. The name column. Default `"taxon_name"`.
#' @param level `"group"` (default: pool a group's rows under one label) or
#'   `"candidate"`.
#' @return `x` with `name_col` relabelled and `<name_col>_verbatim`,
#'   `name_group`, `reference_name` and `reference_id` added;
#'   `attr(, "name_links_relabelled")` counts the rows whose name changed.
#' @seealso [taxaid_name_links()], [taxaid_split_prior_mass()]
#' @export
taxaid_link_names <- function(x, links, name_col = "taxon_name", level = c("group", "candidate")) {
  level <- match.arg(level)
  if (!is.data.frame(x)) stop("`x` must be a data frame.", call. = FALSE)
  if (is.null(x[[name_col]])) stop(sprintf("`x` has no column `%s`.", name_col), call. = FALSE)
  tbl <- .nl_names_table(links)
  v <- as.character(x[[name_col]])
  lab <- taxaid_name_label(v, tbl, level)
  i <- match(.nl_key(v), .nl_key(tbl[["name"]]))
  vcol <- paste0(name_col, "_verbatim")
  if (is.null(x[[vcol]])) x[[vcol]] <- v
  x[[name_col]] <- lab
  x$name_group <- taxaid_name_label(v, tbl, "group")
  x$reference_name <- if (is.null(tbl[["reference_name"]])) rep(NA_character_, nrow(x)) else as.character(tbl[["reference_name"]])[i]
  x$reference_id <- if (is.null(tbl[["reference_id"]])) rep(NA_character_, nrow(x)) else as.character(tbl[["reference_id"]])[i]
  attr(x, "name_links_relabelled") <- sum(!is.na(v) & lab != v)
  x
}

#' Pool a group's prior mass and split it among the group's candidates
#'
#' Within each cell (`by`, e.g. site and habitat), the prior mass of every
#' name of a group is pooled. A group that is one taxon under several names
#' becomes one row under its label with the pooled mass. A group whose members
#' the references still separate (a decided lump, `k > 1`) gives each of its
#' `k` candidates `1/k` of the pooled mass (the default, `split = "even"`), or
#' a share proportional to `records_col` (`split = "own_records"` in the
#' decision row). Mass is conserved per group per cell. A candidate with no
#' row in a cell gets one, copied from the group's largest row (its `genus`
#' and `species` columns, where present, set from its label).
#'
#' \strong{Columns rewritten on a pooled or split row.} `name_col`,
#' `alpha_col`, `beta_col`, `genus`/`species` (created rows only), and, where
#' present, the provenance columns of TaxaExpect's kernel prior schema, so
#' they describe the row itself and not the row it was copied from:
#' `theta_mean` is set to the row's new share (`prior_mass`) and `theta_sd` to
#' the Beta standard deviation of its new `alpha`/`beta`; `effective_records`
#' and `records_col` are the group's counts in that cell, summed over its rows
#' and apportioned with the same weights as the mass (so they are conserved
#' per cell x group; `NA` when every member's count is `NA`). A candidate of a
#' decided lump therefore carries its share of the group's records, not
#' another candidate's. Every other column (`prior_branch`, `sampling_group`,
#' ...) is the template row's. A row passed through unchanged (a lone row of a
#' one-candidate group, or a row not pooled) keeps every column as it was.
#'
#' @param prior Data frame of priors, one row per name per cell, with Beta
#'   parameters (`alpha_col`, `beta_col`): the mass of a row is
#'   `alpha / (alpha + beta)`, a share, and each output row keeps its template
#'   row's `alpha + beta`.
#' @param links A [taxaid_name_links()] result (or a names table with
#'   `group`, `candidate` and optionally `split`).
#' @param name_col,by,alpha_col,beta_col Column names. `by` default
#'   `c("grid_id", "main_habitat")`.
#' @param records_col `NULL` or the column of record counts read by
#'   `split = "own_records"` (needed when any group uses it).
#' @return `prior` regrouped, with `name_group`, `name_group_k`,
#'   `name_split` (`NA` for a one-candidate group), `prior_mass_before` (the
#'   candidate's own rows' mass), `prior_mass` (after) and
#'   `<name_col>_verbatim` (its rows' names, `|`-joined);
#'   `attr(, "name_link_split")` lists every cell x group (`k`, rule, pooled
#'   mass). Stops (class `taxaid_name_links_mass_not_share`) where a pooled
#'   share reaches 1. A row whose `alpha`/`beta` give no share (`NA`, not
#'   finite, negative, or both 0), whose name is `NA` or blank, or whose cell
#'   has an `NA` in a `by` column is not pooled or split: it passes through
#'   unchanged (`prior_mass` `NA` where there is no share), as does every row
#'   of its group in that cell (`name_split = "not pooled: invalid
#'   alpha/beta"`, `"not pooled: NA name"` or `"not pooled: NA cell"`). In
#'   such a cell the invalid rows keep their verbatim names; each valid row is
#'   relabelled to its candidate label, as in every pooled cell, unless that
#'   would put two rows of the cell under one name (a valid synonym row beside
#'   the invalid row of its accepted name): then those rows keep their
#'   verbatim names, so a join at the candidate label finds the invalid row,
#'   whose prior is unknown, and never two rows. `<name_col>_verbatim` always
#'   holds the original name. The invalid rows are
#'   listed in `attr(, "invalid_prior_rows")` (`row`, `cause`, `name`) and
#'   counted by cause in a warning of class `taxaid_name_links_prior_not_pooled`.
#'   A tibble `prior` comes back as a tibble.
#' @seealso [taxaid_name_links()]
#' @export
taxaid_split_prior_mass <- function(prior, links, name_col = "taxon_name", by = c("grid_id", "main_habitat"),
                                    alpha_col = "alpha", beta_col = "beta", records_col = NULL) {
  if (!is.data.frame(prior)) stop("`prior` must be a data frame.", call. = FALSE)
  miss <- setdiff(c(name_col, by, alpha_col, beta_col, records_col), names(prior))
  if (length(miss)) stop(sprintf("`prior` is missing column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
  tbl <- .nl_names_table(links)
  vcol <- paste0(name_col, "_verbatim")
  empty_log <- data.frame(cell = character(0), group = character(0), k = integer(0), rule = character(0),
                          pooled = numeric(0), stringsAsFactors = FALSE)
  # worked on as a plain data frame (a tibble accepts a 0-row row where a data frame stops), returned in its own class
  was_tbl <- inherits(prior, "tbl_df")
  prior <- as.data.frame(prior, stringsAsFactors = FALSE)
  n <- nrow(prior)
  if (!n) {
    prior$name_group <- character(0)
    prior$name_group_k <- integer(0)
    prior$name_split <- character(0)
    prior$prior_mass_before <- numeric(0)
    prior$prior_mass <- numeric(0)
    if (is.null(prior[[vcol]])) prior[[vcol]] <- character(0)
    if (was_tbl) prior <- tibble::as_tibble(prior)
    attr(prior, "name_link_split") <- empty_log
    attr(prior, "invalid_prior_rows") <- data.frame(row = integer(0), cause = character(0), name = character(0),
                                                     stringsAsFactors = FALSE)
    return(prior)
  }
  a <- as.numeric(prior[[alpha_col]])
  b <- as.numeric(prior[[beta_col]])
  s <- a + b
  # rows whose Beta parameters give no share (NA, non-finite, negative, both 0) are never pooled or split: they pass
  # through unchanged, and so does every row of their group in that cell; counted by cause in a classed warning
  cause <- ifelse(is.na(a) | is.na(b), "NA",
                  ifelse(!is.finite(a) | !is.finite(b), "not finite",
                         ifelse(a < 0 | b < 0, "negative", ifelse(s <= 0, "both 0", NA_character_))))
  mass <- ifelse(is.na(cause), a / s, NA_real_)
  # a row with no name (its group key would be NA, shared by every unnamed row of the cell) or no cell (an NA in a
  # `by` column) is never pooled or split either: comparison r2 12-30 pooled CI's unnamed rows into one share of 1.2
  v <- as.character(prior[[name_col]])
  na_name <- is.na(v) | !nzchar(trimws(v))
  na_cell <- if (length(by)) Reduce(`|`, lapply(prior[by], is.na)) else rep(FALSE, n)
  cause[is.na(cause) & na_name] <- "NA name"
  cause[is.na(cause) & na_cell] <- "NA cell"
  invalid <- !is.na(cause)
  why <- ifelse(cause %in% c("NA name", "NA cell"), cause, "invalid alpha/beta")
  grp <- taxaid_name_label(v, tbl, "group")
  cnd <- taxaid_name_label(v, tbl, "candidate")
  gk <- .nl_key(grp)
  cell <- if (length(by)) do.call(paste, c(lapply(prior[by], as.character), sep = "\r")) else rep("", n)
  tk <- .nl_key(tbl[["group"]])
  cands_of <- lapply(split(as.character(tbl[["candidate"]]), tk), function(z) z[!duplicated(tolower(z))])
  sp_col <- if (is.null(tbl[["split"]])) rep(NA_character_, nrow(tbl)) else as.character(tbl[["split"]])
  split_of <- vapply(split(sp_col, tk), function(z) {
    z <- z[!is.na(z)]
    if (length(z)) z[1L] else "even"
  }, character(1))
  key <- paste(cell, gk, sep = "\n")
  n_key <- as.integer(table(key)[key])
  kk_row <- pmax(lengths(cands_of[gk]), 1L)
  # one row of a one-candidate group in its cell: kept as it is (vectorised; most rows of a prior). A cell x group
  # holding an invalid row is kept as it is too, every row under its own name ("not pooled: invalid alpha/beta")
  bad_key <- key %in% unique(key[invalid])
  simple <- (n_key == 1L & kk_row == 1L) | bad_key
  pass <- prior[simple, , drop = FALSE]
  # names in a not-pooled cell x group (review rc1 F6): an invalid row keeps its verbatim name (it has no share); a
  # valid row takes its candidate label, as it does in every pooled cell, unless that would put two rows of the cell
  # under one name (e.g. a valid synonym beside the invalid accepted-name row): those rows keep their verbatim names
  nm_out <- ifelse(bad_key & !invalid, cnd, v)
  nm_out[!bad_key] <- cnd[!bad_key]
  if (any(bad_key)) {
    ck <- paste(key, .nl_key(nm_out), sep = "\n")
    clash <- bad_key & !invalid & ck %in% ck[duplicated(ck) & bad_key]
    nm_out[clash] <- v[clash]
  }
  pass[[name_col]] <- nm_out[simple]
  pass$name_group <- grp[simple]
  pass$name_group_k <- ifelse(bad_key[simple], kk_row[simple], 1L)
  first_bad <- which(invalid)[!duplicated(key[invalid])]
  key_why <- stats::setNames(why[first_bad], key[first_bad]) # a plain named vector (absent name -> NA)
  pass$name_split <- ifelse(bad_key[simple], paste0("not pooled: ", unname(key_why[key[simple]])), NA_character_)
  pass$prior_mass_before <- mass[simple]
  pass$prior_mass <- mass[simple]
  if (is.null(prior[[vcol]])) pass[[vcol]] <- v[simple]
  pass_log <- data.frame(cell = cell[simple], group = grp[simple], k = pass$name_group_k,
                         rule = ifelse(bad_key[simple], "not pooled", NA_character_), pooled = mass[simple],
                         stringsAsFactors = FALSE)
  by_key <- split(which(!simple), key[!simple])
  by_key <- by_key[order(vapply(by_key, min, integer(1)))]
  pieces <- vector("list", length(by_key))
  log <- vector("list", length(by_key))
  first <- integer(0)
  for (j in seq_along(by_key)) {
    idx <- by_key[[j]]
    g <- gk[idx[1L]]
    cl <- cands_of[[g]]
    if (is.null(cl)) cl <- cnd[idx][!duplicated(.nl_key(cnd[idx]))]
    kk <- length(cl)
    rule <- if (kk > 1L) (if (is.na(split_of[g])) "even" else unname(split_of[g])) else NA_character_
    pooled <- sum(mass[idx])
    w <- rep(1 / kk, kk)
    if (identical(rule, "own_records")) {
      if (is.null(records_col)) {
        .nl_stop("taxaid_name_links_records_needed", sprintf(
          "taxaid_split_prior_mass: group \"%s\" splits by own_records; pass `records_col`.", grp[idx[1L]]))
      }
      rec <- vapply(cl, function(cc) sum(as.numeric(prior[[records_col]][idx][.nl_key(cnd[idx]) == .nl_key(cc)]), na.rm = TRUE), numeric(1))
      if (sum(rec) > 0) w <- unname(rec / sum(rec))
    }
    out_j <- vector("list", kk)
    for (m in seq_len(kk)) {
      own <- idx[.nl_key(cnd[idx]) == .nl_key(cl[m])]
      tmpl <- if (length(own)) own[which.max(mass[own])] else idx[which.max(mass[idx])]
      if (length(tmpl) != 1L || is.na(tmpl)) {
        .nl_stop("taxaid_name_links_internal", sprintf(
          "taxaid_split_prior_mass: no template row for candidate \"%s\" (internal; please report).", cl[m]))
      }
      mnew <- pooled * w[m]
      if (mnew >= 1) {
        .nl_stop("taxaid_name_links_mass_not_share", sprintf(
          "taxaid_split_prior_mass: the pooled prior mass of \"%s\" in one cell is %.3f, not a share (< 1); are %s/%s Beta parameters of a share?",
          cl[m], mnew, alpha_col, beta_col))
      }
      r <- prior[tmpl, , drop = FALSE]
      r[[name_col]] <- cl[m]
      r[[alpha_col]] <- mnew * s[tmpl]
      r[[beta_col]] <- (1 - mnew) * s[tmpl]
      if (!length(own)) {
        if (!is.null(r[["genus"]]) && grepl(" ", cl[m], fixed = TRUE)) r[["genus"]] <- sub(" .*$", "", cl[m])
        if (!is.null(r[["species"]])) r[["species"]] <- cl[m]
      }
      # provenance columns describe THIS row, not the template it was copied from (review rc1 F5): the share columns
      # of TaxaExpect's kernel schema follow the new alpha/beta; record counts are the group's in this cell, pooled
      # and apportioned with the same weights as the mass (so they are conserved per cell x group, as the mass is)
      sn <- s[tmpl]
      if (!is.null(r[["theta_mean"]])) r[["theta_mean"]] <- mnew
      if (!is.null(r[["theta_sd"]])) r[["theta_sd"]] <- sqrt(mnew * (1 - mnew) / (sn + 1))
      for (rc in unique(c("effective_records", records_col))) {
        if (is.null(r[[rc]])) next
        rv <- as.numeric(prior[[rc]][idx])
        r[[rc]] <- if (all(is.na(rv))) NA_real_ else sum(rv, na.rm = TRUE) * w[m]
      }
      r$name_group <- grp[idx[1L]]
      r$name_group_k <- kk
      r$name_split <- rule
      r$prior_mass_before <- sum(mass[own])
      r$prior_mass <- mnew
      vv <- if (is.null(prior[[vcol]])) v[own] else as.character(prior[[vcol]])[own]
      r[[vcol]] <- if (length(vv)) paste(sort(unique(vv)), collapse = "|") else NA_character_
      out_j[[m]] <- r
    }
    pieces[[j]] <- do.call(rbind, out_j)
    first <- c(first, rep(min(idx), nrow(pieces[[j]])))
    log[[j]] <- data.frame(cell = cell[idx[1L]], group = grp[idx[1L]], k = kk, rule = rule, pooled = pooled, stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, c(list(pass), pieces))
  # output in the order of each cell x group's first row in `prior`
  o <- order(c(which(simple), first), c(rep(0L, sum(simple)), sequence(vapply(pieces, nrow, integer(1)))))
  out <- out[o, , drop = FALSE]
  rownames(out) <- NULL
  if (was_tbl) out <- tibble::as_tibble(out)
  attr(out, "name_link_split") <- do.call(rbind, c(list(empty_log, pass_log), log))
  inv <- data.frame(row = which(invalid), cause = cause[invalid], name = v[invalid], stringsAsFactors = FALSE)
  attr(out, "invalid_prior_rows") <- inv
  if (nrow(inv)) {
    tab <- table(inv$cause)
    pooled_lost <- length(unique(key[bad_key])) - length(unique(key[bad_key & kk_row == 1L & n_key == 1L]))
    warning(structure(class = c("taxaid_name_links_prior_not_pooled", "warning", "condition"), list(
      message = sprintf(paste0(
        "taxaid_split_prior_mass: %d prior row(s) cannot be pooled (no share in `%s`/`%s`, no name, or an NA cell: %s); ",
        "they pass through unchanged, and %d cell x group(s) holding them were not pooled. See attr(, \"invalid_prior_rows\")."),
        nrow(inv), alpha_col, beta_col, paste(sprintf("%s %d", names(tab), as.integer(tab)), collapse = ", "), pooled_lost),
      call = NULL, rows = inv)))
  }
  out
}

#' Report names that may be one taxon split between references and occurrences
#'
#' Lists every name that has references but no occurrences in a family where
#' another name has occurrences but no references. This catches splits that no
#' link source records (option 3 of SPEC name_links r1). Report only: nothing
#' is linked. Needs no network.
#'
#' @param x Data frame, one row per name.
#' @param name_col,family_col,references_col,occurrences_col Column names:
#'   the name, its family, and logical columns (does the name have references
#'   / occurrences). Defaults `"name"`, `"family"`, `"has_references"`,
#'   `"has_occurrences"`.
#' @return A data frame: `family`, `name_with_references`,
#'   `names_with_occurrences_only` (`|`-joined), `n_occurrence_only`; a
#'   message with the count.
#' @seealso [taxaid_name_links()]
#' @export
taxaid_split_detector <- function(x, name_col = "name", family_col = "family", references_col = "has_references",
                                  occurrences_col = "has_occurrences") {
  if (!is.data.frame(x)) stop("`x` must be a data frame.", call. = FALSE)
  miss <- setdiff(c(name_col, family_col, references_col, occurrences_col), names(x))
  if (length(miss)) stop(sprintf("`x` is missing column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
  out <- data.frame(family = character(0), name_with_references = character(0), names_with_occurrences_only = character(0),
                    n_occurrence_only = integer(0), stringsAsFactors = FALSE)
  if (nrow(x)) {
    ref <- as.logical(x[[references_col]]) %in% TRUE
    occ <- as.logical(x[[occurrences_col]]) %in% TRUE
    fam <- as.character(x[[family_col]])
    nm <- as.character(x[[name_col]])
    ref_only <- ref & !occ
    occ_only <- occ & !ref
    rows <- list()
    for (f in unique(fam[ref_only & !is.na(fam)])) {
      oo <- sort(unique(nm[occ_only & !is.na(fam) & fam == f]))
      if (!length(oo)) next
      for (r in sort(unique(nm[ref_only & !is.na(fam) & fam == f]))) {
        rows[[length(rows) + 1L]] <- data.frame(family = f, name_with_references = r,
                                                names_with_occurrences_only = paste(oo, collapse = "|"),
                                                n_occurrence_only = length(oo), stringsAsFactors = FALSE)
      }
    }
    out <- do.call(rbind, c(list(out), rows))
  }
  rownames(out) <- NULL
  message(sprintf("taxaid_split_detector: %d referenced name(s) with no occurrences share a family with occurrence-only names (report only; nothing is linked).",
                  nrow(out)))
  out
}

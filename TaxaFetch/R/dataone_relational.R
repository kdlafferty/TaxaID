# dataone_relational.R -- S7 (spec §2.2): roles and join keys of a relational EML package, with no dataset-specific code.
# Evidence order: EML constraints (primaryKey/foreignKey, rare) > attribute definitions naming a table > value containment
# on the downloaded data, which must always hold (>= 0.95 of the observation's distinct key tuples found in the target,
# and the target unique on the key, or made unique by a partition column whose value is a token of the observation's
# entity name). Never "first match": a non-unique target with no partition stops and lists the duplicate keys.

.REL_RANKS <- c("kingdom", "phylum", "class", "order", "family", "genus", "species")
.REL_MIN_CONTAIN <- 0.95

#' One role per entity: "observation" (a quantity column), "location" (lat + lon), "code" (rank columns, a scientific
#' name or a taxonomic id), else "other". A quantity wins over coordinates (RCCA's fish file carries its own coordinates).
#' @noRd
.rel_role <- function(df, dwc_map) {
  m <- .map_columns_to_dwc(names(df), dwc_map)
  lc <- tolower(names(df))
  if (any(m %in% "individualCount") || any(grepl("^(count|abundance|n|number|density|percent_?cover|cover)$", lc))) return("observation")
  if (all(c("decimalLatitude", "decimalLongitude") %in% m)) return("location")
  if (sum(lc %in% .REL_RANKS) >= 2L || any(m %in% "scientificName") || any(grepl("taxonomic_?id|aphia|tsn$", lc))) return("code")
  "other"
}

#' Columns whose attribute definition names another table, and that table: "as defined in the X table", "refers to a specific
#' entry in the X", "defined in the ... look up table", "see list of codes". The named word is matched to an entity name.
#' @noRd
.rel_def_targets <- function(defs, entity_names, self) {
  rx <- c("as defined in the ([[:alnum:]_-]+) (?:look ?up )?table", "refers to a specific entry in the ([[:alnum:]_-]+)",
          "defined in the ([[:alnum:]_ -]+?) look ?up table", "see (?:the )?list of ([[:alnum:]_-]+)")
  others <- setdiff(entity_names, self)
  out <- lapply(seq_len(nrow(defs)), function(i) {
    d <- tolower(defs$definition[i] %||% "")
    for (r in rx) {
      m <- regmatches(d, regexec(r, d, perl = TRUE))[[1]]
      if (length(m) == 2L) {
        word <- trimws(m[2])
        hit <- others[grepl(word, tolower(others), fixed = TRUE)]
        if (length(hit) > 1L) hit <- hit[grepl("look ?up|table", tolower(hit))]
        if (length(hit) == 1L) return(data.frame(column = defs$column[i], target = hit, stringsAsFactors = FALSE))
      }
    }
    NULL
  })
  out <- do.call(rbind, out)
  if (is.null(out)) data.frame(column = character(0), target = character(0), stringsAsFactors = FALSE) else out
}

#' Share of the distinct non-missing key tuples of `x` (columns xc) found among the tuples of `y` (columns yc)
#' @noRd
.rel_containment <- function(x, xc, y, yc) {
  tx <- unique(do.call(paste, c(lapply(x[xc], function(v) trimws(as.character(v))), sep = "\r")))
  tx <- tx[!grepl("(^|\r)(NA)?(\r|$)", tx)]
  if (!length(tx)) return(0)
  ty <- unique(do.call(paste, c(lapply(y[yc], function(v) trimws(as.character(v))), sep = "\r")))
  mean(tx %in% ty)
}

#' The join key from an observation table to a target table, and the target restricted to its partition when one is needed.
#' allow_duplicate_target = TRUE (the LOCATION role only): a target not unique on the key, with no partition that makes it so,
#' is accepted as is; the caller collapses each key to its centroid (.rel_location_collapse). A code table must stay unique.
#' Returns list(obs_cols, target_cols, containment, partition = NULL | list(column, value), target, n_duplicate_keys).
#' @noRd
.rel_keys <- function(obs, obs_name, target, min_contain = .REL_MIN_CONTAIN, allow_duplicate_target = FALSE) {
  on <- names(obs); tn <- names(target)
  shared <- intersect(tolower(on), tolower(tn))
  pass <- Filter(function(s) .rel_containment(obs, on[tolower(on) == s][1], target, tn[tolower(tn) == s][1]) >= min_contain, shared)
  if (length(pass)) {
    oc <- vapply(pass, function(s) on[tolower(on) == s][1], ""); tc <- vapply(pass, function(s) tn[tolower(tn) == s][1], "")
  } else {
    # no shared name passes: the nominal pair with the highest containment (RCCA: obs Species vs lookup Name)
    nom <- function(df) names(df)[vapply(df, function(v) is.character(v) && any(grepl("[A-Za-z]", v)), logical(1))]
    best <- NULL; best_c <- 0
    for (a in nom(obs)) for (b in nom(target)) {
      cc <- .rel_containment(obs, a, target, b)
      if (cc > best_c) { best_c <- cc; best <- c(a, b) }
    }
    if (is.null(best) || best_c < min_contain) {
      stop(sprintf("relational join %s: no key column reaches %.2f containment (best %.2f). Supply `join_map`.",
                   obs_name, min_contain, best_c), call. = FALSE)
    }
    oc <- best[1]; tc <- best[2]
  }
  cont <- .rel_containment(obs, oc, target, tc)
  if (cont < min_contain) {
    stop(sprintf("relational join %s: the key (%s) is only %.2f contained in the target (needs %.2f). Supply `join_map`.",
                 obs_name, paste(oc, collapse = "+"), cont, min_contain), call. = FALSE)
  }
  key <- function(df) do.call(paste, c(lapply(df[tc], function(v) trimws(as.character(v))), sep = "\r"))
  partition <- NULL
  if (anyDuplicated(key(target))) {
    tokens <- unique(strsplit(tolower(obs_name), "[^a-z0-9]+")[[1]]); tokens <- tokens[nzchar(tokens)]
    for (pc in setdiff(names(target), tc)) {
      v <- as.character(target[[pc]]); vals <- unique(v[!is.na(v) & tolower(v) %in% tokens])
      if (length(vals) == 1L) {
        sub <- target[!is.na(v) & v == vals, , drop = FALSE]
        if (!anyDuplicated(key(sub)) && .rel_containment(obs, oc, sub, tc) >= min_contain) {
          partition <- list(column = pc, value = vals); target <- sub; break
        }
      }
    }
    if (is.null(partition) && isTRUE(allow_duplicate_target)) {
      n_dup <- length(unique(key(target)[duplicated(key(target))]))
      return(list(obs_cols = unname(oc), target_cols = unname(tc), containment = cont, partition = NULL, target = target,
                  n_duplicate_keys = n_dup))
    }
    if (is.null(partition)) {
      d <- unique(key(target)[duplicated(key(target))])
      stop(sprintf("relational join %s: the target is not unique on %s and no partition column matches the entity name (duplicate keys: %s). Supply `join_map`.",
                   obs_name, paste(tc, collapse = "+"), paste(utils::head(gsub("\r", "/", d), 5L), collapse = ", ")), call. = FALSE)
    }
  }
  list(obs_cols = unname(oc), target_cols = unname(tc), containment = cont, partition = partition, target = target,
       n_duplicate_keys = 0L)
}

#' Validate a user-supplied join_map against the real tables (S7 §2.2): every named entity, every `by` column on both sides,
#' a partition column and value, and every event_key column must exist; a mismatch stops and names it. Returns the
#' normalised map: observation, location/code = list(entity, obs_cols, target_cols, partition), event_key.
#' @noRd
.rel_check_join_map <- function(jm, tables) {
  if (!is.list(jm) || is.null(jm$observation)) stop("join_map: `observation` (an entity name) is required.", call. = FALSE)
  ents <- names(tables)
  need_ent <- function(e, what) if (!e %in% ents) stop(sprintf("join_map: %s entity \"%s\" is not in the package (entities: %s).",
                                                               what, e, paste(ents, collapse = "; ")), call. = FALSE)
  need_ent(jm$observation, "observation")
  obs <- tables[[jm$observation]]
  part <- function(p, what) {
    if (is.null(p$entity)) return(NULL)
    need_ent(p$entity, what); tgt <- tables[[p$entity]]
    by <- p$by; if (is.null(names(by))) names(by) <- by
    miss_o <- setdiff(names(by), names(obs)); miss_t <- setdiff(unname(by), names(tgt))
    if (length(miss_o)) stop(sprintf("join_map$%s$by: observation column(s) not found: %s.", what, paste(miss_o, collapse = ", ")), call. = FALSE)
    if (length(miss_t)) stop(sprintf("join_map$%s$by: %s column(s) not found: %s.", what, p$entity, paste(miss_t, collapse = ", ")), call. = FALSE)
    pt <- p$partition
    if (!is.null(pt)) {
      if (!pt$column %in% names(tgt)) stop(sprintf("join_map$%s$partition: column \"%s\" not in %s.", what, pt$column, p$entity), call. = FALSE)
      if (!pt$value %in% tgt[[pt$column]]) stop(sprintf("join_map$%s$partition: value \"%s\" not found in %s$%s.", what, pt$value,
                                                         p$entity, pt$column), call. = FALSE)
    }
    list(entity = p$entity, obs_cols = names(by), target_cols = unname(by), partition = pt)
  }
  ek <- jm$event_key
  if (!is.null(ek) && length(setdiff(ek, names(obs)))) {
    stop(sprintf("join_map$event_key: column(s) not in the observation table: %s.", paste(setdiff(ek, names(obs)), collapse = ", ")), call. = FALSE)
  }
  list(observation = jm$observation, location = part(jm$location, "location"), code = part(jm$code, "code"), event_key = ek)
}

#' A location table not unique on its key: each key collapses to the centroid of its coordinates; the maximum distance (km)
#' of any original point from its key's centroid is recorded (S7 §2.2). A centroid can merge distinct places, so keys whose
#' points spread more than .REL_SPREAD_WARN_KM (1 km, fixed) give ONE classed message (taxaid_dataone_location_spread)
#' naming how many keys exceed it and the worst key. Returns list(table, n_keys_collapsed, max_spread_km, n_keys_over_1km).
#' @noRd
.rel_location_collapse <- function(loc, key_cols, lat, lon) {
  k <- do.call(paste, c(lapply(loc[key_cols], as.character), sep = "\r"))
  la <- suppressWarnings(as.numeric(loc[[lat]])); lo <- suppressWarnings(as.numeric(loc[[lon]]))
  dup_keys <- unique(k[duplicated(k)])
  if (!length(dup_keys)) return(list(table = loc, n_keys_collapsed = 0L, max_spread_km = 0, n_keys_over_1km = 0L))
  first <- !duplicated(k)
  out <- loc[first, , drop = FALSE]
  cla <- tapply(la, k, mean, na.rm = TRUE); clo <- tapply(lo, k, mean, na.rm = TRUE)
  out[[lat]] <- as.character(cla[k[first]]); out[[lon]] <- as.character(clo[k[first]])
  hav <- function(a1, o1, a2, o2) { r <- pi / 180; d <- sin((a2 - a1) * r / 2)^2 + cos(a1 * r) * cos(a2 * r) * sin((o2 - o1) * r / 2)^2
    2 * 6371 * asin(pmin(1, sqrt(d))) }
  spread <- hav(la, lo, cla[k], clo[k])
  per_key <- tapply(spread, k, max, na.rm = TRUE)[dup_keys]
  over <- per_key[per_key > .REL_SPREAD_WARN_KM]
  if (length(over)) {
    worst <- names(over)[which.max(over)]
    message(structure(class = c("taxaid_dataone_location_spread", "message", "condition"), list(
      message = sprintf(paste0("relational location table: %d key(s) collapse points more than %g km apart to one centroid ",
                               "(worst: %s, %.1f km). They may be distinct places; supply `join_map` to key them apart."),
                        length(over), .REL_SPREAD_WARN_KM, gsub("\r", "/", worst), max(over)), call = NULL)))
  }
  rownames(out) <- NULL
  list(table = out, n_keys_collapsed = length(dup_keys), max_spread_km = max(per_key, na.rm = TRUE), n_keys_over_1km = length(over))
}

#' Spread above which a collapsed location key is reported (km), see .rel_location_collapse()
#' @noRd
.REL_SPREAD_WARN_KM <- 1

# ---- S7 §2.3: Darwin Core from a relational package --------------------------------------------------------------------
.REL_LIFE_STAGE <- c(YOY = "young-of-year", EGG = "egg")

#' The Darwin Core taxon of each code-table row: scientificName = the lowest single rank that is not "spp"/NA (a rank whose
#' value repeats the rank above it -- PISCO puts the family in the Genus column -- is skipped); a multi-species code
#' ("a,b" or ids "1/2") becomes its genus with identificationQualifier "species group" and the definition in
#' verbatimIdentification; scientificNameID only for one numeric WoRMS id; life-stage tokens in the code (YOY, EGG);
#' `empty` = no taxonomy at all (every rank and the id NA: an empty-sample code). Same code with different ids, or one id
#' under two names: the name wins, the id is dropped, the case is listed in attr "id_conflicts".
#' @noRd
.rel_code_taxa <- function(code, key_cols) {
  lc <- tolower(names(code))
  col <- function(rx) { i <- grep(rx, lc, perl = TRUE)[1]; if (is.na(i)) NULL else names(code)[i] }
  val <- function(cn) { if (is.null(cn)) return(rep(NA_character_, nrow(code))); v <- trimws(as.character(code[[cn]]))
    v[!is.na(v) & (!nzchar(v) | toupper(v) == "NA")] <- NA_character_; v }
  rk <- lapply(stats::setNames(.REL_RANKS, .REL_RANKS), function(r) val(col(paste0("^", r, "$"))))
  def <- val(col("species_definition|^definition$|scientific_?name")); tid <- val(col("taxonomic_?id|aphia"))
  src <- val(col("taxonomic_?source|^source$")); codev <- as.character(code[[utils::tail(key_cols, 1L)]])
  sp <- rk$species
  multi <- (!is.na(sp) & grepl("[,/]", sp)) | (!is.na(tid) & grepl("[,/]", tid))
  spp <- !is.na(sp) & tolower(sp) %in% c("spp", "spp.", "sp", "sp.")
  name <- rank <- rep(NA_character_, nrow(code))
  is_sp <- !is.na(sp) & !multi & !spp & !is.na(rk$genus)
  name[is_sp] <- ifelse(startsWith(sp[is_sp], rk$genus[is_sp]), sp[is_sp], paste(rk$genus[is_sp], sp[is_sp])); rank[is_sp] <- "species"
  up <- rev(.REL_RANKS[-length(.REL_RANKS)])   # genus, family, ..., kingdom
  for (i in which(!is_sp)) {
    for (j in seq_along(up)) {
      v <- rk[[up[j]]][i]; above <- if (j < length(up)) rk[[up[j + 1L]]][i] else NA_character_
      if (!is.na(v) && (is.na(above) || v != above)) { name[i] <- v; rank[i] <- up[j]; break }
    }
  }
  one_id <- !is.na(tid) & grepl("^[0-9]+$", tid) & !multi & !is.na(src) & grepl("worms", tolower(src))
  sid <- ifelse(one_id, paste0("urn:lsid:marinespecies.org:taxname:", tid), NA_character_)
  life <- rep(NA_character_, nrow(code))
  for (tk in names(.REL_LIFE_STAGE)) life[is.na(life) & grepl(tk, toupper(codev), fixed = TRUE)] <- .REL_LIFE_STAGE[[tk]]
  empty <- vapply(seq_len(nrow(code)), function(i) all(vapply(rk, function(r) is.na(r[i]), logical(1))) && is.na(tid[i]), logical(1))
  out <- data.frame(code[key_cols], scientificName = name, taxonRank = rank, scientificNameID = sid,
                    identificationQualifier = ifelse(multi, "species group", NA_character_),
                    verbatimIdentification = ifelse(multi, def, NA_character_), lifeStage = life, empty = empty,
                    stringsAsFactors = FALSE, check.names = FALSE)
  # id conflicts: one code -> 2+ ids, or one id -> 2+ names: the name wins, the id is dropped
  conf <- NULL
  by_code <- tapply(out$scientificNameID, codev, function(x) length(unique(stats::na.omit(x))))
  by_id <- tapply(out$scientificName, out$scientificNameID, function(x) length(unique(stats::na.omit(x))))
  bad_code <- names(by_code)[by_code > 1L]; bad_id <- names(by_id)[by_id > 1L]
  drop <- codev %in% bad_code | out$scientificNameID %in% bad_id
  if (any(drop)) {
    conf <- unique(data.frame(code = codev[drop], scientificName = out$scientificName[drop], dropped_id = out$scientificNameID[drop],
                              stringsAsFactors = FALSE))
    out$scientificNameID[drop] <- NA_character_
  }
  attr(out, "id_conflicts") <- conf
  out
}

#' Occurrences in Darwin Core from an observation table joined to its code and location tables (keys from .rel_keys() or a
#' join_map). Per-size rows of one event x taxon are SUMMED before the status is set: sum > 0 present (individualCount, or
#' organismQuantity when the quantity definition does not mention individuals), 0 absent, NA or a missing-value code NA
#' (never present). Empty-sample codes go to the report's empty_events (effort, nothing seen); unresolved codes and
#' unlocated rows are left out and counted. Returns a tibble with attr "relational_report".
#' @noRd
.rel_to_dwc <- function(obs, code, loc, code_key, loc_key, pid, qty_col, qty_definition, event_key = NULL,
                        missing_value_codes = character(0), dwc_map = .default_dwc_map) {
  k <- function(df, cols) do.call(paste, c(lapply(df[cols], function(v) trimws(as.character(v))), sep = "\r"))
  n_in <- nrow(obs)
  ct <- .rel_code_taxa(code, code_key$target_cols)
  code_col <- utils::tail(setdiff(code_key$obs_cols, loc_key$obs_cols), 1L)
  if (!length(code_col)) code_col <- utils::tail(code_key$obs_cols, 1L)
  ci <- match(k(obs, code_key$obs_cols), k(ct, code_key$target_cols))
  unres <- if (any(is.na(ci))) { u <- table(as.character(obs[[code_col]][is.na(ci)]))
    data.frame(code = names(u), n_rows = as.integer(u), stringsAsFactors = FALSE) } else data.frame(code = character(0), n_rows = integer(0))
  lm <- .map_columns_to_dwc(names(loc), dwc_map)
  lat <- names(lm)[which(lm == "decimalLatitude")[1]]; lon <- names(lm)[which(lm == "decimalLongitude")[1]]
  coll <- .rel_location_collapse(loc, loc_key$target_cols, lat, lon)
  li <- match(k(obs, loc_key$obs_cols), k(coll$table, loc_key$target_cols))
  la <- suppressWarnings(as.numeric(coll$table[[lat]][li])); lo <- suppressWarnings(as.numeric(coll$table[[lon]][li]))
  unloc_rows <- !is.na(ci) & (is.na(li) | is.na(la) | is.na(lo))
  unlocated <- if (any(unloc_rows)) { u <- table(k(obs[unloc_rows, , drop = FALSE], loc_key$obs_cols))
    data.frame(location_key = gsub("\r", "/", names(u)), n_rows = as.integer(u), stringsAsFactors = FALSE)
  } else data.frame(location_key = character(0), n_rows = integer(0))
  keep <- !is.na(ci) & !unloc_rows
  o <- obs[keep, , drop = FALSE]; t <- ct[ci[keep], , drop = FALSE]; la <- la[keep]; lo <- lo[keep]
  lcn <- tolower(names(o))
  if (is.null(event_key)) {
    date_cols <- names(o)[lcn %in% c("year", "month", "day", "date", "eventdate", "survey_date", "sample_date")]
    rep_cols <- names(o)[grepl("^(transect|quad(rat)?|plot|replicate|rep|zone|level|station|side)$", lcn)]
    event_key <- unique(c(loc_key$obs_cols, date_cols, rep_cols))
  }
  ev <- paste0(pid, ":", do.call(paste, c(lapply(o[event_key], as.character), sep = "_")))
  ymd <- intersect(c("year", "month", "day"), lcn)
  edate <- if (length(ymd) == 3L) {
    y <- as.integer(o[[names(o)[lcn == "year"]]]); m <- as.integer(o[[names(o)[lcn == "month"]]]); d <- as.integer(o[[names(o)[lcn == "day"]]])
    ifelse(is.na(y) | is.na(m) | is.na(d), NA_character_, sprintf("%04d-%02d-%02d", y, m, d))
  } else rep(NA_character_, nrow(o))
  qr <- as.character(o[[qty_col]]); q <- suppressWarnings(as.numeric(qr)); q[qr %in% missing_value_codes] <- NA_real_
  emp <- t$empty
  empty_events <- unique(data.frame(eventID = ev[emp & (is.na(q) | q == 0)], eventDate = edate[emp & (is.na(q) | q == 0)],
                                    decimalLatitude = la[emp & (is.na(q) | q == 0)], decimalLongitude = lo[emp & (is.na(q) | q == 0)],
                                    stringsAsFactors = FALSE))
  n_nontaxon <- sum(emp & !is.na(q) & q > 0)
  sel <- !emp
  g <- paste(ev[sel], t$scientificName[sel], t$lifeStage[sel], sep = "\r")
  first <- !duplicated(g)
  # as.vector: tapply returns a 1-d array, whose dim would ride into occurrenceStatus through ifelse()
  tot <- as.vector(tapply(q[sel], g, function(x) if (anyNA(x)) NA_real_ else sum(x))[g[first]])
  tt <- t[sel, , drop = FALSE][first, , drop = FALSE]
  indiv <- grepl("individual", qty_definition %||% "", ignore.case = TRUE)
  out <- tibble::tibble(
    datasetID = pid, eventID = ev[sel][first], eventDate = edate[sel][first],
    decimalLatitude = la[sel][first], decimalLongitude = lo[sel][first],
    scientificName = tt$scientificName, taxonRank = tt$taxonRank, scientificNameID = tt$scientificNameID,
    identificationQualifier = tt$identificationQualifier, verbatimIdentification = tt$verbatimIdentification, lifeStage = tt$lifeStage,
    occurrenceStatus = ifelse(is.na(tot), NA_character_, ifelse(tot > 0, "present", "absent")),
    individualCount = if (indiv) unname(tot) else NA_real_,
    organismQuantity = if (indiv) NA_real_ else unname(tot),
    organismQuantityType = if (indiv) NA_character_ else trimws(qty_definition))
  attr(out, "relational_report") <- list(event_key = event_key, n_rows_in = n_in, n_rows_out = nrow(out), unresolved_codes = unres,
    unlocated = unlocated, empty_events = empty_events, n_nontaxon_dropped = n_nontaxon, id_conflicts = attr(ct, "id_conflicts"),
    location = coll[c("n_keys_collapsed", "max_spread_km", "n_keys_over_1km")])
  out
}

# ---- S7 §2.4/§5: the package-level path (relational = TRUE) and the dry run -----------------------------------------
#' The DataONE id of an entity whose data URL is a CN resolve URL, else NA
#' @noRd
.rel_entity_pid <- function(url) {
  if (is.na(url) || !grepl("cn.dataone.org/cn/v2/resolve/", url, fixed = TRUE)) return(NA_character_)
  utils::URLdecode(sub(".*/cn/v2/resolve/", "", url))
}

#' Every table entity of a package (an entity with an attributeList and a data URL), all columns as character so keys
#' compare exactly. With cache_dir, each table is read once per data URL (an .rds named after the URL).
#' Returns a named list by entity name; a table that cannot be read is left out with a message.
#' @noRd
.rel_read_tables <- function(meta, timeout = 120L, cache_dir = NULL, entity_names = NULL) {
  out <- list()
  for (ent in meta$entities) {
    if (is.null(ent$attributes) || !nrow(ent$attributes) || is.na(ent$data_url)) next
    if (!is.null(entity_names) && !ent$entity_name %in% entity_names) next
    cf <- if (!is.null(cache_dir)) file.path(cache_dir, paste0(gsub("[^A-Za-z0-9._-]+", "_", ent$data_url), ".rds")) else NULL
    too_large <- FALSE
    df <- if (!is.null(cf) && file.exists(cf)) readRDS(cf) else {
      d <- withCallingHandlers(.download_data_table(ent$data_url, timeout = timeout, col_types = readr::cols(.default = readr::col_character()),
                                                    entity = ent$entity_name),
                               taxaid_dataone_table_too_large = function(w) too_large <<- TRUE)
      if (!is.null(d)) { d <- as.data.frame(d, stringsAsFactors = FALSE); if (!is.null(cf)) saveRDS(d, cf) }
      d
    }
    if (is.null(df)) {
      message("  relational: table not read, left out: ", ent$entity_name, if (too_large) " (larger than the download cap)" else "")
      next
    }
    out[[ent$entity_name]] <- df
  }
  out
}

#' Roles and keys for each observation table: a join_map (validated) or detection (.rel_role + .rel_keys, the candidate
#' with the highest containment; a candidate that fails is recorded with its error). Returns list(roles, joins), joins
#' a list by observation entity of list(location, code, event_key, problems).
#' @noRd
.rel_detect <- function(tables, dwc_map, join_map = NULL, observation_entities = NULL, roles = NULL) {
  roles <- if (is.null(roles)) vapply(tables, .rel_role, character(1), dwc_map = dwc_map) else roles[names(tables)]
  if (!is.null(join_map)) {
    v <- .rel_check_join_map(join_map, tables)
    one <- function(p) if (is.null(p)) NULL else {
      tgt <- tables[[p$entity]]
      if (!is.null(p$partition)) tgt <- tgt[!is.na(tgt[[p$partition$column]]) & tgt[[p$partition$column]] == p$partition$value, , drop = FALSE]
      list(entity = p$entity, obs_cols = p$obs_cols, target_cols = p$target_cols,
           containment = .rel_containment(tables[[v$observation]], p$obs_cols, tgt, p$target_cols), partition = p$partition, target = tgt)
    }
    j <- list(list(location = one(v$location), code = one(v$code), event_key = v$event_key, problems = character(0)))
    names(j) <- v$observation
    return(list(roles = roles, joins = j))
  }
  obs_names <- observation_entities %||% names(roles)[roles == "observation"]
  miss <- setdiff(obs_names, names(tables))
  if (length(miss)) stop(sprintf("observation_entities not among the package's tables: %s (tables: %s).",
                                 paste(miss, collapse = "; "), paste(names(tables), collapse = "; ")), call. = FALSE)
  pick <- function(o, role) {
    best <- NULL; probs <- character(0)
    for (tn in names(roles)[roles == role]) {
      k <- tryCatch(.rel_keys(tables[[o]], o, tables[[tn]], allow_duplicate_target = identical(role, "location")),
                    error = function(e) { probs <<- c(probs, conditionMessage(e)); NULL })
      if (!is.null(k) && (is.null(best) || k$containment > best$containment)) best <- c(list(entity = tn), k)
    }
    list(best = best, problems = probs)
  }
  joins <- lapply(stats::setNames(obs_names, obs_names), function(o) {
    l <- pick(o, "location"); cd <- pick(o, "code")
    list(location = l$best, code = cd$best, event_key = NULL, problems = c(l$problems, cd$problems))
  })
  list(roles = roles, joins = joins)
}

#' One package, relational = TRUE: tables -> roles/keys -> Darwin Core per observation table, inside bbox. Missing keys
#' stop with the evidence and a pointer to describe_dataone_package()/join_map (caught per dataset by the caller).
#' @noRd
.process_one_relational <- function(id, bbox, dwc_map, verbose, timeout, join_map, observation_entities, cache_dir) {
  meta <- .parse_eml_metadata(id)
  if (is.null(meta)) stop("relational: EML could not be read.", call. = FALSE)
  # read only the tables this fetch needs (S7 fix, 12-16: PISCO's other observation tables are 60 MB more): the observation
  # tables asked for (all, when observation_entities and join_map are NULL) and the location and code tables, roles from EML
  er <- .rel_roles_from_eml(meta, dwc_map)
  need <- if (!is.null(join_map)) unique(c(join_map$observation, join_map$location$entity, join_map$code$entity)) else
    unique(c(observation_entities %||% names(er)[er == "observation"], names(er)[er %in% c("location", "code")]))
  tables <- .rel_read_tables(meta, timeout = timeout, cache_dir = cache_dir, entity_names = need)
  det <- .rel_detect(tables, dwc_map, join_map, observation_entities)
  ents <- stats::setNames(meta$entities, vapply(meta$entities, function(e) e$entity_name %||% NA_character_, character(1)))
  outs <- list(); reps <- list()
  for (o in names(det$joins)) {
    j <- det$joins[[o]]
    if (is.null(j$location) || is.null(j$code)) {
      stop(sprintf("relational %s: no %s table joins (%s). See describe_dataone_package(\"%s\") and supply `join_map`.", o,
                   paste(c("location", "code")[c(is.null(j$location), is.null(j$code))], collapse = " or "),
                   if (length(j$problems)) paste(j$problems, collapse = " | ") else "no candidate table", id), call. = FALSE)
    }
    obs <- tables[[o]]
    m <- .map_columns_to_dwc(names(obs), dwc_map); lc <- tolower(names(obs))
    qc <- c(names(obs)[m %in% "individualCount"], names(obs)[grepl("^(count|abundance|n|number|density|percent_?cover|cover)$", lc)])[1]
    if (is.na(qc)) stop(sprintf("relational %s: no quantity column.", o), call. = FALSE)
    at <- ents[[o]]$attributes
    qdef <- if (!is.null(at) && qc %in% at$attributeName) at$attributeDefinition[match(qc, at$attributeName)] else NA_character_
    epid <- .rel_entity_pid(ents[[o]]$data_url); if (is.na(epid)) epid <- id
    if (verbose) message(sprintf("  relational: %s (quantity '%s') -> location %s [%s], code %s [%s]", o, qc, j$location$entity,
                                 paste(j$location$obs_cols, collapse = "+"), j$code$entity, paste(j$code$obs_cols, collapse = "+")))
    d <- .rel_to_dwc(obs, code = j$code$target, loc = j$location$target,
                     code_key = j$code[c("obs_cols", "target_cols")], loc_key = j$location[c("obs_cols", "target_cols")],
                     pid = epid, qty_col = qc, qty_definition = qdef, event_key = j$event_key, dwc_map = dwc_map)
    rep <- attr(d, "relational_report")
    inb <- !is.na(d$decimalLatitude) & d$decimalLatitude >= bbox$south & d$decimalLatitude <= bbox$north &
      d$decimalLongitude >= bbox$west & d$decimalLongitude <= bbox$east
    rep$n_outside_bbox <- sum(!inb)
    d <- d[inb, , drop = FALSE]
    n <- nrow(d)   # rep(): a 0-row tibble refuses a length-1 assignment
    d$datasetID <- rep(id, n); d$datasetName <- rep(meta$title %||% NA_character_, n); d$basisOfRecord <- rep("HumanObservation", n)
    rep$roles <- det$roles
    rep$keys <- lapply(j[c("location", "code")], function(x) x[c("entity", "obs_cols", "target_cols", "containment", "partition")])
    outs[[o]] <- d; reps[[o]] <- rep
  }
  res <- dplyr::bind_rows(outs)
  attr(res, "relational_report") <- reps
  res
}

#' describe_dataone_package(): how a location table not unique on its join key will be collapsed at fetch time (NA otherwise)
#' @noRd
.rel_collapse_note <- function(k, role) {
  if (!identical(role, "location") || is.null(k) || !isTRUE(k$n_duplicate_keys > 0L)) return(NA_character_)
  m <- .map_columns_to_dwc(names(k$target), .default_dwc_map)
  lat <- names(m)[which(m == "decimalLatitude")[1]]; lon <- names(m)[which(m == "decimalLongitude")[1]]
  cl <- suppressMessages(.rel_location_collapse(k$target, k$target_cols, lat, lon))
  sprintf("not unique on %s: %d key(s) -> centroid at fetch (max spread %.2f km; %d over %g km)", paste(k$target_cols, collapse = "+"),
          cl$n_keys_collapsed, cl$max_spread_km, cl$n_keys_over_1km, .REL_SPREAD_WARN_KM)
}

#' Bytes read from the head of an observation table by describe_dataone_package() (1 MB; fixed)
#' @noRd
.REL_HEAD_BYTES <- 1024^2

#' The role of each table entity from its EML attribute names alone (no download)
#' @noRd
.rel_roles_from_eml <- function(meta, dwc_map) {
  ents <- Filter(function(e) !is.null(e$attributes) && nrow(e$attributes) > 0L, meta$entities)
  stats::setNames(vapply(ents, function(e) {
    nm <- e$attributes$attributeName; nm <- nm[!is.na(nm)]
    .rel_role(as.data.frame(stats::setNames(rep(list(character(0)), length(nm)), nm), check.names = FALSE), dwc_map)
  }, character(1)), vapply(ents, function(e) e$entity_name, character(1)))
}

#' The first `max_bytes` of a table (HTTP Range through .d1_get, same trusted-host rule as a full download), cut to whole
#' lines and read as character. complete = the whole table was read (a 200 under the cap, or a 206 covering the
#' Content-Range total). Returns list(df, n_rows, complete) or NULL.
#' @noRd
.rel_read_head <- function(data_url, max_bytes = .REL_HEAD_BYTES, timeout = 120L) {
  cands <- .d1_data_urls(data_url)
  cands <- cands[vapply(cands, .is_trusted_d1_url, logical(1))]
  for (u in cands) {
    r <- .d1_get(u, timeout = timeout, range = max_bytes)
    if (is.null(r) || !r$status %in% c(200L, 206L) || !nzchar(r$body)) next
    nb <- nchar(r$body, type = "bytes")
    complete <- if (r$status == 200L) !isTRUE(r$truncated) else isTRUE(!is.na(r$total) && nb >= r$total)
    txt <- if (complete) r$body else substr(r$body, 1L, regexpr("\n[^\n]*$", r$body))   # whole lines only
    if (!grepl("\n", txt)) next
    first <- sub("\n.*", "", txt)
    delim <- if (lengths(regmatches(first, gregexpr("\t", first))) > lengths(regmatches(first, gregexpr(",", first)))) "\t" else ","
    df <- tryCatch(as.data.frame(readr::read_delim(I(txt), delim = delim, col_types = readr::cols(.default = readr::col_character()),
                                                   show_col_types = FALSE, name_repair = "minimal"), stringsAsFactors = FALSE),
                   error = function(e) NULL)
    if (!is.null(df)) return(list(df = df, n_rows = nrow(df), complete = complete))
  }
  NULL
}

#' Describe a DataONE package's tables and how they join (a dry run)
#'
#' The cheap look before a fetch. Each table's role (observation, location, code, other) comes from the package's EML
#' attribute lists, with no download. The location and code tables (small) are then read in full, and each observation
#' table only as its first 1 MB (an HTTP Range request, cut to whole lines; a server that ignores Range is read only up
#' to the same 1 MB). The join keys from each observation table to its location and code tables are found as in
#' `fetch_dataone_occurrences(relational = TRUE)`, so the containment of an observation table read in part is
#' \emph{estimated from its first N rows} (column `basis`). Nothing is converted to Darwin Core. Use it to check what a
#' relational fetch will do, or to write a `join_map` when detection fails.
#'
#' @param dataset_id A DataONE package identifier (a DOI or a PASTA id).
#' @param verbose Logical; print the roles and joins. Default TRUE.
#' @return Invisibly, a list: `dataset_id`; `entities`, a data frame (entity, role, read, n_rows); `joins`, a data frame
#'   (observation, target_role, target, obs_cols, target_cols, containment, basis, partition, location_collapse, problem), one
#'   row per observation table and target role. A location table not unique on its key is accepted and collapsed to each
#'   key's centroid at fetch; \code{location_collapse} says how many keys and the largest spread.
#' @examples
#' \dontrun{
#' describe_dataone_package("doi:10.6085/AA/PISCO_kelpforest.1.11")
#' }
#' @export
describe_dataone_package <- function(dataset_id, verbose = TRUE) {
  if (!is.character(dataset_id) || length(dataset_id) != 1L || is.na(dataset_id)) {
    stop("describe_dataone_package: 'dataset_id' must be one identifier.", call. = FALSE)
  }
  meta <- .parse_eml_metadata(dataset_id)
  if (is.null(meta)) stop("describe_dataone_package: EML could not be read for ", dataset_id, call. = FALSE)
  roles <- .rel_roles_from_eml(meta, .default_dwc_map)
  tables <- .rel_read_tables(meta, entity_names = names(roles)[roles %in% c("location", "code")])
  read <- stats::setNames(rep("not read", length(roles)), names(roles)); read[names(tables)] <- "full"
  basis <- character(0)
  urls <- stats::setNames(lapply(meta$entities, function(e) e$data_url), vapply(meta$entities, function(e) e$entity_name, character(1)))
  for (o in names(roles)[roles == "observation"]) {
    h <- if (is.na(urls[[o]] %||% NA)) NULL else .rel_read_head(urls[[o]])
    if (is.null(h)) next
    tables[[o]] <- h$df
    read[o] <- if (h$complete) "full" else sprintf("first %d rows", h$n_rows)
    basis[o] <- if (h$complete) "full table" else sprintf("estimated from the first %d rows", h$n_rows)
  }
  obs <- intersect(names(roles)[roles == "observation"], names(tables))
  det <- .rel_detect(tables, .default_dwc_map, observation_entities = obs, roles = roles)
  ent <- data.frame(entity = names(roles), role = unname(roles), read = unname(read),
                    n_rows = vapply(names(roles), function(n) if (is.null(tables[[n]])) NA_integer_ else nrow(tables[[n]]), integer(1)),
                    stringsAsFactors = FALSE, row.names = NULL)
  rows <- list()
  for (o in names(det$joins)) for (r in c("location", "code")) {
    k <- det$joins[[o]][[r]]
    rows[[length(rows) + 1L]] <- data.frame(observation = o, target_role = r, target = k$entity %||% NA_character_,
      obs_cols = if (is.null(k)) NA_character_ else paste(k$obs_cols, collapse = "+"),
      target_cols = if (is.null(k)) NA_character_ else paste(k$target_cols, collapse = "+"),
      containment = k$containment %||% NA_real_, basis = basis[[o]],
      partition = if (is.null(k$partition)) NA_character_ else paste0(k$partition$column, " == ", k$partition$value),
      location_collapse = .rel_collapse_note(k, r),
      problem = if (is.null(k)) paste(det$joins[[o]]$problems, collapse = " | ") else NA_character_, stringsAsFactors = FALSE)
  }
  joins <- if (length(rows)) do.call(rbind, rows) else data.frame(observation = character(0), target_role = character(0),
    target = character(0), obs_cols = character(0), target_cols = character(0), containment = numeric(0), basis = character(0),
    partition = character(0), location_collapse = character(0), problem = character(0), stringsAsFactors = FALSE)
  if (verbose) {
    message(sprintf("%s: %d table(s)", dataset_id, nrow(ent)))
    for (i in seq_len(nrow(ent))) message(sprintf("  %-12s %s (%s)", ent$role[i], ent$entity[i], ent$read[i]))
    for (i in seq_len(nrow(joins))) message(sprintf("  join %s -> %s: %s", joins$observation[i], joins$target_role[i],
      if (is.na(joins$target[i])) paste("NONE;", joins$problem[i]) else sprintf("%s on %s (containment %.2f, %s)%s", joins$target[i],
        joins$obs_cols[i], joins$containment[i], joins$basis[i], paste0(if (is.na(joins$partition[i])) "" else paste0(", partition ", joins$partition[i]),
        if (is.na(joins$location_collapse[i])) "" else paste0("; ", joins$location_collapse[i])))))
  }
  invisible(list(dataset_id = dataset_id, entities = ent, joins = joins))
}

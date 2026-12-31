# Edge: taxa -> occurrences
# Source: TaxaFetch/inst/GBIF_workflow.R + Define_search_workflow.R

key_matches <- TaxaFetch::get_keys_from_context({{input_var}}, cache_dir = {{taxonomy_cache_dir}})   # answered rows cached: a rerun asks GBIF only for new or failed rows
# fetch_gbif_occurrences() takes the usageKey COLUMN, not the whole table that
# get_keys_from_context() returns. usageKey is the ACCEPTED key: for a synonym,
# the key GBIF matched (which retrieves only the records filed under the
# synonym) is kept in verbatim_usageKey.
keys <- key_matches$usageKey[!is.na(key_matches$usageKey)]

# --- Check GBIF match quality BEFORE requesting anything ---------------------
# A populated but WRONG key is worse than a missing one, and neither announces
# itself downstream: fetch_gbif_occurrences() drops NA keys silently, so an
# unresolved taxon leaves the occurrence pool without a word, and a FUZZY or
# HIGHERRANK match fetches a DIFFERENT taxon's records under this taxon's name.
# get_keys_from_context()'s own documentation says to review these matchTypes
# before downstream use; this is that review, and it is deliberately a stop.
# What this does NOT catch: an EXACT, ACCEPTED key whose taxon simply holds no
# occurrences in your area. That key is correct and the gap is real data, so
# only a pre-download COUNT can see it -- a separate check, not this one.
# ERROR and NO_DATA rows carry an NA usageKey, so the NA check below covers
# them too. To proceed deliberately, inspect `key_matches`, fix or drop the
# named rows, and re-run -- do not widen the accepted matchTypes.
.key_label <- function(df) {
  out <- rep(NA_character_, nrow(df))
  for (.r in c("species", "genus", "family", "order", "class", "phylum", "kingdom")) {
    .hit <- names(df)[tolower(names(df)) == .r]
    if (!length(.hit)) next
    .v <- trimws(as.character(df[[.hit[1L]]]))
    .fill <- is.na(out) & !is.na(.v) & nzchar(.v)
    out[.fill] <- .v[.fill]
  }
  out
}
# An ALLOWLIST, not a list of known-bad values: GBIF's match API has added
# matchType values before (its v2 has others again), and a value we have never
# seen should stop the run rather than pass unexamined because nobody thought
# to name it. EXACT is the only value that means "this is the taxon you asked
# for".
.suspect <- !(key_matches$matchType %in% "EXACT")
.unresolved <- is.na(key_matches$usageKey)
if (any(.suspect | .unresolved)) {
  .bad <- which(.suspect | .unresolved)
  .labels <- .key_label(key_matches)
  stop(
    "GBIF key lookup: ", length(.bad), " of ", nrow(key_matches),
    " taxa did not resolve to a trustworthy GBIF key.\n",
    paste0("  ", .labels[.bad], " -- matchType ", key_matches$matchType[.bad],
           ", usageKey ", key_matches$usageKey[.bad], collapse = "\n"),
    "\nAn NA key is dropped silently by fetch_gbif_occurrences(); a FUZZY or ",
    "HIGHERRANK key fetches another taxon's records. Resolve or drop these ",
    "rows deliberately, then re-run.",
    call. = FALSE
  )
}
# --- The pool request: family keys from taxa_to_pool_keys --------------------
# When the pool step ran (pool_keys: one row per placed genus), every taxon
# whose genus it placed is requested through that genus's family key, so the
# pool holds the candidate families whole (relatives the match missed get
# occurrences and priors too). A taxon with no placed genus (a family- or
# order-level row, an allowed unplaced genus) keeps its own key. A taxon's own
# key is never requested beside its family's: the fetch asks key by key, so its
# records would arrive twice. Without the pool step, every taxon is requested by
# its own key.
if (exists("pool_keys") && is.data.frame(pool_keys) && nrow(pool_keys) > 0L) {
  .km_genus_col <- names(key_matches)[tolower(names(key_matches)) == "genus"]
  .km_genus <- if (length(.km_genus_col)) trimws(as.character(key_matches[[.km_genus_col[1L]]])) else rep(NA_character_, nrow(key_matches))
  .own <- !is.na(key_matches$usageKey) & !(.km_genus %in% pool_keys$genus)
  keys <- sort(unique(c(as.character(pool_keys$family_key), as.character(key_matches$usageKey[.own]))))
  message(sprintf("Occurrence request: %d family/genus key(s) for %d placed genera, plus %d own key(s) of taxa with no placed genus",
                  length(unique(pool_keys$family_key)), nrow(pool_keys), length(unique(key_matches$usageKey[.own]))))
}
bbox_wkt <- TaxaFetch::make_bbox_wkt(
  lat = {{lat}}, lon = {{lon}},
  radius_deg = {{search_radius_deg}}
)
# GBIF_LIMIT WARNING. `limit` caps records PER TAXON KEY, and what survives is
# GBIF's own return order -- a non-random prefix, not a sample. Measured on real
# data: at limit = 10000, 45 of 231 Mugu taxa and 110 of 666 PtConception taxa
# sat exactly at the cap, and because each species' first 10,000 records came
# from the same few large multi-species surveys, every capped taxon emerged with
# an IDENTICAL spatial distribution (per-species median distance 104 km, IQR
# 104-104, against 81-217 for uncapped taxa). Both abundance and spatial pattern
# were then truncation artifacts. Prefer {{gbif_limit}} = NULL. Note this
# function has no on_cap guard -- TaxaFetch::get_gbif_occurrences() does, but it
# routes to the download API above 50 keys, which needs a GBIF account. The
# capped-key check after the fetch below warns instead of truncating silently.
occurrences <- TaxaFetch::fetch_gbif_occurrences(
  keys       = keys,
  geometry   = bbox_wkt,
  year_range = {{year_range}},
  limit      = {{gbif_limit}},
  # Project-local cache, beside the checkpoints it feeds, rather than the
  # hidden tools::R_user_dir("TaxaFetch", "cache") default. GBIF zips are the
  # largest artefact this ecosystem produces -- 23 GB and 17 GB incidents,
  # 38 zips at 17.0 GB against 52 MB for every other cache file combined --
  # and being invisible from the project is why they went unnoticed.
  cache_dir  = {{gbif_cache_dir}}
)
# --- Capped keys: a key that returned {{gbif_limit}} records is a truncated subset ---
# fetch_gbif_occurrences() keeps GBIF's return order up to `limit` records PER
# KEY. Under the pool step a key is a whole FAMILY, so a capped family keeps a
# non-random subset of its genera's records and skews the priors among them.
# Each requested key's returned records are counted (a record belongs to a key
# when the key is in its taxonomic hierarchy, as the fetch itself checks); a key
# at the limit is asked for its GBIF total with the fetch's own filters (one
# count request, limit = 0), and every key whose total exceeds the limit (or
# whose count could not be had) raises a warning of class
# taxaid_gbif_limit_capped naming the keys and their totals. They are kept as
# gbif_capped_keys, in attr(occurrences, "capped_keys") and in the occurrence
# table's report_params (capped_keys) for the run report (report_fetch() does
# not print them yet). For
# production and durable outputs use TaxaFetch::download_gbif_occurrences() (a
# GBIF download, no cap; needs a GBIF account), as the study drivers do.
gbif_capped_keys <- data.frame(key = character(0), n_returned = integer(0), gbif_total = integer(0), stringsAsFactors = FALSE)
.cap_limit <- {{gbif_limit}}
if (!is.null(.cap_limit) && is.finite(.cap_limit) && nrow(occurrences) > 0L) {
  .key_chr <- function(v) format(v, scientific = FALSE, trim = TRUE)
  .hier_cols <- intersect(c("taxonKey", "acceptedTaxonKey", "speciesKey", "genusKey", "familyKey", "orderKey", "classKey",
                            "phylumKey", "kingdomKey"), names(occurrences))
  .hier <- vapply(.hier_cols, function(cc) .key_chr(occurrences[[cc]]), character(nrow(occurrences)))
  .hier <- matrix(.hier, nrow = nrow(occurrences))
  .req <- unique(.key_chr(keys))
  .n_ret <- vapply(.req, function(k) sum(rowSums(.hier == k, na.rm = TRUE) > 0), integer(1))
  .at_cap <- .req[.n_ret >= .cap_limit]
  if (length(.at_cap)) {
    .gbif_total <- function(k) {
      q <- c(taxonKey = k, checklistKey = TaxaTools::taxaid_gbif_taxonomy(), hasCoordinate = "true",
             occurrenceStatus = "PRESENT", year = {{year_range}}, geometry = bbox_wkt, limit = "0")
      url <- paste0("https://api.gbif.org/v1/occurrence/search?",
                    paste(names(q), vapply(q, utils::URLencode, "", reserved = TRUE), sep = "=", collapse = "&"))
      tryCatch({ .n <- suppressWarnings(as.integer(jsonlite::fromJSON(url)$count)); if (length(.n) == 1L) .n else NA_integer_ },
               error = function(e) { message("  GBIF count failed for key ", k, ": ", conditionMessage(e)); NA_integer_ })
    }
    .tot <- vapply(.at_cap, .gbif_total, integer(1))
    .capped <- is.na(.tot) | .tot > .cap_limit
    gbif_capped_keys <- data.frame(key = .at_cap[.capped], n_returned = unname(.n_ret[.at_cap][.capped]),
                                   gbif_total = unname(.tot[.capped]), stringsAsFactors = FALSE)
  }
}
occurrences <- TaxaFetch::filter_gbif_quality(occurrences)
occurrences <- TaxaFetch::dedupe_occurrences(occurrences)
.occ_rp <- attr(occurrences, "report_params")
if (is.null(.occ_rp)) .occ_rp <- list()
.occ_rp$capped_keys <- gbif_capped_keys
attr(occurrences, "report_params") <- .occ_rp
attr(occurrences, "capped_keys") <- gbif_capped_keys$key
if (nrow(gbif_capped_keys) > 0L) {
  .cap_msg <- sprintf(paste0("%d GBIF key(s) returned the per-key limit (%s) and hold more records: %s. Their records are a ",
                             "truncated, non-random subset (priors among their genera are skewed). Use ",
                             "TaxaFetch::download_gbif_occurrences() (no cap) for production and durable outputs."),
                      nrow(gbif_capped_keys), format(.cap_limit),
                      paste(sprintf("%s (GBIF total %s)", gbif_capped_keys$key,
                                    ifelse(is.na(gbif_capped_keys$gbif_total), "unknown", format(gbif_capped_keys$gbif_total, big.mark = ","))),
                            collapse = ", "))
  message(.cap_msg)   # also as a message: Rscript prints warnings only at exit
  warning(structure(class = c("taxaid_gbif_limit_capped", "warning", "condition"),
                    list(message = .cap_msg, call = NULL, capped = gbif_capped_keys)))
}
message("Fetched ", nrow(occurrences), " occurrence records")
occurrences

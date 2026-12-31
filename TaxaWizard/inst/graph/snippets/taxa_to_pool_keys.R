# Edge: taxa -> pool_keys
# Source: TaxaFetch pool_family_keys() + check_pool_family_coverage()
#
# The occurrence pool is requested by FAMILY keys: for every genus the match
# names, the key of the family GBIF's occurrence index files that genus under, in
# the session taxonomy (TaxaTools::taxaid_gbif_taxonomy(): the Catalogue of Life
# unless set otherwise). Family NAMES from the match lineage do not choose the
# keys: under the Catalogue of Life a lineage can name a family the index no
# longer uses for the genus (Epinephelus: Serranidae by name, Epinephelidae in the
# index), and every record of the genus is then missed without a word.
#
# Each genus goes in with the kingdom/phylum/class/order context the match
# carries (the Catalogue of Life holds cross-phylum homonyms). The family the
# match lineage gives is passed as lineage_family, read only to retry a genus
# whose first answer is a homonym above genus rank. Up to 3 matched binomials per
# genus let a genus with no genus-rank match be placed through its species.
# Placed statuses (request the row's family_key):
#   ok                            the genus and its FAMILY entry
#   ok_genus_key                  no FAMILY entry: requested by its own genus key
#   ok_via_species                placed through one of its binomials
#   ok_via_species_genus_changed  the taxonomy files that species under another
#                                 genus (a rename); the new genus's key is used
# A genus GBIF cannot place STOPS the run unless it is listed in
# {{pool_unresolved_allow}} (errors over silent loss). The full unplaced list is
# kept as pool_family_unresolved (attr(, "pool_family_unresolved")): save it
# with the run's outputs. check_pool_family_coverage() then counts, in the search
# polygon, every placed genus the requested keys do not cover, and stops (class
# taxaid_pool_family_gap) when GBIF holds records for one. Answers are cached in
# {{taxonomy_cache_dir}}.
#
# The occurrence step (taxa_to_occ) requests these family keys in place of the
# own key of every taxon whose genus is placed here; with no genus in the
# taxa, nothing is placed and every taxon is requested by its own key.
.PF_OK <- c("ok", "ok_genus_key", "ok_via_species", "ok_via_species_genus_changed")
.pf_src <- as.data.frame({{input_var}}, stringsAsFactors = FALSE)
if (!"genus" %in% names(.pf_src)) .pf_src$genus <- rep(NA_character_, nrow(.pf_src))
.pf_src$genus <- trimws(as.character(.pf_src$genus))
.pf_src <- .pf_src[!is.na(.pf_src$genus) & nzchar(.pf_src$genus), , drop = FALSE]
.pf_in <- .pf_src[!duplicated(.pf_src$genus), intersect(c("genus", "kingdom", "phylum", "class", "order"), names(.pf_src)), drop = FALSE]
if ("family" %in% names(.pf_src)) {
  .pf_fam <- .pf_src[!is.na(.pf_src$family) & nzchar(trimws(as.character(.pf_src$family))), , drop = FALSE]
  .pf_in$lineage_family <- as.character(.pf_fam$family)[match(.pf_in$genus, .pf_fam$genus)]
}
if ("species" %in% names(.pf_src)) {
  .pf_sp <- unique(data.frame(genus = .pf_src$genus, species = as.character(.pf_src$species), stringsAsFactors = FALSE))
  .pf_sp <- .pf_sp[!is.na(.pf_sp$species) & grepl("^[A-Z][a-z]+ [a-z-]+$", .pf_sp$species) &
                     sub(" .*$", "", .pf_sp$species) == .pf_sp$genus, , drop = FALSE]
  .pf_sp <- .pf_sp[order(.pf_sp$genus, .pf_sp$species), , drop = FALSE]
  .pf_sp3 <- vapply(split(.pf_sp$species, .pf_sp$genus), function(s) paste(utils::head(s, 3L), collapse = ";"), "")
  .pf_in$species <- unname(.pf_sp3[.pf_in$genus])
}
pool_keys <- NULL
pool_family_unresolved <- NULL
pool_family_coverage <- NULL
if (nrow(.pf_in) > 0L) {
  .pf_all <- withCallingHandlers(
    TaxaFetch::pool_family_keys(.pf_in, cache_dir = {{taxonomy_cache_dir}}),
    taxaid_pool_family_unresolved = function(w) { message("  ", conditionMessage(w)); invokeRestart("muffleWarning") }
  )
  pool_family_unresolved <- attr(.pf_all, "pool_family_unresolved")
  if (is.null(pool_family_unresolved)) {
    stop("pool_family_keys() returned no 'pool_family_unresolved' attribute: update TaxaFetch.", call. = FALSE)
  }
  .pf_bad <- !.pf_all$pool_family_status %in% .PF_OK
  .pf_stop <- .pf_bad & !.pf_all$genus %in% {{pool_unresolved_allow}}
  message(sprintf("Pool families: %d genera; %d placed, %d unplaced (%d allowed)",
                  nrow(.pf_all), sum(!.pf_bad), sum(.pf_bad), sum(.pf_bad & !.pf_stop)))
  if (any(.pf_stop)) {
    stop("Genera GBIF cannot place (no family key): ",
         paste(sprintf("%s (%s)", .pf_all$genus[.pf_stop], .pf_all$pool_family_status[.pf_stop]), collapse = ", "),
         ". Fix the names or their kingdom/phylum context, or list them in the allow list of unplaced genera.",
         call. = FALSE)
  }
  pool_keys <- .pf_all[!.pf_bad, , drop = FALSE]
  # an ok_genus_key row has family = NA: it is requested by its genus key, named here
  message("  family keys for: ", paste(sort(unique(stats::na.omit(pool_keys$family))), collapse = ", "),
          if (any(is.na(pool_keys$family))) paste0("; by genus key: ", paste(pool_keys$genus[is.na(pool_keys$family)], collapse = ", ")) else "")
  .pool_wkt <- TaxaFetch::make_bbox_wkt(
    lat = {{lat}}, lon = {{lon}},
    radius_deg = {{search_radius_deg}}
  )
  pool_family_coverage <- TaxaFetch::check_pool_family_coverage(
    pool_keys,
    requested_keys = sort(unique(as.character(pool_keys$family_key))),
    geometry       = .pool_wkt
  )
  message("Pool coverage (GBIF counts in the search polygon): ",
          paste(names(table(pool_family_coverage$coverage)), table(pool_family_coverage$coverage), collapse = "; "))
} else {
  message("Pool families: no genus in the taxa; every taxon is requested by its own key")
}
pool_keys

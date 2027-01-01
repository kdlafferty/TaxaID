# Edge: taxa -> reference_df
# Source: TaxaLikely fetch_ncbi_reference_sequences()
# NOTE: Searches by FAMILY to build a comprehensive reference database.
# The model needs within-species variation and between-species distances.
# Species from the match data are prioritized so their sequences are
# always fully represented even when total hits exceed the download budget.

# Normalize primer variant names to NCBI-searchable marker names
.barcode_term <- {{barcode_term}}
.bt_lower <- tolower(trimws(.barcode_term))
if (grepl("^mifish", .bt_lower))   .barcode_term <- "MiFish"
if (grepl("^teleo",  .bt_lower))   .barcode_term <- "12S"
if (grepl("^leray|^mlcoi", .bt_lower)) .barcode_term <- "COI"

# Use families (not individual species) for a proper reference.
# {{fetch_scope}}: "hits" (default) fetches the families the matches hit.
#   "pool" adds the family of every species in a prior table,
#   {{fetch_scope_priors}}, placed by the lineage table {{fetch_scope_taxonomy}}
#   (columns taxon_name and family), so a species the prior expects is
#   referenced even when no read matched its family. This path fetches
#   references before it builds the prior, so "pool" needs a prior table saved
#   from an earlier run (for example readRDS() of its $priors). Without one the
#   list is the "hits" list. {{fetch_scope_in_stratum}} = TRUE keeps only
#   kernel_estimated prior rows. A larger pool means more NCBI queries.
ref_families <- TaxaLikely::reference_fetch_scope(
  {{input_var}},
  priors          = {{fetch_scope_priors}},
  scope           = {{fetch_scope}},
  rank            = "family",
  in_stratum_only = {{fetch_scope_in_stratum}},
  taxonomy        = {{fetch_scope_taxonomy}}
)
if (!is.null(attr(ref_families, "report"))) {
  .scope_report <- attr(ref_families, "report")
  message("Fetch scope \"pool\": ", sum(.scope_report$status == "added"),
          " pool species add ", length(ref_families) - sum(.scope_report$from == "hits"),
          " families to the ", sum(.scope_report$from == "hits"), " the matches hit")
  ref_families <- as.vector(ref_families)
}
message("Searching NCBI for families: ", paste(ref_families, collapse = ", "))

# Extract species from input as priority taxa for the likelihood model.
# These species get full NCBI representation even when subsampling.
.priority_species <- if ("species" %in% names({{input_var}})) {
  sp <- unique({{input_var}}$species)
  sp[!is.na(sp) & nchar(sp) > 0L]
} else {
  character(0L)
}
message("Priority species from match data: ", length(.priority_species))

reference_df <- TaxaLikely::fetch_ncbi_reference_sequences(
  taxa           = ref_families,
  barcode_term   = .barcode_term,
  priority_taxa  = if (length(.priority_species) > 0L) .priority_species else NULL,
  # STOP rather than silently ship a degraded reference database. A real
  # PtConception run had seven genera with an NCBI count query fail
  # transiently; each was dropped, taking its entire reference
  # representation with it (78 sequences, 17 species), and the run continued
  # to a finished-looking result. Every production workflow sets "error" for
  # this reason. Use "warn" only when you have decided to accept a degraded
  # database -- the affected taxa are then named in the warning and in
  # attr(reference_df, "count_failures"), checked just below.
  on_count_failure = "error",
  # Per-taxon cache, project-local so it is visible beside the checkpoints it
  # feeds rather than in the hidden tools::R_user_dir() default. A cached
  # taxon issues NO count query at all, which is also what removes the
  # exposure that caused the incident above.
  cache_dir      = {{reference_cache_dir}}
)

# Always look: a non-empty count_failures means taxa are MISSING from the
# reference database even though the fetch returned rows.
if (length(attr(reference_df, "count_failures"))) {
  message("  !! count_failures: ",
          paste(attr(reference_df, "count_failures"), collapse = ", "))
}

if (nrow(reference_df) == 0L) {
  stop(
    "fetch_ncbi_reference_sequences() returned 0 sequences. Possible causes:\n",
    "  - NCBI API rate limit (try again in a few minutes)\n",
    "  - No sequences for these taxa + barcode marker in NCBI\n",
    "  - Network connectivity issue\n",
    "Searched families: ", paste(ref_families, collapse = ", "),
    call. = FALSE
  )
}
message("Fetched ", nrow(reference_df), " reference sequences across ",
        length(unique(reference_df$species)), " species")
reference_df

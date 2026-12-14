# ==============================================================================
# WORKFLOW: HYBRIDIZATION-CAPTURE CONTIGS TO A SEQUENCE TABLE (TaxaMatch)
# ==============================================================================
# Purpose: Turn assembled capture (bait-set) contigs, one row per sample x
#   contig, into the wide sequence table that TaxaMatch::read_sequence_table()
#   reads. Each contig is cut to the stretch of the gene that the study's own
#   amplicon ESVs cover, so BLAST and the likelihood model see the same stretch
#   the model was trained on.
#
# Audience: someone with a contig-assembling capture pipeline export (for
#   example a Jonah Ventures jonah.baits export: a tax_table.tsv with sampleID,
#   contig_name, rel_abund and contig_sequence, and optionally contig_umis.tsv)
#   and amplicon ESVs for the same marker from the same study.
#
# Chain position: this script comes BEFORE blast_sequences_workflow.R.
#   capture contigs (this script) -> capture_seq_df ->
#   TaxaMatch::read_sequence_table() -> blast_sequences_workflow.R.
#
# DEBUG_MODE data: public GenBank COI sequences arranged in the jonah.baits
#   layout (see inst/extdata/build_capture_contigs_example.R for the role of
#   each contig).
#
# Output: capture_seq_df (wide: sequence + one count column per sample),
#   capture_detections (long), capture_region_summary (per sample x trim_path)
#   and capture_unscored_df -- see the "Output" block at the end of this file.
# ==============================================================================

# --- Namespaces used in this script (loaded, never attached) ----------------
# TaxaLikely::, TaxaMatch::, Biostrings::, utils::, stats::

# ==============================================================================
# CONFIG
# ==============================================================================
# DEBUG_MODE = TRUE  -> use the bundled example contigs, UMI table and region ESVs.
# DEBUG_MODE = FALSE -> set the four values in the "SWAP IN YOUR OWN DATA" block.
DEBUG_MODE <- TRUE

if (DEBUG_MODE) {
  message("DEBUG_MODE = TRUE -- using the bundled capture-contig example.")
  CONTIG_TABLE_PATH <- system.file("extdata", "capture_contigs_example.tsv",
                                   package = "TaxaMatch")
  CONTIG_UMIS_PATH <- system.file("extdata", "capture_contigs_example_umis.tsv",
                                  package = "TaxaMatch")
  REGION_ESVS <- system.file("extdata", "capture_region_esvs.fasta",
                             package = "TaxaMatch")
  BARCODE_TERM <- "COI-Leray"
} else {
  # ---- SWAP IN YOUR OWN DATA ------------------------------------------------
  # CONTIG_TABLE_PATH: the export's contig table, one row per sample x contig.
  # CONTIG_UMIS_PATH:  the export's contig_umis table, or NULL to count reads.
  # REGION_ESVS:       FASTA of your study's own amplicon ESVs for this marker;
  #                    they define the region each contig is cut to.
  # BARCODE_TERM:      marker name, e.g. "COI-Leray"; used for the primer
  #                    fallback when a contig has no ESV match.
  CONTIG_TABLE_PATH <- NULL
  CONTIG_UMIS_PATH <- NULL
  REGION_ESVS <- NULL
  BARCODE_TERM <- NULL
}

# ==============================================================================
# Limits of this step
# ==============================================================================
# - Contigs that do not cover the region (trim_path "short_of_region" or
#   "not_placed") are never scored by TaxaID. The identity model was trained on
#   amplicon-length matches, so a score over a longer or different stretch is on
#   another scale. They are counted per sample in capture_region_summary and
#   kept in capture_unscored_df with the capture pipeline's own taxonomy. Never
#   pool them with amplicon results.
# - Counts are presence support, not abundance. Capture efficiency falls with
#   divergence from the baits. Copy number and whole organisms inflate counts.
# - rel_abund in jonah.baits exports is a raw count of reads mapped to the
#   contig, including PCR duplicates. It is not a proportion despite its name.
# - n_umis is the number of distinct UMIs behind the contig. It is an upper
#   bound on the number of molecules.
# - rel_abund counts are not comparable across jonah.baits export versions
#   (counting changed at 1.17.0), so use one export version per run.
# - Read floors (filter_sequences(min_abundance = )) and contamination
#   thresholds were calibrated on amplicon read depths. Capture counts are on a
#   different scale, so review those settings before the next step.

# ==============================================================================
# STEP 1: Read and validate the contig table
# ==============================================================================
if (is.null(CONTIG_TABLE_PATH) || !nzchar(CONTIG_TABLE_PATH) ||
    !file.exists(CONTIG_TABLE_PATH)) {
  stop("CONTIG_TABLE_PATH must point to an existing contig table")
}
capture_contigs <- utils::read.delim(CONTIG_TABLE_PATH, stringsAsFactors = FALSE,
                                     check.names = FALSE, na.strings = c("NA", ""))
capture_needed <- c("sampleID", "contig_name", "rel_abund", "contig_sequence")
if (!all(capture_needed %in% names(capture_contigs))) {
  stop("contig table lacks column(s): ",
       paste(setdiff(capture_needed, names(capture_contigs)), collapse = ", "))
}
if (anyDuplicated(capture_contigs$contig_name)) {
  stop("contig_name must be unique within the run; ",
       sum(duplicated(capture_contigs$contig_name)), " duplicate name(s) found")
}

# One export version per run.
capture_export_version <- NA_character_
if ("baits_pkg_version" %in% names(capture_contigs)) {
  capture_versions <- unique(stats::na.omit(as.character(capture_contigs$baits_pkg_version)))
  if (length(capture_versions) > 1L) {
    stop("contig table mixes export versions (", paste(capture_versions, collapse = ", "),
         "); their counts are not comparable -- process one export version per run")
  }
  if (length(capture_versions) == 1L) capture_export_version <- capture_versions
}
message("Step 1: read ", nrow(capture_contigs), " contigs from ",
        length(unique(capture_contigs$sampleID)), " sample(s).")

# ==============================================================================
# STEP 2: Choose the ONE count column for the whole run
# ==============================================================================
# n_umis when the UMI table covers every contig; stop if it covers only some;
# otherwise rel_abund (reads, PCR duplicates included).
capture_umis <- NULL
if (!is.null(CONTIG_UMIS_PATH) && nzchar(CONTIG_UMIS_PATH)) {
  if (!file.exists(CONTIG_UMIS_PATH)) stop("CONTIG_UMIS_PATH does not exist")
  capture_umis <- utils::read.delim(CONTIG_UMIS_PATH, stringsAsFactors = FALSE,
                                    check.names = FALSE)
}
if (is.null(capture_umis)) {
  capture_count_col <- "rel_abund"
  capture_contigs$count <- as.numeric(capture_contigs$rel_abund)
  message("Capture counts: rel_abund (reads mapped to each contig, PCR duplicates included); ",
          "no contig_umis table was supplied.")
} else {
  if (!all(c("sampleID", "contig_name", "n_umis") %in% names(capture_umis))) {
    stop("contig_umis lacks sampleID, contig_name or n_umis")
  }
  capture_umi_row <- match(paste(capture_contigs$sampleID, capture_contigs$contig_name, sep = "\r"),
                           paste(capture_umis$sampleID, capture_umis$contig_name, sep = "\r"))
  if (anyNA(capture_umi_row)) {
    stop("contig_umis covers ", sum(!is.na(capture_umi_row)), " of ", nrow(capture_contigs),
         " contigs (samples without full UMI coverage: ",
         paste(unique(capture_contigs$sampleID[is.na(capture_umi_row)]), collapse = ", "),
         "). Use one count column per run: supply UMIs for every contig, ",
         "or set CONTIG_UMIS_PATH to NULL to count reads (rel_abund).")
  }
  capture_count_col <- "n_umis"
  capture_contigs$count <- as.numeric(capture_umis$n_umis[capture_umi_row])
  message("Capture counts: n_umis (distinct UMIs per contig).")
}
if (anyNA(capture_contigs$count)) {
  stop("count column ", capture_count_col, " has ", sum(is.na(capture_contigs$count)),
       " missing or non-numeric value(s)")
}

# ==============================================================================
# STEP 3: Cut every contig to the study's amplicon region (both strands)
# ==============================================================================
# Placement uses match_reference_region()'s own defaults, including
# min_coverage, the no-homology null and the primer fallback for BARCODE_TERM.
if (is.null(REGION_ESVS)) stop("REGION_ESVS must be a FASTA path or a character vector of ESVs")
capture_region_esvs <- REGION_ESVS
if (length(capture_region_esvs) == 1L && file.exists(capture_region_esvs)) {
  capture_region_esvs <- as.character(Biostrings::readDNAStringSet(capture_region_esvs))
}
if (length(capture_region_esvs) == 0L) stop("REGION_ESVS holds no sequences")
capture_placed <- TaxaLikely::match_reference_region(
  data.frame(composite_id = capture_contigs$contig_name,
             sequence = capture_contigs$contig_sequence,
             stringsAsFactors = FALSE),
  esv_sequences = capture_region_esvs,
  barcode_term  = BARCODE_TERM,
  keep_unplaced = TRUE
)
if (nrow(capture_placed) != nrow(capture_contigs)) {
  stop("match_reference_region() returned ", nrow(capture_placed), " rows for ",
       nrow(capture_contigs), " contigs; keep_unplaced = TRUE must keep every contig")
}
capture_contigs$trim_path <- capture_placed$trim_path
capture_contigs$region_coverage <- capture_placed$region_coverage
capture_placed_paths <- c("esv_aligned", "esv_aligned_reverse_complement",
                          "primer_anchored", "primer_anchored_reverse_complement")
capture_is_placed <- capture_contigs$trim_path %in% capture_placed_paths
# match_reference_region() returns an unplaced row with its sequence as
# deposited; that is the whole contig, not a region, so it is not kept as one.
capture_contigs$region_sequence <- ifelse(capture_is_placed, capture_placed$sequence, NA_character_)
message(sprintf("Step 3: %d of %d contigs placed on the region.",
                sum(capture_is_placed), nrow(capture_contigs)))

# ==============================================================================
# STEP 4: Per sample x trim_path summary (zero rows included)
# ==============================================================================
# Every combination is reported, so a sample with no placed contig reads 0,
# not missing.
capture_paths <- names(attr(capture_placed, "trim_path_counts"))
capture_samples <- sort(unique(capture_contigs$sampleID))
capture_region_summary <- expand.grid(sampleID = capture_samples, trim_path = capture_paths,
                                      stringsAsFactors = FALSE)
capture_key <- paste(capture_contigs$sampleID, capture_contigs$trim_path, sep = "\r")
capture_sum_key <- paste(capture_region_summary$sampleID, capture_region_summary$trim_path, sep = "\r")
capture_region_summary$n_contigs <- vapply(capture_sum_key, function(k) sum(capture_key == k),
                                           integer(1), USE.NAMES = FALSE)
capture_region_summary$count <- vapply(capture_sum_key,
                                       function(k) sum(capture_contigs$count[capture_key == k]),
                                       numeric(1), USE.NAMES = FALSE)
capture_region_summary$scored_by_taxaid <- capture_region_summary$trim_path %in% capture_placed_paths
capture_region_summary$count_col <- capture_count_col
capture_region_summary$export_version <- capture_export_version
if (sum(capture_region_summary$n_contigs) != nrow(capture_contigs)) {
  stop("capture_region_summary accounts for ", sum(capture_region_summary$n_contigs),
       " of ", nrow(capture_contigs), " contigs; a trim_path is missing from trim_path_counts")
}

# ==============================================================================
# STEP 5: Contigs TaxaID does not score, with the pipeline's own labels
# ==============================================================================
capture_unscored_df <- capture_contigs[!capture_is_placed,
  intersect(c("sampleID", "contig_name", "trim_path", "region_coverage", "count",
              "tax", "tax_folmer", "percent_id", "percent_id_folmer"),
            names(capture_contigs)), drop = FALSE]
capture_unscored_df$scored_by_taxaid <- rep(FALSE, nrow(capture_unscored_df))
message("Step 5: ", nrow(capture_unscored_df), " contig(s) kept unscored.")

# ==============================================================================
# STEP 6: Wide sequence table and long detections
# ==============================================================================
# One long row per sample x contig on the region; then one wide row per
# distinct region sequence with a count column per sample -- the provider-table
# shape read_sequence_table() reads.
capture_detections <- capture_contigs[capture_is_placed,
  c("sampleID", "contig_name", "region_sequence", "count"), drop = FALSE]
names(capture_detections) <- c("sample_id", "contig_name", "sequence", "count")
capture_seqs <- unique(capture_detections$sequence)
capture_seq_df <- data.frame(sequence = capture_seqs, stringsAsFactors = FALSE)
for (capture_s in capture_samples) {
  capture_seq_df[[capture_s]] <- vapply(capture_seqs, function(q) {
    sum(capture_detections$count[capture_detections$sample_id == capture_s &
                                   capture_detections$sequence == q])
  }, numeric(1), USE.NAMES = FALSE)
}
attr(capture_seq_df, "count_col") <- capture_count_col
attr(capture_seq_df, "export_version") <- capture_export_version
if (nrow(capture_seq_df) > 0L &&
    abs(sum(as.matrix(capture_seq_df[, capture_samples, drop = FALSE])) -
        sum(capture_detections$count)) > 1e-8) {
  stop("capture_seq_df counts do not sum to the detections' counts")
}
message(sprintf("Step 6: %d distinct region sequences across %d sample(s).",
                length(capture_seqs), length(capture_samples)))
if (!any(capture_is_placed)) {
  message("No contig covers the amplicon region: nothing goes on to BLAST. ",
          "capture_region_summary and capture_unscored_df still report every contig.")
}

# ==============================================================================
# STEP 7: Hand-off to the BLAST tutorial
# ==============================================================================
# read_sequence_table() takes the wide table. Run blast_sequences_workflow.R
# on its result, then join capture_detections back to the returned
# observations by sequence.
if (any(capture_is_placed)) {
  capture_seq_tidy <- TaxaMatch::read_sequence_table(capture_seq_df)
  message("Step 7: read_sequence_table() returned ", nrow(capture_seq_tidy), " row(s).")
}

# ==============================================================================
# Output
# ==============================================================================
# capture_seq_df: one row per distinct region sequence.
#   sequence        region-trimmed DNA (the stretch the region ESVs cover)
#   <sampleID>...   one numeric column per sample; the ONE count column chosen
#                   in Step 2 (attr "count_col": "n_umis" or "rel_abund";
#                   attr "export_version": the single export version or NA)
# capture_detections: one row per sample x placed contig.
#   sample_id, contig_name, sequence (region-trimmed), count
# capture_region_summary: one row per sample x trim_path, zeros included.
#   sampleID, trim_path, n_contigs, count, scored_by_taxaid, count_col,
#   export_version
# capture_unscored_df: contigs not placed on the region; never scored by TaxaID.
#   sampleID, contig_name, trim_path, region_coverage, count, and the capture
#   pipeline's own tax, tax_folmer, percent_id, percent_id_folmer when present;
#   scored_by_taxaid is FALSE on every row.
# Counts are presence support, not abundance; do not pool capture_unscored_df
# with amplicon results.

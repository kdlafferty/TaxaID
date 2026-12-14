# Edge: capture_contigs -> sequences
# Source: TaxaMatch/inst/workflows/capture_contigs_workflow.R
#
# Hybridization-capture (bait-set) data enter TaxaID as assembled contigs: one
# row per sample x contig, as written by a contig-assembling capture pipeline
# (for example a Jonah Ventures jonah.baits export: <run>_tax_table.tsv with
# sampleID, contig_name, rel_abund, contig_sequence, and optionally
# contig_umis.tsv). Each contig is cut to the stretch of the gene the study's
# amplicon ESVs cover, with TaxaLikely::match_reference_region(), and only
# that stretch goes on to BLAST and the likelihood model, because the model is
# trained on reference pairs over the same stretch.
#
# What this step does NOT do, and why:
# - Contigs that do not cover the region (trim_path "short_of_region" or
#   "not_placed") are not scored by TaxaID. The identity model was trained on
#   amplicon-length matches, so a score over a longer or different stretch is
#   on another scale. They are counted per sample in capture_region_summary
#   and kept in capture_unscored_df with the capture pipeline's own taxonomy,
#   marked scored_by_taxaid = FALSE. Never pool them with amplicon results.
# - Counts are presence support, not abundance. Capture efficiency falls with
#   divergence from the baits, and copy number and whole organisms in a sample
#   inflate counts.
#
# Counts. One count column is used for the whole run:
# - n_umis (from contig_umis.tsv): distinct UMIs behind the contig's reads, an
#   upper bound on the number of molecules (PCR duplicates mostly removed).
# - rel_abund: in jonah.baits exports this is a raw count of reads mapped back
#   to the contig, PCR duplicates included, not a proportion despite its name.
#   Its counting changed at jonah.baits 1.17.0, so counts from different export
#   versions are not comparable; this step stops on a table that mixes them.
# If contig_umis covers only some contigs, the step stops rather than mixing
# the two columns. Read floors (filter_sequences(min_abundance = )) and the
# contamination thresholds downstream were calibrated on amplicon read depths;
# capture counts are on a different scale, so review those settings.

capture_contigs <- {{contig_table}}
if (is.character(capture_contigs)) {
  capture_contigs <- utils::read.delim(capture_contigs, stringsAsFactors = FALSE,
                                       check.names = FALSE, na.strings = c("NA", ""))
}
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

# One count column per run.
capture_umis <- {{contig_umis}}
if (is.character(capture_umis)) {
  capture_umis <- utils::read.delim(capture_umis, stringsAsFactors = FALSE, check.names = FALSE)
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
         "or set contig_umis to NULL to count reads (rel_abund).")
  }
  capture_count_col <- "n_umis"
  capture_contigs$count <- as.numeric(capture_umis$n_umis[capture_umi_row])
  message("Capture counts: n_umis (distinct UMIs per contig).")
}
if (anyNA(capture_contigs$count)) {
  stop("count column ", capture_count_col, " has ", sum(is.na(capture_contigs$count)),
       " missing or non-numeric value(s)")
}

# Cut every contig to the study's amplicon region (both strands). Existing
# defaults decide placement: min_coverage, the no-homology null, the primer
# fallback for {{barcode_term}}.
capture_region_esvs <- {{region_esvs}}
if (length(capture_region_esvs) == 1L && file.exists(capture_region_esvs)) {
  capture_region_esvs <- as.character(Biostrings::readDNAStringSet(capture_region_esvs))
}
capture_placed <- TaxaLikely::match_reference_region(
  data.frame(composite_id = capture_contigs$contig_name,
             sequence = capture_contigs$contig_sequence,
             stringsAsFactors = FALSE),
  esv_sequences = capture_region_esvs,
  barcode_term  = {{barcode_term}},
  keep_unplaced = TRUE
)
capture_contigs$trim_path <- capture_placed$trim_path
capture_contigs$region_coverage <- capture_placed$region_coverage
capture_placed_paths <- c("esv_aligned", "esv_aligned_reverse_complement",
                          "primer_anchored", "primer_anchored_reverse_complement")
capture_is_placed <- capture_placed$trim_path %in% capture_placed_paths
# match_reference_region() returns an unplaced row with its sequence as
# deposited; that is the whole contig, not a region, so it is not kept as one.
capture_contigs$region_sequence <- ifelse(capture_is_placed, capture_placed$sequence, NA_character_)

# Per sample x trim_path: every combination is reported, so a sample with no
# placed contig reads 0, not missing.
capture_paths <- names(attr(capture_placed, "trim_path_counts"))
capture_samples <- sort(unique(capture_contigs$sampleID))
capture_region_summary <- expand.grid(sampleID = capture_samples, trim_path = capture_paths,
                                      stringsAsFactors = FALSE)
capture_key <- paste(capture_contigs$sampleID, capture_contigs$trim_path, sep = "\r")
capture_sum_key <- paste(capture_region_summary$sampleID, capture_region_summary$trim_path, sep = "\r")
capture_region_summary$n_contigs <- vapply(capture_sum_key, function(k) sum(capture_key == k), integer(1),
                                           USE.NAMES = FALSE)
capture_region_summary$count <- vapply(capture_sum_key, function(k) sum(capture_contigs$count[capture_key == k]),
                                       numeric(1), USE.NAMES = FALSE)
capture_region_summary$scored_by_taxaid <- capture_region_summary$trim_path %in% capture_placed_paths
capture_region_summary$count_col <- capture_count_col
capture_region_summary$export_version <- capture_export_version
if (sum(capture_region_summary$n_contigs) != nrow(capture_contigs)) {
  stop("capture_region_summary accounts for ", sum(capture_region_summary$n_contigs),
       " of ", nrow(capture_contigs), " contigs")
}

# Contigs TaxaID does not score, with the capture pipeline's own labels.
capture_unscored_df <- capture_contigs[!capture_is_placed,
  intersect(c("sampleID", "contig_name", "trim_path", "region_coverage", "count",
              "tax", "tax_folmer", "percent_id", "percent_id_folmer"),
            names(capture_contigs)), drop = FALSE]
capture_unscored_df$scored_by_taxaid <- rep(FALSE, nrow(capture_unscored_df))

# Placed regions: one row per sample x distinct region sequence (counts summed
# over that sample's contigs), then one wide row per sequence with a count
# column per sample -- the provider-table shape read_sequence_table() reads.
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
message(sprintf("Capture contigs: %d of %d placed on the region (%d distinct region sequences); %d not scored.",
                sum(capture_is_placed), nrow(capture_contigs), length(capture_seqs),
                nrow(capture_unscored_df)))

if (!any(capture_is_placed)) {
  message("No contig covers the amplicon region: nothing goes on to BLAST. ",
          "capture_region_summary and capture_unscored_df still report every contig.")
}

# Next step: seq_to_match with capture_seq_df as its input. Join
# capture_detections to the returned observation ids by sequence.

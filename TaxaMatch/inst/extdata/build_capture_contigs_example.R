# Builds the capture-contig example files in this directory from public GenBank
# COI records. Nothing here comes from a real capture run.
#
#   capture_contigs_example.tsv       contig table in the jonah.baits export layout
#   capture_contigs_example_umis.tsv  matching contig_umis table
#   capture_region_esvs.fasta         the "study ESVs" that define the region
#   capture_contigs_example_README.md accessions and the role of every contig
#
# Run once from the repository root (needs network access to NCBI E-utilities,
# about 2 requests per species, and TaxaLikely + Biostrings installed):
#   Rscript TaxaMatch/inst/extdata/build_capture_contigs_example.R
# The accessions are pinned below after the first search, so a rebuild fetches
# the same records.

out_dir <- file.path("TaxaMatch", "inst", "extdata")
stopifnot(dir.exists(out_dir))

species <- c("Mytilus californianus", "Pisaster ochraceus", "Hemigrapsus nudus",
             "Tegula funebralis", "Pollicipes polymerus")
# Pinned accessions (one full-length COI record per species). NA = search.
pinned <- c(NA, NA, NA, NA, NA)

fetch_one <- function(sp, acc) {
  if (is.na(acc)) {
    q <- sprintf('"%s"[Organism] AND (COI[Gene] OR COX1[Gene]) AND 1400:1700[SLEN]', sp)
    ids <- rentrez::entrez_search("nuccore", q, retmax = 10)$ids
    if (!length(ids)) stop("no full-length COI record found for ", sp)
  } else {
    ids <- acc
  }
  fa <- rentrez::entrez_fetch("nuccore", id = ids, rettype = "fasta")
  tf <- tempfile(fileext = ".fasta")
  writeLines(fa, tf)
  s <- Biostrings::readDNAStringSet(tf)
  data.frame(accession = sub(" .*$", "", names(s)), species = sp,
             sequence = toupper(as.character(s)), stringsAsFactors = FALSE)
}

refs <- NULL
for (i in seq_along(species)) {
  cand <- fetch_one(species[i], pinned[i])
  cand <- cand[grepl("^[ACGT]+$", cand$sequence), , drop = FALSE]
  # The region: the Leray COI amplicon, cut by in-silico PCR.
  cut <- TaxaLikely::trim_to_amplicon(
    data.frame(composite_id = cand$accession, sequence = cand$sequence, stringsAsFactors = FALSE),
    barcode_term = "COI-Leray", verbose = FALSE
  )
  ok <- which(cand$accession %in% cut$composite_id)
  if (!length(ok)) stop("no record for ", species[i], " carries the Leray region")
  r <- cand[ok[1], ]
  r$region <- toupper(cut$sequence[match(r$accession, cut$composite_id)])
  refs <- rbind(refs, r)
  Sys.sleep(0.5)
}
pos <- regexpr(refs$region, refs$sequence, fixed = TRUE)
stopifnot(all(pos > 0))
refs$r_start <- as.integer(pos)
refs$r_end <- refs$r_start + nchar(refs$region) - 1L
# The near-cutoff twins need the median region length to equal their own.
stopifnot(length(unique(nchar(refs$region))) == 1L)
L <- nchar(refs$region[1])

revcomp <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
# A contig that keeps the 5' flank and the first `frac` of the region: no
# reverse-primer site, so neither the ESV alignment nor the primer fallback can
# reach min_coverage (0.8) when frac < 0.8.
head_part <- function(i, frac) substr(refs$sequence[i], 1L, refs$r_start[i] + floor(frac * L) - 1L)
# A contig wholly 3' of the region (30 bp gap), so it shares no stretch with it.
off_region <- function(i) substr(refs$sequence[i], refs$r_end[i] + 31L, nchar(refs$sequence[i]))

rows <- list(
  list("S1", 1, refs$sequence[1], "spans the region", 120),
  list("S1", 2, revcomp(refs$sequence[2]), "spans the region, reverse complement", 80),
  list("S1", 3, head_part(3, 0.79), "covers 0.79 of the region (below min_coverage 0.8)", 40),
  list("S2", 4, refs$sequence[4], "spans the region", 60),
  list("S2", 3, head_part(3, 0.81), "covers 0.81 of the region (at or above min_coverage 0.8)", 30),
  list("S2", 1, refs$sequence[1], "spans the region; same region sequence as an S1 contig", 15),
  list("S3", 4, off_region(4), "3' of the region only", 25),
  list("S3", 5, off_region(5), "3' of the region only", 10)
)
tab <- do.call(rbind, lapply(seq_along(rows), function(k) {
  x <- rows[[k]]
  i <- x[[2]]
  g <- sub(" .*$", "", refs$species[i])
  data.frame(
    sampleID = x[[1]],
    contig_name = sprintf("FIXTURE_COI.%s.c%06d", x[[1]], k),
    rel_abund = x[[5]],
    acc = refs$accession[i],
    tax = sprintf("k:Metazoa,g:%s,s:%s", g, sub(" ", "_", refs$species[i])),
    percent_id = 100,
    percent_qcov = 100,
    percent_tcov = 100,
    strand_flipped = FALSE,
    baits_pkg_version = "fixture",
    contig_length = nchar(x[[3]]),
    contig_sequence = x[[3]],
    role = x[[4]],
    stringsAsFactors = FALSE
  )
}))
umis <- data.frame(
  sampleID = tab$sampleID, contig_name = tab$contig_name, n_reads = tab$rel_abund,
  n_reads_no_umi = 0L, n_umis = as.integer(ceiling(tab$rel_abund / 4)), umis = "",
  stringsAsFactors = FALSE
)

utils::write.table(tab[, setdiff(names(tab), "role")],
                    file.path(out_dir, "capture_contigs_example.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)
utils::write.table(umis, file.path(out_dir, "capture_contigs_example_umis.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)
Biostrings::writeXStringSet(
  Biostrings::DNAStringSet(stats::setNames(refs$region, paste0(refs$accession, "_Leray"))),
  file.path(out_dir, "capture_region_esvs.fasta")
)
readme <- c(
  "# Capture-contig example (synthetic layout, public sequences)",
  "",
  "Built by `build_capture_contigs_example.R` from public GenBank COI records.",
  "The table follows the jonah.baits export layout; no sequence comes from a real capture run.",
  "",
  "| GenBank accession | Species |", "|---|---|",
  sprintf("| %s | %s |", refs$accession, refs$species),
  "",
  sprintf("Region: the Leray COI amplicon (%d bp), cut from each record by in-silico PCR; these are the study ESVs in `capture_region_esvs.fasta`.", L),
  "",
  "| contig_name | sampleID | role |", "|---|---|---|",
  sprintf("| %s | %s | %s |", tab$contig_name, tab$sampleID, tab$role)
)
writeLines(readme, file.path(out_dir, "capture_contigs_example_README.md"))
cat("Accessions to pin:", paste(sprintf('"%s"', refs$accession), collapse = ", "), "\n")

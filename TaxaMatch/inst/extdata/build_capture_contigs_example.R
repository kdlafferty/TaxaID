# Builds the capture-contig example files in this directory from public GenBank
# COI records. Nothing here comes from a real capture run.
#
#   capture_contigs_example.tsv       contig table in the jonah.baits export layout
#   capture_contigs_example_umis.tsv  matching contig_umis table
#   capture_region_esvs.fasta         the "study ESVs" that define the region
#   capture_contigs_example_README.md accessions and the role of every contig
#
# The region is the Leray COI fragment, located by this script's own primer
# scan: forward mlCOIintF and reverse jgHCO2198 as published by Leray et al.
# (2013, Frontiers in Zoology 10:34), with inosine read as N, at most 15%
# mismatches per primer, both sites required on the plus strand with a
# primer-inclusive span of 365 bp. The region is the 313 bp insert between the
# primers. This is independent of the reverse primer TaxaID stores for
# "COI-Leray", which is not used here.
#
# Run once from the repository root (needs network access to NCBI E-utilities,
# one request per accession, and Biostrings installed):
#   Rscript TaxaMatch/inst/extdata/build_capture_contigs_example.R

out_dir <- file.path("TaxaMatch", "inst", "extdata")
stopifnot(dir.exists(out_dir))

# Public mitochondrial genomes per species, each carrying both primer sites; the
# first one whose window is free of ambiguity codes is used.
pinned <- list(
  "Pisaster ochraceus"            = "NC_042741.1",
  "Strongylocentrotus purpuratus" = "NC_001453.1",
  "Pollicipes polymerus"          = "NC_005936.1",
  "Mytilus trossulus"             = c("NC_007687.1", "AY823625.1", "GU936625.1", "HM462080.1")
)
fwd <- "GGWACWGGWTGAACWGTWTAYCCYCC"                    # mlCOIintF
rev <- gsub("I", "N", "TAIACYTCIGGRTGICCRAARAAYCA")  # jgHCO2198, inosine read as N
rev_rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(rev)))
span_expected <- 365L

parse_fa <- function(txt) {
  l <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  l <- l[nzchar(l)]
  stopifnot(grepl("^>", l[1]))
  toupper(paste(l[-1], collapse = ""))
}

refs <- NULL
use_record <- function(sp, acc) {
  x <- parse_fa(rentrez::entrez_fetch("nuccore", id = acc, rettype = "fasta"))
  Sys.sleep(0.5)
  s <- Biostrings::DNAString(gsub("[^ACGTRYSWKMBDHVN]", "N", x))
  f <- Biostrings::matchPattern(fwd, s, max.mismatch = floor(nchar(fwd) * 0.15), fixed = "subject")
  r <- Biostrings::matchPattern(rev_rc, s, max.mismatch = floor(nchar(rev) * 0.15), fixed = "subject")
  if (length(f) != 1L || length(r) != 1L) {
    stop(sprintf("%s %s: %d fwd and %d rev sites (need 1 each)", sp, acc, length(f), length(r)))
  }
  span <- Biostrings::end(r) - Biostrings::start(f) + 1L
  if (span != span_expected) stop(sprintf("%s %s: primer span %d, expected %d", sp, acc, span, span_expected))
  ins_start <- Biostrings::end(f) + 1L
  ins_end <- Biostrings::start(r) - 1L
  # A contig-sized window: 150 bp 5' of the insert to 600 bp 3' of it.
  w_start <- ins_start - 150L
  w_end <- ins_end + 600L
  if (w_start < 1L || w_end > nchar(x)) stop(sprintf("%s %s: window runs off the record", sp, acc))
  win <- substr(x, w_start, w_end)
  if (!grepl("^[ACGT]+$", win)) {
    cat(sprintf("%-30s %-12s ambiguity code inside the window; next record\n", sp, acc))
    return(NULL)
  }
  cat(sprintf("%-30s %-12s fwd@%d rev_end@%d span %d; window %d-%d\n", sp, acc,
              Biostrings::start(f), Biostrings::end(r), span, w_start, w_end))
  data.frame(accession = acc, species = sp, sequence = win,
             region = substr(x, ins_start, ins_end), stringsAsFactors = FALSE)
}
for (sp in names(pinned)) {
  got <- NULL
  for (acc in pinned[[sp]]) {
    got <- use_record(sp, acc)
    if (!is.null(got)) break
  }
  if (is.null(got)) stop(sprintf("%s: no pinned record has an unambiguous window", sp))
  refs <- rbind(refs, got)
}
refs$r_start <- 151L
refs$r_end <- refs$r_start + nchar(refs$region) - 1L
stopifnot(all(substr(refs$sequence, refs$r_start, refs$r_end) == refs$region))
# The near-cutoff twins need every region the same length (median ESV length).
stopifnot(length(unique(nchar(refs$region))) == 1L)
L <- nchar(refs$region[1])

revcomp <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
# A contig that keeps the 5' flank and the first `frac` of the region: no
# reverse-primer site, so neither the ESV alignment nor a primer fallback can
# reach match_reference_region()'s default min_coverage (0.8) when frac < 0.8.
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
  list("S3", 2, off_region(2), "3' of the region only", 10)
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
  "Built by `build_capture_contigs_example.R` from public GenBank mitochondrial genomes.",
  "The table follows the jonah.baits export layout; no sequence comes from a real capture run.",
  "",
  "| GenBank accession | Species |", "|---|---|",
  sprintf("| %s | %s |", refs$accession, refs$species),
  "",
  sprintf(paste0("Region: the %d bp Leray COI insert, located by the builder's own primer scan with mlCOIintF and ",
                 "jgHCO2198 as published by Leray et al. (2013, Frontiers in Zoology 10:34), inosine read as N, ",
                 "independent of the reverse primer TaxaID stores for COI-Leray. These inserts are the study ESVs ",
                 "in `capture_region_esvs.fasta`. Each contig is a window of its record from 150 bp 5' to 600 bp 3' ",
                 "of the insert."), L),
  "",
  "| contig_name | sampleID | role |", "|---|---|---|",
  sprintf("| %s | %s | %s |", tab$contig_name, tab$sampleID, tab$role)
)
writeLines(readme, file.path(out_dir, "capture_contigs_example_README.md"))
cat("DONE\n")

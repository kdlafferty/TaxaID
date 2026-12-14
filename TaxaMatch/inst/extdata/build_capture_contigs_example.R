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

# Candidates in order of preference; the first five with a usable record are kept.
species <- c("Mytilus californianus", "Pisaster ochraceus", "Strongylocentrotus purpuratus",
             "Pollicipes polymerus", "Hemigrapsus nudus", "Tegula funebralis",
             "Mytilus trossulus", "Pagurus samuelis")
# Pinned accessions, one per species (NA = search). Filled after the first build.
pinned <- rep(NA_character_, length(species))

fetch_one <- function(sp, acc) {
  if (is.na(acc)) {
    # Records long enough to extend well past the region on both sides: a full
    # COI gene or a mitogenome (Folmer-only records end at the region's 3' end).
    q <- sprintf('"%s"[Organism] AND (COI[Gene] OR COX1[Gene]) AND 1200:20000[SLEN]', sp)
    ids <- rentrez::entrez_search("nuccore", q, retmax = 10)$ids
    if (!length(ids)) return(NULL)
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
  if (!is.null(refs) && nrow(refs) == 5L) break
  cand <- fetch_one(species[i], pinned[i])
  Sys.sleep(0.5)
  if (is.null(cand)) {
    cat(sprintf("%-30s no record found\n", species[i]))
    next
  }
  # The region: the Leray COI amplicon, cut by in-silico PCR.
  cut <- TaxaLikely::trim_to_amplicon(
    data.frame(composite_id = cand$accession, sequence = cand$sequence, stringsAsFactors = FALSE),
    barcode_term = "COI-Leray", verbose = FALSE
  )
  # trim_to_amplicon() returns every row and leaves a failed one as deposited:
  # take only rows it actually cut on the sense strand.
  cut <- cut[cut$amplicon_trimmed & cut$amplicon_trim_note == "extracted_via_primer_match_sense_strand", ]
  cand$region <- toupper(cut$sequence[match(cand$accession, cut$composite_id)])
  # regexpr() takes one pattern, so locate each record's own region separately
  cand$pos <- mapply(function(p, x) if (is.na(p)) NA_integer_ else as.integer(regexpr(p, x, fixed = TRUE)),
                     cand$region, cand$sequence, USE.NAMES = FALSE)
  # need the region on the plus strand with >= 150 bp 5' and >= 330 bp 3' of it
  ok <- which(!is.na(cand$pos) & cand$pos > 150L &
                nchar(cand$sequence) - (cand$pos + nchar(cand$region) - 1L) >= 330L)
  # Keep a contig-sized window: 150 bp 5' of the region to 600 bp 3' of it.
  # Ambiguity codes are judged on the window, not on a whole mitogenome.
  win <- rep(NA_character_, nrow(cand))
  for (j in ok) {
    w <- substr(cand$sequence[j], cand$pos[j] - 150L,
                min(nchar(cand$sequence[j]), cand$pos[j] + nchar(cand$region[j]) - 1L + 600L))
    if (grepl("^[ACGT]+$", w) && grepl("^[ACGT]+$", cand$region[j])) win[j] <- w
  }
  cat(sprintf("%-30s fetched %d, region cut %d, on plus strand %d, flanked %d, unambiguous %d\n",
              species[i], nrow(cand), sum(!is.na(cand$region)), sum(!is.na(cand$pos) & cand$pos > 0L),
              length(ok), sum(!is.na(win))))
  keep <- which(!is.na(win))
  if (!length(keep)) next
  r <- cand[keep[1], c("accession", "species", "region")]
  r$sequence <- win[keep[1]]
  refs <- rbind(refs, r[, c("accession", "species", "sequence", "region")])
}
if (is.null(refs) || nrow(refs) < 5L) stop("fewer than 5 species with a usable COI record")
pos <- mapply(function(p, x) as.integer(regexpr(p, x, fixed = TRUE)), refs$region, refs$sequence,
              USE.NAMES = FALSE)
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

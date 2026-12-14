# trim_to_amplicon() with coi-leray on a 365 bp primer-to-primer product, the length of the real Leray product
# (D. melanogaster NC_001709.1 1834-2198; 754 of 761 CI GenBank references with both sites spanned 360-369 bp).
# Written BEFORE the registry fix (2026-12-10): fails while coi-leray's amplicon_range is primer-inclusive (span 402-422).
# The first test uses the real D. melanogaster record; the second a synthetic insert between concrete instances of the
# registered degenerate primers.

.lr_rc <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
.lr_ins <- function(n, seed) { set.seed(seed); paste(sample(c("A", "C", "G", "T"), n, replace = TRUE), collapse = "") }
.lr_trim <- function(s) trim_to_amplicon(data.frame(composite_id = "planted", sequence = s, stringsAsFactors = FALSE),
                                         barcode_term = "coi-leray", verbose = FALSE)
.lr_f <- "GGAACAGGATGAACAGTATACCCCCC"   # GGWACWGGWTGAACWGTWTAYCCYCC, W = A, Y = C
.lr_r <- "TAAACTTCAGGGTGACCAAAAAACCA"   # one concrete instance of TANACYTCNGGRTGNCCRAARAAYCA (jgHCO2198, I as N)

test_that("[new path] the real Drosophila melanogaster Leray product (365 bp) is extracted from a 965 bp reference", {
  skip_if_not_installed("Biostrings")
  # GenBank U37541.1 (D. melanogaster mitochondrion, the source record of RefSeq NC_001709.1), positions 1534-2498, read
  # from a local core_nt with blastdbcmd. mlCOIintF sits at 1834-1859 (1 mismatch), the reverse (jgHCO2198) site at 2173-2198.
  s <- readLines(test_path("fixtures", "leray_U37541_1534_2498.txt"))
  expect_identical(nchar(s), 965L)
  out <- .lr_trim(s)
  expect_true(out$amplicon_trimmed)
  expect_identical(nchar(out$sequence), 365L)
  expect_identical(out$sequence, substr(s, 301L, 665L))
})

test_that("[new path] the observed 359 bp product (307 bp insert) is extracted; a 420 bp product (368 bp insert) is not", {
  skip_if_not_installed("Biostrings")
  for (n in c(307L, 368L)) {
    amp <- paste0(.lr_f, .lr_ins(n, 34L), .lr_rc(.lr_r))
    out <- .lr_trim(paste0(.lr_ins(300L, 35L), amp, .lr_ins(300L, 36L)))
    expect_identical(out$amplicon_trimmed, n == 307L, info = n)
  }
})

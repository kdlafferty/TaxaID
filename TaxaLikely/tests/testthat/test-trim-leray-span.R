# trim_to_amplicon() with coi-leray on a 365 bp primer-to-primer product, the length of the real Leray product
# (D. melanogaster NC_001709.1 1834-2198; 754 of 761 CI GenBank references with both sites spanned 360-369 bp).
# Written BEFORE the registry fix (2026-12-10): fails while coi-leray's amplicon_range is primer-inclusive (span 402-422).
# Synthetic insert; the primers are concrete instances of the registered degenerate pair.

.lr_rc <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
.lr_ins <- function(n, seed) { set.seed(seed); paste(sample(c("A", "C", "G", "T"), n, replace = TRUE), collapse = "") }
.lr_trim <- function(s) trim_to_amplicon(data.frame(composite_id = "planted", sequence = s, stringsAsFactors = FALSE),
                                         barcode_term = "coi-leray", verbose = FALSE)
.lr_f <- "GGAACAGGATGAACAGTATACCCCCC"   # GGWACWGGWTGAACWGTWTAYCCYCC, W = A, Y = C
.lr_r <- "TAAACTTCAGGGTGACCAAAAAACCA"   # TAAACTTCAGGGTGACCAAARAAYCA, R = A, Y = C

test_that("[new path] a 365 bp Leray product (313 bp insert) inside an over-length reference is extracted", {
  skip_if_not_installed("Biostrings")
  amp <- paste0(.lr_f, .lr_ins(313L, 31L), .lr_rc(.lr_r))
  expect_identical(nchar(amp), 365L)
  out <- .lr_trim(paste0(.lr_ins(300L, 32L), amp, .lr_ins(300L, 33L)))   # 965 bp > max_len 900
  expect_true(out$amplicon_trimmed)
  expect_identical(out$sequence, amp)
})

test_that("[new path] the observed 359 bp product (307 bp insert) is extracted; a 420 bp product (368 bp insert) is not", {
  skip_if_not_installed("Biostrings")
  for (n in c(307L, 368L)) {
    amp <- paste0(.lr_f, .lr_ins(n, 34L), .lr_rc(.lr_r))
    out <- .lr_trim(paste0(.lr_ins(300L, 35L), amp, .lr_ins(300L, 36L)))
    expect_identical(out$amplicon_trimmed, n == 307L, info = n)
  }
})

# trim_to_amplicon() bounds fix and the shared primer-matching helper
# (spec_kevin_A_B_C v13, V15.2/V16; plan item 2a). Written BEFORE the code.
# Test names tagged "[new path]" fail on the unchanged code; "[regression]"
# tests pass both before and after.
#
# A reference that begins (or ends) inside a primer site: with
# max_mismatch_rate 0.15 (3 of 21 bases for the MiFish-U forward primer),
# Biostrings::matchPattern() reports the partial site as an "out of limits"
# hit whose start is < 1 (or whose end is past the sequence). Before the fix,
# that span reaches subseq(), which stops with "Invalid sequence coordinates"
# (the Mugu 12S training reference OR871681 stopped the reference census this
# way). Sequences here are synthetic; no study sequence is stored.

.bf_fwd <- "GTCGGTAAAACTCGTGCCAGC"
.bf_rev <- "CATAGTGGGGTATCTAATCCCAGTTTG"
.bf_interior <- paste0(strrep("AAACCCGGGTTT", 14L), "AAAAA") # 21 + 173 + 27 = 221 bp span
.bf_rc <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
.bf_trim <- function(s) {
  trim_to_amplicon(data.frame(composite_id = "planted", sequence = s, stringsAsFactors = FALSE),
                   barcode_term = "MiFishU", verbose = FALSE)
}

test_that("[new path] a reference starting inside the forward primer returns a note instead of stopping", {
  skip_if_not_installed("Biostrings")
  s <- paste0(substring(.bf_fwd, 4L), .bf_interior, .bf_rc(.bf_rev), strrep("A", 300L))
  out <- expect_no_error(.bf_trim(s))
  expect_false(out$amplicon_trimmed)
  expect_identical(out$amplicon_trim_note, "primers_not_found_or_implausible_span")
  expect_identical(out$sequence, s)
})

test_that("[new path] a reference ending inside the reverse primer returns a note instead of stopping", {
  skip_if_not_installed("Biostrings")
  rc <- .bf_rc(.bf_rev)
  s <- paste0(strrep("N", 300L), .bf_fwd, .bf_interior, substring(rc, 1L, nchar(rc) - 3L))
  out <- expect_no_error(.bf_trim(s))
  expect_false(out$amplicon_trimmed)
  expect_identical(out$amplicon_trim_note, "primers_not_found_or_implausible_span")
})

test_that("[new path] a partial primer at the start no longer hides a full primer site further on", {
  skip_if_not_installed("Biostrings")
  amp <- paste0(.bf_fwd, .bf_interior, .bf_rc(.bf_rev))
  s <- paste0(substring(.bf_fwd, 4L), strrep("N", 50L), amp, strrep("A", 300L))
  out <- .bf_trim(s)
  expect_true(out$amplicon_trimmed)
  expect_identical(out$sequence, amp)
})

test_that("[regression] a reference with a full forward primer is still trimmed", {
  skip_if_not_installed("Biostrings")
  amp <- paste0(.bf_fwd, .bf_interior, .bf_rc(.bf_rev))
  out <- .bf_trim(paste0(strrep("N", 30L), amp, strrep("A", 300L)))
  expect_true(out$amplicon_trimmed)
  expect_identical(out$sequence, amp)
  expect_identical(out$amplicon_trim_note, "extracted_via_primer_match_sense_strand")
})

test_that("[new path] ONE primer-matching implementation: TaxaLikely delegates to TaxaMatch's", {
  skip_if_not_installed("Biostrings")
  # TaxaLikely keeps no copy of its own (it calls TaxaMatch's internal, as it already does for the screen helpers)
  expect_false(exists(".extract_amplicon_one", envir = asNamespace("TaxaLikely"), inherits = FALSE))
  # and trim_to_amplicon() returns exactly what the shared helper returns, on every planted case
  amp <- paste0(.bf_fwd, .bf_interior, .bf_rc(.bf_rev))
  cases <- c(
    full = paste0(strrep("N", 30L), amp, strrep("A", 300L)),
    antisense = .bf_rc(paste0(strrep("N", 30L), amp, strrep("A", 300L))),
    overhang = paste0(substring(.bf_fwd, 4L), .bf_interior, .bf_rc(.bf_rev), strrep("A", 300L)),
    partial_then_full = paste0(substring(.bf_fwd, 4L), strrep("N", 50L), amp, strrep("A", 300L)),
    absent = strrep("ACGT", 100L)
  )
  for (nm in names(cases)) {
    tl <- .bf_trim(cases[[nm]])
    # MiFish-U: span = amplicon_range + both primers (163-185 + 48); mismatches floor(21 x 0.15) = 3, floor(27 x 0.15) = 4
    ex <- TaxaMatch:::.extract_amplicon_one_tm(cases[[nm]], .bf_fwd, .bf_rc(.bf_rev), fwd_max_mm = 3L, rev_max_mm = 4L,
                                               min_len = 163L + 48L, max_len = 185L + 48L)
    expect_identical(tl$amplicon_trimmed, ex$trimmed, info = nm)
    expect_identical(tl$amplicon_trim_note, ex$note, info = nm)
    if (ex$trimmed) expect_identical(tl$sequence, ex$sequence, info = nm)
  }
})

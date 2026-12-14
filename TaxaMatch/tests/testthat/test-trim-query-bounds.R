# In-bounds primer hits in the shared primer matcher .extract_amplicon_one_tm()
# (also used by TaxaLikely::trim_to_amplicon(); plan item 2a). Written BEFORE the code.
# "[new path]" tests fail on the unchanged code; "[regression]" tests pass before and after.
#
# Biostrings::matchPattern() with max.mismatch > 0 can report a partial primer
# site at a sequence end as an "out of limits" hit (start < 1, or end past the
# sequence). The unchanged code takes min(start) over ALL hits, so such a hit
# masks a real, full primer site further along, and the post-hoc bounds guard
# then drops the whole strand. Synthetic sequences only.

.qb_fwd <- "GTCGGTAAAACTCGTGCCAGC"
.qb_rev <- "CATAGTGGGGTATCTAATCCCAGTTTG"
.qb_interior <- paste0(strrep("AAACCCGGGTTT", 14L), "AAAAA")
.qb_rc <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
.qb_one <- function(s, strip = FALSE) {
  .extract_amplicon_one_tm(s, .qb_fwd, .qb_rc(.qb_rev), fwd_max_mm = 3L, rev_max_mm = 4L,
                           min_len = 163L + 48L, max_len = 185L + 48L, strip_primers = strip)
}

test_that("[new path] a partial forward primer at the start no longer masks the full site further on", {
  skip_if_not_installed("Biostrings")
  amp <- paste0(.qb_fwd, .qb_interior, .qb_rc(.qb_rev))
  s <- paste0(substring(.qb_fwd, 4L), strrep("N", 50L), amp, strrep("A", 300L))
  r <- .qb_one(s)
  expect_true(r$trimmed)
  expect_identical(r$sequence, amp)
  expect_identical(.qb_one(s, strip = TRUE)$sequence, .qb_interior)
  # and through the vectorised query trimmer (primer-stripped by default)
  out <- .trim_queries_to_amplicon(s, barcode_term = "MiFishU", verbose = FALSE)
  expect_identical(as.character(out), .qb_interior)
  expect_true(attr(out, "trimmed"))
})

test_that("[regression] a partial reverse primer past the end does not displace the full site before it", {
  skip_if_not_installed("Biostrings")
  rc <- .qb_rc(.qb_rev)
  amp <- paste0(.qb_fwd, .qb_interior, rc)
  # the full reverse site, then 20 bases, then a partial reverse site running off the end
  s <- paste0(strrep("N", 300L), amp, strrep("A", 20L), substring(rc, 1L, nchar(rc) - 3L))
  r <- .qb_one(s)
  expect_true(r$trimmed)
  expect_identical(r$sequence, amp)
})

test_that("[regression] a reference that starts inside the forward primer is still left untrimmed, with a note", {
  skip_if_not_installed("Biostrings")
  s <- paste0(substring(.qb_fwd, 4L), .qb_interior, .qb_rc(.qb_rev), strrep("A", 300L))
  r <- expect_no_error(.qb_one(s))
  expect_false(r$trimmed)
  expect_identical(r$note, "primers_not_found_or_implausible_span")
})

test_that("[regression] full primer sites on either strand are still extracted", {
  skip_if_not_installed("Biostrings")
  amp <- paste0(.qb_fwd, .qb_interior, .qb_rc(.qb_rev))
  g <- paste0(strrep("N", 30L), amp, strrep("A", 300L))
  expect_identical(.qb_one(g)$sequence, amp)
  r <- .qb_one(.qb_rc(g))
  expect_identical(r$sequence, amp)
  expect_identical(r$note, "extracted_via_primer_match_antisense_strand")
})

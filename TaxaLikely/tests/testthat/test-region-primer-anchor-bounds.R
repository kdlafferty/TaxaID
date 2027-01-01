# match_reference_region()'s primer fallback (.region_primer_anchor()) and
# out-of-limits primer hits (plan item 2a'). Written BEFORE the code.
# "[new path]" tests fail on the unchanged code; "[regression]" tests pass before and after.
#
# The fallback anchors on ONE primer site, so a partial site at a record's end
# is real information there (it marks where the region starts in a record that
# begins inside the primer) and is kept. What it must not do is let such a
# partial hit win over a FULL site further along: in-bounds hits are preferred
# whenever there are any. Synthetic sequences only.

.pa_fwd <- "GTCGGTAAAACTCGTGCCAGC"
.pa_rev <- "CATAGTGGGGTATCTAATCCCAGTTTG"
.pa_interior <- paste0(strrep("AAACCCGGGTTT", 14L), "AAAAA") # 173 bp
.pa_rc <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
.pa_anchor <- function(s) {
  # ESVs WITHOUT primers, so the anchored span is the region between the sites
  esv <- Biostrings::DNAStringSet(rep(.pa_interior, 5L))
  .region_primer_anchor(s, list(fwd = .pa_fwd, rev = .pa_rev), esv, region_len = nchar(.pa_interior),
                        max_mismatch_rate = 0.15)
}

test_that("[new path] a partial forward site at the start does not displace the full site further on", {
  skip_if_not_installed("Biostrings")
  # 1-18 partial forward primer | 19-68 N | 69-89 forward primer | 90-262 region | 263-289 reverse site | tail
  s <- paste0(substring(.pa_fwd, 4L), strrep("N", 50L), .pa_fwd, .pa_interior, .pa_rc(.pa_rev), strrep("A", 100L))
  a <- .pa_anchor(s)
  expect_identical(c(a$start, a$end), c(90L, 262L))
  expect_false(a$rc)
})

test_that("[regression] a record that begins inside the forward primer is still anchored on that partial site", {
  skip_if_not_installed("Biostrings")
  # 1-18 partial forward primer | 19-191 region | 192-218 reverse site | tail
  s <- paste0(substring(.pa_fwd, 4L), .pa_interior, .pa_rc(.pa_rev), strrep("A", 100L))
  a <- .pa_anchor(s)
  expect_identical(c(a$start, a$end), c(19L, 191L))
})

test_that("[regression] full sites on both ends anchor the region between them", {
  skip_if_not_installed("Biostrings")
  s <- paste0(strrep("N", 40L), .pa_fwd, .pa_interior, .pa_rc(.pa_rev), strrep("A", 100L))
  a <- .pa_anchor(s)
  expect_identical(c(a$start, a$end), c(62L, 234L))
})

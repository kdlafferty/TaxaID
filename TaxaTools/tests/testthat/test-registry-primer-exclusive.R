# barcode_primer_defaults: every amplicon_range is the PRIMER-EXCLUSIVE insert (2026-12-10). Written BEFORE the code.
# trim_to_amplicon() and trim_query_to_amplicon() add both primers' lengths to amplicon_range to get the matched span, so a
# primer-inclusive range is counted twice and rejects every real product. CI item 6 found it on coi-leray: 761 of 761 real
# GenBank references with both Leray sites spanned 359-399 bp (754 at 360-369), while the accepted span was 402-422.
# "[new path]" tests fail before the fix.

# The real full PCR products each entry's own reference note reports (primer-inclusive, measured on a real genome).
.full_product <- c("coi-folmer" = 709L,   # Drosophila melanogaster NC_001709.1, positions 1490-2198
                   "coi-leray" = 365L,    # D. melanogaster NC_001709.1, 1834-2198 (313 bp insert, Leray et al. 2013)
                   "cytb-kocher" = 358L,  # human NC_012920.1
                   "16s-palumbi" = 590L,  # human NC_012920.1
                   "rbcla" = 599L,        # Arabidopsis thaliana NC_000932.1
                   "matk-kim" = 874L,     # A. thaliana NC_000932.1
                   "mifish-u" = 221L)     # Danio rerio / Cyprinus carpio mitogenomes (trim_to_amplicon's note)

test_that("[new path] each real full product, less both primers, lies inside the registered amplicon_range", {
  for (k in names(.full_product)) {
    e <- barcode_primer_defaults[[k]]
    ins <- .full_product[[k]] - nchar(e$fwd) - nchar(e$rev)
    expect_true(ins >= e$amplicon_range[1] && ins <= e$amplicon_range[2],
                info = sprintf("%s: insert %d vs amplicon_range %d-%d", k, ins, e$amplicon_range[1], e$amplicon_range[2]))
  }
})

test_that("[new path] coi-leray's range holds the 313 bp Leray fragment and excludes the 365 bp primer-inclusive product", {
  r <- barcode_primer_defaults[["coi-leray"]]$amplicon_range
  expect_true(313L >= r[1] && 313L <= r[2])
  expect_false(365L >= r[1] && 365L <= r[2])
})

test_that("[new path] trnl-taberlet's range is the paper's P6 loop, 10-143 bp, primers excluded", {
  expect_identical(barcode_primer_defaults[["trnl-taberlet"]]$amplicon_range, c(10L, 143L))
})

test_that("[regression] the primer sequences and the primer-exclusive entries are unchanged", {
  expect_identical(barcode_primer_defaults[["coi-leray"]]$fwd, "GGWACWGGWTGAACWGTWTAYCCYCC")
  expect_identical(barcode_primer_defaults[["coi-leray"]]$rev, "TAAACTTCAGGGTGACCAAARAAYCA")
  expect_identical(barcode_primer_defaults[["mifish-u"]]$amplicon_range, c(163L, 185L))
  expect_identical(barcode_primer_defaults[["mifish-e"]]$amplicon_range, c(170L, 185L))
  expect_identical(barcode_primer_defaults[["18s-v9"]]$amplicon_range, c(85L, 200L))
  for (k in c("wilder-rv", "wilder-lm", "wilder-wv", "wilder-lg", "wilder-lx"))
    expect_true(is.integer(barcode_primer_defaults[[k]]$amplicon_range), info = k)
  expect_identical(barcode_primer_defaults[["wilder-wv"]]$amplicon_range, c(66L, 95L))
})

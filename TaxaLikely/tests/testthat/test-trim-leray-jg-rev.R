# trim_to_amplicon() with coi-leray on a real public COI record whose reverse site matches jgHCO2198 (Geller et al. 2013),
# the reverse primer Leray et al. (2013) published with mlCOIintF, but NOT Meyer's dgHCO2198 at the default 15% mismatch
# rate. Written BEFORE the registry change (2026-12-14): fails while coi-leray's rev is dgHCO2198.
#
# Record: GenBank DQ021906.1, Pisaster ochraceus COI, partial cds, 1391 bp (whole record), fetched from NCBI nuccore
# 2026-12-14 into fixtures/leray_jg_DQ021906.txt. mlCOIintF sits at 300-325 (2 mismatches). The reverse site, as the reverse
# complement, is at 639-664: 0 mismatches to jgHCO2198 with inosine read as N, but 4 to dgHCO2198, over the floor(26 * 0.15)
# = 3 allowed. Product 300-664 = 365 bp primer to primer (313 bp insert, inside amplicon_range 298-318).

test_that("[new path] the Leray product of Pisaster ochraceus DQ021906.1 (jgHCO2198 site only) is extracted", {
  skip_if_not_installed("Biostrings")
  s <- readLines(test_path("fixtures", "leray_jg_DQ021906.txt"))
  expect_identical(nchar(s), 1391L)
  out <- trim_to_amplicon(data.frame(composite_id = "DQ021906.1", sequence = s, stringsAsFactors = FALSE),
                          barcode_term = "coi-leray", verbose = FALSE)
  expect_true(out$amplicon_trimmed)
  expect_identical(nchar(out$sequence), 365L)
  expect_identical(out$sequence, substr(s, 300L, 664L))
})

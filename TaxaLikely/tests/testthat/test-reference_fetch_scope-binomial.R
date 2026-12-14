# reference_fetch_scope(): lineage fallback for the pool (plan item 2c follow-up, from the 2d dry run). Written BEFORE the code.
# final7's prior table has no genus for 221 of its 383 pool binomials (cabezon among them), so the pool added nothing for them.
# "[new path]" tests fail on 96f15bb7; the "[regression]" test passes before and after. Synthetic names only.

.fb_match <- data.frame(genus = c("Sebastes", "Atherinops", "Embiotoca"), family = c("Sebastidae", "Atherinopsidae", "Embiotocidae"),
                        stringsAsFactors = FALSE)

test_that("[new path] rank genus: a binomial with no genus in the lineage takes its first word, counted in the report", {
  pr <- data.frame(taxon_name = c("Scorpaenichthys marmoratus", "Girella nigricans", "Sebastes carnatus", "Hermosilla azurea",
                                  "Gobiidae sp. A"),
                   prior_branch = "kernel_estimated", stringsAsFactors = FALSE)
  # cabezon's genus is NA and Girella's is empty in the lineage; Hermosilla azurea is missing from it altogether;
  # Sebastes carnatus is filed under a DIFFERENT genus, which is kept (counted, never overwritten)
  tx <- data.frame(taxon_name = c("Scorpaenichthys marmoratus", "Girella nigricans", "Sebastes carnatus", "Gobiidae sp. A"),
                   genus = c(NA, "", "Sebastodes", NA), stringsAsFactors = FALSE)
  out <- suppressMessages(reference_fetch_scope(.fb_match, priors = pr, scope = "pool", rank = "genus", taxonomy = tx))
  pool <- attr(out, "report")[attr(out, "report")$from == "pool", ]
  expect_identical(pool$taxon, c("Scorpaenichthys", "Girella", "Sebastodes", "Hermosilla", NA))
  expect_identical(pool$lineage, c("genus_from_binomial", "genus_from_binomial", "taxonomy", "genus_from_binomial", NA))
  expect_identical(pool$status, c("added", "added", "added", "added", "unmapped"))
  expect_identical(attr(attr(out, "report"), "lineage_counts"), c(genus_from_binomial = 3L, genus_disagrees_binomial = 1L))
  expect_true(all(c("Scorpaenichthys", "Girella", "Hermosilla", "Sebastodes") %in% as.vector(out)))
  expect_message(reference_fetch_scope(.fb_match, priors = pr, scope = "pool", rank = "genus", taxonomy = tx),
                 "3 pool species took their genus from the binomial")
})

test_that("[new path] rank family: an NA family is unmapped, never guessed", {
  pr <- data.frame(taxon_name = c("Scorpaenichthys marmoratus", "Girella nigricans"), prior_branch = "kernel_estimated",
                   stringsAsFactors = FALSE)
  tx <- data.frame(taxon_name = pr$taxon_name, family = c(NA, "Kyphosidae"), stringsAsFactors = FALSE)
  out <- suppressMessages(reference_fetch_scope(.fb_match, priors = pr, scope = "pool", rank = "family", taxonomy = tx))
  pool <- attr(out, "report")[attr(out, "report")$from == "pool", ]
  expect_identical(pool$status, c("unmapped", "added"))
  expect_identical(pool$lineage, c(NA, "taxonomy"))
  expect_identical(attr(attr(out, "report"), "lineage_counts"), c(genus_from_binomial = 0L, genus_disagrees_binomial = 0L))
})

test_that("[regression] a complete lineage gives the same taxa as before", {
  pr <- data.frame(taxon_name = c("Girella nigricans", "Sebastes carnatus"), prior_branch = "kernel_estimated",
                   stringsAsFactors = FALSE)
  tx <- data.frame(taxon_name = pr$taxon_name, genus = c("Girella", "Sebastes"), stringsAsFactors = FALSE)
  out <- suppressMessages(reference_fetch_scope(.fb_match, priors = pr, scope = "pool", rank = "genus", taxonomy = tx))
  expect_identical(as.vector(out), c("Sebastes", "Atherinops", "Embiotoca", "Girella"))
  expect_identical(attr(out, "report")$status[attr(out, "report")$from == "pool"], c("added", "already_in_hits"))
})

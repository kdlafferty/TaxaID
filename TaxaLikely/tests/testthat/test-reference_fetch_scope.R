# reference_fetch_scope() (plan item 2c). Written BEFORE the code.
# "[new path]" tests fail before the function exists; "[regression]" tests pass before and after.
# Synthetic taxa only.

# Today's list, exactly as the taxa_to_refs.R snippet builds it.
.today <- function(m, rank) { x <- unique(m[[rank]]); x[!is.na(x) & nchar(x) > 0L] }

# Hits deliberately out of alphabetical order, with a duplicate, an NA and an empty string.
.fs_match <- data.frame(
  species = c("Sebastes mystinus", "Atherinops affinis", "Sebastes atrovirens", NA, "Embiotoca jacksoni", "X y"),
  genus   = c("Sebastes", "Atherinops", "Sebastes", NA, "Embiotoca", ""),
  family  = c("Sebastidae", "Atherinopsidae", "Sebastidae", NA, "Embiotocidae", ""),
  stringsAsFactors = FALSE)

# Pool: one species whose genus is already a hit, two new genera (one in a new family), one species
# missing from the taxonomy, one transport row and one resident_undetected row in new genera.
.fs_priors <- data.frame(
  taxon_name   = c("Sebastes carnatus", "Girella nigricans", "Hermosilla azurea", "Gobiidae sp. A",
                   "Oncorhynchus mykiss", "Paralabrax clathratus"),
  prior_branch = c("kernel_estimated", "kernel_estimated", "kernel_estimated", "kernel_estimated",
                   "transport", "resident_undetected"),
  stringsAsFactors = FALSE)
.fs_tax <- data.frame(
  taxon_name = c("Sebastes carnatus", "Girella nigricans", "Hermosilla azurea", "Oncorhynchus mykiss",
                 "Paralabrax clathratus"),
  genus  = c("Sebastes", "Girella", "Hermosilla", "Oncorhynchus", "Paralabrax"),
  family = c("Sebastidae", "Kyphosidae", "Kyphosidae", "Salmonidae", "Serranidae"),
  stringsAsFactors = FALSE)

test_that("[new path] scope 'hits' is identical() to today's list, for genus and family, with or without priors", {
  for (rk in c("genus", "family")) {
    expect_identical(reference_fetch_scope(.fs_match, rank = rk), .today(.fs_match, rk), info = rk)
    expect_identical(reference_fetch_scope(.fs_match, priors = .fs_priors, scope = "hits", rank = rk,
                                           taxonomy = .fs_tax), .today(.fs_match, rk), info = rk)
  }
  # the default rank is genus
  expect_identical(reference_fetch_scope(.fs_match), .today(.fs_match, "genus"))
})

test_that("[new path] scope 'pool' without priors is identical() to today's list", {
  expect_identical(reference_fetch_scope(.fs_match, scope = "pool", rank = "family", taxonomy = .fs_tax),
                   .today(.fs_match, "family"))
})

test_that("[new path] scope 'pool' appends the pool's new taxa after the hits, sorted, and reports every pool species", {
  # expect_message() returns the condition, not the value: assign inside it
  expect_message(out <- reference_fetch_scope(.fs_match, priors = .fs_priors, scope = "pool", rank = "genus",
                                              taxonomy = .fs_tax), "Gobiidae sp. A")
  expect_identical(as.vector(out), c("Sebastes", "Atherinops", "Embiotoca", "Girella", "Hermosilla",
                                     "Oncorhynchus", "Paralabrax"))
  rep <- attr(out, "report")
  expect_s3_class(rep, "data.frame")
  expect_identical(names(rep), c("taxon", "from", "species", "status", "lineage"))
  hits <- rep[rep$from == "hits", ]
  expect_identical(hits$taxon, c("Sebastes", "Atherinops", "Embiotoca"))
  expect_true(all(hits$status == "hit") && all(is.na(hits$species)))
  pool <- rep[rep$from == "pool", ]
  expect_identical(pool$species, .fs_priors$taxon_name)
  expect_identical(pool$status, c("already_in_hits", "added", "added", "unmapped", "added", "added"))
  expect_identical(pool$taxon, c("Sebastes", "Girella", "Hermosilla", NA, "Oncorhynchus", "Paralabrax"))
  # family rank: two pool species share one new family, which appears once
  fam <- suppressMessages(reference_fetch_scope(.fs_match, priors = .fs_priors, scope = "pool", rank = "family",
                                                taxonomy = .fs_tax))
  expect_identical(as.vector(fam), c("Sebastidae", "Atherinopsidae", "Embiotocidae", "Kyphosidae", "Salmonidae",
                                     "Serranidae"))
})

test_that("[new path] in_stratum_only keeps only kernel_estimated pool rows and reports the others", {
  out <- suppressMessages(reference_fetch_scope(.fs_match, priors = .fs_priors, scope = "pool", rank = "genus",
                                                in_stratum_only = TRUE, taxonomy = .fs_tax))
  expect_identical(as.vector(out), c("Sebastes", "Atherinops", "Embiotoca", "Girella", "Hermosilla"))
  pool <- attr(out, "report")[attr(out, "report")$from == "pool", ]
  expect_identical(pool$status, c("already_in_hits", "added", "added", "unmapped", "not_kernel_estimated",
                                  "not_kernel_estimated"))
  bad <- .fs_priors; bad$prior_branch[1] <- "kernel"
  expect_error(reference_fetch_scope(.fs_match, priors = bad, scope = "pool", in_stratum_only = TRUE,
                                     taxonomy = .fs_tax), "Unrecognised prior_branch value\\(s\\): kernel")
  expect_error(reference_fetch_scope(.fs_match, priors = .fs_priors[, "taxon_name", drop = FALSE], scope = "pool",
                                     in_stratum_only = TRUE, taxonomy = .fs_tax), "prior_branch")
})

test_that("[new path] bad inputs stop with a message naming the problem", {
  expect_error(reference_fetch_scope(.fs_match, priors = .fs_priors, scope = "pool"), "taxonomy")
  expect_error(reference_fetch_scope(.fs_match[, "species", drop = FALSE]), "genus")
  expect_error(reference_fetch_scope(.fs_match, priors = .fs_priors, scope = "pool", taxonomy = .fs_tax,
                                     taxon_col = "species"), "species")
  expect_error(reference_fetch_scope(.fs_match, priors = .fs_priors, scope = "pool",
                                     taxonomy = .fs_tax[, c("taxon_name", "family")]), "genus")
  dup <- rbind(.fs_tax, data.frame(taxon_name = "Girella nigricans", genus = "Girellops", family = "Kyphosidae"))
  expect_error(reference_fetch_scope(.fs_match, priors = .fs_priors, scope = "pool", taxonomy = dup),
               "Girella nigricans")
  expect_error(reference_fetch_scope(.fs_match, priors = list(priors = .fs_priors), scope = "pool",
                                     taxonomy = .fs_tax), "data frame")
  expect_error(reference_fetch_scope(.fs_match, in_stratum_only = NA), "in_stratum_only")
})

test_that("[regression] fetch_ncbi_reference_sequences() keeps its formals (no new argument on existing functions)", {
  expect_identical(names(formals(fetch_ncbi_reference_sequences)), c(
    "taxa", "barcode_term", "rank_system", "min_len", "max_len", "max_per_species", "max_per_genus",
    "priority_taxa", "max_sequences", "min_per_taxon", "blacklist_regex", "min_date", "max_date", "cache_dir",
    "ncbi_api_key", "include_location", "keep_out_of_range", "max_out_of_range_per_species",
    "max_out_of_range_len", "count_attempts", "on_count_failure", "evict_unreachable_cache", "taxa_lineage",
    "dry_run"))
})

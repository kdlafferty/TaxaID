# S7 reader piece 2a (12-16, spec §2.2): roles, definition-named targets, value containment, composite keys and the
# partition rule, on REAL PISCO slices (fixtures/dataone/README.md) plus planted failure cases. Pure functions, offline.
.csv <- function(f) utils::read.csv(testthat::test_path("fixtures", "dataone", f), colClasses = "character", na.strings = "NA",
                                    check.names = FALSE)
fish <- .csv("pisco_fish_head.csv"); tax <- .csv("pisco_taxonomy.csv"); sites <- .csv("pisco_sites_subset.csv")
FISH <- "PISCO kelp forest fish data"; TAX <- "PISCO taxonomic lookup table"; SITE <- "PISCO kelp forest site lookup table"

test_that("roles: fish = observation (has a count), sites = location (lat/lon), taxonomy = code (rank columns)", {
  m <- TaxaFetch:::.default_dwc_map
  expect_identical(TaxaFetch:::.rel_role(fish, m), "observation")
  expect_identical(TaxaFetch:::.rel_role(sites, m), "location")
  expect_identical(TaxaFetch:::.rel_role(tax, m), "code")
})

test_that("attribute definitions name the target tables (real PISCO EML wording)", {
  defs <- data.frame(column = c("site", "classcode", "count"), definition = c(
    "The unique site where the survey was performed (as defined in the site table).",
    "The unique taxonomic classification code that is being counted, as defined in the taxonomic table.",
    "The count is the number of individuals of a given classcode"), stringsAsFactors = FALSE)
  t <- TaxaFetch:::.rel_def_targets(defs, c(FISH, TAX, SITE), self = FISH)
  expect_identical(t$target[match(c("site", "classcode"), t$column)], c(SITE, TAX))
  expect_false("count" %in% t$column)
})

test_that("fish -> sites: the composite key campus+method+survey_year+site, fully contained, the site table unique on it", {
  k <- TaxaFetch:::.rel_keys(fish, FISH, sites)
  expect_setequal(k$obs_cols, c("campus", "method", "survey_year", "site"))
  expect_gte(k$containment, 0.95)
  expect_null(k$partition)
})

test_that("fish -> taxonomy (REAL): campus+classcode is already unique (codes are distinct across sample types), so no partition", {
  k <- TaxaFetch:::.rel_keys(fish, FISH, tax)
  expect_setequal(k$obs_cols, c("campus", "classcode"))
  expect_null(k$partition)
})

test_that("PLANTED partition: a code shared by FISH and SWATH rows is resolved by sample_type == FISH (a token of the entity name)", {
  tax2 <- rbind(tax, transform(tax[tax$sample_type == "FISH", , drop = FALSE][1, ], sample_type = "SWATH", Species = "planted"))
  k <- TaxaFetch:::.rel_keys(fish, FISH, tax2)
  expect_identical(k$partition, list(column = "sample_type", value = "FISH"))
  expect_false(anyDuplicated(k$target[, c("campus", "classcode")]) > 0)
})

test_that("PLANTED: a code table not unique on the key and with no partition column stops and lists duplicate keys", {
  bad <- data.frame(classcode = c("AAA", "AAA", "BBB"), Genus = c("A", "B", "C"), Species = NA, stringsAsFactors = FALSE)
  obs <- data.frame(classcode = c("AAA", "BBB"), count = c("1", "2"), stringsAsFactors = FALSE)
  expect_error(TaxaFetch:::.rel_keys(obs, "survey data", bad), "not unique.*AAA")
})

test_that("no shared column names: the nominal pair with full containment is found (RCCA: Species vs Name)", {
  obs <- data.frame(Species = c("kelp bass", "garibaldi", "kelp bass"), Count = c("2", "1", "3"), stringsAsFactors = FALSE)
  code <- data.frame(Name = c("kelp bass", "garibaldi", "blacksmith"), Genus = c("Paralabrax", "Hypsypops", "Chromis"),
                     stringsAsFactors = FALSE)
  k <- TaxaFetch:::.rel_keys(obs, "fish counts", code)
  expect_identical(k$obs_cols, "Species"); expect_identical(k$target_cols, "Name")
})

test_that("containment below 0.95 is not a key: the join is refused with the measured share", {
  obs <- data.frame(site = c("A", "B", "C", "Z"), count = "1", stringsAsFactors = FALSE)
  loc <- data.frame(site = c("A", "B", "C"), latitude = "1", longitude = "1", stringsAsFactors = FALSE)
  expect_error(TaxaFetch:::.rel_keys(obs, "survey data", loc), "0.75")
})

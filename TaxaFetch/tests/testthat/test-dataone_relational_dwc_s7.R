# S7 reader piece 2b-2 (12-16, spec §2.3): Darwin Core from a relational package -- taxon through the code table, eventID,
# per-size rows summed before the status is set, empty-sample codes as effort, unresolved codes and unlocated rows left
# out and reported. REAL PISCO slices (fixtures/dataone/README.md) + planted status cases. Offline, pure functions.
.csv <- function(f) utils::read.csv(testthat::test_path("fixtures", "dataone", f), colClasses = "character", na.strings = "NA",
                                    check.names = FALSE)
fish <- .csv("pisco_fish_head.csv"); tax <- .csv("pisco_taxonomy.csv"); sites <- .csv("pisco_sites_subset.csv")
PID <- "doi:10.6085/AA/PISCO_kelpforest_fish.1.11"
.run <- function(obs = fish, code = tax, loc = sites,
                 qty_definition = "The count is the number of individuals of a given classcode", ...) suppressMessages(TaxaFetch:::.rel_to_dwc(
  obs = obs, code = code, loc = loc,
  code_key = list(obs_cols = c("campus", "classcode"), target_cols = c("campus", "classcode")),
  loc_key = list(obs_cols = c("campus", "method", "survey_year", "site"), target_cols = c("campus", "method", "survey_year", "site")),
  pid = PID, qty_col = "count", qty_definition = qty_definition, ...))

test_that("taxon through the code table (REAL rows): species, species group, family-in-genus-column, genus + life stage", {
  t <- TaxaFetch:::.rel_code_taxa(tax, c("campus", "classcode"))
  row <- function(cc) t[t$campus == "UCSC" & t$classcode == cc, ]
  expect_identical(c(row("SMYS")$scientificName, row("SMYS")$taxonRank), c("Sebastes mystinus", "species"))
  expect_identical(row("SMYS")$scientificNameID, "urn:lsid:marinespecies.org:taxname:274823")
  expect_identical(c(row("KGB")$scientificName, row("KGB")$taxonRank, row("KGB")$identificationQualifier), c("Sebastes", "genus", "species group"))
  expect_true(is.na(row("KGB")$scientificNameID))                       # several ids: none
  expect_identical(row("KGB")$verbatimIdentification, "Sebastes atrovirens/carnatus/chrysomelas/caurinus")
  expect_identical(c(row("ATHE")$scientificName, row("ATHE")$taxonRank), c("Atherinopsidae", "family"))   # Genus column holds the family
  expect_identical(c(row("RFYOY")$scientificName, row("RFYOY")$taxonRank, row("RFYOY")$lifeStage), c("Sebastes", "genus", "young-of-year"))
  expect_true(row("NO_ORG")$empty)
})

test_that("REAL id conflicts: 40 FISH codes carry a different WoRMS id per campus (UCSB shifted one row); names kept, those ids dropped", {
  t <- TaxaFetch:::.rel_code_taxa(tax, c("campus", "classcode"))
  conf <- attr(t, "id_conflicts")
  expect_true(all(c("BFRE", "BLEN", "BOTH") %in% conf$code))
  expect_identical(length(unique(conf$code[conf$code %in% tax$classcode[tax$sample_type == "FISH"]])) >= 40L, TRUE)
  expect_true(all(is.na(t$scientificNameID[t$classcode %in% c("BFRE", "BLEN", "BOTH")])))
  expect_identical(unique(t$scientificName[t$classcode == "BFRE"]), "Brachyistius frenatus")
})

test_that("REAL fish slice: one row per event x taxon (per-size rows summed), present with individualCount, coordinates joined", {
  out <- .run()
  key <- paste(out$eventID, out$scientificName, out$lifeStage)
  expect_false(anyDuplicated(key) > 0)
  expect_true(all(out$occurrenceStatus == "present"))
  expect_true(all(out$individualCount > 0))
  expect_false(any(is.na(out$decimalLatitude) | is.na(out$decimalLongitude)))
  expect_true(all(startsWith(out$eventID, paste0(PID, ":"))))
  expect_false("NO_ORG" %in% out$scientificName)
  rep <- attr(out, "relational_report")
  expect_gt(nrow(rep$empty_events), 0L)       # NO_ORG transects are effort with nothing seen, not taxa
  expect_identical(sum(out$individualCount), sum(as.numeric(fish$count[fish$classcode != "NO_ORG"])))  # summing loses nothing
  expect_identical(rep$location$n_keys_collapsed, 3L)   # the 3 real duplicated site keys (fixture re-cut 12-16)
  expect_true(abs(rep$location$max_spread_km - 0.403) < 0.005)
  expect_identical(rep$location$n_keys_over_1km, 0L)
})

test_that("PLANTED: fish rows at a REAL duplicated site key get that key's centroid (one coordinate per key)", {
  dk <- sites[sites$campus == "UCSB" & sites$method == "SBTL_FISH_PISCO" & sites$survey_year == "2010" & sites$site == "LECHUZA", ]
  expect_identical(nrow(dk), 2L)
  o <- fish[fish$classcode == "SMYS", ][1, ]
  o$campus <- "UCSB"; o$survey_year <- "2010"; o$site <- "LECHUZA"; o$year <- "2010"
  out <- .run(obs = o)
  expect_identical(nrow(out), 1L)
  expect_equal(out$decimalLatitude, mean(as.numeric(dk$latitude)))
  expect_equal(out$decimalLongitude, mean(as.numeric(dk$longitude)))
})

test_that("PLANTED status: sum 0 -> absent; a NA count or a missing-value code -> NA (never present); quantity without 'individual' -> organismQuantity", {
  o <- fish[fish$classcode == "SMYS", ][rep(1L, 3L), ]   # one real row, three transects: only the count differs
  o$transect <- c("1", "2", "3"); o$count <- c("0", NA, "-99999")
  out <- .run(obs = o, missing_value_codes = "-99999")
  st <- out$occurrenceStatus[order(out$eventID)]
  expect_identical(st, c("absent", NA, NA))
  expect_null(dim(out$occurrenceStatus)); expect_null(dim(out$individualCount))   # plain vectors, not 1-d arrays
  pts <- .run(obs = fish[fish$classcode == "SMYS", ][1, ], qty_definition = "number of points")
  expect_true(is.na(pts$individualCount)); expect_identical(pts$organismQuantityType, "number of points")
})

test_that("PLANTED: an unresolved code and an unlocated site are left out and reported with row counts", {
  o <- fish[fish$classcode == "SMYS", ][1:2, ]
  o$classcode[1] <- "ZZZZ"; o$site[2] <- "NOWHERE"
  out <- .run(obs = o)
  rep <- attr(out, "relational_report")
  expect_identical(nrow(out), 0L)
  expect_identical(rep$unresolved_codes$n_rows, 1L); expect_identical(rep$unresolved_codes$code, "ZZZZ")
  expect_identical(rep$unlocated$n_rows, 1L)
})

test_that("event_key override is used as given", {
  out <- .run(event_key = c("site", "year", "month", "day"))
  live <- fish[fish$classcode != "NO_ORG", ]
  expect_identical(length(unique(out$eventID)), nrow(unique(live[, c("site", "year", "month", "day")])))  # one event per site x day
  expect_identical(attr(out, "relational_report")$event_key, c("site", "year", "month", "day"))
})

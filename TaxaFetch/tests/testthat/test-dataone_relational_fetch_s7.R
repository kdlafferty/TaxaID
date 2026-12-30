# S7 (12-16): the PUBLIC path. fetch_dataone_occurrences(relational = TRUE) end to end -- EML -> tables -> roles/keys ->
# Darwin Core -- with every request through .d1_get(), mocked to serve the REAL trimmed PISCO responses and table slices
# (fixtures/dataone/README.md). Plus the formals-last pin, relational = FALSE routing unchanged, the cache, and the
# describe_dataone_package() dry run. Offline.
.fx <- function(f) paste(readLines(testthat::test_path("fixtures", "dataone", f), warn = FALSE), collapse = "\n")
.reset <- function() rm(list = ls(TaxaFetch:::.d1_state), envir = TaxaFetch:::.d1_state)
PID <- "doi:10.6085/AA/PISCO_kelpforest.1.11"
FISH <- "PISCO kelp forest fish data"
BBOX <- c(-125, -117, 32, 42)
# data = FALSE: the member node serves nothing (to prove the cache is what answers). head_status: how the member node
# answers a Range request for the fish table (206 = honours it, 200 = ignores it and the stream stops at the cap), with
# the first HEAD_BYTES bytes of the real fish slice.
HEAD_BYTES <- 20000
.api <- function(data = TRUE, log = NULL, head_status = 206L) function(url, follow = TRUE, timeout = 60, range = NULL, ...) {
  if (!is.null(log)) assign("u", c(get0("u", log, ifnotfound = character(0)), url), log)
  if (grepl("cn.dataone.org/cn/v2/object/", url, fixed = TRUE)) return(list(status = 200L, body = .fx("pisco_eml_trimmed.xml")))
  if (grepl("cn.dataone.org/cn/v2/node$", url)) return(list(status = 200L, body = .fx("cn_nodes_subset.xml")))
  if (grepl("cn.dataone.org/cn/v2/resolve/", url, fixed = TRUE)) {
    tail <- sub(".*/AA/", "", utils::URLdecode(url))   # this entity's own resolve list (the fish one, re-targeted)
    return(list(status = 303L, body = gsub("PISCO_kelpforest_fish.1.11", tail, .fx("pisco_fish_resolve.xml"), fixed = TRUE)))
  }
  if (data && !is.null(range) && grepl("PISCO_kelpforest_fish.1", url, fixed = TRUE)) {
    full <- paste0(.fx("pisco_fish_head.csv"), "\n")
    return(list(status = head_status, body = substr(full, 1L, HEAD_BYTES), truncated = head_status == 200L, total = 68e6))
  }
  if (data && grepl("data.piscoweb.org/metacat/d1/mn/v2/object/", url, fixed = TRUE)) {
    f <- if (grepl("PISCO_kelpforest_fish.1", url, fixed = TRUE)) "pisco_fish_head.csv" else
      if (grepl("taxon_table", url, fixed = TRUE)) "pisco_taxonomy.csv" else if (grepl("site_table", url, fixed = TRUE)) "pisco_sites_subset.csv"
    if (!is.null(f)) return(list(status = 200L, body = paste0(.fx(f), "\n")))
  }
  list(status = 404L, body = "")
}
fish <- utils::read.csv(testthat::test_path("fixtures", "dataone", "pisco_fish_head.csv"), colClasses = "character")

test_that("formals: the four S7 arguments are LAST, defaults leave behaviour unchanged; describe_dataone_package is exported", {
  f <- formals(TaxaFetch::fetch_dataone_occurrences)
  expect_identical(names(f), c("dataset_ids", "bbox", "extra_dwc_map", "timeout", "site_lookup", "odm_variable", "verbose",
                               "relational", "join_map", "observation_entities", "cache_dir"))
  expect_false(f$relational); expect_null(f$join_map); expect_null(f$observation_entities); expect_null(f$cache_dir)
  expect_true("describe_dataone_package" %in% getNamespaceExports("TaxaFetch"))
})

test_that("relational = FALSE routes to the existing per-entity path only; S7 arguments without it stop", {
  called <- new.env()
  local_mocked_bindings(
    .process_one_dataset = function(...) { assign("old", TRUE, called); NULL },
    .process_one_relational = function(...) { assign("new", TRUE, called); NULL })
  suppressMessages(TaxaFetch::fetch_dataone_occurrences(PID, BBOX, verbose = FALSE))
  expect_true(isTRUE(get0("old", called))); expect_false(isTRUE(get0("new", called)))
  expect_error(TaxaFetch::fetch_dataone_occurrences(PID, BBOX, join_map = list(observation = FISH)), "only with relational = TRUE")
})

test_that("REAL PISCO end to end through fetch_dataone_occurrences(relational = TRUE)", {
  .reset(); on.exit(.reset(), add = TRUE)
  local_mocked_bindings(.d1_get = .api())
  out <- suppressMessages(TaxaFetch::fetch_dataone_occurrences(PID, BBOX, relational = TRUE))
  live <- fish[fish$classcode != "NO_ORG", ]
  # rows: one per event x taxon; nothing lost in the summing (every fish row resolves and locates in these slices)
  expect_gt(nrow(out), 0L)
  expect_identical(sum(out$individualCount), sum(as.numeric(live$count)))
  expect_identical(as.vector(table(out$occurrenceStatus, useNA = "ifany")), nrow(out))
  expect_identical(names(table(out$occurrenceStatus)), "present")
  expect_false(anyDuplicated(paste(out$eventID, out$scientificName, out$lifeStage)) > 0)
  expect_true(all(grepl("^doi:10\\.6085/AA/PISCO_kelpforest_fish\\.1\\.11:UCSC_SBTL_FISH_PISCO_[0-9]{4}_", out$eventID)))
  expect_true(all(out$datasetID == PID))
  expect_true(all(out$basisOfRecord == "HumanObservation"))
  rep <- attr(out, "relational_report")
  expect_identical(names(rep), PID)
  r <- rep[[PID]][[FISH]]
  expect_false(is.null(r))
  expect_setequal(r$keys$location$obs_cols, c("campus", "method", "survey_year", "site"))
  expect_setequal(r$keys$code$obs_cols, c("campus", "classcode"))
  expect_true(all(c("BFRE", "BLEN", "BOTH") %in% r$id_conflicts$code))
  expect_gt(nrow(r$empty_events), 0L)
  expect_identical(nrow(r$unresolved_codes), 0L); expect_identical(nrow(r$unlocated), 0L)
  expect_identical(r$location$n_keys_collapsed, 3L)    # LIVE RED 12-16: the real site table repeats keys; collapsed, not refused
  expect_identical(r$n_outside_bbox, 0L)
})

test_that("S7 fix: a fetch for the fish table requests ONLY the fish, location and code tables (no other observation table)", {
  .reset(); on.exit(.reset(), add = TRUE)
  seen <- new.env()
  local_mocked_bindings(.d1_get = .api(log = seen))
  out <- suppressMessages(TaxaFetch::fetch_dataone_occurrences(PID, BBOX, relational = TRUE, observation_entities = FISH, verbose = FALSE))
  u <- get("u", seen)
  expect_gt(nrow(out), 0L)
  expect_false(any(grepl("PISCO_kelpforest_(swath|upc|quad|sizefreq)", u)))   # neither resolved nor downloaded
  expect_true(any(grepl("PISCO_kelpforest_fish", u)) && any(grepl("taxon_table", u)) && any(grepl("site_table", u)))
})

test_that("bbox applies: a bbox that excludes the sites returns no records and counts them as outside", {
  .reset(); on.exit(.reset(), add = TRUE)
  local_mocked_bindings(.d1_get = .api())
  full <- suppressMessages(TaxaFetch::fetch_dataone_occurrences(PID, BBOX, relational = TRUE, verbose = FALSE))
  .reset()
  out <- suppressMessages(TaxaFetch::fetch_dataone_occurrences(PID, c(-80, -70, 30, 40), relational = TRUE, verbose = FALSE))
  expect_identical(nrow(out), 0L)
  expect_identical(attr(out, "relational_report")[[PID]][[FISH]]$n_outside_bbox, nrow(full))
})

test_that("cache_dir: the second call is answered from the cache with the member node down; same rows", {
  .reset(); on.exit(.reset(), add = TRUE)
  cd <- tempfile("s7cache")   # created by fetch_dataone_occurrences(); left in the session temp dir
  local_mocked_bindings(.d1_get = .api())
  a <- suppressMessages(TaxaFetch::fetch_dataone_occurrences(PID, BBOX, relational = TRUE, cache_dir = cd, verbose = FALSE))
  expect_gte(length(list.files(cd, pattern = "\\.rds$")), 3L)
  .reset()
  seen <- new.env()
  local_mocked_bindings(.d1_get = .api(data = FALSE, log = seen))
  b <- suppressMessages(TaxaFetch::fetch_dataone_occurrences(PID, BBOX, relational = TRUE, cache_dir = cd, verbose = FALSE))
  expect_identical(nrow(b), nrow(a)); expect_identical(sum(b$individualCount), sum(a$individualCount))
  expect_false(any(grepl("PISCO_kelpforest_(fish|taxon_table|site_table)", get0("u", seen, ifnotfound = ""))))
})

test_that("PLANTED: no code table reachable -> that dataset is NULL with a message naming describe_dataone_package()", {
  .reset(); on.exit(.reset(), add = TRUE)
  base <- .api()
  local_mocked_bindings(.d1_get = function(url, ...) if (grepl("taxon_table", url) && grepl("piscoweb", url)) list(status = 404L, body = "") else base(url, ...))
  expect_message(out <- TaxaFetch::fetch_dataone_occurrences(PID, BBOX, relational = TRUE, verbose = FALSE),
                 "no code table joins.*describe_dataone_package")
  expect_null(out)
})

test_that("the Range head collector stops at the cap and keeps exactly cap bytes", {
  col <- TaxaFetch:::.d1_head_collector(1000)
  ok <- vapply(1:4, function(i) col$cb(as.raw(rep(i, 300))), logical(1))
  expect_identical(ok, c(TRUE, TRUE, TRUE, FALSE)); expect_identical(length(col$bytes()), 1000L); expect_true(col$truncated())
  small <- TaxaFetch:::.d1_head_collector(1000)
  expect_true(small$cb(as.raw(1:10))); expect_false(small$truncated())
})

# the rows a reader must keep from the first HEAD_BYTES of the fish slice: whole lines only
.head_rows <- function() {
  h <- substr(paste0(.fx("pisco_fish_head.csv"), "\n"), 1L, HEAD_BYTES)
  length(gregexpr("\n", h)[[1]]) - 1L
}

test_that("PLANTED 206 and 200-at-cap heads are cut to whole lines; a 200 under the cap is the whole table", {
  for (st in c(206L, 200L)) {
    .reset()
    local_mocked_bindings(.d1_get = .api(head_status = st))
    h <- suppressMessages(TaxaFetch:::.rel_read_head("https://cn.dataone.org/cn/v2/resolve/doi:10.6085/AA/PISCO_kelpforest_fish.1.11"))
    expect_false(h$complete)
    expect_identical(h$n_rows, .head_rows())
    expect_lt(h$n_rows, nrow(fish))
    kc <- c("site", "year", "month", "day", "zone", "level", "transect", "classcode", "count", "fish_tl")
    expect_identical(unname(unlist(h$df[h$n_rows, kc])), unname(unlist(fish[h$n_rows, kc])))   # last kept row is whole
  }
  .reset()
  local_mocked_bindings(.d1_get = function(url, follow = TRUE, timeout = 60, range = NULL, ...) {
    if (grepl("resolve", url)) return(list(status = 303L, body = .fx("pisco_fish_resolve.xml")))
    if (grepl("/node$", url)) return(list(status = 200L, body = .fx("cn_nodes_subset.xml")))
    list(status = 200L, body = paste0(.fx("pisco_fish_head.csv"), "\n"), truncated = FALSE, total = NA_real_) })
  h <- suppressMessages(TaxaFetch:::.rel_read_head("https://cn.dataone.org/cn/v2/resolve/doi:10.6085/AA/PISCO_kelpforest_fish.1.11"))
  expect_true(h$complete); expect_identical(h$n_rows, nrow(fish))
  .reset()
})

test_that("describe_dataone_package(): roles from EML, small tables in full, the observation table as a head with the label", {
  .reset(); on.exit(.reset(), add = TRUE)
  local_mocked_bindings(.d1_get = .api())
  d <- suppressMessages(TaxaFetch::describe_dataone_package(PID, verbose = FALSE))
  read <- stats::setNames(d$entities$read, d$entities$entity)
  expect_identical(unname(read[c("PISCO taxonomic lookup table", "PISCO kelp forest site lookup table")]), c("full", "full"))
  expect_identical(unname(read[FISH]), sprintf("first %d rows", .head_rows()))
  expect_true(all(d$joins$basis[d$joins$observation == FISH] == sprintf("estimated from the first %d rows", .head_rows())))
  role <- stats::setNames(d$entities$role, d$entities$entity)
  expect_identical(unname(role[c(FISH, "PISCO taxonomic lookup table", "PISCO kelp forest site lookup table")]),
                   c("observation", "code", "location"))
  j <- d$joins[d$joins$observation == FISH, ]
  expect_identical(j$target[j$target_role == "code"], "PISCO taxonomic lookup table")
  expect_identical(j$target[j$target_role == "location"], "PISCO kelp forest site lookup table")
  expect_match(j$location_collapse[j$target_role == "location"], "^not unique on campus\\+method\\+survey_year\\+site: 3 key\\(s\\) -> centroid at fetch \\(max spread 0\\.40 km; 0 over 1 km\\)$")
  expect_true(is.na(j$location_collapse[j$target_role == "code"]))
  expect_true(all(j$containment >= 0.95))
  expect_true(all(is.na(j$partition)))
})

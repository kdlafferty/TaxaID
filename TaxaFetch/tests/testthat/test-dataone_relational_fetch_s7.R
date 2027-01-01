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

test_that("formals: the four S7 arguments are LAST (before sec2-5's keep_person_fields), defaults leave behaviour unchanged; describe_dataone_package is exported", {
  # sec-fixes-2 (sec2-5) added keep_person_fields after the S7 arguments, as the new LAST formal
  f <- formals(TaxaFetch::fetch_dataone_occurrences)
  expect_identical(names(f), c("dataset_ids", "bbox", "extra_dwc_map", "timeout", "site_lookup", "odm_variable", "verbose",
                               "relational", "join_map", "observation_entities", "cache_dir", "keep_person_fields"))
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

# ---- cap-size (coordinator GO 12-29): a table refused by the download cap is LOUD ---------------------------------------
# Before: a table over options(TaxaFetch.d1_max_bytes) was refused by .d1_get() with a message and then looked like any
# unavailable table ("table not read, left out" / a verbose-only "Download returned no data"). Now it raises a classed
# warning taxaid_dataone_table_too_large (entity, url, bytes, cap) AND a message() (Rscript defers warnings to exit), the
# skip names its reason even when verbose = FALSE, and the result carries attr "skipped_too_large" (one row per refused
# table; 0 rows when none) on BOTH the relational and the per-entity path, with a summary line.
.capture <- function(expr) {
  ws <- list(); ms <- character(0)
  val <- withCallingHandlers(expr,
    warning = function(w) { ws[[length(ws) + 1L]] <<- w; invokeRestart("muffleWarning") },
    message = function(m) { ms <<- c(ms, conditionMessage(m)); invokeRestart("muffleMessage") })
  list(value = val, warnings = ws, messages = ms)
}
.big_csv <- function(n) paste0("scientificName,decimalLatitude,decimalLongitude\n", strrep("Sebastes mystinus,36.6,-121.9\n", n))
SKIP_COLS <- c("dataset_id", "entity", "url", "bytes", "cap")

test_that("PLANTED cap-size, relational path: an observation table over the cap is warned (class), messaged and listed", {
  .reset(); on.exit(.reset(), add = TRUE)
  op <- options(TaxaFetch.d1_max_bytes = 300); on.exit(options(op), add = TRUE)
  real_get <- TaxaFetch:::.d1_get
  base <- .api()
  local_mocked_bindings(req_perform = function(req, ...) httr2::response(200L, url = req$url, headers = list(`Content-Type` = "text/csv"),
                                                                         body = charToRaw(.big_csv(40))), .package = "httr2")
  local_mocked_bindings(.d1_get = function(url, ...) {
    if (grepl("piscoweb", url) && grepl("PISCO_kelpforest_swath", url)) return(real_get(url, ...))   # the REAL cap check
    base(url, ...)
  })
  got <- .capture(TaxaFetch::fetch_dataone_occurrences(PID, BBOX, relational = TRUE, verbose = FALSE))
  out <- got$value
  expect_gt(nrow(out), 0L)                                                           # the fish table still arrives
  w <- Filter(function(x) inherits(x, "taxaid_dataone_table_too_large"), got$warnings)
  expect_length(w, 1L)
  expect_match(w[[1]]$entity, "swath")
  expect_identical(w[[1]]$cap, 300)
  expect_gt(w[[1]]$bytes, 300)
  expect_match(conditionMessage(w[[1]]), "larger than the download cap")
  expect_true(any(grepl("swath.*larger than the download cap", got$messages)))                       # message(), not only warning
  expect_true(any(grepl("table not read, left out: .*swath.*\\(larger than the download cap\\)", got$messages)))
  expect_true(any(grepl("1 table\\(s\\) SKIPPED as larger than the download cap", got$messages)))    # summary line
  s <- attr(out, "skipped_too_large")
  expect_identical(names(s), SKIP_COLS)
  expect_identical(nrow(s), 1L)
  expect_identical(s$dataset_id, PID)
  expect_match(s$entity, "swath"); expect_identical(s$cap, 300); expect_gt(s$bytes, 300)
})

test_that("PLANTED cap-size, per-entity path (relational = FALSE): an entity over the cap is warned, messaged without verbose, listed", {
  .reset(); on.exit(.reset(), add = TRUE)
  assign("hosts", c("pasta.lternet.edu", "pasta.edirepository.org", "cn.dataone.org", "data.piscoweb.org"), envir = TaxaFetch:::.d1_state)
  op <- options(TaxaFetch.d1_max_bytes = 300); on.exit(options(op), add = TRUE)
  att <- data.frame(attributeName = c("scientificName", "decimalLatitude", "decimalLongitude"), attributeDefinition = NA_character_,
                    stringsAsFactors = FALSE)
  ent <- function(nm, u) list(entity_name = nm, data_url = u, attributes = att)
  meta <- list(id = "edi.9999.1", title = "planted", creator = "none",
               entities = list(ent("ok fish counts", "https://data.piscoweb.org/ok.csv"), ent("huge fish counts", "https://data.piscoweb.org/huge.csv")),
               sites = data.frame(site_code = character(0), stringsAsFactors = FALSE))
  local_mocked_bindings(.parse_eml_metadata = function(...) meta)
  local_mocked_bindings(req_perform = function(req, ...) httr2::response(200L, url = req$url, headers = list(`Content-Type` = "text/csv"),
    body = charToRaw(if (grepl("huge", req$url)) .big_csv(40) else .big_csv(1))), .package = "httr2")
  got <- .capture(TaxaFetch::fetch_dataone_occurrences("edi.9999.1", BBOX, verbose = FALSE))
  out <- got$value
  expect_identical(nrow(out), 1L)
  w <- Filter(function(x) inherits(x, "taxaid_dataone_table_too_large"), got$warnings)
  expect_length(w, 1L)
  expect_identical(w[[1]]$entity, "huge fish counts")
  expect_true(any(grepl("huge fish counts: no data \\(larger than the download cap\\) -- skipping", got$messages)))   # verbose = FALSE
  expect_true(any(grepl("1 table\\(s\\) SKIPPED as larger than the download cap", got$messages)))
  s <- attr(out, "skipped_too_large")
  expect_identical(names(s), SKIP_COLS)
  expect_identical(s$dataset_id, "edi.9999.1"); expect_identical(s$entity, "huge fish counts")
  expect_identical(s$url, "https://data.piscoweb.org/huge.csv"); expect_identical(s$cap, 300); expect_gt(s$bytes, 300)
})

test_that("cap-size EMPTY case: no refusal -> a 0-row skipped_too_large on both paths, no warning, no summary line", {
  .reset(); on.exit(.reset(), add = TRUE)
  local({   # the .d1_get mock must end here: left active, it answered the per-entity half's table URL with a 404 (gate 12-29)
    local_mocked_bindings(.d1_get = .api())
    got <- .capture(TaxaFetch::fetch_dataone_occurrences(PID, BBOX, relational = TRUE, verbose = FALSE))
    expect_false(is.null(got$value))
    s <- attr(got$value, "skipped_too_large")
    expect_identical(names(s), SKIP_COLS); expect_identical(nrow(s), 0L)
    expect_false(any(vapply(got$warnings, inherits, logical(1), "taxaid_dataone_table_too_large")))
    expect_false(any(grepl("SKIPPED as larger", got$messages)))
  })
  .reset()
  assign("hosts", c("data.piscoweb.org"), envir = TaxaFetch:::.d1_state)
  att <- data.frame(attributeName = c("scientificName", "decimalLatitude", "decimalLongitude"), attributeDefinition = NA_character_)
  meta <- list(id = "edi.9999.1", title = "planted", creator = "none",
               entities = list(list(entity_name = "ok fish counts", data_url = "https://data.piscoweb.org/ok.csv", attributes = att)),
               sites = data.frame(site_code = character(0)))
  local_mocked_bindings(.parse_eml_metadata = function(...) meta)
  local_mocked_bindings(req_perform = function(req, ...) httr2::response(200L, url = req$url, headers = list(`Content-Type` = "text/csv"),
    body = charToRaw(.big_csv(1))), .package = "httr2")
  got <- .capture(TaxaFetch::fetch_dataone_occurrences("edi.9999.1", BBOX, verbose = FALSE))
  expect_identical(nrow(got$value), 1L)   # the table WAS read (a NULL result carries no attribute at all)
  s <- attr(got$value, "skipped_too_large")
  expect_identical(names(s), SKIP_COLS); expect_identical(nrow(s), 0L)
  expect_false(any(grepl("SKIPPED as larger", got$messages)))
})

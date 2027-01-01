# S6b step 3 (12-16): ChecklistBank reads for the COL session taxonomy. Offline: .col_get_json is mocked with fixtures shaped
# like the real responses read 12-16 (V1-V3, V2b): GBIF COL record DOI 10.48580/dgyy9 -> ChecklistBank 316165 (COL26.8 XR).
# Parser fixtures are REAL responses saved 12-16 (V10-V13, release 316165), in fixtures/col/ (0 e-mail addresses).
.fx <- function(f) jsonlite::fromJSON(testthat::test_path("fixtures", "col", f), simplifyVector = FALSE)
BB <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
COL <- "7ddf754f-d193-4cc9-b351-99906754a03b"

.fake_api <- function(doi_gbif = "10.48580/dgyy9", doi_clb = "10.48580/dgyy9", handle_keys = "316165", log = NULL) {
  function(url, query = list(), tries = 3L) {
    if (!is.null(log)) assign("urls", c(get("urls", log), url), log)
    if (grepl("api.gbif.org/v1/dataset/", url, fixed = TRUE)) return(list(doi = doi_gbif, title = "Catalogue of Life"))
    if (grepl("doi.org/api/handles/", url, fixed = TRUE)) {
      return(list(values = lapply(handle_keys, function(k) list(type = "URL", data = list(value = paste0("https://www.checklistbank.org/dataset/", k))))))
    }
    if (grepl("/dataset/[0-9]+$", url)) return(list(key = 316165L, alias = "COL26.8 XR", version = "2026-08-26 XR", doi = doi_clb))
    stop("unexpected url in test: ", url)
  }
}

test_that("the release is resolved from GBIF's DOI to ONE ChecklistBank key, once per session", {
  e <- new.env(); assign("urls", character(0), e)
  local_mocked_bindings(.col_get_json = .fake_api(log = e))
  rm(list = ls(.col_state), envir = .col_state)
  r <- .col_release()
  expect_identical(r$key, "316165"); expect_identical(r$alias, "COL26.8 XR"); expect_identical(r$doi, "10.48580/dgyy9")
  n <- length(get("urls", e)); .col_release(); expect_identical(length(get("urls", e)), n) # cached
  rm(list = ls(.col_state), envir = .col_state)
})

test_that("PLANTED: an unresolvable release stops (no DOI; two datasets; the dataset's own DOI differs)", {
  for (fk in list(.fake_api(doi_gbif = ""), .fake_api(handle_keys = c("1", "2")), .fake_api(doi_clb = "10.48580/dgzzc"))) {
    local_mocked_bindings(.col_get_json = fk)
    rm(list = ls(.col_state), envir = .col_state)
    expect_error(.col_release(), class = "taxaid_col_release_unresolved")
  }
  rm(list = ls(.col_state), envir = .col_state)
})

test_that(".col_get_json turns HTTP errors into a classed error, never NULL", {
  local_mocked_bindings(req_perform = function(...) stop("Could not resolve host"), .package = "httr2")
  expect_error(.col_get_json("https://api.checklistbank.org/x"), class = "taxaid_col_api_error")
})

test_that(".col_search on REAL responses: accepted species, a synonym voting for its accepted id, the rank filter", {
  local_mocked_bindings(.col_get_json = function(url, query = list(), ...) {
    expect_match(url, "/dataset/316165/nameusage/search$"); expect_identical(query$type, "EXACT")
    if (identical(query$q, "Sardinops caeruleus")) return(.fx("v12_search_sardinops_caeruleus.json"))
    if (identical(query$minRank, "family")) return(.fx("v12_search_leptocottus_family.json"))
    .fx("v12_search_leptocottus_species.json")
  })
  r <- .col_search("Leptocottus armatus", rank = "species", dataset_key = "316165")
  expect_identical(r$result$id, "3TMSV"); expect_identical(r$result$rank, "SPECIES"); expect_identical(r$result$status, "ACCEPTED")
  y <- .col_search("Sardinops caeruleus", dataset_key = "316165")
  expect_identical(y$result$id, "79ML4"); expect_identical(y$result$accepted_id, "6XMKV"); expect_identical(y$result$status, "SYNONYM")
  z <- .col_search("Leptocottus armatus", rank = "family", dataset_key = "316165")
  expect_identical(nrow(z$result), 0L); expect_identical(z$meta$total, 0L)
})

test_that(".col_children pages through /tree/{id}/children until total, rgbif-like columns", {
  calls <- 0L
  local_mocked_bindings(.col_get_json = function(url, query = list(), ...) {
    calls <<- calls + 1L
    expect_match(url, "/dataset/316165/tree/KV2G7/children$")
    page <- list(list(id = "G1", name = "Adipocottus", rank = "genus", status = "accepted"),
                 list(id = "G2", name = "Artedius", rank = "genus", status = "accepted"),
                 list(id = "G3", name = "Leptocottus", rank = "genus", status = "accepted"))
    i <- query$offset + seq_len(min(query$limit, 3L - query$offset))
    list(total = 3L, offset = query$offset, result = page[i], last = max(i) >= 3L)
  })
  r <- .col_children("KV2G7", dataset_key = "316165", page = 2L)
  expect_identical(calls, 2L)
  expect_identical(r$result$key, c("G1", "G2", "G3"))
  expect_identical(r$result$rank, rep("GENUS", 3)); expect_identical(r$result$taxonomicStatus, rep("ACCEPTED", 3))
  expect_identical(r$result$canonicalName[3], "Leptocottus")
})

test_that(".col_vernacular on the REAL response (a JSON array)", {
  local_mocked_bindings(.col_get_json = function(url, ...) { expect_match(url, "/taxon/3TMSV/vernacular$"); .fx("v11_vernacular_3TMSV.json") })
  r <- .col_vernacular("3TMSV", dataset_key = "316165")
  expect_true(nrow(r$result) >= 1L)
  expect_true("eng" %in% r$result$language)
  expect_false(anyNA(r$result$vernacularName))
})

test_that("status map: accepted -> ACCEPTED, provisionally accepted -> DOUBTFUL, synonyms; unmapped STOPS", {
  expect_identical(.col_status_map(c("accepted", "provisionally accepted", "synonym", "ambiguous synonym", "misapplied", NA)),
                   c("ACCEPTED", "DOUBTFUL", "SYNONYM", "SYNONYM", "MISAPPLIED", NA))
  expect_error(.col_status_map(c("accepted", "bare name")), class = "taxaid_col_unmapped_status")
})

test_that(".col_children on the REAL Gobiidae page: statuses mapped (incl. provisionally accepted -> DOUBTFUL)", {
  local_mocked_bindings(.col_get_json = function(url, ...) .fx("v13_children_KV98Z_p0.json"))
  r <- .col_children("KV98Z", dataset_key = "316165")
  expect_identical(nrow(r$result), 87L)
  expect_identical(sort(unique(r$result$taxonomicStatus)), c("ACCEPTED", "DOUBTFUL"))
  expect_identical(as.integer(table(r$result$rank)[c("GENUS", "SUBFAMILY", "UNRANKED")]), c(27L, 6L, 53L))
})

test_that("PLANTED descent (real Gobiidae fixture): genera under subfamilies/unranked nodes are found; nodes crossed are counted", {
  gob <- .fx("v13_children_KV98Z_p0.json")
  inter <- vapply(Filter(function(x) x$rank %in% c("subfamily", "unranked"), gob$result), function(x) x$id, "")
  expect_identical(length(inter), 59L)
  asked <- character(0)
  local_mocked_bindings(.col_get_json = function(url, query = list(), ...) {
    id <- sub(".*/tree/([^/]+)/children$", "\\1", url); asked <<- c(asked, id)
    if (id == "KV98Z") return(gob)
    if (id == inter[1]) return(list(total = 2, result = list(list(id = "PG1", name = "Plantedgobius", rank = "genus", status = "accepted"),
                                                             list(id = "PS1", name = "Plantedgobius sp", rank = "species", status = "accepted"))))
    list(total = 0, result = list())
  })
  d <- .col_descend("KV98Z", "genus", dataset_key = "316165")
  expect_true("PG1" %in% d$key)            # a genus BELOW a subfamily/unranked node is found
  expect_false("PS1" %in% d$key)           # a species is never kept as a genus
  expect_identical(nrow(d), 27L + 1L)      # 27 direct genus children + the planted one
  expect_identical(attr(d, "col_nodes_crossed"), 59L)
  expect_true(all(inter %in% asked))       # every intermediate node was expanded
  expect_false(any(c("PS1") %in% asked))   # finer-than-target nodes are not descended
})

test_that("descent: a cycle is visited once; a chain deeper than max_depth warns (classed)", {
  calls <- 0L
  local_mocked_bindings(.col_get_json = function(url, ...) { calls <<- calls + 1L
    list(total = 1, result = list(list(id = "LOOP", name = "x", rank = "unranked", status = "accepted"))) })
  expect_no_warning(d <- .col_descend("LOOP", "genus", dataset_key = "1", max_depth = 3L)) # the visited set ends it
  expect_identical(calls, 1L)
  expect_identical(nrow(d), 0L)
  n <- 0L
  local_mocked_bindings(.col_get_json = function(url, ...) { n <<- n + 1L; list(total = 1, result = list(list(id = paste0("N", n), name = "x", rank = "tribe", status = "accepted"))) })
  expect_warning(.col_descend("N0", "genus", dataset_key = "1", max_depth = 4L), class = "taxaid_col_descent_capped")
  expect_identical(n, 4L)
})

test_that("descent genus -> species crosses a subgenus (real Leptocottus genus fixture + a planted subgenus)", {
  lep <- .fx("v13_children_leptocottus_genus.json")
  local_mocked_bindings(.col_get_json = function(url, ...) {
    if (grepl("/tree/KVJ2R/children$", url)) { lep$result <- c(lep$result, list(list(id = "SG1", name = "Subg", rank = "subgenus", status = "accepted"))); return(lep) }
    if (grepl("/tree/SG1/children$", url)) return(list(total = 1, result = list(list(id = "SP2", name = "Leptocottus plantedus", rank = "species", status = "provisionally accepted"))))
    list(total = 0, result = list())
  })
  d <- .col_descend("KVJ2R", "species", dataset_key = "316165")
  expect_setequal(d$key, c("3TMSV", "SP2"))
  expect_identical(d$taxonomicStatus[d$key == "SP2"], "DOUBTFUL")
  expect_identical(attr(d, "col_nodes_crossed"), 1L)
})

test_that("census under COL reads children from ChecklistBank (rgbif name_usage is never called)", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  # S6b 4a: the output records its key provenance, which resolves the COL release (offline: the fake API; reset after)
  local_mocked_bindings(.col_get_json = .fake_api())
  rm(list = ls(.col_state), envir = .col_state); on.exit(rm(list = ls(.col_state), envir = .col_state), add = TRUE)
  local_mocked_bindings(name_usage = function(...) stop("rgbif name_usage must not be used under COL"), .package = "rgbif")
  local_mocked_bindings(.col_species_search = function(id, ...) {
    expect_identical(id, "8GDBT")
    data.frame(key = c("S1", "S3"), canonicalName = c("Leptocottus armatus", "Leptocottus dubius"), rank = "SPECIES",
               taxonomicStatus = c("ACCEPTED", "DOUBTFUL"), genus_key = "8GDBT", genus = "Leptocottus")
  })
  out <- census_genus_species(c(Leptocottus = "8GDBT"), verbose = FALSE)
  expect_identical(out$gbif_key, "8GDBT")
  expect_equal(out$total_described, 1) # DOUBTFUL (provisionally accepted) is not ACCEPTED, as under the Backbone
  expect_identical(unname(attr(out, "col_census_path")), "search")
  expect_identical(attr(out, "key_provenance")$key_taxonomy, COL)
  expect_identical(attr(out, "key_provenance")$col_release$key, "316165")
})

test_that("census under the Backbone is unchanged: rgbif name_usage, never ChecklistBank", {
  op <- options(TaxaID.gbif_taxonomy = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"); on.exit(options(op), add = TRUE, after = FALSE)
  local_mocked_bindings(.col_children = function(...) stop("ChecklistBank must not be used under the Backbone"))
  local_mocked_bindings(name_usage = function(key, ...) list(data = data.frame(key = 1L, canonicalName = "Leptocottus armatus",
                                                                               rank = "SPECIES", taxonomicStatus = "ACCEPTED")), .package = "rgbif")
  out <- census_genus_species(c(Leptocottus = "2333920"), verbose = FALSE)
  expect_equal(out$total_described, 1)
})

test_that("common names under COL: name match asks COL, vernaculars come from ChecklistBank", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  seen <- new.env()
  local_mocked_bindings(
    name_backbone = function(...) { a <- list(...); seen$ck <- a$checklistKey; list(matchType = "EXACT", usageKey = "3TMSV", speciesKey = "3TMSV") },
    name_usage = function(...) stop("rgbif name_usage must not be used under COL"),
    .package = "rgbif")
  local_mocked_bindings(.col_vernacular = function(id, ...) {
    expect_identical(id, "3TMSV")
    .col_result(data.frame(vernacularName = c("Pacific staghorn sculpin", "staghorn sculpin"), language = "eng"), 2L)
  })
  out <- .gbif_common_names("Leptocottus armatus")
  expect_identical(seen$ck, COL)
  expect_identical(out$primary, "Pacific staghorn sculpin")
})


# ---- S6b step 3b: species census by ONE search (descent as fallback); real V15 fixtures ------------------------------
.cott25 <- function(total = NULL) { b <- .fx("v15_search_cottidae_species_p0_l25.json"); if (!is.null(total)) b$total <- total; b }

test_that("species search on the REAL Cottidae page: complete read, genus from classification, DOUBTFUL kept as status", {
  local_mocked_bindings(.col_get_json = function(url, query = list(), ...) {
    expect_identical(query$TAXON_ID, "KV2G7"); expect_identical(query$rank, "species"); .cott25(total = 25L) # real rows; total edited to this page
  })
  r <- .col_species_search("KV2G7", dataset_key = "316165")
  expect_identical(nrow(r), 25L)                                  # 20 accepted + 5 provisionally accepted, no synonyms on this page
  expect_identical(sort(unique(r$taxonomicStatus)), c("ACCEPTED", "DOUBTFUL"))
  expect_false(anyNA(r$genus_key)); expect_false(anyNA(r$genus))
})

test_that("PLANTED synonyms (real status=synonym page) are never counted as species", {
  local_mocked_bindings(.col_get_json = function(url, ...) { b <- .fx("v15_search_gobiidae_species_status_synonym_l5.json"); b$total <- length(b$result); b })
  r <- .col_species_search("KV98Z", dataset_key = "316165")
  expect_identical(nrow(r), 0L)
  expect_identical(attr(r, "n_read"), 5L)
})

test_that("PLANTED fake large total: an incomplete read stops (classed), and .col_species_under falls back to the descent", {
  local_mocked_bindings(.col_get_json = function(url, ...) .cott25(total = 999999L))
  expect_error(.col_species_search("KV2G7", dataset_key = "316165"), class = "taxaid_col_search_incomplete")
  local_mocked_bindings(.col_descend = function(id, target_rank, ...) {
    expect_identical(target_rank, "species")
    data.frame(key = c("D1", "D2"), canonicalName = c("A b", "A c"), rank = "SPECIES", taxonomicStatus = c("ACCEPTED", "SYNONYM"))
  })
  expect_message(r <- .col_species_under("KV2G7", dataset_key = "316165"), "using the tree descent")
  expect_match(attr(r, "col_census_path"), "^descent: ")
  expect_identical(r$key, "D1") # the descent's synonym is dropped too
})

test_that("a missing total never errors with NA logic: it is an incomplete read (guarded with isTRUE)", {
  local_mocked_bindings(.col_get_json = function(url, ...) { b <- .cott25(); b$total <- NULL; b$last <- NULL; b })
  expect_error(.col_species_search("KV2G7", dataset_key = "316165", max_pages = 2L), class = "taxaid_col_search_incomplete")
})

test_that("a search ERROR falls back to the descent, with the reason recorded", {
  local_mocked_bindings(.col_get_json = function(url, ...) stop(structure(class = c("taxaid_col_api_error", "error", "condition"),
                                                                        list(message = "HTTP 503", call = NULL))))
  local_mocked_bindings(.col_descend = function(...) data.frame(key = "D1", canonicalName = "A b", rank = "SPECIES", taxonomicStatus = "ACCEPTED"))
  r <- suppressMessages(.col_species_under("KV2G7", dataset_key = "316165"))
  expect_match(attr(r, "col_census_path"), "HTTP 503")
})

test_that("family census under COL: ONE search for the family, grouped by genus; no per-genus requests; path recorded", {
  op <- options(TaxaID.gbif_taxonomy = COL); on.exit(options(op), add = TRUE, after = FALSE)
  # S6b 4a: the output records its key provenance, which resolves the COL release (offline: the fake API; reset after)
  local_mocked_bindings(.col_get_json = .fake_api())
  rm(list = ls(.col_state), envir = .col_state); on.exit(rm(list = ls(.col_state), envir = .col_state), add = TRUE)
  n_search <- 0L
  local_mocked_bindings(
    .col_species_search = function(id, ...) { n_search <<- n_search + 1L; expect_identical(id, "KV2G7")
      data.frame(key = c("S1", "S2", "S3"), canonicalName = c("Leptocottus armatus", "Artedius lateralis", "Artedius fenestralis"),
                 rank = "SPECIES", taxonomicStatus = "ACCEPTED", genus_key = c("G1", "G2", "G2"), genus = c("Leptocottus", "Artedius", "Artedius")) },
    .col_descend = function(...) stop("the descent must not run when the search is complete"))
  out <- census_genus_species(c(Cottidae = "KV2G7"), rank = "family", verbose = FALSE)
  expect_identical(n_search, 1L)
  expect_setequal(out$group, c("Leptocottus", "Artedius"))
  expect_equal(out$total_described[out$group == "Artedius"], 2)
  expect_true(all(attr(out, "col_census_path") == "search (family-level)"))
  expect_identical(attr(out, "key_provenance")$col_release$key, "316165")
})

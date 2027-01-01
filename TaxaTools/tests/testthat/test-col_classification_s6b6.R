# S6b step 6.1 (12-16): taxaid_col_classification() -- a COL id's own name and rank (/taxon/{id}) and its kingdom..genus
# (/taxon/{id}/classification lists ANCESTORS only). Parsed from REAL release-316165 responses (v19 fixtures, redacted).
.fx <- function(f) jsonlite::fromJSON(testthat::test_path("fixtures", "col", f), simplifyVector = FALSE)
.api <- function(url, ...) {
  if (grepl("/taxon/3TMSV/classification$", url)) return(.fx("v19_classification_3TMSV.json"))
  if (grepl("/taxon/3TMSV$", url)) return(.fx("v19_taxon_3TMSV.json"))
  stop(structure(class = c("taxaid_col_api_error", "error", "condition"), list(message = paste("HTTP 404", url), call = NULL)))
}

test_that("a COL species id gives its own name and the mapped ranks (non-mapped ranks such as gigaclass are dropped)", {
  local_mocked_bindings(.col_get_json = .api)
  x <- taxaid_col_classification("3TMSV", dataset_key = "316165")
  expect_identical(names(x), c("id", "taxon_name", "rank", "kingdom", "phylum", "class", "order", "family", "genus"))
  expect_identical(unlist(x[1, ], use.names = FALSE),
                   c("3TMSV", "Leptocottus armatus", "SPECIES", "Animalia", "Chordata", "Teleostei", "Perciformes", "Cottidae", "Leptocottus"))
})

test_that("vectorised over ids; NA and duplicates handled; 0 ids give 0 rows", {
  local_mocked_bindings(.col_get_json = .api)
  x <- expect_silent(taxaid_col_classification(c("3TMSV", NA, "3TMSV"), dataset_key = "316165"))
  expect_identical(x$id, c("3TMSV", NA, "3TMSV")); expect_true(is.na(x$taxon_name[2]))
  expect_identical(attr(x, "failed_ids"), character(0))
  expect_identical(nrow(taxaid_col_classification(character(0), dataset_key = "316165")), 0L)
})

test_that("PLANTED per-id failure: 3 ids, the middle a 404 -> 2 filled, 1 NA, ONE classed warning naming it", {
  local_mocked_bindings(.col_get_json = .api)
  w <- expect_warning(x <- taxaid_col_classification(c("3TMSV", "NOPE", "3TMSV"), dataset_key = "316165"),
                      class = "taxaid_col_classification_failed")
  expect_match(conditionMessage(w), "1 id\\(s\\).*NOPE")
  expect_identical(x$taxon_name, c("Leptocottus armatus", NA, "Leptocottus armatus"))
  expect_identical(attr(x, "failed_ids"), "NOPE")
  expect_error(taxaid_col_classification("3TMSV", dataset_key = "316165"), NA) # other errors are not swallowed: see next
  local_mocked_bindings(.col_get_json = function(url, ...) stop("bug"))
  expect_error(taxaid_col_classification("3TMSV", dataset_key = "316165"), "bug")
})

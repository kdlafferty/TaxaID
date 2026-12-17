# S6b 6.5: runs LAST (alphabetical). Test files whose fixtures are GBIF Backbone keys pin the taxonomy option at their top
# and restore it on their last line; if one stops at top level before that line, the pin would leak into every later file
# and hide the Catalogue of Life default. A leak fails here, visibly.
test_that("no test file leaves the taxonomy option set (the session default, COL, is what later files see)", {
  expect_null(getOption("TaxaID.gbif_taxonomy"))
})

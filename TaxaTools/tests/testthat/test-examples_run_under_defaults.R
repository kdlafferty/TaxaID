# Every \examples block runs under the package defaults. R CMD check runs the examples; test_local() does not. An
# example written for the GBIF Backbone (integer keys) passed the local gate and failed CI once the default session
# taxonomy became the Catalogue of Life (PR #107, run 52791627277, taxaid_gbif_accepted_key). This guard runs the
# examples from the package sources with the taxonomy option unset, as a fresh session has it.
# Under R CMD check the sources are not reachable from tests/ and the guard skips; R CMD check runs the examples itself.
test_that("every \\examples block runs under the package defaults (no TaxaID.gbif_taxonomy option)", {
  root <- testthat::test_path("..", "..")
  skip_if_not(dir.exists(file.path(root, "man")) && file.exists(file.path(root, "DESCRIPTION")),
              "package sources not reachable (R CMD check runs the examples itself)")
  db <- tools::Rd_db(dir = normalizePath(root))
  expect_gt(length(db), 0L)
  withr::local_options(list(TaxaID.gbif_taxonomy = NULL))
  withr::local_dir(withr::local_tempdir())
  ran <- 0L
  fails <- character(0)
  for (nm in names(db)) {
    ex <- tempfile(fileext = ".R")
    tools::Rd2ex(db[[nm]], ex, commentDontrun = TRUE, commentDonttest = FALSE)
    if (!file.exists(ex)) next
    ran <- ran + 1L
    msg <- tryCatch({
      suppressMessages(suppressWarnings(sys.source(ex, envir = new.env(parent = globalenv()))))
      NA_character_
    }, error = function(e) conditionMessage(e))
    # a taxonomy option an example set and did not restore would mask the next example's defect
    if (!is.null(getOption("TaxaID.gbif_taxonomy"))) {
      msg <- paste(c(msg[!is.na(msg)], "left option TaxaID.gbif_taxonomy set"), collapse = "; ")
      options(TaxaID.gbif_taxonomy = NULL)
    }
    if (!is.na(msg)) fails[[nm]] <- msg
  }
  expect_gt(ran, 0L)                       # the guard ran at least one example
  expect_identical(fails, character(0))    # names say which Rd file failed, values say why
})

# SPEC name_links r1 (Fable review 12-29): n_named counts a name GROUP once (precedent: the 11-18 tied-ring
# defect). posterior_consensus(name_groups =), a new LAST formal (default NULL), routes the count of named rows
# sharing a scope through TaxaTools::taxaid_name_label(level = "group"). NULL or 0-row groups leave every output
# exactly as before.

.nln_df <- function() {
  data.frame(
    observation_id = "S1",
    taxon_name = c("Smithora naiadum", "Smithora naiadoides", "Porphyra umbilicalis"),
    taxon_name_rank = "species",
    hypothesis_type = c("unreferenced_species", "unreferenced_species", "specific_candidate"),
    posterior_mean = c(0.95, 0.03, 0.02), posterior_point_est = c(0.95, 0.03, 0.02),
    genus = c("Smithora", "Smithora", "Porphyra"),
    family = c("Erythrotrichiaceae", "Erythrotrichiaceae", "Bangiaceae"),
    order = c("Erythropeltidales", "Erythropeltidales", "Bangiales"),
    class = "Compsopogonophyceae", phylum = "Rhodophyta",
    unreferenced_scope = c("Erythropeltidales", "Erythropeltidales", NA),
    unreferenced_scope_rank = c("order", "order", NA),
    stringsAsFactors = FALSE
  )
}
# planted: the two named rows are one group (a synonym pair or a decided lump)
.nln_groups <- data.frame(name = c("Smithora naiadum", "Smithora naiadoides"),
                          candidate = c("Smithora naiadum", "Smithora naiadoides"),
                          group = "Smithora naiadum", stringsAsFactors = FALSE)
.nln_pc <- function(...) {
  suppressWarnings(suppressMessages(posterior_consensus(.nln_df(), consensus_method = "lca", robust_prior_s = 1,
                                                        cross_phylum_eps = 0.05, ...)))
}

test_that("name_groups is the LAST formal of posterior_consensus() and defaults to NULL", {
  f <- formals(posterior_consensus)
  expect_identical(utils::tail(names(f), 1L), "name_groups")
  expect_null(f$name_groups)
})

test_that("PLANTED: two named rows of ONE group in one scope count once with name_groups, twice without", {
  off <- .nln_pc()
  expect_identical(off$consensus_taxon, "Smithora naiadum")
  expect_equal(off$consensus_scope_n_named, 2L)
  on <- .nln_pc(name_groups = .nln_groups)
  expect_identical(on$consensus_taxon, "Smithora naiadum")
  expect_equal(on$consensus_scope_n_named, 1L)
})

test_that("empty case: NULL or 0-row name_groups leave the consensus exactly as without the argument", {
  off <- .nln_pc()
  expect_identical(.nln_pc(name_groups = NULL), off)
  e <- .nln_pc(name_groups = .nln_groups[0, ])
  expect_identical(e$consensus_scope_n_named, off$consensus_scope_n_named)
  expect_identical(e$consensus_taxon, off$consensus_taxon)
  # name_groups is recorded in the settings only when given, like bar_restored_species
  expect_null(attr(off, "consensus_settings")$name_groups)
  expect_false(is.null(attr(.nln_pc(name_groups = .nln_groups), "consensus_settings")$name_groups))
  expect_error(.nln_pc(name_groups = data.frame(x = 1)), class = "taxaid_name_links_bad_groups")
})

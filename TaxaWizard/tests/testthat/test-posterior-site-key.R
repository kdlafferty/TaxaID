# One rule for every posterior snippet (habitat tree, step 9b): the site's habitat label in the site spec is {{site_key}} -- the
# template's SITE_KEY (SITE_HABITAT without a tree; habitat_site_key(SITE_NODES) with one) -- never {{main_habitat}}, so the label
# the priors carry (estimate_kernel_priors() stamps habitat_site_key()) and the label the posterior joins on are built the same way.
test_that("every lik_prior_to_post*.R snippet labels its site with {{site_key}} and uses {{main_habitat}} in no code line", {
  root <- system.file("graph", "snippets", package = "TaxaWizard")
  src <- file.path(TaxaWizard:::.pack_find_repo_root() %||% "", "TaxaWizard", "inst", "graph", "snippets")
  if (dir.exists(src)) root <- src
  skip_if(!nzchar(root) || !dir.exists(root), "TaxaWizard snippets not found")
  fs <- list.files(root, pattern = "^lik_prior_to_post.*\\.R$", full.names = TRUE)
  expect_gte(length(fs), 2L)
  for (f in fs) {
    code <- grep("^\\s*#", readLines(f, warn = FALSE), value = TRUE, invert = TRUE)
    expect_false(any(grepl("{{main_habitat}}", code, fixed = TRUE)), info = basename(f))
    expect_true(any(grepl("main_habitat\\s*=\\s*\\{\\{site_key\\}\\}", code)), info = basename(f))
  }
})

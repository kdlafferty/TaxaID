# join_priors(registry =): candidates meet priors by registry id. Fixtures in helper-registry.R.

.jr_site <- list(grid_id = "s1", main_habitat = "Rocky")
.jr_lik <- function(names, ranks = "species", types = "specific_candidate", obs = "E1") {
  data.frame(observation_id = obs, taxon_name = names, taxon_name_rank = ranks, hypothesis_type = types,
             score_likelihood = 0.5, genus = sub(" .*$", "", names), family = "Embiotocidae", stringsAsFactors = FALSE)
}
.jr_pri <- function(names, alpha) {
  data.frame(taxon_name = c(names, NA), taxon_name_rank = "species", grid_id = "s1", main_habitat = "Rocky",
             alpha = c(alpha, 0.5), beta = c(100 - alpha, 99.5), undetected_type = c(rep(NA, length(names)), "tier3"),
             stringsAsFactors = FALSE)
}
.jp <- function(...) suppressWarnings(suppressMessages(join_priors(..., site = .jr_site, rank_system = c("family", "genus", "species"), backbone_id = 11L)))

test_that("registry precedes the last formal (group_dark_diversity, 2027-01-01) of join_priors and defaults to NULL", {
  f <- formals(join_priors)
  expect_identical(utils::tail(names(f), 2L), c("registry", "group_dark_diversity"))
  expect_null(f$registry)
})

test_that("a call under a synonym meets the prior filed under the accepted name (Embiotoca / Hypsurus caryi)", {
  .rg_skip(); reg <- .rg_registry()
  lik <- .jr_lik(c("Embiotoca caryi", "Embiotoca jacksoni"))
  pri <- .jr_pri(c("Hypsurus caryi", "Embiotoca jacksoni"), c(20, 5))
  by_name <- .jp(lik, pri)
  expect_true(is.na(by_name$alpha[by_name$taxon_name == "Embiotoca caryi"]))   # the defect: floored
  out <- .jp(.rg_stamp(lik, reg, "joined"), .rg_stamp(pri, reg, "priors"), registry = reg)
  r <- out[out$taxon_name == "Hypsurus caryi", ]   # outputs carry the registry's accepted name
  expect_identical(nrow(r), 1L)
  expect_identical(r$taxon_name_verbatim, "Embiotoca caryi")
  expect_equal(r$alpha, 20)
  expect_identical(r$taxon_id, .rg_id(reg, "Hypsurus caryi"))
  expect_identical(r$genus, "Hypsurus")   # lineage from the tree, not the call's own genus column
  expect_identical(out$alpha[out$taxon_name == "Embiotoca jacksoni"], 5)
  expect_false(is.null(attr(out, "taxon_registry")))
  expect_identical(nrow(attr(out, "prior_floor_fallthrough")), 0L)
})

test_that("one observation holding a taxon under two names gives ONE hypothesis, named by the registry", {
  .rg_skip(); reg <- .rg_registry()
  lik <- .jr_lik(c("Embiotoca caryi", "Hypsurus caryi", "Embiotoca jacksoni"))
  pri <- .jr_pri(c("Hypsurus caryi", "Embiotoca jacksoni"), c(20, 5))
  by_name <- .jp(lik, pri)
  expect_identical(sum(by_name$taxon_name %in% c("Embiotoca caryi", "Hypsurus caryi")), 2L)   # the defect: two rows
  out <- .jp(.rg_stamp(lik, reg, "joined"), .rg_stamp(pri, reg, "priors"), registry = reg)
  hc <- out[out$taxon_id == .rg_id(reg, "Hypsurus caryi"), ]
  expect_identical(nrow(hc), 1L)
  expect_identical(hc$taxon_name, "Hypsurus caryi")
  expect_identical(hc$taxon_name_verbatim, "Embiotoca caryi | Hypsurus caryi")
  expect_identical(attr(out, "registry_join_counts")$n_likelihood_taxa_under_2plus_names, 1L)
})

test_that("a prior table holding one taxon under two names keeps the accepted name's row", {
  .rg_skip(); reg <- .rg_registry()
  lik <- .jr_lik("Hypsurus caryi")
  pri <- .jr_pri(c("Embiotoca caryi", "Hypsurus caryi"), c(40, 20))
  out <- .jp(.rg_stamp(lik, reg, "joined"), .rg_stamp(pri, reg, "priors"), registry = reg)
  expect_equal(out$alpha[out$taxon_name == "Hypsurus caryi"], 20)
  expect_setequal(attr(out, "merged_prior_rows")$taxon_name, c("Embiotoca caryi", "Hypsurus caryi"))
})

test_that("with a registry no backbone lookup is made", {
  .rg_skip(); reg <- .rg_registry()
  lik <- .jr_lik(c("Embiotoca caryi", "Embiotocidae"), ranks = c("species", "family"),
                 types = c("specific_candidate", "unreferenced_genus"))
  lik$genus[2] <- NA
  pri <- .jr_pri("Hypsurus caryi", 20)
  local_mocked_bindings(verify_taxon_names = function(...) stop("backbone lookup made"), .package = "TaxaTools")
  out <- .jp(.rg_stamp(lik, reg, "joined"), .rg_stamp(pri, reg, "priors"), registry = reg)
  expect_true("Embiotocidae" %in% out$taxon_name)
  expect_identical(out$family[out$taxon_name == "Embiotocidae"], "Embiotocidae")
})

test_that("join_priors(registry =) refuses an unstamped table", {
  .rg_skip(); reg <- .rg_registry()
  expect_error(join_priors(.jr_lik("Hypsurus caryi"), .rg_stamp(.jr_pri("Hypsurus caryi", 20), reg, "priors"),
                           site = .jr_site, backbone_id = 11L, registry = reg), "stamp")
})

test_that("a ring row takes its candidates' registry clade; where they split, it keeps its own and is listed", {
  .rg_skip(); reg <- .rg_registry()
  pri <- .jr_pri(c("Hypsurus caryi", "Embiotoca jacksoni"), c(20, 5))
  # the call's own lineage files Embiotoca caryi under genus Embiotoca, so its genus ring is named "Embiotoca"; the
  # registry places the species in Hypsurus: the ring must be the Hypsurus ring, or ring and candidate sit in two genera
  lik <- .jr_lik(c("Embiotoca caryi", "Embiotoca"), ranks = c("species", "genus"), types = c("specific_candidate", "unreferenced_species"))
  out <- .jp(.rg_stamp(lik, reg, "joined"), .rg_stamp(pri, reg, "priors"), registry = reg)
  ring <- out[out$hypothesis_type == "unreferenced_species", ]
  expect_identical(ring$taxon_id, .rg_id(reg, "Hypsurus"))
  expect_identical(ring$taxon_name, "Hypsurus")
  rk <- attr(out, "ring_rows_rekeyed")
  expect_identical(rk$outcome, "rekeyed"); expect_identical(rk$ring, "Embiotoca")
  # both a Hypsurus and an Embiotoca under the call's genus "Embiotoca": no single clade, so the ring keeps its own id
  lik2 <- .jr_lik(c("Embiotoca caryi", "Embiotoca jacksoni", "Embiotoca"), ranks = c("species", "species", "genus"),
                  types = c("specific_candidate", "specific_candidate", "unreferenced_species"))
  out2 <- .jp(.rg_stamp(lik2, reg, "joined"), .rg_stamp(pri, reg, "priors"), registry = reg)
  expect_identical(out2$taxon_id[out2$hypothesis_type == "unreferenced_species"], .rg_id(reg, "Embiotoca"))
  expect_identical(attr(out2, "ring_rows_rekeyed")$outcome, "candidates_split_kept")
  expect_identical(attr(out2, "registry_join_counts")$n_ring_rows_candidates_split, 1L)
})

test_that("ring keying copes with a table that has rings but no candidates", {
  .rg_skip(); reg <- .rg_registry()
  lik <- .jr_lik("Embiotoca", ranks = "genus", types = "unreferenced_species")
  out <- .jp(.rg_stamp(lik, reg, "joined"), .rg_stamp(.jr_pri("Hypsurus caryi", 20), reg, "priors"), registry = reg)
  expect_identical(out$taxon_id[out$hypothesis_type == "unreferenced_species"], .rg_id(reg, "Embiotoca"))
  expect_null(attr(out, "ring_rows_rekeyed"))
})

test_that("ring keying reads the candidates' own lineage from taxonomy_lookup when the likelihoods carry none", {
  .rg_skip(); reg <- .rg_registry()
  lik <- .jr_lik(c("Embiotoca caryi", "Embiotoca"), ranks = c("species", "genus"), types = c("specific_candidate", "unreferenced_species"))
  lik$genus <- NULL
  tl <- data.frame(taxon_name = "Embiotoca caryi", genus = "Embiotoca", family = "Embiotocidae", stringsAsFactors = FALSE)
  out <- suppressWarnings(suppressMessages(join_priors(.rg_stamp(lik, reg, "joined"), .rg_stamp(.jr_pri("Hypsurus caryi", 20), reg, "priors"),
    site = .jr_site, taxonomy_lookup = tl, rank_system = c("family", "genus", "species"), backbone_id = 11L, registry = reg)))
  expect_identical(out$taxon_id[out$hypothesis_type == "unreferenced_species"], .rg_id(reg, "Hypsurus"))
  expect_identical(attr(out, "ring_rows_rekeyed")$outcome, "rekeyed")
})

test_that("posterior_consensus(registry =) fills unreferenced lineage from the tree and makes no lookup", {
  .rg_skip(); reg <- .rg_registry()
  expect_identical(utils::tail(names(formals(posterior_consensus)), 3L), c("registry", "bar_restored_species", "name_groups"))
  lik <- .jr_lik(c("Embiotoca caryi", "Embiotoca jacksoni", "Embiotocidae"), ranks = c("species", "species", "family"),
                 types = c("specific_candidate", "specific_candidate", "unreferenced_genus"))
  jp <- .jp(.rg_stamp(lik, reg, "joined"), .rg_stamp(.jr_pri(c("Hypsurus caryi", "Embiotoca jacksoni"), c(20, 5)), reg, "priors"), registry = reg)
  jp$score_likelihood_mean <- jp$score_likelihood; jp$score_likelihood_sd <- 0.01
  set.seed(1); post <- suppressMessages(compute_posterior(jp, n_sims = 50L))
  expect_true("taxon_id" %in% names(post))
  post$order <- NA_character_   # a hole the name path would look up
  local_mocked_bindings(verify_taxon_names = function(...) stop("lookup made"), .package = "TaxaTools")
  cons <- suppressWarnings(suppressMessages(posterior_consensus(post, rank_system = c("order", "family", "genus", "species"),
            lookup_missing_taxonomy = TRUE, registry = reg)))
  expect_identical(nrow(cons), 1L)
  expect_false(identical(cons$unreferenced_taxonomy_lookup, "lookup_failed"))
  bad <- post; bad$taxon_id[1] <- "gbif:999999"
  expect_error(suppressMessages(posterior_consensus(bad, lookup_missing_taxonomy = TRUE, registry = reg)), "does not")
})

test_that("prior rows keyed: a singleton mirror takes its source species' lineage; a row with no id keeps its own", {
  .rg_skip(); reg <- .rg_registry()
  pri <- data.frame(taxon_name = c("Hypsurus caryi", NA, NA), taxon_name_rank = "species", grid_id = "s1", main_habitat = "Rocky",
                    alpha = c(20, 0.5, 0.5), beta = c(80, 99.5, 99.5), undetected_type = c(NA, "singleton_mirror", "global_floor"),
                    source_taxon_name = c(NA, "Embiotoca caryi", NA), genus = c("x", "Embiotoca", "keep"), family = c("x", "y", "keep"),
                    stringsAsFactors = FALSE)
  pri_s <- .rg_stamp(pri, reg, "priors")
  rg <- TaxaAssign:::.jp_registry_inputs(.rg_stamp(.jr_lik("Hypsurus caryi"), reg, "joined"), pri_s, NULL, NULL, NULL, reg)
  pw <- rg$priors
  expect_identical(pw$genus[2], .rg_id(reg, "Hypsurus"))     # mirror: its source (Embiotoca caryi = Hypsurus caryi)'s genus
  expect_identical(pw$genus[3], "keep"); expect_identical(pw$family[3], "keep")   # floor row: untouched
  expect_identical(pw$genus[1], .rg_id(reg, "Hypsurus"))
})

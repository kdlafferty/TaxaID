# tests/testthat/test-join_priors.R

library(dplyr)

# ---- Shared test data --------------------------------------------------------

.make_likelihoods <- function() {
  tibble(
    observation_id = rep("ESV_001", 3),
    taxon_name = c("Fundulus parvipinnis", "Fundulus lima", "Fundulidae"),
    taxon_name_rank = c("species", "species", "family"),
    hypothesis_type = c("specific_candidate", "specific_candidate", "unreferenced_genus"),
    score_likelihood = c(0.8, 0.3, 0.1),
    score_likelihood_mean = c(0.8, 0.3, 0.1),
    score_likelihood_sd = c(0.05, 0.04, 0.02),
    genus = c("Fundulus", "Fundulus", NA),
    family = c("Fundulidae", "Fundulidae", "Fundulidae"),
    species = c("Fundulus parvipinnis", "Fundulus lima", NA)
  )
}

.make_priors <- function() {
  tibble(
    taxon_name      = c("Fundulus parvipinnis", "Fundulus lima", "undetected_placeholder"),
    taxon_name_rank = c("species", "species", "species"),
    grid_id         = "Grid_34p1_m119p1",
    main_habitat    = "Estuarine Bay",
    alpha           = c(5, 2, 0.5),
    beta            = c(5, 8, 9.5),
    undetected_type = c(NA, NA, "tier3")
  )
}

# ---- Input validation --------------------------------------------------------

test_that("join_priors errors on non-data-frame likelihoods", {
  expect_error(
    join_priors(list(), .make_priors(),
      site = list(grid_id = "G", main_habitat = "H"),
      backbone_id = 11L
    ),
    "must be a data frame"
  )
})

test_that("join_priors errors on missing columns in likelihoods", {
  lik <- .make_likelihoods() |> select(-taxon_name)
  expect_error(
    join_priors(lik, .make_priors(),
      site = list(
        grid_id = "Grid_34p1_m119p1",
        main_habitat = "Estuarine Bay"
      ),
      backbone_id = 11L
    ),
    "missing required column"
  )
})

test_that("site = list(main_habitat = ...) alone auto-fills lat/lon from taxaexpect_priors' search_center attribute", {
  priors <- .make_priors()
  attr(priors, "search_center") <- list(lat = 34.1, lon = -119.1)

  out <- suppressMessages(suppressWarnings(join_priors(
    .make_likelihoods(), priors,
    site = list(main_habitat = "Estuarine Bay"),
    backbone_id = 11L
  )))
  expect_true(all(out$grid_id == "Grid_34p1_m119p1"))
  expect_true(all(out$main_habitat == "Estuarine Bay"))
})

test_that("site = list(main_habitat = ...) alone still errors when no search_center is available", {
  expect_error(
    join_priors(.make_likelihoods(), .make_priors(),
      site = list(main_habitat = "Estuarine Bay"),
      backbone_id = 11L
    ),
    "missing element"
  )
})

test_that("join_priors errors on missing site elements", {
  expect_error(
    join_priors(.make_likelihoods(), .make_priors(),
      site = list(grid_id = "G"),
      backbone_id = 11L
    ),
    "missing element"
  )
})

# ---- Single-site mode -------------------------------------------------------

test_that("join_priors works in single-site mode", {
  lik <- .make_likelihoods()
  pri <- .make_priors()
  site <- list(grid_id = "Grid_34p1_m119p1", main_habitat = "Estuarine Bay")

  out <- suppressMessages(join_priors(lik, pri, site = site, backbone_id = 11L))

  expect_s3_class(out, "data.frame")
  expect_true(all(c("prior_mean", "prior_alpha", "prior_beta") %in% names(out)))
  # All rows should have non-NA prior_mean
  expect_true(all(!is.na(out$prior_mean)))
})

# ---- Multi-site mode --------------------------------------------------------

test_that("join_priors works in multi-site mode", {
  lik <- .make_likelihoods()
  pri <- .make_priors()
  site_df <- data.frame(
    observation_id = "ESV_001",
    grid_id = "Grid_34p1_m119p1",
    main_habitat = "Estuarine Bay",
    stringsAsFactors = FALSE
  )

  out <- suppressMessages(join_priors(lik, pri, site = site_df, backbone_id = 11L))
  expect_s3_class(out, "data.frame")
  expect_true(all(c("prior_mean", "prior_alpha", "prior_beta") %in% names(out)))
})

test_that("join_priors preserves one row per site for a genuine multi-site observation (Session 138)", {
  # One observation, two candidates, two sites -- each candidate has a strong
  # prior at one site and a weak prior at the other. Before the Session 138
  # grid_id/main_habitat-aware distinct() fix, this collapsed to one row per
  # candidate (each matched to its own best site), discarding the site it was
  # actually detected at.
  lik <- tibble(
    observation_id        = "obs1",
    taxon_name            = c("Species_a", "Species_b"),
    taxon_name_rank       = "species",
    hypothesis_type       = "specific_candidate",
    score_likelihood      = 1,
    score_likelihood_mean = 1,
    score_likelihood_sd   = 0,
    genus                 = "Species",
    family                = "Familyx",
    species               = c("Species_a", "Species_b")
  )
  pri <- tibble(
    taxon_name      = c("Species_a", "Species_a", "Species_b", "Species_b"),
    taxon_name_rank = "species",
    grid_id         = c("site1", "site2", "site1", "site2"),
    main_habitat    = "Marine",
    alpha           = c(8, 1, 1, 8),
    beta            = c(2, 9, 9, 2),
    undetected_type = NA_character_
  )
  site_df <- tibble(
    observation_id = c("obs1", "obs1"),
    grid_id        = c("site1", "site2"),
    main_habitat   = c("Marine", "Marine")
  )

  out <- suppressMessages(join_priors(lik, pri,
    site = site_df,
    rank_system = c("family", "genus", "species"),
    backbone_id = 11L
  ))

  # 2 candidates x 2 sites = 4 rows, not collapsed to 2.
  expect_equal(nrow(out), 4L)
  expect_setequal(out$grid_id, c("site1", "site2"))
  a_site1 <- out$prior_mean[out$taxon_name == "Species_a" & out$grid_id == "site1"]
  a_site2 <- out$prior_mean[out$taxon_name == "Species_a" & out$grid_id == "site2"]
  expect_equal(a_site1, 0.8)
  expect_equal(a_site2, 0.1)
})

# ---- Coarse-rank expansion ---------------------------------------------------

# Fixtures for expansion tests: one observation with a family-rank match only.
.make_lik_family_only <- function() {
  tibble(
    observation_id        = "ESV_002",
    taxon_name            = "Gobiidae",
    taxon_name_rank       = "family",
    hypothesis_type       = "specific_candidate",
    score_likelihood      = 1.0,
    score_likelihood_mean = 1.0,
    score_likelihood_sd   = 0.0,
    genus                 = NA_character_,
    family                = "Gobiidae",
    species               = NA_character_
  )
}

.make_pri_gobiidae <- function() {
  # Three Gobiidae species: mirabilis dominates (prior_mean = 0.80),
  # flavimanus and ios each = 0.10 (after normalization within candidate set).
  tibble(
    taxon_name = c(
      "Gillichthys mirabilis", "Acanthogobius flavimanus",
      "Clevelandia ios"
    ),
    taxon_name_rank = "species",
    grid_id = "Grid_34p1_m119p1",
    main_habitat = "Estuarine",
    alpha = c(8, 1, 1),
    beta = c(2, 9, 9),
    undetected_type = NA_character_
  )
}

.make_expansion_taxonomy <- function() {
  tibble(
    taxon_name = c(
      "Gillichthys mirabilis", "Acanthogobius flavimanus",
      "Clevelandia ios"
    ),
    genus = c("Gillichthys", "Acanthogobius", "Clevelandia"),
    family = "Gobiidae"
  )
}

test_that("coarse-rank family row is expanded to species-level hypotheses", {
  lik <- .make_lik_family_only()
  pri <- .make_pri_gobiidae()
  site <- list(grid_id = "Grid_34p1_m119p1", main_habitat = "Estuarine")
  etax <- .make_expansion_taxonomy()

  out <- suppressMessages(
    join_priors(lik, pri,
      site = site, expansion_taxonomy = etax,
      rank_system = c("family", "genus", "species"),
      backbone_id = 11L
    )
  )

  # Original family-rank row should be replaced by species-level rows
  expect_true(all(out$taxon_name_rank == "species"))
  expect_true(all(out$hypothesis_type == "rank_expanded"))
  # All expanded rows carry the same observation_id
  expect_true(all(out$observation_id == "ESV_002"))
  # All rows have valid priors
  expect_true(all(!is.na(out$prior_mean)))
  expect_true(all(out$prior_mean > 0))
})

test_that("the backbone fallback does not fire for NA ranks BELOW a row's own rank", {
  # A family-rank row has NA genus and NA species STRUCTURALLY -- a family has
  # no single genus -- so those are not holes a backbone query can fill. The
  # old trigger was `rowSums(is.na(rank cols)) > 0`, which fired on every
  # coarse-rank row of every run AND could never be satisfied by its own
  # answer, because the NA that triggered it is still NA after a fully
  # successful lookup. Measured consequence: three live workflows made a live
  # name-service call per coarse row per run, and in a no-network run the
  # failure was a warning Rscript defers to exit.
  calls <- 0L
  local_mocked_bindings(
    verify_taxon_names = function(...) {
      calls <<- calls + 1L
      stop("verify_taxon_names must not be called for a structural NA")
    },
    .package = "TaxaTools"
  )
  lik <- .make_lik_family_only()
  pri <- .make_pri_gobiidae()
  # NO expansion_taxonomy, deliberately. With it, the family row is expanded
  # into species rows carrying full taxonomy and the coarse row no longer
  # reaches the fallback at all -- measured: the old code makes 0 calls with
  # expansion_taxonomy and 1 without. Adding it here would disarm this test
  # while leaving it green, so it stays out.
  out <- suppressMessages(suppressWarnings(join_priors(
    lik, pri,
    site = list(grid_id = "Grid_34p1_m119p1", main_habitat = "Estuarine"),
    rank_system = c("family", "genus", "species"),
    backbone_id = 11L
  )))
  expect_equal(calls, 0L)
  # and the structural NAs are still NA: the fix withholds a lookup, it does
  # not invent a genus for a family-rank row.
  fam <- out[out$taxon_name == "Gobiidae" & out$taxon_name_rank == "family", ]
  if (nrow(fam)) expect_true(all(is.na(fam$genus)))
})

test_that("the backbone fallback DOES still fire for an NA rank above a row's own rank", {
  # The companion: withholding must key on the rank relationship, not on
  # "coarse rows never ask". A species-rank row missing its family has a hole
  # a backbone query can fill, and must still ask.
  calls <- 0L
  local_mocked_bindings(
    verify_taxon_names = function(name_list, ...) {
      calls <<- calls + 1L
      stop("asked, as it should be")
    },
    .package = "TaxaTools"
  )
  lik <- .make_lik_family_only()
  lik$taxon_name <- "Gillichthys mirabilis"
  lik$taxon_name_rank <- "species"
  lik$species <- "Gillichthys mirabilis"
  lik$genus <- "Gillichthys"
  lik$family <- NA_character_          # the hole, ABOVE the row's own rank
  pri <- .make_pri_gobiidae()
  suppressMessages(suppressWarnings(join_priors(
    lik, pri,
    site = list(grid_id = "Grid_34p1_m119p1", main_habitat = "Estuarine"),
    rank_system = c("family", "genus", "species"),
    backbone_id = 11L
  )))
  expect_gt(calls, 0L)
})

test_that("expansion_cumulative_prior limits the number of species retained", {
  lik <- .make_lik_family_only()
  pri <- .make_pri_gobiidae()
  site <- list(grid_id = "Grid_34p1_m119p1", main_habitat = "Estuarine")
  etax <- .make_expansion_taxonomy()

  # mirabilis norm_prior = 0.80; cumulative reaches 0.75 with mirabilis alone
  out_tight <- suppressMessages(
    join_priors(lik, pri,
      site = site, expansion_taxonomy = etax,
      rank_system = c("family", "genus", "species"),
      expansion_cumulative_prior = 0.75,
      backbone_id = 11L
    )
  )
  expect_equal(nrow(out_tight), 1L)
  expect_equal(out_tight$taxon_name, "Gillichthys mirabilis")

  # At 0.90, mirabilis alone (0.80) is insufficient; flavimanus added (cumsum 0.90)
  out_wide <- suppressMessages(
    join_priors(lik, pri,
      site = site, expansion_taxonomy = etax,
      rank_system = c("family", "genus", "species"),
      expansion_cumulative_prior = 0.90,
      backbone_id = 11L
    )
  )
  expect_equal(nrow(out_wide), 2L)
  expect_true("Gillichthys mirabilis" %in% out_wide$taxon_name)
  expect_true("Acanthogobius flavimanus" %in% out_wide$taxon_name)
})

test_that("expansion_min_prior floor removes low-probability species", {
  lik <- .make_lik_family_only()
  pri <- .make_pri_gobiidae()
  site <- list(grid_id = "Grid_34p1_m119p1", main_habitat = "Estuarine")
  etax <- .make_expansion_taxonomy()

  # With expansion_min_prior = 0.15, all three species have norm_prior <= 0.10
  # for flavimanus and ios -- both are excluded; only mirabilis (0.80) survives
  out <- suppressMessages(
    join_priors(lik, pri,
      site = site, expansion_taxonomy = etax,
      rank_system = c("family", "genus", "species"),
      expansion_min_prior = 0.15,
      expansion_cumulative_prior = 1.0,
      backbone_id = 11L
    )
  )
  expect_equal(nrow(out), 1L)
  expect_equal(out$taxon_name, "Gillichthys mirabilis")
})

test_that("NULL expansion_taxonomy emits a warning and falls back to dark floor", {
  lik <- .make_lik_family_only()
  pri <- .make_pri_gobiidae()
  site <- list(grid_id = "Grid_34p1_m119p1", main_habitat = "Estuarine")

  # Add a global_floor row so the dark fallback has something to use
  pri_with_floor <- bind_rows(
    pri,
    tibble(
      taxon_name = NA_character_, taxon_name_rank = "species",
      grid_id = NA_character_, main_habitat = NA_character_,
      alpha = 1, beta = 99, undetected_type = "global_floor"
    )
  )

  expect_warning(
    out <- suppressMessages(
      join_priors(lik, pri_with_floor,
        site = site,
        expansion_taxonomy = NULL,
        rank_system = c("family", "genus", "species"),
        backbone_id = 11L
      )
    ),
    regexp = "coarse-rank"
  )

  # Row remains at family rank and receives the dark floor prior
  expect_equal(nrow(out), 1L)
  expect_equal(out$taxon_name_rank, "family")
  expect_true(!is.na(out$prior_mean))
})

test_that("expansion falls back to dark floor when family absent from priors", {
  lik <- .make_lik_family_only()
  # Priors only contain Fundulidae species, not Gobiidae
  pri <- .make_priors()
  site <- list(grid_id = "Grid_34p1_m119p1", main_habitat = "Estuarine Bay")
  etax <- .make_expansion_taxonomy() # has Gobiidae species

  # The priors grid/habitat don't match either, but even if we use a compatible
  # site, Gobiidae is absent from .make_priors() -> fallback
  pri_gobiidae_site <- tibble(
    taxon_name = NA_character_, taxon_name_rank = "species",
    grid_id = NA_character_, main_habitat = NA_character_,
    alpha = 1, beta = 99, undetected_type = "global_floor"
  )
  pri_estuarine <- bind_rows(
    mutate(.make_priors(), main_habitat = "Estuarine"),
    pri_gobiidae_site
  )

  out <- suppressMessages(
    join_priors(.make_lik_family_only(), pri_estuarine,
      site = list(grid_id = "Grid_34p1_m119p1", main_habitat = "Estuarine"),
      expansion_taxonomy = etax,
      rank_system = c("family", "genus", "species"),
      backbone_id = 11L
    )
  )

  # Gobiidae expansion finds no species in pri_estuarine -> dark floor on family row
  expect_equal(nrow(out), 1L)
  expect_equal(out$taxon_name_rank, "family")
  expect_true(!is.na(out$prior_mean))
})

# ---- Habitat-agnostic named-species prior fallback --------------------------
# Real bug found and fixed this session: TaxaExpect::generate_domestic_food_priors()
# emits rows with main_habitat = NA on purpose (a food/domestic species has no
# single correct habitat value) and, until this session, also with
# taxon_name_rank unset -- both meant the primary composite-key join could
# never match these rows against a real observation. Confirmed on real
# GreatLakes2023 data (a real Gadus morhua domestic-food row never matched;
# the affected observation fell back to the generic floor instead).

.make_ha_lik <- function(taxon_name = "Gadus morhua", observation_id = "ESV_100") {
  tibble(
    observation_id = observation_id,
    taxon_name = taxon_name,
    taxon_name_rank = "species",
    hypothesis_type = "specific_candidate",
    score_likelihood = 0.9,
    score_likelihood_mean = 0.9,
    score_likelihood_sd = 0.02,
    genus = "Gadus",
    family = "Gadidae",
    species = taxon_name
  )
}

test_that("a habitat-agnostic named-species prior (main_habitat = NA) rescues an otherwise-unmatched taxon", {
  lik <- .make_ha_lik()
  pri <- tibble(
    taxon_name      = c("Gadus morhua", "undetected_placeholder"),
    taxon_name_rank = "species",
    grid_id         = "Grid_41p4_m86p7",
    main_habitat    = c(NA_character_, "Lentic"),
    alpha           = c(5, 0.5),
    beta            = c(8775, 9.5),
    undetected_type = c(NA, "global_floor")
  )
  site <- list(grid_id = "Grid_41p4_m86p7", main_habitat = "Lentic")

  out <- suppressMessages(join_priors(lik, pri, site = site, backbone_id = 11L))

  expect_equal(out$prior_alpha, 5)
  expect_equal(out$prior_beta, 8775)
})

test_that("a real per-habitat match still wins over a habitat-agnostic fallback row for the same taxon", {
  lik <- .make_ha_lik()
  pri <- tibble(
    taxon_name      = c("Gadus morhua", "Gadus morhua", "undetected_placeholder"),
    taxon_name_rank = "species",
    grid_id         = "Grid_41p4_m86p7",
    main_habitat    = c(NA_character_, "Lentic", "Lentic"),
    alpha           = c(5, 50, 0.5),
    beta            = c(8775, 50, 9.5),
    undetected_type = c(NA, NA, "global_floor")
  )
  site <- list(grid_id = "Grid_41p4_m86p7", main_habitat = "Lentic")

  out <- suppressMessages(join_priors(lik, pri, site = site, backbone_id = 11L))

  expect_equal(out$prior_alpha, 50)
  expect_equal(out$prior_beta, 50)
})

test_that("multiple habitat-agnostic rows for the same taxon/site collapse to the strongest, not an ambiguous many-to-many join", {
  lik <- .make_ha_lik()
  pri <- tibble(
    taxon_name      = c("Gadus morhua", "Gadus morhua", "undetected_placeholder"),
    taxon_name_rank = "species",
    grid_id         = "Grid_41p4_m86p7",
    main_habitat    = c(NA_character_, NA_character_, "Lentic"),
    alpha           = c(5, 20, 0.5), # theta_mean 5/8780 vs 20/8795 -- second stronger
    beta            = c(8775, 8775, 9.5),
    undetected_type = c(NA, NA, "global_floor")
  )
  site <- list(grid_id = "Grid_41p4_m86p7", main_habitat = "Lentic")

  out <- suppressMessages(join_priors(lik, pri, site = site, backbone_id = 11L))

  expect_equal(nrow(out), 1L)
  expect_equal(out$prior_alpha, 20)
})

test_that("a habitat-agnostic row at a DIFFERENT grid_id is never applied", {
  lik <- .make_ha_lik()
  pri <- tibble(
    taxon_name      = c("Gadus morhua", "undetected_placeholder"),
    taxon_name_rank = "species",
    grid_id         = c("Grid_99p9_m99p9", "Grid_41p4_m86p7"),
    main_habitat    = c(NA_character_, "Lentic"),
    alpha           = c(5, 0.5),
    beta            = c(8775, 9.5),
    undetected_type = c(NA, "global_floor")
  )
  site <- list(grid_id = "Grid_41p4_m86p7", main_habitat = "Lentic")

  out <- suppressMessages(join_priors(lik, pri, site = site, backbone_id = 11L))

  # Must NOT pick up the other grid's habitat-agnostic row -- falls back to
  # the generic global floor instead.
  expect_equal(out$prior_alpha, 0.5)
  expect_equal(out$prior_beta, 9.5)
})

test_that("join_priors reports how many habitat-agnostic fallback rows were applied", {
  lik <- .make_ha_lik()
  pri <- tibble(
    taxon_name      = c("Gadus morhua", "undetected_placeholder"),
    taxon_name_rank = "species",
    grid_id         = "Grid_41p4_m86p7",
    main_habitat    = c(NA_character_, "Lentic"),
    alpha           = c(5, 0.5),
    beta            = c(8775, 9.5),
    undetected_type = c(NA, "global_floor")
  )
  site <- list(grid_id = "Grid_41p4_m86p7", main_habitat = "Lentic")

  msgs <- capture_messages(
    join_priors(lik, pri, site = site, backbone_id = 11L)
  )
  expect_true(any(grepl("habitat-agnostic named-species prior", msgs)))
})

# ---- Modelled-species floor promotion: scoped by cause (2026-08-26) ---------
# The Session-117 promotion previously fired on ANY joined prior below the
# singleton-mirror mean. The 2026-08-26 GreatLakes upranking review showed this
# silently clamped every evidence_blend/domestic row to exact singleton parity,
# erasing the graded weight design (byte-identical consensus across a 4x d_half
# sweep). Now: evidence-derived rows are never promoted; modelled rows are
# promoted only on a genuine habitat mismatch (observed_in_habitat FALSE);
# priors lacking observed_in_habitat entirely keep the old blanket behavior.

.make_promo_lik <- function(taxa) {
  tibble(
    observation_id        = "ESV_200",
    taxon_name            = taxa,
    taxon_name_rank       = "species",
    hypothesis_type       = "specific_candidate",
    score_likelihood      = 0.9,
    score_likelihood_mean = 0.9,
    score_likelihood_sd   = 0.02,
    genus                 = "Perca",
    family                = "Percidae",
    species               = taxa
  )
}

# Priors with a real singleton mirror (mean 0.02) so the promotion floor exists,
# plus a global floor row so unmodelled-species fallback machinery is satisfied.
.make_promo_priors <- function(extra) {
  base <- tibble(
    taxon_name      = c(NA_character_, NA_character_),
    taxon_name_rank = "species",
    grid_id         = "Grid_41p4_m86p7",
    main_habitat    = "Lentic",
    alpha           = c(0.04, 1),
    beta            = c(1.96, 999),
    undetected_type = c("singleton_mirror", "global_floor")
  )
  dplyr::bind_rows(base, extra)
}

.promo_site <- list(grid_id = "Grid_41p4_m86p7", main_habitat = "Lentic")

test_that("an evidence_blend row below the singleton mean is NEVER promoted", {
  pri <- .make_promo_priors(tibble(
    taxon_name      = "Sander lucioperca",
    taxon_name_rank = "species",
    grid_id         = "Grid_41p4_m86p7",
    main_habitat    = "Lentic",
    alpha           = 0.01, # theta = 0.005, below the 0.02 singleton mean
    beta            = 1.99,
    undetected_type = "evidence_blend",
    model_tier      = "tier_undetected_evidence"
  ))
  out <- suppressMessages(suppressWarnings(join_priors(
    .make_promo_lik("Sander lucioperca"), pri,
    site = .promo_site, backbone_id = 11L
  )))
  row <- out[out$taxon_name == "Sander lucioperca", ]
  expect_equal(row$prior_mean[1], 0.005, tolerance = 1e-8)
  expect_equal(row$prior_alpha[1], 0.01, tolerance = 1e-8)
})

test_that("a habitat-agnostic tier_domestic_food row rescued by the fallback is not promoted either", {
  pri <- .make_promo_priors(tibble(
    taxon_name      = "Gadus morhua",
    taxon_name_rank = "species",
    grid_id         = "Grid_41p4_m86p7",
    main_habitat    = NA_character_, # habitat-agnostic by design
    alpha           = 5,
    beta            = 8775, # theta ~= 0.00057, far below 0.02
    undetected_type = NA_character_,
    model_tier      = "tier_domestic_food"
  ))
  out <- suppressMessages(suppressWarnings(join_priors(
    .make_promo_lik("Gadus morhua"), pri,
    site = .promo_site, backbone_id = 11L
  )))
  row <- out[out$taxon_name == "Gadus morhua", ]
  expect_equal(row$prior_mean[1], 5 / 8780, tolerance = 1e-8)
})

test_that("a modelled row below the singleton mean IS promoted when observed_in_habitat is FALSE", {
  pri <- .make_promo_priors(tibble(
    taxon_name          = "Perca flavescens",
    taxon_name_rank     = "species",
    grid_id             = "Grid_41p4_m86p7",
    main_habitat        = "Lentic",
    alpha               = 0.01, # theta = 0.001 -- habitat-extrapolated collapse
    beta                = 9.99,
    undetected_type     = NA_character_,
    model_tier          = "tier1",
    observed_in_habitat = FALSE
  ))
  out <- suppressMessages(suppressWarnings(join_priors(
    .make_promo_lik("Perca flavescens"), pri,
    site = .promo_site, backbone_id = 11L
  )))
  row <- out[out$taxon_name == "Perca flavescens", ]
  expect_equal(row$prior_mean[1], 0.02, tolerance = 1e-8) # singleton mean
})

test_that("a modelled row below the singleton mean is NOT promoted when observed_in_habitat is TRUE", {
  pri <- .make_promo_priors(tibble(
    taxon_name          = "Perca flavescens",
    taxon_name_rank     = "species",
    grid_id             = "Grid_41p4_m86p7",
    main_habitat        = "Lentic",
    alpha               = 0.01, # theta = 0.001 -- genuine in-habitat rarity
    beta                = 9.99,
    undetected_type     = NA_character_,
    model_tier          = "tier1",
    observed_in_habitat = TRUE
  ))
  out <- suppressMessages(suppressWarnings(join_priors(
    .make_promo_lik("Perca flavescens"), pri,
    site = .promo_site, backbone_id = 11L
  )))
  row <- out[out$taxon_name == "Perca flavescens", ]
  expect_equal(row$prior_mean[1], 0.001, tolerance = 1e-8)
})

test_that("priors with no observed_in_habitat column keep the pre-redesign blanket promotion", {
  pri <- .make_promo_priors(tibble(
    taxon_name      = "Perca flavescens",
    taxon_name_rank = "species",
    grid_id         = "Grid_41p4_m86p7",
    main_habitat    = "Lentic",
    alpha           = 0.01,
    beta            = 9.99,
    undetected_type = NA_character_
  ))
  out <- suppressMessages(suppressWarnings(join_priors(
    .make_promo_lik("Perca flavescens"), pri,
    site = .promo_site, backbone_id = 11L
  )))
  row <- out[out$taxon_name == "Perca flavescens", ]
  expect_equal(row$prior_mean[1], 0.02, tolerance = 1e-8) # old behavior retained
})

test_that("prior_branch gates promotion: only kernel_estimated rows are eligible", {
  # A transport-branch row below the singleton mean must NOT be promoted even
  # with a habitat mismatch -- its magnitude is the design (the measured
  # transport rate), not a habitat-extrapolation artifact.
  pri <- .make_promo_priors(tibble(
    taxon_name          = "Sus scrofa",
    taxon_name_rank     = "species",
    grid_id             = "Grid_41p4_m86p7",
    main_habitat        = "Lentic",
    alpha               = 0.01,
    beta                = 9.99,
    undetected_type     = NA_character_,
    model_tier          = "tier1", # legacy label alone would allow promotion
    observed_in_habitat = FALSE,
    prior_branch        = "transport"
  ))
  out <- suppressMessages(suppressWarnings(join_priors(
    .make_promo_lik("Sus scrofa"), pri,
    site = .promo_site, backbone_id = 11L
  )))
  row <- out[out$taxon_name == "Sus scrofa", ]
  expect_equal(row$prior_mean[1], 0.001, tolerance = 1e-8) # NOT promoted

  # A kernel_estimated row with a genuine habitat mismatch stays promotable.
  pri2 <- .make_promo_priors(tibble(
    taxon_name          = "Sus scrofa",
    taxon_name_rank     = "species",
    grid_id             = "Grid_41p4_m86p7",
    main_habitat        = "Lentic",
    alpha               = 0.01,
    beta                = 9.99,
    undetected_type     = NA_character_,
    model_tier          = "tier1",
    observed_in_habitat = FALSE,
    prior_branch        = "kernel_estimated"
  ))
  out2 <- suppressMessages(suppressWarnings(join_priors(
    .make_promo_lik("Sus scrofa"), pri2,
    site = .promo_site, backbone_id = 11L
  )))
  row2 <- out2[out2$taxon_name == "Sus scrofa", ]
  expect_equal(row2$prior_mean[1], 0.02, tolerance = 1e-8) # promoted
})

test_that("an unrecognised prior_branch value stops the promotion gate loudly", {
  # 1.0 has no predecessor: a pre-1.0 label (e.g. the retired
  # "resident_observed" alias) on a cached prior table must error, not
  # silently drop out of (or into) the promotion filter.
  pri <- .make_promo_priors(tibble(
    taxon_name          = "Sus scrofa",
    taxon_name_rank     = "species",
    grid_id             = "Grid_41p4_m86p7",
    main_habitat        = "Lentic",
    alpha               = 0.01,
    beta                = 9.99,
    undetected_type     = NA_character_,
    model_tier          = "tier1",
    observed_in_habitat = FALSE,
    prior_branch        = "resident_observed"
  ))
  err <- tryCatch(
    suppressMessages(suppressWarnings(join_priors(
      .make_promo_lik("Sus scrofa"), pri,
      site = .promo_site, backbone_id = 11L
    ))),
    error = function(e) e
  )
  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "resident_observed", fixed = TRUE)
  expect_match(conditionMessage(err), "kernel_estimated", fixed = TRUE)
})

test_that("join_priors() names the problem when the site has no prior rows", {
  expect_error(
    join_priors(.make_likelihoods(), .make_priors(),
      site = list(grid_id = "Grid_00p0_m000p0", main_habitat = "Estuarine Bay"),
      backbone_id = 11L
    ),
    "has no rows in"
  )
  expect_error(
    join_priors(.make_likelihoods(), .make_priors(),
      site = list(grid_id = "Grid_34p1_m119p1", main_habitat = "Freshwater"),
      backbone_id = 11L
    ),
    "Habitats present at that grid"
  )
})

test_that("join_priors() reports the join rate per rank", {
  msgs <- character(0)
  withCallingHandlers(
    join_priors(.make_likelihoods(), .make_priors(),
      site = list(grid_id = "Grid_34p1_m119p1", main_habitat = "Estuarine Bay"),
      backbone_id = 11L
    ),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") }
  )
  rate <- grep("join rate by rank", msgs, value = TRUE)
  expect_length(rate, 1L)
  expect_match(rate, "species: 2 of 2 candidate taxa matched a prior", fixed = TRUE)
})

test_that("the redundancy filter never removes unreferenced hypotheses", {
  # An unsequenced species of Fundulus (genus rank) and an unsequenced genus of
  # Fundulidae (family rank) compete with the species candidates; they are not
  # coarser labels for them. A genus-rank SPECIFIC candidate in the same
  # lineage is still a redundant coarser label and is still removed.
  lik <- bind_rows(
    .make_likelihoods(),
    tibble(
      observation_id = "ESV_001",
      taxon_name = c("Fundulus", "Fundulus"),
      taxon_name_rank = "genus",
      hypothesis_type = c("unreferenced_species", "specific_candidate"),
      score_likelihood = c(0.2, 0.15),
      score_likelihood_mean = c(0.2, 0.15),
      score_likelihood_sd = 0.02,
      genus = "Fundulus", family = "Fundulidae", species = NA_character_
    )
  )
  site <- list(grid_id = "Grid_34p1_m119p1", main_habitat = "Estuarine Bay")
  out <- suppressMessages(suppressWarnings(
    join_priors(lik, .make_priors(), site = site, backbone_id = 11L)
  ))
  types <- paste(out$taxon_name, out$hypothesis_type)
  expect_true("Fundulus unreferenced_species" %in% types)
  expect_true("Fundulidae unreferenced_genus" %in% types)
  expect_false("Fundulus specific_candidate" %in% types)
  expect_true(all(c("Fundulus parvipinnis", "Fundulus lima") %in% out$taxon_name))
})

test_that("a blank genus in the taxonomy lookup does not multiply generic rows", {
  lik <- tibble(
    observation_id = "ESV_001",
    taxon_name = c("Fundulus parvipinnis", "Fundulidae"),
    taxon_name_rank = c("species", "family"),
    hypothesis_type = c("specific_candidate", "unreferenced_genus"),
    score_likelihood = c(0.8, 0.1), score_likelihood_mean = c(0.8, 0.1),
    score_likelihood_sd = 0.02,
    genus = c("Fundulus", ""), family = "Fundulidae", species = c("Fundulus parvipinnis", "")
  )
  # a lookup in which several families have family-level references (genus "")
  lookup <- tibble(
    taxon_name = c("Fundulidae", "Salmonidae", "Cottidae", "Fundulus parvipinnis"),
    genus = c("", "", "", "Fundulus"),
    family = c("Fundulidae", "Salmonidae", "Cottidae", "Fundulidae"),
    species = c("", "", "", "Fundulus parvipinnis")
  )
  site <- list(grid_id = "Grid_34p1_m119p1", main_habitat = "Estuarine Bay")
  out <- suppressMessages(suppressWarnings(
    join_priors(lik, .make_priors(), site = site, taxonomy_lookup = lookup, backbone_id = 11L)
  ))
  expect_equal(sum(out$taxon_name == "Fundulidae"), 1L)
  expect_true(all(is.na(out$genus[out$taxon_name == "Fundulidae"])))
})

test_that("a genus name shared by two families does not multiply rows", {
  lik <- tibble(
    observation_id = "ESV_001",
    taxon_name = c("Eisenia arborea", "Eisenia fetida", "Eisenia"),
    taxon_name_rank = c("species", "species", "genus"),
    hypothesis_type = c("specific_candidate", "specific_candidate", "unreferenced_species"),
    score_likelihood = c(0.8, 0.3, 0.1), score_likelihood_mean = c(0.8, 0.3, 0.1),
    score_likelihood_sd = 0.02,
    genus = "Eisenia",
    family = c("Lessoniaceae", "Lumbricidae", NA), # a kelp and an earthworm
    species = c("Eisenia arborea", "Eisenia fetida", NA)
  )
  site <- list(grid_id = "Grid_34p1_m119p1", main_habitat = "Estuarine Bay")
  out <- suppressMessages(suppressWarnings(
    join_priors(lik, .make_priors(), site = site, backbone_id = 11L)
  ))
  expect_equal(nrow(out[out$observation_id == "ESV_001" & out$taxon_name == "Eisenia", ]), 1L)
  expect_equal(sum(out$taxon_name == "Eisenia arborea"), 1L)
})

test_that("join_priors stamps the site's kernel record concentration on every row", {
  lk <- data.frame(observation_id = "ASV_1",
    taxon_name = c("Gadus morhua", "Gadus chalcogrammus", "Gadus macrocephalus"),
    taxon_name_rank = "species", genus = "Gadus", family = "Gadidae", stringsAsFactors = FALSE)
  pr <- data.frame(taxon_name = c("Gadus morhua", "Gadus chalcogrammus", "Other sp", NA),
    taxon_name_rank = c("species", "species", "species", NA), grid_id = "G1", main_habitat = "Marine",
    alpha = c(30, 5, 1, 0.01), beta = c(970, 995, 1999, 999.99),
    prior_branch = c("kernel_estimated", "kernel_estimated", "kernel_estimated", "resident_undetected"),
    undetected_type = c(NA, NA, NA, "global_floor"), stringsAsFactors = FALSE)
  out <- suppressWarnings(suppressMessages(join_priors(lk, pr,
    site = list(grid_id = "G1", main_habitat = "Marine"), backbone_id = 11L)))
  # median of 1000, 1000, 2000 over kernel rows only; the floor row is ignored
  expect_true("prior_site_records" %in% names(out))
  expect_equal(unname(out$prior_site_records), rep(1000, nrow(out)))
})


# ---- Taxa that matched no prior: the synonym case must be visible -----------
# The join is an exact string match, so a call under a currently accepted name
# cannot meet a prior row filed under the old one. The floored row is then
# indistinguishable from an honest absence unless it is reported.

.syn_lik <- function() {
  tibble(
    observation_id = rep("ESV_001", 2),
    # Phanerodon vacca is the current name; the prior below is filed under the
    # old Rhacochilus vacca, so this call cannot join.
    taxon_name = c("Fundulus parvipinnis", "Phanerodon vacca"),
    taxon_name_rank = c("species", "species"),
    hypothesis_type = c("specific_candidate", "specific_candidate"),
    score_likelihood = c(0.8, 0.5),
    score_likelihood_mean = c(0.8, 0.5),
    score_likelihood_sd = c(0.05, 0.04),
    genus = c("Fundulus", "Phanerodon"),
    family = c("Fundulidae", "Embiotocidae"),
    species = c("Fundulus parvipinnis", "Phanerodon vacca")
  )
}

.syn_priors <- function(name = "Rhacochilus vacca") {
  p <- tibble(
    taxon_name      = c("Fundulus parvipinnis", name, "undetected_placeholder"),
    taxon_name_rank = c("species", "species", "species"),
    grid_id         = "Grid_34p1_m119p1",
    main_habitat    = "Estuarine Bay",
    alpha           = c(5, 4, 0.5),
    beta            = c(5, 6, 9.5),
    undetected_type = c(NA, NA, "tier3")
  )
  attr(p, "search_center") <- list(lat = 34.1, lon = -119.1)
  p
}

.fallthrough <- function(x) attr(x, "prior_floor_fallthrough")

test_that("join_priors reports a taxon that matched no prior under its own name", {
  out <- suppressMessages(suppressWarnings(join_priors(
    .syn_lik(), .syn_priors(),
    site = list(main_habitat = "Estuarine Bay"), backbone_id = 11L
  )))
  ft <- .fallthrough(out)
  expect_s3_class(ft, "data.frame")
  expect_identical(names(ft), c("taxon_name", "taxon_name_rank"))
  # the synonym-mismatched call is named; the one that joined is not
  expect_true("Phanerodon vacca" %in% ft$taxon_name)
  expect_false("Fundulus parvipinnis" %in% ft$taxon_name)
})

test_that("join_priors reports nothing when the prior is filed under the name used", {
  # the detector has to be able to come back EMPTY, or it only ever confirms
  # what we already believed
  out <- suppressMessages(suppressWarnings(join_priors(
    .syn_lik(), .syn_priors(name = "Phanerodon vacca"),
    site = list(main_habitat = "Estuarine Bay"), backbone_id = 11L
  )))
  ft <- .fallthrough(out)
  expect_equal(nrow(ft), 0L)
  expect_identical(names(ft), c("taxon_name", "taxon_name_rank"))
})

test_that("join_priors carries the fallthrough table on every return", {
  # present-but-empty is part of the contract, so a caller can read it
  # unconditionally
  out <- suppressMessages(suppressWarnings(join_priors(
    .make_likelihoods(), .make_priors(),
    site = list(grid_id = "Grid_34p1_m119p1", main_habitat = "Estuarine Bay"),
    backbone_id = 11L
  )))
  expect_false(is.null(.fallthrough(out)))
  expect_s3_class(.fallthrough(out), "data.frame")
})

# ---- taxonomy_cache_dir: the fallback's name lookups use the run's name cache ----

test_that("REVIEW JP: taxonomy_cache_dir follows the released formals (then registry), default NULL, released formals an exact prefix", {
  f <- names(formals(join_priors))
  released <- c("likelihoods", "taxaexpect_priors", "site", "taxonomy_lookup", "rank_system",
                "expansion_taxonomy", "expansion_min_prior", "expansion_cumulative_prior",
                "singleton_taxonomy", "backbone_id")
  expect_identical(f[seq_along(released)], released)
  expect_identical(f[-seq_along(released)], c("taxonomy_cache_dir", "registry", "group_dark_diversity"))
  expect_null(formals(join_priors)$taxonomy_cache_dir)
})

.jp_fallback_args <- function(...) {
  got <- NULL
  local_mocked_bindings(
    verify_taxon_names = function(name_list, ...) {
      got <<- list(...)
      stop("captured")
    },
    .package = "TaxaTools"
  )
  lik <- .make_lik_family_only()
  lik$taxon_name <- "Gillichthys mirabilis"
  lik$taxon_name_rank <- "species"
  lik$species <- "Gillichthys mirabilis"
  lik$genus <- "Gillichthys"
  lik$family <- NA_character_
  suppressMessages(suppressWarnings(join_priors(
    lik, .make_pri_gobiidae(),
    site = list(grid_id = "Grid_34p1_m119p1", main_habitat = "Estuarine"),
    rank_system = c("family", "genus", "species"),
    backbone_id = 11L, ...
  )))
  got
}

test_that("by default the fallback sends no cache_dir (the lookup is uncached)", {
  got <- .jp_fallback_args()
  expect_false(is.null(got))
  expect_false("cache_dir" %in% names(got))
})

test_that("taxonomy_cache_dir reaches verify_taxon_names() as cache_dir", {
  skip_if_not("taxonomy_cache_dir" %in% names(formals(join_priors)))
  d <- tempfile("jp_cache_")
  got <- .jp_fallback_args(taxonomy_cache_dir = d)
  expect_identical(got$cache_dir, d)
})

test_that("taxonomy_cache_dir must be NULL or one path", {
  skip_if_not("taxonomy_cache_dir" %in% names(formals(join_priors)))
  expect_error(.jp_fallback_args(taxonomy_cache_dir = c("a", "b")), "taxonomy_cache_dir")
  expect_error(.jp_fallback_args(taxonomy_cache_dir = NA_character_), "taxonomy_cache_dir")
})

test_that("likelihoods with no lineage columns stop with a readable error, with and without a registry", {
  lab <- data.frame(observation_id = "o1", taxon_name = c("Embiotoca jacksoni", "Embiotocidae"), taxon_name_rank = c("species", "family"),
                    hypothesis_type = c("specific_candidate", "unreferenced_genus"), score_likelihood = c(0.5, 0.1), stringsAsFactors = FALSE)
  lab$score_likelihood_mean <- lab$score_likelihood; lab$score_likelihood_sd <- 0.02
  pri <- data.frame(taxon_name = c("Embiotoca jacksoni", NA), taxon_name_rank = "species", grid_id = "s1", main_habitat = "Rocky",
                    alpha = c(20, 1), beta = c(80, 999), undetected_type = c(NA, "global_floor"), stringsAsFactors = FALSE)
  pri$theta_mean <- pri$alpha / (pri$alpha + pri$beta)
  jp <- function(l, p, ...) suppressWarnings(suppressMessages(join_priors(l, p, site = list(grid_id = "s1", main_habitat = "Rocky"),
                                                                          taxonomy_lookup = lab, rank_system = c("family", "genus", "species"),
                                                                          backbone_id = 11, ...)))
  expect_error(jp(lab, pri), "lineage column.*family.*fill_higher_ranks")
  skip_if_not("parent_at" %in% getNamespaceExports("TaxaTools"), "TaxaTools without the taxon registry")
  reg <- .rg_registry()
  expect_error(jp(.rg_stamp(lab, reg, "joined"), .rg_stamp(pri, reg, "priors"), registry = reg),
               "lineage column.*family.*parent_at")
  # the lineage given by taxonomy_lookup is enough
  tl <- data.frame(taxon_name = c("Embiotoca jacksoni", "Embiotocidae"), genus = c("Embiotoca", NA), family = "Embiotocidae")
  expect_s3_class(suppressWarnings(suppressMessages(join_priors(lab, pri, site = list(grid_id = "s1", main_habitat = "Rocky"),
    taxonomy_lookup = tl, rank_system = c("family", "genus", "species"), backbone_id = 11))), "data.frame")
})

# ---- singleton-mirror lineage: a priors table that carries rank columns (2026-12-31) -------------------------------------
# join_priors() merged the singleton-mirror rows, which keep the priors table's own rank columns, with singleton_taxonomy,
# so R renamed both copies (genus.x / genus.y) and .compute_dark_diversity_groups() found no rank in common: every unmodelled
# candidate was labelled "no_phylum" and kept the flat floor, with no message. CI v8's priors carry phylum..genus, so none of
# its 12,242 unmodelled species was group-priced. The unit tests called the pricer directly and never reached the merge.
test_that(".jp_singleton_lineage gives plain rank columns when the priors rows carry their own (CI v8 shape)", {
  sr <- data.frame(taxon_name = c("m1", "m2", "m3"), source_taxon_name = c("Gb b", "Ga a", "Gz z"), alpha = 1, beta = 999,
                   genus = c("OWN_Gb", "OWN_Ga", "Gz"), family = c("Fb", "", "Fz"), stringsAsFactors = FALSE)
  stx <- data.frame(taxon_name = c("Ga a", "Gb b"), genus = c("Ga", "Gb"), family = c("Fa", NA), stringsAsFactors = FALSE)
  out <- .jp_singleton_lineage(sr, stx, c("genus", "family"))
  expect_false(any(grepl("\\.(x|y)$", names(out))))                       # no renamed copies
  expect_identical(out$taxon_name, sr$taxon_name)                          # row order kept
  expect_identical(out$genus, c("Gb", "Ga", "Gz"))                         # singleton_taxonomy first; own rank where it has none
  expect_identical(out$family, c("Fb", "Fa", "Fz"))                        # NA in singleton_taxonomy -> own; "" own -> stx
  expect_identical(nrow(.jp_singleton_lineage(sr[0, ], stx, c("genus", "family"))), 0L)
  # the shape the old merge() produced makes the pricer find no rank at all -- and it now says so
  cand <- data.frame(taxon_name = c("Ga x", "Ga y"), genus = "Ga", family = "Fa")
  merged <- merge(sr, stx, by.x = "source_taxon_name", by.y = "taxon_name", all.x = TRUE)
  expect_true(all(c("genus.x", "genus.y") %in% names(merged)))
  expect_warning(bad <- .compute_dark_diversity_groups(cand, merged, global_singleton_mean = 1e-5), "no rank column")
  expect_true(all(bad$dark_diversity_group == "no_phylum"))
  good <- expect_silent(.compute_dark_diversity_groups(cand, out, global_singleton_mean = 1e-5))
  expect_true(all(good$dark_diversity_group == "genus:Ga"))
})

test_that("join_priors group-prices unmodelled candidates in their genus through singleton_taxonomy", {
  lik <- tibble(observation_id = "ESV_1", taxon_name = c("Fundulus parvipinnis", "Gillichthys mirabilis", "Gillichthys seta"),
    taxon_name_rank = "species", hypothesis_type = "specific_candidate", score_likelihood = 0.5, score_likelihood_mean = 0.5,
    score_likelihood_sd = 0.05, species = c("Fundulus parvipinnis", "Gillichthys mirabilis", "Gillichthys seta"),
    genus = c("Fundulus", "Gillichthys", "Gillichthys"), family = c("Fundulidae", "Gobiidae", "Gobiidae"))
  pri <- tibble(taxon_name = c("Fundulus parvipinnis", "mirror_1", NA_character_), taxon_name_rank = "species",
    grid_id = c("G1", NA, NA), main_habitat = c("Estuarine", NA, NA), alpha = c(5, 1, 1), beta = c(5, 999, 99999),
    undetected_type = c(NA, "singleton_mirror", "global_floor"), source_taxon_name = c(NA, "Gillichthys detectus", NA))
  stx <- tibble(taxon_name = c("Fundulus parvipinnis", "Gillichthys detectus"), genus = c("Fundulus", "Gillichthys"),
    family = c("Fundulidae", "Gobiidae"))
  out <- suppressWarnings(suppressMessages(join_priors(lik, pri, site = list(grid_id = "G1", main_habitat = "Estuarine"),
    singleton_taxonomy = stx, backbone_id = 11L, group_dark_diversity = TRUE)))
  g <- out$dark_diversity_group[out$taxon_name %in% c("Gillichthys mirabilis", "Gillichthys seta")]
  expect_identical(g, c("genus:Gillichthys", "genus:Gillichthys"))
  expect_true(is.na(out$dark_diversity_group[out$taxon_name == "Fundulus parvipinnis"]))
})

# ---- group_dark_diversity (2027-01-01): off by default in 1.0 --------------------------------------------------------------
# On held-out Mugu 12S hidden-reference sets (hidden n1 and sisters-withheld s99.5; log score), group pricing scored below
# the flat floor, CIs wholly below zero (F'), so 1.0 keeps rc4's flat floor ON PURPOSE for every
# dataset; the merge fix stays, reachable with group_dark_diversity = TRUE. rc4 gave the flat floor on rank-bearing priors
# (CI v8, Mugu, GL, the harness) through the merge defect; the default now gives the same priors, with the 3 diagnostic
# columns NA instead of rc4's "no_phylum" / 0 (the one expected difference).
.gdd_fix <- function() {
  lik <- tibble(observation_id = "ESV_1", taxon_name = c("Fundulus parvipinnis", "Gillichthys mirabilis", "Gillichthys seta"),
    taxon_name_rank = "species", hypothesis_type = "specific_candidate", score_likelihood = 0.5, score_likelihood_mean = 0.5,
    score_likelihood_sd = 0.05, species = c("Fundulus parvipinnis", "Gillichthys mirabilis", "Gillichthys seta"),
    genus = c("Fundulus", "Gillichthys", "Gillichthys"), family = c("Fundulidae", "Gobiidae", "Gobiidae"))
  # rank-bearing priors (CI v8 / Mugu / GL shape): the singleton mirror carries its own genus / family
  pri <- tibble(taxon_name = c("Fundulus parvipinnis", "mirror_1", NA_character_), taxon_name_rank = "species",
    grid_id = c("G1", NA, NA), main_habitat = c("Estuarine", NA, NA), alpha = c(5, 1, 1), beta = c(5, 999, 99999),
    undetected_type = c(NA, "singleton_mirror", "global_floor"), source_taxon_name = c(NA, "Gillichthys detectus", NA),
    genus = c("Fundulus", "Gillichthys", NA), family = c("Fundulidae", "Gobiidae", NA))
  stx <- tibble(taxon_name = c("Fundulus parvipinnis", "Gillichthys detectus"), genus = c("Fundulus", "Gillichthys"),
    family = c("Fundulidae", "Gobiidae"))
  list(lik = lik, pri = pri, stx = stx)
}
.gdd_run <- function(x, ...) suppressWarnings(suppressMessages(join_priors(x$lik, x$pri,
  site = list(grid_id = "G1", main_habitat = "Estuarine"), backbone_id = 11L, ...)))
.gdd_pcols <- c("observation_id", "taxon_name", "prior_alpha", "prior_beta", "prior_mean")
.gdd_diag <- c("dark_diversity_group", "n_singletons_group", "n_undetected_group")

test_that("group_dark_diversity is the LAST formal of join_priors and defaults to FALSE", {
  f <- formals(join_priors)
  expect_identical(utils::tail(names(f), 1L), "group_dark_diversity")
  expect_identical(f$group_dark_diversity, FALSE)
})

test_that("default (FALSE) on rank-bearing priors = the flat floor (rc4's priors): same priors as no singleton_taxonomy, diag NA", {
  x <- .gdd_fix()
  flat <- .gdd_run(x)                                     # singleton_taxonomy = NULL: the flat floor by definition
  def <- .gdd_run(x, singleton_taxonomy = x$stx)          # the 1.0 default
  expect_identical(as.data.frame(def[, .gdd_pcols]), as.data.frame(flat[, .gdd_pcols]))
  expect_true(all(.gdd_diag %in% names(def)))             # rc4's schema when singleton_taxonomy is supplied
  expect_true(all(is.na(def$dark_diversity_group)) && all(is.na(def$n_singletons_group)) && all(is.na(def$n_undetected_group)))
  expect_type(def$dark_diversity_group, "character"); expect_type(def$n_singletons_group, "integer")
  # the default never calls the pricer, so it cannot warn from it (a pricer that errors is not reached)
  local_mocked_bindings(.compute_dark_diversity_groups = function(...) stop("PRICER CALLED"))
  expect_no_error(.gdd_run(x, singleton_taxonomy = x$stx))
  expect_error(.gdd_run(x, singleton_taxonomy = x$stx, group_dark_diversity = TRUE), "PRICER CALLED")   # planted: TRUE reaches it
})

test_that("group_dark_diversity = TRUE group-prices the rank-bearing fixture (the merge fix) and moves its priors off the floor", {
  x <- .gdd_fix()
  flat <- .gdd_run(x)
  on <- .gdd_run(x, singleton_taxonomy = x$stx, group_dark_diversity = TRUE)
  um <- c("Gillichthys mirabilis", "Gillichthys seta")
  expect_identical(on$dark_diversity_group[match(um, on$taxon_name)], c("genus:Gillichthys", "genus:Gillichthys"))
  expect_false(isTRUE(all.equal(on$prior_mean[match(um, on$taxon_name)], flat$prior_mean[match(um, flat$taxon_name)])))
  expect_identical(on$prior_mean[on$taxon_name == "Fundulus parvipinnis"], flat$prior_mean[flat$taxon_name == "Fundulus parvipinnis"])
})

# ---- columns both tables carry (2027-01-01, gate r1 RED) --------------------------------------------------------------------
# The likelihoods x priors left_join suffixed every non-key column both tables carry (genus.x / genus.y), so with
# rank-bearing priors (every production priors table) and likelihoods carrying their lineage, the lineage check aborted
# ("needs lineage columns genus and family"). Now: the likelihoods' value is kept, its NAs filled from the prior.
test_that("rank-bearing priors + likelihoods carrying genus/family: the unmodified join runs and keeps the likelihoods' lineage", {
  x <- .gdd_fix()
  out <- .gdd_run(x)
  expect_false(any(grepl("\\.(x|y|jp_prior)$", names(out))))
  expect_identical(out$genus[match(x$lik$taxon_name, out$taxon_name)], x$lik$genus)
  expect_identical(out$family[match(x$lik$taxon_name, out$taxon_name)], x$lik$family)
})

test_that("PLANTED lineage clash: likelihood genus A vs prior genus B gives A; a likelihood NA takes the prior's value", {
  x <- .gdd_fix()
  x$pri$genus[x$pri$taxon_name %in% "Fundulus parvipinnis"] <- "PRIOR_GENUS_B"     # clash on the modelled row
  x$lik$family[x$lik$taxon_name == "Fundulus parvipinnis"] <- NA                   # likelihood NA -> prior fills
  x$pri$family[x$pri$taxon_name %in% "Fundulus parvipinnis"] <- "PRIOR_FAMILY"
  expect_message(out <- suppressWarnings(join_priors(x$lik, x$pri, site = list(grid_id = "G1", main_habitat = "Estuarine"),
    backbone_id = 11L)), "both .*genus.*family|both .*family.*genus")
  r <- out[out$taxon_name == "Fundulus parvipinnis", ]
  expect_identical(r$genus, "Fundulus")                                             # A, not B
  expect_identical(r$family, "PRIOR_FAMILY")                                        # NA filled from the prior
})

test_that("likelihoods carrying a column join_priors reads as the prior (alpha, beta, ...) abort, naming it", {
  x <- .gdd_fix()
  x$lik$alpha <- 123
  expect_error(join_priors(x$lik, x$pri, site = list(grid_id = "G1", main_habitat = "Estuarine"), backbone_id = 11L), "alpha")
})

# The join's `by =` stays literal (the name-join source check in TaxaTools reads it); .jp_keys, which the shared-column
# rule uses, must name the same keys. Read both from the function's own body, so the two cannot drift apart unseen.
.jp_key_check <- function(txt) {
  txt <- paste(txt, collapse = "\n")
  strs <- function(s) gsub('"', "", regmatches(s, gregexpr('"[^"]*"', s))[[1]])
  k <- regmatches(txt, regexpr("\\.jp_keys <- c\\([^)]*\\)", txt))
  b <- regmatches(txt, gregexpr("left_join\\([^,]*, taxaexpect_priors,.*?\\bby = c\\([^)]*\\)", txt, perl = TRUE))[[1]]
  b <- sub("(?s).*\\bby = ", "", b, perl = TRUE)
  list(keys = if (length(k)) strs(k) else character(0), by = if (length(b) == 1L) strs(b) else character(0), n_by = length(b),
       same = length(k) == 1L && length(b) == 1L && identical(strs(k), strs(b)))
}

test_that("the priors join's literal `by =` names the same keys as .jp_keys (read from join_priors' body)", {
  txt <- deparse(body(join_priors), width.cutoff = 500L)
  r <- .jp_key_check(txt)
  expect_identical(r$n_by, 1L)
  expect_identical(r$keys, c("taxon_name", "taxon_name_rank", "grid_id", "main_habitat"))
  expect_true(r$same)
  # PLANTED: the same body with one key of the join changed must report a mismatch
  lit <- 'by = c("taxon_name", "taxon_name_rank", "grid_id", "main_habitat")'
  bad <- sub(lit, 'by = c("taxon_name", "taxon_name_rank", "grid_id", "PLANTED_KEY")', paste(txt, collapse = "\n"), fixed = TRUE)
  expect_false(identical(bad, paste(txt, collapse = "\n")))
  rb <- .jp_key_check(bad)
  expect_identical(rb$n_by, 1L)
  expect_false(rb$same)
  expect_identical(rb$by[4], "PLANTED_KEY")
})

test_that("group_dark_diversity must be a single TRUE or FALSE", {
  x <- .gdd_fix()
  for (bad in list(NA, "TRUE", c(TRUE, FALSE), 1L, NULL)) {
    expect_error(join_priors(x$lik, x$pri, site = list(grid_id = "G1", main_habitat = "Estuarine"), backbone_id = 11L,
      singleton_taxonomy = x$stx, group_dark_diversity = bad), "TRUE or FALSE")
  }
})

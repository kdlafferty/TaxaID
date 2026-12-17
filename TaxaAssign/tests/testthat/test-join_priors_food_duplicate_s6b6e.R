# S6b 6.8 E (12-16): a domestic/food prior row filed under a SYNONYM of a taxon that already has a kernel prior must not be
# double-counted at the registry join. Food rows carry main_habitat = NA by design (generate_domestic_food_priors), so the
# registry keying (.registry_key_priors: site x taxon_id x rank) keeps both rows; join_priors takes the per-habitat kernel row
# first and reads the NA-habitat row only where no habitat row joined. Fixtures (synonym Embiotoca caryi -> Hypsurus caryi)
# in helper-registry.R.
.fd_site <- list(grid_id = "s1", main_habitat = "Rocky")
.fd_lik <- function(names) data.frame(observation_id = "E1", taxon_name = names, taxon_name_rank = "species",
  hypothesis_type = "specific_candidate", score_likelihood = 0.5, genus = sub(" .*$", "", names), family = "Embiotocidae",
  stringsAsFactors = FALSE)
.fd_pri <- function(food_habitat) data.frame(
  taxon_name = c("Hypsurus caryi", "Embiotoca caryi", NA), taxon_name_rank = "species", grid_id = "s1",
  main_habitat = c("Rocky", food_habitat, "Rocky"), alpha = c(20, 3, 0.5), beta = c(80, 197, 99.5),
  model_tier = c("tier_kernel", "tier_domestic_food", NA), undetected_type = c(NA, NA, "tier3"), stringsAsFactors = FALSE)
.fd_jp <- function(...) suppressWarnings(suppressMessages(join_priors(..., site = .fd_site, rank_system = c("family", "genus", "species"),
                                                                     backbone_id = 11L)))

test_that("PLANTED: a food row under a synonym (habitat NA) is not added to the kernel prior: ONE prior per candidate", {
  .rg_skip(); reg <- .rg_registry()
  out <- .fd_jp(.rg_stamp(.fd_lik("Hypsurus caryi"), reg, "joined"), .rg_stamp(.fd_pri(NA_character_), reg, "priors"), registry = reg)
  r <- out[out$taxon_id == .rg_id(reg, "Hypsurus caryi"), ]
  expect_identical(nrow(r), 1L)
  expect_equal(r$alpha, 20)              # the kernel (per-habitat) prior, not 20 + 3 and not the food row's 3
})

test_that("same habitat: the two rows merge to the accepted name's row, and the merge is reported", {
  .rg_skip(); reg <- .rg_registry()
  out <- .fd_jp(.rg_stamp(.fd_lik("Hypsurus caryi"), reg, "joined"), .rg_stamp(.fd_pri("Rocky"), reg, "priors"), registry = reg)
  expect_equal(out$alpha[out$taxon_id == .rg_id(reg, "Hypsurus caryi")], 20)
  expect_setequal(attr(out, "merged_prior_rows")$taxon_name, c("Embiotoca caryi", "Hypsurus caryi"))
})

test_that("with NO kernel prior for the taxon, the food row under the synonym is the one used", {
  .rg_skip(); reg <- .rg_registry()
  pri <- .fd_pri(NA_character_); pri <- pri[pri$taxon_name %in% c("Embiotoca caryi") | is.na(pri$taxon_name), ]
  out <- .fd_jp(.rg_stamp(.fd_lik("Hypsurus caryi"), reg, "joined"), .rg_stamp(pri, reg, "priors"), registry = reg)
  expect_equal(out$alpha[out$taxon_id == .rg_id(reg, "Hypsurus caryi")], 3)
})

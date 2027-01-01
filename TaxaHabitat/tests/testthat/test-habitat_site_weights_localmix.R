# habitat_site_weights() with no site_parts and no site_mix: the smoothed local default mix (SPEC_floor_f_r4 s.3, adopted
# Kevin 12-26 "2y"). Each species with >= 1 local record (within local_radius_km of a site location, the package's local rule)
# counts once; its tip vector is normalised to 1; share_tip = (sum v + 1/K) / (n + 1), K = the lookup's tips (part_cols).
# n = the local species with a usable vector (no lookup row, an NA tip or an all-zero vector: not counted).
# n >= 20 -> the local mix ("local"); else the declared mix when one is given ("declared", new LAST argument declared_mix);
# else no weighting: every record at weight 1 ("realm stratum at weight 1"). A user site_mix is used as given ("user").
# Written BEFORE the code.
.lm_n <- 25L
.lm_taxa <- sprintf("S%02d", seq_len(.lm_n))
.lm_tips <- function(n = .lm_n) {   # deterministic, varied tip vectors, each summing to 0.9 (Other_weight 0.1)
  i <- seq_len(n)
  v <- cbind(i %% 4 + 1, (3 * i) %% 5, (7 * i) %% 3, 1)
  0.9 * v / rowSums(v)
}
.lm_lk <- function(n = .lm_n) .fl_lookup(c(.lm_taxa[seq_len(n)], "NV", "NAx"), rbind(.lm_tips(n), c(0, 0, 0, 0), c(0.5, NA, 0.2, 0.1)))
# every species local once; S01 has 4 more local records; S02-S05 have distant records; NV (zero vector), NAx (an NA tip)
# and Z (no lookup row) are local but have no usable vector
.lm_occ <- function(n = .lm_n) {
  tx <- c(.lm_taxa[seq_len(n)], rep("S01", 4), "NV", "NAx", "Z", .lm_taxa[2:5])
  .fl_occ(tx, local = c(rep(TRUE, n + 4 + 3), rep(FALSE, 4)))
}
.lm_expected_share <- function(n = .lm_n) {
  v <- .lm_tips(n); v <- v / rowSums(v)
  (colSums(v) + 1 / 4) / (n + 1)
}
.lm_decl <- .fl_mix(c("sea.reef", "land"), c(0.7, 0.3))
.lm_sw <- function(occ, lk, ...) .fl_sw(occ, lk, NULL, "sea", local_radius_km = 2, site_coords = .fl_site, ...)

test_that("s.3: >= 20 local species -> the smoothed local mix, each species once, its vector normalised to 1", {
  w <- .lm_sw(.lm_occ(), .lm_lk(), floor = 0.2)
  mx <- attr(w, "mix")
  expect_identical(mx$node_id, .fl_tips)
  expect_equal(mx$share, unname(.lm_expected_share()))
  expect_equal(sum(mx$share), 1)
  fl <- attr(w, "floor")
  expect_identical(fl$mix_source, "local")
  expect_identical(fl$n_mix_species, 25L)                                  # NV, NAx and Z not counted; S01 once
  expect_equal(fl$max_share, max(.lm_expected_share()))
  # S01's four extra local records do not move the mix (species, not records)
  occ1 <- .lm_occ(); occ1 <- occ1[-(26:29), ]
  expect_equal(attr(.lm_sw(occ1, .lm_lk(), floor = 0.2), "mix")$share, mx$share)
})

test_that("s.3: under the local mix, a distant record's weight = min(max(tips %*% share / max_share, f), 1); local records 1", {
  w <- .lm_sw(.lm_occ(), .lm_lk(), floor = 0.2)
  sh <- .lm_expected_share()
  h <- as.numeric(.lm_tips() %*% sh) / max(sh)
  dist <- which(!attr(w, "local"))
  expect_identical(.lm_occ()$taxon_name[dist], .lm_taxa[2:5])
  expect_equal(as.numeric(w)[dist], pmin(pmax(h[2:5], 0.2), 1))
  expect_true(all(as.numeric(w)[attr(w, "local")] == 1))
})

test_that("s.3: the 20-species boundary; below it the declared mix, else every record at weight 1", {
  w20 <- .lm_sw(.lm_occ(20L), .lm_lk(20L), floor = 0.2)
  expect_identical(attr(w20, "floor")$mix_source, "local")
  expect_equal(attr(w20, "mix")$share, unname(.lm_expected_share(20L)))
  w19 <- .lm_sw(.lm_occ(19L), .lm_lk(19L), floor = 0.2, declared_mix = .lm_decl)
  expect_identical(attr(w19, "floor")$mix_source, "declared")
  expect_identical(attr(w19, "floor")$n_mix_species, 19L)
  expect_equal(attr(w19, "mix"), .lm_decl, ignore_attr = TRUE)
  dist <- which(!attr(w19, "local"))
  expect_equal(as.numeric(w19)[dist],
               .fl_replay_norm(.lm_occ(19L), .lm_lk(19L), .lm_decl, "sea", 0.2)[dist])   # the declared mix, normalised
  r19 <- .lm_sw(.lm_occ(19L), .lm_lk(19L), floor = 0.2)
  expect_identical(attr(r19, "floor")$mix_source, "realm stratum at weight 1")
  expect_true(all(as.numeric(r19) == 1))
  expect_true(is.na(attr(r19, "f")))
})

test_that("s.3: without local_radius_km / site_coords there is no local list (n = 0): declared mix, else weight 1", {
  d <- .fl_sw(.lm_occ(), .lm_lk(), NULL, "sea", floor = 0.2, declared_mix = .lm_decl)
  expect_identical(attr(d, "floor")$mix_source, "declared")
  expect_identical(attr(d, "floor")$n_mix_species, 0L)
  expect_equal(as.numeric(d), .fl_replay_norm(.lm_occ(), .lm_lk(), .lm_decl, "sea", 0.2))
  r <- .fl_sw(.lm_occ(), .lm_lk(), NULL, "sea")
  expect_identical(attr(r, "floor")$mix_source, "realm stratum at weight 1")
  expect_true(all(as.numeric(r) == 1))
})

test_that("s.3: a user site_mix is used as given, even with >= 20 local species", {
  u <- .lm_sw(.lm_occ(), .lm_lk(), floor = 0.2, site_mix = .lm_decl, declared_mix = .fl_mix("sea", 1))
  expect_identical(attr(u, "floor")$mix_source, "user")
  expect_equal(attr(u, "mix"), .lm_decl, ignore_attr = TRUE)
})

test_that("s.3 checks: declared_mix is validated, needs site_parts = NULL; the local mix needs the lookup's tips", {
  expect_error(.lm_sw(.lm_occ(), .lm_lk(), declared_mix = .fl_mix(c("sea", "land"), c(0.5, 0.4))), "sum")
  expect_error(.lm_sw(.lm_occ(), .lm_lk(), declared_mix = .fl_mix("kelp", 1)), "kelp")
  expect_error(.fl_sw(.lm_occ(), .lm_lk(), "sea.reef", "sea.reef", declared_mix = .lm_decl), "declared_mix")
  lk <- .lm_lk(); attr(lk, "part_cols") <- NULL; attr(lk, "habitat_tree") <- NULL
  expect_error(.lm_sw(.lm_occ(), lk), "part_cols")
  # the tips may come from the habitat_tree attribute alone
  lk2 <- .lm_lk(); attr(lk2, "part_cols") <- NULL
  expect_equal(attr(.lm_sw(.lm_occ(), lk2, floor = 0.2), "mix")$share, unname(.lm_expected_share()))
  expect_identical(utils::tail(names(formals(habitat_site_weights)), 4L),
                   c("local_radius_km", "site_coords", "site_mix", "declared_mix"))
})

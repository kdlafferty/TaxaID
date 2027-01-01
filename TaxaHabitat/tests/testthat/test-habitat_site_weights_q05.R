# habitat_site_weights(): the default floor with a mix (SPEC_floor_default_fK_r2, DECIDED Kevin 12-29 "1a": q05).
# q05 = the 5th percentile (type 7), over LOCAL RECORDS, of each record's species h = p_site / max_share under the mix
# applied. Records whose species has no usable score are excluded (counted as n_excluded); n_records = the records used.
# f = min(q05, 0.30) when n_records >= 50 ("site q05" | "cap 0.30"), else 0.30 ("fallback 0.30 (n < 50)"); a user floor
# overrides ("user"). The site_parts path (no mix) keeps the old raw floor min(0.05, smallest positive p_site).
# Logged per site in attr "floor": f, f_how, q05, mix_source, n_records, n_excluded, n_species, max_share, f_eff.
# Written BEFORE the code.
.q_one <- function(taxa, h, local, ..., occ_taxa = taxa) {
  lk <- .fl_h_lookup(taxa, h)
  .fl_sw(.fl_occ(occ_taxa, local), lk, NULL, "sea.reef", site_mix = .fl_mix("sea.reef", 1),
         local_radius_km = 2, site_coords = .fl_site, ...)
}
.q_taxa <- function(n, prefix = "T") sprintf("%s%03d", prefix, seq_len(n))

test_that("q05 < 0.30 is used as is (pinned type-7 value); the floor acts on the distant records", {
  tx <- .q_taxa(100)
  # 100 local records, h = 0.01 ... 1; type 7: 1 + 99 x 0.05 = 5.95 -> 0.05 + 0.95 x 0.01 = 0.0595
  w <- .q_one(tx, (1:100) / 100, c(rep(TRUE, 100), FALSE), occ_taxa = c(tx, "T001"))
  fl <- attr(w, "floor")
  expect_equal(fl$q05, 0.0595)
  expect_equal(attr(w, "f"), 0.0595)
  expect_identical(fl$f_how, "site q05")
  expect_identical(fl$n_records, 100L)
  expect_identical(fl$n_species, 100L)
  expect_identical(fl$n_excluded, 0L)
  expect_identical(fl$mix_source, "user")
  expect_equal(as.numeric(w)[101], 0.0595)                                  # T001's distant record (h 0.01) at f
  expect_true(all(as.numeric(w)[1:100] == 1))                               # local records keep weight 1
  expect_message(habitat_site_weights(.fl_occ(tx, TRUE), .fl_h_lookup(tx, (1:100) / 100), NULL, "sea.reef",
                                      site_mix = .fl_mix("sea.reef", 1), local_radius_km = 2, site_coords = .fl_site),
                 "site q05")
})

test_that("q05 is over RECORDS, not species; one planted vagrant record does not move f (the minimum would)", {
  # A10: h 0.1, 10 local records; 90 species at h 0.5, one record each -> q05 over 100 records = 0.1
  # (over the 91 species it would be 0.5 -> cap 0.30)
  tx <- c("A10", .q_taxa(90))
  occ_tx <- c(rep("A10", 10), .q_taxa(90))
  w <- .q_one(tx, c(0.1, rep(0.5, 90)), TRUE, occ_taxa = occ_tx)
  expect_equal(attr(w, "f"), 0.1)
  expect_identical(attr(w, "floor")$n_species, 91L)
  # plant one vagrant record (h 0.001): 101 records, type 7 position 6 -> still 0.1; the minimum drops to 0.001
  wv <- .q_one(c(tx, "VAG"), c(0.1, rep(0.5, 90), 0.001), TRUE, occ_taxa = c(occ_tx, "VAG"))
  expect_equal(attr(wv, "f"), attr(w, "f"))
  expect_equal(attr(wv, "floor")$q05, 0.1)
  expect_identical(attr(wv, "floor")$n_records, 101L)
  expect_false(isTRUE(all.equal(attr(wv, "f"), 0.001)))                    # not the min-rule value
})

test_that("all h high -> cap 0.30 (q05 logged)", {
  tx <- .q_taxa(60)
  # h = 0.4 ... 1 in 60 equal steps; position 1 + 59 x 0.05 = 3.95 -> 0.4 + 2.95 x 0.6 / 59 = 0.43
  w <- .q_one(tx, seq(0.4, 1, length.out = 60), TRUE)
  expect_equal(attr(w, "floor")$q05, 0.43)
  expect_equal(attr(w, "f"), 0.30)
  expect_identical(attr(w, "floor")$f_how, "cap 0.30")
})

test_that("n = 49 -> fallback 0.30; n = 50 -> q05; n counts the records used, unscored records excluded", {
  w49 <- .q_one(.q_taxa(49), rep(0.1, 49), TRUE)
  expect_equal(attr(w49, "f"), 0.30)
  expect_identical(attr(w49, "floor")$f_how, "fallback 0.30 (n < 50)")
  expect_equal(attr(w49, "floor")$q05, 0.1)                                 # shown, not used
  w50 <- .q_one(.q_taxa(50), rep(0.1, 50), TRUE)
  expect_equal(attr(w50, "f"), 0.1)
  expect_identical(attr(w50, "floor")$f_how, "site q05")
  # 49 scored + 3 records of Z (no lookup row) + 2 of NAx (NA rating): n = 49, excluded 5 -> fallback
  lk <- .fl_lookup(c(.q_taxa(49), "NAx"), rbind(cbind(rep(0.1, 49), 0.9, 0, 0), c(NA, NA, NA, NA)))
  occ <- .fl_occ(c(.q_taxa(49), rep("Z", 3), rep("NAx", 2)), TRUE)
  wx <- .fl_sw(occ, lk, NULL, "sea.reef", site_mix = .fl_mix("sea.reef", 1), local_radius_km = 2, site_coords = .fl_site)
  expect_identical(attr(wx, "floor")$n_records, 49L)
  expect_identical(attr(wx, "floor")$n_excluded, 5L)
  expect_identical(attr(wx, "floor")$f_how, "fallback 0.30 (n < 50)")
})

test_that("a user floor overrides the rule (q05 still logged); a mix without local records falls back to 0.30", {
  tx <- .q_taxa(100)
  w <- .q_one(tx, (1:100) / 100, c(rep(TRUE, 100), FALSE), occ_taxa = c(tx, "T001"), floor = 0.25)
  expect_equal(attr(w, "f"), 0.25)
  expect_identical(attr(w, "floor")$f_how, "user")
  expect_equal(attr(w, "floor")$q05, 0.0595)
  expect_equal(as.numeric(w)[101], 0.25)
  n <- .fl_sw(.fl_occ(tx, TRUE), .fl_h_lookup(tx, (1:100) / 100), NULL, "sea.reef", site_mix = .fl_mix("sea.reef", 1))
  expect_equal(attr(n, "f"), 0.30)
  expect_identical(attr(n, "floor")$n_records, 0L)
  expect_true(is.na(attr(n, "floor")$q05))
  expect_identical(attr(n, "floor")$f_how, "fallback 0.30 (n < 50)")
})

test_that("no mix (site_parts) -> the old raw floor min(0.05, smallest positive p_site), no q05", {
  tx <- .q_taxa(100)
  lk <- .fl_h_lookup(tx, (1:100) / 100)
  occ <- .fl_occ(c(tx, "T001"), c(rep(TRUE, 100), FALSE))
  w <- .fl_sw(occ, lk, "sea.reef", "sea.reef", local_radius_km = 2, site_coords = .fl_site)
  expect_equal(attr(w, "f"), 0.01)
  expect_equal(as.numeric(w)[101], 0.01)
  expect_identical(attr(w, "floor")$f_how, "old rule (no mix)")
  expect_identical(attr(w, "floor")$mix_source, "site_parts")
  expect_true(is.na(attr(w, "floor")$q05))
  w0 <- .fl_sw(occ, lk, "sea.reef", "sea.reef")
  expect_equal(attr(w0, "f"), 0.01)
})

test_that("declared mix and smoothed local mix: each q05 on its own scale", {
  n <- 25L; taxa <- sprintf("S%02d", seq_len(n)); i <- seq_len(n)
  v <- cbind(i %% 4 + 1, (3 * i) %% 5, (7 * i) %% 3, 1); tips <- 0.9 * v / rowSums(v)
  lk <- .fl_lookup(taxa, tips)
  rec <- c(rep(taxa, 2), rep("S01", 10))                                   # 60 local records
  occ <- .fl_occ(rec, TRUE)
  decl <- .fl_mix(c("sea.reef", "land"), c(0.7, 0.3))
  # declared: h = (0.7 x sea.reef + 0.3 x land) / 0.7, per record
  hd <- stats::setNames((0.7 * tips[, 1] + 0.3 * (tips[, 3] + tips[, 4])) / 0.7, taxa)[rec]
  # smoothed local: share = (sum of normalised vectors + 1/4) / 26; h = tips %*% share / max(share)
  sh <- (colSums(tips / rowSums(tips)) + 1 / 4) / (n + 1)
  hl <- stats::setNames(as.numeric(tips %*% sh) / max(sh), taxa)[rec]
  q <- function(x) unname(stats::quantile(x, 0.05, type = 7, names = FALSE))
  wd <- .fl_sw(occ, lk, NULL, "sea", site_mix = decl, local_radius_km = 2, site_coords = .fl_site)
  wl <- .fl_sw(occ, lk, NULL, "sea", local_radius_km = 2, site_coords = .fl_site)
  expect_identical(attr(wd, "floor")$mix_source, "user")
  expect_identical(attr(wl, "floor")$mix_source, "local")
  expect_equal(attr(wd, "floor")$q05, q(hd))
  expect_equal(attr(wl, "floor")$q05, q(hl))
  expect_false(isTRUE(all.equal(q(hd), q(hl))))                            # the two scales differ on this fixture
  expect_equal(attr(wd, "f"), min(q(hd), 0.30))
  expect_equal(attr(wl, "f"), min(q(hl), 0.30))
  expect_equal(attr(wl, "floor")$max_share, max(sh))
  expect_equal(attr(wl, "floor")$f_eff, attr(wl, "f") * max(sh))
})

test_that("the floor log carries every field the spec names", {
  w <- .q_one(.q_taxa(60), seq(0.4, 1, length.out = 60), TRUE)
  fl <- attr(w, "floor")
  expect_s3_class(fl, "data.frame")
  expect_identical(nrow(fl), 1L)
  expect_true(all(c("f", "f_how", "q05", "mix_source", "n_records", "n_excluded", "n_species", "n_mix_species",
                    "max_share", "f_eff") %in% names(fl)))
  expect_s3_class(attr(w, "mix"), "data.frame")
})

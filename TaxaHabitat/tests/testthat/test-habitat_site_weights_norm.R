# habitat_site_weights() with a site mix: the normalised weight w = min(max(p_site / max_share, f), 1)
# (SPEC_floor_f_r4 s.1, adopted Kevin 12-26 "1y"). max_share is the largest share in the mix used, so one f means the same
# thing under every mix; a one-node mix has max_share 1 and keeps the old weight. The median for an unscored taxon is taken
# on the normalised scale. The site_parts path (no mix) is not normalised. Reference: the replay's own arithmetic
# (rp_mugu_tree.R l.1467-1473), written out independently in helper-floor_fixtures.R (.fl_replay_norm). Written BEFORE the code.
.n_lk <- function() .fl_lookup(c("A", "B", "C", "D"),
                               rbind(c(0.6, 0.3, 0.1, 0), c(0, 0, 0.5, 0.5), c(0.02, 0, 0.98, 0), c(NA, NA, NA, NA)))
# E has no lookup row; D has a blank row
.n_occ <- function() data.frame(taxon_name = c("A", "B", "C", "D", "E", "A"),
                                main_habitat = c("sea.reef", "land.a", "sea.open", "sea", "sea", "land.b"), stringsAsFactors = FALSE)

test_that("s.1: weights = the replay's normalised weight, record for record, over mixes, floors and missing rules", {
  mixes <- list(.fl_mix(c("sea.reef", "land"), c(0.5, 0.5)), .fl_mix(c("sea.open", "land.b"), c(0.8, 0.2)),
                .fl_mix(c("sea", "sea.reef"), c(0.5, 0.5)), .fl_mix(c("sea.reef", "sea.open", "land.a"), c(0.2, 0.3, 0.5)))
  n <- 0L
  for (mx in mixes) for (f in c(0.05, 0.2, 0.5)) for (ms in c("median", "one")) {
    w <- .fl_sw(.n_occ(), .n_lk(), NULL, mx$node_id, floor = f, missing = ms, site_mix = mx)
    expect_equal(as.numeric(w), .fl_replay_norm(.n_occ(), .n_lk(), mx, mx$node_id, f, ms),
                 info = sprintf("mix %s, f %g, missing %s", paste(mx$node_id, mx$share, collapse = "/"), f, ms))
    n <- n + 1L
  }
  expect_identical(n, 24L)
})

test_that("s.1: pinned numbers -- p_site / max_share, the floor on that scale, the median on that scale", {
  # mix sea.reef 0.5 + land 0.5: p_site A 0.35, B 0.5, C 0.5; max_share 0.5 -> A 0.7, B 1, C 1
  # in-stratum scored taxa (under sea.reef or land): A 0.35, B 0.5 -> raw median 0.425 -> normalised 0.85 (D, E)
  w <- .fl_sw(.n_occ(), .n_lk(), NULL, c("sea.reef", "land"), floor = 0.2, site_mix = .fl_mix(c("sea.reef", "land"), c(0.5, 0.5)))
  expect_equal(as.numeric(w), c(0.7, 1, 1, 0.85, 0.85, 0.7))
  expect_equal(attr(w, "median"), 0.85)
  # mix sea.open 0.8 + land.b 0.2: p_site A 0.24, B 0.1, C 0; max_share 0.8 -> 0.3, 0.125, 0; f = 0.2 binds for B and C
  # in-stratum (sea.open or land.b): C 0 and A 0.24 -> raw median 0.12 -> normalised 0.15, below f -> 0.2
  w2 <- .fl_sw(.n_occ(), .n_lk(), NULL, c("sea.open", "land.b"), floor = 0.2, site_mix = .fl_mix(c("sea.open", "land.b"), c(0.8, 0.2)))
  expect_equal(as.numeric(w2), c(0.3, 0.2, 0.2, 0.2, 0.2, 0.3))
  expect_equal(attr(w2, "median"), 0.15)
  tb <- attr(w2, "table")
  expect_equal(tb$p_site[match(c("A", "B", "C"), tb$taxon_name)], c(0.24, 0.1, 0))            # raw p_site kept in the table
  expect_equal(tb$h[match(c("A", "B", "C"), tb$taxon_name)], c(0.3, 0.125, 0))                # normalised score
  expect_identical(tb$rule[match(c("A", "B", "C"), tb$taxon_name)], c("score", "floor", "floor"))
  w3 <- .fl_sw(.n_occ(), .n_lk(), NULL, c("sea.open", "land.b"), floor = 0.1, site_mix = .fl_mix(c("sea.open", "land.b"), c(0.8, 0.2)))
  expect_equal(as.numeric(w3)[4:5], c(0.15, 0.15))                                             # the median above f is kept
})

test_that("s.1: the weight is capped at 1 (a mix of a node and its own child can give p_site / max_share > 1)", {
  # sea 0.5 + sea.reef 0.5: A = 0.5 x 0.9 + 0.5 x 0.6 = 0.75; / 0.5 = 1.5 -> 1. C = 0.02 -> 0.04 -> f
  w <- .fl_sw(.n_occ(), .n_lk(), NULL, "sea", floor = 0.05, site_mix = .fl_mix(c("sea", "sea.reef"), c(0.5, 0.5)))
  expect_equal(as.numeric(w)[c(1, 3, 6)], c(1, 0.05, 1))
  expect_equal(attr(w, "table")$h[1], 1.5)
  expect_true(all(as.numeric(w) <= 1))
})

test_that("s.1: a one-node mix (max_share 1) keeps the old weight; the site_parts path is not normalised", {
  a <- .fl_sw(.n_occ(), .n_lk(), NULL, c("sea.reef", "sea.open", "sea"), floor = 0.1, site_mix = .fl_mix("sea", 1))
  b <- .fl_sw(.n_occ(), .n_lk(), c("sea.reef", "sea.open"), c("sea.reef", "sea.open", "sea"), floor = 0.1)
  expect_equal(as.numeric(a), as.numeric(b))
  # site_parts sea.open + land.b: A 0.3, B 0.5, C 0 -> max(p, 0.2), NOT divided by anything
  p <- .fl_sw(.n_occ(), .n_lk(), c("sea.open", "land.b"), "sea.open", floor = 0.2)
  expect_equal(as.numeric(p)[1:3], c(0.3, 0.5, 0.2))
})

test_that("s.1: max_share and f_eff = f x max_share are logged", {
  w <- .fl_sw(.n_occ(), .n_lk(), NULL, c("sea.open", "land.b"), floor = 0.2, site_mix = .fl_mix(c("sea.open", "land.b"), c(0.8, 0.2)))
  fl <- attr(w, "floor")
  expect_equal(fl$max_share, 0.8)
  expect_equal(fl$f_eff, 0.16)
  expect_equal(attr(w, "f"), 0.2)
})

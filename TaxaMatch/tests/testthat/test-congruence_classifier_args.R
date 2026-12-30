# .compute_hierarchy_congruence(): the two opt-in arguments of SPEC_unref_similarity r3 (a general
# independence key in place of the submission-batch heuristic; the AGREE predicate widened to
# measured confusion partners). With both NULL (every sequence caller) the function is the
# 1.0 function byte for byte, pinned against fixtures/v1_0_source/evaluate_reference_accessions.R.

.cg_int <- function(...) get(".compute_hierarchy_congruence", envir = asNamespace("TaxaMatch"))(...)
.cg_rs <- c("family", "genus", "species")
.cg_sm <- function() {
  data.frame(
    id_x = c(rep("ACC001", 4), rep("ACC002", 3)),
    id_y = c("HIT_B", "HIT_C", "HIT_D", "HIT_S", "HIT_E", "HIT_F", "HIT_G"),
    p_match = c(0.99, 0.98, 0.85, 0.999, 0.95, 0.93, 0.9),
    family.x = c(rep("Atherinopsidae", 4), rep("Cottidae", 3)),
    genus.x = c(rep("Menidia", 4), rep("Cottus", 3)),
    species.x = c(rep("Menidia beryllina", 4), rep("Cottus asper", 3)),
    family.y = c("Atherinopsidae", "Atherinopsidae", "Sparidae", "Atherinopsidae", "Salmonidae", "Salmonidae", "Cottidae"),
    genus.y = c("Menidia", "Menidia", "Sparus", "Menidia", "Salmo", "Salmo", "Cottus"),
    species.y = c("Menidia beryllina", "Menidia beryllina", "Sparus aurata", "Menidia beryllina",
                  "Salmo salar", "Salmo trutta", "Cottus asper"),
    stringsAsFactors = FALSE
  )
}
.cg_ref <- function() {
  data.frame(
    composite_id = c("ACC001", "HIT_B", "HIT_C", "HIT_D", "HIT_S", "ACC002", "HIT_E", "HIT_F", "HIT_G"),
    create_date = c("2020/01/10", "2021/06/01", "2019/03/15", "2018/11/20", "2020/01/11",
                    "2020/01/10", "2021/06/01", "2019/03/15", "2018/11/20"),
    stringsAsFactors = FALSE
  )
}

test_that("pin: with independence_col and expected_partners NULL the result is the 1.0 function's, pair_table included", {
  v10 <- .v10_env("evaluate_reference_accessions.R")
  for (rank in c("family", "species")) {
    for (cov in list(NULL, 0.8)) {
      old <- v10$.compute_hierarchy_congruence(.cg_sm(), .cg_ref(), rank_system = .cg_rs,
                                              min_congruent_rank = rank, min_coverage = cov)
      new <- .cg_int(.cg_sm(), .cg_ref(), rank_system = .cg_rs, min_congruent_rank = rank, min_coverage = cov)
      expect_identical(new, old)
    }
  }
})

test_that("independence_col replaces the batch rule: a same-day hit counts when its key differs, a same-key hit does not", {
  ref <- .cg_ref()
  ref$grp <- c("g1", "g2", "g3", "g4", "g5", "g6", "g7", "g8", "g6")
  base <- .cg_int(.cg_sm(), .cg_ref(), rank_system = .cg_rs)
  # HIT_S is one day from ACC001: the batch rule drops it
  expect_identical(base$n_independent_top_matches[base$id_x == "ACC001"], 3L)
  out <- .cg_int(.cg_sm(), ref, rank_system = .cg_rs, independence_col = "grp")
  expect_identical(out$n_independent_top_matches[out$id_x == "ACC001"], 4L)
  # HIT_G shares ACC002's key: not independent under the key rule (the batch rule kept it)
  expect_identical(base$n_independent_top_matches[base$id_x == "ACC002"], 3L)
  expect_identical(out$n_independent_top_matches[out$id_x == "ACC002"], 2L)
  # a missing key is independent of everything
  ref$grp[ref$composite_id == "HIT_G"] <- NA
  out2 <- .cg_int(.cg_sm(), ref, rank_system = .cg_rs, independence_col = "grp")
  expect_identical(out2$n_independent_top_matches[out2$id_x == "ACC002"], 3L)
  expect_error(.cg_int(.cg_sm(), ref, rank_system = .cg_rs, independence_col = "nope"), "not a column")
})

test_that("expected_partners: a listed (id_x, species_y) partner agrees whatever its rank, and only for that id_x", {
  ep <- data.frame(id_x = "ACC002", species_y = c("Salmo salar", "Salmo trutta"), stringsAsFactors = FALSE)
  base <- .cg_int(.cg_sm(), .cg_ref(), rank_system = .cg_rs)
  out <- .cg_int(.cg_sm(), .cg_ref(), rank_system = .cg_rs, expected_partners = ep)
  b2 <- base[base$id_x == "ACC002", ]
  o2 <- out[out$id_x == "ACC002", ]
  expect_gte(b2$frac_independent_below_min_congruent_rank, 0.5)
  expect_equal(o2$frac_independent_below_min_congruent_rank, 0.5 / 4)
  expect_true(is.na(o2$best_disagreeing_taxon))
  # ACC001 is untouched (Sparus is not ITS partner)
  expect_identical(out[out$id_x == "ACC001", ], base[base$id_x == "ACC001", ])
  # an EMPTY partner table changes nothing
  e <- .cg_int(.cg_sm(), .cg_ref(), rank_system = .cg_rs, expected_partners = ep[0, ])
  expect_identical(e, base)
  expect_error(.cg_int(.cg_sm(), .cg_ref(), rank_system = .cg_rs, expected_partners = data.frame(a = 1)), "id_x and species_y")
})

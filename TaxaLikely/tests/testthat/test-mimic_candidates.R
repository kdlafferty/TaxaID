# add_mimic_candidates(): S4 user mimic list (S4_mimic_list_spec.md tests 1-4 and the arrival
# part of 6) and r3 T-store (the confusion_pairs store: user and reviewed rows seed partners,
# a row of another data_type is ignored with a count). Test 5 and the posterior part of 6 are
# end to end in TaxaAssign's test-rings_mode_consensus.R.

.mc_match <- function() {
  data.frame(
    observation_id = c("IMG_1", "IMG_2", "IMG_2"),
    taxon_name = c("Vespula alpha", "Vespula alpha", "Syrphus mimicus"),
    taxon_name_rank = "species",
    order = c("Hymenoptera", "Hymenoptera", "Diptera"),
    family = c("Vespidae", "Vespidae", "Syrphidae"),
    genus = c("Vespula", "Vespula", "Syrphus"),
    species = c("Vespula alpha", "Vespula alpha", "Syrphus mimicus"),
    score_original = c(0.9, 0.7, 0.2),
    stringsAsFactors = FALSE
  )
}
.mc_pair <- function(direction = "both") {
  data.frame(taxon_a = "Vespula alpha", taxon_b = "Syrphus mimicus", direction = direction,
             stringsAsFactors = FALSE)
}
.mc_run <- function(...) suppressMessages(add_mimic_candidates(...))

test_that("S4 test 1: an observation holding A at 0.9 gets one B row at 0.9, restored, basis user_mimic, mimic_of A", {
  out <- .mc_run(.mc_match(), .mc_pair())
  b <- out[out$observation_id == "IMG_1" & out$taxon_name == "Syrphus mimicus", ]
  expect_equal(nrow(b), 1L)
  expect_equal(b$score_original, 0.9)
  expect_true(b$is_restored)
  expect_identical(b$restoration_basis, "user_mimic")
  expect_identical(b$restored_score_source, "imputed_partner")
  expect_identical(b$mimic_of, "Vespula alpha")
  expect_identical(b$mimic_source, "user")
  # lineage from B's own row elsewhere in the match object (IMG_2)
  expect_identical(c(b$genus, b$family, b$order), c("Syrphus", "Syrphidae", "Diptera"))
  # the rows already there are marked not restored
  expect_true(all(out$is_restored[seq_len(3)] %in% FALSE))
  expect_identical(attr(out, "n_mimic_rows_added"), 1L)
})

test_that("S4 test 2: direction b_to_a adds nothing to an observation holding only A", {
  out <- .mc_run(.mc_match(), .mc_pair("b_to_a"))
  expect_equal(sum(out$observation_id == "IMG_1"), 1L)
  # ... and a_to_b does
  out2 <- .mc_run(.mc_match(), .mc_pair("a_to_b"))
  expect_equal(sum(out2$observation_id == "IMG_1"), 2L)
})

test_that("S4 test 3: B already a candidate: no duplicate, its own score kept", {
  out <- .mc_run(.mc_match(), .mc_pair())
  i2 <- out[out$observation_id == "IMG_2", ]
  expect_equal(sum(i2$taxon_name == "Syrphus mimicus"), 1L)
  expect_equal(i2$score_original[i2$taxon_name == "Syrphus mimicus"], 0.2)
  expect_false(i2$is_restored[i2$taxon_name == "Syrphus mimicus"])
})

test_that("S4 test 4 (EMPTY): a zero-row pair table, a zero-row match object and NULL each return the input unchanged, with a message", {
  m <- .mc_match()
  expect_message(o1 <- add_mimic_candidates(m, .mc_pair()[0, ]), "unchanged")
  expect_identical(o1, m)
  expect_message(o2 <- add_mimic_candidates(m[0, ], .mc_pair()), "unchanged")
  expect_identical(o2, m[0, ])
  expect_message(o3 <- add_mimic_candidates(m, NULL), "unchanged")
  expect_identical(o3, m)
})

test_that("a partner never seen as a candidate, in another genus, gets its binomial genus and no coarser lineage (counted)", {
  m <- .mc_match()[1, ]
  expect_message(
    out <- add_mimic_candidates(m, data.frame(taxon_a = "Vespula alpha", taxon_b = "Milesia virginiensis")),
    "no lineage above genus"
  )
  b <- out[out$taxon_name == "Milesia virginiensis", ]
  expect_identical(b$genus, "Milesia")
  expect_true(is.na(b$family) && is.na(b$order))
  # a same-genus partner keeps A's coarser ranks
  out2 <- .mc_run(m, data.frame(taxon_a = "Vespula alpha", taxon_b = "Vespula beta"))
  b2 <- out2[out2$taxon_name == "Vespula beta", ]
  expect_identical(c(b2$genus, b2$family, b2$order), c("Vespula", "Vespidae", "Hymenoptera"))
})

test_that("invalid pair tables are refused by the store's schema (self-pair, missing name, bad direction)", {
  m <- .mc_match()
  expect_error(add_mimic_candidates(m, data.frame(taxon_a = "Vespula alpha", taxon_b = "Vespula alpha")), "self-pair")
  expect_error(add_mimic_candidates(m, data.frame(taxon_a = NA, taxon_b = "X y")), "missing taxon_a")
  expect_error(add_mimic_candidates(m, data.frame(taxon_a = "A b", taxon_b = "X y", direction = "sideways")), "direction")
})

test_that("T-store: a user row and a review_llm row seed partners; a row of another data_type is ignored with a count", {
  m <- data.frame(
    observation_id = "IMG_9", taxon_name = c("Vespula alpha", "Turdus migratorius"),
    taxon_name_rank = "species", genus = c("Vespula", "Turdus"),
    species = c("Vespula alpha", "Turdus migratorius"), score_original = c(0.8, 0.1),
    stringsAsFactors = FALSE
  )
  store <- TaxaMatch::as_confusion_pairs(data.frame(
    taxon_a = c("Vespula alpha", "Turdus migratorius", "Vespula alpha"),
    taxon_b = c("Syrphus mimicus", "Mimus polyglottos", "Vespula beta"),
    direction = "a_to_b",
    source = c("user", "review_llm", "measured"),
    data_type = c(NA, "image", "sequence"),
    stringsAsFactors = FALSE
  ))
  expect_message(out <- add_mimic_candidates(m, store, data_type = "image"), "1 pair row\\(s\\) for another data_type")
  added <- out[out$is_restored, ]
  expect_setequal(added$taxon_name, c("Syrphus mimicus", "Mimus polyglottos"))
  expect_identical(added$mimic_source[added$taxon_name == "Mimus polyglottos"], "review_llm")
  expect_false("Vespula beta" %in% out$taxon_name)
  # planted: with no data_type filter the sequence row seeds too
  out_all <- .mc_run(m, store)
  expect_true("Vespula beta" %in% out_all$taxon_name)
})

test_that("S4 test 6 (arrival): a mimic row reaches assign_scores() restored, rings unrestored, and no NA anywhere in is_restored", {
  m <- .mc_match()[1, ]
  mm <- .mc_run(m, .mc_pair())
  hyp <- suppressMessages(unreferenced_candidates(mm, c("order", "family", "genus", "species"), rings = "per_clade"))
  lik <- suppressMessages(assign_scores(hyp, score_type = "probability"))
  expect_false(anyNA(lik$is_restored))
  expect_true(lik$is_restored[lik$taxon_name == "Syrphus mimicus"])
  expect_true(all(lik$is_restored[lik$hypothesis_type != "specific_candidate"] %in% FALSE))
  # tied evidence: B's likelihood is A's
  expect_equal(lik$score_likelihood[lik$taxon_name == "Syrphus mimicus"],
               lik$score_likelihood[lik$taxon_name == "Vespula alpha"])
})

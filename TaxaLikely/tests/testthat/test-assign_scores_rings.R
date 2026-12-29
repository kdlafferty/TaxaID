# assign_scores() under the per-clade / fallback rings (SPEC_unref_similarity r2 2.1, r3 8):
# coarser unreferenced_<rank> rings are carried and valued from their own clade; every
# input that holds only the 1.0 types scores exactly as 1.0 did (pinned against the 1.0
# source in fixtures/v1_0_source/assign_scores.R).

.as_hyp <- function() {
  h1 <- data.frame(
    observation_id = "ESV_001",
    score_original = c(0.95, 0.80, 0.60),
    taxon_name = c("Hybognathus nuchalis", "Rhinichthys obtusus", "Campostoma anomalum"),
    taxon_name_rank = "species", family = "Leuciscidae",
    genus = c("Hybognathus", "Rhinichthys", "Campostoma"),
    species = c("Hybognathus nuchalis", "Rhinichthys obtusus", "Campostoma anomalum"),
    hypothesis_type = "specific_candidate", stringsAsFactors = FALSE
  )
  h2 <- data.frame(
    observation_id = "ESV_001", score_original = NA_real_, taxon_name = "Hybognathus",
    taxon_name_rank = "genus", family = "Leuciscidae", genus = "Hybognathus",
    species = NA_character_, hypothesis_type = "unreferenced_species", stringsAsFactors = FALSE
  )
  h3 <- data.frame(
    observation_id = "ESV_001", score_original = NA_real_, taxon_name = "Leuciscidae",
    taxon_name_rank = "family", family = "Leuciscidae", genus = NA_character_,
    species = NA_character_, hypothesis_type = "unreferenced_genus", stringsAsFactors = FALSE
  )
  o2 <- data.frame(
    observation_id = "ESV_002", score_original = c(0.7, NA, NA),
    taxon_name = c("Cottus carolinae", "Cottus", "Cottidae"),
    taxon_name_rank = c("species", "genus", "family"), family = "Cottidae",
    genus = c("Cottus", "Cottus", NA), species = c("Cottus carolinae", NA, NA),
    hypothesis_type = c("specific_candidate", "unreferenced_species", "unreferenced_genus"),
    stringsAsFactors = FALSE
  )
  rbind(h1, h2, h3, o2)
}

.as_resid <- function() {
  data.frame(
    observation_id = "IMG_1", score_original = c(0.04, 0.03, NA, NA),
    taxon_name = c("Alpha one", "Beta one", "Alpha", "Fam"),
    taxon_name_rank = c("species", "species", "genus", "family"), family = "Fam",
    genus = c("Alpha", "Beta", "Alpha", NA), species = c("Alpha one", "Beta one", NA, NA),
    hypothesis_type = c("specific_candidate", "specific_candidate", "unreferenced_species", "unreferenced_genus"),
    stringsAsFactors = FALSE
  )
}

test_that("pin: on 1.0-type inputs assign_scores() equals the 1.0 function byte for byte, every score_type", {
  v10 <- .v10_env("assign_scores.R")
  calls <- list(
    list(.as_hyp(), score_type = "probability"),
    list(.as_hyp(), score_type = "similarity_softmax"),
    list({ d <- .as_hyp(); d$score_original <- d$score_original * 100; d }, score_type = "similarity_softmax"),
    list(.as_hyp(), score_type = "similarity"),
    list(.as_hyp(), score_type = "direct"),
    list(.as_resid(), score_type = "probability", unreferenced_evidence = "residual"),
    list(.as_resid(), score_type = "probability", unreferenced_evidence = "median")
  )
  for (cl in calls) {
    old <- suppressMessages(suppressWarnings(do.call(v10$assign_scores, cl)))
    new <- suppressMessages(suppressWarnings(do.call(assign_scores, cl)))
    expect_identical(new, old)
  }
  # "none" warns when scores are present; same output either way
  expect_identical(
    suppressWarnings(assign_scores(.as_hyp(), score_type = "none")),
    suppressWarnings(v10$assign_scores(.as_hyp(), score_type = "none"))
  )
})

test_that("pin can fail: with an order ring present, 1.0 drops it and the new function keeps it", {
  v10 <- .v10_env("assign_scores.R")
  d <- rbind(.as_resid(), data.frame(
    observation_id = "IMG_1", score_original = NA, taxon_name = "Oformes",
    taxon_name_rank = "order", family = NA, genus = NA, species = NA,
    hypothesis_type = "unreferenced_family", stringsAsFactors = FALSE
  ))
  d$order <- "Oformes"
  old <- v10$assign_scores(d, score_type = "probability")
  new <- suppressMessages(assign_scores(d, score_type = "probability"))
  expect_false("Oformes" %in% old$taxon_name)
  expect_true("Oformes" %in% new$taxon_name)
  expect_equal(new$score_likelihood[new$taxon_name == "Oformes"], stats::median(c(1, 0.75)))
})

test_that("a ring with no clade value of its own falls back to the observation median", {
  d <- rbind(.as_resid(), data.frame(
    observation_id = "IMG_1", score_original = NA, taxon_name = "Oformes",
    taxon_name_rank = "order", family = NA, genus = NA, species = NA,
    hypothesis_type = "unreferenced_family", stringsAsFactors = FALSE
  ))
  # no `order` column at all: valued at the observation median, never dropped
  out <- suppressMessages(assign_scores(d, score_type = "probability"))
  expect_equal(out$score_likelihood[out$taxon_name == "Oformes"], stats::median(c(1, 0.75)))
})

test_that("rows that are neither candidates nor rings are still dropped, now with a message (and an empty-drop run is silent about it)", {
  d <- rbind(.as_resid(), data.frame(
    observation_id = "IMG_1", score_original = NA, taxon_name = "Alpha one x",
    taxon_name_rank = "species", family = "Fam", genus = "Alpha", species = NA,
    hypothesis_type = "unresolved_species", stringsAsFactors = FALSE
  ))
  expect_message(out <- assign_scores(d, score_type = "probability"), "1 row\\(s\\) of hypothesis_type unresolved_species dropped")
  expect_false("unresolved_species" %in% out$hypothesis_type)
  msgs <- testthat::capture_messages(assign_scores(.as_resid(), score_type = "probability"))
  expect_false(any(grepl("dropped", msgs)))
})

test_that("ring rows carry is_restored = FALSE when the input carries the column with NA on them (S4 arrival gap)", {
  d <- .as_resid()
  d$is_restored <- c(FALSE, TRUE, NA, NA)
  out <- assign_scores(d, score_type = "probability")
  expect_false(anyNA(out$is_restored))
  expect_identical(out$is_restored[out$hypothesis_type != "specific_candidate"], c(FALSE, FALSE))
  expect_identical(out$is_restored[out$taxon_name == "Beta one"], TRUE)
  # planted: without the fill the NA would reach the posterior (the 1.0 function keeps it)
  v10 <- .v10_env("assign_scores.R")
  expect_true(anyNA(v10$assign_scores(d, score_type = "probability")$is_restored))
})

test_that("rings_mode written by unreferenced_candidates() is carried on every scored row", {
  m <- data.frame(
    observation_id = "W1", taxon_name = c("Aus alpha", "Bus beta"), taxon_name_rank = "species",
    order = "Oformes", family = "Xidae", genus = c("Aus", "Bus"), species = c("Aus alpha", "Bus beta"),
    score_original = c(0.8, 0.4), stringsAsFactors = FALSE
  )
  for (mode in c("per_clade", "anchor", "all_ranks")) {
    hyp <- suppressMessages(unreferenced_candidates(m, c("order", "family", "genus", "species"), rings = mode))
    out <- suppressMessages(assign_scores(hyp, score_type = "probability"))
    expect_true(all(out$rings_mode == mode))
  }
})

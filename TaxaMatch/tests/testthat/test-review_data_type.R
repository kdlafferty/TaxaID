# review_flagged_accessions(data_type =) and resolve_review_overrides(): SPEC_unref_similarity r3
# section 4 (the image/sound guide, two new categories, the rank check on sequence categories
# only) and the review part of T-mislabel. Offline: llm_fn is a local stub returning captured
# JSON. The sequence review is pinned against the 1.0 source (fixtures/v1_0_source/).

.rv_seq <- function() {
  data.frame(
    accession = c("ACC002", "ACC003"),
    listed_taxon = c("Stereolepis doederleini", "Serranidae sp. JL-2015"),
    hierarchy_flag = c("incongruent", "incongruent"),
    finest_common_rank = c("order", "class"),
    best_agreeing_pident = c(NA_real_, NA_real_),
    best_disagreeing_pident = c(95.2, 87.3),
    best_disagreeing_taxon = c("Sinipercidae sp.", "Serranidae sp. JL-2015"),
    congruent_evidence_exists_anywhere = c(FALSE, FALSE),
    n_independent_top_matches = c(5L, 1L),
    frac_independent_below_min_congruent_rank = c(0.9, 0.75),
    local_n_independent_conspecific = c(2L, NA),
    local_best_independent_pident = c(99.4, NA),
    stringsAsFactors = FALSE
  )
}
# Image items shaped like attr(model, "reference_consistency") with species -> listed_taxon
.rv_img <- function() {
  data.frame(
    accession = c("img_y_5", "img_x_1"),
    listed_taxon = c("Syrphus alpha", "Syrphus mimicus"),
    hierarchy_flag = c("incongruent", "incongruent"),
    best_disagreeing_pident = c(95, 65),
    best_disagreeing_taxon = c("Vespula alpha", "Vespula alpha"),
    n_independent_top_matches = c(3L, 4L),
    frac_independent_below_min_congruent_rank = c(0.875, 0.7),
    finest_common_rank = c(NA, "class"),
    profile_summary = c("4 independent images: Syrphus alpha 4/4", "5 independent images: Vespula alpha 5/5"),
    top_labels = c("Vespula alpha 0.95; Vespula beta 0.03; Polistes gamma 0.01", "Vespula alpha 0.65; Syrphus mimicus 0.2"),
    stringsAsFactors = FALSE
  )
}
.rv_stub <- function(expl, conf = "high", log = NULL) {
  function(prompt, ...) {
    if (!is.null(log)) assign("prompt", prompt, envir = log)
    accs <- unique(regmatches(prompt, gregexpr("(ACC|img_)[A-Za-z0-9_]+", prompt))[[1]])
    accs <- accs[accs %in% c(.rv_seq()$accession, .rv_img()$accession)]
    jsonlite::toJSON(data.frame(
      accession = accs, accession_likely_explanation = expl[accs],
      accession_review_confidence = conf, accession_review_comment = "stub"
    ), auto_unbox = TRUE)
  }
}

test_that("data_type is the LAST formal of review_flagged_accessions(), defaulting to sequence", {
  f <- formals(review_flagged_accessions)
  expect_identical(utils::tail(names(f), 1L), "data_type")
  expect_identical(eval(f$data_type)[1L], "sequence")
})

test_that("pin: the sequence prompt, fingerprint and parse are the 1.0 ones byte for byte", {
  v10 <- .v10_env("review_flagged_accessions.R")
  ns <- asNamespace("TaxaMatch")
  for (lmo in list(NULL, 0.8)) {
    expect_identical(
      ns$.build_accession_review_prompt(.rv_seq(), local_min_overlap = lmo),
      v10$.build_accession_review_prompt(.rv_seq(), local_min_overlap = lmo)
    )
  }
  expect_identical(ns$.accession_review_fingerprint(.rv_seq()), v10$.accession_review_fingerprint(.rv_seq()))
  resp <- '[{"accession":"ACC002","accession_likely_explanation":"poor_marker_resolution","accession_review_confidence":"high","accession_review_comment":"x"},{"accession":"ACC003","accession_likely_explanation":"made_up","accession_review_confidence":"low","accession_review_comment":null}]'
  expect_identical(
    ns$.parse_accession_review_response(resp, .rv_seq()),
    v10$.parse_accession_review_response(resp, .rv_seq())
  )
})

test_that("sequence: systematic_confusion is accepted as poor_marker_resolution (1.0 made it uncertain)", {
  ns <- asNamespace("TaxaMatch")
  resp <- '[{"accession":"ACC002","accession_likely_explanation":"systematic_confusion","accession_review_confidence":"high","accession_review_comment":"x"}]'
  out <- ns$.parse_accession_review_response(resp, .rv_seq()[1, ])
  expect_identical(out$accession_likely_explanation, "poor_marker_resolution")
  v10 <- .v10_env("review_flagged_accessions.R")
  expect_identical(v10$.parse_accession_review_response(resp, .rv_seq()[1, ])$accession_likely_explanation, "uncertain")
})

test_that("image prompt: a modality guide with the profile and the four image categories, no molecular framing", {
  log <- new.env()
  out <- review_flagged_accessions(.rv_img(), cache_dir = NULL, verbose = FALSE, data_type = "image",
    llm_fn = .rv_stub(c(img_y_5 = "genuine_mislabel", img_x_1 = "systematic_confusion"), log = log))
  p <- log$prompt
  expect_match(p, "MEASURED CONFUSION PROFILE", fixed = TRUE)
  expect_match(p, "species_profile=[5 independent images: Vespula alpha 5/5]", fixed = TRUE)
  expect_match(p, "top_labels=[Vespula alpha 0.95", fixed = TRUE)
  expect_match(p, "\"genuine_mislabel\", \"systematic_confusion\", \"poor_item_quality\", \"uncertain\"", fixed = TRUE)
  expect_false(grepl("molecular systematist", p, fixed = TRUE))
  expect_false(grepl("poor_marker_resolution", p, fixed = TRUE))
  expect_identical(out$accession_likely_explanation, c("genuine_mislabel", "systematic_confusion"))
  a <- review_flagged_accessions(.rv_img(), cache_dir = NULL, verbose = FALSE, data_type = "acoustic",
    llm_fn = .rv_stub(c(img_y_5 = "poor_item_quality", img_x_1 = "uncertain"), log = log))
  expect_match(log$prompt, "recording", fixed = TRUE)
  expect_identical(a$accession_likely_explanation, c("poor_item_quality", "uncertain"))
})

test_that("image parse: a sequence-only category is not an image category (normalised to uncertain)", {
  out <- review_flagged_accessions(.rv_img(), cache_dir = NULL, verbose = FALSE, data_type = "image",
    llm_fn = .rv_stub(c(img_y_5 = "poor_marker_resolution", img_x_1 = "sister_family_thin_coverage")))
  expect_identical(out$accession_likely_explanation, c("uncertain", "uncertain"))
})

test_that("the cache never serves a sequence verdict for an image item (the key carries the data type)", {
  cd <- tempfile("rv_cache_")
  calls <- 0L
  stub <- function(prompt, ...) {
    calls <<- calls + 1L
    .rv_stub(c(img_y_5 = "genuine_mislabel", img_x_1 = "uncertain"))(prompt)
  }
  d <- .rv_img()
  review_flagged_accessions(d, cache_dir = cd, verbose = FALSE, llm_fn = stub, data_type = "sequence")
  review_flagged_accessions(d, cache_dir = cd, verbose = FALSE, llm_fn = stub, data_type = "sequence")
  expect_identical(calls, 1L) # the second sequence call is a cache hit
  review_flagged_accessions(d, cache_dir = cd, verbose = FALSE, llm_fn = stub, data_type = "image")
  expect_identical(calls, 2L) # the image call is not
  # and the image key changes when the profile shown in the prompt changes
  d$profile_summary[1] <- "5 independent images: Syrphus alpha 5/5"
  review_flagged_accessions(d, cache_dir = cd, verbose = FALSE, llm_fn = stub, data_type = "image")
  expect_identical(calls, 3L)
})

test_that("resolve_review_overrides(): the new categories are kept by default; the rank check binds sequence categories only (planted)", {
  f <- formals(resolve_review_overrides)
  expect_true(all(c("systematic_confusion", "poor_item_quality") %in% eval(f$keep_explanations)))
  rv <- data.frame(
    accession = c("img_x_1", "ACC_seq"),
    accession_likely_explanation = c("systematic_confusion", "poor_marker_resolution"),
    accession_review_confidence = "high",
    finest_common_rank = c("class", "class"),
    stringsAsFactors = FALSE
  )
  # a mimic shares nothing finer than class with its model: kept; a sequence at class: still removed
  expect_identical(resolve_review_overrides(rv), "img_x_1")
  # on 1.0's sequence vocabulary the default gives what 1.0 gave
  v10 <- .v10_env("review_flagged_accessions.R")
  seq_rv <- data.frame(
    accession = c("A", "B", "C", "D"),
    accession_likely_explanation = c("poor_marker_resolution", "sister_family_thin_coverage", "genuine_mislabel", "uncertain"),
    accession_review_confidence = c("high", "moderate", "high", "high"),
    finest_common_rank = c("family", "order", "species", "genus"),
    stringsAsFactors = FALSE
  )
  expect_identical(resolve_review_overrides(seq_rv), v10$resolve_review_overrides(seq_rv))
})

test_that("T-mislabel (review): an LLM genuine_mislabel leaves the item removed; a human systematic_confusion keeps it and writes a review_human pair", {
  out <- review_flagged_accessions(.rv_img()[1, ], cache_dir = NULL, verbose = FALSE, data_type = "image",
    llm_fn = .rv_stub(c(img_y_5 = "genuine_mislabel")))
  expect_length(resolve_review_overrides(out), 0L)
  expect_equal(nrow(confusion_pairs_from_review(out, source = "review_llm", data_type = "image")), 0L)
  # the user overrides the verdict
  human <- out
  human$accession_likely_explanation <- "systematic_confusion"
  human$accession_review_confidence <- "high"
  expect_identical(resolve_review_overrides(human), "img_y_5")
  p <- confusion_pairs_from_review(human, source = "review_human", data_type = "image", decided_by = "user")
  expect_identical(c(p$taxon_a, p$taxon_b, p$source), c("Syrphus alpha", "Vespula alpha", "review_human"))
})

test_that("an EMPTY scope under data_type = image makes no call and returns the empty attributes", {
  d <- .rv_img()
  d$hierarchy_flag <- "congruent"
  out <- review_flagged_accessions(d, cache_dir = NULL, verbose = FALSE, data_type = "image",
    llm_fn = function(...) stop("must not be called"))
  expect_identical(attr(out, "n_unreviewed_accessions"), 0L)
  expect_true(all(is.na(out$accession_likely_explanation)))
})

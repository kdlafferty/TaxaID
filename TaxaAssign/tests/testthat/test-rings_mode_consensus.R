# rings_mode through the posterior (SPEC_unref_similarity r3 section 8 d, T-fallback end to end;
# S4 test 5 and the posterior part of 6). posterior_consensus() copies rings_mode and counts
# the calls that land on a fallback ring; a posterior table WITHOUT rings_mode gives exactly
# the 1.0 result (pinned against fixtures/v1_0_source/posterior_consensus.R).
# NOTE: the end-to-end tests call TaxaLikely::, i.e. the INSTALLED TaxaLikely; they need the
# branch's TaxaLikely (rings, add_mimic_candidates) installed, as in CI.

.rm_pdf <- function() {
  data.frame(
    observation_id = c("o1", "o1", "o1", "o2", "o2"),
    taxon_name = c("Aus alpha", "Aus", "Xidae", "Bus beta", "Bus"),
    taxon_name_rank = c("species", "genus", "family", "species", "genus"),
    hypothesis_type = c("specific_candidate", "unreferenced_species", "unreferenced_genus",
                        "specific_candidate", "unreferenced_species"),
    order = "Oformes", family = "Xidae", genus = c("Aus", "Aus", NA, "Bus", "Bus"),
    species = c("Aus alpha", NA, NA, "Bus beta", NA),
    posterior_point_est = c(0.6, 0.25, 0.15, 0.95, 0.05),
    score_likelihood = c(1, 1, 1, 1, 0.5),
    prior_mean = c(0.6, 0.25, 0.15, 0.9, 0.1),
    stringsAsFactors = FALSE
  )
}
.rm_rs <- c("order", "family", "genus", "species")
.rm_call <- function(f, pdf, ...) suppressWarnings(suppressMessages(f(pdf, rank_system = .rm_rs, ...)))

test_that("pin: without rings_mode the consensus is the 1.0 function's, byte for byte", {
  v10 <- .v10_env("posterior_consensus.R")
  for (thr in c(0.9, 0.6)) {
    old <- .rm_call(v10$posterior_consensus, .rm_pdf(), cumulative_threshold = thr)
    new <- .rm_call(posterior_consensus, .rm_pdf(), cumulative_threshold = thr)
    expect_identical(new, old)
    expect_false(any(c("rings_mode", "fallback_ring_call") %in% names(new)))
    expect_null(attr(new, "rings_fallback"))
  }
})

test_that("with rings_mode the column is copied per observation and a per_clade run has no fallback call (guard can fail)", {
  pdf <- .rm_pdf()
  pdf$rings_mode <- c("per_clade", "per_clade", NA, "all_ranks", "all_ranks")
  out <- .rm_call(posterior_consensus, pdf, cumulative_threshold = 0.9)
  expect_identical(out$rings_mode, c("per_clade", "all_ranks"))
  expect_identical(out$fallback_ring_call, c(FALSE, FALSE))
  expect_identical(attr(out, "rings_fallback")$n_fallback_ring_calls, 0L)
  # planted: an order-ring call under all_ranks is counted, with the message
  pdf2 <- rbind(pdf, data.frame(
    observation_id = "o1", taxon_name = "Oformes", taxon_name_rank = "order",
    hypothesis_type = "unreferenced_family", order = "Oformes", family = NA, genus = NA, species = NA,
    posterior_point_est = 0.8, score_likelihood = 1, prior_mean = 0.8, rings_mode = "all_ranks",
    stringsAsFactors = FALSE
  ))
  pdf2$posterior_point_est[pdf2$observation_id == "o1" & pdf2$taxon_name != "Oformes"] <- c(0.1, 0.05, 0.05)
  expect_message(
    out2 <- suppressWarnings(posterior_consensus(pdf2, rank_system = .rm_rs, cumulative_threshold = 0.9)),
    "1 of 2 calls land on a fallback ring at rank order or coarser"
  )
  expect_identical(out2$consensus_taxon[out2$observation_id == "o1"], "Oformes")
  expect_true(out2$fallback_ring_call[out2$observation_id == "o1"])
  expect_identical(out2$rings_mode[out2$observation_id == "o1"], "all_ranks|per_clade")
})

test_that("generate_report's methods sentence states the mode and the fallback count; absent column, no sentence", {
  f <- get(".build_rings_mode_text", envir = asNamespace("TaxaAssign"))
  expect_null(f(data.frame(consensus_taxon = "A")))
  expect_null(f(data.frame(rings_mode = NA_character_)))
  t1 <- f(data.frame(rings_mode = c("all_ranks", "all_ranks"), fallback_ring_call = c(TRUE, FALSE)))
  expect_match(t1, "built at every rank")
  expect_false(grepl("label set was not available", t1, fixed = TRUE)) # auto builds all_ranks WITH the label set (12-30 #4 b)
  expect_match(t1, "1 call(s) landed on a ring at order or coarser", fixed = TRUE)
  t2 <- f(data.frame(rings_mode = "per_clade"))
  expect_match(t2, "no ring above family")
})

# ---- T-fallback end to end (TaxaLikely -> TaxaAssign) -------------------------------------------
# W3: A "Aus alpha" 0.90 alone; S "Aus sigma" (Aus, unreferenced, prior 0.005) and M "Mus mimicus"
# (another family, unreferenced, prior 0.050); A's prior 0.010; ring floors 1e-4.

.tf_rs <- c("order", "family", "genus", "species")
.tf_match <- function() {
  data.frame(observation_id = "W3", taxon_name = "Aus alpha", taxon_name_rank = "species",
             order = "Oformes", family = "Xidae", genus = "Aus", species = "Aus alpha",
             score_original = 0.90, stringsAsFactors = FALSE)
}
.tf_priors <- function() {
  p <- data.frame(taxon_name = c("Aus alpha", "Aus sigma", "Mus mimicus"), taxon_name_rank = "species",
                  grid_id = "G1", theta_mean = c(0.010, 0.005, 0.050), stringsAsFactors = FALSE)
  p$alpha <- p$theta_mean * 1000
  p$beta <- 1000 - p$alpha
  p
}
.tf_tax <- function() {
  data.frame(taxon_name = c("Aus alpha", "Aus sigma", "Mus mimicus"), order = "Oformes",
             family = c("Xidae", "Xidae", "Yidae"), genus = c("Aus", "Aus", "Mus"), stringsAsFactors = FALSE)
}
.tf_unref <- function() {
  data.frame(species = c("Aus sigma", "Mus mimicus"), genus = c("Aus", "Mus"), family = c("Xidae", "Yidae"),
             stringsAsFactors = FALSE)
}
.tf_run <- function(...) {
  hyp <- suppressMessages(TaxaLikely::unreferenced_candidates(.tf_match(), rank_system = .tf_rs, ...))
  lik <- suppressMessages(TaxaLikely::assign_scores(hyp, score_type = "probability"))
  ex <- suppressMessages(TaxaLikely::expand_unreferenced_hypotheses(lik, .tf_unref()))
  # the lineage join_priors() would give the named species rows (taxonomy lookup)
  tx <- .tf_tax()
  k <- match(ex$taxon_name, tx$taxon_name)
  for (rc in c("order", "family", "genus")) ex[[rc]] <- ifelse(is.na(k), ex[[rc]], tx[[rc]][k])
  ex$species <- ifelse(is.na(k), ex$species, ex$taxon_name)
  pr <- .tf_priors()
  ex$grid_id <- "G1"
  ex$prior_mean <- ifelse(ex$taxon_name %in% pr$taxon_name, pr$theta_mean[match(ex$taxon_name, pr$taxon_name)], 1e-4)
  ex$prior_alpha <- ex$prior_mean * 1000
  ex$prior_beta <- 1000 - ex$prior_alpha
  jm <- suppressMessages(add_unreferenced_prior_mass(ex, pr, .tf_tax(),
    referenced_names = attr(hyp, "referenced_names"), rank_system = .tf_rs))
  post <- suppressWarnings(suppressMessages(compute_posterior(jm, n_sims = 0)))
  list(hyp = hyp, jm = jm, post = post)
}

test_that("T-fallback: all_ranks with no label set (explicit; auto gives anchor there): M is claimed by the Oformes ring, the call is the Oformes ring, counted", {
  skip_if_not_installed("TaxaLikely")
  r <- .tf_run(rings = "all_ranks")
  expect_identical(attr(r$hyp, "referenced_names_source"), "observed_labels")
  orw <- r$jm[r$jm$taxon_name == "Oformes", ]
  expect_equal(orw$prior_mean, 0.050 + 1e-4, tolerance = 1e-9)
  pp <- r$post$posterior_point_est
  expect_equal(pp[r$post$taxon_name == "Oformes"], 0.0501 / 0.0653, tolerance = 1e-3)
  expect_equal(pp[r$post$taxon_name == "Aus alpha"], 0.010 / 0.0653, tolerance = 1e-3)
  expect_message(
    cons <- suppressWarnings(posterior_consensus(r$post, rank_system = .tf_rs, cumulative_threshold = 0.9)),
    "1 of 1 calls land on a fallback ring"
  )
  expect_identical(cons$consensus_taxon, "Oformes")
  expect_identical(cons$consensus_hypothesis_type, "unreferenced_family")
  expect_identical(cons$rings_mode, "all_ranks")
  expect_true(cons$fallback_ring_call)
  # rings_mode reached every likelihood and posterior row that the rings function wrote
  expect_true(all(r$post$rings_mode[!is.na(r$post$rings_mode)] == "all_ranks"))
})

test_that("T-fallback: per_clade WITH the label set: no Oformes ring, M withheld, the call is genus Aus", {
  skip_if_not_installed("TaxaLikely")
  r <- .tf_run(rings = "per_clade", reference_species = c("Aus alpha", "Bus beta", "Mus musicus"))
  expect_false("Oformes" %in% r$post$taxon_name)
  cons <- suppressWarnings(suppressMessages(posterior_consensus(r$post, rank_system = .tf_rs, cumulative_threshold = 0.9)))
  expect_identical(cons$consensus_taxon, "Aus")
  expect_identical(cons$consensus_rank, "genus")
  expect_identical(cons$rings_mode, "per_clade")
  expect_false(cons$fallback_ring_call)
})

test_that("T-fallback: under all_ranks a candidate that wins on its prior is not a fallback call (message absent)", {
  skip_if_not_installed("TaxaLikely")
  hyp <- suppressMessages(TaxaLikely::unreferenced_candidates(.tf_match(), rank_system = .tf_rs, rings = "all_ranks"))
  lik <- suppressMessages(TaxaLikely::assign_scores(hyp, score_type = "probability"))
  lik$prior_mean <- ifelse(lik$hypothesis_type == "specific_candidate", 0.97, 0.01)
  post <- suppressWarnings(suppressMessages(compute_posterior(lik, n_sims = 0)))
  msgs <- testthat::capture_messages(cons <- suppressWarnings(posterior_consensus(post, rank_system = .tf_rs, cumulative_threshold = 0.9)))
  expect_false(any(grepl("fallback ring", msgs)))
  expect_identical(cons$consensus_taxon, "Aus alpha")
  expect_identical(cons$rings_mode, "all_ranks")
  expect_false(cons$fallback_ring_call)
})

# ---- S4 test 5 and the posterior part of test 6 ----------------------------------------------------

.s4_rs <- c("class", "order", "family", "genus", "species")
.s4_match <- function() {
  data.frame(
    observation_id = c("IMG_1", "IMG_2"), taxon_name = c("Vespula alpha", "Syrphus mimicus"),
    taxon_name_rank = "species", class = "Insecta", order = c("Hymenoptera", "Diptera"),
    family = c("Vespidae", "Syrphidae"), genus = c("Vespula", "Syrphus"),
    species = c("Vespula alpha", "Syrphus mimicus"), score_original = c(0.9, 0.8),
    hypothesis_type = "specific_candidate", stringsAsFactors = FALSE
  )
}
.s4_post <- function(prior_b) {
  mm <- suppressMessages(TaxaLikely::add_mimic_candidates(.s4_match(), data.frame(taxon_a = "Vespula alpha", taxon_b = "Syrphus mimicus")))
  lik <- suppressMessages(TaxaLikely::assign_scores(mm, score_type = "probability"))
  lik <- lik[lik$observation_id == "IMG_1", ]
  lik$prior_mean <- ifelse(lik$taxon_name == "Syrphus mimicus", prior_b, 1 - prior_b)
  suppressWarnings(suppressMessages(compute_posterior(lik, n_sims = 0)))
}

test_that("S4 test 6 (posterior): the mimic row arrives restored with no NA, tied with its partner", {
  skip_if_not_installed("TaxaLikely")
  post <- .s4_post(0.5)
  expect_false(anyNA(post$is_restored))
  expect_true(post$is_restored[post$taxon_name == "Syrphus mimicus"])
  expect_equal(post$posterior_point_est[post$taxon_name == "Syrphus mimicus"], 0.5)
})

test_that("S4 test 5: cross-genus pair, flat prior, bar on: the call backs off to the common node, not species B", {
  skip_if_not_installed("TaxaLikely")
  cons <- suppressWarnings(suppressMessages(posterior_consensus(.s4_post(0.5), rank_system = .s4_rs,
    cumulative_threshold = 0.9, bar_restored_species = TRUE)))
  expect_identical(cons$consensus_taxon, "Insecta")
  # with a prior favouring B, the bar keeps B from the species call (planted: without it B is called)
  nob <- suppressWarnings(suppressMessages(posterior_consensus(.s4_post(0.95), rank_system = .s4_rs,
    cumulative_threshold = 0.9, bar_restored_species = FALSE)))
  expect_identical(nob$consensus_taxon, "Syrphus mimicus")
  bar <- suppressWarnings(suppressMessages(posterior_consensus(.s4_post(0.95), rank_system = .s4_rs,
    cumulative_threshold = 0.9, bar_restored_species = TRUE)))
  expect_false(identical(bar$consensus_taxon, "Syrphus mimicus"))
  # the documented caveat: a cross-genus partner still forms its own genus node
  expect_identical(bar$consensus_taxon, "Syrphus")
})

# Per-clade and fallback rings for the no-model (image/sound) path:
# SPEC_unref_similarity_r2 (T1, T2a, T2b, T3, T6, T7) and r3 section 8 (rings = "auto",
# "all_ranks", T-fallback, unit part; the end-to-end part is TaxaAssign's
# test-rings_mode_consensus.R). Synthetic lineage, so no real-taxon assumption leaks in:
#   order Oformes; family Xidae: genus Aus (A "Aus alpha" listed, S "Aus sigma" unreferenced),
#   genus Bus (B "Bus beta" listed); family Yidae: genus Mus (M "Mus mimicus" unreferenced,
#   "Mus musicus" listed but never a candidate unless planted).

.ur_fam <- c(Aus = "Xidae", Bus = "Xidae", Mus = "Yidae", Cus = "Zidae", unclassified = "Xidae")
.ur_row <- function(obs, sp, score) {
  g <- sub(" .*$", "", sp)
  data.frame(
    observation_id = obs, taxon_name = sp, taxon_name_rank = "species",
    order = "Oformes", family = unname(.ur_fam[g]), genus = g, species = sp,
    score_original = score, stringsAsFactors = FALSE
  )
}
.ur_rs3 <- c("family", "genus", "species")
.ur_rs4 <- c("order", "family", "genus", "species")
.ur_unref <- function() {
  data.frame(species = c("Aus sigma", "Mus mimicus"), genus = c("Aus", "Mus"),
             family = c("Xidae", "Yidae"), stringsAsFactors = FALSE)
}
.ur_label_set <- c("Aus alpha", "Bus beta", "Mus musicus", "Cus gamma")
.ur_uc <- function(m, rs = .ur_rs4, ...) suppressMessages(unreferenced_candidates(m, rank_system = rs, ...))
.ur_lik <- function(m, rs = .ur_rs4, ...) {
  suppressMessages(assign_scores(.ur_uc(m, rs, ...), score_type = "probability"))
}
.ur_rings <- function(x) x[x$hypothesis_type != "specific_candidate", , drop = FALSE]
.ur_val <- function(lik, name) lik$score_likelihood[lik$taxon_name == name]

# ---- formals ------------------------------------------------------------------

test_that("rings and reference_species are the LAST two formals, rings defaulting to auto", {
  f <- formals(unreferenced_candidates)
  expect_identical(utils::tail(names(f), 2L), c("rings", "reference_species"))
  expect_identical(eval(f$rings)[1L], "auto")
  expect_null(f$reference_species)
})

# ---- T2a: sister, A sings ---------------------------------------------------------

test_that("T2a: per-clade rings Aus 1.0, Bus 0.5, Xidae 0.75; S named at 1.0 (ties A)", {
  m <- rbind(.ur_row("W1", "Aus alpha", 0.80), .ur_row("W1", "Bus beta", 0.40))
  lik <- .ur_lik(m, rings = "per_clade")
  r <- .ur_rings(lik)
  expect_setequal(r$taxon_name, c("Aus", "Bus", "Xidae"))
  expect_equal(.ur_val(lik, "Aus"), 1.0)
  expect_equal(.ur_val(lik, "Bus"), 0.5)
  expect_equal(.ur_val(lik, "Xidae"), 0.75)
  ex <- suppressMessages(expand_unreferenced_hypotheses(lik, .ur_unref()))
  expect_equal(ex$score_likelihood[ex$taxon_name == "Aus sigma"], 1.0)
  # equal to rings = "anchor" for the Aus and Xidae rows; Bus is additional
  la <- .ur_lik(m, rings = "anchor")
  for (nm in c("Aus", "Xidae")) expect_equal(.ur_val(lik, nm), .ur_val(la, nm))
  expect_false("Bus" %in% la$taxon_name)
  expect_identical(unique(lik$rings_mode), "per_clade")
})

# ---- T2b: sister, S sings via convergent B ------------------------------------------

test_that("T2b: an Aus ring exists from the co-matching A, so S is named; under anchor S is absent", {
  m <- rbind(.ur_row("W2", "Bus beta", 0.60), .ur_row("W2", "Aus alpha", 0.20))
  lik <- .ur_lik(m, rings = "per_clade")
  expect_equal(.ur_val(lik, "Aus"), 0.2 / 0.6)
  ex <- suppressMessages(expand_unreferenced_hypotheses(lik, .ur_unref()))
  expect_equal(ex$score_likelihood[ex$taxon_name == "Aus sigma"], 0.2 / 0.6)
  # today's rows (the regression pin for the old default): S cannot be named
  la <- .ur_lik(m, rings = "anchor")
  expect_setequal(.ur_rings(la)$taxon_name, c("Bus", "Xidae"))
  exa <- suppressMessages(expand_unreferenced_hypotheses(la, .ur_unref()))
  expect_false("Aus sigma" %in% exa$taxon_name)
})

# ---- T1: the mimic --------------------------------------------------------------------

test_that("T1: W3 holds A only: rings Aus and Xidae; M has no row and is listed unreachable (S is not)", {
  m <- .ur_row("W3", "Aus alpha", 0.90)
  lik <- .ur_lik(m, rings = "per_clade")
  expect_setequal(.ur_rings(lik)$taxon_name, c("Aus", "Xidae"))
  expect_message(
    ex <- expand_unreferenced_hypotheses(lik, .ur_unref()),
    "reach: 1 of 2"
  )
  expect_false("Mus mimicus" %in% ex$taxon_name)
  un <- attr(ex, "unreferenced_unreachable")
  expect_identical(un$species, "Mus mimicus")
  expect_identical(un$n_observations_considered, 1L)
  expect_false("Aus sigma" %in% un$species)
})

test_that("T1 planted: a co-matching Mus candidate gives a Mus ring, M is named and leaves the unreachable table", {
  m <- rbind(.ur_row("W3", "Aus alpha", 0.90), .ur_row("W3", "Mus musicus", 0.30))
  lik <- .ur_lik(m, rings = "per_clade")
  expect_true(all(c("Mus", "Yidae") %in% .ur_rings(lik)$taxon_name))
  ex <- suppressMessages(expand_unreferenced_hypotheses(lik, .ur_unref()))
  expect_true("Mus mimicus" %in% ex$taxon_name)
  expect_equal(nrow(attr(ex, "unreferenced_unreachable")), 0L)
})

test_that("T1 with the user pair (M, A): M arrives as a restored row at A's score", {
  m <- .ur_row("W3", "Aus alpha", 0.90)
  pr <- data.frame(taxon_a = "Aus alpha", taxon_b = "Mus mimicus")
  mm <- suppressMessages(add_mimic_candidates(m, pr))
  r <- mm[mm$taxon_name == "Mus mimicus", ]
  expect_equal(nrow(r), 1L)
  expect_equal(r$score_original, 0.90)
  expect_true(r$is_restored)
  expect_identical(r$restoration_basis, "user_mimic")
  expect_identical(r$mimic_of, "Aus alpha")
})

# ---- T3: empties and degenerate inputs --------------------------------------------------

test_that("T3: a zero-row match_df gives zero rows and a message, in every mode", {
  m0 <- .ur_row("W", "Aus alpha", 0.9)[0, ]
  for (mode in c("per_clade", "anchor", "all_ranks")) {
    expect_message(out <- unreferenced_candidates(m0, rank_system = .ur_rs4, rings = mode), "no rows")
    expect_equal(nrow(out), 0L)
    expect_true(all(c("hypothesis_type", "rings_mode") %in% names(out)))
  }
})

test_that("T3: genus-only rank_system (BirdNET without fill_higher_ranks) gives genus rings only, with a message", {
  m <- rbind(.ur_row("W1", "Aus alpha", 0.8), .ur_row("W1", "Bus beta", 0.4))
  m <- m[, c("observation_id", "taxon_name", "taxon_name_rank", "genus", "species", "score_original")]
  for (mode in c("per_clade", "all_ranks")) {
    expect_message(
      out <- unreferenced_candidates(m, rank_system = c("genus", "species"), rings = mode),
      "genus rings only"
    )
    r <- .ur_rings(out)
    expect_setequal(r$taxon_name, c("Aus", "Bus"))
    expect_true(all(r$hypothesis_type == "unreferenced_species"))
  }
  # rings = "auto" with no reference_species (BirdNET publishes no label list) is the pre-12-30 anchor path, and says so
  msgs <- testthat::capture_messages(a <- unreferenced_candidates(m, rank_system = c("genus", "species")))
  expect_true(any(grepl("rings = \"auto\" chose \"anchor\"", msgs, fixed = TRUE)))
  expect_identical(a, suppressMessages(unreferenced_candidates(m, rank_system = c("genus", "species"), rings = "anchor")))
})

test_that("T3: a candidate whose genus is a placeholder seeds no genus ring", {
  m <- rbind(.ur_row("W1", "Aus alpha", 0.8), .ur_row("W1", "unclassified Xidae", 0.6))
  m$genus[2] <- "unclassified"
  out <- .ur_uc(m, rings = "per_clade")
  r <- .ur_rings(out)
  expect_false(any(r$taxon_name %in% "unclassified"))
  expect_setequal(r$taxon_name, c("Aus", "Xidae"))
  # all candidates placeholder: no genus ring at all, the family ring stays
  m2 <- m[2, ]
  r2 <- .ur_rings(.ur_uc(m2, rings = "per_clade"))
  expect_false(any(r2$hypothesis_type == "unreferenced_species"))
})

test_that("T3: an empty unreferenced_df still attaches unreferenced_unreachable (0 rows)", {
  lik <- .ur_lik(.ur_row("W3", "Aus alpha", 0.9), rings = "per_clade")
  ex <- suppressMessages(expand_unreferenced_hypotheses(lik, .ur_unref()[0, ]))
  un <- attr(ex, "unreferenced_unreachable")
  expect_s3_class(un, "data.frame")
  expect_equal(nrow(un), 0L)
  expect_identical(names(un), c("species", "genus", "family", "n_observations_considered"))
})

# ---- T6: per-clade bookkeeping ------------------------------------------------------------

test_that("T6: one ring per (observation, rank, clade); a two-member clade is anchored on the better member and valued at the median", {
  m <- rbind(
    .ur_row("W1", "Aus alpha", 0.90), .ur_row("W1", "Aus gamma", 0.50),
    .ur_row("W2", "Aus alpha", 0.70)
  )
  m$label_id <- c("lab_a1", "lab_g1", "lab_a2")
  out <- .ur_uc(m, rings = "per_clade")
  r <- .ur_rings(out)
  key <- paste(r$observation_id, r$hypothesis_type, r$taxon_name)
  expect_false(anyDuplicated(key) > 0L)
  expect_equal(sum(r$observation_id == "W1" & r$taxon_name == "Aus"), 1L)
  # the anchor rule: the ring row is a copy of the better member's row (its non-rank columns)
  expect_identical(r$label_id[r$observation_id == "W1" & r$taxon_name == "Aus"], "lab_a1")
  m_rev <- m
  m_rev$score_original <- c(0.50, 0.90, 0.70)
  r_rev <- .ur_rings(.ur_uc(m_rev, rings = "per_clade"))
  expect_identical(r_rev$label_id[r_rev$observation_id == "W1" & r_rev$taxon_name == "Aus"], "lab_g1")
  lik <- suppressMessages(assign_scores(out, score_type = "probability"))
  w1 <- lik[lik$observation_id == "W1", ]
  expect_equal(w1$score_likelihood[w1$taxon_name == "Aus"], stats::median(c(1, 0.5 / 0.9)))
  expect_equal(w1$score_likelihood[w1$taxon_name == "Xidae"], stats::median(c(1, 0.5 / 0.9)))
})

# ---- rings = "auto" resolution (r3 8b) -------------------------------------------------------

test_that("auto (Kevin 12-30 '#4 b'): all_ranks WITH reference_species, anchor (the pre-12-30 rows) without; the message says which and why", {
  m <- .ur_row("W3", "Aus alpha", 0.9)
  expect_message(a <- unreferenced_candidates(m, .ur_rs4, reference_species = .ur_label_set),
                 "rings = \"auto\" chose \"all_ranks\".*reference_species")
  expect_identical(unique(a$rings_mode), "all_ranks")
  expect_true("Oformes" %in% a$taxon_name)
  expect_identical(a, .ur_uc(m, rings = "all_ranks", reference_species = .ur_label_set))
  expect_message(b <- unreferenced_candidates(m, .ur_rs4), "rings = \"auto\" chose \"anchor\".*no reference_species")
  expect_identical(unique(b$rings_mode), "anchor")
  expect_false("Oformes" %in% b$taxon_name)
  expect_identical(b, .ur_uc(m, rings = "anchor"))
})

test_that("an explicit rings value is honoured; when it differs from auto's choice the message names that choice", {
  m <- .ur_row("W3", "Aus alpha", 0.9)
  expect_message(out <- unreferenced_candidates(m, .ur_rs4, rings = "per_clade", reference_species = .ur_label_set),
                 "rings = \"per_clade\" given.*auto would choose \"all_ranks\"")
  expect_identical(unique(out$rings_mode), "per_clade")
  expect_false("Oformes" %in% out$taxon_name)
  expect_message(o2 <- unreferenced_candidates(m, .ur_rs4, rings = "all_ranks"), "auto would choose \"anchor\"")
  expect_true("Oformes" %in% o2$taxon_name)
  # empty case: an explicit value equal to auto's choice prints no such line
  msgs <- testthat::capture_messages(unreferenced_candidates(m, .ur_rs4, rings = "anchor"))
  expect_false(any(grepl("auto would choose", msgs, fixed = TRUE)))
})

test_that("referenced_names: the label set when supplied, the observed species labels (a lower bound) otherwise", {
  m <- rbind(.ur_row("W1", "Bus beta", 0.6), .ur_row("W1", "Aus alpha", 0.2), .ur_row("W2", "Aus alpha", 0.9))
  a <- .ur_uc(m, reference_species = .ur_label_set)
  expect_identical(attr(a, "referenced_names"), .ur_label_set)
  expect_identical(attr(a, "referenced_names_source"), "reference_species")
  expect_message(b <- unreferenced_candidates(m, .ur_rs4, rings = "all_ranks"), "LOWER bound")
  expect_identical(attr(b, "referenced_names"), c("Aus alpha", "Bus beta"))
  expect_identical(attr(b, "referenced_names_source"), "observed_labels")
})

test_that("reference_species must name at least one species", {
  m <- .ur_row("W3", "Aus alpha", 0.9)
  expect_error(unreferenced_candidates(m, .ur_rs4, reference_species = c(NA, " ")), "no species name")
  expect_error(unreferenced_candidates(m, .ur_rs4, reference_species = 1:3), "character vector")
})

# ---- T-fallback, unit part (r3 8) -------------------------------------------------------------

test_that("T-fallback: all_ranks builds Aus, Xidae and Oformes rings, typed by the one-finer convention, all 1.0", {
  m <- .ur_row("W3", "Aus alpha", 0.90)
  out <- .ur_uc(m, rings = "all_ranks")
  r <- .ur_rings(out)
  expect_identical(r$taxon_name, c("Aus", "Xidae", "Oformes"))
  expect_identical(r$hypothesis_type, c("unreferenced_species", "unreferenced_genus", "unreferenced_family"))
  expect_identical(r$taxon_name_rank, c("genus", "family", "order"))
  expect_true(all(out$rings_mode == "all_ranks"))
  lik <- suppressMessages(assign_scores(out, score_type = "probability"))
  expect_equal(lik$score_likelihood, rep(1, 4))
  # every ring row in is a ring row out (the order ring is not dropped)
  expect_equal(sum(lik$hypothesis_type != "specific_candidate"), nrow(r))
})

test_that("T-fallback: an order ring per distinct order, valued at the median of ITS order's candidates", {
  m <- rbind(.ur_row("W1", "Aus alpha", 0.9), .ur_row("W1", "Cus gamma", 0.3))
  m$order[2] <- "Pformes"
  lik <- .ur_lik(m, rings = "all_ranks")
  expect_equal(.ur_val(lik, "Oformes"), 1)
  expect_equal(.ur_val(lik, "Pformes"), 0.3 / 0.9)
  expect_equal(.ur_val(lik, "Zidae"), 0.3 / 0.9)
})

test_that("T-fallback: under residual every ring, coarse ones included, gets 1 - sum(p)", {
  m <- rbind(.ur_row("W1", "Aus alpha", 0.5), .ur_row("W1", "Bus beta", 0.2))
  lik <- suppressMessages(assign_scores(.ur_uc(m, rings = "all_ranks"), score_type = "probability",
                                        unreferenced_evidence = "residual"))
  r <- lik[lik$hypothesis_type != "specific_candidate", ]
  expect_true("Oformes" %in% r$taxon_name)
  expect_equal(unique(r$score_likelihood), 0.3)
})

# ---- T7: rings = "anchor" is 1.0, byte for byte ---------------------------------------------

.ur_v1_match <- function() {
  data.frame(
    observation_id = c("ESV_001", "ESV_001", "ESV_001", "ESV_002"),
    score_original = c(95.0, 80.0, 60.0, 70.0),
    taxon_name = c("Hybognathus nuchalis", "Rhinichthys obtusus", "Campostoma anomalum", "Cottus carolinae"),
    taxon_name_rank = "species",
    family = c("Leuciscidae", "Leuciscidae", "Leuciscidae", "Cottidae"),
    genus = c("Hybognathus", "Rhinichthys", "Campostoma", "Cottus"),
    species = c("Hybognathus nuchalis", "Rhinichthys obtusus", "Campostoma anomalum", "Cottus carolinae"),
    stringsAsFactors = FALSE
  )
}

# Excluded from the T7 comparison, and nothing else: the column `rings_mode` and the attributes
# `referenced_names` and `referenced_names_source` (all three new). Also new, but NOT reached by
# these fixtures (they carry no is_restored column): ring rows get is_restored = FALSE and NA
# restoration_basis / restored_score_source / mimic_of / mimic_source when the input has them
# (tested in "ring rows are never restored candidates" below).
test_that("T7: rings = anchor equals the 1.0 function byte for byte (rings_mode and the new attributes aside)", {
  v10 <- .v10_env("unreferenced_candidates.R")
  fx <- list(
    .ur_v1_match(),
    rbind(.ur_row("W1", "Aus alpha", 0.8), .ur_row("W1", "Bus beta", 0.4), .ur_row("W2", "Bus beta", 0.6)),
    { d <- .ur_v1_match(); d$score_original <- NULL; d }
  )
  for (d in fx) {
    old <- v10$unreferenced_candidates(d, rank_system = .ur_rs3)
    new <- suppressMessages(unreferenced_candidates(d, rank_system = .ur_rs3, rings = "anchor"))
    expect_true(all(new$rings_mode == "anchor"))
    expect_identical(.v10_strip(new, cols = "rings_mode", attrs = c("referenced_names", "referenced_names_source")), old)
  }
})

test_that("T7 (Kevin 12-30 '#4 b'): a DEFAULT call without reference_species is the anchor path exactly, so pre-12-30 image and acoustic calls are unchanged", {
  v10 <- .v10_env("unreferenced_candidates.R")
  img <- rbind(.ur_row("W1", "Aus alpha", 0.8), .ur_row("W1", "Bus beta", 0.4), .ur_row("W2", "Bus beta", 0.6))
  snd <- img[, c("observation_id", "taxon_name", "taxon_name_rank", "genus", "species", "score_original")] # BirdNET: genus only
  fx <- list(list(.ur_v1_match(), .ur_rs3), list(img, .ur_rs3), list(img, .ur_rs4), list(snd, c("genus", "species")),
             list({ d <- .ur_v1_match(); d$score_original <- NULL; d }, .ur_rs3))
  for (f in fx) {
    def <- suppressMessages(unreferenced_candidates(f[[1]], rank_system = f[[2]]))
    anc <- suppressMessages(unreferenced_candidates(f[[1]], rank_system = f[[2]], rings = "anchor"))
    expect_identical(def, anc)
    old <- v10$unreferenced_candidates(f[[1]], rank_system = f[[2]])
    expect_identical(.v10_strip(def, cols = "rings_mode", attrs = c("referenced_names", "referenced_names_source")), old)
  }
})

test_that("T7 planted: the pin can fail: the default WITH reference_species (all_ranks) differs from 1.0 on a three-genus observation", {
  v10 <- .v10_env("unreferenced_candidates.R")
  old <- v10$unreferenced_candidates(.ur_v1_match(), rank_system = .ur_rs3)
  new <- suppressMessages(unreferenced_candidates(.ur_v1_match(), rank_system = .ur_rs3, reference_species = .ur_v1_match()$species))
  expect_identical(unique(new$rings_mode), "all_ranks")
  expect_false(identical(.v10_strip(new, cols = "rings_mode", attrs = c("referenced_names", "referenced_names_source")), old))
  expect_gt(sum(new$hypothesis_type == "unreferenced_species"), sum(old$hypothesis_type == "unreferenced_species"))
})

test_that("ring rows are never restored candidates, whichever candidate anchors them", {
  m <- rbind(.ur_row("W1", "Aus alpha", 0.9), .ur_row("W1", "Mus mimicus", 0.9))
  m$is_restored <- c(FALSE, TRUE)
  m$restoration_basis <- c(NA, "user_mimic")
  for (mode in c("per_clade", "anchor", "all_ranks")) {
    out <- .ur_uc(m, rings = mode)
    r <- .ur_rings(out)
    expect_true(all(r$is_restored %in% FALSE))
    expect_true(all(is.na(r$restoration_basis)))
  }
})

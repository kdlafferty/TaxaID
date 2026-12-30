# One notion of expected confusion for the reference screen (SPEC_unref_similarity r3 sections
# 2-3 and 6): train_likelihood_model(expected_confusion = "phylogeny_or_profile") on a
# classifier validation table, and classifier_validation_to_raw_df() (r2 2.5 a).
# Validation fixture (classifier-shaped, independence = one session per item):
#   X "Syrphus mimicus": 5 items, top label "Vespula alpha" (0.65-0.70), then X (0.2) and two
#     more wasps;
#   Y "Syrphus alpha": 4 items scoring Y first and syrphids only, plus ONE item (y5) whose
#     labels are all wasps (top "Vespula alpha" 0.95): the mislabel;
#   Z "Eristalis mimicus": 2 items (too few to declare a pair or an error).
# Syrphidae: Syrphus, Eristalis. Vespidae: Vespula, Polistes.

.ec_tax <- data.frame(
  species = c("Syrphus mimicus", "Syrphus alpha", "Eristalis mimicus", "Vespula alpha", "Vespula beta", "Polistes gamma"),
  genus = c("Syrphus", "Syrphus", "Eristalis", "Vespula", "Vespula", "Polistes"),
  family = c("Syrphidae", "Syrphidae", "Syrphidae", "Vespidae", "Vespidae", "Vespidae"),
  stringsAsFactors = FALSE
)
.ec_rs <- c("family", "genus", "species")
.ec_items <- function(x_self = TRUE) {
  rows <- list()
  add <- function(item, truth, labels, scores) {
    rows[[length(rows) + 1L]] <<- data.frame(
      item_id = item, true_species = truth, label = labels, score = scores,
      session = paste0("s_", item), stringsAsFactors = FALSE
    )
  }
  top <- c(0.65, 0.66, 0.67, 0.68, 0.70)
  for (i in 1:5) {
    if (x_self) {
      add(paste0("img_x_", i), "Syrphus mimicus", c("Vespula alpha", "Syrphus mimicus", "Vespula beta", "Polistes gamma"),
          c(top[i], 0.2, 0.08, 0.05))
    } else {
      add(paste0("img_x_", i), "Syrphus mimicus", c("Vespula alpha", "Vespula beta", "Polistes gamma"),
          c(top[i], 0.08, 0.05))
    }
  }
  for (i in 1:4) {
    add(paste0("img_y_", i), "Syrphus alpha", c("Syrphus alpha", "Syrphus mimicus", "Eristalis mimicus"), c(0.8, 0.1, 0.05))
  }
  add("img_y_5", "Syrphus alpha", c("Vespula alpha", "Vespula beta", "Polistes gamma"), c(0.95, 0.03, 0.01))
  for (i in 1:2) {
    add(paste0("img_z_", i), "Eristalis mimicus", c("Eristalis mimicus", "Vespula alpha", "Vespula beta"), c(0.7, 0.2, 0.05))
  }
  do.call(rbind, rows)
}
.ec_raw <- function(...) {
  classifier_validation_to_raw_df(.ec_items(...), independence_col = "session", taxonomy = .ec_tax,
                                  rank_system = .ec_rs, data_type = "image")
}
.ec_rc <- function(raw, mode) {
  suppressMessages(suppressWarnings(
    if (mode == "phylogeny") .reference_consistency(raw, .ec_rs) else
      .reference_consistency(raw, .ec_rs, expected_confusion = mode, score_transform = "logit")
  ))
}
.ec_get <- function(rc, ids, col) rc[[col]][match(ids, rc$accession)]
.ec_x <- paste0("img_x_", 1:5)

# ---- classifier_validation_to_raw_df() --------------------------------------------------------

test_that("the helper gives train_likelihood_model()'s raw_df shape, marked as a classifier table", {
  raw <- .ec_raw()
  expect_true(all(c("id_x", "id_y", "p_match", "coverage", "independence_group",
                    paste0(.ec_rs, ".x"), paste0(.ec_rs, ".y")) %in% names(raw)))
  expect_identical(attr(raw, "evidence_type"), "classifier")
  expect_identical(attr(raw, "data_type"), "image")
  expect_equal(nrow(raw), nrow(.ec_items()))
  r1 <- raw[raw$id_x == "img_x_1" & raw$id_y == "label:Vespula alpha", ]
  expect_identical(c(r1$family.x, r1$family.y), c("Syrphidae", "Vespidae"))
  expect_identical(r1$independence_group, "s_img_x_1")
})

test_that("the helper refuses percentage scores and missing columns, and handles an empty table", {
  v <- .ec_items()
  v$score <- v$score * 100
  expect_error(classifier_validation_to_raw_df(v, taxonomy = .ec_tax), "\\[0, 1\\]")
  expect_error(classifier_validation_to_raw_df(.ec_items(), item_col = "nope"), "missing column")
  expect_message(e <- classifier_validation_to_raw_df(.ec_items()[0, ], taxonomy = .ec_tax), "no usable rows")
  expect_equal(nrow(e), 0L)
  expect_identical(names(e), c("id_x", "id_y", "p_match", "coverage", "independence_group",
                               "family.x", "family.y", "genus.x", "genus.y", "species.x", "species.y"))
  expect_identical(vapply(e[c("id_x", "id_y", "independence_group", "family.x", "species.y")], class, ""),
                   c(id_x = "character", id_y = "character", independence_group = "character",
                     family.x = "character", species.y = "character"))
  expect_identical(class(e$p_match), "numeric")
  expect_identical(attr(e, "evidence_type"), "classifier")
})

test_that("without taxonomy the helper keeps the binomial genus and leaves family NA (the screen then says why it cannot run)", {
  raw <- suppressMessages(classifier_validation_to_raw_df(.ec_items(), independence_col = "session"))
  expect_true(all(is.na(raw$family.x)))
  expect_identical(unique(raw$genus.x[raw$id_x == "img_x_1"]), "Syrphus")
  rc <- .ec_rc(raw[, setdiff(names(raw), c("family.x", "family.y"))], "phylogeny_or_profile")
  expect_equal(nrow(rc), 0L)
  expect_match(attr(rc, "status"), "family and species")
})

# ---- T-mimic: must NOT be flagged --------------------------------------------------------------

test_that("T-mimic: under phylogeny_or_profile all five X items are in profile: congruent, keep, not suspect", {
  rc <- .ec_rc(.ec_raw(), "phylogeny_or_profile")
  expect_identical(.ec_get(rc, .ec_x, "hierarchy_flag"), rep("congruent", 5))
  expect_identical(.ec_get(rc, .ec_x, "reference_action"), rep("keep", 5))
  expect_false(any(.ec_get(rc, .ec_x, "suspect")))
  expect_true(all(grepl("Vespula alpha", .ec_get(rc, .ec_x, "in_profile_partners"))))
  # rows are items only: no label is a "reference"
  expect_false(any(startsWith(rc$accession, "label:")))
})

test_that("T-mimic: the confusion lookup holds (X, Vespula alpha), n = 5, Jeffreys share 5.5/6, measured, a_to_b", {
  rc <- .ec_rc(.ec_raw(), "phylogeny_or_profile")
  cl <- attr(rc, "confusion_lookup")
  r <- cl[cl$taxon_a == "Syrphus mimicus" & cl$taxon_b == "Vespula alpha", ]
  expect_equal(nrow(r), 1L)
  expect_identical(r$n_items, 5L)
  expect_equal(r$share, 5.5 / 6)
  expect_identical(r$source, "measured")
  expect_identical(r$direction, "a_to_b")
  expect_identical(r$data_type, "image")
  expect_equal(r$mean_score, mean(stats::qlogis(c(0.65, 0.66, 0.67, 0.68, 0.70))))
  # the store schema, so the lookup can be written and read back as is
  expect_identical(names(cl)[1:10], c("taxon_a", "taxon_b", "direction", "source", "data_type", "n_items",
                                      "share", "decided_at", "decided_by", "note"))
  # only X carries a profile: Y's one wasp-scoring item and Z's two items make no pair
  expect_setequal(unique(cl$taxon_a), "Syrphus mimicus")
})

test_that("T-mimic contrast (the guard can fail): under phylogeny the same five items read incongruent", {
  rc <- .ec_rc(.ec_raw(), "phylogeny")
  expect_identical(.ec_get(rc, .ec_x, "hierarchy_flag"), rep("incongruent", 5))
  # with X's own label among its scores the screen's corroboration veto keeps them at "inspect"...
  expect_identical(.ec_get(rc, .ec_x, "reference_action"), rep("inspect", 5))
  # ...and when the mimic's own label is not returned at all, the sequence rule removes every one
  rc2 <- .ec_rc(.ec_raw(x_self = FALSE), "phylogeny")
  expect_identical(.ec_get(rc2, .ec_x, "reference_action"), rep("remove", 5))
  expect_true(all(.ec_get(rc2, .ec_x, "suspect")))
  # which the profile keeps
  rc3 <- .ec_rc(.ec_raw(x_self = FALSE), "phylogeny_or_profile")
  expect_identical(.ec_get(rc3, .ec_x, "hierarchy_flag"), rep("congruent", 5))
  expect_false(any(.ec_get(rc3, .ec_x, "suspect")))
})

# ---- T-mislabel: must be flagged -----------------------------------------------------------------

test_that("T-mislabel: the lone wasp-scoring Y item is out of profile under both settings: incongruent, remove, suspect", {
  for (mode in c("phylogeny", "phylogeny_or_profile")) {
    rc <- .ec_rc(.ec_raw(), mode)
    expect_identical(.ec_get(rc, "img_y_5", "hierarchy_flag"), "incongruent")
    expect_identical(.ec_get(rc, "img_y_5", "reference_action"), "remove")
    expect_true(.ec_get(rc, "img_y_5", "suspect"))
    expect_identical(.ec_get(rc, "img_y_5", "best_disagreeing_taxon"), "Vespula alpha")
  }
  rc <- .ec_rc(.ec_raw(), "phylogeny_or_profile")
  expect_true(is.na(.ec_get(rc, "img_y_5", "in_profile_partners")))
  expect_identical(.ec_get(rc, paste0("img_y_", 1:4), "hierarchy_flag"), rep("congruent", 4))
})

# ---- T-insufficient --------------------------------------------------------------------------------

test_that("T-insufficient: Z with two independent items: insufficient_independent_evidence, no lookup row, not suspect", {
  rc <- .ec_rc(.ec_raw(), "phylogeny_or_profile")
  z <- c("img_z_1", "img_z_2")
  expect_identical(.ec_get(rc, z, "hierarchy_flag"), rep("insufficient_independent_evidence", 2))
  expect_false(any(.ec_get(rc, z, "suspect")))
  expect_false("Eristalis mimicus" %in% attr(rc, "confusion_lookup")$taxon_a)
})

test_that("independence is the session key: five photos from ONE session are one item of evidence", {
  v <- .ec_items()
  v$session[startsWith(v$item_id, "img_x_")] <- "one_session"
  raw <- classifier_validation_to_raw_df(v, independence_col = "session", taxonomy = .ec_tax, rank_system = .ec_rs)
  rc <- .ec_rc(raw, "phylogeny_or_profile")
  expect_identical(.ec_get(rc, .ec_x, "hierarchy_flag"), rep("insufficient_independent_evidence", 5))
  expect_false("Syrphus mimicus" %in% attr(rc, "confusion_lookup")$taxon_a)
})

# ---- T-abort and the train_likelihood_model() switch ---------------------------------------------------

test_that("T-abort: phylogeny_or_profile on a table not marked as a classifier table aborts with the reason", {
  raw <- .ec_raw()
  attr(raw, "evidence_type") <- NULL
  expect_error(
    train_likelihood_model(raw, .ec_rs, expected_confusion = "phylogeny_or_profile"),
    "classifier validation tables only"
  )
  # a sequence library, likewise
  expect_error(
    train_likelihood_model(.rc_raw_df(), .rc_rs, expected_confusion = "phylogeny_or_profile"),
    "classifier validation tables only"
  )
})

test_that("a classifier table trained with the default phylogeny expectation gets a message saying so", {
  expect_message(
    tryCatch(train_likelihood_model(.ec_raw(), .ec_rs, score_transform = "logit"), error = function(e) NULL),
    "classifier table but expected_confusion = \"phylogeny\""
  )
})

test_that("train_likelihood_model(expected_confusion = phylogeny_or_profile) returns the lookup and excludes only the mislabel", {
  set.seed(42L)
  m <- suppressWarnings(suppressMessages(train_likelihood_model(
    .ec_raw(), .ec_rs, score_transform = "logit", expected_confusion = "phylogeny_or_profile"
  )))
  expect_s3_class(m$Confusion_Lookup, "data.frame")
  expect_true(any(m$Confusion_Lookup$taxon_b == "Vespula alpha"))
  rc <- attr(m, "reference_consistency")
  expect_null(attr(rc, "confusion_lookup"))
  expect_setequal(rc$accession[rc$excluded], "img_y_5")
})

# ---- T0: eDNA pin ------------------------------------------------------------------------------------------

test_that("T0: the default reference-consistency table on the sequence fixture equals the 1.0 function's", {
  v10 <- .v10_env("reference_consistency.R")
  old <- suppressMessages(v10$.reference_consistency(.rc_raw_df(), .rc_rs))
  new <- suppressMessages(.reference_consistency(.rc_raw_df(), .rc_rs))
  expect_identical(new, old)
  old2 <- suppressMessages(v10$.reference_consistency(.rc_raw_df(drop_coenosus_support = TRUE), .rc_rs))
  new2 <- suppressMessages(.reference_consistency(.rc_raw_df(drop_coenosus_support = TRUE), .rc_rs))
  expect_identical(new2, old2)
})

test_that("T0: a default-trained sequence model has no Confusion_Lookup slot and is the explicit-phylogeny model", {
  m <- .rc_train(.rc_raw_df())
  expect_null(m$Confusion_Lookup)
  expect_identical(m, .rc_train(.rc_raw_df(), expected_confusion = "phylogeny"))
})

# ---- evaluate_likelihoods(confusion_profile =): r2 2.5 b, opt-in -------------------------------
# eDNA fixture (Path S shape, from TaxaAssign's test-f5_end_to_end.R): a trained-model stub and one read.
.ev_params <- function() {
  nm <- c("score_logit", "gap_logit")
  sig <- matrix(c(2.0, 0.2, 0.2, 1.0), 2L, dimnames = list(nm, nm))
  h2s <- diag(c(1.0, 1.0)); dimnames(h2s) <- list(nm, nm)
  h3s <- diag(c(1.5, 1.0)); dimnames(h3s) <- list(nm, nm)
  structure(list(
    H1_Lookup = data.frame(lookup_key = "Hypsoblennius sordidus", rank = "species", mu_score = 3.9, mu_gap = 2.0,
                           sigma_score = 2.0, n_obs_species = 5L, stringsAsFactors = FALSE),
    H1_Global_Mu = c(score_logit = 3.5, gap_logit = 1.5), H1_Sigma = sig,
    H2 = list(delta = 3.0, sigma = h2s), H3 = list(delta = 5.0, sigma = h3s),
    Stats = list(n_species = 1L, n_singletons = 0L), Score_Transform = "logit"), class = "taxa_model_params")
}
.ev_match <- function() data.frame(
  observation_id = c("O1", "O1", "O1", "O2"),
  taxon_name = c("Hypsoblennius sordidus", "Hypsoblennius hentz", "Parablennius sanguinolentus", "Hypsoblennius sordidus"),
  score = c(86.08, 86.08, 84.81, 99.0), taxon_name_rank = "species", family = "Blenniidae",
  genus = c("Hypsoblennius", "Hypsoblennius", "Parablennius", "Hypsoblennius"),
  species = c("Hypsoblennius sordidus", "Hypsoblennius hentz", "Parablennius sanguinolentus", "Hypsoblennius sordidus"),
  is_restored = c(FALSE, TRUE, FALSE, FALSE), stringsAsFactors = FALSE)
.ev_rs <- c("family", "genus", "species")
.ev_run <- function(f, ...) {
  set.seed(1L)
  suppressWarnings(suppressMessages(f(.ev_match(), .ev_params(), rank_system = .ev_rs, ...)))
}

test_that("confusion_profile is the second-last formal of evaluate_likelihoods() (name_groups, 30 Dec, is LAST) and defaults to FALSE", {
  f <- formals(evaluate_likelihoods)
  expect_identical(utils::tail(names(f), 2L), c("confusion_profile", "name_groups"))
  expect_false(f$confusion_profile)
})

test_that("eDNA pin: with confusion_profile at its default the output is the 1.0 function's, byte for byte", {
  v10 <- .v10_env("evaluate.R")
  for (ns in c(0L, 200L)) {
    old <- .ev_run(v10$evaluate_likelihoods, n_sims = ns)
    expect_identical(.ev_run(evaluate_likelihoods, n_sims = ns), old)
    expect_identical(.ev_run(evaluate_likelihoods, n_sims = ns, confusion_profile = FALSE), old)
  }
})

test_that("planted: confusion_profile = TRUE aborts on a model without the classifier mark, and on one without a lookup", {
  expect_error(.ev_run(evaluate_likelihoods, confusion_profile = TRUE), "Evidence_Type")
  p <- .ev_params()
  p$Evidence_Type <- "classifier"
  expect_error(
    suppressMessages(evaluate_likelihoods(.ev_match(), p, rank_system = .ev_rs, confusion_profile = TRUE)),
    "Confusion_Lookup"
  )
})

test_that("confusion_profile = TRUE adds the mimic, valued from its measured profile, only where its partner label is a candidate", {
  set.seed(42L)
  m <- suppressWarnings(suppressMessages(train_likelihood_model(
    .ec_raw(), .ec_rs, score_transform = "logit", expected_confusion = "phylogeny_or_profile"
  )))
  expect_identical(m$Evidence_Type, "classifier")
  q <- data.frame(
    observation_id = c("Q1", "Q1", "Q2", "Q2", "Q3"),
    taxon_name = c("Vespula alpha", "Vespula beta", "Vespula alpha", "Syrphus mimicus", "Syrphus alpha"),
    taxon_name_rank = "species",
    family = c("Vespidae", "Vespidae", "Vespidae", "Syrphidae", "Syrphidae"),
    genus = c("Vespula", "Vespula", "Vespula", "Syrphus", "Syrphus"),
    species = c("Vespula alpha", "Vespula beta", "Vespula alpha", "Syrphus mimicus", "Syrphus alpha"),
    p_match = c(0.67, 0.08, 0.66, 0.2, 0.9), stringsAsFactors = FALSE
  )
  off <- suppressWarnings(suppressMessages(evaluate_likelihoods(q, m, rank_system = .ec_rs)))$likelihoods
  on <- suppressWarnings(suppressMessages(evaluate_likelihoods(q, m, rank_system = .ec_rs, confusion_profile = TRUE)))$likelihoods
  added <- on[on$evidence_source %in% "confusion_profile", ]
  # Q1: the mimic X is not a candidate and its measured partner is -> one row
  expect_identical(added$observation_id, "Q1")
  expect_identical(added$taxon_name, "Syrphus mimicus")
  expect_identical(added$hypothesis_type, "specific_candidate")
  expect_true(added$confusion_partner %in% c("Vespula alpha", "Vespula beta"))
  expect_true(is.finite(added$score_likelihood) && added$score_likelihood > 0 && added$score_likelihood <= 1)
  # Q2 already holds X; Q3 holds no partner label: nothing added there
  expect_false(any(added$observation_id %in% c("Q2", "Q3")))
  # every row the default gives is still there, and the default has no profile columns
  expect_false(any(c("evidence_source", "confusion_partner") %in% names(off)))
  expect_equal(nrow(on), nrow(off) + 1L)
})

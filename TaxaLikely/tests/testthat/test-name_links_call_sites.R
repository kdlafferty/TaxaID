# SPEC name_links r1, "Call sites added 12-29": three classifier-label joins compared names by exact or
# case-insensitive string, with no synonym resolution. Each takes a new LAST argument `name_groups` (a
# TaxaTools::taxaid_name_links() result, or a data frame with `name` and `candidate`) and routes the join through
# TaxaTools::taxaid_name_label(). Each is tested with a planted synonym split, and NULL / 0-row groups must give the
# function's output without groups, unchanged.

# synonym split planted in every test: "Vespula alphanova" is the same taxon as "Vespula alpha", "Syrphus mimicoides"
# the same as "Syrphus mimicus", "Pterocladia capillacea" the same as "Pterocladiella capillacea"
.nlc_groups <- data.frame(
  name = c("Vespula alpha", "Vespula alphanova", "Syrphus mimicus", "Syrphus mimicoides",
           "Pterocladiella capillacea", "Pterocladia capillacea"),
  candidate = c("Vespula alpha", "Vespula alpha", "Syrphus mimicus", "Syrphus mimicus",
                "Pterocladiella capillacea", "Pterocladiella capillacea"),
  stringsAsFactors = FALSE
)

# ---- classifier_validation_to_raw_df() (classifier_validation.R l.121) ----------------------------------------

.nlc_val <- data.frame(item_id = c("i1", "i1"), true_species = "Pterocladia capillacea",
                       label = c("Pterocladiella capillacea", "Gelidium coulteri"), score = c(0.9, 0.1),
                       stringsAsFactors = FALSE)
.nlc_tax <- data.frame(species = c("Pterocladiella capillacea", "Gelidium coulteri"),
                       genus = c("Pterocladiella", "Gelidium"), family = c("Pterocladiaceae", "Gelidiaceae"),
                       stringsAsFactors = FALSE)

test_that("name_groups is the LAST formal of classifier_validation_to_raw_df() and defaults to NULL", {
  f <- formals(classifier_validation_to_raw_df)
  expect_identical(utils::tail(names(f), 1L), "name_groups")
  expect_null(f$name_groups)
})

test_that("PLANTED synonym split: a validation truth under a synonym of its label is conspecific with name_groups", {
  off <- suppressMessages(classifier_validation_to_raw_df(.nlc_val, taxonomy = .nlc_tax))
  # the defect without groups: a true match trained as a non-match, and the truth's ranks NA
  expect_false(identical(off$species.x[1], off$species.y[1]))
  expect_true(is.na(off$family.x[1]))
  on <- suppressMessages(classifier_validation_to_raw_df(.nlc_val, taxonomy = .nlc_tax, name_groups = .nlc_groups))
  expect_identical(on$species.x[1], on$species.y[1])
  expect_identical(on$species.x[1], "Pterocladiella capillacea")
  expect_identical(on$family.x[1], "Pterocladiaceae")
  expect_identical(on$genus.x[1], "Pterocladiella")
  # the label ids are the classifier's own strings, unchanged
  expect_identical(on$id_y, off$id_y)
})

test_that("empty case: NULL or 0-row name_groups give the output without groups, unchanged", {
  off <- suppressMessages(classifier_validation_to_raw_df(.nlc_val, taxonomy = .nlc_tax))
  expect_identical(suppressMessages(classifier_validation_to_raw_df(.nlc_val, taxonomy = .nlc_tax, name_groups = NULL)), off)
  expect_identical(suppressMessages(classifier_validation_to_raw_df(.nlc_val, taxonomy = .nlc_tax,
                                                                     name_groups = .nlc_groups[0, ])), off)
  expect_error(classifier_validation_to_raw_df(.nlc_val, taxonomy = .nlc_tax, name_groups = data.frame(x = 1)),
               class = "taxaid_name_links_bad_groups")
})

# ---- evaluate_likelihoods(confusion_profile = TRUE) (evaluate.R l.2517) ---------------------------------------
# classifier fixture as in test-expected_confusion.R: X "Syrphus mimicus" is scored as the wasp "Vespula alpha"

.nlc_ec_tax <- data.frame(
  species = c("Syrphus mimicus", "Syrphus alpha", "Eristalis mimicus", "Vespula alpha", "Vespula beta", "Polistes gamma"),
  genus = c("Syrphus", "Syrphus", "Eristalis", "Vespula", "Vespula", "Polistes"),
  family = c("Syrphidae", "Syrphidae", "Syrphidae", "Vespidae", "Vespidae", "Vespidae"),
  stringsAsFactors = FALSE
)
.nlc_rs <- c("family", "genus", "species")
.nlc_items <- function() {
  rows <- list()
  add <- function(item, truth, labels, scores) {
    rows[[length(rows) + 1L]] <<- data.frame(item_id = item, true_species = truth, label = labels, score = scores,
                                             session = paste0("s_", item), stringsAsFactors = FALSE)
  }
  top <- c(0.65, 0.66, 0.67, 0.68, 0.70)
  for (i in 1:5) add(paste0("img_x_", i), "Syrphus mimicus", c("Vespula alpha", "Syrphus mimicus", "Vespula beta", "Polistes gamma"),
                     c(top[i], 0.2, 0.08, 0.05))
  for (i in 1:4) add(paste0("img_y_", i), "Syrphus alpha", c("Syrphus alpha", "Syrphus mimicus", "Eristalis mimicus"), c(0.8, 0.1, 0.05))
  add("img_y_5", "Syrphus alpha", c("Vespula alpha", "Vespula beta", "Polistes gamma"), c(0.95, 0.03, 0.01))
  for (i in 1:2) add(paste0("img_z_", i), "Eristalis mimicus", c("Eristalis mimicus", "Vespula alpha", "Vespula beta"), c(0.7, 0.2, 0.05))
  do.call(rbind, rows)
}
.nlc_model <- function() {
  set.seed(42L)
  raw <- classifier_validation_to_raw_df(.nlc_items(), independence_col = "session", taxonomy = .nlc_ec_tax,
                                         rank_system = .nlc_rs, data_type = "image")
  m <- suppressWarnings(suppressMessages(train_likelihood_model(raw, .nlc_rs, score_transform = "logit",
                                                                expected_confusion = "phylogeny_or_profile")))
  lk <- m$Confusion_Lookup
  m$Confusion_Lookup <- lk[lk$taxon_a == "Syrphus mimicus" & lk$taxon_b == "Vespula alpha", , drop = FALSE]
  m
}
.nlc_q <- function(obs, names, p) data.frame(
  observation_id = obs, taxon_name = names, taxon_name_rank = "species",
  family = ifelse(grepl("^Vespula", names), "Vespidae", "Syrphidae"), genus = sub(" .*", "", names),
  species = names, p_match = p, stringsAsFactors = FALSE)
.nlc_ev <- function(q, m, ...) {
  suppressWarnings(suppressMessages(evaluate_likelihoods(q, m, rank_system = .nlc_rs, confusion_profile = TRUE, ...)))$likelihoods
}
.nlc_added <- function(x) x[x$evidence_source %in% "confusion_profile", , drop = FALSE]

test_that("name_groups is the LAST formal of evaluate_likelihoods(), after confusion_profile, and defaults to NULL", {
  f <- formals(evaluate_likelihoods)
  expect_identical(utils::tail(names(f), 2L), c("confusion_profile", "name_groups"))
  expect_null(f$name_groups)
})

test_that("PLANTED: the lookup's partner held under a synonym in the candidates gets its profile row only with name_groups", {
  m <- .nlc_model()
  expect_identical(nrow(m$Confusion_Lookup), 1L)
  q <- .nlc_q("Q1", c("Vespula alphanova", "Vespula beta"), c(0.67, 0.08))
  expect_identical(nrow(.nlc_added(.nlc_ev(q, m))), 0L)
  on <- .nlc_added(.nlc_ev(q, m, name_groups = .nlc_groups))
  expect_identical(on$taxon_name, "Syrphus mimicus")
  expect_identical(on$confusion_partner, "Vespula alphanova")
  expect_true(is.finite(on$score_likelihood) && on$score_likelihood > 0)
})

test_that("PLANTED: a candidate held under a synonym of the mimic is not added a second time with name_groups", {
  m <- .nlc_model()
  q <- .nlc_q("Q2", c("Vespula alpha", "Syrphus mimicoides"), c(0.66, 0.2))
  # the defect without groups: the mimic is added though it is already a candidate under another name
  expect_identical(.nlc_added(.nlc_ev(q, m))$taxon_name, "Syrphus mimicus")
  expect_identical(nrow(.nlc_added(.nlc_ev(q, m, name_groups = .nlc_groups))), 0L)
})

test_that("a count message names the Confusion_Lookup partners that match no candidate; none when all match", {
  m <- .nlc_model()
  q <- .nlc_q("Q1", c("Vespula alphanova", "Vespula beta"), c(0.67, 0.08))
  msgs <- character(0)
  withCallingHandlers(
    suppressWarnings(evaluate_likelihoods(q, m, rank_system = .nlc_rs, confusion_profile = TRUE)),
    message = function(cnd) {
      msgs <<- c(msgs, conditionMessage(cnd))
      invokeRestart("muffleMessage")
    })
  expect_true(any(grepl("1 of 1 Confusion_Lookup partner name\\(s\\).*match no candidate", msgs)))
  msgs <- character(0)
  withCallingHandlers(
    suppressWarnings(evaluate_likelihoods(q, m, rank_system = .nlc_rs, confusion_profile = TRUE, name_groups = .nlc_groups)),
    message = function(cnd) {
      msgs <<- c(msgs, conditionMessage(cnd))
      invokeRestart("muffleMessage")
    })
  expect_false(any(grepl("match no candidate", msgs)))
})

test_that("empty case: 0-row name_groups give the confusion-profile output without groups, unchanged", {
  m <- .nlc_model()
  q <- rbind(.nlc_q("Q1", c("Vespula alphanova", "Vespula beta"), c(0.67, 0.08)),
             .nlc_q("Q2", c("Vespula alpha", "Syrphus mimicoides"), c(0.66, 0.2)))
  set.seed(1L)
  a <- .nlc_ev(q, m)
  set.seed(1L)
  b <- .nlc_ev(q, m, name_groups = .nlc_groups[0, ])
  expect_identical(b, a)
})

# ---- add_mimic_candidates() (mimic_candidates.R ~l.155) ---------------------------------------------------------

.nlc_m <- data.frame(
  observation_id = c("IMG_1", "IMG_2", "IMG_2"),
  taxon_name = c("Vespula alphanova", "Vespula alpha", "Syrphus mimicoides"),
  taxon_name_rank = "species", genus = c("Vespula", "Vespula", "Syrphus"),
  family = c("Vespidae", "Vespidae", "Syrphidae"),
  species = c("Vespula alphanova", "Vespula alpha", "Syrphus mimicoides"),
  score_original = c(0.9, 0.9, 0.4), stringsAsFactors = FALSE
)
.nlc_pairs <- data.frame(taxon_a = "Vespula alpha", taxon_b = "Syrphus mimicus", stringsAsFactors = FALSE)

test_that("name_groups is the LAST formal of add_mimic_candidates() and defaults to NULL", {
  f <- formals(add_mimic_candidates)
  expect_identical(utils::tail(names(f), 1L), "name_groups")
  expect_null(f$name_groups)
})

test_that("PLANTED synonym split: pairs meet candidates under synonyms only with name_groups", {
  off <- suppressMessages(add_mimic_candidates(.nlc_m, .nlc_pairs))
  # the defects without groups: IMG_1 (A under a synonym) gets nothing; IMG_2 gets B although it holds B's synonym
  added_off <- off[off$is_restored, , drop = FALSE]
  expect_identical(added_off$observation_id, "IMG_2")
  on <- suppressMessages(add_mimic_candidates(.nlc_m, .nlc_pairs, name_groups = .nlc_groups))
  added_on <- on[on$is_restored, , drop = FALSE]
  expect_identical(added_on$observation_id, "IMG_1")
  expect_identical(added_on$taxon_name, "Syrphus mimicus")
  expect_identical(added_on$mimic_of, "Vespula alphanova")
  expect_identical(attr(on, "n_mimic_rows_added"), 1L)
})

test_that("empty case: NULL or 0-row name_groups give the output without groups, unchanged", {
  off <- suppressMessages(add_mimic_candidates(.nlc_m, .nlc_pairs))
  expect_identical(suppressMessages(add_mimic_candidates(.nlc_m, .nlc_pairs, name_groups = NULL)), off)
  expect_identical(suppressMessages(add_mimic_candidates(.nlc_m, .nlc_pairs, name_groups = .nlc_groups[0, ])), off)
})

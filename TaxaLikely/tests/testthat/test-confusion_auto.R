# "auto" defaults for the measured confusion profile (30 Dec 2026):
#   evaluate_likelihoods(confusion_profile = NULL): NULL = auto = TRUE iff the model is a classifier model
#     (Evidence_Type "classifier") with a usable Confusion_Lookup row, else FALSE; TRUE/FALSE unchanged.
#   train_likelihood_model(expected_confusion = "auto"): "phylogeny_or_profile" for a classifier validation
#     table, else "phylogeny"; the explicit values unchanged.
# One message line names the choice, for classifier models/tables only; a sequence (eDNA) run is
# byte-identical to explicit FALSE / "phylogeny", in value AND in messages.
# Fixtures: .ec_* (classifier validation table) and .ev_* (eDNA stub) in helper-expected_confusion.R;
# .rc_* (sequence library) in helper-reference_consistency.R.

# value and every message, warnings muffled (they are not part of the contract here); the one
# wall-clock message ("Evaluation complete in 0.1 seconds.") is normalised so runs compare
.ca_capture <- function(expr) {
  msgs <- character(0)
  value <- withCallingHandlers(expr,
    message = function(m) {
      msgs <<- c(msgs, sub("complete in [0-9.]+ seconds", "complete in <t> seconds", conditionMessage(m)))
      invokeRestart("muffleMessage")
    },
    warning = function(w) invokeRestart("muffleWarning")
  )
  list(value = value, messages = msgs)
}
.ca_auto_eval_re <- "confusion_profile = NULL \\(auto\\) chose"
.ca_auto_train_re <- "expected_confusion = \"auto\" chose"
.ca_train_ec <- function(...) {
  set.seed(42L)
  .ca_capture(train_likelihood_model(.ec_raw(), .ec_rs, score_transform = "logit", ...))
}
.ca_eval <- function(match_df, model, ...) {
  set.seed(1L)
  .ca_capture(evaluate_likelihoods(match_df, model, rank_system = .ec_rs, ...))
}
.ca_q <- function() data.frame(
  observation_id = c("Q1", "Q1", "Q2", "Q2", "Q3"),
  taxon_name = c("Vespula alpha", "Vespula beta", "Vespula alpha", "Syrphus mimicus", "Syrphus alpha"),
  taxon_name_rank = "species",
  family = c("Vespidae", "Vespidae", "Vespidae", "Syrphidae", "Syrphidae"),
  genus = c("Vespula", "Vespula", "Vespula", "Syrphus", "Syrphus"),
  species = c("Vespula alpha", "Vespula beta", "Vespula alpha", "Syrphus mimicus", "Syrphus alpha"),
  p_match = c(0.67, 0.08, 0.66, 0.2, 0.9), stringsAsFactors = FALSE
)
.ca_classifier_model <- function() .ca_train_ec(expected_confusion = "phylogeny_or_profile")$value

# ---- formals: no argument moved, only the two defaults changed ------------------------------------------

test_that("evaluate_likelihoods(): formals in the same order, confusion_profile second-last (name_groups LAST) with default NULL", {
  f <- formals(evaluate_likelihoods)
  expect_identical(names(f), c(
    "match_df", "model_params", "rank_system", "ratio_threshold", "min_match_threshold", "alpha", "n_sims",
    "score_bounds", "logit_epsilon", "max_gap_ceiling", "min_coverage", "evidence_col", "evidence_max_ratio",
    "verbose", "h1_clamp", "confusion_profile", "name_groups"
  ))
  expect_true("confusion_profile" %in% names(f))
  expect_identical(f[["confusion_profile"]], NULL)
})

test_that("train_likelihood_model(): formals in the same order, expected_confusion LAST with \"auto\" first", {
  f <- formals(train_likelihood_model)
  expect_identical(names(f), c(
    "raw_df", "rank_system", "score_bounds", "min_observed_sigma", "prior_weight", "use_hierarchy",
    "anchor_perfect", "logit_epsilon", "max_gap_ceiling", "score_transform", "min_pair_coverage", "shrinkage",
    "exclude_reference_suspects", "expected_confusion"
  ))
  expect_identical(eval(f$expected_confusion), c("auto", "phylogeny", "phylogeny_or_profile"))
})

# ---- sequence (eDNA): byte-identical to explicit FALSE / "phylogeny", silently -----------------------------

test_that("eDNA evaluate: the default is explicit confusion_profile = FALSE, value and messages, with and without Monte Carlo", {
  for (ns in c(0L, 200L)) {
    set.seed(1L)
    d <- .ca_capture(evaluate_likelihoods(.ev_match(), .ev_params(), rank_system = .ev_rs, n_sims = ns))
    set.seed(1L)
    x <- .ca_capture(evaluate_likelihoods(.ev_match(), .ev_params(), rank_system = .ev_rs, n_sims = ns,
                                          confusion_profile = FALSE))
    expect_identical(d$value, x$value)
    expect_identical(d$messages, x$messages)
    expect_false(any(grepl(.ca_auto_eval_re, d$messages)))
    expect_false(any(c("evidence_source", "confusion_partner") %in% names(d$value$likelihoods)))
  }
})

test_that("eDNA evaluate: auto keys on Evidence_Type, so a sequence model that somehow carries a lookup stays off", {
  p <- .ev_params()
  p$Confusion_Lookup <- .ca_classifier_model()$Confusion_Lookup
  expect_gt(nrow(p$Confusion_Lookup), 0L)
  set.seed(1L)
  d <- .ca_capture(evaluate_likelihoods(.ev_match(), p, rank_system = .ev_rs))
  set.seed(1L)
  x <- .ca_capture(evaluate_likelihoods(.ev_match(), p, rank_system = .ev_rs, confusion_profile = FALSE))
  expect_identical(d, x)
  # explicit TRUE on a sequence model still aborts
  expect_error(evaluate_likelihoods(.ev_match(), p, rank_system = .ev_rs, confusion_profile = TRUE), "Evidence_Type")
})

test_that("eDNA train: the default is explicit expected_confusion = \"phylogeny\", value and messages", {
  for (args in list(list(), list(drop_coenosus_support = TRUE))) {
    df <- do.call(.rc_raw_df, args)
    for (ex in c(TRUE, FALSE)) {
      set.seed(42L)
      d <- .ca_capture(train_likelihood_model(df, .rc_rs, exclude_reference_suspects = ex))
      set.seed(42L)
      x <- .ca_capture(train_likelihood_model(df, .rc_rs, exclude_reference_suspects = ex,
                                              expected_confusion = "phylogeny"))
      expect_identical(d$value, x$value)
      expect_identical(d$messages, x$messages)
      expect_false(any(grepl(.ca_auto_train_re, d$messages)))
      expect_null(d$value$Evidence_Type)
      expect_null(d$value$Confusion_Lookup)
    }
  }
  # explicit phylogeny_or_profile on a sequence library still aborts
  expect_error(train_likelihood_model(.rc_raw_df(), .rc_rs, expected_confusion = "phylogeny_or_profile"),
               "classifier validation tables only")
})

# ---- classifier: auto turns the profile on, with one message line ----------------------------------------

test_that("classifier train: the default is explicit \"phylogeny_or_profile\" plus one message line naming the choice", {
  d <- .ca_train_ec()
  x <- .ca_train_ec(expected_confusion = "phylogeny_or_profile")
  expect_identical(d$value, x$value)
  expect_s3_class(d$value$Confusion_Lookup, "data.frame")
  expect_identical(d$value$Evidence_Type, "classifier")
  hit <- grepl(.ca_auto_train_re, d$messages)
  expect_identical(sum(hit), 1L)
  expect_match(d$messages[hit], "\"phylogeny_or_profile\"")
  expect_identical(d$messages[!hit], x$messages)
  # the old phylogeny-on-a-classifier-table warning message does not fire under the default
  expect_false(any(grepl("classifier table but expected_confusion = \"phylogeny\"", d$messages)))
  # the identity has power: explicit "phylogeny" gives a different model (no lookup), and an explicit
  # value never prints the auto line (that fit may stop on this tiny table: then there is no model to compare)
  p <- tryCatch(.ca_train_ec(expected_confusion = "phylogeny"), error = function(e) NULL)
  expect_true(is.null(p) || is.null(p$value$Confusion_Lookup))
  expect_false(any(grepl(.ca_auto_train_re, c(x$messages, if (!is.null(p)) p$messages))))
})

test_that("classifier evaluate: the default is explicit TRUE plus one message line naming the choice", {
  m <- .ca_classifier_model()
  d <- .ca_eval(.ca_q(), m)
  x <- .ca_eval(.ca_q(), m, confusion_profile = TRUE)
  f <- .ca_eval(.ca_q(), m, confusion_profile = FALSE)
  expect_identical(d$value, x$value)
  hit <- grepl(.ca_auto_eval_re, d$messages)
  expect_identical(sum(hit), 1L)
  expect_match(d$messages[hit], "chose TRUE")
  expect_identical(d$messages[!hit], x$messages)
  expect_false(any(grepl(.ca_auto_eval_re, c(x$messages, f$messages))))
  # the identity has power: the profile row is there under the default and not under FALSE
  expect_true(any(d$value$likelihoods$evidence_source %in% "confusion_profile"))
  expect_equal(nrow(d$value$likelihoods), nrow(f$value$likelihoods) + 1L)
})

test_that("classifier evaluate: no usable Confusion_Lookup -> auto is FALSE (one message), where TRUE aborts or adds nothing", {
  m <- .ca_classifier_model()
  empty <- m
  empty$Confusion_Lookup <- m$Confusion_Lookup[0, , drop = FALSE]
  na_mean <- m
  na_mean$Confusion_Lookup$mean_score <- NA_real_
  wrong_dir <- m
  wrong_dir$Confusion_Lookup$direction <- "b_to_a"
  none <- m
  none$Confusion_Lookup <- NULL
  for (mm in list(empty, na_mean, wrong_dir, none)) {
    d <- .ca_eval(.ca_q(), mm)
    f <- .ca_eval(.ca_q(), mm, confusion_profile = FALSE)
    expect_identical(d$value, f$value)
    hit <- grepl(.ca_auto_eval_re, d$messages)
    expect_identical(sum(hit), 1L)
    expect_match(d$messages[hit], "chose FALSE")
    expect_identical(d$messages[!hit], f$messages)
  }
  expect_error(suppressMessages(evaluate_likelihoods(.ca_q(), none, rank_system = .ec_rs, confusion_profile = TRUE)),
               "Confusion_Lookup")
})

test_that("argument checks: confusion_profile must be NULL, TRUE or FALSE; expected_confusion one of the three", {
  for (bad in list(NA, "yes", c(TRUE, TRUE), 1)) {
    expect_error(evaluate_likelihoods(.ev_match(), .ev_params(), rank_system = .ev_rs, confusion_profile = bad),
                 "single TRUE or FALSE")
  }
  expect_error(train_likelihood_model(.rc_raw_df(), .rc_rs, expected_confusion = "profile_only"), "should be one of")
})

# Fixtures for test-expected_confusion.R and test-confusion_auto.R (moved verbatim from
# test-expected_confusion.R so both files share them).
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


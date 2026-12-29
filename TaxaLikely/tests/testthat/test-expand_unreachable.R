# expand_unreferenced_hypotheses(): the unreferenced_unreachable report (SPEC_unref_similarity
# r2 2.4) and the eDNA pin (T4): on Path S shapes the result equals the 1.0 function byte for
# byte apart from the one new attribute.

.ex_lik <- function(obs, name, rank, type, score) {
  data.frame(
    observation_id = obs, taxon_name = name, taxon_name_rank = rank,
    hypothesis_type = type, score_likelihood = score,
    score_likelihood_mean = score, score_likelihood_sd = 0.01,
    stringsAsFactors = FALSE
  )
}
.ex_unref <- function(species, genus, family, ...) {
  data.frame(species = species, genus = genus, family = family, ..., stringsAsFactors = FALSE)
}
# Path S (evaluate_likelihoods) shapes: genus rings, family rings, an outer order ring,
# a second unit, a genus-rank candidate, an observation-scoped unreferenced row.
.ex_pathS <- function() {
  rbind(
    .ex_lik("ASV_1", "Atherinops affinis", "species", "specific_candidate", 0.20),
    .ex_lik("ASV_1", "Atherinops", "genus", "unreferenced_species", 0.48),
    .ex_lik("ASV_1", "Atherinopsidae", "family", "unreferenced_genus", 1.0),
    .ex_lik("ASV_1", "Atheriniformes", "order", "unreferenced_family", 0.01),
    .ex_lik("ASV_2", "Menidia beryllina", "species", "specific_candidate", 1.0),
    .ex_lik("ASV_2", "Menidia", "genus", "unreferenced_species", 0.3),
    .ex_lik("ASV_2", "Atherinopsidae", "family", "unreferenced_genus", 0.1),
    .ex_lik("ASV_3", "Sebastes", "genus", "specific_candidate", 0.9),
    .ex_lik("ASV_3", "Sebastes", "genus", "unreferenced_species", 0.2),
    .ex_lik("ASV_3", "Sebastidae", "family", "unreferenced_genus", 0.1)
  )
}
.ex_pathS_unref <- function() {
  .ex_unref(
    c("Menidia audens", "Leuresthes tenuis", "Atherinops regis", "Sebastes miniatus", "Embiotoca jacksoni", "Gobius niger"),
    c("Menidia", "Leuresthes", "Atherinops", "Sebastes", "Embiotoca", "Gobius"),
    c("Atherinopsidae", "Atherinopsidae", "Atherinopsidae", "Sebastidae", "Embiotocidae", "Gobiidae"),
    observation_id = c(NA, NA, NA, NA, NA, "ASV_2")
  )
}

# Excluded from the T4 comparison, and nothing else: the attribute `unreferenced_unreachable` (new).
test_that("T4 pin: on Path S shapes the result is the 1.0 function's, plus only unreferenced_unreachable", {
  v10 <- .v10_env("expand_unreferenced.R")
  cases <- list(
    list(.ex_pathS(), .ex_pathS_unref()),
    list(.ex_pathS(), .ex_pathS_unref()[, c("species", "genus", "family")]),
    list(.ex_pathS()[1:3, ], .ex_pathS_unref()[1:3, c("species", "genus", "family")]),
    list(.ex_pathS(), .ex_pathS_unref()[0, c("species", "genus", "family")])
  )
  for (cs in cases) {
    old <- suppressMessages(v10$expand_unreferenced_hypotheses(cs[[1]], cs[[2]]))
    new <- suppressMessages(expand_unreferenced_hypotheses(cs[[1]], cs[[2]]))
    expect_s3_class(attr(new, "unreferenced_unreachable"), "data.frame")
    expect_identical(.v10_strip(new, attrs = "unreferenced_unreachable"), old)
  }
})

test_that("unreachable: the genus ring, the family ring and an outer ring (when unreferenced_df carries its rank) all reach", {
  out <- suppressMessages(expand_unreferenced_hypotheses(.ex_pathS(), .ex_pathS_unref()))
  un <- attr(out, "unreferenced_unreachable")
  # Embiotoca (Embiotocidae) has no ring anywhere; Gobius applies to ASV_2 only, which has no Gobiidae ring
  expect_setequal(un$species, c("Embiotoca jacksoni", "Gobius niger"))
  expect_identical(un$n_observations_considered[un$species == "Embiotoca jacksoni"], 3L)
  expect_identical(un$n_observations_considered[un$species == "Gobius niger"], 1L)
  # with an order column, the Atheriniformes ring reaches an Atheriniformes species of an unringed family
  u2 <- rbind(.ex_pathS_unref()[, c("species", "genus", "family")],
              .ex_unref("Bedotia geayi", "Bedotia", "Bedotiidae"))
  u2$order <- c(rep("Atheriniformes", 3), "Scorpaeniformes", "Perciformes", "Gobiiformes", "Atheriniformes")
  un2 <- attr(suppressMessages(expand_unreferenced_hypotheses(.ex_pathS(), u2)), "unreferenced_unreachable")
  expect_false("Bedotia geayi" %in% un2$species)
  # planted: without the order column the same species is unreachable
  un3 <- attr(suppressMessages(expand_unreferenced_hypotheses(.ex_pathS(), u2[, c("species", "genus", "family")])),
              "unreferenced_unreachable")
  expect_true("Bedotia geayi" %in% un3$species)
})

test_that("unreachable: an observation-scoped species is reachable only through ITS observation's rings", {
  u <- .ex_unref("Menidia audens", "Menidia", "Atherinopsidae", observation_id = "ASV_3")
  un <- attr(suppressMessages(expand_unreferenced_hypotheses(.ex_pathS(), u)), "unreferenced_unreachable")
  expect_identical(un$species, "Menidia audens")
  u$observation_id <- "ASV_2"
  un2 <- attr(suppressMessages(expand_unreferenced_hypotheses(.ex_pathS(), u)), "unreferenced_unreachable")
  expect_equal(nrow(un2), 0L)
})

test_that("unreachable: the reach is printed", {
  expect_message(
    expand_unreferenced_hypotheses(.ex_pathS(), .ex_pathS_unref()),
    "reach: 4 of 6 plausible unreferenced species"
  )
})

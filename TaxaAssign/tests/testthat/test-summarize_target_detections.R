# summarize_target_detections(): one row per group x listed target (and per off-target call), from the consensus.
# Every fixture is synthetic. Each twin pairs a case with the near case that must come out differently, so a guard
# that does nothing fails here.

.td_lin <- function() {
  data.frame(
    species = c("Pisaster ochraceus", "Pisaster giganteus", "Pisaster brevispinus", "Mytilus californianus",
                "Mytilus trossulus", "Porella concinna", "Porella navicularis"),
    genus = c("Pisaster", "Pisaster", "Pisaster", "Mytilus", "Mytilus", "Porella", "Porella"),
    family = c("Asteriidae", "Asteriidae", "Asteriidae", "Mytilidae", "Mytilidae", "Smittinidae", "Porellaceae"),
    order = c("Forcipulatida", "Forcipulatida", "Forcipulatida", "Mytilida", "Mytilida", "Cheilostomatida", "Porellales"),
    phylum = c("Echinodermata", "Echinodermata", "Echinodermata", "Mollusca", "Mollusca", "Bryozoa", "Marchantiophyta"),
    kingdom = c("Animalia", "Animalia", "Animalia", "Animalia", "Animalia", "Animalia", "Plantae"),
    stringsAsFactors = FALSE
  )
}

# Posterior rows of one observation. `taxa` are species; unreferenced rows carry NA lineage, as the pipeline gives them.
.td_post <- function(obs, taxa, type = "specific_candidate", post = NULL) {
  lin <- .td_lin()
  i <- match(taxa, lin$species)
  out <- data.frame(observation_id = obs, taxon_name = taxa, taxon_name_rank = "species", hypothesis_type = type,
                    lin[i, c("kingdom", "phylum", "order", "family", "genus")], stringsAsFactors = FALSE)
  out$posterior_point_est <- if (is.null(post)) 1 / length(taxa) else post
  unref <- out$hypothesis_type != "specific_candidate"
  out[unref, c("kingdom", "phylum", "order", "family", "genus")] <- NA_character_
  rownames(out) <- NULL
  out
}

.td_cons <- function(obs, taxon, rank, type = NA_character_, scope = NA_character_, scope_rank = NA_character_,
                     n_named = NA_integer_, conflict = NA_character_, post = 0.95) {
  data.frame(observation_id = obs, consensus_taxon = taxon, consensus_rank = rank, consensus_posterior = post,
             consensus_hypothesis_type = type, consensus_unreferenced_scope = scope,
             consensus_unreferenced_scope_rank = scope_rank, consensus_scope_n_named = n_named,
             lineage_conflict = conflict, stringsAsFactors = FALSE)
}

.td_det <- function(obs, rep, count = 10, group = "G1") {
  data.frame(observation_id = obs, group_id = group, replicate_id = rep, count = count, stringsAsFactors = FALSE)
}

.td_run <- function(...) suppressMessages(TaxaAssign::summarize_target_detections(...))
# The listed target's own row (a reported, uncounted call on the same taxon is a separate row with in_target_list FALSE).
.td_row <- function(res, taxon, group = "G1") res[res$group_id == group & res$target_taxon == taxon & res$in_target_list, , drop = FALSE]

# Eight replicates of one group: Pisaster ochraceus called in R1-R3, Mytilus californianus in R4-R8.
.td_eight <- function() {
  obs <- sprintf("o%d", 1:8)
  sp <- c(rep("Pisaster ochraceus", 3), rep("Mytilus californianus", 5))
  list(
    posterior_df = do.call(rbind, lapply(1:8, function(i) .td_post(obs[i], sp[i]))),
    consensus = do.call(rbind, lapply(1:8, function(i) .td_cons(obs[i], sp[i], "species", "specific_candidate"))),
    detections = .td_det(obs, sprintf("R%d", 1:8))
  )
}

# --- 1. k of n -----------------------------------------------------------------------------------------------------

test_that("a referenced target called in 3 of 8 replicates is detected, k = 3, n = 8", {
  x <- .td_eight()
  res <- .td_run(x$consensus, x$detections, posterior_df = x$posterior_df, replicate_kind = "field",
                 targets = data.frame(taxon_name = c("Pisaster ochraceus", "Pisaster giganteus")))
  r <- .td_row(res, "Pisaster ochraceus")
  expect_identical(r$status, "detected")
  expect_identical(r$support_kind, "sequence")
  expect_equal(r$k_detected, 3L)
  expect_equal(r$n_evaluated, 8L)
  expect_true(r$in_target_list)
  expect_identical(r$has_reference, TRUE)
  expect_equal(r$molecules, 30)
  # the twin: a listed referenced target with no call in any replicate
  g <- .td_row(res, "Pisaster giganteus")
  expect_equal(g$k_detected, 0L)
  expect_false(identical(g$status, "detected"))
})

# --- 2. evaluated replicates ----------------------------------------------------------------------------------------

test_that("a replicate whose only rows have no call counts in n_not_evaluated, never toward n", {
  x <- .td_eight()
  x$consensus <- rbind(x$consensus, .td_cons("o9", NA_character_, NA_character_))
  x$detections <- rbind(x$detections, .td_det("o9", "R9"))
  res <- .td_run(x$consensus, x$detections, posterior_df = x$posterior_df, replicate_kind = "field",
                 targets = data.frame(taxon_name = "Pisaster ochraceus"))
  r <- .td_row(res, "Pisaster ochraceus")
  expect_equal(r$n_evaluated, 8L)
  expect_equal(r$n_not_evaluated, 1L)
  # twin: the same replicate with a call is evaluated
  x$consensus$consensus_taxon[x$consensus$observation_id == "o9"] <- "Mytilus californianus"
  x$consensus$consensus_rank[x$consensus$observation_id == "o9"] <- "species"
  x$posterior_df <- rbind(x$posterior_df, .td_post("o9", "Mytilus californianus"))
  r2 <- .td_row(.td_run(x$consensus, x$detections, posterior_df = x$posterior_df, replicate_kind = "field",
                        targets = data.frame(taxon_name = "Pisaster ochraceus")), "Pisaster ochraceus")
  expect_equal(r2$n_evaluated, 9L)
  expect_equal(r2$n_not_evaluated, 0L)
})

# --- 3. coarser call on a referenced target -------------------------------------------------------------------------

test_that("a referenced species target with only a genus call is clade_support_only, not detected", {
  pd <- rbind(.td_post("o1", c("Pisaster ochraceus", "Pisaster giganteus")), .td_post("o2", "Pisaster giganteus"))
  cons <- rbind(.td_cons("o1", "Pisaster", "genus"), .td_cons("o2", "Pisaster giganteus", "species", "specific_candidate"))
  det <- .td_det(c("o1", "o2"), c("R1", "R2"))
  res <- .td_run(cons, det, posterior_df = pd, replicate_kind = "field",
                 targets = data.frame(taxon_name = c("Pisaster ochraceus", "Pisaster giganteus")))
  r <- .td_row(res, "Pisaster ochraceus")
  expect_identical(r$status, "clade_support_only")
  expect_equal(r$k_detected, 0L)
  expect_equal(r$k_clade, 1L)
  expect_identical(r$finest_rank_reached, "genus")
  # twin: the species the genus call ALSO contains, called to species in R2, is detected
  expect_identical(.td_row(res, "Pisaster giganteus")$status, "detected")
})

# --- 4. finer call under a coarser target ---------------------------------------------------------------------------

test_that("a species call under a genus target is a detection of the genus", {
  x <- .td_eight()
  res <- .td_run(x$consensus, x$detections, posterior_df = x$posterior_df, replicate_kind = "field",
                 targets = data.frame(taxon_name = c("Mytilus", "Porella"), rank = "genus"))
  r <- .td_row(res, "Mytilus")
  expect_identical(r$status, "detected")
  expect_equal(r$k_detected, 5L)
  expect_identical(r$finest_rank_reached, "species")
  # twin: a genus with no species called under it
  expect_equal(.td_row(res, "Porella")$k_detected, 0L)
})

# --- 5. unreferenced target called to species -----------------------------------------------------------------------

test_that("an unreferenced target called on its named row is detected, with support_kind elimination and its scope", {
  pd <- rbind(.td_post("o1", c("Pisaster brevispinus", "Pisaster ochraceus"), type = c("unreferenced_species", "specific_candidate")),
              .td_post("o2", "Pisaster ochraceus"))
  cons <- rbind(.td_cons("o1", "Pisaster brevispinus", "species", "unreferenced_species", "Pisaster", "genus", 1L),
                .td_cons("o2", "Pisaster ochraceus", "species", "specific_candidate"))
  det <- .td_det(c("o1", "o2"), c("R1", "R2"))
  cov <- list(census = data.frame(group = "Pisaster", total = 3L, in_reference = 2L, has_seqs_not_in_ref = 0L,
                                  unreferenced = 1L, is_complete = FALSE, lookup_failed = FALSE),
              unreferenced = "Pisaster brevispinus")
  res <- .td_run(cons, det, posterior_df = pd, replicate_kind = "field", coverage = cov,
                 targets = data.frame(taxon_name = c("Pisaster brevispinus", "Pisaster ochraceus")))
  r <- .td_row(res, "Pisaster brevispinus")
  expect_identical(r$status, "detected")
  expect_identical(r$support_kind, "elimination")
  expect_equal(r$k_detected, 1L)
  expect_identical(r$has_reference, FALSE)
  expect_identical(r$scope_rank, "genus")
  expect_equal(r$scope_n_named, 1L)
  # twin: the referenced target in the same run carries sequence support and no scope
  o <- .td_row(res, "Pisaster ochraceus")
  expect_identical(o$support_kind, "sequence")
  expect_true(is.na(o$scope_rank))
})

# --- 6. unreferenced target, genus call only ------------------------------------------------------------------------

test_that("an unreferenced target with only a genus call is clade_support_only", {
  pd <- .td_post("o1", c("Pisaster brevispinus", "Pisaster giganteus"), type = c("unreferenced_species", "specific_candidate"))
  cons <- .td_cons("o1", "Pisaster", "genus")
  det <- .td_det("o1", "R1")
  cov <- list(census = data.frame(group = "Pisaster", total = 3L, in_reference = 2L, has_seqs_not_in_ref = 0L,
                                  unreferenced = 1L, is_complete = FALSE, lookup_failed = FALSE),
              unreferenced = "Pisaster brevispinus")
  res <- .td_run(cons, det, posterior_df = pd, replicate_kind = "field", coverage = cov,
                 targets = data.frame(taxon_name = c("Pisaster brevispinus", "Mytilus trossulus")))
  r <- .td_row(res, "Pisaster brevispinus")
  expect_identical(r$status, "clade_support_only")
  expect_identical(r$has_reference, FALSE)
  # twin: an unreferenced target with no support at all is not evaluable, not a zero
  m <- .td_run(cons, det, posterior_df = pd, replicate_kind = "field",
               coverage = list(census = cov$census, unreferenced = c(cov$unreferenced, "Mytilus trossulus")),
               targets = data.frame(taxon_name = "Mytilus trossulus"))
  expect_identical(.td_row(m, "Mytilus trossulus")$status, "not_evaluable_no_reference")
})

# --- 7. generic ring ------------------------------------------------------------------------------------------------

test_that("a generic ring call is clade support for a species target and an off-target row at its own rank, never a species detection", {
  pd <- .td_post("o1", "Mytilus trossulus", type = "unreferenced_species")
  pd$taxon_name <- "Mytilus"; pd$taxon_name_rank <- "genus"; pd$genus <- "Mytilus"
  cons <- .td_cons("o1", "Mytilus", "genus", "unreferenced_species", "Mytilus", "genus")
  det <- .td_det("o1", "R1")
  res <- .td_run(cons, det, posterior_df = pd, replicate_kind = "field",
                 targets = data.frame(taxon_name = "Mytilus trossulus"))
  expect_identical(.td_row(res, "Mytilus trossulus")$status, "clade_support_only")
  off <- res[!res$in_target_list & res$target_taxon == "Mytilus", , drop = FALSE]
  expect_equal(nrow(off), 1L)
  expect_identical(off$target_rank, "genus")
  expect_identical(off$support_kind, "ring")
  # twin: the same row NAMED (scope is the parent, not itself) and the target IS that species: an elimination detection
  pd2 <- .td_post("o1", "Mytilus trossulus", type = "unreferenced_species")
  cons2 <- .td_cons("o1", "Mytilus trossulus", "species", "unreferenced_species", "Mytilus", "genus", 1L)
  r2 <- .td_row(.td_run(cons2, det, posterior_df = pd2, replicate_kind = "field",
                        targets = data.frame(taxon_name = "Mytilus trossulus")), "Mytilus trossulus")
  expect_identical(r2$status, "detected")
  expect_identical(r2$support_kind, "elimination")
})

# --- 8. lineage conflict --------------------------------------------------------------------------------------------

test_that("a call with a lineage_conflict is reported and never counted", {
  x <- .td_eight()
  x$consensus$lineage_conflict[1:3] <- "genus:Pisaster"
  res <- .td_run(x$consensus, x$detections, posterior_df = x$posterior_df, replicate_kind = "field",
                 targets = data.frame(taxon_name = "Pisaster ochraceus"))
  r <- .td_row(res, "Pisaster ochraceus")
  expect_equal(r$k_detected, 0L)
  expect_false(identical(r$status, "detected"))
  rep_rows <- res[res$status == "not_counted_lineage_conflict", , drop = FALSE]
  expect_equal(nrow(rep_rows), 1L)
  expect_identical(rep_rows$target_taxon, "Pisaster ochraceus")
  expect_equal(rep_rows$molecules, 30)
  # twin: the same calls with no conflict are counted
  x$consensus$lineage_conflict <- NA_character_
  expect_equal(.td_row(.td_run(x$consensus, x$detections, posterior_df = x$posterior_df, replicate_kind = "field",
                               targets = data.frame(taxon_name = "Pisaster ochraceus")), "Pisaster ochraceus")$k_detected, 3L)
})

# --- 9. homonyms ----------------------------------------------------------------------------------------------------

test_that("a genus name in two kingdoms is resolved by lineage, with no cross-kingdom support", {
  pd <- rbind(.td_post("o1", "Porella concinna"), .td_post("o2", "Porella navicularis"))
  cons <- rbind(.td_cons("o1", "Porella concinna", "species", "specific_candidate"))
  det <- .td_det("o1", "R1")
  pd_one <- pd[pd$observation_id == "o1", ]
  plant <- data.frame(taxon_name = "Porella", rank = "genus", kingdom = "Plantae")
  animal <- data.frame(taxon_name = "Porella", rank = "genus", kingdom = "Animalia")
  r_p <- .td_row(.td_run(cons, det, posterior_df = pd_one, replicate_kind = "field", targets = plant), "Porella")
  r_a <- .td_row(.td_run(cons, det, posterior_df = pd_one, replicate_kind = "field", targets = animal), "Porella")
  expect_equal(r_p$k_detected, 0L)
  expect_false(identical(r_p$status, "detected"))
  expect_identical(r_a$status, "detected")
  # neither kingdom given while the data hold both: the name is not resolved, never guessed
  r_u <- .td_row(.td_run(cons, det, posterior_df = pd, replicate_kind = "field",
                         targets = data.frame(taxon_name = "Porella", rank = "genus")), "Porella")
  expect_identical(r_u$status, "not_evaluable_name_unresolved")
})

# --- 10. reference status unknown -----------------------------------------------------------------------------------

test_that("a target genus the coverage audit never saw reads evaluated_0_reference_unknown, not evaluated_0", {
  x <- .td_eight()
  cov_without <- list(census = data.frame(group = "Pisaster", total = 3L, in_reference = 2L, has_seqs_not_in_ref = 0L,
                                          unreferenced = 1L, is_complete = FALSE, lookup_failed = FALSE),
                      unreferenced = "Pisaster brevispinus")
  tg <- data.frame(taxon_name = "Tegula", rank = "genus")
  r <- .td_row(.td_run(x$consensus, x$detections, posterior_df = x$posterior_df, replicate_kind = "field",
                       coverage = cov_without, targets = tg), "Tegula")
  expect_identical(r$status, "evaluated_0_reference_unknown")
  expect_true(is.na(r$has_reference))
  # twin: the audit covered the genus and found it referenced
  cov_with <- cov_without
  cov_with$census <- rbind(cov_with$census, data.frame(group = "Tegula", total = 2L, in_reference = 2L, has_seqs_not_in_ref = 0L,
                                                       unreferenced = 0L, is_complete = TRUE, lookup_failed = FALSE))
  r2 <- .td_row(.td_run(x$consensus, x$detections, posterior_df = x$posterior_df, replicate_kind = "field",
                        coverage = cov_with, targets = tg), "Tegula")
  expect_identical(r2$status, "evaluated_0")
  expect_identical(r2$has_reference, TRUE)
  # a genus whose lookup failed is unknown too
  cov_fail <- cov_with
  cov_fail$census$lookup_failed[cov_fail$census$group == "Tegula"] <- TRUE
  r3 <- .td_row(.td_run(x$consensus, x$detections, posterior_df = x$posterior_df, replicate_kind = "field",
                        coverage = cov_fail, targets = tg), "Tegula")
  expect_identical(r3$status, "evaluated_0_reference_unknown")
})

# --- 11. index hopping ----------------------------------------------------------------------------------------------

test_that("hop flags on 2 of 3 detections give k = 3 raw and k_after_hop_removal = 1", {
  x <- .td_eight()
  hop <- x$detections
  hop$validity_flag <- "valid"
  hop$validity_flag[hop$replicate_id %in% c("R2", "R3")] <- "invalid_index_hop"
  res <- .td_run(x$consensus, x$detections, posterior_df = x$posterior_df, replicate_kind = "field", hop_flags = hop,
                 targets = data.frame(taxon_name = "Pisaster ochraceus"))
  r <- .td_row(res, "Pisaster ochraceus")
  expect_equal(r$k_detected, 3L)
  expect_equal(r$k_after_hop_removal, 1L)
  # twin: "questionable" is not removed
  hop$validity_flag[hop$replicate_id %in% c("R2", "R3")] <- "questionable_index_hop"
  expect_equal(.td_row(.td_run(x$consensus, x$detections, posterior_df = x$posterior_df, replicate_kind = "field",
                               hop_flags = hop, targets = data.frame(taxon_name = "Pisaster ochraceus")),
                       "Pisaster ochraceus")$k_after_hop_removal, 3L)
  # without hop_flags: NA, and a message (not a warning) naming flag_hopped_detections()
  expect_message(r0 <- TaxaAssign::summarize_target_detections(x$consensus, x$detections, posterior_df = x$posterior_df,
                   replicate_kind = "field", targets = data.frame(taxon_name = "Pisaster ochraceus")),
                 "flag_hopped_detections")
  expect_true(is.na(.td_row(r0, "Pisaster ochraceus")$k_after_hop_removal))
})

# --- 12. nested targets and conservation ----------------------------------------------------------------------------

test_that("with nested genus and species targets, molecules are conserved at each target rank", {
  pd <- rbind(.td_post("o1", "Mytilus californianus"), .td_post("o2", "Mytilus trossulus"), .td_post("o3", "Pisaster ochraceus"),
              .td_post("o4", "Pisaster giganteus"))
  cons <- rbind(.td_cons("o1", "Mytilus californianus", "species", "specific_candidate"),
                .td_cons("o2", "Mytilus trossulus", "species", "specific_candidate"),
                .td_cons("o3", "Pisaster ochraceus", "species", "specific_candidate"),
                .td_cons("o4", NA_character_, NA_character_))
  det <- .td_det(c("o1", "o2", "o3", "o4"), "R1", count = c(10, 5, 7, 3))
  res <- .td_run(cons, det, posterior_df = pd, replicate_kind = "field",
                 targets = data.frame(taxon_name = c("Mytilus", "Mytilus californianus"), rank = c("genus", "species")))
  expect_equal(.td_row(res, "Mytilus")$molecules, 15)
  expect_equal(.td_row(res, "Mytilus californianus")$molecules, 10)
  cs <- attr(res, "conservation")
  expect_setequal(cs$target_rank, c("genus", "species"))
  expect_equal(cs$molecules_on_target[cs$target_rank == "genus"], 15)
  expect_equal(cs$molecules_on_target[cs$target_rank == "species"], 10)
  expect_equal(cs$molecules_uncalled, c(3, 3))
  expect_equal(cs$molecules_on_target + cs$molecules_off_target + cs$molecules_uncalled, cs$molecules_total)
  expect_equal(unique(cs$molecules_total), 25)
})

# --- arguments, notes and the real consensus ------------------------------------------------------------------------

test_that("the lineage source is required, and replicate_kind is required with replicates", {
  x <- .td_eight()
  expect_error(TaxaAssign::summarize_target_detections(x$consensus, x$detections, replicate_kind = "field"),
               "posterior_df.*registry")
  expect_error(suppressMessages(TaxaAssign::summarize_target_detections(x$consensus, x$detections, posterior_df = x$posterior_df)),
               "replicate_kind")
  expect_error(suppressMessages(TaxaAssign::summarize_target_detections(x$consensus, x$detections, posterior_df = x$posterior_df,
                                                                        replicate_kind = "biological")), "replicate_kind")
})

test_that("technical replicates are labelled as repeatability, and the output has the documented columns", {
  x <- .td_eight()
  res <- .td_run(x$consensus, x$detections, posterior_df = x$posterior_df, replicate_kind = "technical",
                 targets = data.frame(taxon_name = "Pisaster ochraceus"))
  expect_identical(names(res), c("group_id", "target_taxon", "target_rank", "in_target_list", "status", "support_kind",
                                 "k_detected", "k_clade", "k_after_hop_removal", "n_evaluated", "n_not_evaluated",
                                 "replicate_kind", "molecules", "molecules_by_replicate", "finest_rank_reached",
                                 "max_consensus_posterior", "scope_rank", "scope_n_named", "has_reference", "count_col",
                                 "note"))
  expect_true(all(res$replicate_kind == "technical"))
  expect_true(any(grepl("repeatab", attr(res, "notes"))))
  # off-target calls are rows with in_target_list FALSE, at the rank reached
  off <- res[!res$in_target_list, , drop = FALSE]
  expect_identical(off$target_taxon, "Mytilus californianus")
  expect_equal(off$k_detected, 5L)
  # without targets: off-target rows only
  expect_message(nt <- TaxaAssign::summarize_target_detections(x$consensus, x$detections, posterior_df = x$posterior_df,
                                                               replicate_kind = "technical"), "targets")
  expect_false(any(nt$in_target_list))
  expect_setequal(nt$target_taxon, c("Pisaster ochraceus", "Mytilus californianus"))
})

.td_gadus <- function(species_col) {
  pd <- data.frame(observation_id = c("S1", "S1", "S1", "S2", "S2"),
                   taxon_name = c("Gadus morhua", "Gadus chalcogrammus", "Gadus", "Gadus morhua", "Gadus chalcogrammus"),
                   taxon_name_rank = c("species", "species", "genus", "species", "species"),
                   hypothesis_type = "specific_candidate", genus = "Gadus", family = "Gadidae",
                   posterior_mean = c(0.95, 0.04, 0.01, 0.5, 0.5), posterior_point_est = c(0.95, 0.04, 0.01, 0.5, 0.5),
                   stringsAsFactors = FALSE)
  if (species_col) pd$species <- ifelse(pd$taxon_name_rank == "species", pd$taxon_name, NA_character_)
  cons <- suppressMessages(suppressWarnings(posterior_consensus(pd, cumulative_threshold = 0.9, min_posterior = 0.05)))
  det <- data.frame(observation_id = c("S1", "S2"), group_id = "G", replicate_id = c("A", "B"), count = c(4, 6))
  list(cons = cons, res = .td_run(cons, det, posterior_df = pd, replicate_kind = "field",
                                  targets = data.frame(taxon_name = c("Gadus morhua", "Gadus chalcogrammus"))))
}

test_that("it reads posterior_consensus() output: a species call is a detection", {
  x <- .td_gadus(species_col = TRUE)
  expect_identical(x$cons$consensus_rank[x$cons$observation_id == "S1"], "species")
  expect_identical(.td_row(x$res, "Gadus morhua", "G")$status, "detected")
  expect_equal(.td_row(x$res, "Gadus morhua", "G")$k_detected, 1L)
  expect_identical(.td_row(x$res, "Gadus chalcogrammus", "G")$status, "clade_support_only")
})

test_that("it reads posterior_consensus() output: with no species column the call is genus, so clade support only", {
  # twin of the test above: the same posteriors without a species column put no species rank in the rank system, so
  # posterior_consensus() calls S1 at genus, and no species target may read as detected
  x <- .td_gadus(species_col = FALSE)
  expect_identical(x$cons$consensus_rank[x$cons$observation_id == "S1"], "genus")
  for (sp in c("Gadus morhua", "Gadus chalcogrammus")) {
    expect_identical(.td_row(x$res, sp, "G")$status, "clade_support_only")
    expect_equal(.td_row(x$res, sp, "G")$k_detected, 0L)
  }
})

test_that("with a registry, a target listed under a synonym is detected by its accepted taxon's call", {
  .rg_skip()
  reg <- .rg_registry()
  pd <- data.frame(observation_id = "o1", taxon_name = "Hypsurus caryi", taxon_name_rank = "species",
                   hypothesis_type = "specific_candidate", genus = "Hypsurus", family = "Embiotocidae",
                   posterior_point_est = 1, stringsAsFactors = FALSE)
  cons <- .td_cons("o1", "Hypsurus caryi", "species", "specific_candidate")
  det <- .td_det("o1", "R1")
  tg <- data.frame(taxon_name = "Embiotoca caryi")
  r <- .td_row(.td_run(cons, det, registry = reg, replicate_kind = "field", targets = tg), "Embiotoca caryi")
  expect_identical(r$status, "detected")
  # twin: by name alone (no registry) the synonym's genus differs, so the call does not support it
  r0 <- .td_row(.td_run(cons, det, posterior_df = pd, replicate_kind = "field", targets = tg), "Embiotoca caryi")
  expect_equal(r0$k_detected, 0L)
})

test_that("a call on a named row of any unreferenced_* type is elimination support, with its scope", {
  # twin of the unreferenced_species case: family-, order- and class-scope named rows are the same kind of evidence
  # (the name comes from the scope's records), only over a wider clade, which scope_rank reports
  for (ty in c("unreferenced_genus", "unreferenced_family", "unreferenced_order", "unreferenced_class")) {
    sr <- sub("unreferenced_", "", ty)
    scope <- c(genus = "Pisaster", family = "Asteriidae", order = "Forcipulatida", class = "Asteroidea")[[sr]]
    pd <- .td_post("o1", "Pisaster brevispinus", type = ty)
    cons <- .td_cons("o1", "Pisaster brevispinus", "species", ty, scope, sr, 1L)
    r <- .td_row(.td_run(cons, .td_det("o1", "R1"), posterior_df = pd, replicate_kind = "field",
                         targets = data.frame(taxon_name = "Pisaster brevispinus")), "Pisaster brevispinus")
    expect_identical(r$status, "detected", info = ty)
    expect_identical(r$support_kind, "elimination", info = ty)
    expect_identical(r$scope_rank, sr, info = ty)
  }
})

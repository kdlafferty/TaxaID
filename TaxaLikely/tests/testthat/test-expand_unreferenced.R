# ---- expand_unreferenced_hypotheses -----------------------------------------
# Moved from TaxaAssign (Session 150) along with the function itself.

# Fixture: H1 specific_candidate is Atherinops (different genus from H2 = Fundulus),
# so H2 expansion fires normally. Tests that verify suppression use separate fixtures.
.make_expand_lik <- function() {
  data.frame(
    observation_id = "ESV_001",
    taxon_name = c("Atherinops affinis", "Fundulus", "Fundulidae"),
    taxon_name_rank = c("species", "genus", "family"),
    hypothesis_type = c(
      "specific_candidate",
      "unreferenced_species", "unreferenced_genus"
    ),
    score_likelihood = c(0.95, 0.31, 0.04),
    score_likelihood_mean = c(0.95, 0.31, 0.04),
    score_likelihood_sd = c(0, 0, 0),
    stringsAsFactors = FALSE
  )
}

.make_unref_df <- function() {
  data.frame(
    species = c("Fundulus parvipinnis", "Fundulus zebrinus", "Lucania parva"),
    genus = c("Fundulus", "Fundulus", "Lucania"),
    family = c("Fundulidae", "Fundulidae", "Fundulidae"),
    stringsAsFactors = FALSE
  )
}

test_that("expand_unreferenced_hypotheses: named H2 species added next to the generic row", {
  out <- expand_unreferenced_hypotheses(.make_expand_lik(), .make_unref_df())
  h2 <- out[out$hypothesis_type == "unreferenced_species" & out$taxon_name_rank == "species", ]
  expect_equal(
    sort(h2$taxon_name),
    sort(c("Fundulus parvipinnis", "Fundulus zebrinus"))
  )
  expect_true(all(h2$taxon_name_rank == "species"))
  expect_true(all(h2$score_likelihood == 0.31))
  # the generic row stays: it stands for unrecorded unreferenced congeners
  gen <- out[out$taxon_name == "Fundulus", ]
  expect_equal(nrow(gen), 1L)
  expect_equal(gen$taxon_name_rank, "genus")
  expect_equal(gen$score_likelihood, 0.31)
})

test_that("expand_unreferenced_hypotheses: no species is ever named from the family ring; it is withheld", {
  out <- suppressMessages(expand_unreferenced_hypotheses(.make_expand_lik(), .make_unref_df()))
  h3 <- out[out$hypothesis_type == "unreferenced_genus" & out$taxon_name_rank == "species", ]
  expect_equal(nrow(h3), 0L)
  expect_false("Lucania parva" %in% out$taxon_name)
  # the generic family row stays
  expect_equal(sum(out$taxon_name == "Fundulidae" & out$taxon_name_rank == "family"), 1L)
  w <- attr(out, "unreferenced_withheld")
  expect_equal(nrow(w), 1L)
  expect_equal(w$taxon_name, "Lucania parva")
  expect_equal(w$genus, "Lucania")
  expect_equal(w$family, "Fundulidae")
  expect_equal(w$observation_id, "ESV_001")
  # Lucania has no reference anywhere in this table and no ring of its own
  expect_equal(w$reason, "no_own_genus_ring")
})

test_that("expand_unreferenced_hypotheses: H3 excludes species from H2 genus", {
  unref_extra <- rbind(
    .make_unref_df(),
    data.frame(
      species = "Fundulus nottatus", genus = "Fundulus",
      family = "Fundulidae", stringsAsFactors = FALSE
    )
  )
  out <- expand_unreferenced_hypotheses(.make_expand_lik(), unref_extra)
  h3 <- out[out$hypothesis_type == "unreferenced_genus", ]
  expect_false("Fundulus nottatus" %in% h3$taxon_name)
  expect_true("Fundulus nottatus" %in%
    out$taxon_name[out$hypothesis_type == "unreferenced_species"])
  # named from its own ring, so it is not withheld either
  expect_false("Fundulus nottatus" %in% attr(out, "unreferenced_withheld")$taxon_name)
})

test_that("expand_unreferenced_hypotheses: H1 rows passed through unchanged", {
  out <- expand_unreferenced_hypotheses(.make_expand_lik(), .make_unref_df())
  h1 <- out[out$hypothesis_type == "specific_candidate", ]
  expect_equal(h1$taxon_name, "Atherinops affinis")
  expect_equal(h1$score_likelihood, 0.95)
})

test_that("expand_unreferenced_hypotheses: generic H2 kept when no named congener exists", {
  unref_no_fundulus <- data.frame(
    species = "Lucania parva", genus = "Lucania", family = "Fundulidae",
    stringsAsFactors = FALSE
  )
  out <- expand_unreferenced_hypotheses(.make_expand_lik(), unref_no_fundulus)
  h2 <- out[out$hypothesis_type == "unreferenced_species", ]
  # "no recorded unreferenced congener" is not "no unreferenced congener"
  expect_equal(h2$taxon_name, "Fundulus")
  expect_equal(h2$taxon_name_rank, "genus")
})

test_that("expand_unreferenced_hypotheses: generic H3 kept when no named confamilial exists", {
  unref_other_family <- data.frame(
    species = "Cottus bairdii", genus = "Cottus", family = "Cottidae",
    stringsAsFactors = FALSE
  )
  out <- expand_unreferenced_hypotheses(.make_expand_lik(), unref_other_family)
  h3 <- out[out$hypothesis_type == "unreferenced_genus", ]
  expect_equal(h3$taxon_name, "Fundulidae")
})

test_that("expand_unreferenced_hypotheses: empty unreferenced_df keeps the generic rows", {
  empty <- data.frame(
    species = character(), genus = character(),
    family = character(), stringsAsFactors = FALSE
  )
  out <- suppressMessages(expand_unreferenced_hypotheses(.make_expand_lik(), empty))
  # The rows are returned unchanged; since 29 Dec (SPEC_unref_similarity r2 2.4) an
  # empty unreferenced_df also attaches a 0-row unreferenced_unreachable table.
  un <- attr(out, "unreferenced_unreachable")
  expect_s3_class(un, "data.frame")
  expect_equal(nrow(un), 0L)
  attr(out, "unreferenced_unreachable") <- NULL
  expect_equal(out, .make_expand_lik())
})

test_that("expand_unreferenced_hypotheses: non-data-frame inputs error", {
  expect_error(
    expand_unreferenced_hypotheses(list(), .make_unref_df()),
    "must be a data frame"
  )
  expect_error(
    expand_unreferenced_hypotheses(.make_expand_lik(), list()),
    "must be a data frame"
  )
})

test_that("expand_unreferenced_hypotheses: missing required columns error", {
  expect_error(
    expand_unreferenced_hypotheses(data.frame(x = 1), .make_unref_df()),
    "missing required columns"
  )
  expect_error(
    expand_unreferenced_hypotheses(.make_expand_lik(), data.frame(species = "A b")),
    "missing required columns"
  )
})

test_that("expand_unreferenced_hypotheses: works across multiple observation_ids", {
  lik2 <- dplyr::bind_rows(
    .make_expand_lik(),
    dplyr::mutate(.make_expand_lik(), observation_id = "ESV_002")
  )
  out <- expand_unreferenced_hypotheses(lik2, .make_unref_df())
  expect_equal(dplyr::n_distinct(out$observation_id), 2L)
  for (sid in c("ESV_001", "ESV_002")) {
    h2 <- out[out$observation_id == sid & out$hypothesis_type == "unreferenced_species", ]
    expect_equal(nrow(h2), 3L) # 2 named congeners + the generic row
    expect_equal(sum(h2$taxon_name_rank == "genus"), 1L)
  }
})

# ---- H1-coverage suppression (species-level) --------------------------------

test_that("expand_unreferenced_hypotheses: H2 suppresses only exact H1 species, not full genus", {
  # H1 = Fundulus heteroclitus; parvipinnis and zebrinus are different species --
  # species-level suppression allows them to expand as H2 candidates.
  lik_fundulus_h1 <- data.frame(
    observation_id = "ESV_001",
    taxon_name = c("Fundulus heteroclitus", "Fundulus", "Fundulidae"),
    taxon_name_rank = c("species", "genus", "family"),
    hypothesis_type = c(
      "specific_candidate",
      "unreferenced_species", "unreferenced_genus"
    ),
    score_likelihood = c(0.95, 0.31, 0.04),
    score_likelihood_mean = c(0.95, 0.31, 0.04),
    score_likelihood_sd = c(0, 0, 0),
    stringsAsFactors = FALSE
  )
  out <- expand_unreferenced_hypotheses(lik_fundulus_h1, .make_unref_df())
  h2 <- out[out$hypothesis_type == "unreferenced_species" & out$taxon_name_rank == "species", ]
  # parvipinnis and zebrinus are NOT heteroclitus -- they should expand as H2
  expect_equal(sort(h2$taxon_name), sort(c("Fundulus parvipinnis", "Fundulus zebrinus")))
  # H1 must still be present
  expect_true("Fundulus heteroclitus" %in% out$taxon_name)
  # H1 species should not appear in H2
  expect_false("Fundulus heteroclitus" %in% h2$taxon_name)
})

test_that("expand_unreferenced_hypotheses: neither a referenced nor an unreferenced genus is named from the family ring", {
  # H1 is Lucania goodei (species-rank), so genus Lucania HAS references for
  # this marker and they were compared with the read: Lucania parva is
  # withheld as genus_referenced_unmatched. Fundulus has no candidate anywhere
  # in this table and no ring of its own (the only H2 ring is Atherinops): its
  # species are withheld as no_own_genus_ring, no longer copied from the family
  # ring.
  lik_lucania_h1 <- data.frame(
    observation_id = "ESV_001",
    taxon_name = c("Lucania goodei", "Atherinops", "Fundulidae"),
    taxon_name_rank = c("species", "genus", "family"),
    hypothesis_type = c(
      "specific_candidate",
      "unreferenced_species", "unreferenced_genus"
    ),
    score_likelihood = c(0.95, 0.31, 0.04),
    score_likelihood_mean = c(0.95, 0.31, 0.04),
    score_likelihood_sd = c(0, 0, 0),
    stringsAsFactors = FALSE
  )
  out <- suppressMessages(expand_unreferenced_hypotheses(lik_lucania_h1, .make_unref_df()))
  h3 <- out[out$hypothesis_type == "unreferenced_genus", ]
  expect_equal(h3$taxon_name, "Fundulidae") # the generic row only
  expect_equal(h3$taxon_name_rank, "family")
  w <- attr(out, "unreferenced_withheld")
  expect_true(is.data.frame(w))
  expect_identical(w$taxon_name, c("Fundulus parvipinnis", "Fundulus zebrinus", "Lucania parva"))
  expect_identical(w$reason, c("no_own_genus_ring", "no_own_genus_ring", "genus_referenced_unmatched"))
  expect_identical(w$observation_id, rep("ESV_001", 3L))
  # the generic family ring itself is kept
  expect_true("Fundulidae" %in% out$taxon_name[out$taxon_name_rank == "family"])
  expect_false(any(grepl("Fundulus|Lucania parva", out$taxon_name)))
})

test_that("expand_unreferenced_hypotheses: H2 expands congeners even when one species is H1", {
  # H1 covers Fundulus heteroclitus but not parvipinnis/zebrinus -- H2 should expand both.
  lik_fundulus_h1 <- data.frame(
    observation_id = "ESV_001",
    taxon_name = c("Fundulus heteroclitus", "Fundulus", "Fundulidae"),
    taxon_name_rank = c("species", "genus", "family"),
    hypothesis_type = c(
      "specific_candidate",
      "unreferenced_species", "unreferenced_genus"
    ),
    score_likelihood = c(0.95, 0.31, 0.04),
    score_likelihood_mean = c(0.95, 0.31, 0.04),
    score_likelihood_sd = c(0, 0, 0),
    stringsAsFactors = FALSE
  )
  out <- expand_unreferenced_hypotheses(lik_fundulus_h1, .make_unref_df())
  h2 <- out[out$hypothesis_type == "unreferenced_species" & out$taxon_name_rank == "species", ]
  h3 <- out[out$hypothesis_type == "unreferenced_genus" & out$taxon_name_rank == "species", ]
  # H2 expands parvipinnis and zebrinus (not heteroclitus)
  expect_equal(sort(h2$taxon_name), sort(c("Fundulus parvipinnis", "Fundulus zebrinus")))
  # Lucania has no ring of its own: not named from the family ring, withheld
  expect_equal(nrow(h3), 0L)
  expect_false("Lucania parva" %in% out$taxon_name)
  w <- attr(out, "unreferenced_withheld")
  expect_equal(w$taxon_name, "Lucania parva")
  expect_equal(w$reason, "no_own_genus_ring")
  # H3 should not duplicate H2 genus species
  expect_false(any(grepl("Fundulus", c(h3$taxon_name, w$taxon_name))))
})

test_that("expand_unreferenced_hypotheses: species-level suppression -- H1 lima does not block H2 parvipinnis", {
  # Mugu ASV_354 scenario: F. lima appears as H1 (BLAST matched long mitogenome sequences).
  # F. parvipinnis is unreferenced (no short 12S barcodes in NCBI). Old genus-level
  # suppression blocked parvipinnis; species-level suppression allows it through as H2.
  lik_lima_h1 <- data.frame(
    observation_id = "ASV_354",
    taxon_name = c("Fundulus lima", "Fundulus", "Fundulidae"),
    taxon_name_rank = c("species", "genus", "family"),
    hypothesis_type = c(
      "specific_candidate",
      "unreferenced_species", "unreferenced_genus"
    ),
    score_likelihood = c(0.02, 0.31, 0.04),
    score_likelihood_mean = c(0.02, 0.31, 0.04),
    score_likelihood_sd = c(0, 0, 0),
    stringsAsFactors = FALSE
  )
  unref_parv <- data.frame(
    species = "Fundulus parvipinnis",
    genus = "Fundulus",
    family = "Fundulidae",
    stringsAsFactors = FALSE
  )
  out <- expand_unreferenced_hypotheses(lik_lima_h1, unref_parv)
  h2 <- out[out$hypothesis_type == "unreferenced_species", ]
  # parvipinnis is NOT lima -- should appear as H2
  expect_true("Fundulus parvipinnis" %in% h2$taxon_name)
  # lima should not appear in H2 (it's already H1)
  expect_false("Fundulus lima" %in% h2$taxon_name)
})

test_that("expand_unreferenced_hypotheses: score_likelihood_cov/evidence/h2_delta_source copied through to expanded H2/H3 rows", {
  lik <- .make_expand_lik()
  lik$score_likelihood_cov <- c(0.95, 0.28, 0.03)
  lik$score_likelihood_evidence <- c(0.95, 0.30, 0.04)
  lik$h2_delta_source <- c(NA, "genus_specific", "global_fallback")
  out <- expand_unreferenced_hypotheses(lik, .make_unref_df())

  h2 <- out[out$hypothesis_type == "unreferenced_species", ]
  expect_true(all(h2$score_likelihood_cov == 0.28))
  expect_true(all(h2$score_likelihood_evidence == 0.30))
  expect_true(all(h2$h2_delta_source == "genus_specific"))

  h3 <- out[out$hypothesis_type == "unreferenced_genus", ]
  # only the generic family row remains: no species is named from a family ring
  expect_equal(h3$taxon_name, "Fundulidae")
  expect_true(all(h3$score_likelihood_cov == 0.03))
  expect_true(all(h3$score_likelihood_evidence == 0.04))
  expect_true(all(h3$h2_delta_source == "global_fallback"))

  h1 <- out[out$hypothesis_type == "specific_candidate", ]
  expect_true(is.na(h1$h2_delta_source))
})

test_that("expand_unreferenced_hypotheses: constraint_applied (a genuinely row-specific extra column) stays NA on expanded rows", {
  lik <- .make_expand_lik()
  lik$constraint_applied <- c("none", "none", "none")
  out <- expand_unreferenced_hypotheses(lik, .make_unref_df())
  h2 <- out[out$hypothesis_type == "unreferenced_species" & out$taxon_name_rank == "species", ]
  expect_true(all(is.na(h2$constraint_applied)))
  # the kept generic row is an input row and keeps its own value
  expect_equal(out$constraint_applied[out$taxon_name == "Fundulus"], "none")
})

test_that("expand_unreferenced_hypotheses: genus-rank H1 still suppresses all H2 in that genus", {
  # When H1 is genus-rank (species couldn't be resolved), the entire genus is suppressed.
  lik_genus_h1 <- data.frame(
    observation_id = "ESV_001",
    taxon_name = c("Fundulus", "Fundulus", "Fundulidae"),
    taxon_name_rank = c("genus", "genus", "family"),
    hypothesis_type = c(
      "specific_candidate",
      "unreferenced_species", "unreferenced_genus"
    ),
    score_likelihood = c(0.95, 0.31, 0.04),
    score_likelihood_mean = c(0.95, 0.31, 0.04),
    score_likelihood_sd = c(0, 0, 0),
    stringsAsFactors = FALSE
  )
  out <- expand_unreferenced_hypotheses(lik_genus_h1, .make_unref_df())
  h2 <- out[out$hypothesis_type == "unreferenced_species", ]
  # Genus-rank H1 suppresses all Fundulus H2 expansion
  expect_equal(nrow(h2), 0L)
})

# ---- observation_id-scoped unreferenced_df (Session 159 extension) ---------
# Lets restore_suppressed_candidates(check_regional_overlap = TRUE) inject a
# GLOBALLY-referenced species (would never appear via audit_barcode_coverage())
# that is nonetheless rejected for one specific query's region -- it should
# compete as a named H2 hypothesis only for that one observation_id.

test_that("expand_unreferenced_hypotheses: observation_id-scoped row expands only for that observation", {
  lik2 <- dplyr::bind_rows(
    .make_expand_lik(),
    dplyr::mutate(.make_expand_lik(), observation_id = "ESV_002")
  )
  unref_scoped <- rbind(
    .make_unref_df(),
    data.frame(
      species = "Fundulus parvipinnis_REGIONAL", genus = "Fundulus",
      family = "Fundulidae", stringsAsFactors = FALSE
    )
  )
  unref_scoped$observation_id <- NA_character_
  unref_scoped$observation_id[unref_scoped$species == "Fundulus parvipinnis_REGIONAL"] <- "ESV_001"

  out <- expand_unreferenced_hypotheses(lik2, unref_scoped)
  h2_e1 <- out[out$observation_id == "ESV_001" & out$hypothesis_type == "unreferenced_species", ]
  h2_e2 <- out[out$observation_id == "ESV_002" & out$hypothesis_type == "unreferenced_species", ]

  expect_true("Fundulus parvipinnis_REGIONAL" %in% h2_e1$taxon_name)
  expect_false("Fundulus parvipinnis_REGIONAL" %in% h2_e2$taxon_name)
  # Global rows (NA observation_id) still expand for both, as before.
  expect_true(all(c("Fundulus parvipinnis", "Fundulus zebrinus") %in% h2_e1$taxon_name))
  expect_true(all(c("Fundulus parvipinnis", "Fundulus zebrinus") %in% h2_e2$taxon_name))
})

test_that("expand_unreferenced_hypotheses: absent observation_id column behaves identically to a column of all NA", {
  out_absent <- expand_unreferenced_hypotheses(.make_expand_lik(), .make_unref_df())
  unref_na <- .make_unref_df()
  unref_na$observation_id <- NA_character_
  out_na <- expand_unreferenced_hypotheses(.make_expand_lik(), unref_na)

  h2_absent <- out_absent[out_absent$hypothesis_type == "unreferenced_species", ]
  h2_na <- out_na[out_na$hypothesis_type == "unreferenced_species", ]
  expect_equal(sort(h2_absent$taxon_name), sort(h2_na$taxon_name))
})

test_that("expand_unreferenced_hypotheses: observation_id-scoped row for a species already H1 elsewhere does not leak into that other observation's suppression logic", {
  # ESV_001: F. lima is H1. ESV_002: F. lima is H1 too, but the regionally-
  # rejected species is scoped to ESV_001 only -- it must not appear at all
  # for ESV_002, regardless of ESV_002's own H1 species-level suppression.
  lik_lima <- data.frame(
    observation_id = c(
      "ESV_001", "ESV_001", "ESV_001",
      "ESV_002", "ESV_002", "ESV_002"
    ),
    taxon_name = c(
      "Fundulus lima", "Fundulus", "Fundulidae",
      "Fundulus lima", "Fundulus", "Fundulidae"
    ),
    taxon_name_rank = c(
      "species", "genus", "family",
      "species", "genus", "family"
    ),
    hypothesis_type = c(
      "specific_candidate", "unreferenced_species", "unreferenced_genus",
      "specific_candidate", "unreferenced_species", "unreferenced_genus"
    ),
    score_likelihood = c(0.02, 0.31, 0.04, 0.02, 0.31, 0.04),
    score_likelihood_mean = c(0.02, 0.31, 0.04, 0.02, 0.31, 0.04),
    score_likelihood_sd = c(0, 0, 0, 0, 0, 0),
    stringsAsFactors = FALSE
  )
  unref_scoped <- data.frame(
    species = "Fundulus parvipinnis", genus = "Fundulus", family = "Fundulidae",
    observation_id = "ESV_001",
    stringsAsFactors = FALSE
  )
  out <- expand_unreferenced_hypotheses(lik_lima, unref_scoped)
  h2_e1 <- out[out$observation_id == "ESV_001" & out$hypothesis_type == "unreferenced_species", ]
  h2_e2 <- out[out$observation_id == "ESV_002" & out$hypothesis_type == "unreferenced_species", ]
  expect_true("Fundulus parvipinnis" %in% h2_e1$taxon_name)
  # ESV_002 gets no named row; only its own generic row
  expect_equal(h2_e2$taxon_name, "Fundulus")
  expect_equal(h2_e2$taxon_name_rank, "genus")
})

test_that("expand_unreferenced_hypotheses: a genus-rank H1 still suppresses the generic H2 row", {
  lik <- data.frame(
    observation_id = "ESV_001",
    taxon_name = c("Fundulus", "Fundulus", "Fundulidae"),
    taxon_name_rank = c("genus", "genus", "family"),
    hypothesis_type = c("specific_candidate", "unreferenced_species", "unreferenced_genus"),
    score_likelihood = c(0.9, 0.31, 0.04), score_likelihood_mean = c(0.9, 0.31, 0.04),
    score_likelihood_sd = 0, stringsAsFactors = FALSE
  )
  out <- suppressMessages(expand_unreferenced_hypotheses(lik, .make_unref_df()))
  expect_equal(sum(out$hypothesis_type == "unreferenced_species"), 0L)
  expect_true("Fundulidae" %in% out$taxon_name)
})

# ---- several genus rings / several family rings per observation -------------

.make_expand_lik_multi <- function() {
  data.frame(
    observation_id = "ESV_001",
    taxon_name = c(
      "Hypsoblennius sordidus", "Parablennius sanguinolentus", "Gobiesox maeandricus",
      "Hypsoblennius", "Parablennius", "Blenniidae", "Gobiesocidae"
    ),
    taxon_name_rank = c("species", "species", "species", "genus", "genus", "family", "family"),
    hypothesis_type = c(
      "specific_candidate", "specific_candidate", "specific_candidate",
      "unreferenced_species", "unreferenced_species",
      "unreferenced_genus", "unreferenced_genus"
    ),
    score_likelihood = c(1, 0.9, 0.5, 0.3, 0.2, 0.04, 0.02),
    score_likelihood_mean = c(1, 0.9, 0.5, 0.3, 0.2, 0.04, 0.02),
    score_likelihood_sd = 0,
    stringsAsFactors = FALSE
  )
}

test_that("expand: two genus rings copy each onto its own genus; family rings name nothing", {
  unref <- data.frame(
    species = c(
      "Hypsoblennius hentz", "Parablennius incognitus", # genus rings
      "Hypsoblennius_x_other", # not used
      "Entomacrodus new", # genus with no reference, Blenniidae -> withheld, no own ring
      "Gobiesox other", # referenced genus (candidate) but no ring? has ring? no: Gobiesox
      "Scartichthys viridis" # Blenniidae, genus without reference
    ),
    genus = c("Hypsoblennius", "Parablennius", "Hypsoblennius", "Entomacrodus", "Gobiesox", "Scartichthys"),
    family = c("Blenniidae", "Blenniidae", "Blenniidae", "Blenniidae", "Gobiesocidae", "Blenniidae"),
    stringsAsFactors = FALSE
  )
  lik <- .make_expand_lik_multi()
  out <- suppressMessages(expand_unreferenced_hypotheses(lik, unref))
  sp <- out[out$taxon_name_rank == "species" & out$hypothesis_type == "unreferenced_species", ]
  expect_equal(sp$score_likelihood[sp$taxon_name == "Hypsoblennius hentz"], 0.3)
  expect_equal(sp$score_likelihood[sp$taxon_name == "Parablennius incognitus"], 0.2)
  fam <- out[out$taxon_name_rank == "species" & out$hypothesis_type == "unreferenced_genus", ]
  # no species is named from a family ring, referenced genus or not
  expect_equal(nrow(fam), 0L)
  expect_false(any(c("Entomacrodus new", "Scartichthys viridis", "Gobiesox other") %in% out$taxon_name))
  # genera with no reference for the marker have no ring of their own; a
  # referenced genus (Gobiesox has a candidate, but no ring was built here)
  # was compared with the read and did not match
  w <- attr(out, "unreferenced_withheld")
  expect_equal(w$taxon_name, c("Entomacrodus new", "Scartichthys viridis", "Gobiesox other"))
  expect_equal(w$reason, c("no_own_genus_ring", "no_own_genus_ring", "genus_referenced_unmatched"))
  expect_equal(names(w), c("observation_id", "taxon_name", "genus", "family", "reason"))
  # all four generic rings kept
  expect_equal(sum(out$taxon_name_rank %in% c("genus", "family") &
    out$hypothesis_type != "specific_candidate"), 4L)
})

# ---- hypotheses this function does not model must survive --------------------
# Only H2 and H3 are rebuilt here; any other hypothesis has to reach
# compute_posterior() untouched, or it silently stops competing.
#
# The fixture's "unreferenced_family" row is a realistic CALLER-SUPPLIED one: a
# trained model's order ring carries exactly that hypothesis_type (train.R
# builds it as paste0("unreferenced_", child_rk)), and such rows reach this
# function from evaluate_likelihoods(), not from unreferenced_candidates().
.make_expand_lik_h4 <- function() {
  data.frame(
    observation_id = "ESV_001",
    taxon_name = c("Atherinops affinis", "Fundulus", "Fundulidae", NA_character_),
    taxon_name_rank = c("species", "genus", "family", NA_character_),
    hypothesis_type = c(
      "specific_candidate",
      "unreferenced_species", "unreferenced_genus", "unreferenced_family"
    ),
    score_likelihood = c(0.95, 0.31, 0.04, 0.01),
    score_likelihood_mean = c(0.95, 0.31, 0.04, 0.01),
    score_likelihood_sd = c(0, 0, 0, 0),
    stringsAsFactors = FALSE
  )
}

test_that("expand_unreferenced_hypotheses: unreferenced_family rows pass through", {
  lik <- .make_expand_lik_h4()
  out <- suppressMessages(expand_unreferenced_hypotheses(lik, .make_unref_df()))
  h4 <- out[out$hypothesis_type == "unreferenced_family", ]
  expect_equal(nrow(h4), 1L)
  # passed through, not rebuilt: the likelihood columns are the input's own
  expect_equal(h4$score_likelihood, 0.01)
  expect_equal(h4$score_likelihood_mean, 0.01)
  expect_true(is.na(h4$taxon_name))
})

test_that("expand_unreferenced_hypotheses: the family catch-all is not a no-op", {
  # Without the pass-through, dropping the row leaves the output identical with
  # and without it, so the hypothesis silently never competes.
  unref <- .make_unref_df()
  with_h4 <- suppressMessages(expand_unreferenced_hypotheses(.make_expand_lik_h4(), unref))
  without_h4 <- suppressMessages(expand_unreferenced_hypotheses(.make_expand_lik(), unref))
  expect_equal(nrow(with_h4), nrow(without_h4) + 1L)
  expect_true("unreferenced_family" %in% with_h4$hypothesis_type)
  expect_false("unreferenced_family" %in% without_h4$hypothesis_type)
  # every row the H4-free call produced is still there
  expect_equal(
    sort(without_h4$hypothesis_type),
    sort(with_h4$hypothesis_type[with_h4$hypothesis_type != "unreferenced_family"])
  )
})

test_that("expand_unreferenced_hypotheses: an empty unreferenced_df keeps the catch-all", {
  lik <- .make_expand_lik_h4()
  empty <- .make_unref_df()[0, , drop = FALSE]
  out <- suppressMessages(expand_unreferenced_hypotheses(lik, empty))
  expect_equal(nrow(out), nrow(lik))
  expect_true("unreferenced_family" %in% out$hypothesis_type)
})

# Conditional habitat prompt + parser (SPEC_habitat_tree_v1.1 step 4, §2, §4.1 ii/iv). New args LAST:
# build_habitat_prompt(..., habitat_tree = NULL, parent = NULL, r_min = 0.10); parse_hierarchical_habitat_response(..., parent_rating = NULL).
# With a tree and no parent: the LEVEL-1 prompt (the tree's level-1 nodes + Other_weight + habitat_best_guess). With a parent P: the
# CONDITIONAL prompt -- "Given that the species occurs in <P: definition>, distribute its use WITHIN <P> across <children>; weights sum
# to 1" -- naming only P's children, with no Other_weight. The parser turns conditional weights into ABSOLUTE ones (x r(P) per taxon).
# Without a tree, the rendered flat prompts are BYTE-IDENTICAL to the pre-change code (fixtures/habitat_prompt_flat_pin.rds, recorded
# at 7f2aa04b): the flat cache token stays as it is, so no existing habitat cache is orphaned. Offline; no LLM.
.taxa <- c("Sebastes mystinus", "Atherinops affinis", "Gila orcuttii")

test_that("tree, no parent: the level-1 prompt asks for the 4 realms (+ Other_weight, as flat prompts do), with their definitions, and no deeper node", {
  p <- build_habitat_prompt(.taxa, habitat_tree = default_habitat_tree)
  expect_identical(p$habitat_cols, c("marine", "estuarine", "freshwater", "terrestrial"))   # as a flat prompt: Other_weight is asked for, not a habitat column
  txt <- paste(unlist(p$prompts), collapse = "\n")
  expect_match(txt, "Other_weight", fixed = TRUE)
  for (d in default_habitat_tree$definition[default_habitat_tree$level == 1L]) expect_match(txt, d, fixed = TRUE)
  expect_false(grepl("marine.shallow", txt, fixed = TRUE)); expect_false(grepl("Forest", txt, fixed = TRUE))
  expect_match(txt, "habitat_best_guess", fixed = TRUE)
  expect_null(p$parent); expect_identical(p$r_min, 0.10); expect_s3_class(p$habitat_tree, "habitat_tree")
})

test_that("tree + parent: the CONDITIONAL prompt names only the parent's children, says 'Given that', and has no Other_weight", {
  p <- build_habitat_prompt(.taxa, habitat_tree = default_habitat_tree, parent = "marine.shallow")
  expect_identical(p$habitat_cols, c("marine.shallow.hard", "marine.shallow.soft", "marine.shallow.water"))
  txt <- paste(unlist(p$prompts), collapse = "\n")
  expect_match(txt, "Given that", fixed = TRUE)
  expect_match(txt, default_habitat_tree$definition[default_habitat_tree$node_id == "marine.shallow"], fixed = TRUE)
  for (k in p$habitat_cols) expect_match(txt, k, fixed = TRUE)
  expect_false(grepl("Other_weight", txt, fixed = TRUE)); expect_false(grepl("habitat_best_guess", txt, fixed = TRUE))
  expect_false(grepl("marine.deep", txt, fixed = TRUE)); expect_false(grepl("freshwater", txt, fixed = TRUE))   # no sibling/other branch
  expect_identical(p$parent, "marine.shallow")
})

test_that("argument checks: parent not in the tree, a tip as parent, r_min outside [0, 1), parent without a tree", {
  expect_error(build_habitat_prompt(.taxa, habitat_tree = default_habitat_tree, parent = "marine.reef"), "marine.reef")
  expect_error(build_habitat_prompt(.taxa, habitat_tree = default_habitat_tree, parent = "freshwater.lotic"), "tip|no children")
  expect_error(build_habitat_prompt(.taxa, habitat_tree = default_habitat_tree, r_min = 1), "r_min")
  expect_error(build_habitat_prompt(.taxa, habitat_tree = default_habitat_tree, r_min = -0.1), "r_min")
  expect_error(build_habitat_prompt(.taxa, parent = "marine"), "habitat_tree")
  expect_identical(utils::tail(names(formals(build_habitat_prompt)), 3L), c("habitat_tree", "parent", "r_min"))
})

test_that("FLAT PIN: without a tree the rendered prompts are byte-identical to the pre-change code (3 schemes)", {
  pin <- readRDS(testthat::test_path("fixtures", "habitat_prompt_flat_pin.rds"))
  sch <- list(default = NULL,
              mugu = data.frame(l1_name = c("Deepwater", "Coastal-Marine-Estuary-Stream", "Coastal-Stream", "Lake", "Terrestrial", "Pelagic"),
                                parts = c(NA, "Coastal marine|Estuary|Stream", "Stream", NA, NA, NA), stringsAsFactors = FALSE),
              gl = data.frame(l1_name = c("Lentic", "Lotic"), stringsAsFactors = FALSE))
  for (nm in names(sch)) {
    p <- suppressMessages(build_habitat_prompt(.taxa, habitat_scheme = sch[[nm]]))
    expect_identical(unname(unlist(p$prompts)), pin[[nm]]$prompts, info = nm)
    expect_identical(p$habitat_cols, pin[[nm]]$habitat_cols, info = nm)
  }
})

test_that("parser, conditional: absolute = conditional x parent rating per taxon; Other_weight 0; children sum to the parent", {
  p <- build_habitat_prompt(.taxa, habitat_tree = default_habitat_tree, parent = "marine.shallow")
  raw <- paste("taxon_name,marine.shallow.hard,marine.shallow.soft,marine.shallow.water",
               "Sebastes mystinus,0.8,0.1,0.1", "Atherinops affinis,0.1,0.3,0.6", "Gila orcuttii,0.4,0.3,0.3", sep = "\n")
  r <- c("Sebastes mystinus" = 0.9, "Atherinops affinis" = 0.5, "Gila orcuttii" = 0.2)
  out <- parse_hierarchical_habitat_response(raw, taxon_list = .taxa, habitat_scheme = p, parent_rating = r)
  m <- match(.taxa, out$taxon_name)
  expect_equal(out[["marine.shallow.hard"]][m], c(0.72, 0.05, 0.08))
  expect_equal(out[["marine.shallow.water"]][m], c(0.09, 0.30, 0.06))
  expect_equal(unname(rowSums(out[m, p$habitat_cols])), unname(r))   # rowSums carries the row names
  expect_true(all(out$Other_weight %in% 0))
  expect_identical(utils::tail(names(formals(parse_hierarchical_habitat_response)), 2L), c("parent_rating", "match_variants"))   # + match_variants (omissions, 12-18)
})

test_that("parser, conditional: a missing child column -> 0 with a warning; an off-sum row warns; parent_rating required and complete", {
  p <- build_habitat_prompt(.taxa, habitat_tree = default_habitat_tree, parent = "marine.shallow")
  r <- c("Sebastes mystinus" = 0.9, "Atherinops affinis" = 0.5, "Gila orcuttii" = 0.2)
  raw <- paste("taxon_name,marine.shallow.hard,marine.shallow.soft",
               "Sebastes mystinus,0.8,0.2", "Atherinops affinis,0.4,0.6", "Gila orcuttii,0.5,0.5", sep = "\n")
  expect_warning(out <- parse_hierarchical_habitat_response(raw, taxon_list = .taxa, habitat_scheme = p, parent_rating = r), "water")
  expect_true(all(out[["marine.shallow.water"]] %in% 0))
  raw2 <- paste("taxon_name,marine.shallow.hard,marine.shallow.soft,marine.shallow.water",
                "Sebastes mystinus,0.4,0.1,0.1", "Atherinops affinis,0.1,0.3,0.6", "Gila orcuttii,0.4,0.3,0.3", sep = "\n")
  expect_warning(parse_hierarchical_habitat_response(raw2, taxon_list = .taxa, habitat_scheme = p, parent_rating = r), "summing|sum")
  expect_error(parse_hierarchical_habitat_response(raw2, taxon_list = .taxa, habitat_scheme = p), "parent_rating")
  expect_error(parse_hierarchical_habitat_response(raw2, taxon_list = .taxa, habitat_scheme = p, parent_rating = r[1:2]), "Gila orcuttii")
})

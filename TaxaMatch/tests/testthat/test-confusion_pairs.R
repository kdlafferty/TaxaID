# The confusion_pairs store (SPEC_unref_similarity r3 section 4, decision 1; S4 input) and the
# confusion_summary() report (r3 section 2, decision 4). Offline; files go to tempdir().

.cp_cols <- c("taxon_a", "taxon_b", "direction", "source", "data_type", "n_items",
              "share", "decided_at", "decided_by", "note")

test_that("as_confusion_pairs(): S4's two-column input is filled with the schema's defaults", {
  p <- as_confusion_pairs(data.frame(taxon_a = "Milesia virginiensis", taxon_b = "Vespula maculifrons"))
  expect_identical(names(p), .cp_cols)
  expect_identical(p$direction, "both")
  expect_identical(p$source, "user")
  expect_true(is.na(p$data_type))
  expect_identical(class(p$n_items), "integer")
  q <- as_confusion_pairs(data.frame(taxon_a = "A b", taxon_b = "C d"), source = "review_human", data_type = "acoustic")
  expect_identical(c(q$source, q$data_type), c("review_human", "acoustic"))
})

test_that("as_confusion_pairs(): every guard can fail (planted rows)", {
  expect_error(as_confusion_pairs(data.frame(taxon_a = "A b")), "missing required column")
  expect_error(as_confusion_pairs(data.frame(taxon_a = "A b", taxon_b = " a B ")), "self-pair")
  expect_error(as_confusion_pairs(data.frame(taxon_a = "A b", taxon_b = "")), "missing taxon_a or taxon_b")
  expect_error(as_confusion_pairs(data.frame(taxon_a = "A b", taxon_b = "C d", direction = "up")), "direction")
  expect_error(as_confusion_pairs(data.frame(taxon_a = "A b", taxon_b = "C d", source = "oracle")), "source")
  expect_error(as_confusion_pairs(data.frame(taxon_a = "A b", taxon_b = "C d", data_type = "video")), "data_type")
  expect_error(as_confusion_pairs("A b"), "must be a data frame")
  expect_message(d <- as_confusion_pairs(data.frame(taxon_a = c("A b", "A b"), taxon_b = c("C d", "C d"))), "1 duplicate")
  expect_equal(nrow(d), 1L)
  # an LLM row and a human row for the same pair are BOTH kept
  both <- as_confusion_pairs(data.frame(taxon_a = "A b", taxon_b = "C d", source = c("review_llm", "review_human")))
  expect_equal(nrow(both), 2L)
})

test_that("as_confusion_pairs(): EMPTY input gives an empty table with the schema", {
  e <- as_confusion_pairs(data.frame(taxon_a = character(0), taxon_b = character(0)))
  expect_equal(nrow(e), 0L)
  expect_identical(names(e), .cp_cols)
})

test_that("write_confusion_pairs() / read_confusion_pairs(): .rds and .csv round trips, appending", {
  for (ext in c("rds", "csv")) {
    f <- file.path(tempfile("cp_"), paste0("store.", ext))
    expect_message(e <- read_confusion_pairs(f), "no store")
    expect_equal(nrow(e), 0L)
    write_confusion_pairs(data.frame(taxon_a = "A b", taxon_b = "C d"), f)
    write_confusion_pairs(data.frame(taxon_a = "E f", taxon_b = "G h", direction = "a_to_b",
                                     source = "measured", data_type = "image", n_items = 5L, share = 5.5 / 6), f)
    write_confusion_pairs(data.frame(taxon_a = "A b", taxon_b = "C d"), f) # an exact duplicate
    got <- suppressMessages(read_confusion_pairs(f))
    expect_equal(nrow(got), 2L)
    expect_identical(got$source, c("user", "measured"))
    expect_identical(got$n_items, c(NA_integer_, 5L))
    expect_equal(got$share[2], 5.5 / 6)
    # append = FALSE replaces
    write_confusion_pairs(data.frame(taxon_a = "X y", taxon_b = "Z w"), f, append = FALSE)
    expect_identical(suppressMessages(read_confusion_pairs(f))$taxon_a, "X y")
  }
})

test_that("confusion_pairs_from_review(): only systematic_confusion verdicts are written, as a_to_b pairs", {
  rv <- data.frame(
    accession = c("img_y_5", "img_q_1", "img_q_2"),
    listed_taxon = c("Syrphus alpha", "Bombus terrestris", "Turdus merula"),
    best_disagreeing_taxon = c("Vespula alpha", "Bombus lucorum", NA),
    accession_likely_explanation = c("systematic_confusion", "genuine_mislabel", "systematic_confusion"),
    stringsAsFactors = FALSE
  )
  p <- confusion_pairs_from_review(rv, source = "review_human", data_type = "image", decided_by = "KL")
  expect_equal(nrow(p), 1L)
  expect_identical(c(p$taxon_a, p$taxon_b, p$direction, p$source, p$data_type, p$decided_by),
                   c("Syrphus alpha", "Vespula alpha", "a_to_b", "review_human", "image", "KL"))
  expect_false(is.na(p$decided_at))
  # EMPTY: no such verdict, an empty store-shaped table
  e <- confusion_pairs_from_review(rv[2, ], data_type = "image")
  expect_equal(nrow(e), 0L)
  expect_identical(names(e), .cp_cols)
  expect_error(confusion_pairs_from_review(rv[, 1:2], data_type = "image"), "missing column")
})

# ---- confusion_summary() ------------------------------------------------------------------------

.cs_eval <- function() {
  data.frame(
    accession = c("A1", "A2", "A3", "A4", "B1"),
    listed_taxon = c("Xus alpha", "Xus alpha", "Xus alpha", "Xus alpha", "Yus beta"),
    params_key = "k1", stringsAsFactors = FALSE
  )
}
.cs_pairs <- function() {
  data.frame(
    id_x = c("A1", "A1", "A2", "A2", "A3", "A3", "A4", "B1", "B1", "A1"),
    id_y = c("H1", "H2", "H3", "H4", "H5", "H6", "H7", "H8", "H9", "H10"),
    p_match = c(0.99, 0.97, 0.98, 0.96, 0.995, 0.94, 0.99, 0.99, 0.9, 0.5),
    pair_finest_common_rank = c("class", "species", "class", "species", "class", "species", "species", "species", "class", "phylum"),
    species_y = c("Zus gamma", "Xus alpha", "Zus gamma", "Xus alpha", "Zus gamma", "Xus alpha", "Xus alpha", "Yus beta", "Xus alpha", "Wus delta"),
    params_key = c(rep("k1", 9), "k0"),
    stringsAsFactors = FALSE
  )
}

test_that("confusion_summary(): systematic (3 of 4 X references hit Z) vs one-off, Jeffreys share, best identity", {
  s <- confusion_summary(.cs_eval(), pair_table = .cs_pairs())
  xz <- s[s$species_x == "Xus alpha" & s$species_y == "Zus gamma", ]
  expect_identical(xz$n_accessions_x, 4L)
  expect_identical(xz$n_accessions_hitting, 3L)
  expect_equal(xz$share, 3.5 / 5)
  expect_equal(xz$best_pident, 99.5)
  expect_identical(xz$finest_common_rank, "class")
  yx <- s[s$species_x == "Yus beta" & s$species_y == "Xus alpha", ]
  expect_identical(yx$n_accessions_hitting, 1L)
  # conspecific hits are not pairs; a vote under another params_key is not counted
  expect_false(any(s$species_x == s$species_y))
  expect_false("Wus delta" %in% s$species_y)
  # the most systematic pair first
  expect_identical(s$species_y[1], "Zus gamma")
})

test_that("confusion_summary(): top_n is the vote window", {
  s1 <- confusion_summary(.cs_eval(), pair_table = .cs_pairs(), top_n = 1L)
  # A3's top hit is Z (0.995); A1's and A2's top hits are Z too; A4's is X; so Z is hit by 3 at top_n = 1
  expect_identical(s1$n_accessions_hitting[s1$species_y == "Zus gamma"], 3L)
  # B1's top hit is conspecific: no Y -> X pair within the window
  expect_false(any(s1$species_x == "Yus beta"))
})

test_that("confusion_summary(): EMPTY votes give an empty table, and the inputs are checked", {
  expect_message(e <- confusion_summary(.cs_eval(), pair_table = .cs_pairs()[0, ]), "empty summary")
  expect_equal(nrow(e), 0L)
  expect_identical(names(e), c("species_x", "species_y", "n_accessions_x", "n_accessions_hitting",
                               "share", "best_pident", "finest_common_rank"))
  expect_error(confusion_summary(.cs_eval()), "cache_dir")
  expect_error(confusion_summary(.cs_eval(), pair_table = .cs_pairs()[, 1:3]), "missing required columns")
  expect_error(confusion_summary(data.frame(x = 1), pair_table = .cs_pairs()), "evaluate_reference_accessions")
})

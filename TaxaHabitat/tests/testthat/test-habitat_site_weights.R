# Tests for habitat_site_weights() (T6) and apply_habitat_overrides() (B-i),
# spec_2b_tier2_production v6b. Written BEFORE the code: every test fails on
# the unchanged package.

.SP <- c("Estuary/lagoon", "Coastal stream")
.lk <- function() {
  lk <- data.frame(
    taxon_name = c("T1", "T2", "T3", "T4", "T5", "T8", "T9"),
    `Estuary/lagoon` = c(0.6, 0, NA, 0.03, 0.5, 0.4, 0.02),
    `Coastal stream` = c(0.2, 0, NA, 0, NA, 0, 0),
    `Rocky reef` = c(0.2, 0.9, NA, 0.97, 0.5, 0.6, 0.98),
    Other_weight = c(0, 0.1, NA, 0, 0, 0, 0),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  attr(lk, "habitat_cols") <- c("Estuary/lagoon", "Coastal stream", "Rocky reef", "Other_weight")
  lk
}
# T6 and T7 have no lookup row; T7 and T9 have no in-stratum record.
.occ <- function() {
  data.frame(
    taxon_name = c("T1", "T1", "T2", "T3", "T4", "T5", "T6", "T8", "T7", "T1"),
    main_habitat = c(rep("Estuary", 8), "Marine", "Marine"),
    stringsAsFactors = FALSE
  )
}

test_that("T6: w = max(p_site, f), f = min(0.05, smallest positive p_site in the lookup)", {
  w <- suppressMessages(habitat_site_weights(.occ(), .lk(), .SP, "Estuary"))
  expect_identical(length(w), nrow(.occ()))
  expect_equal(attr(w, "f"), 0.02) # T9's 0.02: the whole lookup, not only occurring taxa
  by_tx <- stats::setNames(as.numeric(w), .occ()$taxon_name)
  expect_equal(unname(by_tx[.occ()$taxon_name == "T1"]), rep(0.8, 3)) # every record of a taxon, in stratum or not
  expect_equal(unname(by_tx["T2"]), 0.02) # a 0 score is lifted to the floor
  expect_equal(unname(by_tx["T4"]), 0.03) # above the floor, kept
  expect_equal(unname(by_tx["T8"]), 0.4)
})

test_that("T6: a blank row, a partly blank row and an absent taxon take the median of scored in-stratum taxa", {
  w <- suppressMessages(habitat_site_weights(.occ(), .lk(), .SP, "Estuary"))
  # scored taxa with an in-stratum record: T1 0.8, T2 0, T4 0.03, T8 0.4 -> median 0.215
  expect_equal(attr(w, "median"), 0.215)
  by_tx <- stats::setNames(as.numeric(w), .occ()$taxon_name)
  expect_equal(unname(by_tx[c("T3", "T5", "T6", "T7")]), rep(0.215, 4))
  expect_setequal(attr(w, "taxa_no_score"), c("T3", "T5", "T6", "T7"))
  tab <- attr(w, "table")
  expect_true(all(c("taxon_name", "p_site", "weight", "rule") %in% names(tab)))
  expect_identical(tab$rule[tab$taxon_name == "T2"], "floor")
  expect_identical(tab$rule[tab$taxon_name == "T6"], "missing_median")
})

test_that("T6: missing = 'one' and an explicit floor", {
  w1 <- suppressMessages(habitat_site_weights(.occ(), .lk(), .SP, "Estuary", missing = "one"))
  by_tx <- stats::setNames(as.numeric(w1), .occ()$taxon_name)
  expect_equal(unname(by_tx[c("T3", "T5", "T6", "T7")]), rep(1, 4))
  wf <- suppressMessages(habitat_site_weights(.occ(), .lk(), .SP, "Estuary", floor = 0.1))
  expect_equal(attr(wf, "f"), 0.1)
  by_tx <- stats::setNames(as.numeric(wf), .occ()$taxon_name)
  expect_equal(unname(by_tx[c("T2", "T4")]), c(0.1, 0.1))
})

test_that("habitat_site_weights() argument checks", {
  expect_error(habitat_site_weights(.occ(), .lk(), c("Estuary/lagoon", "Nope"), "Estuary"), "Nope")
  expect_error(habitat_site_weights(.occ(), .lk(), .SP, "Estuary", floor = 2), "floor")
  bad <- .lk(); bad$taxon_name[2] <- "T1"
  expect_error(habitat_site_weights(.occ(), bad, .SP, "Estuary"), "duplicate")
})

# ---- apply_habitat_overrides ------------------------------------------------
.ov <- function(taxon, part, weight) {
  data.frame(taxon_name = taxon, part = part, weight = weight, reason = "test", decided_by = "analyst",
             date = "2026-12-02", stringsAsFactors = FALSE)
}
.parts <- function(lk, tx) unlist(lk[lk$taxon_name == tx, attr(.lk(), "habitat_cols")])

test_that("listed parts take the override; unlisted parts and Other_weight rescale to fill the remainder", {
  out <- suppressMessages(apply_habitat_overrides(.lk(), .ov("T1", "Estuary/lagoon", 0.05)))
  p <- .parts(out, "T1")
  expect_equal(p[["Estuary/lagoon"]], 0.05)
  # unlisted 0.2 / 0.2 / 0 rescaled to fill 0.95
  expect_equal(unname(p[c("Coastal stream", "Rocky reef", "Other_weight")]), c(0.475, 0.475, 0))
  expect_equal(sum(p), 1)
  # other taxa untouched (compared column by column: the returned lookup also carries the override log)
  cols <- function(d) { l <- as.list(d); attributes(l) <- list(names = names(l)); l } # values only; attributes checked apart
  expect_identical(cols(out[out$taxon_name != "T1", ]), cols(.lk()[.lk()$taxon_name != "T1", ]))
  expect_identical(attr(out, "habitat_cols"), attr(.lk(), "habitat_cols"))
})

test_that("zero-remainder rule: unlisted parts summing to 0 send the remainder to Other_weight", {
  lk <- .lk(); lk[lk$taxon_name == "T1", attr(lk, "habitat_cols")] <- list(1, 0, 0, 0)
  out <- suppressMessages(apply_habitat_overrides(lk, .ov("T1", "Estuary/lagoon", 0.3)))
  p <- .parts(out, "T1")
  expect_equal(unname(p[c("Estuary/lagoon", "Coastal stream", "Rocky reef", "Other_weight")]), c(0.3, 0, 0, 0.7))
})

test_that("several rows for one taxon; the log keeps old and new weights", {
  ov <- .ov(c("T5", "T5"), c("Estuary/lagoon", "Rocky reef"), c(0.05, 0.85))
  out <- suppressMessages(apply_habitat_overrides(.lk(), ov))
  p <- .parts(out, "T5")
  expect_equal(unname(p[c("Estuary/lagoon", "Rocky reef")]), c(0.05, 0.85))
  expect_equal(sum(p, na.rm = TRUE), 1)
  lg <- attr(out, "overrides")
  expect_true(all(c("taxon_name", "part", "old_weight", "new_weight", "reason", "decided_by", "date") %in% names(lg)))
  expect_equal(lg$old_weight[lg$part == "Estuary/lagoon"], 0.5)
  expect_equal(lg$new_weight[lg$part == "Estuary/lagoon"], 0.05)
  expect_message(apply_habitat_overrides(.lk(), ov), "T5")
})

test_that("compounds are re-derived from the parts with the package's rule; habitat_breadth is recomputed", {
  lk <- .lk()
  lk$Inshore <- pmin(1, rowSums(cbind(lk$`Estuary/lagoon`, lk$`Coastal stream`), na.rm = TRUE))
  lk$habitat_breadth <- 0
  attr(lk, "habitat_cols") <- c("Estuary/lagoon", "Coastal stream", "Rocky reef", "Inshore", "Other_weight")
  cmp <- list(Inshore = c("Estuary/lagoon", "Coastal stream"))
  out <- suppressMessages(apply_habitat_overrides(lk, .ov("T1", "Estuary/lagoon", 0.05), compounds = cmp))
  i <- out$taxon_name == "T1"
  expect_equal(out$Inshore[i], 0.05 + 0.475)
  # breadth over the scheme columns except Other_weight, as build_habitat_lookup() derives it
  v <- unlist(out[i, c("Estuary/lagoon", "Coastal stream", "Rocky reef", "Inshore")])
  expect_equal(out$habitat_breadth[i], 1 / sum((v / sum(v))^2))
  # a compound is not an overridable part
  expect_error(suppressMessages(apply_habitat_overrides(lk, .ov("T1", "Inshore", 0.5), compounds = cmp)), "Inshore")
})

test_that("stops: listed weights over 1, unknown taxon, unknown part, missing columns, no part columns", {
  expect_error(apply_habitat_overrides(.lk(), .ov(c("T1", "T1"), c("Estuary/lagoon", "Rocky reef"), c(0.6, 0.5))), "T1")
  expect_error(apply_habitat_overrides(.lk(), .ov("Tx", "Estuary/lagoon", 0.1)), "Tx")
  expect_error(apply_habitat_overrides(.lk(), .ov("T1", "Sandy", 0.1)), "Sandy")
  expect_error(apply_habitat_overrides(.lk(), .ov("T1", "Estuary/lagoon", 0.1)[, 1:3]), "reason")
  lk <- .lk(); attr(lk, "habitat_cols") <- NULL
  expect_error(apply_habitat_overrides(lk, .ov("T1", "Estuary/lagoon", 0.1)), "part_cols")
  # ... which part_cols supplies
  out <- suppressMessages(apply_habitat_overrides(lk, .ov("T1", "Estuary/lagoon", 0.1),
                                                  part_cols = c("Estuary/lagoon", "Coastal stream", "Rocky reef", "Other_weight")))
  expect_equal(out$`Estuary/lagoon`[out$taxon_name == "T1"], 0.1)
})

test_that("no overrides: the lookup comes back identical()", {
  expect_identical(apply_habitat_overrides(.lk(), NULL), .lk())
  expect_identical(apply_habitat_overrides(.lk(), .ov("T1", "Estuary/lagoon", 0.1)[0, ]), .lk())
})

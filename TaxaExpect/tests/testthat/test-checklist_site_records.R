# Tests for checklist_site_records() (spec_2b_tier2_production v6b, section C):
# a site checklist enters the kernel as PRESENCE AT THE SITE -- k site records
# per taxon, k = distinct independent source codes, excluded codes dropped,
# genus entries split 1/n over the genus's species in the local prior pool.
# Written BEFORE the code: every test fails on the unchanged package.

.key <- c("<integer>" = "published reference", S = "seining", V = "visual", M = "molecular detection")
.pool <- data.frame(
  taxon_name = c("Leptocottus armatus", "Gillichthys mirabilis", "Luciogobius sp1", "Luciogobius sp2", "Atherinops affinis"),
  genus = c("Leptocottus", "Gillichthys", "Luciogobius", "Luciogobius", "Atherinops"),
  stringsAsFactors = FALSE
)
.ck <- function(taxon, rank, mugu, calleguas) {
  data.frame(taxon_name = taxon, rank = rank, `Mugu Lagoon` = mugu, Calleguas = calleguas,
             check.names = FALSE, stringsAsFactors = FALSE)
}
.csr <- function(ck, columns = c("Mugu Lagoon", "Calleguas"), ...) {
  suppressMessages(checklist_site_records(ck, columns = columns, code_key = .key, exclude_codes = "M",
                                          site_lat = 34.1, site_lon = -119.1, site_stratum = "Estuary",
                                          pool = .pool, ...))
}
.k <- function(r, tx) sum(r$site_weight[r$taxon_name == tx])

test_that("the cell parser: integers, S and V count; M is dropped; spaces and trailing commas are tolerated", {
  ck <- .ck(c("Leptocottus armatus", "Gillichthys mirabilis", "Atherinops affinis"), "species",
            c("2 ,8", "10,", "M,V"), c("", NA, ""))
  r <- .csr(ck)
  expect_equal(.k(r, "Leptocottus armatus"), 2)
  expect_equal(.k(r, "Gillichthys mirabilis"), 1)
  expect_equal(.k(r, "Atherinops affinis"), 1) # V counts, M does not
})

test_that("a stray piece STOPS the run and names the row", {
  expect_error(.csr(.ck("Leptocottus armatus", "species", "2;8", "")), "Leptocottus armatus")
  expect_error(.csr(.ck("Leptocottus armatus", "species", "2,x", "")), "Leptocottus armatus")
  expect_error(.csr(.ck("Leptocottus armatus", "species", "s", "")), "Leptocottus armatus") # case matters
  # without "<integer>" in the key, an integer is a stray piece too
  expect_error(suppressMessages(checklist_site_records(
    .ck("Leptocottus armatus", "species", "2", ""), columns = "Mugu Lagoon", code_key = c(S = "seining"),
    site_lat = 34.1, site_lon = -119.1, site_stratum = "Estuary", pool = .pool)), "Leptocottus armatus")
})

test_that("k = distinct codes over ALL the named columns; rows mapping to one name pool their codes", {
  ck <- .ck(c("Leptocottus armatus", "Leptocottus armatus"), "species", c("2,8", "9"), c("8,S", "2"))
  expect_equal(.k(.csr(ck), "Leptocottus armatus"), 4) # {2, 8, 9, S}
  expect_equal(.k(.csr(ck, columns = "Mugu Lagoon"), "Leptocottus armatus"), 3) # {2, 8, 9}
})

test_that("each site record sits AT the site, in the site stratum, one row per record", {
  r <- .csr(.ck("Leptocottus armatus", "species", "2,8,S", ""))
  expect_identical(nrow(r), 3L)
  expect_true(all(r$decimalLatitude == 34.1 & r$decimalLongitude == -119.1))
  expect_true(all(r$main_habitat == "Estuary"))
  expect_true(all(r$site_weight == 1))
  expect_true(all(r$checklist_entry == "Leptocottus armatus"))
})

test_that("an entry with no source left after the exclusion gets NO site record and is reported", {
  r <- .csr(.ck(c("Leptocottus armatus", "Gillichthys mirabilis"), "species", c("M", "2"), c("M", "")))
  expect_false("Leptocottus armatus" %in% r$taxon_name)
  rep <- attr(r, "report")
  expect_identical(rep$k[rep$checklist_entry == "Leptocottus armatus"], 0L)
  expect_match(rep$status[rep$checklist_entry == "Leptocottus armatus"], "no source")
})

test_that("G1: a genus entry's k records are split 1/n over the genus's pool species", {
  r <- .csr(.ck("Luciogobius", "genus", "2,8", ""))
  expect_setequal(unique(r$taxon_name), c("Luciogobius sp1", "Luciogobius sp2"))
  expect_true(all(r$site_weight == 0.5))
  expect_equal(.k(r, "Luciogobius sp1"), 1)
  expect_equal(.k(r, "Luciogobius sp2"), 1)
  expect_equal(sum(r$site_weight), 2) # the genus as a whole gains exactly k
  expect_true(all(r$checklist_entry == "Luciogobius"))
  rep <- attr(r, "report")
  expect_identical(rep$n_pool_species[rep$checklist_entry == "Luciogobius"], 2L)
})

test_that("a genus with no species in the pool, or another rank, is reported and dropped", {
  r <- .csr(.ck(c("Fundulus", "Gobiidae", "Leptocottus armatus"), c("genus", "family", "species"),
                c("2", "3", "4"), ""))
  expect_identical(unique(r$taxon_name), "Leptocottus armatus")
  rep <- attr(r, "report")
  expect_match(rep$status[rep$checklist_entry == "Fundulus"], "no species in the pool")
  expect_match(rep$status[rep$checklist_entry == "Gobiidae"], "rank")
})

test_that("no checklist: zero rows with the record columns, so binding it changes nothing", {
  r <- .csr(NULL)
  expect_identical(nrow(r), 0L)
  expect_true(all(c("taxon_name", "decimalLatitude", "decimalLongitude", "main_habitat", "site_weight") %in% names(r)))
})

test_that("the site records feed estimate_kernel_priors() through site_weight_col; a genus adds k in all", {
  set.seed(5)
  occ <- data.frame(
    taxon_name = sample(.pool$taxon_name, 200, TRUE),
    decimalLatitude = 34.1 + stats::runif(200, -1.5, 1.5), decimalLongitude = -119.1 + stats::runif(200, -1.5, 1.5),
    main_habitat = "Estuary", stringsAsFactors = FALSE
  )
  occ$site_weight <- 1
  r <- .csr(.ck(c("Luciogobius", "Leptocottus armatus"), c("genus", "species"), c("2,8,S", "2"), ""))
  both <- rbind(occ, r[, names(occ)])
  u <- estimate_kernel_priors(occ, 34.1, -119.1, "Estuary", lambda_km = 20, m = 1, site_weight_col = "site_weight")
  w <- estimate_kernel_priors(both, 34.1, -119.1, "Estuary", lambda_km = 20, m = 1, site_weight_col = "site_weight")
  expect_equal(w$params$n_records_stratum - u$params$n_records_stratum, 3 + 1)
  # every site record sits at distance 0 (kernel weight exactly 1), so W rises by exactly k in all
  expect_equal(w$W - u$W, 3 + 1, tolerance = 1e-9)
  # a listed taxon's theta rises RELATIVE to an unlisted one (its own theta need not: the denominator grows too)
  th <- function(f, tx) f$priors$theta_mean[f$priors$taxon_name == tx]
  for (tx in c("Luciogobius sp1", "Leptocottus armatus")) {
    expect_gt(th(w, tx) / th(w, "Gillichthys mirabilis"), th(u, tx) / th(u, "Gillichthys mirabilis"))
  }
})

test_that("argument checks", {
  ck <- .ck("Leptocottus armatus", "species", "2", "")
  expect_error(.csr(ck, columns = "Nope"), "columns")
  expect_error(suppressMessages(checklist_site_records(ck, columns = "Mugu Lagoon", code_key = .key,
    site_lat = 34.1, site_lon = -119.1, site_stratum = "Estuary", pool = .pool[, "taxon_name", drop = FALSE])), "genus")
})

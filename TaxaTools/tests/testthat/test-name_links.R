# SPEC name_links r1 (29 Dec 2026; Kevin "1y" 12-29, Fable review 12-29 adopted): one taxon name across the
# references, the occurrence pool and surveys. No test reaches the network. Every source is a supplied lookup
# (`lookups =`), and the parser tests read REAL answers saved 30 Dec 2026 (fixtures/name_links/: ChecklistBank COL XR
# search and dataset match, NCBI esearch; scrutinizer names removed, no e-mail addresses). The Littler fixture
# (littler_pairs.tsv) is the 12-28/29 link evidence (~/taxaid_specs/littler_names/col_test/sources_link_r1.tsv): one
# row per old/current pair with the NCBI taxid each name got (NA: none or ambiguous).

.nlf <- function(f) testthat::test_path("fixtures", "name_links", f)
.nlj <- function(f) jsonlite::fromJSON(.nlf(f), simplifyVector = FALSE)

# one answer row in the schema every lookup returns
.ans <- function(query, source, role, status = "accepted", accepted = query, id = NA, family = NA, author = "Auth.",
                 match_type = "exact", rank = NA, sector = NA, n_syn = NA, lineage = NA, found = TRUE,
                 accepted_rank = NA) {
  .nl_answer(query, source, role, "v1", found = found, match_type = match_type, status = status,
             usage_name = query, usage_author = author, rank = rank, taxon_id = id, accepted_name = accepted,
             accepted_author = author, accepted_rank = accepted_rank, family = family, lineage = lineage,
             sector = sector, n_synonyms = n_syn)
}
.rows <- function(...) do.call(rbind, list(...))
# a supplied lookup answering from a table; `log` (an environment) records the names it was asked
.lk <- function(tab, version = "v1", log = NULL) {
  f <- function(names) {
    if (!is.null(log)) assign("asked", c(get("asked", envir = log), names), envir = log)
    tab[tolower(tab$query) %in% tolower(names), , drop = FALSE]
  }
  attr(f, "version") <- version
  f
}
.links <- function(names, col = NULL, ref = NULL, worms = NULL, ..., reference_authority = "ncbi",
                   specialist_sources = taxaid_specialist_sources()) {
  lk <- list()
  if (!is.null(col)) lk$col <- if (is.function(col)) col else .lk(col)
  if (!is.null(ref)) lk$reference <- if (is.function(ref)) ref else .lk(ref)
  if (!is.null(worms)) lk$worms <- if (is.function(worms)) worms else .lk(worms)
  suppressMessages(taxaid_name_links(names, reference_authority = reference_authority,
                                     specialist_sources = specialist_sources, lookups = lk, offline = TRUE, ...))
}
.grp <- function(x, nm) x$names$group[match(tolower(nm), tolower(x$names$name))]
.same <- function(x, a, b) identical(.grp(x, a), .grp(x, b)) && !is.na(.grp(x, a))

# ---- parsers on real answers ------------------------------------------------------------------------------------

test_that("parser: COL XR search answers (real, 30 Dec): synonym -> accepted with id, sector and family", {
  a <- .nl_parse_col_search(.nlj("col_oceanodroma_leucorhoa.json"), "Oceanodroma leucorhoa", "COLtest")
  expect_identical(nrow(a), 1L)
  expect_identical(a$status, "synonym")
  expect_identical(a$accepted_name, "Hydrobates leucorhous")
  expect_identical(a$taxon_id, "D5KF8")
  expect_identical(a$sector, "2144")
  expect_identical(a$family, "Hydrobatidae")
  g <- .nl_parse_col_search(.nlj("col_apollonia_melanostoma.json"), "Apollonia melanostoma", "COLtest")
  expect_identical(g$status, "synonym")
  expect_identical(g$accepted_name, "Neogobius melanostomus")
  expect_identical(g$family, "Gobiidae")
  # a bare name: accepted with no author (the case that triggers a specialist lookup)
  s <- .nl_parse_col_search(.nlj("col_codium_simulans.json"), "Codium simulans", "COLtest")
  expect_identical(s$status, "accepted")
  expect_true(is.na(s$usage_author))
  expect_identical(s$sector, "2144")
})

test_that("parser: one name under two COL usages pointing at ONE taxon is two followable rows, not a homonym", {
  p <- .nl_parse_col_search(.nlj("col_pterocladia_capillacea.json"), "Pterocladia capillacea", "COLtest")
  expect_identical(nrow(p), 2L)
  expect_setequal(p$status, c("accepted", "synonym"))
  expect_identical(unique(p$taxon_id), "SJ474")
  # Pterocladiella capillacea is (30 Dec) a COL synonym of Pterocladia capillacea
  q <- .nl_parse_col_search(.nlj("col_pterocladiella_capillacea.json"), "Pterocladiella capillacea", "COLtest")
  expect_identical(q$accepted_name, "Pterocladia capillacea")
})

test_that("PLANTED: one name under usages of two taxa in two families is a homonym, and an empty search is 'not found'", {
  one <- function(id, fam, st = "accepted") list(
    usage = list(id = id, status = st, name = list(scientificName = "Aus bus", authorship = "X", rank = "species")),
    classification = list(list(rank = "family", name = fam)), sectorDatasetKey = 1L)
  h <- .nl_parse_col_search(list(result = list(one("A1", "Fucaceae"), one("B2", "Spongiidae"))), "Aus bus", "COLtest")
  expect_true(all(h$status == "homonym"))
  e <- .nl_parse_col_search(list(result = list()), "Aus bus", "COLtest")
  expect_false(e$found)
  expect_identical(nrow(e), 1L)
})

test_that("parser: ChecklistBank match (real Clements and iNat answers): synonym's accepted is the parent in its classification", {
  cl <- .nl_parse_clb_match(.nlj("clements_oceanodroma_leucorhoa.json"), "Oceanodroma leucorhoa", "clements", "reference", "Clements 2025")
  expect_identical(cl$status, "synonym")
  expect_identical(cl$match_type, "variant")
  expect_identical(cl$accepted_name, "Hydrobates leucorhous")
  expect_identical(cl$taxon_id, "lcspet")
  expect_identical(cl$family, "Hydrobatidae")
  i0 <- .nl_parse_clb_match(.nlj("inat_oceanodroma_leucorhoa.json"), "Oceanodroma leucorhoa", "inaturalist", "reference", "iNat")
  expect_false(i0$found)
  i1 <- .nl_parse_clb_match(.nlj("inat_hydrobates_leucorhous.json"), "Hydrobates leucorhous", "inaturalist", "reference", "iNat")
  expect_identical(i1$status, "accepted")
  expect_identical(i1$taxon_id, "https://www.inaturalist.org/taxa/1289622")
  expect_identical(i1$family, "Hydrobatidae")
  amb <- .nl_parse_clb_match(list(type = "ambiguous", usage = list(id = "x", name = "Aus", status = "accepted", rank = "genus")),
                             "Aus", "clb:1", "specialist", "v")
  expect_identical(amb$status, "homonym")
})

# ---- the rule: links, labels, groups ----------------------------------------------------------------------------

test_that("Codium simulans + C. cuneatum: linked by WoRMS synonymy; label is COL's accepted name WITH an author", {
  col <- .rows(.nl_parse_col_search(.nlj("col_codium_cuneatum.json"), "Codium cuneatum", "COLtest"),
               .nl_parse_col_search(.nlj("col_codium_simulans.json"), "Codium simulans", "COLtest"))
  worms <- .rows(.ans("Codium cuneatum", "worms", "specialist", "synonym", "Codium simulans", id = "211", family = "Codiaceae"),
                 .ans("Codium simulans", "worms", "specialist", "accepted", id = "211", family = "Codiaceae"))
  x <- .links(c("Codium cuneatum", "Codium simulans"), col = col, worms = worms)
  expect_true(.same(x, "Codium cuneatum", "Codium simulans"))
  g <- x$groups[x$groups$n_members == 2L, ]
  expect_identical(nrow(g), 1L)
  # coordinator 12-30: COL's accepted name is the label whether or not it has an author; COL accepts both here
  # (C. simulans as a bare name), and the answers point to C. simulans (WoRMS's current name)
  expect_identical(g$group, "Codium simulans")
  expect_identical(g$label_source, "COL")
  e <- x$edges[x$edges$followed, ]
  expect_identical(e$source, "worms")
  expect_true(all(!is.na(x$edges$source) & !is.na(x$edges$source_version)))
})

test_that("Littler: the old/current pairs are linked except reference conflicts and slash names; decided lumps link", {
  lp <- utils::read.delim(.nlf("littler_pairs.tsv"), colClasses = "character")
  expect_identical(nrow(lp), 42L)
  sp <- lp[lp$slash == "FALSE", ]
  nm <- unique(c(lp$old_name, lp$current_name))
  rk <- function(n) ifelse(grepl(" ", n), "species", NA)
  col <- do.call(rbind, lapply(nm, function(n) .ans(n, "col", "col", "accepted", rank = rk(n), sector = if (n %in% lp$old_name) "2144" else "1130", n_syn = 1L)))
  col$rank[col$query == "Microcladia"] <- "genus"
  col$rank[col$query == "Florideophyceae"] <- "class"
  col$rank[col$query == "Dictyotaceae"] <- "family"
  worms <- do.call(rbind, lapply(seq_len(nrow(sp)), function(i) .rows(
    .ans(sp$old_name[i], "worms", "specialist", "synonym", sp$current_name[i], rank = rk(sp$old_name[i])),
    .ans(sp$current_name[i], "worms", "specialist", "accepted", rank = "species"))))
  worms$rank[worms$query == "Microcladia"] <- "genus"
  worms <- worms[!duplicated(paste(worms$query, worms$accepted_name)), ]
  ids <- unique(rbind(data.frame(n = lp$old_name, id = lp$ncbi_old), data.frame(n = lp$current_name, id = lp$ncbi_current)))
  ids <- ids[ids$id != "NA" & !is.na(ids$id), ]
  ref <- do.call(rbind, lapply(seq_len(nrow(ids)), function(i) .ans(ids$n[i], "ncbi", "reference", "accepted", id = ids$id[i], rank = rk(ids$n[i]))))
  dec <- data.frame(name_a = c("Pelvetia fastigiata", "Cystoseira neglecta"), name_b = c("Silvetia compressa", "Stephanocystis neglecta"),
                    action = "lump", split = "even", reason = "Kevin 12-29: one taxon", stringsAsFactors = FALSE)
  x <- .links(nm, col = col, ref = ref, worms = worms, decisions = dec, max_group = 5L)
  linked <- vapply(seq_len(nrow(sp)), function(i) .same(x, sp$old_name[i], sp$current_name[i]), logical(1))
  expect_gte(sum(linked), 34L)
  conflict_pairs <- c("Ulva lobata", "Amphiroa zonata", "Ulva angusta", "Bangia fusco-purpurea")
  expect_false(any(linked[sp$old_name %in% conflict_pairs]))
  expect_true(all(linked[sp$old_name %in% c("Pelvetia fastigiata", "Cystoseira neglecta")]))
  # every other species pair links
  other <- !sp$old_name %in% c(conflict_pairs, "Pelvetia fastigiata", "Cystoseira neglecta", "Microcladia")
  expect_true(all(linked[other]))
  # the reference-authority conflicts are reported; the decided ones say so
  cf <- x$conflicts
  expect_true(all(c(conflict_pairs, "Pelvetia fastigiata", "Cystoseira neglecta") %in% c(cf$name_a, cf$name_b)))
  expect_identical(unique(cf$decided[cf$name_a %in% c("Pelvetia fastigiata", "Cystoseira neglecta") |
                                       cf$name_b %in% c("Pelvetia fastigiata", "Cystoseira neglecta")]), "lump")
  expect_true(all(is.na(cf$decided[cf$name_a %in% conflict_pairs | cf$name_b %in% conflict_pairs])))
  # the genus row (Microcladia -> a species) is not followed: rank differs
  mic <- x$edges[x$edges$from == "Microcladia", ]
  expect_false(any(mic$followed))
  expect_match(mic$reason, "rank")
  # the 2 slash rows are not linked
  expect_false(.same(x, "Florideophyceae", "Dictyotaceae"))
  expect_identical(x$names$k[match("Pelvetia fastigiata", x$names$name)], 2L)
})

test_that("COL-linked Littler names stay linked: verbatim names COL itself resolves as synonyms", {
  pairs <- data.frame(
    v = c("Axocielita originalis", "Plocamia karykina", "Ophlitaspongia pennata", "Leptoclathria asodes", "Plocamilla illgi",
          "Microciona microjoanna", "Mitra lowei", "Ophidocladus simpliciusculus"),
    c = c("Clathria originalis", "Antho karykina", "Clathria pennata", "Clathria asodes", "Antho illgi", "Clathria microjoanna",
          "Neotiara crenata", "Ophiocladus simpliciusculus"), stringsAsFactors = FALSE)
  col <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) .rows(
    .ans(pairs$v[i], "col", "col", "synonym", pairs$c[i], n_syn = 1L, sector = "1130"),
    .ans(pairs$c[i], "col", "col", "accepted", n_syn = 1L, sector = "1130"))))
  x <- .links(c(pairs$v, pairs$c), col = col)
  expect_true(all(vapply(seq_len(nrow(pairs)), function(i) .same(x, pairs$v[i], pairs$c[i]), logical(1))))
  expect_true(all(x$edges$source[x$edges$followed] == "col"))
})

test_that("subgenus in a name is not part of the binomial: 'Clathria (Thalysias) originalis' is Clathria originalis", {
  expect_identical(.nl_norm("Clathria (Thalysias)  originalis "), "Clathria originalis")
  expect_identical(.nl_norm("Codium cuneatum"), "Codium cuneatum")
})

test_that("Great Lakes fish (non-marine, NCBI + COL; real answers): round goby links, tubenose gobies stay apart", {
  ncbi_id <- function(f) unlist(.nlj(f)$esearchresult$idlist)
  col <- .rows(.nl_parse_col_search(.nlj("col_apollonia_melanostoma.json"), "Apollonia melanostoma", "COLtest"),
               .nl_parse_col_search(.nlj("col_neogobius_melanostomus.json"), "Neogobius melanostomus", "COLtest"),
               .nl_parse_col_search(.nlj("col_proterorhinus_semilunaris.json"), "Proterorhinus semilunaris", "COLtest"),
               .nl_parse_col_search(.nlj("col_proterorhinus_marmoratus.json"), "Proterorhinus marmoratus", "COLtest"))
  col$n_synonyms <- 1L
  ref <- .rows(.ans("Apollonia melanostoma", "ncbi", "reference", "synonym", "Neogobius melanostomus", id = ncbi_id("ncbi_apollonia_melanostoma.json")),
               .ans("Neogobius melanostomus", "ncbi", "reference", "accepted", id = ncbi_id("ncbi_neogobius_melanostomus.json")),
               .ans("Proterorhinus semilunaris", "ncbi", "reference", "accepted", id = ncbi_id("ncbi_proterorhinus_semilunaris.json")),
               .ans("Proterorhinus marmoratus", "ncbi", "reference", "accepted", id = ncbi_id("ncbi_proterorhinus_marmoratus.json")))
  expect_identical(ref$taxon_id[1:2], c("47308", "47308"))
  x <- .links(c("Apollonia melanostoma", "Neogobius melanostomus", "Proterorhinus semilunaris", "Proterorhinus marmoratus"),
              col = col, ref = ref, specialist_sources = taxaid_specialist_sources()[0, ])
  expect_true(.same(x, "Apollonia melanostoma", "Neogobius melanostomus"))
  expect_identical(.grp(x, "Apollonia melanostoma"), "Neogobius melanostomus")
  expect_false(.same(x, "Proterorhinus semilunaris", "Proterorhinus marmoratus"))
  expect_identical(nrow(x$conflicts), 0L)
  # the output carries the reference authority's name and id for every name
  expect_identical(x$names$reference_id[match("Apollonia melanostoma", x$names$name)], "47308")
  expect_identical(x$names$reference_name[match("Apollonia melanostoma", x$names$name)], "Neogobius melanostomus")
})

test_that("image case through iNat taxonomy (real answers): COL links the old name; the reference is iNat's, no NCBI call", {
  col <- .rows(.nl_parse_col_search(.nlj("col_oceanodroma_leucorhoa.json"), "Oceanodroma leucorhoa", "COLtest"),
               .nl_parse_col_search(.nlj("col_hydrobates_leucorhous.json"), "Hydrobates leucorhous", "COLtest"))
  col$n_synonyms <- 1L
  inat <- function(names) do.call(rbind, lapply(names, function(n) .nl_parse_clb_match(
    .nlj(paste0("inat_", gsub(" ", "_", tolower(n)), ".json")), n, "inaturalist", "reference", "iNat 2026-12-01")))
  attr(inat, "version") <- "iNat 2026-12-01"
  x <- .links(c("Oceanodroma leucorhoa", "Hydrobates leucorhous"), col = col, ref = inat, reference_authority = "inaturalist")
  expect_true(.same(x, "Oceanodroma leucorhoa", "Hydrobates leucorhous"))
  expect_identical(.grp(x, "Oceanodroma leucorhoa"), "Hydrobates leucorhous")
  expect_identical(x$names$reference_id[match("Hydrobates leucorhous", x$names$name)], "https://www.inaturalist.org/taxa/1289622")
  expect_false("ncbi" %in% x$report$sources$source)
  expect_true("inaturalist" %in% x$report$sources$source)
})

test_that("bird case through eBird/Clements (real answers): the reference authority's own synonymy links the pair", {
  clem <- function(names) do.call(rbind, lapply(names, function(n) .nl_parse_clb_match(
    .nlj(paste0("clements_", gsub(" ", "_", tolower(n)), ".json")), n, "clements", "reference", "Clements 2025")))
  attr(clem, "version") <- "Clements 2025"
  x <- .links(c("Oceanodroma leucorhoa", "Hydrobates leucorhous"), ref = clem, reference_authority = "clements",
              specialist_sources = taxaid_specialist_sources()[0, ])
  expect_true(.same(x, "Oceanodroma leucorhoa", "Hydrobates leucorhous"))
  expect_true(all(x$edges$source[x$edges$followed] == "clements"))
  expect_identical(x$names$reference_id[match("Oceanodroma leucorhoa", x$names$name)], "lcspet")
})

test_that("a user crosswalk is a reference authority: names sharing a taxon_id are one taxon, with no network", {
  cw <- data.frame(name = c("Aus bus", "Aus bus-old", "Cus dus"), taxon_id = c("t1", "t1", "t2"), stringsAsFactors = FALSE)
  x <- suppressMessages(taxaid_name_links(c("Aus bus", "Aus bus-old", "Cus dus"), reference_authority = "crosswalk",
                                          crosswalk = cw, specialist_sources = taxaid_specialist_sources()[0, ], offline = TRUE))
  expect_true(.same(x, "Aus bus", "Aus bus-old"))
  expect_false(.same(x, "Aus bus", "Cus dus"))
  expect_identical(x$names$reference_id[match("Aus bus-old", x$names$name)], "t1")
  # PLANTED: one name under two ids in the crosswalk stops
  bad <- rbind(cw, data.frame(name = "Aus bus", taxon_id = "t9"))
  expect_error(taxaid_name_links("Aus bus", reference_authority = "crosswalk", crosswalk = bad, offline = TRUE),
               class = "taxaid_name_links_bad_crosswalk")
  expect_error(taxaid_name_links("Aus bus", reference_authority = "crosswalk", offline = TRUE), "crosswalk")
})

# ---- decisions and the prior split ------------------------------------------------------------------------------

.nucella <- function(split = "even") {
  col <- .rows(.ans("Nucella emarginata", "col", "col", n_syn = 2L, sector = "1130", family = "Muricidae"),
               .ans("Nucella ostrina", "col", "col", n_syn = 2L, sector = "1130", family = "Muricidae"))
  ref <- .rows(.ans("Nucella emarginata", "ncbi", "reference", id = "1"), .ans("Nucella ostrina", "ncbi", "reference", id = "2"))
  dec <- data.frame(name_a = "Nucella emarginata", name_b = "Nucella ostrina", action = "lump", split = split,
                    reason = "Kevin 12-28: cryptic pair, Freed 2003", stringsAsFactors = FALSE)
  .links(c("Nucella emarginata", "Nucella ostrina"), col = col, ref = ref, decisions = dec)
}
.prior <- function(nm, a, b, rec = NULL) {
  p <- data.frame(taxon_name = nm, grid_id = "g1", main_habitat = "rocky", alpha = a, beta = b, genus = sub(" .*", "", nm),
                  stringsAsFactors = FALSE)
  if (!is.null(rec)) p$n_records <- rec
  p
}

test_that("Nucella decision row: one group, two candidates (references separate them), even split of the pooled mass", {
  x <- .nucella()
  expect_true(.same(x, "Nucella emarginata", "Nucella ostrina"))
  g <- x$groups[x$groups$n_members == 2L, ]
  expect_identical(g$k, 2L)
  expect_identical(g$split, "even")
  expect_match(g$split_reason, "Freed 2003")
  expect_identical(taxaid_name_label(c("Nucella ostrina", "Nucella emarginata"), x, "candidate"),
                   c("Nucella ostrina", "Nucella emarginata"))
  pr <- .prior(c("Nucella emarginata", "Nucella ostrina"), c(30, 10), c(70, 90))
  sp <- taxaid_split_prior_mass(pr, x)
  expect_identical(nrow(sp), 2L)
  expect_equal(sp$prior_mass, c(0.2, 0.2))
  expect_equal(sum(sp$prior_mass), sum(sp$prior_mass_before))
  expect_identical(unique(sp$name_group_k), 2L)
  # alpha/beta keep each row's concentration
  expect_equal(sp$alpha + sp$beta, c(100, 100))
})

test_that("PLANTED own_records decision: the pooled mass follows the members' records; without records_col it stops", {
  x <- .nucella("own_records")
  pr <- .prior(c("Nucella emarginata", "Nucella ostrina"), c(30, 10), c(70, 90), rec = c(3, 1))
  sp <- taxaid_split_prior_mass(pr, x, records_col = "n_records")
  expect_equal(sp$prior_mass[match("Nucella emarginata", sp$taxon_name)], 0.3)
  expect_equal(sp$prior_mass[match("Nucella ostrina", sp$taxon_name)], 0.1)
  expect_identical(unique(sp$name_split), "own_records")
  expect_error(taxaid_split_prior_mass(pr, x), class = "taxaid_name_links_records_needed")
})

test_that("prior split: a synonym group (one candidate) pools its rows; other rows pass unchanged; empty prior; planted mass >= 1", {
  x <- .links(c("Neogobius melanostomus", "Apollonia melanostoma", "Aus bus"),
              col = .rows(.ans("Apollonia melanostoma", "col", "col", "synonym", "Neogobius melanostomus", n_syn = 1L),
                          .ans("Neogobius melanostomus", "col", "col", n_syn = 1L), .ans("Aus bus", "col", "col", n_syn = 1L)),
              specialist_sources = taxaid_specialist_sources()[0, ])
  pr <- .prior(c("Apollonia melanostoma", "Neogobius melanostomus", "Aus bus"), c(5, 15, 1), c(95, 85, 99))
  sp <- taxaid_split_prior_mass(pr, x)
  expect_identical(nrow(sp), 2L)
  expect_equal(sp$prior_mass[sp$taxon_name == "Neogobius melanostomus"], 0.2)
  expect_identical(sp$taxon_name_verbatim[sp$taxon_name == "Neogobius melanostomus"], "Apollonia melanostoma|Neogobius melanostomus")
  expect_equal(sp$alpha[sp$taxon_name == "Aus bus"], 1)
  expect_equal(sum(sp$prior_mass), sum(pr$alpha / (pr$alpha + pr$beta)))
  e <- taxaid_split_prior_mass(pr[0, ], x)
  expect_identical(nrow(e), 0L)
  expect_true(all(c("name_group", "name_group_k", "prior_mass", "prior_mass_before") %in% names(e)))
  big <- .prior(c("Apollonia melanostoma", "Neogobius melanostomus"), c(60, 60), c(40, 40))
  expect_error(taxaid_split_prior_mass(big, x), class = "taxaid_name_links_mass_not_share")
})

test_that("PLANTED invalid alpha/beta (CI run 12-30): such rows and their group in that cell pass through unpooled, counted by cause", {
  nm <- c("Apollonia melanostoma", "Neogobius melanostomus", "Aus bus", "Cus dus", "Dus eus")
  x <- .links(nm, col = .rows(.ans("Apollonia melanostoma", "col", "col", "synonym", "Neogobius melanostomus", n_syn = 1L),
                              .ans("Neogobius melanostomus", "col", "col", n_syn = 1L), .ans("Aus bus", "col", "col", n_syn = 1L),
                              .ans("Cus dus", "col", "col", n_syn = 1L), .ans("Dus eus", "col", "col", n_syn = 1L)),
              specialist_sources = taxaid_specialist_sources()[0, ])
  pr <- .prior(nm, c(NA, 15, -1, 0, 1), c(95, 85, 99, 0, 99))
  expect_warning(sp <- taxaid_split_prior_mass(pr, x), class = "taxaid_name_links_prior_not_pooled")
  inv <- attr(sp, "invalid_prior_rows")
  expect_identical(as.integer(table(inv$cause)[c("NA", "negative", "both 0")]), c(1L, 1L, 1L))
  expect_identical(inv$row, c(1L, 3L, 4L))
  # the synonym group holding the NA row is NOT pooled: both rows stay, under their own names, unchanged
  expect_identical(nrow(sp), 5L)
  expect_setequal(sp$taxon_name[sp$name_split %in% "not pooled: invalid alpha/beta"],
                  c("Apollonia melanostoma", "Neogobius melanostomus", "Aus bus", "Cus dus"))
  expect_identical(sp$alpha[sp$taxon_name == "Neogobius melanostomus"], 15)
  expect_true(is.na(sp$alpha[sp$taxon_name == "Apollonia melanostoma"]))
  expect_true(is.na(sp$prior_mass[sp$taxon_name == "Cus dus"]))
  expect_equal(sp$prior_mass[sp$taxon_name == "Dus eus"], 0.01)
  # empty case: every row valid -> no warning, the group is pooled, a 0-row invalid table
  expect_no_warning(ok <- taxaid_split_prior_mass(pr[c(2, 5), ], x))
  expect_identical(nrow(attr(ok, "invalid_prior_rows")), 0L)
})

test_that("PLANTED provenance columns (review rc1 F5): a created or pooled row carries its OWN theta and records, not a template's", {
  bsd <- function(a, b) sqrt(a * b / ((a + b)^2 * (a + b + 1)))
  # decided lump: only N. emarginata has a row in this cell (theta 0.30, 400 effective records); N. ostrina is created
  x <- .nucella()
  pr <- .prior("Nucella emarginata", 30, 70, rec = 12)
  pr$theta_mean <- 0.30
  pr$theta_sd <- bsd(30, 70)
  pr$effective_records <- 400
  sp <- taxaid_split_prior_mass(pr, x, records_col = "n_records")
  expect_identical(nrow(sp), 2L)
  o <- sp[sp$taxon_name == "Nucella ostrina", ]
  expect_equal(o$prior_mass, 0.15)
  expect_equal(o$theta_mean, 0.15)
  expect_equal(o$theta_sd, bsd(o$alpha, o$beta))
  expect_equal(o$effective_records, 200)
  expect_equal(o$n_records, 6)
  expect_equal(sp$theta_mean, sp$prior_mass)
  # the group's records are conserved per cell, as its mass is
  expect_equal(sum(sp$effective_records), 400)
  expect_equal(sum(sp$n_records), 12)
  # synonym group pooled into one row: the pooled share and the members' summed records
  y <- .links(c("Neogobius melanostomus", "Apollonia melanostoma", "Aus bus"),
              col = .rows(.ans("Apollonia melanostoma", "col", "col", "synonym", "Neogobius melanostomus", n_syn = 1L),
                          .ans("Neogobius melanostomus", "col", "col", n_syn = 1L), .ans("Aus bus", "col", "col", n_syn = 1L)),
              specialist_sources = taxaid_specialist_sources()[0, ])
  pg <- .prior(c("Apollonia melanostoma", "Neogobius melanostomus", "Aus bus"), c(5, 15, 1), c(95, 85, 99))
  pg$theta_mean <- c(0.05, 0.15, 0.5) # Aus bus: deliberately inconsistent, to show an untouched row is untouched
  pg$effective_records <- c(10, 30, 7)
  sg <- taxaid_split_prior_mass(pg, y)
  ng <- sg[sg$taxon_name == "Neogobius melanostomus", ]
  expect_equal(ng$theta_mean, 0.2)
  expect_equal(ng$effective_records, 40)
  expect_equal(sg$theta_mean[sg$taxon_name == "Aus bus"], 0.5)
  expect_equal(sg$effective_records[sg$taxon_name == "Aus bus"], 7)
  # empty case: a prior without these columns gains none of them
  e <- taxaid_split_prior_mass(.prior(c("Apollonia melanostoma", "Neogobius melanostomus"), c(5, 15), c(95, 85)), y)
  expect_false(any(c("theta_mean", "theta_sd", "effective_records") %in% names(e)))
})

test_that("PLANTED not-pooled cell (review rc1 F6): a valid row takes its candidate label unless that would put two rows under one name", {
  nm <- c("Apollonia melanostoma", "Neogobius melanostomus", "Aus bus")
  x <- .links(nm, col = .rows(.ans("Apollonia melanostoma", "col", "col", "synonym", "Neogobius melanostomus", n_syn = 1L),
                              .ans("Neogobius melanostomus", "col", "col", n_syn = 1L), .ans("Aus bus", "col", "col", n_syn = 1L)),
              specialist_sources = taxaid_specialist_sources()[0, ])
  # g1: the synonym row is valid, Aus bus (another group) is invalid -> the synonym is relabelled as in every other cell
  # g2: the synonym row is valid but the accepted-name row is invalid -> relabelling would make two rows "Neogobius
  #     melanostomus" in one cell, so both keep their verbatim names (the candidate's prior there is not known)
  # g3: the synonym row alone, valid -> pooled path, relabelled
  pr <- rbind(.prior(c("Apollonia melanostoma", "Aus bus"), c(5, NA), c(95, 99)),
              .prior(c("Apollonia melanostoma", "Neogobius melanostomus"), c(5, NA), c(95, 85)),
              .prior("Apollonia melanostoma", 5, 95))
  pr$grid_id <- c("g1", "g1", "g2", "g2", "g3")
  # (g1's Apollonia shares its cell x group with no invalid row -- Aus bus is another group -- so it is relabelled)
  expect_warning(sp <- taxaid_split_prior_mass(pr, x), class = "taxaid_name_links_prior_not_pooled")
  expect_identical(sp$taxon_name[sp$grid_id == "g1"], c("Neogobius melanostomus", "Aus bus"))
  expect_identical(sp$taxon_name[sp$grid_id == "g3"], "Neogobius melanostomus")
  g2 <- sp[sp$grid_id == "g2", ]
  expect_identical(g2$taxon_name, c("Apollonia melanostoma", "Neogobius melanostomus"))
  expect_false(anyDuplicated(paste(sp$grid_id, sp$taxon_name)) > 0L)
  # the same cell with the accepted-name row valid and the SYNONYM row invalid: the valid row's label is its own name,
  # and the invalid synonym row keeps its verbatim name -> no collision
  pr2 <- .prior(c("Apollonia melanostoma", "Neogobius melanostomus"), c(NA, 15), c(95, 85))
  expect_warning(s2 <- taxaid_split_prior_mass(pr2, x), class = "taxaid_name_links_prior_not_pooled")
  expect_identical(s2$taxon_name, c("Apollonia melanostoma", "Neogobius melanostomus"))
  # one synonym row per cell, invalid in g2: the invalid row keeps its verbatim name
  pr3 <- rbind(.prior("Apollonia melanostoma", 5, 95), .prior("Apollonia melanostoma", NA, 95))
  pr3$grid_id <- c("g1", "g2")
  expect_warning(s3 <- taxaid_split_prior_mass(pr3, x), class = "taxaid_name_links_prior_not_pooled")
  # the invalid row keeps its verbatim name; the valid one in g1 (pooled path) is relabelled
  expect_identical(s3$taxon_name, c("Neogobius melanostomus", "Apollonia melanostoma"))
  expect_identical(s3$taxon_name_verbatim, c("Apollonia melanostoma", "Apollonia melanostoma"))
})

test_that("PLANTED not-pooled cell, valid synonym beside an invalid unrelated-label member: the valid synonym is relabelled", {
  # one group of three names under one candidate (Cus dus): Aus bus (synonym, valid), Bus cus (synonym, invalid)
  x <- .links(c("Aus bus", "Bus cus", "Cus dus"),
              col = .rows(.ans("Aus bus", "col", "col", "synonym", "Cus dus", n_syn = 2L),
                          .ans("Bus cus", "col", "col", "synonym", "Cus dus", n_syn = 2L),
                          .ans("Cus dus", "col", "col", n_syn = 2L)),
              specialist_sources = taxaid_specialist_sources()[0, ])
  pr <- .prior(c("Aus bus", "Bus cus"), c(5, NA), c(95, 95))
  expect_warning(sp <- taxaid_split_prior_mass(pr, x), class = "taxaid_name_links_prior_not_pooled")
  # before the fix: "Aus bus" stayed verbatim here while it is "Cus dus" in every pooled cell
  expect_identical(sp$taxon_name, c("Cus dus", "Bus cus"))
  expect_identical(sp$taxon_name_verbatim, c("Aus bus", "Bus cus"))
  expect_identical(unique(sp$name_split), "not pooled: invalid alpha/beta")
  expect_equal(sp$alpha[1], 5)
  # empty case: no invalid row -> pooled, one row under the candidate label, no warning
  expect_no_warning(ok <- taxaid_split_prior_mass(.prior(c("Aus bus", "Bus cus"), c(5, 5), c(95, 95)), x))
  expect_identical(ok$taxon_name, "Cus dus")
})

test_that("taxaid_link_names relabels a table's names, keeps the verbatim name and the reference name and id", {
  x <- .nucella()
  occ <- data.frame(taxon_name = c("Nucella ostrina", "Other name"), n = 1:2, stringsAsFactors = FALSE)
  out <- taxaid_link_names(occ, x, level = "group")
  expect_identical(out$taxon_name_verbatim, c("Nucella ostrina", "Other name"))
  expect_identical(out$taxon_name[2], "Other name")
  expect_identical(out$name_group[1], .grp(x, "Nucella ostrina"))
  expect_identical(out$reference_id, c("2", NA))
  # labels on an empty or 0-row links table are the identity
  expect_identical(taxaid_name_label(c("A b", NA), data.frame(name = character(0), candidate = character(0))), c("A b", NA))
})

# ---- guards: each one planted to fail, each with an empty case ------------------------------------------------

test_that("PLANTED cross-family edge (coordinator 12-30): names kept SEPARATE, classed warning, one conflicts row; a lump decides it", {
  col <- .rows(.ans("Aus bus", "col", "col", family = "Fucaceae", n_syn = 1L), .ans("Cus dus", "col", "col", family = "Ulvaceae", n_syn = 1L))
  worms <- .rows(.ans("Aus bus", "worms", "specialist", "synonym", "Cus dus"))
  col$sector <- "2144"
  expect_warning(x <- .links(c("Aus bus", "Cus dus"), col = col, worms = worms), class = "taxaid_cross_family_link")
  expect_false(.same(x, "Aus bus", "Cus dus"))
  cf <- x$conflicts[x$conflicts$kind == "cross_family", ]
  expect_identical(nrow(cf), 1L)
  expect_identical(c(cf$name_a, cf$name_b), c("Aus bus", "Cus dus"))
  expect_true(is.na(cf$decided))
  expect_match(x$edges$reason[x$edges$source == "worms"], "family")
  # a decisions row can still lump them: no warning, the pair is listed as decided
  lump <- data.frame(name_a = "Aus bus", name_b = "Cus dus", action = "lump", split = "even", reason = "test: one taxon")
  expect_no_warning(y <- .links(c("Aus bus", "Cus dus"), col = col, worms = worms, decisions = lump))
  expect_true(.same(y, "Aus bus", "Cus dus"))
  expect_identical(y$conflicts$decided[y$conflicts$kind == "cross_family"], "lump")
  # empty case: the same edge within one family links, with no warning and no conflicts row
  col$family <- "Fucaceae"
  expect_no_warning(z <- .links(c("Aus bus", "Cus dus"), col = col, worms = worms))
  expect_true(.same(z, "Aus bus", "Cus dus"))
  expect_identical(nrow(z$conflicts), 0L)
  e <- .links(character(0))
  expect_identical(nrow(e$groups), 0L)
  expect_identical(nrow(e$edges), 0L)
  expect_identical(nrow(e$conflicts), 0L)
  expect_true(is.character(e$report$links_line))
})

test_that("PLANTED mixed classifications (review rc1 F2): COL family on one side, the source's on the other, never compared", {
  # Clevelandia ios case: COL places "Aus bus" in Oxudercidae and does not know "Cus dus"; NCBI files both under one
  # taxid in Gobiidae. One classification per edge: COL only when COL places BOTH names, else the edge source's own.
  col <- .rows(.ans("Aus bus", "col", "col", family = "Oxudercidae", n_syn = 1L),
               .ans("Cus dus", "col", "col", found = FALSE, match_type = "none", status = "none", accepted = NA))
  ref <- .rows(.ans("Aus bus", "ncbi", "reference", "synonym", "Cus dus", id = "7", family = "Gobiidae"),
               .ans("Cus dus", "ncbi", "reference", id = "7", family = "Gobiidae"))
  nos <- taxaid_specialist_sources()[0, ]
  expect_no_warning(x <- .links(c("Aus bus", "Cus dus"), col = col, ref = ref, specialist_sources = nos))
  expect_true(.same(x, "Aus bus", "Cus dus"))
  expect_identical(sum(x$conflicts$kind == "cross_family"), 0L)
  expect_false(any(grepl("cross-family", x$edges$reason)))
  # PLANTED: the edge source itself places the two names in two families -> still kept separate, warned, listed
  ref2 <- ref
  ref2$family[ref2$query == "Cus dus"] <- "Fucaceae"
  expect_warning(y <- .links(c("Aus bus", "Cus dus"), col = col, ref = ref2, specialist_sources = nos),
                 class = "taxaid_cross_family_link")
  expect_false(.same(y, "Aus bus", "Cus dus"))
  cf <- y$conflicts[y$conflicts$kind == "cross_family", ]
  expect_identical(nrow(cf), 1L)
  expect_match(cf$detail, "gobiidae vs fucaceae|fucaceae vs gobiidae")
  # COL places BOTH names: COL's families decide, the source's are not read (two COL families -> separate)
  col3 <- .rows(.ans("Aus bus", "col", "col", family = "Oxudercidae", n_syn = 1L),
                .ans("Cus dus", "col", "col", family = "Fucaceae", n_syn = 1L))
  expect_warning(z <- .links(c("Aus bus", "Cus dus"), col = col3, ref = ref, specialist_sources = nos),
                 class = "taxaid_cross_family_link")
  expect_false(.same(z, "Aus bus", "Cus dus"))
  # empty case: no family anywhere -> nothing to compare, linked, no conflicts
  col4 <- col
  col4$family <- NA_character_
  ref4 <- ref
  ref4$family <- NA_character_
  expect_no_warning(w <- .links(c("Aus bus", "Cus dus"), col = col4, ref = ref4, specialist_sources = nos))
  expect_true(.same(w, "Aus bus", "Cus dus"))
  expect_identical(nrow(w$conflicts), 0L)
})

test_that("cross-family edge whose names are linked through ANOTHER followed edge is not reported as 'kept SEPARATE'", {
  # NCBI (one classification) links the pair; a WoRMS edge for the same pair straddles two WoRMS families
  col <- .rows(.ans("Aus bus", "col", "col", family = "Oxudercidae", n_syn = 1L),
               .ans("Cus dus", "col", "col", found = FALSE, match_type = "none", status = "none", accepted = NA))
  ref <- .rows(.ans("Aus bus", "ncbi", "reference", "synonym", "Cus dus", id = "7", family = "Gobiidae"),
               .ans("Cus dus", "ncbi", "reference", id = "7", family = "Gobiidae"))
  worms <- .rows(.ans("Aus bus", "worms", "specialist", "synonym", "Cus dus", family = "Oxudercidae"),
                 .ans("Cus dus", "worms", "specialist", family = "Gobiidae"))
  col$sector <- "2144"
  expect_no_warning(x <- .links(c("Aus bus", "Cus dus"), col = col, ref = ref, worms = worms))
  expect_true(.same(x, "Aus bus", "Cus dus"))
  cf <- x$conflicts[x$conflicts$kind == "cross_family", ]
  expect_identical(nrow(cf), 1L)
  expect_match(cf$detail, "linked through another edge")
})

test_that("placeholder names (coordinator 12-30): which names are not real binomials, with the token that says so", {
  ok <- c("Aus bus", "Aus bus cus", "Aus bus subsp. cus", "Aus bus var. cus", "Aus x bus", "Aus bus-cus", "Aus", "Actiniidae", NA)
  expect_true(all(is.na(.nl_placeholder_reason(ok))))
  bad <- c("Aus sp.", "Aus sp. 2", "Aus cf. bus", "Aus aff. bus", "Actiniidae gen. n. sp. c EB-2024", " Actiniidae gen. n. sp. c EB-2024",
           "uncultured bacterium", "Uncultured bacterium", "environmental sample", "Aus bus BOLD:AAA1234", "Aus CMC01",
           "Aus sp2", "Aus nr. bus", "Aus bus 1")
  r <- .nl_placeholder_reason(bad)
  expect_false(any(is.na(r)))
  expect_true(all(grepl("^placeholder name", r)))
  expect_identical(.nl_placeholder_reason(character(0)), character(0))
})

test_that("PLANTED placeholder name (Urtibrina, CI 12-30): an NCBI placeholder never makes an edge or a label; reported as not followed", {
  col <- .rows(.ans("Urtibrina clandestina", "col", "col", family = "Tealidae", n_syn = 1L))
  ph <- "Actiniidae gen. n. sp. c EB-2024"
  ref <- .rows(.ans("Urtibrina clandestina", "ncbi", "reference", "synonym", ph, id = "3228956", family = "Actiniidae"),
               .ans(ph, "ncbi", "reference", id = "3228956", family = "Actiniidae"))
  nos <- taxaid_specialist_sources()[0, ]
  expect_no_warning(x <- .links(c("Urtibrina clandestina", ph), col = col, ref = ref, specialist_sources = nos))
  expect_false(.same(x, "Urtibrina clandestina", ph))
  pe <- x$edges[x$edges$from %in% ph | x$edges$to %in% ph, ]
  expect_gte(nrow(pe), 1L)
  expect_false(any(pe$followed))
  expect_true(all(grepl("placeholder name", pe$reason)))
  expect_identical(nrow(x$conflicts), 0L)
  expect_identical(.grp(x, "Urtibrina clandestina"), "Urtibrina clandestina")
  # empty case: the same edge to a real binomial links
  ref2 <- ref
  ref2$accepted_name[1] <- "Urtibrina bus"; ref2$query[2] <- "Urtibrina bus"; ref2$usage_name[2] <- "Urtibrina bus"
  ref2$accepted_name[2] <- "Urtibrina bus"
  y <- .links(c("Urtibrina clandestina", "Urtibrina bus"), col = col, ref = ref2, specialist_sources = nos)
  expect_true(.same(y, "Urtibrina clandestina", "Urtibrina bus"))
})

test_that("PLANTED placeholder in a decided lump: the group label is never the placeholder", {
  nf <- function(n) .ans(n, "col", "col", found = FALSE, match_type = "none", status = "none", accepted = NA)
  dec <- data.frame(name_a = "Aaa sp. 1", name_b = "Bus cus", action = "lump", split = "even", reason = "test", stringsAsFactors = FALSE)
  x <- .links(c("Aaa sp. 1", "Bus cus"), col = .rows(nf("Aaa sp. 1"), nf("Bus cus")), decisions = dec,
              specialist_sources = taxaid_specialist_sources()[0, ])
  expect_true(.same(x, "Aaa sp. 1", "Bus cus"))
  expect_identical(.grp(x, "Aaa sp. 1"), "Bus cus")
})

# kingdom/phylum lineages as the sources give them (CI cache 12-30): COL holds an "Agarum fimbriatum" in Rhodophyta, while
# WoRMS and NCBI hold the kelp (Ochrophyta) and its current name Neoagarum fimbriatum. Two more names give each source the
# other's phylum names (its vocabulary).
.lin_red <- "kingdom:Plantae|phylum:Rhodophyta|class:Florideophyceae"
.lin_brown <- "kingdom:Chromista|phylum:Ochrophyta|class:Phaeophyceae"
.agarum <- function() {
  col <- .rows(.ans("Agarum fimbriatum", "col", "col", "provisionally accepted", family = "Delesseriaceae", lineage = .lin_red, n_syn = 1L),
               .ans("Neoagarum fimbriatum", "col", "col", found = FALSE, match_type = "none", status = "none", accepted = NA),
               .ans("Eisenia arborea", "col", "col", family = "Alariaceae", lineage = .lin_brown, n_syn = 1L),
               .ans("Gigartina agardhii", "col", "col", family = "Gigartinaceae", lineage = .lin_red, n_syn = 1L))
  col$sector <- "2144"
  worms <- .rows(.ans("Agarum fimbriatum", "worms", "specialist", "synonym", "Neoagarum fimbriatum", family = "Agaraceae", lineage = .lin_brown),
                 .ans("Neoagarum fimbriatum", "worms", "specialist", family = "Agaraceae", lineage = .lin_brown),
                 .ans("Eisenia arborea", "worms", "specialist", family = "Lessoniaceae", lineage = .lin_brown),
                 .ans("Gigartina agardhii", "worms", "specialist", family = "Gigartinaceae", lineage = .lin_red))
  list(col = col, worms = worms, names = c("Agarum fimbriatum", "Neoagarum fimbriatum", "Eisenia arborea", "Gigartina agardhii"))
}

test_that("PLANTED cross-phylum edge (Agarum, coordinator 12-30): not followed, listed as kind cross_phylum, classed warning; a lump decides it", {
  a <- .agarum()
  expect_warning(x <- .links(a$names, col = a$col, worms = a$worms), class = "taxaid_cross_phylum_link")
  expect_false(.same(x, "Agarum fimbriatum", "Neoagarum fimbriatum"))
  cp <- x$conflicts[x$conflicts$kind == "cross_phylum", ]
  expect_identical(nrow(cp), 1L)
  expect_match(cp$detail, "Rhodophyta")
  expect_match(cp$detail, "Ochrophyta")
  expect_false(any(x$conflicts$kind == "cross_family"))   # the families are WoRMS's on both sides (F2): one family
  expect_match(x$edges$reason[x$edges$from == "Agarum fimbriatum"], "cross-phylum")
  lump <- data.frame(name_a = "Agarum fimbriatum", name_b = "Neoagarum fimbriatum", action = "lump", split = "even", reason = "test")
  expect_no_warning(y <- .links(a$names, col = a$col, worms = a$worms, decisions = lump))
  expect_true(.same(y, "Agarum fimbriatum", "Neoagarum fimbriatum"))
  expect_identical(y$conflicts$decided[y$conflicts$kind == "cross_phylum"], "lump")
})

test_that("cross-phylum guard compares only names both classifications use (Bacillariophyta vs Ochrophyta; Metazoa vs Animalia)", {
  # NCBI files diatoms in phylum Bacillariophyta, COL in Ochrophyta: neither uses the other's name, so no comparison
  col <- .rows(.ans("Aus bus", "col", "col", family = "Naviculaceae", lineage = "kingdom:Chromista|phylum:Ochrophyta", n_syn = 1L),
               .ans("Cus dus", "col", "col", found = FALSE, match_type = "none", status = "none", accepted = NA))
  ref <- .rows(.ans("Aus bus", "ncbi", "reference", "synonym", "Cus dus", id = "9", family = "Naviculaceae", lineage = "phylum:Bacillariophyta"),
               .ans("Cus dus", "ncbi", "reference", id = "9", family = "Naviculaceae", lineage = "phylum:Bacillariophyta"))
  nos <- taxaid_specialist_sources()[0, ]
  expect_no_warning(x <- .links(c("Aus bus", "Cus dus"), col = col, ref = ref, specialist_sources = nos))
  expect_true(.same(x, "Aus bus", "Cus dus"))
  expect_identical(nrow(x$conflicts), 0L)
  col$lineage[1] <- "kingdom:Animalia|phylum:Chordata"
  ref$lineage <- "kingdom:Metazoa|phylum:Chordata"
  expect_no_warning(y <- .links(c("Aus bus", "Cus dus"), col = col, ref = ref, specialist_sources = nos))
  expect_true(.same(y, "Aus bus", "Cus dus"))
  # empty case: no lineage anywhere -> nothing to compare
  col$lineage <- NA_character_; ref$lineage <- NA_character_
  expect_no_warning(z <- .links(c("Aus bus", "Cus dus"), col = col, ref = ref, specialist_sources = nos))
  expect_true(.same(z, "Aus bus", "Cus dus"))
})

test_that("PLANTED 6-name chain STOPS at max_group = 5; a 5-name chain passes", {
  nm <- paste("Aus", letters[1:6])
  chain <- function(n) do.call(rbind, lapply(seq_len(n - 1L), function(i) .ans(nm[i], "col", "col", "synonym", nm[i + 1L], n_syn = 1L)))
  expect_error(.links(nm, col = chain(6L)), class = "taxaid_name_links_group_too_large")
  ok <- .links(nm[1:5], col = chain(5L))
  expect_identical(max(ok$groups$n_members), 5L)
})

test_that("CONFLICT guard (Ulva lobata / U. lactuca): an edge joining two reference taxa is not followed; decisions resolve it", {
  col <- .rows(.ans("Ulva lobata", "col", "col", sector = "2144", n_syn = 1L), .ans("Ulva lactuca", "col", "col", n_syn = 1L))
  worms <- .ans("Ulva lobata", "worms", "specialist", "synonym", "Ulva lactuca")
  ref <- .rows(.ans("Ulva lobata", "ncbi", "reference", id = "236204"), .ans("Ulva lactuca", "ncbi", "reference", id = "63410"))
  x <- .links(c("Ulva lobata", "Ulva lactuca"), col = col, ref = ref, worms = worms)
  expect_false(.same(x, "Ulva lobata", "Ulva lactuca"))
  expect_identical(nrow(x$conflicts), 1L)
  expect_true(is.na(x$conflicts$decided))
  expect_identical(x$conflicts$reference_id_a, "236204")
  expect_identical(x$conflicts$kind, "reference")
  expect_match(x$edges$reason[x$edges$source == "worms"], "conflict")
  sep <- data.frame(name_a = "Ulva lobata", name_b = "Ulva lactuca", action = "separate", split = NA, reason = "Kevin 12-29: keep apart")
  y <- .links(c("Ulva lobata", "Ulva lactuca"), col = col, ref = ref, worms = worms, decisions = sep)
  expect_false(.same(y, "Ulva lobata", "Ulva lactuca"))
  expect_identical(y$conflicts$decided, "separate")
  lump <- sep; lump$action <- "lump"; lump$split <- "even"
  z <- .links(c("Ulva lobata", "Ulva lactuca"), col = col, ref = ref, worms = worms, decisions = lump)
  expect_true(.same(z, "Ulva lobata", "Ulva lactuca"))
  expect_identical(z$groups$k[z$groups$n_members == 2L], 2L)
  # empty case: no conflict gives a 0-row table with its columns; a 0-row decisions table is accepted
  w <- .links(c("Ulva lobata"), col = col[1, ], decisions = sep[0, ])
  expect_identical(nrow(w$conflicts), 0L)
  expect_true(all(c("name_a", "name_b", "source", "reference_id_a", "reference_id_b", "decided", "kind") %in% names(w$conflicts)))
})

test_that("PLANTED: a chain through an unreferenced name joining two reference taxa STOPS (conflict chain)", {
  col <- .rows(.ans("Aus bus", "col", "col", "synonym", "Aus mid", n_syn = 1L), .ans("Aus mid", "col", "col", n_syn = 1L),
               .ans("Aus cus", "col", "col", sector = "2144", n_syn = 1L))
  worms <- .ans("Aus cus", "worms", "specialist", "synonym", "Aus mid")
  ref <- .rows(.ans("Aus bus", "ncbi", "reference", id = "1"), .ans("Aus cus", "ncbi", "reference", id = "2"))
  expect_error(.links(c("Aus bus", "Aus cus"), col = col, ref = ref, worms = worms), class = "taxaid_name_links_conflict_chain")
})

test_that("PLANTED: a 'separate' decision whose names stay connected through other edges STOPS", {
  col <- .rows(.ans("Aus bus", "col", "col", "synonym", "Aus mid", n_syn = 1L), .ans("Aus mid", "col", "col", n_syn = 1L),
               .ans("Aus cus", "col", "col", "synonym", "Aus mid", n_syn = 1L))
  sep <- data.frame(name_a = "Aus bus", name_b = "Aus cus", action = "separate", split = NA, reason = "test")
  expect_error(.links(c("Aus bus", "Aus cus"), col = col, decisions = sep), class = "taxaid_name_links_separate_violated")
})

test_that("STATUS rule: misapplied, pro parte (ambiguous synonym) and the 3 planted WoRMS homonym hits are not followed, and reported", {
  col <- do.call(rbind, lapply(c("Laminaria", "Chondria", "Ficus", "Aus bus", "Aus cus", "Aus dus"), function(n)
    .ans(n, "col", "col", sector = "2144", n_syn = 1L)))
  worms <- .rows(.ans("Laminaria", "worms", "specialist", "homonym", "Laminaria x"),
                 .ans("Chondria", "worms", "specialist", "homonym", "Chondria x"),
                 .ans("Ficus", "worms", "specialist", "homonym", "Ficus x"),
                 .ans("Aus bus", "worms", "specialist", "misapplied", "Aus zus"),
                 .ans("Aus cus", "worms", "specialist", "ambiguous synonym", "Aus zus"),
                 .ans("Aus dus", "worms", "specialist", "synonym", "Aus zus"))
  x <- .links(c("Laminaria", "Chondria", "Ficus", "Aus bus", "Aus cus", "Aus dus"), col = col, worms = worms)
  nf <- x$edges[!x$edges$followed, ]
  expect_setequal(nf$from, c("Laminaria", "Chondria", "Ficus", "Aus bus", "Aus cus"))
  expect_true(all(grepl("status", nf$reason)))
  expect_identical(sum(x$report$statuses_not_followed$n[x$report$statuses_not_followed$status == "homonym"]), 3L)
  expect_true(.same(x, "Aus dus", "Aus zus"))
  expect_false(.same(x, "Aus bus", "Aus zus"))
})

test_that("SPECIALIST trigger: asked when COL's source is general, the name has no author, no synonyms, or no COL match", {
  e <- new.env(); assign("asked", character(0), envir = e)
  col <- .rows(.ans("Aa one", "col", "col", sector = "1130", n_syn = 2L),               # none holds: not asked
               .ans("Aa two", "col", "col", sector = "1130", n_syn = 0L),               # no synonyms
               .ans("Aa three", "col", "col", sector = "1130", n_syn = 2L, author = NA), # no author
               .ans("Aa four", "col", "col", found = FALSE, match_type = "none", status = "none", accepted = NA),
               .ans("Aa five", "col", "col", sector = "2144", n_syn = 2L),             # general catalogue (ITIS)
               .ans("Aa six", "col", "col", match_type = "higherrank", rank = "genus", accepted = "Aa", n_syn = 2L))
  x <- .links(paste("Aa", c("one", "two", "three", "four", "five", "six")), col = col,
              worms = .lk(.ans("Aa two", "worms", "specialist")[0, ], log = e))
  expect_setequal(get("asked", envir = e), paste("Aa", c("two", "three", "four", "five", "six")))
  tr <- x$report$triggers
  expect_identical(tr$trigger[match("Aa five", tr$name)], "col_general_source")
  expect_identical(tr$trigger[match("Aa two", tr$name)], "col_no_synonyms")
  expect_true(is.na(tr$trigger[match("Aa one", tr$name)]))
})

test_that("specialist lists are chosen by higher taxon: Fungi -> Species Fungorum, Aves -> Clements, any -> WoRMS", {
  s <- taxaid_specialist_sources()
  expect_identical(s$source, c("clb:1028", "clb:2013", "worms"))
  e1 <- new.env(); assign("asked", character(0), envir = e1)
  e2 <- new.env(); assign("asked", character(0), envir = e2)
  col <- .rows(.ans("Bird one", "col", "col", sector = "2144", n_syn = 1L, lineage = "kingdom:Animalia|class:Aves|family:Laridae"),
               .ans("Alga one", "col", "col", sector = "2144", n_syn = 1L, lineage = "kingdom:Plantae|family:Ulvaceae"))
  lk <- list(col = .lk(col), worms = .lk(col[0, ], log = e1), `clb:2013` = .lk(col[0, ], log = e2))
  suppressMessages(taxaid_name_links(c("Bird one", "Alga one"), lookups = lk, offline = TRUE))
  expect_setequal(get("asked", envir = e1), c("Bird one", "Alga one"))
  expect_identical(get("asked", envir = e2), "Bird one")
  expect_error(taxaid_name_links("Aus bus", specialist_sources = data.frame(rank = "any", taxon = "*", source = "nope"), offline = TRUE),
               class = "taxaid_name_links_bad_specialists")
})

# ---- offline, caches, reporting ---------------------------------------------------------------------------------

test_that("offline: COL edges only, and the run says so (links: COL only) and names the missing sources", {
  col <- .rows(.ans("Apollonia melanostoma", "col", "col", "synonym", "Neogobius melanostomus", n_syn = 1L, sector = "2144"),
               .ans("Neogobius melanostomus", "col", "col", n_syn = 1L))
  expect_message(x <- taxaid_name_links(c("Apollonia melanostoma", "Neogobius melanostomus"), lookups = list(col = .lk(col)), offline = TRUE),
                 "links: COL only")
  expect_match(x$report$links_line, "^links: COL only")
  expect_match(x$report$links_line, "missing: .*NCBI")
  expect_true(.same(x, "Apollonia melanostoma", "Neogobius melanostomus"))
  s <- x$report$sources
  expect_identical(s$state[s$source == "ncbi"], "down")
  # nothing at all: the line says none
  y <- suppressMessages(taxaid_name_links("Aus bus", offline = TRUE))
  expect_match(y$report$links_line, "^links: none")
})

test_that("caches record the source version: a re-run is a cache hit, a version change is a miss, mixed answers are reported", {
  td <- withr::local_tempdir()
  e <- new.env(); assign("asked", character(0), envir = e)
  col <- .rows(.ans("Aus bus", "col", "col", n_syn = 1L), .ans("Aus cus", "col", "col", n_syn = 1L), .ans("Aus dus", "col", "col", n_syn = 1L))
  run <- function(nm, v) suppressMessages(taxaid_name_links(nm, lookups = list(col = .lk(col, version = v, log = e)),
                                                           specialist_sources = taxaid_specialist_sources()[0, ],
                                                           cache_dir = td, offline = TRUE))
  a <- run(c("Aus bus", "Aus cus"), "v1")
  expect_setequal(get("asked", envir = e), c("Aus bus", "Aus cus"))
  assign("asked", character(0), envir = e)
  b <- run(c("Aus bus", "Aus cus"), "v1")
  expect_identical(get("asked", envir = e), character(0))
  expect_identical(b$report$sources$state[b$report$sources$source == "col"], "cached")
  c2 <- run(c("Aus bus", "Aus cus", "Aus dus"), "v1")
  expect_identical(get("asked", envir = e), "Aus dus")
  expect_identical(c2$report$sources$state[c2$report$sources$source == "col"], "cached+live")
  assign("asked", character(0), envir = e)
  d <- run(c("Aus bus", "Aus cus"), "v2")
  expect_setequal(get("asked", envir = e), c("Aus bus", "Aus cus"))
  expect_identical(d$report$sources$version[d$report$sources$source == "col"], "v2")
  expect_true(length(list.files(td, "_name_link\\.rds$")) > 0L)
})

test_that("WoRMS-style unversioned answers (coordinator 12-30): each cached answer keeps its retrieval date; the oldest is reported", {
  td <- withr::local_tempdir()
  col <- .rows(.ans("Aus bus", "col", "col", n_syn = 1L), .ans("Aus cus", "col", "col", n_syn = 1L))
  # planted: an answer retrieved on 2 Jan 2026 sits in the cache for version v1
  .nl_cache_write(td, .nl_answer_key("col", "v1", "Aus bus"), col[1, ], retrieved = as.Date("2026-01-02"))
  x <- suppressMessages(taxaid_name_links(c("Aus bus", "Aus cus"), lookups = list(col = .lk(col, version = "v1")),
                                          specialist_sources = taxaid_specialist_sources()[0, ], cache_dir = td, offline = TRUE))
  s <- x$report$sources
  expect_identical(s$oldest_retrieved[s$source == "col"], "2026-01-02")
  expect_identical(s$state[s$source == "col"], "cached+live")
  expect_output(print(x), "oldest answer 2026-01-02")
  # empty case: no cache, every answer live today; a source that answered nothing has NA
  y <- suppressMessages(taxaid_name_links("Aus bus", lookups = list(col = .lk(col, version = "v1")),
                                          specialist_sources = taxaid_specialist_sources()[0, ], offline = TRUE))
  sy <- y$report$sources
  expect_identical(sy$oldest_retrieved[sy$source == "col"], format(Sys.Date()))
  expect_true(is.na(sy$oldest_retrieved[sy$source == "ncbi"]))
})

test_that("PLANTED: a lookup that returns the wrong shape is refused; a failed name is reported, not silently 'not found'", {
  bad <- function(names) data.frame(query = names)
  expect_error(taxaid_name_links("Aus bus", lookups = list(col = bad), offline = TRUE), class = "taxaid_name_links_bad_lookup")
  half <- function(names) structure(.ans("Aus bus", "col", "col", n_syn = 1L), failed = "Aus cus")
  attr(half, "version") <- "v1"
  x <- suppressMessages(taxaid_name_links(c("Aus bus", "Aus cus"), lookups = list(col = half), offline = TRUE,
                                          specialist_sources = taxaid_specialist_sources()[0, ]))
  expect_identical(x$report$sources$n_failed[x$report$sources$source == "col"], 1L)
  expect_match(x$report$links_line, "COL \\(1 name")
})

test_that("two COL-accepted names with authors in one group are allowed and listed", {
  x <- .nucella()
  ma <- x$report$multi_accepted
  expect_identical(nrow(ma), 1L)
  expect_match(ma$col_accepted, "Nucella emarginata")
  expect_match(ma$col_accepted, "Nucella ostrina")
})

# ---- split detector (option 3, report only) ---------------------------------------------------------------------

test_that("split detector: a referenced name with no occurrences beside an occurrence-only name in its family is listed", {
  d <- data.frame(name = c("Aus bus", "Aus cus", "Bus dus", "Bus eus"), family = c("Fa", "Fa", "Fb", "Fb"),
                  has_references = c(TRUE, FALSE, TRUE, TRUE), has_occurrences = c(FALSE, TRUE, TRUE, FALSE))
  s <- suppressMessages(taxaid_split_detector(d))
  expect_identical(s$name_with_references, "Aus bus")
  expect_identical(s$names_with_occurrences_only, "Aus cus")
  expect_identical(nrow(suppressMessages(taxaid_split_detector(d[0, ]))), 0L)
  expect_error(taxaid_split_detector(d[, 1:2]), "has_references")
})

test_that("taxatools_clear_cache knows the name-links cache files", {
  td <- withr::local_tempdir()
  saveRDS(list(key = 1, value = 1), file.path(td, "abc_name_link.rds"))
  inv <- suppressMessages(taxatools_clear_cache(td, dry_run = TRUE))
  expect_identical(nrow(inv), 1L)
})

test_that("PLANTED NCBI fuzzy correction (CI run 12-30: 118 names): it makes no edge, no reference id, no group; reported only", {
  v <- data.frame(user_supplied_name = c("Codium cuneatum", "Codium fragile"), verified = TRUE, matched = TRUE,
                  matched_name = c("Codium", "Codium fragile"), matched_rank = c("genus", "species"),
                  classification_path = NA_character_, classification_ranks = NA_character_,
                  current_record_id = c("3133", "3135"), fuzzy_corrected = c(TRUE, FALSE), stringsAsFactors = FALSE)
  ref <- .nl_ncbi_rows(v, "NCBI test")
  expect_identical(ref$status, c("fuzzy", "accepted"))
  col <- .rows(.ans("Codium cuneatum", "col", "col", n_syn = 1L), .ans("Codium fragile", "col", "col", n_syn = 1L))
  x <- .links(c("Codium cuneatum", "Codium fragile"), col = col, ref = ref, specialist_sources = taxaid_specialist_sources()[0, ])
  expect_false(any(x$edges$followed))
  expect_match(x$edges$reason[x$edges$from == "Codium cuneatum"], "fuzzy")
  expect_true(is.na(x$names$reference_id[x$names$name == "Codium cuneatum"]))
  expect_identical(max(x$groups$n_members), 1L)
  expect_identical(x$report$statuses_not_followed$n[x$report$statuses_not_followed$status == "fuzzy"], 1L)
  # empty case: no fuzzy row, nothing reported under fuzzy
  y <- .links("Codium fragile", col = col[2, ], ref = ref[2, ], specialist_sources = taxaid_specialist_sources()[0, ])
  expect_false("fuzzy" %in% y$report$statuses_not_followed$status)
})

# comparison r2 (12-30) went RED twice in taxaid_split_prior_mass(): rows with taxon_name NA share one group key, so
# CI's NA-name rows were pooled into one "NA" share of 1.201, and Mugu's (a tibble) took a 0-row template for the NA
# candidate, which broke the reassembly (order(): argument lengths differ). Rows with no name or no cell never pool.
.na_prior <- function() {
  p <- .prior(c("Aus bus", NA, NA, "Apollonia melanostoma", "Neogobius melanostomus", "Cus dus"),
              c(10, 60, 60, 5, 15, 1), c(90, 40, 40, 95, 85, 99))
  p$grid_id[4:5] <- NA # a synonym group in an NA cell (valid alpha/beta)
  p
}
.na_links <- function() {
  .links(c("Aus bus", "Apollonia melanostoma", "Neogobius melanostomus", "Cus dus"),
         col = .rows(.ans("Apollonia melanostoma", "col", "col", "synonym", "Neogobius melanostomus", n_syn = 1L),
                     .ans("Neogobius melanostomus", "col", "col", n_syn = 1L), .ans("Aus bus", "col", "col", n_syn = 1L),
                     .ans("Cus dus", "col", "col", n_syn = 1L)),
         specialist_sources = taxaid_specialist_sources()[0, ])
}

test_that("PLANTED NA name and NA cell (CI r2 RED): such rows never pool; they pass through, counted by cause", {
  x <- .na_links()
  expect_warning(sp <- taxaid_split_prior_mass(.na_prior(), x), class = "taxaid_name_links_prior_not_pooled")
  inv <- attr(sp, "invalid_prior_rows")
  expect_identical(as.integer(table(inv$cause)[c("NA name", "NA cell")]), c(2L, 2L))
  expect_identical(nrow(sp), 6L)
  expect_identical(sum(is.na(sp$taxon_name)), 2L)
  expect_equal(sp$alpha[is.na(sp$taxon_name)], c(60, 60))
  # the synonym pair in the NA cell keeps both rows under their own names, unchanged
  expect_setequal(sp$taxon_name[sp$name_split %in% "not pooled: NA cell"], c("Apollonia melanostoma", "Neogobius melanostomus"))
  expect_equal(sp$alpha[sp$taxon_name %in% "Apollonia melanostoma"], 5)
  # valid rows with a name and a cell are untouched
  expect_equal(sp$prior_mass[sp$taxon_name %in% "Aus bus"], 0.1)
})

test_that("PLANTED tibble prior with NA-name rows (Mugu r2 RED): no reassembly error, same rows as the data.frame, tibble kept", {
  x <- .na_links()
  pt <- tibble::as_tibble(.na_prior())
  expect_warning(st <- taxaid_split_prior_mass(pt, x), class = "taxaid_name_links_prior_not_pooled")
  expect_s3_class(st, "tbl_df")
  sd <- suppressWarnings(taxaid_split_prior_mass(.na_prior(), x))
  expect_identical(nrow(st), nrow(sd))
  expect_identical(st$taxon_name, sd$taxon_name)
  expect_equal(st$alpha, sd$alpha)
  expect_identical(nrow(attr(st, "invalid_prior_rows")), 4L)
  # empty case: a tibble with every row named and in a cell pools as a data.frame does, with no warning
  ok <- tibble::as_tibble(.prior(c("Apollonia melanostoma", "Neogobius melanostomus"), c(5, 15), c(95, 85)))
  expect_no_warning(so <- taxaid_split_prior_mass(ok, x))
  expect_s3_class(so, "tbl_df")
  expect_identical(nrow(so), 1L)
  expect_equal(so$prior_mass, 0.2)
})

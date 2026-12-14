# The contigs_to_seq snippet (hybridization-capture contigs -> sequences), run as a generated workflow runs it, on
# the public-GenBank fixture in TaxaMatch/inst/extdata (capture_contigs_example*.tsv; roles of every contig in
# capture_contigs_example_README.md).

.cs_inst <- function() {
  root <- TaxaWizard:::.pack_find_repo_root()
  d <- if (!is.null(root)) file.path(root, "TaxaWizard", "inst") else ""
  if (!dir.exists(file.path(d, "graph", "snippets"))) d <- dirname(dirname(system.file("graph", "snippets", package = "TaxaWizard")))
  if (dir.exists(file.path(d, "graph", "snippets"))) d else ""
}
.cs_extdata <- function() {
  root <- TaxaWizard:::.pack_find_repo_root()
  d <- if (!is.null(root)) file.path(root, "TaxaMatch", "inst", "extdata") else ""
  if (!file.exists(file.path(d, "capture_contigs_example.tsv"))) d <- system.file("extdata", package = "TaxaMatch")
  if (file.exists(file.path(d, "capture_contigs_example.tsv"))) d else ""
}
.cs_skip <- function() {
  skip_if(!nzchar(.cs_inst()), "TaxaWizard snippets not found")
  skip_if(!nzchar(.cs_extdata()), "capture-contig fixture not found")
  for (p in c("TaxaLikely", "Biostrings", "pwalign", "Matrix")) skip_if_not_installed(p)
  skip_if_not("match_reference_region" %in% getNamespaceExports("TaxaLikely"), "TaxaLikely without match_reference_region")
}
# Fill the snippet's placeholders with R expressions and run it in a fresh environment.
.cs_run <- function(contig_table, contig_umis = "NULL", barcode_term = "NULL", region_esvs = NULL) {
  snip <- paste(readLines(file.path(.cs_inst(), "graph", "snippets", "contigs_to_seq.R"), warn = FALSE), collapse = "\n")
  fill <- list(contig_table = contig_table, contig_umis = contig_umis, barcode_term = barcode_term,
               region_esvs = if (!is.null(region_esvs)) region_esvs else deparse(file.path(.cs_extdata(), "capture_region_esvs.fasta")))
  for (k in names(fill)) snip <- gsub(paste0("{{", k, "}}"), fill[[k]], snip, fixed = TRUE)
  expect_false(grepl("\\{\\{[a-zA-Z_0-9]+\\}\\}", snip))
  run <- new.env(parent = globalenv())
  eval(parse(text = snip), envir = run)
  run
}
.cs_table <- function() deparse(file.path(.cs_extdata(), "capture_contigs_example.tsv"))
.cs_umis <- function() deparse(file.path(.cs_extdata(), "capture_contigs_example_umis.tsv"))
.cs_read <- function() utils::read.delim(file.path(.cs_extdata(), "capture_contigs_example.tsv"), stringsAsFactors = FALSE)

# --- graph ------------------------------------------------------------------------------------------------------------

test_that("the capture edge is additive: every path from sequences is unchanged", {
  .graph_env$graph <- NULL
  graph <- .load_graph()
  expect_true("capture_contigs" %in% vapply(graph$nodes$inputs, `[[`, "", "id"))
  edge <- Filter(function(e) e$id == "contigs_to_seq", graph$edges)
  expect_length(edge, 1L)
  expect_identical(unlist(edge[[1]]$from), "capture_contigs")
  expect_identical(edge[[1]]$to, "sequences")

  without <- graph
  without$edges <- Filter(function(e) e$id != "contigs_to_seq", graph$edges)
  without$nodes$inputs <- Filter(function(n) n$id != "capture_contigs", graph$nodes$inputs)
  for (out in c("match_df", "consensus")) {
    expect_identical(.compute_paths("sequences", out, graph = graph),
                     .compute_paths("sequences", out, graph = without))
  }
})

test_that("a path from capture contigs runs contigs_to_seq, then the sequence path", {
  .graph_env$graph <- NULL
  paths <- .compute_paths("capture_contigs", "match_df")
  expect_gt(length(paths), 0L)
  for (p in paths) expect_identical(p$edges[1:2], c("contigs_to_seq", "seq_to_match"))
})

# --- placement --------------------------------------------------------------------------------------------------------

test_that("each fixture contig gets the trim_path its role predicts, with and without the primer fallback", {
  .cs_skip()
  cutoff <- eval(formals(TaxaLikely::match_reference_region)$min_coverage)  # the existing default, 0.8
  tab <- .cs_read()
  for (bt in c("NULL", "\"COI-Leray\"")) {
    run <- suppressMessages(.cs_run(.cs_table(), barcode_term = bt))
    path <- stats::setNames(run$capture_contigs$trim_path, run$capture_contigs$contig_name)
    cov <- stats::setNames(run$capture_contigs$region_coverage, run$capture_contigs$contig_name)
    nm <- tab$contig_name
    expect_identical(unname(path[nm[c(1, 4, 5, 6)]]), rep("esv_aligned", 4), info = bt)
    expect_identical(unname(path[nm[2]]), "esv_aligned_reverse_complement", info = bt)
    # planted twins either side of the cutoff: 0.79 of the region is not placed, 0.81 is
    expect_identical(unname(path[nm[3]]), "short_of_region", info = bt)
    expect_lt(unname(cov[nm[3]]), cutoff)
    expect_gte(unname(cov[nm[5]]), cutoff)
    # wholly 3' of the region: never placed. Whether such a row reads "not_placed" or "short_of_region" depends on
    # the call's homology threshold, which is low with few references (match_reference_region(), section "Batch
    # dependence"), so the test asserts only that it is unplaced and covers less than the cutoff.
    expect_true(all(path[nm[7:8]] %in% c("not_placed", "short_of_region")), info = bt)
    expect_true(all(is.na(cov[nm[7:8]]) | cov[nm[7:8]] < cutoff), info = bt)
  }
})

test_that("a placed contig is cut to the ESV it matches, on either strand", {
  .cs_skip()
  run <- suppressMessages(.cs_run(.cs_table()))
  esv <- toupper(as.character(Biostrings::readDNAStringSet(file.path(.cs_extdata(), "capture_region_esvs.fasta"))))
  tab <- .cs_read()
  reg <- stats::setNames(run$capture_contigs$region_sequence, run$capture_contigs$contig_name)
  expect_identical(unname(reg[tab$contig_name[1]]), unname(esv[1]))
  # the reverse-complement contig comes back on the ESV's strand
  expect_identical(unname(reg[tab$contig_name[2]]), unname(esv[2]))
})

# --- counting ---------------------------------------------------------------------------------------------------------

test_that("the summary conserves every contig and count, and a sample with nothing placed reads 0", {
  .cs_skip()
  run <- suppressMessages(.cs_run(.cs_table()))
  tab <- .cs_read()
  sm <- run$capture_region_summary
  expect_equal(sum(sm$n_contigs), nrow(tab))
  expect_equal(sum(sm$count), sum(tab$rel_abund))
  expect_setequal(unique(sm$sampleID), c("S1", "S2", "S3"))
  s3 <- sm[sm$sampleID == "S3", ]
  expect_equal(sum(s3$n_contigs[s3$scored_by_taxaid]), 0)
  expect_equal(sum(s3$n_contigs[!s3$scored_by_taxaid]), 2)
  # every sample x trim_path combination is present
  expect_equal(nrow(sm), 3L * length(unique(sm$trim_path)))
})

test_that("unscored contigs are kept with the capture pipeline's labels and never reach the sequence table", {
  .cs_skip()
  run <- suppressMessages(.cs_run(.cs_table()))
  tab <- .cs_read()
  un <- run$capture_unscored_df
  expect_setequal(un$contig_name, tab$contig_name[c(3, 7, 8)])
  expect_true(all(!un$scored_by_taxaid))
  expect_true("tax" %in% names(un))
  placed <- !run$capture_contigs$contig_name %in% un$contig_name
  expect_setequal(run$capture_seq_df$sequence, unique(run$capture_contigs$region_sequence[placed]))
  expect_false(any(run$capture_seq_df$sequence %in% toupper(tab$contig_sequence[c(3, 7, 8)])))
})

test_that("a contig the region step could not place is never counted as a region", {
  # Planted twin: match_reference_region(keep_unplaced = TRUE) hands an unplaced row back with its sequence as
  # deposited, so a step that read every returned sequence as "the region" would count whole contigs.
  .cs_skip()
  run <- suppressMessages(.cs_run(.cs_table()))
  placed <- run$capture_contigs$trim_path %in% c("esv_aligned", "esv_aligned_reverse_complement",
                                                 "primer_anchored", "primer_anchored_reverse_complement")
  expect_true(any(!placed))
  expect_true(all(is.na(run$capture_contigs$region_sequence[!placed])))
  expect_false(anyNA(run$capture_contigs$region_sequence[placed]))
  expect_true(all(nchar(run$capture_contigs$region_sequence[placed]) <
                    nchar(run$capture_contigs$contig_sequence[placed])))
})

test_that("the sequence table has one row per region sequence and a count column per sample", {
  .cs_skip()
  run <- suppressMessages(.cs_run(.cs_table()))
  tab <- .cs_read()
  sq <- run$capture_seq_df
  expect_identical(names(sq), c("sequence", "S1", "S2", "S3"))
  expect_equal(nrow(sq), 4L)  # contigs 1 and 6 share a region sequence
  shared <- sq[sq$sequence == run$capture_contigs$region_sequence[1], ]
  expect_equal(c(shared$S1, shared$S2), tab$rel_abund[c(1, 6)])
  expect_true(all(sq$S3 == 0))
  skip_if_not_installed("TaxaMatch")
  seq_df <- suppressWarnings(suppressMessages(TaxaMatch::read_sequence_table(sq)))
  expect_equal(sort(seq_df$abundance), sort(rowSums(sq[, c("S1", "S2", "S3")])))
})

test_that("counts come from n_umis when contig_umis is given, and from rel_abund (with a message) when not", {
  .cs_skip()
  umis <- utils::read.delim(file.path(.cs_extdata(), "capture_contigs_example_umis.tsv"), stringsAsFactors = FALSE)
  run_u <- suppressMessages(.cs_run(.cs_table(), contig_umis = .cs_umis()))
  expect_identical(attr(run_u$capture_seq_df, "count_col"), "n_umis")
  expect_equal(run_u$capture_contigs$count, as.numeric(umis$n_umis[match(run_u$capture_contigs$contig_name, umis$contig_name)]))
  expect_message(run_r <- .cs_run(.cs_table()), "rel_abund")
  expect_identical(attr(run_r$capture_seq_df, "count_col"), "rel_abund")
  expect_identical(unique(run_r$capture_region_summary$count_col), "rel_abund")
  expect_identical(unique(run_r$capture_region_summary$export_version), "fixture")
})

# --- refusals ---------------------------------------------------------------------------------------------------------

test_that("UMIs for only some contigs stop the run rather than mixing count columns", {
  .cs_skip()
  umis <- utils::read.delim(file.path(.cs_extdata(), "capture_contigs_example_umis.tsv"), stringsAsFactors = FALSE)
  assign("part_umis", umis[umis$sampleID != "S2", ], envir = globalenv())
  on.exit(rm("part_umis", envir = globalenv()), add = TRUE)
  expect_error(suppressMessages(.cs_run(.cs_table(), contig_umis = "part_umis")), "S2")
})

test_that("a table that mixes export versions stops", {
  .cs_skip()
  tab <- .cs_read()
  tab$baits_pkg_version[1] <- "1.16.0"
  assign("mixed_tab", tab, envir = globalenv())
  on.exit(rm("mixed_tab", envir = globalenv()), add = TRUE)
  expect_error(suppressMessages(.cs_run("mixed_tab")), "mixes export versions")
})

test_that("duplicate contig names stop", {
  .cs_skip()
  tab <- .cs_read()
  tab$contig_name[2] <- tab$contig_name[1]
  assign("dup_tab", tab, envir = globalenv())
  on.exit(rm("dup_tab", envir = globalenv()), add = TRUE)
  expect_error(suppressMessages(.cs_run("dup_tab")), "unique")
})

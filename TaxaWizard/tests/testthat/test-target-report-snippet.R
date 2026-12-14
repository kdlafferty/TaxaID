# The consensus_to_target_report snippet (consensus + posteriors -> target_report), run as a generated workflow runs it,
# on a synthetic consensus.

.tr_inst <- function() {
  root <- TaxaWizard:::.pack_find_repo_root()
  d <- if (!is.null(root)) file.path(root, "TaxaWizard", "inst") else ""
  if (!dir.exists(file.path(d, "graph", "snippets"))) d <- dirname(dirname(system.file("graph", "snippets", package = "TaxaWizard")))
  if (dir.exists(file.path(d, "graph", "snippets"))) d else ""
}

# --- graph ------------------------------------------------------------------------------------------------------------

test_that("the target-report edge is additive: every path to the existing outputs is unchanged", {
  .graph_env$graph <- NULL
  graph <- .load_graph()
  expect_true("target_report" %in% vapply(graph$nodes$outputs, `[[`, "", "id"))
  edge <- Filter(function(e) e$id == "consensus_to_target_report", graph$edges)
  expect_length(edge, 1L)
  expect_setequal(unlist(edge[[1]]$from), c("consensus", "posteriors"))
  expect_identical(edge[[1]]$to, "target_report")
  expect_identical(unlist(edge[[1]]$functions), "summarize_target_detections")

  without <- graph
  without$edges <- Filter(function(e) e$id != "consensus_to_target_report", graph$edges)
  without$nodes$outputs <- Filter(function(n) n$id != "target_report", graph$nodes$outputs)
  for (inp in c("sequences", "capture_contigs", "match_df")) {
    for (out in c("consensus", "flagged", "reviewed")) {
      expect_identical(.compute_paths(inp, out, graph = graph), .compute_paths(inp, out, graph = without),
                       info = paste(inp, out))
    }
  }
})

test_that("a path from capture contigs reaches the target report through the consensus", {
  .graph_env$graph <- NULL
  paths <- .compute_paths("capture_contigs", "target_report")
  expect_gt(length(paths), 0L)
  for (p in paths) {
    expect_identical(p$edges[1], "contigs_to_seq")
    expect_identical(p$edges[length(p$edges)], "consensus_to_target_report")
  }
})

# --- the snippet ------------------------------------------------------------------------------------------------------

test_that("the snippet calls summarize_target_detections() and returns one row per target with off-target rows", {
  skip_if(!nzchar(.tr_inst()), "TaxaWizard snippets not found")
  skip_if_not_installed("TaxaAssign")
  skip_if_not("summarize_target_detections" %in% getNamespaceExports("TaxaAssign"),
              "TaxaAssign without summarize_target_detections")
  snip <- paste(readLines(file.path(.tr_inst(), "graph", "snippets", "consensus_to_target_report.R"), warn = FALSE),
                collapse = "\n")
  fill <- list(consensus_var = "tr_cons", posterior_var = "tr_post", detections = "tr_det",
               replicate_kind = "\"technical\"", targets = "tr_targets", coverage = "NULL", hop_flags = "NULL")
  for (k in names(fill)) snip <- gsub(paste0("{{", k, "}}"), fill[[k]], snip, fixed = TRUE)
  expect_false(grepl("\\{\\{[a-zA-Z_0-9]+\\}\\}", snip))
  run <- new.env(parent = globalenv())
  run$tr_post <- data.frame(observation_id = c("o1", "o2"), taxon_name = c("Pisaster ochraceus", "Mytilus trossulus"),
                            taxon_name_rank = "species", hypothesis_type = "specific_candidate",
                            genus = c("Pisaster", "Mytilus"), posterior_point_est = 1, stringsAsFactors = FALSE)
  run$tr_cons <- data.frame(observation_id = c("o1", "o2"), consensus_taxon = c("Pisaster ochraceus", "Mytilus trossulus"),
                            consensus_rank = "species", consensus_hypothesis_type = "specific_candidate",
                            stringsAsFactors = FALSE)
  run$tr_det <- data.frame(observation_id = c("o1", "o2", "o1"), group_id = "composite",
                           replicate_id = c("lib1", "lib1", "lib2"), count = c(5, 3, 2))
  run$tr_targets <- data.frame(taxon_name = c("Pisaster ochraceus", "Pisaster giganteus"))
  utils::capture.output(suppressMessages(eval(parse(text = snip), envir = run)))
  rep <- run$target_report
  expect_identical(rep$status[rep$target_taxon == "Pisaster ochraceus"], "detected")
  expect_equal(rep$k_detected[rep$target_taxon == "Pisaster ochraceus"], 2L)
  expect_false(identical(rep$status[rep$target_taxon == "Pisaster giganteus"], "detected"))
  expect_identical(rep$target_taxon[!rep$in_target_list], "Mytilus trossulus")
})

# Tests for inst/TaxaID_Workflow_Template.R -- the repo's single-site workflow
# template, GENERATED from the workflow graph's snippets by
# TaxaWizard/inst/tools/build_workflow_template.R.
#
# WHY THESE EXIST. TaxaID has had two hand-written workflow templates and both
# sat unrunnable for months while looking maintained: the package-level one
# called seven functions archived in 2026-09-09 (retired 2026-09-15), and the
# canonical one fell behind on four subsystems (repaired 2026-09-17). Nothing
# compared either to the code it claimed to demonstrate. These tests are that
# comparison.

.tmpl_path <- function() {
  root <- TaxaWizard:::.pack_find_repo_root()
  if (is.null(root)) return(NULL)
  f <- file.path(root, "inst", "TaxaID_Workflow_Template.R")
  if (!file.exists(f)) return(NULL)
  f
}

test_that("the committed template has no unresolved placeholders", {
  f <- .tmpl_path()
  skip_if(is.null(f), "repo root or template not found (expected under R CMD check)")

  txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
  left <- unique(unlist(regmatches(txt, gregexpr("\\{\\{[a-zA-Z_0-9]+\\}\\}", txt))))
  expect_equal(left, character(0),
               info = paste("unsubstituted placeholders:", paste(left, collapse = ", ")))
})

test_that("the committed template parses", {
  f <- .tmpl_path()
  skip_if(is.null(f), "repo root or template not found")
  expect_silent(parse(f, keep.source = FALSE))
})

test_that("every Pkg::fn in the template is a real export", {
  # The failure mode that retired the last template: it called seven functions
  # that no longer existed anywhere.
  f <- .tmpl_path()
  skip_if(is.null(f), "repo root or template not found")

  reg <- workflow_registry()
  exports <- unlist(lapply(reg, function(p) vapply(p$functions, `[[`, "", "name")))
  txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
  calls <- unique(unlist(regmatches(txt, gregexpr("Taxa[A-Za-z]+::[A-Za-z_.0-9]+", txt))))
  calls <- calls[!grepl("^TaxaWizard::", calls)]
  # workflow_registry() lists functions; an exported data object (TaxaTools::standard_ranks) is a real export too,
  # so a name passes if the registry lists it or the package it names exports it
  is_export <- function(call) {
    pkg <- sub("::.*", "", call); nm <- sub(".*::", "", call)
    nm %in% exports || (requireNamespace(pkg, quietly = TRUE) && nm %in% getNamespaceExports(pkg))
  }
  bad <- calls[!vapply(calls, is_export, logical(1))]

  expect_equal(bad, character(0),
               info = paste("not exports of the package they name:", paste(bad, collapse = ", ")))
})

test_that("every named argument in the template is a real formal", {
  f <- .tmpl_path()
  skip_if(is.null(f), "repo root or template not found")

  reg <- workflow_registry()
  exprs <- parse(f, keep.source = FALSE)
  stale <- character()
  walk <- function(x) {
    if (is.call(x)) {
      head_call <- x[[1]]
      if (is.call(head_call) && identical(head_call[[1]], as.name("::")) &&
          as.character(head_call[[2]]) %in% names(reg)) {
        pkg <- as.character(head_call[[2]]); fn <- as.character(head_call[[3]])
        entry <- Filter(function(z) z$name == fn, reg[[pkg]]$functions)
        if (length(entry)) {
          formals_ok <- vapply(entry[[1]]$params, `[[`, "", "name")
          given <- names(as.list(x))[-1]; given <- given[nzchar(given)]
          if (!"..." %in% formals_ok) {
            d <- setdiff(given, formals_ok)
            if (length(d)) {
              stale <<- c(stale, sprintf("%s::%s(%s)", pkg, fn, paste(d, collapse = ", ")))
            }
          }
        }
      }
      rest <- as.list(x)[-1]
      for (i in seq_along(rest)) {
        if (!identical(rest[[i]], quote(expr = ))) walk(rest[[i]])
      }
    }
  }
  for (e in exprs) walk(e)

  expect_equal(unique(stale), character(0),
               info = paste("arguments absent from the real formals:",
                            paste(unique(stale), collapse = "; ")))
})

# Collect every call to `Pkg::fn` (fn in `fns`) in a parsed file, by AST walk.
.template_calls <- function(f, pkg, fns) {
  exprs <- parse(f, keep.source = FALSE)
  found <- list()
  walk <- function(x) {
    if (is.call(x)) {
      h <- x[[1]]
      if (is.call(h) && identical(h[[1]], as.name("::")) &&
          identical(as.character(h[[2]]), pkg) && as.character(h[[3]]) %in% fns) {
        found[[length(found) + 1L]] <<- x
      }
      rest <- as.list(x)[-1]
      for (i in seq_along(rest)) {
        if (!identical(rest[[i]], quote(expr = ))) walk(rest[[i]])
      }
    }
  }
  for (e in exprs) walk(e)
  found
}

test_that("every taxonomy lookup in the template passes input_rank", {
  # A bare name is not a key: without the name's own rank, a coarse-rank name
  # resolves to whichever homonym the backbone returns first (a class-rank
  # name to a flagellate genus). A renamed or unknown argument is caught by the
  # formals test above; an argument the template simply omits is caught here.
  f <- .tmpl_path()
  skip_if(is.null(f), "repo root or template not found")

  calls <- .template_calls(f, "TaxaTools", c("verify_taxon_names", "fill_higher_ranks"))
  expect_gt(length(calls), 0L)  # sanity: the walk found the calls it guards
  missing <- vapply(calls, function(cl) {
    !"input_rank" %in% names(as.list(cl))
  }, logical(1))
  expect_false(any(missing),
               info = paste(sum(missing), "taxonomy lookup call(s) without input_rank"))
  # The retired fill_higher_ranks(ranks =) spelling is fill_ranks now.
  old <- vapply(calls, function(cl) "ranks" %in% names(as.list(cl)), logical(1))
  expect_false(any(old), info = "fill_higher_ranks() argument was renamed fill_ranks")
})

test_that("input_rank is never read from the stamped taxon_name_rank column", {
  # The priors' taxon_name_rank is stamped "species" on every row so that
  # join_priors() has a non-NA key; it is not an observation of rank. Fed to
  # input_rank it would assert species for a genus-rank name, which selects a
  # homonym node without consulting decisions and weakens the lineage gate.
  f <- .tmpl_path()
  skip_if(is.null(f), "repo root or template not found")

  calls <- .template_calls(f, "TaxaTools", c("verify_taxon_names", "fill_higher_ranks"))
  reads_stamp <- vapply(calls, function(cl) {
    arg <- as.list(cl)[["input_rank"]]
    !is.null(arg) && "taxon_name_rank" %in% all.names(arg)
  }, logical(1))
  expect_false(any(reads_stamp),
               info = paste(sum(reads_stamp), "lookup call(s) take input_rank from taxon_name_rank"))
})

test_that("every posterior_consensus() call in the template names its consensus_method", {
  f <- .tmpl_path()
  skip_if(is.null(f), "repo root or template not found")

  calls <- .template_calls(f, "TaxaAssign", "posterior_consensus")
  expect_gt(length(calls), 0L)
  has <- vapply(calls, function(cl) "consensus_method" %in% names(as.list(cl)), logical(1))
  expect_true(all(has),
              info = paste(sum(!has), "posterior_consensus() call(s) rely on the default method"))
})

test_that("every review_assignments() call in the template passes the fit columns", {
  f <- .tmpl_path()
  skip_if(is.null(f), "repo root or template not found")

  calls <- .template_calls(f, "TaxaFlag", "review_assignments")
  expect_gt(length(calls), 0L)
  has <- vapply(calls, function(cl) {
    all(c("poor_absolute_fit_col", "best_identity_col") %in% names(as.list(cl)))
  }, logical(1))
  expect_true(all(has))
})

test_that("the committed template is what the generator currently produces", {
  # The strongest guard: a snippet change that never reached the template fails
  # here rather than silently making the template wrong. This is what neither
  # previous template had.
  root <- TaxaWizard:::.pack_find_repo_root()
  skip_if(is.null(root), "repo root not found")
  gen <- file.path(root, "TaxaWizard", "inst", "tools", "build_workflow_template.R")
  committed <- file.path(root, "inst", "TaxaID_Workflow_Template.R")
  skip_if(!file.exists(committed), "template not found")
  # Deliberately no skip_on_cran(): these packages are never submitted to
  # CRAN, and this is the file's strongest guard -- a bare testthat::test_file()
  # run (no NOT_CRAN env var set) would otherwise silently skip it instead of
  # running or failing, exactly the failure mode this test exists to prevent.
  if (!file.exists(gen)) {
    fail(paste0(
      "generator script not found at ", gen, " -- it ships inside ",
      "TaxaWizard/inst/tools/ and its absence here (with a repo root and a ",
      "committed template both found) means something moved it or the ",
      "package tree is broken, not that the check should be skipped."
    ))
  }

  out <- tempfile("tmpl_", fileext = ".R")
  on.exit(unlink(out), add = TRUE)
  # Set the variables in THIS process and let the child inherit them.
  # system2(env=) builds an `env VAR=val` prefix without quoting, so a value
  # containing a space -- which every path under "My Drive" does -- breaks the
  # command outright.
  old_env <- Sys.getenv(c("TAXAID_ROOT", "TAXAID_TEMPLATE_OUT"), unset = NA)
  Sys.setenv(TAXAID_ROOT = root, TAXAID_TEMPLATE_OUT = out)
  on.exit({
    for (nm in names(old_env)) {
      if (is.na(old_env[[nm]])) Sys.unsetenv(nm) else do.call(Sys.setenv, stats::setNames(list(old_env[[nm]]), nm))
    }
  }, add = TRUE)

  rscript <- file.path(R.home("bin"), "Rscript")
  res <- suppressWarnings(system2(rscript, shQuote(gen), stdout = TRUE, stderr = TRUE))
  # A guard that cannot run must fail loudly, not disappear as a skip: this
  # is the same class of failure as the generator erroring outright (e.g. on
  # "Placeholders used by a snippet but absent from CONFIG/DATAFLOW"), and a
  # silent skip here would have hidden exactly that error the last time it
  # happened.
  if (!file.exists(out)) {
    fail(paste("generator could not run in a subprocess:", paste(utils::tail(res, 3), collapse = " | ")))
  } else {
    expect_identical(
      paste(readLines(committed, warn = FALSE), collapse = "\n"),
      paste(readLines(out, warn = FALSE), collapse = "\n"),
      info = "template is stale -- run: Rscript TaxaWizard/inst/tools/build_workflow_template.R"
    )
  }
})

test_that("every {{placeholder}} used by a CANONICAL_PATH snippet is declared in CONFIG or DATAFLOW", {
  # This is the generator's own build-time guard ("Placeholders used by a
  # snippet but absent from CONFIG/DATAFLOW"), pinned as a real testthat
  # assertion too, so drift is caught at `devtools::test()` time even if
  # nobody happens to run the generator script by hand.
  #
  # Scoped to CANONICAL_PATH deliberately, not every snippet the graph has:
  # CONFIG/DATAFLOW exist ONLY to deterministically fill the one canonical
  # single-site template this generator produces. Every OTHER snippet (used
  # by the interactive conversational assistant for a different route) has
  # its `{{placeholder}}` tokens filled a completely different way -- shown
  # to the LLM as reference text (see graph.R's "{{SNIPPETS}}" prompt-pack
  # substitution) for it to write real values into during the conversation,
  # never substituted by this package's own R code at all. Asserting
  # CONFIG/DATAFLOW coverage over EVERY snippet would be checking an
  # invariant that was never true by design (confirmed: dozens of
  # legitimately-uncovered placeholders in birdnet_to_match.R,
  # run_to_report.R, and others) -- not a drift to catch.
  root <- TaxaWizard:::.pack_find_repo_root()
  skip_if(is.null(root), "repo root not found")
  gen <- file.path(root, "TaxaWizard", "inst", "tools", "build_workflow_template.R")
  snippets_dir <- file.path(root, "TaxaWizard", "inst", "graph", "snippets")
  skip_if(!file.exists(gen) || !dir.exists(snippets_dir), "generator or snippets dir not found")

  # Extract CANONICAL_PATH/CONFIG/DATAFLOW straight from the generator's own
  # source, without running its graph-walking/file-writing side effects:
  # only the top-level assignment expressions that define them are
  # evaluated.
  gen_exprs <- parse(gen, keep.source = FALSE)
  env <- new.env()
  for (e in as.list(gen_exprs)) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) &&
        is.name(e[[2]]) &&
        as.character(e[[2]]) %in% c("CONFIG", "DATAFLOW", "CANONICAL_PATH")) {
      eval(e, envir = env)
    }
  }
  declared <- union(names(env$CONFIG), names(env$DATAFLOW))
  expect_gt(length(declared), 0L) # sanity: the extraction above actually worked
  expect_gt(length(env$CANONICAL_PATH), 0L)

  snippet_files <- file.path(snippets_dir, paste0(env$CANONICAL_PATH, ".R"))
  expect_true(all(file.exists(snippet_files)))

  missing_by_file <- list()
  for (f in snippet_files) {
    txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
    ph <- unique(gsub("[{}]", "", unlist(
      regmatches(txt, gregexpr("\\{\\{[a-zA-Z_0-9]+\\}\\}", txt))
    )))
    missing <- setdiff(ph, declared)
    if (length(missing) > 0L) {
      missing_by_file[[basename(f)]] <- missing
    }
  }

  expect_equal(missing_by_file, list(),
    info = paste(
      "CANONICAL_PATH snippet placeholder(s) missing from CONFIG/DATAFLOW:",
      paste(sprintf(
        "%s: %s", names(missing_by_file),
        vapply(missing_by_file, paste, "", collapse = ", ")
      ), collapse = "; ")
    )
  )
})

# --- GBIF key handling -------------------------------------------------------
# Both failures guarded here shipped in the generated template: the occurrence
# step passed get_keys_from_context()'s RESULT TABLE where an integer vector
# was required (as.integer() on a data frame is an error, so the step could not
# run), and nothing ever inspected matchType, so an unresolved or fuzzily
# matched taxon reached the fetch -- where an NA key is dropped silently and a
# FUZZY or HIGHERRANK key returns another taxon's records.

test_that("the template passes a usageKey vector to fetch_gbif_occurrences, not the key table", {
  f <- .tmpl_path()
  skip_if(is.null(f), "repo root or template not found")
  txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
  skip_if_not(grepl("get_keys_from_context", txt, fixed = TRUE),
              "this template does not fetch GBIF occurrences")

  # The variable get_keys_from_context() is assigned to.
  m <- regmatches(txt, regexpr(
    "[A-Za-z_.][A-Za-z_.0-9]*[ \t]*<-[ \t]*TaxaFetch::get_keys_from_context", txt))
  expect_length(m, 1L)
  v <- sub("[ \t]*<-.*", "", m)
  expect_true(nzchar(v))

  # It must be subset by usageKey before use ...
  expect_true(grepl(paste0(v, "$usageKey"), txt, fixed = TRUE))
  # ... and the table itself must never be handed to the fetch, which would
  # raise "'list' object cannot be coerced to type 'integer'".
  expect_false(grepl(paste0("keys[ \t]*=[ \t]*", v, "[ \t]*(,|\\))"), txt))
})

test_that("the template refuses a GBIF key that did not resolve exactly, before fetching", {
  f <- .tmpl_path()
  skip_if(is.null(f), "repo root or template not found")
  txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
  skip_if_not(grepl("get_keys_from_context", txt, fixed = TRUE),
              "this template does not fetch GBIF occurrences")

  expect_true(grepl("matchType", txt, fixed = TRUE))
  # An ALLOWLIST: the guard must accept only EXACT, so a matchType value GBIF
  # adds later stops the run instead of passing because nobody named it. A
  # blacklist of known-bad values cannot do that, and this assertion is what
  # stops anyone quietly turning it back into one.
  expect_true(grepl('%in% "EXACT"', txt, fixed = TRUE))
  expect_false(grepl('c("NONE", "FUZZY", "HIGHERRANK", "LOOKUP_RECOVERED")',
                     txt, fixed = TRUE))
  # An unresolved key is caught too, not left to be dropped silently.
  expect_true(grepl("is.na(key_matches$usageKey)", txt, fixed = TRUE))

  # The check must come BEFORE the request, or it guards nothing.
  #
  # Compare the guard against the CALL by PARSING, not by string position.
  # Every string-matching form of this assertion has been wrong: the snippet
  # explains in comments why fetch_gbif_occurrences() takes the usageKey
  # column and that it drops NA keys silently, so the bare name occurs in
  # prose ABOVE the guard, and even matching the namespaced form only works
  # for as long as no comment writes it that way. getParseData() excludes
  # comment tokens by construction, finds a call however it is namespaced, and
  # cannot be fooled by prose at all.
  pd <- utils::getParseData(parse(text = txt, keep.source = TRUE))
  call_ln <- suppressWarnings(min(
    pd$line1[pd$token == "SYMBOL_FUNCTION_CALL" & pd$text == "fetch_gbif_occurrences"]
  ))
  guard_ln <- suppressWarnings(min(
    pd$line1[pd$token == "STR_CONST" &
      grepl("did not resolve to a trustworthy", pd$text, fixed = TRUE)]
  ))
  expect_true(is.finite(call_ln))
  expect_true(is.finite(guard_ln))
  expect_lt(guard_ln, call_ln)
})

# Run the generator into a temp file and return its lines (skips without a repository; fails if it cannot run).
.gen_template_lines <- function() {
  root <- TaxaWizard:::.pack_find_repo_root()
  testthat::skip_if(is.null(root), "repo root not found")
  gen <- file.path(root, "TaxaWizard", "inst", "tools", "build_workflow_template.R")
  testthat::skip_if(!file.exists(gen), "generator not found")
  out <- tempfile("tmpl_gen_", fileext = ".R")
  old_env <- Sys.getenv(c("TAXAID_ROOT", "TAXAID_TEMPLATE_OUT"), unset = NA)
  Sys.setenv(TAXAID_ROOT = root, TAXAID_TEMPLATE_OUT = out)
  on.exit({
    unlink(out)
    for (nm in names(old_env)) {
      if (is.na(old_env[[nm]])) Sys.unsetenv(nm) else do.call(Sys.setenv, stats::setNames(list(old_env[[nm]]), nm))
    }
  }, add = TRUE)
  res <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(gen), stdout = TRUE, stderr = TRUE))
  if (!file.exists(out)) testthat::fail(paste("generator could not run:", paste(utils::tail(res, 3), collapse = " | ")))
  readLines(out, warn = FALSE)
}

test_that("every step binds its output node to the object its snippet produces", {
  # A step's output node (taxa, reference_matrix, consensus, ...) must be bound to the object its snippet ends with.
  # Binding a node to itself left `taxa` and `reference_matrix` unset when a snippet ended with taxa_df or ref_matrix,
  # and gave the review step the round-1 `consensus` when post_to_consensus ended with consensus_final.
  tl <- .gen_template_lines()
  starts <- grep("^# STEP [0-9]+ of [0-9]+ -- ", tl)
  expect_gt(length(starts), 0L)
  ends <- c(starts[-1] - 1L, length(tl))
  for (k in seq_along(starts)) {
    blk <- tl[starts[k]:ends[k]]
    to <- trimws(strsplit(sub(".*->", "", grep("^#   edge: ", blk, value = TRUE)[1]), "+", fixed = TRUE)[[1]][1])
    code <- trimws(grep("^\\s*(#|$)", blk, value = TRUE, invert = TRUE))
    j <- max(grep(sprintf("^%s <- [A-Za-z.][A-Za-z0-9._]*$", to), code))
    expect_identical(code[j], paste(to, "<-", code[j - 1L]), info = blk[1])
  }
})

test_that("objects a step looks up with exists() are cleared before step 1, and the prior step passes no registry", {
  # A step that asks exists("x") must see only an x this run built: the template clears every such name first. The
  # prior step runs before the registry exists, so it passes none (an earlier run's registry would otherwise be used).
  tl <- .gen_template_lines()
  s1 <- grep("^# STEP 1 of ", tl)
  body <- paste(tl[s1:length(tl)], collapse = "\n")
  looked_up <- unique(sub('^exists\\("(.*)"\\)$', "\\1", regmatches(body, gregexpr('exists\\("[A-Za-z.][A-Za-z0-9._]*"\\)', body))[[1]]))
  expect_gt(length(looked_up), 0L)
  pre <- tl[seq_len(s1 - 1L)]
  rm_line <- grep("^\\.cleared <- intersect\\(c\\(", pre, value = TRUE)
  expect_length(rm_line, 1L)
  cleared <- eval(parse(text = sub("^\\.cleared <- intersect\\((c\\(.*\\)), ls\\(\\)\\)$", "\\1", rm_line[1])))
  expect_true(any(grepl("^rm\\(list = \\.cleared\\)$", pre)))
  expect_true(any(grepl("message(\"Cleared from the session before step 1", pre, fixed = TRUE)))   # never silent
  expect_true(all(looked_up %in% cleared), info = paste("not cleared:", paste(setdiff(looked_up, cleared), collapse = ", ")))
  pr <- grep("^# STEP [0-9]+ of [0-9]+ -- ", tl); k <- grep("edge: dist_to_priors_by_group", tl)
  blk <- tl[k:(min(pr[pr > k], length(tl) + 1L) - 1L)]
  expect_false(any(grepl("registry\\s*=", blk)), info = "the prior step passes a registry")
})

# --- wizard-routes (Kevin 12-30 "1a"): the pool-key step and the name-links step ---------------------------------------
# The pool is requested by GBIF's own family KEY of every candidate genus (TaxaFetch::pool_family_keys(), with the
# family-gap check check_pool_family_coverage()) BEFORE the occurrence fetch; names are linked across references, pool
# and surveys (TaxaTools::taxaid_name_links()), the priors split among each group's candidates
# (taxaid_split_prior_mass()) and the likelihoods relabelled (taxaid_link_names()) BEFORE join_priors(), which takes no
# name groups: that two-step is the supported route in 1.0. Each guard below is run on a planted template too (the steps
# removed, or the name-links step moved after join_priors()), where it must report the defect.

# Problems with the two routes in a template's text: character(0) when both are present and in order. Read by parsing
# (comment and string text cannot satisfy it); each call's FIRST line is compared.
.wr_route_problems <- function(txt) {
  pd <- utils::getParseData(parse(text = txt, keep.source = TRUE))
  at <- function(fn) suppressWarnings(min(pd$line1[pd$token == "SYMBOL_FUNCTION_CALL" & pd$text == fn]))
  str <- function(s) any(pd$token == "STR_CONST" & pd$text == paste0('"', s, '"'))
  out <- character(0)
  need <- c("pool_family_keys", "check_pool_family_coverage", "fetch_gbif_occurrences", "estimate_kernel_priors",
            "taxaid_name_links", "taxaid_split_prior_mass", "taxaid_link_names", "build_taxon_registry", "join_priors",
            "posterior_consensus")
  ln <- vapply(need, at, numeric(1))
  if (any(!is.finite(ln))) out <- c(out, paste("not called:", paste(need[!is.finite(ln)], collapse = ", ")))
  before <- function(a, b) {
    if (is.finite(ln[[a]]) && is.finite(ln[[b]]) && !(ln[[a]] < ln[[b]])) out <<- c(out, sprintf("%s is not before %s", a, b))
  }
  before("pool_family_keys", "check_pool_family_coverage"); before("check_pool_family_coverage", "fetch_gbif_occurrences")
  before("estimate_kernel_priors", "taxaid_name_links"); before("taxaid_name_links", "taxaid_split_prior_mass")
  before("taxaid_split_prior_mass", "join_priors"); before("taxaid_name_links", "taxaid_link_names")
  before("taxaid_link_names", "join_priors"); before("taxaid_link_names", "build_taxon_registry")
  # the placed statuses, the unplaced list and the not-pooled prior rows are read
  for (s in c("ok", "ok_genus_key", "ok_via_species", "ok_via_species_genus_changed", "pool_family_unresolved", "invalid_prior_rows"))
    if (!str(s)) out <- c(out, paste("string not in the template code:", s))
  out
}

# The template's lines without the step block of edge `eid` (from its banner to the next step's banner).
.wr_drop_step <- function(tl, eid) {
  st <- grep("^# STEP [0-9]+ of [0-9]+ -- ", tl); k <- grep(paste0("^#   edge: ", eid, " "), tl)
  if (length(k) != 1L) stop("no single step for edge ", eid, call. = FALSE)
  a <- max(st[st < k]) - 1L; nx <- st[st > k]; b <- if (length(nx)) min(nx) - 2L else length(tl) - 4L
  tl[-(a:b)]
}

test_that("the template chooses pool family keys before the fetch, and links names -> splits priors -> relabels before join_priors()", {
  f <- .tmpl_path()
  skip_if(is.null(f), "repo root or template not found")
  tl <- readLines(f, warn = FALSE)
  expect_identical(.wr_route_problems(paste(tl, collapse = "\n")), character(0))
  # the step banners in order: pool keys right before the fetch; name links after the priors, before the registry
  eds <- sub("^#   edge: ([a-z_]+) .*", "\\1", grep("^#   edge: ", tl, value = TRUE))
  expect_identical(match("taxa_to_pool_keys", eds) + 1L, match("taxa_to_occ", eds))
  expect_identical(match("tables_to_name_links", eds) - 1L, match("dist_to_priors_by_group", eds))
  expect_identical(match("tables_to_name_links", eds) + 1L, match("tables_to_registry", eds))
  # the later steps read the links as name_groups
  for (cl in c(.template_calls(f, "TaxaAssign", "posterior_consensus"), .template_calls(f, "TaxaLikely", "evaluate_likelihoods")))
    expect_true("name_groups" %in% names(as.list(cl)), info = deparse(cl[[1]]))
  # the template says the two-step is the supported route in 1.0
  expect_true(any(grepl("SUPPORTED ROUTE IN 1.0", tl, fixed = TRUE)))
})

test_that("PLANTED: the route guard fails with either step removed, or with the name-links step after join_priors()", {
  f <- .tmpl_path()
  skip_if(is.null(f), "repo root or template not found")
  tl <- readLines(f, warn = FALSE)
  p1 <- .wr_route_problems(paste(.wr_drop_step(tl, "taxa_to_pool_keys"), collapse = "\n"))
  expect_true(any(grepl("not called:.*pool_family_keys", p1)), info = paste(p1, collapse = " | "))
  p2 <- .wr_route_problems(paste(.wr_drop_step(tl, "tables_to_name_links"), collapse = "\n"))
  expect_true(any(grepl("not called:.*taxaid_name_links", p2)), info = paste(p2, collapse = " | "))
  p3 <- .wr_route_problems(paste(.wr_drop_step(.wr_drop_step(tl, "taxa_to_pool_keys"), "tables_to_name_links"), collapse = "\n"))
  expect_true(all(c("pool_family_keys", "taxaid_split_prior_mass") %in% unlist(strsplit(sub("^not called: ", "", p3[1]), ", "))))
  # moved: the name-links block placed after the posterior step's block
  st <- grep("^# STEP [0-9]+ of [0-9]+ -- ", tl); k <- grep("^#   edge: tables_to_name_links ", tl)
  a <- max(st[st < k]) - 1L; b <- min(st[st > k]) - 2L
  rest <- tl[-(a:b)]; kp <- grep("^#   edge: post_to_consensus ", rest); sp <- grep("^# STEP [0-9]+ of [0-9]+ -- ", rest)
  cut <- min(sp[sp > kp]) - 2L
  moved <- c(rest[seq_len(cut)], tl[a:b], rest[(cut + 1L):length(rest)])
  p4 <- .wr_route_problems(paste(moved, collapse = "\n"))
  expect_true("taxaid_split_prior_mass is not before join_priors" %in% p4, info = paste(p4, collapse = " | "))
  expect_true("taxaid_link_names is not before join_priors" %in% p4)
})

test_that("the generator's path runs taxa_to_pool_keys before taxa_to_occ, and tables_to_name_links between the priors and the registry", {
  root <- TaxaWizard:::.pack_find_repo_root()
  skip_if(is.null(root), "repo root not found")
  gen <- file.path(root, "TaxaWizard", "inst", "tools", "build_workflow_template.R")
  skip_if(!file.exists(gen), "generator not found")
  env <- new.env()
  for (e in as.list(parse(gen, keep.source = FALSE))) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) && as.character(e[[2]]) %in% "CANONICAL_PATH") eval(e, envir = env)
  }
  cp <- env$CANONICAL_PATH
  expect_identical(match("taxa_to_pool_keys", cp) + 1L, match("taxa_to_occ", cp))
  expect_gt(match("tables_to_name_links", cp), match("dist_to_priors_by_group", cp))
  expect_lt(match("tables_to_name_links", cp), match("tables_to_registry", cp))
  expect_lt(match("tables_to_name_links", cp), match("lik_prior_to_post", cp))
})

# The two new snippets and taxa_to_occ, replayed as the template runs them (placeholders from the generator's own
# CONFIG/DATAFLOW), with the network functions mocked.
.wr_snippet <- function(eid, over = list(), input = NULL) {
  root <- TaxaWizard:::.pack_find_repo_root()
  testthat::skip_if(is.null(root), "repo root not found")
  gen <- file.path(root, "TaxaWizard", "inst", "tools", "build_workflow_template.R")
  env <- new.env()
  for (e in as.list(parse(gen, keep.source = FALSE))) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) &&
        as.character(e[[2]]) %in% c("CONFIG", "DATAFLOW")) eval(e, envir = env)
  }
  txt <- paste(readLines(file.path(root, "TaxaWizard", "inst", "graph", "snippets", paste0(eid, ".R")), warn = FALSE), collapse = "\n")
  for (k in unique(gsub("[{}]", "", unlist(regmatches(txt, gregexpr("\\{\\{[a-zA-Z_0-9]+\\}\\}", txt)))))) {
    v <- over[[k]] %||% (if (identical(k, "input_var")) input else if (k %in% names(env$DATAFLOW)) env$DATAFLOW[[k]] else env$CONFIG[[k]][[1]])
    txt <- gsub(paste0("{{", k, "}}"), v, txt, fixed = TRUE)
  }
  parse(text = txt)
}
.wr_taxa <- function() data.frame(
  kingdom = "Animalia", phylum = "Chordata", family = c("Serranidae", "Serranidae", "Gobiidae", "Gobiidae", "Nofamilidae", NA, "Embiotocidae"),
  genus = c("Epinephelus", "Epinephelus", "Lepidogobius", "Lepidogobius", "Nogenus", NA, "Embiotoca"),
  species = c("Epinephelus itajara", "Epinephelus labriformis", "Lepidogobius lepidus", NA, NA, NA, "Embiotoca jacksoni"),
  taxon_name = c("Epinephelus itajara", "Epinephelus labriformis", "Lepidogobius lepidus", "Lepidogobius", "Nogenus", "Perciformes", "Embiotoca jacksoni"),
  stringsAsFactors = FALSE)
# pool_family_keys(), mocked: records its input; Nogenus unplaced; Lepidogobius placed by its genus key (no FAMILY entry)
.wr_pfk <- function(seen) function(genus_df, cache_dir = NULL) {
  seen$input <- genus_df
  st <- c(Epinephelus = "ok", Lepidogobius = "ok_genus_key", Nogenus = "no_match", Embiotoca = "ok_via_species")
  out <- genus_df
  out$pool_family_status <- unname(st[out$genus])
  out$genus_key <- ifelse(out$pool_family_status == "no_match", NA, paste0("G", seq_len(nrow(out))))
  out$family <- ifelse(out$genus == "Epinephelus", "Epinephelidae", ifelse(out$genus == "Embiotoca", "Embiotocidae", NA))
  out$family_key <- ifelse(out$genus == "Epinephelus", "F1", ifelse(out$genus == "Embiotoca", "F2", ifelse(out$genus == "Lepidogobius", out$genus_key, NA)))
  bad <- out[out$pool_family_status == "no_match", c("genus", "pool_family_status"), drop = FALSE]
  attr(out, "pool_family_unresolved") <- bad
  if (nrow(bad)) warning(structure(class = c("taxaid_pool_family_unresolved", "warning", "condition"),
                                   list(message = "1 genus unplaced", call = NULL)))
  out
}
.wr_cov <- function(seen) function(pool_keys, requested_keys, geometry = NULL) {
  seen$cov <- list(pool_keys = pool_keys, requested = requested_keys, geometry = geometry)
  pool_keys$coverage <- "family_requested"; pool_keys$n_in_geometry <- NA_integer_; invisible(pool_keys)
}

test_that("taxa_to_pool_keys: context, lineage_family and up to 3 binomials go in; an unplaced genus stops unless allowed", {
  skip_if_not(requireNamespace("TaxaFetch", quietly = TRUE) && "pool_family_keys" %in% getNamespaceExports("TaxaFetch"), "TaxaFetch without pool_family_keys")
  seen <- new.env()
  testthat::local_mocked_bindings(pool_family_keys = .wr_pfk(seen), check_pool_family_coverage = .wr_cov(seen), .package = "TaxaFetch")
  run <- new.env(parent = globalenv()); run$taxa <- .wr_taxa()
  # default allow list (none): Nogenus stops the run, named with its status
  expect_error(suppressMessages(eval(.wr_snippet("taxa_to_pool_keys", list(taxonomy_cache_dir = "NULL", pool_unresolved_allow = "character(0)", lat = "0", lon = "0", search_radius_deg = "2"), "taxa"), envir = run)),
               "Nogenus \\(no_match\\)")
  inp <- seen$input
  expect_identical(sort(inp$genus), c("Embiotoca", "Epinephelus", "Lepidogobius", "Nogenus"))
  expect_true(all(c("kingdom", "phylum", "lineage_family", "species") %in% names(inp)))
  expect_identical(inp$species[inp$genus == "Epinephelus"], "Epinephelus itajara;Epinephelus labriformis")
  expect_identical(inp$lineage_family[inp$genus == "Epinephelus"], "Serranidae")
  expect_true(is.na(inp$species[inp$genus == "Nogenus"]))
  # allowed: the placed statuses are kept (ok, ok_genus_key, ok_via_species), the unplaced list saved, the check run on them
  run2 <- new.env(parent = globalenv()); run2$taxa <- .wr_taxa()
  suppressMessages(eval(.wr_snippet("taxa_to_pool_keys", list(taxonomy_cache_dir = "NULL", pool_unresolved_allow = '"Nogenus"', lat = "0", lon = "0", search_radius_deg = "2"), "taxa"), envir = run2))
  expect_identical(sort(run2$pool_keys$genus), c("Embiotoca", "Epinephelus", "Lepidogobius"))
  expect_identical(run2$pool_family_unresolved$genus, "Nogenus")
  expect_identical(sort(seen$cov$requested), sort(c("F1", "F2", run2$pool_keys$genus_key[run2$pool_keys$genus == "Lepidogobius"])))
  expect_match(seen$cov$geometry, "^POLYGON")
})

test_that("taxa_to_occ requests the placed genera by family key and the rest by their own key; without pool_keys, own keys only", {
  skip_if_not(requireNamespace("TaxaFetch", quietly = TRUE) && "pool_family_keys" %in% getNamespaceExports("TaxaFetch"), "TaxaFetch without pool_family_keys")
  seen <- new.env()
  km <- function(hierarchy_df, return_keys = FALSE, cache_dir = NULL) {
    data.frame(hierarchy_df, usageKey = paste0("K", seq_len(nrow(hierarchy_df))), matchType = "EXACT", stringsAsFactors = FALSE)
  }
  testthat::local_mocked_bindings(
    get_keys_from_context = km,
    fetch_gbif_occurrences = function(keys, ...) { seen$keys <- keys; data.frame(taxon_name = character(0)) },
    filter_gbif_quality = function(x, ...) x, dedupe_occurrences = function(x, ...) x, .package = "TaxaFetch")
  code <- .wr_snippet("taxa_to_occ", list(taxonomy_cache_dir = "NULL", gbif_cache_dir = "NULL", lat = "0", lon = "0", search_radius_deg = "2",
                                          year_range = '"2000,2020"', gbif_limit = "NULL"), "taxa")
  run <- new.env(parent = globalenv()); run$taxa <- .wr_taxa()
  run$pool_keys <- data.frame(genus = c("Epinephelus", "Embiotoca", "Lepidogobius"), family_key = c("F1", "F2", "G3"), stringsAsFactors = FALSE)
  suppressMessages(eval(code, envir = run))
  # Nogenus (allowed, unplaced) row 5 and the order-level row 6 keep their own keys; no species key beside its family's
  expect_identical(sort(seen$keys), sort(c("F1", "F2", "G3", "K5", "K6")))
  run0 <- new.env(parent = globalenv()); run0$taxa <- .wr_taxa()
  suppressMessages(eval(code, envir = run0))
  expect_identical(sort(seen$keys), sort(paste0("K", 1:7)))
})

test_that("tables_to_name_links splits the priors and relabels the likelihoods to one label, reporting the rows it cannot pool", {
  skip_if_not(requireNamespace("TaxaTools", quietly = TRUE) && all(c("taxaid_split_prior_mass", "taxaid_link_names") %in% getNamespaceExports("TaxaTools")),
              "TaxaTools without name_links")
  seen <- new.env()
  links <- data.frame(name = c("Pelvetia fastigiata", "Silvetia compressa", "Ulva lactuca"), group = c("Silvetia compressa", "Silvetia compressa", "Ulva lactuca"),
                      candidate = c("Silvetia compressa", "Silvetia compressa", "Ulva lactuca"), stringsAsFactors = FALSE)
  testthat::local_mocked_bindings(taxaid_name_links = function(names, ...) { seen$names <- names; links }, .package = "TaxaTools")
  run <- new.env(parent = globalenv())
  run$reference_df <- data.frame(species = c("Pelvetia fastigiata", "Ulva lactuca"))
  run$std_occurrences <- data.frame(taxon_name = c("Silvetia compressa", "Ulva lactuca"))
  run$likelihoods <- data.frame(observation_id = "o1", taxon_name = c("Pelvetia fastigiata", "Ulva lactuca"), taxon_name_rank = "species")
  run$priors <- data.frame(taxon_name = c("Pelvetia fastigiata", "Silvetia compressa", "Ulva lactuca", NA), grid_id = "S1", main_habitat = "marine",
                           sampling_group = "algae", prior_branch = c(rep("kernel_estimated", 3), "resident_undetected"),
                           alpha = c(1, 2, 1, 1), beta = c(9, 8, 9, 9), taxon_name_rank = "species", stringsAsFactors = FALSE)
  run$SITE_CHECKLIST <- data.frame(taxon_name = "Ulva lactuca")
  suppressMessages(eval(.wr_snippet("tables_to_name_links", list(taxonomy_cache_dir = "NULL", name_reference_authority = '"ncbi"',
                                                          name_decisions = "NULL", sampling_group_col = '"sampling_group"')), envir = run))
  expect_identical(seen$names, c("Pelvetia fastigiata", "Silvetia compressa", "Ulva lactuca"))
  pr <- run$priors
  sil <- pr[pr$taxon_name %in% "Silvetia compressa", , drop = FALSE]
  expect_identical(nrow(sil), 1L)                                              # the two names' mass pooled under one label
  expect_equal(sil$alpha / (sil$alpha + sil$beta), 0.3)
  expect_identical(run$likelihoods$taxon_name, c("Silvetia compressa", "Ulva lactuca"))
  expect_identical(run$likelihoods$taxon_name_verbatim, c("Pelvetia fastigiata", "Ulva lactuca"))
  expect_true(all(stats::na.omit(run$likelihoods$taxon_name) %in% pr$taxon_name))  # join_priors() meets one label
  expect_identical(run$prior_rows_not_pooled$cause, "NA name")                 # the unnamed row, passed through and reported
  expect_identical(sum(is.na(pr$taxon_name)), 1L)
  expect_identical(run$name_links, links)
})

# GBIF_LIMIT caps records PER KEY (a whole family under the pool step): a capped key must warn, never truncate silently.
.wr_occ_run <- function(records, totals, limit = "3") {
  seen <- new.env(); seen$urls <- character(0)
  testthat::local_mocked_bindings(
    get_keys_from_context = function(hierarchy_df, return_keys = FALSE, cache_dir = NULL)
      data.frame(hierarchy_df, usageKey = paste0("K", seq_len(nrow(hierarchy_df))), matchType = "EXACT", stringsAsFactors = FALSE),
    fetch_gbif_occurrences = function(keys, ...) records,
    filter_gbif_quality = function(x, ...) x, dedupe_occurrences = function(x, ...) x, .package = "TaxaFetch", .env = parent.frame())
  testthat::local_mocked_bindings(
    fromJSON = function(txt, ...) { seen$urls <- c(seen$urls, txt); k <- sub("^.*[?&]taxonKey=([^&]+).*$", "\\1", txt); list(count = totals[[k]]) },
    .package = "jsonlite", .env = parent.frame())
  run <- new.env(parent = globalenv())
  run$taxa <- data.frame(kingdom = "Animalia", genus = c("Epinephelus", "Embiotoca"), species = c("Epinephelus itajara", "Embiotoca jacksoni"),
                         taxon_name = c("Epinephelus itajara", "Embiotoca jacksoni"), stringsAsFactors = FALSE)
  run$pool_keys <- data.frame(genus = c("Epinephelus", "Embiotoca"), family_key = c("F1", "F2"), stringsAsFactors = FALSE)
  code <- .wr_snippet("taxa_to_occ", list(taxonomy_cache_dir = "NULL", gbif_cache_dir = "NULL", lat = "0", lon = "0", search_radius_deg = "2",
                                          year_range = '"2000,2020"', gbif_limit = limit), "taxa")
  list(run = run, code = code, seen = seen)
}
.wr_recs <- function(n1, n2) data.frame(taxonKey = c(rep("S1", n1), rep("S2", n2)), familyKey = c(rep("F1", n1), rep("F2", n2)),
                                        genusKey = c(rep("G1", n1), rep("G2", n2)), stringsAsFactors = FALSE)

test_that("PLANTED: a family key that returned GBIF_LIMIT records and holds more raises taxaid_gbif_limit_capped with its GBIF total", {
  skip_if_not(requireNamespace("TaxaFetch", quietly = TRUE) && "pool_family_keys" %in% getNamespaceExports("TaxaFetch"), "TaxaFetch without pool_family_keys")
  skip_if_not_installed("jsonlite")
  x <- .wr_occ_run(.wr_recs(3, 1), list(F1 = 120L, F2 = 1L))
  w <- expect_warning(suppressMessages(eval(x$code, envir = x$run)), class = "taxaid_gbif_limit_capped")
  expect_identical(w$capped$key, "F1")
  expect_identical(w$capped$gbif_total, 120L)
  expect_match(conditionMessage(w), "F1 \\(GBIF total 120\\)")
  expect_match(conditionMessage(w), "download_gbif_occurrences", fixed = TRUE)
  expect_identical(x$run$gbif_capped_keys$key, "F1")
  expect_identical(attr(x$run$occurrences, "capped_keys"), "F1")
  expect_identical(attr(x$run$occurrences, "report_params")$capped_keys$key, "F1")
  expect_length(x$seen$urls, 1L)                                    # only the key at the limit is counted
  expect_match(x$seen$urls, "checklistKey=", fixed = TRUE)
  expect_match(x$seen$urls, "limit=0", fixed = TRUE)
})

test_that("uncapped keys, and a key at the limit whose GBIF total is the limit, raise no cap warning", {
  skip_if_not(requireNamespace("TaxaFetch", quietly = TRUE) && "pool_family_keys" %in% getNamespaceExports("TaxaFetch"), "TaxaFetch without pool_family_keys")
  skip_if_not_installed("jsonlite")
  x <- .wr_occ_run(.wr_recs(2, 1), list(F1 = 2L, F2 = 1L))
  expect_no_warning(suppressMessages(eval(x$code, envir = x$run)))
  expect_identical(nrow(x$run$gbif_capped_keys), 0L)
  expect_length(x$seen$urls, 0L)                                    # nothing at the limit: no count request
  y <- .wr_occ_run(.wr_recs(3, 1), list(F1 = 3L, F2 = 1L))           # at the limit, and GBIF holds exactly that many
  expect_no_warning(suppressMessages(eval(y$code, envir = y$run)))
  expect_identical(nrow(y$run$gbif_capped_keys), 0L)
  expect_length(y$seen$urls, 1L)
  z <- .wr_occ_run(.wr_recs(3, 1), list(F1 = 120L, F2 = 1L), limit = "NULL")   # GBIF_LIMIT = NULL: no cap, no check
  expect_no_warning(suppressMessages(eval(z$code, envir = z$run)))
  expect_length(z$seen$urls, 0L)
})

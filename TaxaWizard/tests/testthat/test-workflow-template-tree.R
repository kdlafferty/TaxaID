# The workflow template and the habitat tree (SPEC_habitat_tree_v1.1 step 9, §4.3; Kevin 12-17 "y": new users get the realm-level tree,
# weighting off). Section 0 gains HABITAT_TREE (default TaxaHabitat::default_habitat_tree), HABITAT_LEVEL (1: realm only, one level-1
# prompt per chunk), SITE_NODES (tolower(SITE_HABITAT): the realm's node id), SITE_MIX (NULL: weighting off), and two derived
# constants: SITE_STRATUM (the site's node ids with a tree, SITE_HABITAT without) and SITE_KEY (one label: habitat_site_key() with a
# tree, SITE_HABITAT without), plus a check that SITE_NODES are node ids of HABITAT_TREE. Every line the tree adds carries the marker
# "[habitat tree]". FAITHFUL PIN: dropping those lines and reading SITE_STRATUM / SITE_KEY as SITE_HABITAT gives today's template
# byte for byte (fixtures/workflow_template_flat_pin.R, committed at 32682cc7), so HABITAT_TREE = NULL restores the flat run exactly
# (every new argument is then NULL, the function default). Function defaults stay flat.
.tmpl9 <- function() {
  root <- TaxaWizard:::.pack_find_repo_root()
  if (is.null(root)) return(NULL)
  f <- file.path(root, "inst", "TaxaID_Workflow_Template.R")
  if (file.exists(f)) f else NULL
}
.sec0 <- function(lines) {                       # Section 0 code: from the CONFIGURATION banner to `sequences <- SEQUENCES`
  a <- grep("^# 0\\.  CONFIGURATION", lines); b <- grep("^sequences <- SEQUENCES$", lines)
  lines[(a + 1L):(b - 1L)]
}

test_that("FAITHFUL PIN: without the [habitat tree] lines, and with SITE_STRATUM / SITE_KEY read as SITE_HABITAT, the template is today's", {
  f <- .tmpl9(); skip_if(is.null(f), "repo root or template not found (expected under R CMD check)")
  now <- readLines(f, warn = FALSE)
  expect_true(any(grepl("[habitat tree]", now, fixed = TRUE)))                 # the tree lines exist (else the pin proves nothing)
  flat <- now[!grepl("[habitat tree]", now, fixed = TRUE)]
  flat <- gsub("\\bSITE_(STRATUM|KEY)\\b", "SITE_HABITAT", flat)
  pin <- readLines(testthat::test_path("fixtures", "workflow_template_flat_pin.R"), warn = FALSE)
  expect_identical(flat, pin)
})

test_that("the default renders the realm-level tree: Section 0 constants and the tree arguments in the habitat and prior steps", {
  f <- .tmpl9(); skip_if(is.null(f), "repo root or template not found (expected under R CMD check)")
  txt <- readLines(f, warn = FALSE)
  for (re in c("^HABITAT_TREE +<- TaxaHabitat::default_habitat_tree ", "^HABITAT_LEVEL +<- 1 ", "^SITE_MIX +<- NULL ",
               "^SITE_NODES +<- tolower\\(SITE_HABITAT\\) ", "^SITE_STRATUM +<- ", "^SITE_KEY +<- "))
    expect_true(any(grepl(re, txt)), info = re)
  one <- paste(txt, collapse = "\n")
  for (fn in c("build_habitat_lookup", "assign_habitat_biological", "calibrate_kernel_bandwidth", "estimate_kernel_priors")) {
    # the tree argument sits right after the call's first argument, before any nested parenthesis (snippets align "=")
    expect_true(grepl(paste0(fn, "\\([^)]*habitat_tree +="), one), info = fn)
  }
  expect_match(one, "main_habitat = SITE_KEY", fixed = TRUE)                      # the posterior's site label = the priors' label
})

test_that("Section 0 evaluates: default -> SITE_STRATUM 'marine', SITE_KEY 'marine', a level-1 tree of 4 realms; NULL tree -> flat 'Marine'", {
  f <- .tmpl9(); skip_if(is.null(f), "repo root or template not found (expected under R CMD check)")
  s0 <- .sec0(readLines(f, warn = FALSE))
  e <- new.env(); eval(parse(text = s0), envir = e)
  expect_identical(e$SITE_STRATUM, "marine"); expect_identical(e$SITE_KEY, "marine")
  expect_identical(sort(e$HABITAT_TREE_USED$node_id), c("estuarine", "freshwater", "marine", "terrestrial"))
  e2 <- new.env(); eval(parse(text = sub("^HABITAT_TREE( +)<- TaxaHabitat::default_habitat_tree", "HABITAT_TREE\\1<- NULL", s0)), envir = e2)
  expect_identical(e2$SITE_STRATUM, "Marine"); expect_identical(e2$SITE_KEY, "Marine"); expect_null(e2$HABITAT_TREE_USED)
})

test_that("Section 0 stops with a clear message when SITE_NODES are not node ids of HABITAT_TREE (e.g. SITE_HABITAT 'Estuarine Bay')", {
  f <- .tmpl9(); skip_if(is.null(f), "repo root or template not found (expected under R CMD check)")
  s0 <- sub('^SITE_HABITAT( +)<- "Marine"', 'SITE_HABITAT\\1<- "Estuarine Bay"', .sec0(readLines(f, warn = FALSE)))
  expect_error(eval(parse(text = s0), envir = new.env()), "SITE_NODES must be node ids of HABITAT_TREE.*estuarine.*default_habitat_tree\\$node_id")
  # with the tree off, the flat label is free text again
  s0n <- sub("^HABITAT_TREE( +)<- TaxaHabitat::default_habitat_tree", "HABITAT_TREE\\1<- NULL", s0)
  expect_silent(eval(parse(text = s0n), envir = new.env()))
})

# review_prompt_template(): the exact, versioned prompt template per mode and
# data type, so a paper can publish what the expert was asked (USGS AI-use
# disclosure). The hash it reports is the one every expert-review output row
# carries, so a published template can be matched to the rows it produced.

test_that("one template per mode and data type, versioned and hashed", {
  seen <- character(0)
  for (mode in c("observation", "list", "assign")) {
    for (dt in c("eDNA", "acoustic", "image")) {
      t <- review_prompt_template(mode, dt)
      expect_type(t, "character")
      expect_length(t, 1L)
      expect_identical(attr(t, "template_version"), "expert-v1")
      expect_identical(attr(t, "mode"), mode)
      expect_identical(attr(t, "data_type"), dt)
      expect_identical(attr(t, "template_hash"), TaxaFlag:::.review_cache_hash(as.vector(t)))
      # ASCII only: the hash is over code points, and a published prompt
      # should not depend on an encoding.
      expect_true(all(utf8ToInt(t) < 128L), info = paste(mode, dt))
      # The study-specific parts are placeholders, filled per call.
      expect_match(t, "{{CONTEXT}}", fixed = TRUE)
      expect_match(t, "{{DATA_DETAILS}}", fixed = TRUE)
      expect_match(t, "{{ITEMS}}", fixed = TRUE)
      # Nothing that identifies a method or carries a pipeline quantity.
      expect_false(grepl("posterior|TaxaID|likelihood", t, ignore.case = TRUE), info = paste(mode, dt))
      seen <- c(seen, attr(t, "template_hash"))
    }
  }
  expect_identical(length(unique(seen)), 9L)
})

test_that("each mode asks for its own answer fields", {
  obs <- review_prompt_template("observation", "eDNA")
  lst <- review_prompt_template("list", "eDNA")
  asg <- review_prompt_template("assign", "eDNA")
  for (t in list(obs, lst)) {
    for (a in c('"keep"', '"remove"', '"coarsen"', '"replace"', '"local_knowledge"', '"evidence"')) {
      expect_match(t, a, fixed = TRUE)
    }
  }
  expect_match(lst, "{{ANSWER_IDS}}", fixed = TRUE)
  expect_match(lst, "{{LIST_HEADER}}", fixed = TRUE)
  expect_false(grepl('"action"', asg, fixed = TRUE))
  expect_match(asg, '"source"', fixed = TRUE)
  expect_match(asg, "or null to report nothing", fixed = TRUE)
  # The data type changes the evidence description.
  expect_false(identical(
    review_prompt_template("assign", "eDNA"), review_prompt_template("assign", "image")
  ))
  expect_match(review_prompt_template("assign", "acoustic"), "sound", fixed = TRUE)
})

test_that("bad mode or data type is an error; data_type has no default", {
  expect_error(review_prompt_template("review", "eDNA"), "should be one of")
  expect_error(review_prompt_template("observation", "sequence"), "data_type")
  expect_error(review_prompt_template("observation"), "data_type")
})

test_that("every placeholder in a template is filled in the prompt actually sent", {
  m <- .er_keep_all()
  review_assignments(.er_calls(),
    taxon_col = "taxon", taxon_rank_col = "rank", site_col = "Site",
    context = .er_ctx, data_type = "eDNA", llm_fn = m$fn,
    pause_seconds = 0, verbose = FALSE, action_set = TRUE
  )
  expect_false(grepl("{{", m$state$prompts[[1]], fixed = TRUE))
  # The sent prompt is the template with the placeholders replaced: every
  # fixed line of the template appears in it verbatim.
  t <- review_prompt_template("observation", "eDNA")
  fixed_lines <- grep("{{", strsplit(t, "\n", fixed = TRUE)[[1]], fixed = TRUE, invert = TRUE, value = TRUE)
  fixed_lines <- fixed_lines[nzchar(fixed_lines)]
  sent <- strsplit(m$state$prompts[[1]], "\n", fixed = TRUE)[[1]]
  expect_true(all(fixed_lines %in% sent))
})

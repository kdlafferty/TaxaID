# ==============================================================================
# expert_review.R
# Expert review as an action set (keep / remove / coarsen / replace), the
# site-list mode, the stand-alone expert assigner, and the exported prompt
# templates. Added for 1.0 rc2 (handoff PROPOSAL_package_expert_review,
# 2026-12-15).
#
# Nothing here runs unless a caller asks for it: review_assignments() reaches
# this file only with action_set = TRUE or mode = "list", and expert_assign()
# and review_prompt_template() are new. The probability review that
# review_assignments() runs by default does not use any of it (its prompt,
# cache key and columns are pinned by test-review_assignments_sites.R and
# test-expert_review_defaults_unchanged.R).
#
# LLM calls go through the caller's llm_fn only (TaxaTools::call_api() by
# default), with the same caps as review_assignments(): items per call,
# max_tokens, max_retries, and a per-item cache whose full key is verified on
# read. Everything the model returns is treated as data: parsed with
# jsonlite, never evaluated, checked field by field against a closed
# vocabulary, and stripped of control characters.
# ==============================================================================

.expert_template_version <- "expert-v1"
.expert_actions <- c("keep", "remove", "coarsen", "replace")
.expert_sources <- c("evidence", "local_knowledge")
.expert_data_types <- c("eDNA", "acoustic", "image")

# Evidence columns whose NAMES say they carry a pipeline quantity. The expert
# must never be shown a posterior, a prior or a flag (proposal items 4 and 6),
# so naming one in evidence_cols is an error rather than a silent send.
.expert_forbidden_evidence <- "posterior|prior|plausib|consensus|likelihood|theta|lambda|flag|taxaid"


# ------------------------------------------------------------------------------
# Argument checks shared by review_assignments() and expert_assign()
# ------------------------------------------------------------------------------

#' @noRd
.expert_check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(sprintf("'%s' must be TRUE or FALSE.", name), call. = FALSE)
  }
  invisible(x)
}

#' @noRd
.expert_check_data_type <- function(data_type) {
  if (!is.character(data_type) || length(data_type) != 1L ||
    !data_type %in% .expert_data_types) {
    stop(sprintf(
      "'data_type' must be one of: %s",
      paste(.expert_data_types, collapse = ", ")
    ), call. = FALSE)
  }
  data_type
}

#' @noRd
.expert_check_count <- function(x, name, min = 1L) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x) ||
    x < min || x != round(x)) {
    stop(sprintf("'%s' must be one whole number of at least %d.", name, min),
      call. = FALSE
    )
  }
  as.integer(x)
}

#' Validate data_details: NULL, or a named list of single values
#'
#' Returns NULL or a named character vector, in the caller's order. The values
#' are facts about how the data were produced (marker, amplicon length,
#' platform; call type; view or life stage), shown verbatim in a fixed block.
#' @noRd
.expert_validate_data_details <- function(data_details) {
  if (is.null(data_details)) {
    return(NULL)
  }
  if (!is.list(data_details) || is.data.frame(data_details)) {
    stop("'data_details' must be NULL or a named list, e.g. list(marker = \"12S\").",
      call. = FALSE
    )
  }
  if (length(data_details) == 0L) {
    stop("'data_details' is an empty list; pass NULL for no data details.",
      call. = FALSE
    )
  }
  nm <- names(data_details)
  if (is.null(nm) || anyNA(nm) || any(!nzchar(trimws(nm)))) {
    stop("'data_details' must be a named list: every element needs a name.",
      call. = FALSE
    )
  }
  if (anyDuplicated(nm)) {
    stop(sprintf(
      "'data_details' names must be unique; duplicated: %s.",
      paste(unique(nm[duplicated(nm)]), collapse = ", ")
    ), call. = FALSE)
  }
  vals <- vapply(seq_along(data_details), function(i) {
    v <- data_details[[i]]
    if (!is.atomic(v) || length(v) != 1L || is.na(v)) {
      stop(sprintf(
        "'data_details$%s' must be a single value (one string, number or TRUE/FALSE), not NA.",
        nm[i]
      ), call. = FALSE)
    }
    v <- if (is.numeric(v)) .expert_fmt_num(v) else as.character(v)
    v <- .expert_clean_text(v, 200L)
    if (!nzchar(trimws(v))) {
      stop(sprintf("'data_details$%s' is an empty string.", nm[i]), call. = FALSE)
    }
    v
  }, character(1))
  stats::setNames(vals, .expert_clean_text(trimws(nm), 60L))
}

#' The data_details block as it appears in a prompt
#' @noRd
.expert_details_block <- function(dd) {
  if (is.null(dd)) {
    return("DATA DETAILS: none supplied")
  }
  paste0(
    "DATA DETAILS (facts about how the data were produced):\n",
    paste0("  ", names(dd), ": ", unname(dd), collapse = "\n"), "\n"
  )
}

#' The data_details as a cache-key component
#' @noRd
.expert_details_key <- function(dd) {
  if (is.null(dd)) {
    return("")
  }
  paste(names(dd), unname(dd), sep = "=", collapse = "|")
}

#' Insert the data_details block into review_assignments()'s probability prompt
#'
#' Used only when data_details is supplied: with NULL the prompt is returned
#' unchanged, so the default prompt stays byte-identical. The block goes
#' immediately before the TASK paragraph, after the study context (and the
#' site and notation blocks, when present).
#' @noRd
.add_data_details_block <- function(prompt, data_details) {
  if (is.null(data_details)) {
    return(prompt)
  }
  anchor <- "TASK: Review each taxon below"
  pos <- regexpr(anchor, prompt, fixed = TRUE)
  if (pos < 0L) {
    stop("internal: the data_details anchor was not found in the review prompt.",
      call. = FALSE
    )
  }
  paste0(
    substr(prompt, 1L, pos - 1L), .expert_details_block(data_details), "\n",
    substr(prompt, pos, nchar(prompt))
  )
}


# ------------------------------------------------------------------------------
# Text helpers
# ------------------------------------------------------------------------------

#' One number as prompt text: no padding, no scientific notation
#' @noRd
.expert_fmt_num <- function(v) {
  vapply(v, function(x) {
    if (is.na(x)) {
      return("NA")
    }
    format(round(x, 4), scientific = FALSE, trim = TRUE, digits = 15)
  }, character(1), USE.NAMES = FALSE)
}

#' Strip control characters and cap the length of text from data or the model
#' @noRd
.expert_clean_text <- function(x, max_chars) {
  x <- gsub("[[:cntrl:]]+", " ", x)
  long <- !is.na(x) & nchar(x) > max_chars
  x[long] <- substr(x[long], 1L, max_chars)
  x
}

#' Fill a template's {{PLACEHOLDERS}} in one pass
#'
#' One pass, so a filled value that happens to contain "{{...}}" (a taxon name
#' in a user's table, say) is never itself substituted.
#' @noRd
.expert_fill <- function(template, values) {
  m <- gregexpr("\\{\\{[A-Z_]+\\}\\}", template)
  keys <- regmatches(template, m)[[1]]
  if (length(keys) == 0L) {
    return(template)
  }
  parts <- regmatches(template, m, invert = TRUE)[[1]]
  nm <- gsub("[{}]", "", keys)
  miss <- setdiff(unique(nm), names(values))
  if (length(miss)) {
    stop("internal: template placeholder(s) with no value: ",
      paste(miss, collapse = ", "),
      call. = FALSE
    )
  }
  out <- parts[1L]
  for (i in seq_along(keys)) out <- paste0(out, values[[nm[i]]], parts[i + 1L])
  out
}


# ------------------------------------------------------------------------------
# Templates (exported through review_prompt_template())
#
# Every word below is part of the question. The template hash is part of every
# cache key and of every output row, so any edit here is a miss for every
# cached answer and is visible in the output, with no hand-bumped token. Keep
# the text ASCII.
# ------------------------------------------------------------------------------

#' @noRd
.expert_data_kind <- function(data_type) {
  switch(data_type,
    eDNA = "DNA sequence",
    acoustic = "sound recording",
    image = "image"
  )
}

#' @noRd
.expert_evidence_text <- function(data_type) {
  switch(data_type,
    eDNA = paste0(
      "Each observation is one DNA sequence (for example an ASV or OTU) compared ",
      "against a reference library. The sequence itself is not shown. Each ",
      "evidence line gives a reference taxon and the raw match statistics, for ",
      "example identity (percent identity to that reference), coverage (percent ",
      "of the query covered by the alignment) and score (the alignment score)."
    ),
    acoustic = paste0(
      "Each observation is one sound recording or detected call, scored by a ",
      "classifier. The sound itself is not shown. Each evidence line gives a ",
      "candidate taxon and the classifier's raw scores for it."
    ),
    image = paste0(
      "Each observation is one image, scored by a classifier. The image itself ",
      "is not shown. Each evidence line gives a candidate taxon and the ",
      "classifier's raw scores for it."
    )
  )
}

#' @noRd
.expert_contaminant_text <- function(data_type) {
  switch(data_type,
    eDNA = paste0(
      "Human and common food or laboratory species (for example Homo sapiens, ",
      "Bos taurus, Sus scrofa, Gallus gallus) are frequent contaminants in DNA work."
    ),
    acoustic = paste0(
      "Human voices, handler noise, domestic animals and vehicles are frequent ",
      "false detections in sound recordings."
    ),
    image = paste0(
      "Handlers during camera setup and domestic animals are frequent false ",
      "detections in camera images."
    )
  )
}

.expert_rank_words <- "kingdom, phylum, class, order, family, genus or species"

#' @noRd
.expert_action_fields <- function(id_example) {
  paste0(
    "ACTIONS (choose exactly one for each name):\n",
    '  "keep": report the name as given, at its rank.\n',
    '  "remove": report nothing for this name, for example a likely contaminant ',
    "or an identification with no plausible taxon behind it.\n",
    '  "coarsen": report a coarser group that contains the name, for example ',
    "its genus or family, when the name is more precise than the evidence or ",
    "your knowledge of the study area supports.\n",
    '  "replace": report a different taxon, at any rank, when another taxon is ',
    "the better identification, for example a local relative of a taxon that ",
    "does not occur here. It need not appear in the evidence.\n\n",
    "Return ONLY a JSON array with one object per name you are asked to ",
    "answer -- no markdown fences, no text before or after. Each object has ",
    "these fields:\n",
    '  "id": the bracketed id given before the name, e.g. "', id_example, '",\n',
    '  "action": one of "keep", "remove", "coarsen", "replace",\n',
    '  "taxon": the scientific name to report after the action: the given ',
    "name for keep, the coarser group for coarsen, the new taxon for replace, ",
    "null for remove,\n",
    '  "rank": the rank of that taxon (', .expert_rank_words, "), null for remove,\n",
    '  "source": for replace only, "evidence" if the new taxon appears in the ',
    'evidence shown for that name, "local_knowledge" if it does not; null ',
    "for the other actions,\n",
    '  "confidence": your probability, from 0 to 1 with two decimals, that the ',
    "reported result is correct,\n",
    '  "reason": one short sentence\n'
  )
}

#' @noRd
.expert_common_guidelines <- function(data_type) {
  paste0(
    "GUIDELINES:\n",
    "- The names come from an identification method that is not named. Judge ",
    "each one on the study context and the evidence shown, not on how it was ",
    "produced.\n",
    "- ", .expert_contaminant_text(data_type), "\n",
    "- A name you cannot place in the study area is not by itself grounds for ",
    "remove: prefer coarsen or replace when a related taxon is plausible here.\n",
    "- Use accepted scientific names. Do not invent names.\n"
  )
}

#' @noRd
.expert_header <- function(data_type) {
  paste0(
    "You are an expert field biologist and taxonomist reviewing ",
    "identifications made from ", .expert_data_kind(data_type), " data.\n\n",
    "STUDY CONTEXT:\n{{CONTEXT}}\n\n",
    "{{DATA_DETAILS}}\n\n"
  )
}

#' The template for one mode and data type, placeholders unfilled
#' @noRd
.expert_template <- function(mode, data_type) {
  switch(mode,
    observation = paste0(
      .expert_header(data_type),
      "TASK: Each line below is one identification that a method reported: a ",
      "name at a rank, with the site where it was detected and the evidence ",
      "behind it where those are given. Decide what a careful expert would ",
      "report for each one.\n\n",
      "EVIDENCE: ", .expert_evidence_text(data_type), "\n\n",
      .expert_action_fields("E1"), "\n",
      .expert_common_guidelines(data_type), "\n",
      "IDENTIFICATIONS TO REVIEW:\n{{ITEMS}}\n"
    ),
    list = paste0(
      .expert_header(data_type),
      "TASK: The list below is every name one method reported for ",
      "{{LIST_HEADER}}, with its count where one was supplied. Review the list ",
      "as a whole, as an expert curating a species list for that place would: ",
      "a name can be judged against the others on the list, for example a ",
      "name that duplicates another at a coarser rank, or a relative that is ",
      "the likelier member of its group here. Answer for each id listed under ",
      "NAMES TO ANSWER. The evidence for a name is the list itself.\n\n",
      .expert_action_fields("L1"), "\n",
      .expert_common_guidelines(data_type), "\n",
      "LIST:\n{{ITEMS}}\n\n",
      "NAMES TO ANSWER: {{ANSWER_IDS}}\n"
    ),
    assign = paste0(
      .expert_header(data_type),
      "TASK: For each observation below, name the taxon you would report, at ",
      "the finest rank that the evidence and your knowledge of the study area ",
      "support, or report nothing. You are the identifier: there is no earlier ",
      "call to review.\n\n",
      "EVIDENCE: ", .expert_evidence_text(data_type), " The candidates are ",
      "ordered by their first score, best first.\n\n",
      "Return ONLY a JSON array with one object per observation -- no markdown ",
      "fences, no text before or after. Each object has these fields:\n",
      '  "id": the bracketed id given before the observation, e.g. "O1",\n',
      '  "taxon": the scientific name you would report, or null to report nothing,\n',
      '  "rank": its rank (', .expert_rank_words, "), or null,\n",
      '  "source": "evidence" if the taxon is one of the candidates listed for ',
      'that observation or a group containing them, "local_knowledge" if it is ',
      "not; null when you report nothing,\n",
      '  "confidence": your probability, from 0 to 1 with two decimals, that ',
      "the reported result is correct,\n",
      '  "reason": one short sentence\n\n',
      "GUIDELINES:\n",
      "- A strong match to a taxon that does not occur in the study area may ",
      "point to a local relative that is missing from the reference. You may ",
      'name that relative, with source "local_knowledge".\n',
      "- When the candidates cannot be told apart, report the group that ",
      "contains them rather than choosing one.\n",
      "- ", .expert_contaminant_text(data_type), "\n",
      "- Use accepted scientific names. Do not invent names.\n\n",
      "OBSERVATIONS:\n{{ITEMS}}\n"
    )
  )
}

#' Prompt Templates for Expert Review
#'
#' Returns the exact prompt template that [review_assignments()] (with
#' `action_set = TRUE` or `mode = "list"`) and [expert_assign()] send, for one
#' mode and data type, so that what the expert was asked can be published
#' with the results (for example under the USGS AI-use disclosure guidance).
#'
#' The study-specific parts are placeholders, filled per call:
#' `{{CONTEXT}}` (geography, habitat, date, target group, marker and data
#' type), `{{DATA_DETAILS}}` (the `data_details` block, or "DATA DETAILS:
#' none supplied"), `{{ITEMS}}` (the names, lists or observations, each with a
#' bracketed id), and in list mode `{{LIST_HEADER}}` (the site, or "the whole
#' study") and `{{ANSWER_IDS}}`. Everything else is sent verbatim.
#'
#' The template carries no method name and no pipeline quantity. The probability
#' review that [review_assignments()] runs by default is assembled per batch
#' from the notes each batch carries, so it has no fixed template; the exact
#' prompts of a run are in `attr(result, "llm_prompts")`, as they are for
#' these modes too.
#'
#' @param mode One of `"observation"` (per-observation review with the action
#'   set, `review_assignments(action_set = TRUE)`), `"list"` (site-list
#'   review, `review_assignments(mode = "list")`) or `"assign"`
#'   ([expert_assign()]).
#' @param data_type One of `"eDNA"` (sequence data), `"acoustic"` (sound) or
#'   `"image"`, as in [review_assignments()]. Required. It changes the
#'   description of the evidence and the contaminant guidance.
#' @return A character string, the template, with attributes
#'   `template_version` (currently `"expert-v1"`), `template_hash` (the value
#'   in every output row's `expert_prompt_hash` column), `mode` and
#'   `data_type`. The hash is base-R arithmetic over the template's code
#'   points, so it does not move with a dependency's version.
#' @seealso [review_assignments()], [expert_assign()]
#' @export
#' @examples
#' cat(review_prompt_template("assign", "eDNA"))
#' attr(review_prompt_template("list", "image"), "template_hash")
review_prompt_template <- function(mode = c("observation", "list", "assign"),
                                   data_type) {
  mode <- match.arg(mode)
  if (missing(data_type)) {
    stop("'data_type' is required: one of ", paste(.expert_data_types, collapse = ", "),
      call. = FALSE
    )
  }
  data_type <- .expert_check_data_type(data_type)
  tpl <- .expert_template(mode, data_type)
  hash <- .review_cache_hash(tpl)
  attr(tpl, "template_version") <- .expert_template_version
  attr(tpl, "template_hash") <- hash
  attr(tpl, "mode") <- mode
  attr(tpl, "data_type") <- data_type
  tpl
}


# ------------------------------------------------------------------------------
# Prompt pieces
# ------------------------------------------------------------------------------

#' The {{CONTEXT}} lines
#' @noRd
.expert_context_lines <- function(ctx, target_group, marker, data_type) {
  .one <- function(x) {
    if (is.null(x)) return(NULL)
    x <- as.character(x)[1L]
    if (is.na(x) || !nzchar(trimws(x))) NULL else .expert_clean_text(trimws(x), 500L)
  }
  lines <- c(
    if (!is.null(.one(ctx$geography))) paste0("GEOGRAPHY: ", .one(ctx$geography)),
    if (!is.null(.one(ctx$habitat))) paste0("HABITAT: ", .one(ctx$habitat)),
    if (!is.null(.one(ctx$date))) paste0("DATE: ", .one(ctx$date)),
    if (!is.null(.one(target_group))) paste0("TARGET GROUP: ", .one(target_group)),
    if (!is.null(.one(marker))) paste0("MARKER / METHOD: ", .one(marker)),
    paste0("DATA TYPE: ", data_type)
  )
  paste(lines, collapse = "\n")
}

#' "site: X", with coordinates when a sites table was supplied
#' @noRd
.expert_site_text <- function(site, sites) {
  if (is.na(site)) {
    return(NA_character_)
  }
  if (!is.null(sites)) {
    k <- match(site, sites$site)
    if (!is.na(k)) {
      return(sprintf("%s (lat %.2f, lon %.2f)", site, sites$lat[k], sites$lon[k]))
    }
  }
  site
}

#' Render the evidence table into one text block per observation
#'
#' Only `taxon_col` and the evidence columns present are ever read, so every
#' other column of `ev` (a posterior, a method label) stays out of the prompt
#' by construction. Within an observation the hits are ordered by the first
#' evidence column present, best (largest) first, then by taxon, and the first
#' `top_n` are kept.
#' @return list(text = named character, names = named list of lower-cased hit
#'   names, n = named integer), all named by observation id.
#' @noRd
.expert_evidence_blocks <- function(ev, observation_col, taxon_col,
                                    evidence_cols, top_n, what) {
  if (!is.data.frame(ev)) {
    stop(sprintf("'%s' must be a data frame.", what), call. = FALSE)
  }
  if (!is.character(evidence_cols) || length(evidence_cols) == 0L ||
    anyNA(evidence_cols)) {
    stop("'evidence_cols' must be a non-empty character vector of column names.",
      call. = FALSE
    )
  }
  bad <- evidence_cols[grepl(.expert_forbidden_evidence, evidence_cols, ignore.case = TRUE)]
  if (length(bad)) {
    stop(sprintf(paste0(
      "'evidence_cols' names %s, which reads as a pipeline quantity (a posterior, ",
      "prior, flag or consensus). The expert is shown raw evidence only: the ",
      "match or classifier scores."
    ), paste(sQuote(bad, FALSE), collapse = ", ")), call. = FALSE)
  }
  miss <- setdiff(c(observation_col, taxon_col), names(ev))
  if (length(miss)) {
    stop(sprintf(
      "'%s' is missing column(s): %s.", what, paste(miss, collapse = ", ")
    ), call. = FALSE)
  }
  cols <- intersect(evidence_cols, names(ev))
  if (length(cols) == 0L) {
    stop(sprintf(
      "'%s' has none of the evidence columns: %s.", what,
      paste(evidence_cols, collapse = ", ")
    ), call. = FALSE)
  }
  tx <- as.character(ev[[taxon_col]])
  ob <- as.character(ev[[observation_col]])
  keep <- !is.na(tx) & nzchar(trimws(tx)) & !is.na(ob)
  ev <- ev[keep, , drop = FALSE]
  tx <- .expert_clean_text(trimws(tx[keep]), 200L)
  ob <- ob[keep]
  if (length(ob) == 0L) {
    return(list(text = character(0), names = list(), n = integer(0)))
  }
  first <- ev[[cols[1L]]]
  ord <- if (is.numeric(first)) {
    order(ob, -first, tx, method = "radix")
  } else {
    order(ob, tx, method = "radix")
  }
  ev <- ev[ord, , drop = FALSE]
  tx <- tx[ord]
  ob <- ob[ord]
  rank_in <- stats::ave(seq_along(ob), ob, FUN = seq_along)
  sel <- rank_in <= top_n
  ev <- ev[sel, , drop = FALSE]
  tx <- tx[sel]
  ob <- ob[sel]
  rank_in <- rank_in[sel]
  vals <- lapply(cols, function(cn) {
    v <- ev[[cn]]
    if (is.numeric(v)) .expert_fmt_num(v) else .expert_clean_text(as.character(v), 100L)
  })
  stats_txt <- do.call(paste, c(
    lapply(seq_along(cols), function(j) paste0(cols[j], "=", vals[[j]])),
    list(sep = " | ")
  ))
  lines <- sprintf("    %d. %s | %s", as.integer(rank_in), tx, stats_txt)
  # Hit names, and any lineage the hit table carries (genus, family, ...), so
  # the code can check whether a named taxon is among the evidence.
  lin_cols <- intersect(TaxaTools::standard_ranks, names(ev))
  lin <- if (length(lin_cols)) {
    do.call(cbind, lapply(lin_cols, function(cn) as.character(ev[[cn]])))
  } else {
    NULL
  }
  idx <- split(seq_along(ob), factor(ob, levels = unique(ob)))
  list(
    text = vapply(idx, function(i) paste(lines[i], collapse = "\n"), character(1)),
    names = lapply(idx, function(i) {
      nm <- c(tx[i], if (!is.null(lin)) as.vector(lin[i, , drop = FALSE]))
      unique(tolower(trimws(nm[!is.na(nm) & nzchar(nm)])))
    }),
    n = vapply(idx, length, integer(1))
  )
}


# ------------------------------------------------------------------------------
# Parsing the answer (LLM output is data)
# ------------------------------------------------------------------------------

#' @noRd
.ex_chr <- function(x) {
  if (is.null(x) || length(x) != 1L || !is.character(x) || is.na(x)) {
    return(NA_character_)
  }
  x <- trimws(x)
  if (!nzchar(x) || tolower(x) %in% c("null", "na", "none")) NA_character_ else x
}

#' @noRd
.ex_num <- function(x) {
  if (is.null(x) || length(x) != 1L || !is.numeric(x) || !is.finite(x)) {
    return(NA_real_)
  }
  as.numeric(x)
}

#' A name the model returned: one line, no markup, a sane length
#' @noRd
.ex_valid_name <- function(x) {
  !is.na(x) && nchar(x) <= 200L && !grepl("[\\x00-\\x1f\\x7f{}<>\\[\\]]", x, perl = TRUE)
}

#' The objects of the JSON array in a response, or list()
#' @noRd
.expert_json_objects <- function(raw) {
  if (is.null(raw)) {
    return(list())
  }
  txt <- tryCatch(paste(as.character(raw), collapse = "\n"), error = function(e) NA_character_)
  if (length(txt) != 1L || is.na(txt) || !nzchar(trimws(txt))) {
    return(list())
  }
  txt <- trimws(txt)
  if (grepl("```", txt, fixed = TRUE)) {
    txt <- sub("(?s).*?```(?:json)?\\s*", "", txt, perl = TRUE)
    txt <- sub("(?s)\\s*```.*", "", txt, perl = TRUE)
  }
  start <- regexpr("[", txt, fixed = TRUE)
  ends <- gregexpr("]", txt, fixed = TRUE)[[1]]
  stop_at <- max(ends)
  if (start < 0L || stop_at < start) {
    return(list())
  }
  res <- tryCatch(
    jsonlite::fromJSON(substr(txt, start, stop_at), simplifyVector = FALSE),
    error = function(e) NULL
  )
  if (!is.list(res) || !is.null(names(res))) {
    return(list())
  }
  res
}

#' @noRd
.ex_answer <- function(action, taxon, rank, source, confidence, reason) {
  data.frame(
    action = action, taxon = taxon, rank = rank, source = source,
    confidence = confidence, reason = reason, stringsAsFactors = FALSE
  )
}

#' Check one answer object; NULL when it is unusable (and will be re-asked)
#'
#' `called` is the item's reported taxon and rank (NA for expert_assign). The
#' checks are the contract of the template: an action from the closed set; a
#' taxon and a rank from TaxaTools::extended_ranks for coarsen and replace; a
#' coarsen rank strictly coarser than the reported rank when that rank is
#' known; a source from the closed set for replace (and for any named taxon in
#' assign mode); a confidence that is a number in [0, 1].
#' @noRd
.expert_check_answer <- function(o, mode, called_taxon, called_rank) {
  ranks <- TaxaTools::extended_ranks
  conf <- .ex_num(o$confidence)
  if (is.na(conf) || conf < 0 || conf > 1) {
    return(NULL)
  }
  reason <- .ex_chr(o$reason)
  if (!is.na(reason)) reason <- .expert_clean_text(reason, 500L)
  tx <- .ex_chr(o$taxon)
  rk <- tolower(.ex_chr(o$rank))
  src <- tolower(.ex_chr(o$source))
  if (identical(mode, "assign")) {
    if (is.na(tx)) {
      return(.ex_answer(NA_character_, NA_character_, NA_character_, NA_character_, conf, reason))
    }
    if (!.ex_valid_name(tx) || !rk %in% ranks || !src %in% .expert_sources) {
      return(NULL)
    }
    return(.ex_answer(NA_character_, tx, rk, src, conf, reason))
  }
  act <- tolower(.ex_chr(o$action))
  if (!act %in% .expert_actions) {
    return(NULL)
  }
  if (act == "keep") {
    return(.ex_answer("keep", called_taxon, called_rank, NA_character_, conf, reason))
  }
  if (act == "remove") {
    return(.ex_answer("remove", NA_character_, NA_character_, NA_character_, conf, reason))
  }
  if (!.ex_valid_name(tx) || !rk %in% ranks) {
    return(NULL)
  }
  if (act == "coarsen") {
    cr <- match(called_rank, ranks)
    if (!is.na(cr) && match(rk, ranks) >= cr) {
      return(NULL)
    }
    return(.ex_answer("coarsen", tx, rk, NA_character_, conf, reason))
  }
  if (!src %in% .expert_sources) {
    return(NULL)
  }
  .ex_answer("replace", tx, rk, src, conf, reason)
}

#' Match a response's objects to the ids asked; a list of answers or NULLs
#' @noRd
.expert_parse <- function(raw, ids, mode, called_taxon, called_rank) {
  out <- vector("list", length(ids))
  seen <- character(0)
  for (o in .expert_json_objects(raw)) {
    if (!is.list(o)) next
    id <- .ex_chr(o$id)
    if (is.na(id)) next
    id <- toupper(gsub("[][ ]", "", id))
    k <- match(id, ids)
    if (is.na(k) || id %in% seen) next
    seen <- c(seen, id)
    # out[k] <- list(): `out[[k]] <- NULL` (an unusable answer) would DELETE element k and shift every later answer
    out[k] <- list(.expert_check_answer(o, mode, called_taxon[k], called_rank[k]))
  }
  out
}


# ------------------------------------------------------------------------------
# The engine: cache, batches, calls, re-asks
# ------------------------------------------------------------------------------

#' Build one prompt for the items `idx` of `items`
#'
#' observation / assign: the items asked, numbered 1..n in this prompt.
#' list: the whole list (all of `items`, which is one group), numbered in list
#' order, and NAMES TO ANSWER naming the items asked.
#' @return list(prompt, ids) with ids aligned to idx.
#' @noRd
.expert_build_prompt <- function(template, fixed, mode, items, idx) {
  if (identical(mode, "list")) {
    ids <- paste0("L", idx)
    vals <- c(fixed, list(
      ITEMS = paste(items$.line_list, collapse = "\n"),
      LIST_HEADER = items$.list_header[1L],
      ANSWER_IDS = paste(ids, collapse = ", ")
    ))
  } else {
    prefix <- if (identical(mode, "assign")) "O" else "E"
    ids <- paste0(prefix, seq_along(idx))
    lines <- vapply(seq_along(idx), function(j) {
      sub("[ID]", paste0("[", ids[j], "]"), items$.line[idx[j]], fixed = TRUE)
    }, character(1))
    vals <- c(fixed, list(ITEMS = paste(lines, collapse = "\n")))
  }
  list(prompt = .expert_fill(template, vals), ids = ids)
}

#' Ask for the items of one batch, re-asking for what comes back unusable
#'
#' The re-ask rule follows review_assignments(): the first call, then re-asks
#' of only the items still unanswered, sharing the max_retries budget. A re-ask
#' that recovers nothing is not repeated as it was; for more than one item
#' the remaining budget asks one item per call (never in list mode, where the
#' list is the question), and otherwise re-asking stops. A hard llm_fn error
#' (network, authentication) is reported once and not retried.
#' @noRd
.expert_ask_batch <- function(items, template, fixed, mode, llm_fn, max_tokens,
                              max_retries, pause_seconds, verbose, label,
                              prompt_log) {
  n <- nrow(items)
  answers <- vector("list", n)
  todo <- seq_len(n)
  attempt <- 0L
  singletons <- FALSE
  repeat {
    groups <- if (singletons) as.list(todo) else list(todo)
    recovered <- integer(0)
    hard <- FALSE
    for (g in seq_along(groups)) {
      idx <- groups[[g]]
      pr <- .expert_build_prompt(template, fixed, mode, items, idx)
      lab <- paste0(
        label, if (attempt > 0L) paste0("r", attempt) else "",
        if (singletons) paste0("s", g) else ""
      )
      assign(lab, pr$prompt, envir = prompt_log)
      err <- NULL
      raw <- tryCatch(
        if (is.null(max_tokens)) llm_fn(pr$prompt) else llm_fn(pr$prompt, max_tokens = max_tokens),
        error = function(e) {
          err <<- conditionMessage(e)
          NULL
        }
      )
      if (!is.null(err)) {
        warning(sprintf(
          "LLM call failed for expert batch %s: %s. Leaving %d item(s) unanswered.",
          lab, err, length(setdiff(todo, recovered))
        ), call. = FALSE)
        hard <- TRUE
        break
      }
      model <- attr(raw, "model", exact = TRUE)
      model <- if (is.null(model) || !length(model)) NA_character_ else paste(as.character(model), collapse = ";")
      temp <- attr(raw, "temperature", exact = TRUE)
      temp <- if (is.numeric(temp) && length(temp) == 1L) as.numeric(temp) else NA_real_
      parsed <- .expert_parse(raw, pr$ids, mode, items$taxon[idx], items$rank[idx])
      for (k in seq_along(idx)) {
        a <- parsed[[k]]
        if (is.null(a)) next
        a$model <- model
        a$temperature <- temp
        answers[[idx[k]]] <- a
        recovered <- c(recovered, idx[k])
      }
      if (g < length(groups)) Sys.sleep(pause_seconds)
    }
    todo <- setdiff(todo, recovered)
    if (hard || length(todo) == 0L || attempt >= max_retries) break
    if (attempt > 0L && length(recovered) == 0L) {
      if (!singletons && length(todo) > 1L && !identical(mode, "list")) {
        singletons <- TRUE
      } else {
        break
      }
    }
    attempt <- attempt + 1L
    if (verbose) {
      message(sprintf(
        "  Expert batch %s: %d item(s) unanswered or unusable -- re-asking (attempt %d/%d%s).",
        label, length(todo), attempt, max_retries, if (singletons) ", one per call" else ""
      ))
    }
    Sys.sleep(pause_seconds)
  }
  list(answers = answers, missing = todo)
}

#' Run the expert engine over a table of items
#'
#' `items` has one row per distinct question: `.key` (what is asked, beyond
#' the shared part), `taxon` and `rank` (the reported name; NA in assign
#' mode), `.line` (observation / assign: the item's prompt line with "[ID]"
#' where its id goes) or `.line_list` / `.list_header` / `.group` (list mode).
#' `ev_names` is a list aligned with the rows of `items`: the lower-cased
#' names in each item's evidence, or NULL when it has none. It is kept out of
#' the data frame on purpose, because rbind() of data frames with list columns
#' is fragile.
#' @return One row per item: `.key` and the expert_ columns, with attributes
#'   llm_prompts and missing_keys.
#' @noRd
.expert_run <- function(items, ev_names, mode, ctx, target_group, marker,
                        data_type, data_details, sites, llm_fn, model_label,
                        per_call, max_tokens, max_retries, pause_seconds,
                        cache_dir, verbose) {
  if (length(ev_names) != nrow(items)) {
    stop("internal: ev_names is not aligned with items.", call. = FALSE)
  }
  template <- .expert_template(mode, data_type)
  template_hash <- .review_cache_hash(template)
  fixed <- list(
    CONTEXT = .expert_context_lines(ctx, target_group, marker, data_type),
    DATA_DETAILS = sub("\n$", "", .expert_details_block(data_details))
  )

  if (!is.null(cache_dir)) {
    if (!is.character(cache_dir) || length(cache_dir) != 1L || is.na(cache_dir)) {
      stop("'cache_dir' must be a single non-NA character string, or NULL.", call. = FALSE)
    }
    if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  }
  reviewer_id <- .review_reviewer_id(llm_fn, model_label, caching = !is.null(cache_dir))

  shared <- paste(c(
    .expert_template_version, mode, data_type, template_hash,
    target_group %||% "", marker %||% "", reviewer_id,
    paste(names(ctx), vapply(ctx, function(z) paste(as.character(z), collapse = "~"), character(1)),
      sep = "=", collapse = "|"
    ),
    .expert_details_key(data_details),
    if (!is.null(sites)) .review_sites_digest(sites) else ""
  ), collapse = "\u0001")
  full_keys <- paste(shared, items$.key, sep = "\u0001")
  key_hash <- vapply(full_keys, .review_cache_hash, character(1), USE.NAMES = FALSE)

  n <- nrow(items)
  ans <- vector("list", n)
  cached <- rep(FALSE, n)
  paths <- if (!is.null(cache_dir)) file.path(cache_dir, paste0(key_hash, "_expert_review.rds")) else NULL
  if (!is.null(paths)) {
    for (i in seq_len(n)) {
      ent <- .review_cache_read(paths[i], full_keys[i])
      if (!is.null(ent) && all(c("action", "confidence", "model") %in% names(ent)) &&
        !is.na(ent$confidence)) {
        ans[[i]] <- ent
        cached[i] <- TRUE
      }
    }
    if (verbose) {
      message(sprintf("  expert cache: %d of %d item(s) already answered.", sum(cached), n))
    }
  }

  # Batches, built from a sort of the keys so two runs with the same items left
  # to ask ask the same batches (as review_assignments() does).
  todo <- which(!cached)
  batches <- if (identical(mode, "list")) {
    # One batch per list that has anything left to ask; the list shown is the
    # whole list, cached names included.
    grp <- unique(items$.group[todo])
    lapply(grp, function(gname) which(items$.group == gname))
  } else if (length(todo)) {
    todo <- todo[order(items$.key[todo], method = "radix")]
    split(todo, ceiling(seq_along(todo) / per_call))
  } else {
    list()
  }
  if (verbose) message(sprintf("  %d expert LLM call(s) needed before any re-ask.", length(batches)))

  prompt_log <- new.env(parent = emptyenv())
  missing_rows <- integer(0)
  for (b in seq_along(batches)) {
    rows <- batches[[b]]
    sub_items <- items[rows, , drop = FALSE]
    res <- if (identical(mode, "list")) {
      ask <- which(!cached[rows])
      .expert_ask_list(sub_items, ask, template, fixed, llm_fn, max_tokens,
        max_retries, pause_seconds, verbose, as.character(b), prompt_log)
    } else {
      .expert_ask_batch(sub_items, template, fixed, mode, llm_fn, max_tokens,
        max_retries, pause_seconds, verbose, as.character(b), prompt_log)
    }
    for (k in seq_along(rows)) {
      a <- res$answers[[k]]
      if (is.null(a)) next
      ans[[rows[k]]] <- a
      # Persist each answer as soon as its batch returns: an interrupted run
      # keeps what it paid for. An unanswered item is never cached.
      if (!is.null(paths)) .review_cache_write(paths[rows[k]], full_keys[rows[k]], a)
    }
    missing_rows <- c(missing_rows, rows[res$missing])
    if (b < length(batches)) Sys.sleep(pause_seconds)
  }

  empty <- .ex_answer(NA_character_, NA_character_, NA_character_, NA_character_, NA_real_, NA_character_)
  empty$model <- NA_character_
  empty$temperature <- NA_real_
  out <- do.call(rbind, lapply(ans, function(a) if (is.null(a)) empty else a[, names(empty), drop = FALSE]))
  rownames(out) <- NULL
  # The code's own check, never the model's: is the reported taxon among the
  # evidence the item was shown? NA when the item had no evidence or nothing
  # is reported.
  in_ev <- vapply(seq_len(n), function(i) {
    ev <- ev_names[[i]]
    if (is.null(ev) || is.na(out$taxon[i])) return(NA)
    tolower(trimws(out$taxon[i])) %in% ev
  }, logical(1))
  res <- data.frame(
    .key = items$.key,
    expert_action = out$action,
    expert_taxon = out$taxon,
    expert_rank = out$rank,
    expert_replacement_source = out$source,
    expert_in_evidence = in_ev,
    expert_confidence = out$confidence,
    expert_reason = out$reason,
    expert_model = out$model,
    expert_model_label = reviewer_id,
    expert_temperature = out$temperature,
    expert_prompt_hash = template_hash,
    expert_template_version = .expert_template_version,
    expert_package_version = as.character(utils::packageVersion("TaxaFlag")),
    expert_cache_key = key_hash,
    expert_cached = cached,
    stringsAsFactors = FALSE
  )
  # sorted by label; mget() of an empty ls() is an empty list (a run served wholly from the cache asks nothing, and
  # order(names(list())) = order(NULL) is an error)
  attr(res, "llm_prompts") <- mget(sort(ls(prompt_log), method = "radix"), envir = prompt_log)
  attr(res, "missing_keys") <- items$.key[sort(unique(missing_rows))]
  res
}

#' List mode: ask for the names `ask` of one list, showing the whole list
#' @noRd
.expert_ask_list <- function(items, ask, template, fixed, llm_fn, max_tokens,
                             max_retries, pause_seconds, verbose, label,
                             prompt_log) {
  answers <- vector("list", nrow(items))
  todo <- ask
  attempt <- 0L
  repeat {
    pr <- .expert_build_prompt(template, fixed, "list", items, todo)
    lab <- paste0(label, if (attempt > 0L) paste0("r", attempt) else "")
    assign(lab, pr$prompt, envir = prompt_log)
    err <- NULL
    raw <- tryCatch(
      if (is.null(max_tokens)) llm_fn(pr$prompt) else llm_fn(pr$prompt, max_tokens = max_tokens),
      error = function(e) {
        err <<- conditionMessage(e)
        NULL
      }
    )
    if (!is.null(err)) {
      warning(sprintf(
        "LLM call failed for expert list %s: %s. Leaving %d name(s) unanswered.",
        lab, err, length(todo)
      ), call. = FALSE)
      break
    }
    model <- attr(raw, "model", exact = TRUE)
    model <- if (is.null(model) || !length(model)) NA_character_ else paste(as.character(model), collapse = ";")
    temp <- attr(raw, "temperature", exact = TRUE)
    temp <- if (is.numeric(temp) && length(temp) == 1L) as.numeric(temp) else NA_real_
    parsed <- .expert_parse(raw, pr$ids, "list", items$taxon[todo], items$rank[todo])
    recovered <- integer(0)
    for (k in seq_along(todo)) {
      a <- parsed[[k]]
      if (is.null(a)) next
      a$model <- model
      a$temperature <- temp
      answers[[todo[k]]] <- a
      recovered <- c(recovered, todo[k])
    }
    todo <- setdiff(todo, recovered)
    if (length(todo) == 0L || attempt >= max_retries) break
    if (attempt > 0L && length(recovered) == 0L) break
    attempt <- attempt + 1L
    if (verbose) {
      message(sprintf(
        "  Expert list %s: %d name(s) unanswered or unusable -- re-asking (attempt %d/%d).",
        label, length(todo), attempt, max_retries
      ))
    }
    Sys.sleep(pause_seconds)
  }
  list(answers = answers, missing = todo)
}

#' Report the unanswered residue the way review_assignments() does
#' @noRd
.expert_residue <- function(unreviewed, n_rows, on_unreviewed, what) {
  if (length(unreviewed) == 0L || identical(on_unreviewed, "ignore")) {
    return(invisible(NULL))
  }
  msg <- sprintf(paste0(
    "%d %s have no expert answer after re-asking:\n  %s%s\n",
    "%d row(s) carry NA in every expert_ column as a result. Re-running ",
    "normally recovers them (an unanswered item is never cached)."
  ),
  length(unreviewed), what,
  paste(utils::head(unreviewed, 10L), collapse = "\n  "),
  if (length(unreviewed) > 10L) sprintf("\n  ... and %d more", length(unreviewed) - 10L) else "",
  n_rows
  )
  if (identical(on_unreviewed, "error")) stop(msg, call. = FALSE)
  warning(msg, call. = FALSE)
  invisible(NULL)
}


# ------------------------------------------------------------------------------
# review_assignments(action_set = TRUE) and review_assignments(mode = "list")
# ------------------------------------------------------------------------------

#' @noRd
.expert_review_rows <- function(input_df, taxon_col, taxon_rank_col,
                                plausible_taxa_col, context, target_group,
                                marker, data_type, llm_fn, model_label,
                                taxa_per_call, max_tokens, max_retries,
                                pause_seconds, cache_dir, on_unreviewed,
                                verbose, sites, site_col, site_col_given,
                                data_details, mode, method_blind, evidence,
                                observation_col, evidence_cols, top_n,
                                count_col) {
  if (!is.data.frame(input_df)) stop("'input_df' must be a data frame.", call. = FALSE)
  if (!is.character(taxon_col) || length(taxon_col) != 1L || !taxon_col %in% names(input_df)) {
    stop(sprintf("Column '%s' not found in input_df.", paste(taxon_col, collapse = ", ")), call. = FALSE)
  }
  if (!is.null(taxon_rank_col) && !taxon_rank_col %in% names(input_df)) {
    stop(sprintf("Column '%s' not found in input_df.", taxon_rank_col), call. = FALSE)
  }
  if (!is.null(plausible_taxa_col)) {
    stop(paste0(
      "'plausible_taxa_col' is not used by the action set, which reviews the ",
      "reported name at its rank. Pass the candidates as evidence = (a hit ",
      "table) instead, or leave action_set = FALSE for the candidate-set review."
    ), call. = FALSE)
  }
  if (identical(mode, "observation") && !is.null(count_col)) {
    stop("'count_col' is read only with mode = \"list\".", call. = FALSE)
  }
  if (identical(mode, "list") && !is.null(evidence)) {
    stop(paste0(
      "'evidence' is read only with mode = \"observation\": in list mode the ",
      "evidence for a name is the list itself."
    ), call. = FALSE)
  }
  if (missing(context) || is.null(context)) {
    stop("'context' is required. Supply a named list or build_context() output.", call. = FALSE)
  }
  data_type <- .expert_check_data_type(data_type)
  per_call <- .expert_check_count(taxa_per_call, "taxa_per_call")
  max_retries <- .expert_check_count(max_retries, "max_retries", min = 0L)
  top_n <- .expert_check_count(top_n, "top_n")

  has_site <- is.character(site_col) && length(site_col) == 1L && site_col %in% names(input_df)
  if (site_col_given && !has_site) {
    stop(sprintf("site_col '%s' not found in input_df.", paste(site_col, collapse = ", ")), call. = FALSE)
  }
  if (!is.null(sites)) sites <- .validate_review_sites(sites, input_df, site_col)

  if (!is.null(count_col)) {
    if (!is.character(count_col) || length(count_col) != 1L || !count_col %in% names(input_df)) {
      stop(sprintf("count_col '%s' not found in input_df.", paste(count_col, collapse = ", ")), call. = FALSE)
    }
    if (!is.numeric(input_df[[count_col]])) {
      stop(sprintf("count_col '%s' must be numeric (reads or detections).", count_col), call. = FALSE)
    }
  }

  tx <- as.character(input_df[[taxon_col]])
  ok <- !is.na(tx) & nzchar(trimws(tx))
  if (!any(ok)) stop(sprintf("No non-NA taxa found in column '%s'.", taxon_col), call. = FALSE)
  tx <- .expert_clean_text(trimws(tx), 200L)
  rk <- if (!is.null(taxon_rank_col)) tolower(trimws(as.character(input_df[[taxon_rank_col]]))) else rep(NA_character_, nrow(input_df))
  rk[!is.na(rk) & !nzchar(rk)] <- NA_character_
  st <- if (has_site) as.character(input_df[[site_col]]) else rep(NA_character_, nrow(input_df))

  ctx <- .normalise_context(context)
  rank_txt <- ifelse(is.na(rk), "not given", rk)

  if (identical(mode, "observation")) {
    ev_text <- rep("", nrow(input_df))
    ev_names <- vector("list", nrow(input_df))
    if (!is.null(evidence)) {
      if (!is.character(observation_col) || length(observation_col) != 1L ||
        !observation_col %in% names(input_df)) {
        stop(sprintf(
          "With evidence =, input_df needs the observation column '%s' to find each row's evidence.",
          paste(observation_col, collapse = ", ")
        ), call. = FALSE)
      }
      blocks <- .expert_evidence_blocks(evidence, observation_col, "taxon",
        evidence_cols, top_n,
        what = "evidence"
      )
      ob <- as.character(input_df[[observation_col]])
      k <- match(ob, names(blocks$text))
      ev_text <- ifelse(is.na(k), "    none supplied", blocks$text[k])
      ev_names <- lapply(k, function(j) if (is.na(j)) character(0) else blocks$names[[j]])
    }
    site_txt <- vapply(st, .expert_site_text, character(1), sites = sites, USE.NAMES = FALSE)
    line <- paste0(
      "- [ID] ", tx, " (rank: ", rank_txt, ")",
      ifelse(is.na(site_txt), "", paste0("; site: ", site_txt)),
      if (!is.null(evidence)) paste0("\n  evidence:\n", ev_text) else ""
    )
    key <- paste(tx, rk, st, ev_text, sep = "\u0002")
    items <- data.frame(.key = key, taxon = tx, rank = rk, .line = line, stringsAsFactors = FALSE)
    sel <- which(ok)
    sel <- sel[!duplicated(key[sel])]
    items <- items[sel, , drop = FALSE]
    rownames(items) <- NULL
    item_ev <- if (!is.null(evidence)) ev_names[sel] else vector("list", length(sel))
    row_key <- ifelse(ok, key, NA_character_)
    group_of_row <- NULL
  } else {
    grp <- if (has_site) ifelse(is.na(st), "(site not given)", st) else rep("all", nrow(input_df))
    cnt <- if (!is.null(count_col)) as.numeric(input_df[[count_col]]) else rep(NA_real_, nrow(input_df))
    w <- which(ok)
    nk <- paste(grp[w], tx[w], rk[w], sep = "\u0002")
    first <- !duplicated(nk)
    names_df <- data.frame(
      .group = grp[w][first], taxon = tx[w][first], rank = rk[w][first],
      stringsAsFactors = FALSE
    )
    names_df$count <- if (!is.null(count_col)) {
      vapply(nk[first], function(z) {
        v <- cnt[w][nk == z]
        if (all(is.na(v))) NA_real_ else sum(v, na.rm = TRUE)
      }, numeric(1), USE.NAMES = FALSE)
    } else {
      rep(NA_real_, nrow(names_df))
    }
    names_df <- names_df[order(names_df$.group, names_df$taxon, names_df$rank, method = "radix"), , drop = FALSE]
    pieces <- lapply(split(names_df, factor(names_df$.group, levels = unique(names_df$.group))), function(g) {
      g$.pos <- seq_len(nrow(g))
      g$.line_list <- paste0(
        "- [L", g$.pos, "] ", g$taxon, " (rank: ", ifelse(is.na(g$rank), "not given", g$rank), ")",
        ifelse(is.na(g$count), "", paste0(" [count: ", .expert_fmt_num(g$count), "]"))
      )
      gname <- g$.group[1L]
      g$.list_header <- if (identical(gname, "all")) {
        "the whole study"
      } else if (identical(gname, "(site not given)")) {
        "the detections with no site given"
      } else {
        paste0("site ", .expert_site_text(gname, sites))
      }
      list_txt <- paste(g$.line_list, collapse = "\n")
      g$.key <- paste(gname, list_txt, g$taxon, g$rank, sep = "\u0002")
      g
    })
    items <- do.call(rbind, pieces)
    rownames(items) <- NULL
    # The evidence for a name in list mode is the list it was shown in.
    item_ev <- lapply(items$.group, function(gn) unique(tolower(items$taxon[items$.group == gn])))
    row_nk <- paste(grp, tx, rk, sep = "\u0002")
    item_nk <- paste(items$.group, items$taxon, items$rank, sep = "\u0002")
    row_key <- ifelse(ok, items$.key[match(row_nk, item_nk)], NA_character_)
    group_of_row <- ifelse(ok, grp, NA_character_)
  }

  if (verbose) {
    message(sprintf(
      "review_assignments (expert action set, mode = \"%s\"): %d item(s) from %d row(s).",
      mode, nrow(items), nrow(input_df)
    ))
  }
  res <- .expert_run(items, item_ev, mode, ctx, target_group, marker, data_type,
    data_details, sites, llm_fn, model_label, per_call, max_tokens,
    max_retries, pause_seconds, cache_dir, verbose
  )

  k <- match(row_key, res$.key)
  add <- res[k, setdiff(names(res), ".key"), drop = FALSE]
  rownames(add) <- NULL
  # Rows with no taxon were never asked: their expert columns are NA, and the
  # bookkeeping columns say nothing either.
  add$expert_cached[is.na(k)] <- NA
  # The verdict as the expert gave it (Kevin, 30 Dec 2026): keep / remove / coarsen / replace, never lumped into
  # plausible / implausible (a coarsen says the name is right at a coarser rank, not that it is wrong). The call
  # as reviewed sits beside the expert's name and rank; no input column (a posterior included) is changed.
  add$expert_verdict <- add$expert_action
  add$expert_original_taxon <- ifelse(is.na(k), NA_character_, tx)
  add$expert_original_rank <- ifelse(is.na(k), NA_character_, rk)
  add$expert_mode <- ifelse(is.na(k), NA_character_, mode)
  if (identical(mode, "list")) add$expert_list <- group_of_row
  out <- input_df
  for (nm in names(add)) out[[nm]] <- add[[nm]]

  if (verbose) {
    vc <- vapply(.expert_actions, function(a) sum(add$expert_verdict %in% a), integer(1))
    message(sprintf(
      "review_assignments (expert action set): expert verdicts: keep %d, coarsen %d, replace %d, remove %d; %d row(s) with no verdict.",
      vc[["keep"]], vc[["coarsen"]], vc[["replace"]], vc[["remove"]], sum(is.na(add$expert_verdict))
    ))
  }

  miss_keys <- attr(res, "missing_keys")
  miss_rows <- which(!is.na(row_key) & row_key %in% miss_keys)
  unreviewed <- unique(tx[miss_rows])
  attr(out, "llm_prompts") <- attr(res, "llm_prompts")
  attr(out, "unreviewed_items") <- as.character(unreviewed)
  attr(out, "n_unreviewed_rows") <- length(miss_rows)
  .expert_residue(unreviewed, length(miss_rows), on_unreviewed, "name(s)")
  out
}


# ------------------------------------------------------------------------------
# expert_assign()
# ------------------------------------------------------------------------------

#' Expert Assignment from Raw Evidence (the Expert as the Assigner)
#'
#' Asks an LLM, acting as the expert, to name the taxon for each observation
#' from the raw evidence alone: the top hits with their raw scores (for
#' sequences, identity, query coverage and score; for images and sounds, the
#' classifier's scores), plus the study context, the data type and
#' `data_details`. The expert returns a taxon and rank, or nothing; a
#' confidence; a reason; and whether the taxon came from the evidence or from
#' its own local knowledge. It may name a taxon that is not among the hits (a
#' local relative missing from the reference, say), and such unreferenced
#' answers are kept.
#'
#' @section What the expert is shown, and what it is not:
#' Only the columns named here are read: `observation_col` (to group the hits,
#' never sent), `taxon_col`, the `evidence_cols` that are present, and
#' `site_col` when present. Any other column of `hits` -- a posterior, a prior,
#' a method label -- stays out of the prompt by construction, and naming a
#' column in `evidence_cols` whose name reads as a pipeline quantity
#' (posterior, prior, plausibility, consensus, likelihood, flag) is an error.
#' The sequence, image or recording itself is never sent. The exact template
#' is [review_prompt_template()]`("assign", data_type)`; the prompts of a run
#' are in `attr(result, "llm_prompts")`.
#'
#' @section Reading the answer:
#' What the model returns is treated as data: parsed as JSON, never evaluated,
#' and checked field by field. An answer is unusable -- re-asked, never
#' cached, and `NA` if still unusable after the re-asks -- when its
#' confidence is not a number in \[0, 1\], or it names a taxon without a rank
#' from `TaxaTools::extended_ranks` or without a source of `"evidence"` or
#' `"local_knowledge"`. A null taxon is a real answer: the expert would report
#' nothing for that observation. Names are the model's text, not checked
#' against any taxonomy: verify them (for example with
#' `TaxaTools::verify_taxon_names()`) before joining them to other data.
#'
#' `expert_replacement_source` is the MODEL's claim. `expert_in_evidence` is
#' this function's own check: `TRUE` when the named taxon is one of the hit
#' names shown for the observation, or a value of a lineage column of `hits`
#' (`kingdom` ... `species`, when present); `FALSE` otherwise; `NA` for no
#' call. The two are reported side by side so a disagreement is visible.
#'
#' @section Cost and reproducibility:
#' One LLM call per `obs_per_call` distinct observations, plus re-asks for
#' unusable answers, which share the `max_retries` budget. Observations whose
#' shown evidence (and site) are identical are asked once and the answer is
#' given to each, which is also what makes the answer reproducible across
#' them. With `cache_dir`, each answer is cached under a key holding the
#' template hash, the context, `data_details`, the reviewer
#' (`model_label`) and the evidence shown, so a re-run makes no call, and a
#' change to any of them is a miss. As in [review_assignments()], a cached
#' call with an `llm_fn` you wrote needs `model_label`. Files end
#' `_expert_review.rds` and are managed by [taxaflag_clear_cache()].
#'
#' @param hits Data frame of candidate hits, one row per observation and
#'   candidate (long format), for example a BLAST hit table or a classifier's
#'   per-candidate scores.
#' @param context Named list or data frame describing the study context, as
#'   in [review_assignments()] (`geography`, `habitat`, `date`).
#' @param data_type One of `"eDNA"` (sequence data), `"acoustic"` (sound) or
#'   `"image"`. Required, as in [review_assignments()].
#' @param data_details `NULL` (default) or a named list of single values
#'   describing how the data were produced, shown verbatim in a fixed block:
#'   for sequences, for example, `marker`, `primer`, `amplicon_length`,
#'   `platform`; for sound, the kind of call or recording; for images, the
#'   view or life stage. Any names may be used.
#' @param target_group Character or `NULL`. The study's target group, shown
#'   as context.
#' @param marker Character or `NULL`. The marker or detection method, shown
#'   as context.
#' @param observation_col Column of `hits` identifying the observation.
#'   Default `"observation_id"`.
#' @param taxon_col Column of `hits` naming each candidate. Default `"taxon"`.
#' @param evidence_cols Columns of `hits` holding the raw scores to show, in
#'   the order to show them; those absent are skipped, and at least one must
#'   be present. The first present orders the candidates, largest first.
#'   Default `c("identity", "coverage", "score")`.
#' @param top_n Number of candidates shown per observation. Default `10L`.
#' @param sites `NULL` (default) or a data frame with columns `site`, `lat`,
#'   `lon`, as in [review_assignments()]; when given, each observation's site
#'   is shown with its coordinates.
#' @param site_col Column of `hits` naming each observation's site, read when
#'   present. An observation with more than one site is an error. Default
#'   `"site"`.
#' @param llm_fn,model_label,max_tokens,max_retries,pause_seconds,cache_dir,on_unreviewed,verbose
#'   As in [review_assignments()].
#' @param obs_per_call Maximum observations per LLM call. Default `10L`.
#' @return A data frame with one row per observation (in order of first
#'   appearance in `hits`): the observation id, then `expert_taxon`,
#'   `expert_rank` (`NA` for no call), `expert_replacement_source`,
#'   `expert_in_evidence`, `expert_confidence`, `expert_reason`,
#'   `expert_n_candidates` (hits shown), and the reproducibility columns
#'   `expert_model` (the model the provider reported, e.g. the `"model"`
#'   attribute that `TaxaTools::call_api()` sets), `expert_model_label` (the
#'   reviewer identity used in the cache key), `expert_temperature` (the
#'   response's `"temperature"` attribute when `llm_fn` sets one, else `NA`:
#'   no temperature is set here), `expert_prompt_hash`,
#'   `expert_template_version`, `expert_package_version`, `expert_cache_key`
#'   (per item, also without a cache), `expert_cached` and `expert_mode`
#'   (`"assign"`). Attributes: `llm_prompts`, `unreviewed_items` (observation
#'   ids with no usable answer) and `n_unreviewed_rows`.
#' @seealso [review_assignments()] (`action_set = TRUE`, `mode = "list"`) to
#'   review another method's calls; [review_prompt_template()].
#' @export
#' @examples
#' \dontrun{
#' hits <- data.frame(
#'   observation_id = c("ASV_1", "ASV_1", "ASV_2"),
#'   taxon = c("Fundulus lima", "Fundulus parvipinnis", "Atherinops affinis"),
#'   identity = c(99.0, 97.5, 100), coverage = c(100, 100, 100)
#' )
#' calls <- expert_assign(hits,
#'   context = list(geography = "Mugu Lagoon, California", habitat = "coastal lagoon"),
#'   data_type = "eDNA", target_group = "fish",
#'   data_details = list(marker = "12S MiFish-U", amplicon_length = 170, platform = "MiSeq"),
#'   model_label = "claude-sonnet-4-5", cache_dir = "expert_cache"
#' )
#' }
expert_assign <- function(hits,
                          context,
                          data_type,
                          data_details = NULL,
                          target_group = NULL,
                          marker = NULL,
                          observation_col = "observation_id",
                          taxon_col = "taxon",
                          evidence_cols = c("identity", "coverage", "score"),
                          top_n = 10L,
                          sites = NULL,
                          site_col = "site",
                          llm_fn = getOption("TaxaID.llm_fn", TaxaTools::call_api),
                          model_label = NULL,
                          obs_per_call = 10L,
                          max_tokens = NULL,
                          max_retries = 2L,
                          pause_seconds = 1,
                          cache_dir = NULL,
                          on_unreviewed = c("warn", "error", "ignore"),
                          verbose = TRUE) {
  on_unreviewed <- match.arg(on_unreviewed)
  if (!is.data.frame(hits)) stop("'hits' must be a data frame.", call. = FALSE)
  if (missing(context) || is.null(context)) {
    stop("'context' is required. Supply a named list or build_context() output.", call. = FALSE)
  }
  if (missing(data_type)) {
    stop("'data_type' is required: one of ", paste(.expert_data_types, collapse = ", "), call. = FALSE)
  }
  data_type <- .expert_check_data_type(data_type)
  data_details <- .expert_validate_data_details(data_details)
  top_n <- .expert_check_count(top_n, "top_n")
  per_call <- .expert_check_count(obs_per_call, "obs_per_call")
  max_retries <- .expert_check_count(max_retries, "max_retries", min = 0L)
  .expert_check_flag(verbose, "verbose")
  for (a in list(observation_col, taxon_col, site_col)) {
    if (!is.character(a) || length(a) != 1L || is.na(a)) {
      stop("'observation_col', 'taxon_col' and 'site_col' must each be one column name.", call. = FALSE)
    }
  }

  blocks <- .expert_evidence_blocks(hits, observation_col, taxon_col, evidence_cols,
    top_n,
    what = "hits"
  )
  if (length(blocks$text) == 0L) {
    stop(sprintf(
      "'hits' has no hits: every row lacks a '%s' or an '%s'.", taxon_col, observation_col
    ), call. = FALSE)
  }
  obs <- names(blocks$text)
  # Order of first appearance in the caller's table.
  first_seen <- unique(as.character(hits[[observation_col]]))
  obs <- first_seen[first_seen %in% obs]

  has_site <- site_col %in% names(hits)
  if (!is.null(sites)) sites <- .validate_review_sites(sites, hits, site_col)
  site_of <- rep(NA_character_, length(obs))
  if (has_site) {
    hs <- as.character(hits[[site_col]])
    ho <- as.character(hits[[observation_col]])
    # split(), not tapply(): tapply() returns a 1-d array, and indexing that
    # by name is the kind of thing that works until it does not.
    keep_o <- !is.na(ho)
    per <- lapply(split(hs[keep_o], ho[keep_o]), function(v) unique(v[!is.na(v)]))
    multi <- names(per)[lengths(per) > 1L]
    multi <- multi[multi %in% obs]
    if (length(multi)) {
      stop(sprintf(
        "%d observation(s) in 'hits' have more than one site in '%s': %s.",
        length(multi), site_col, paste(utils::head(multi, 10L), collapse = ", ")
      ), call. = FALSE)
    }
    site_of <- vapply(obs, function(o) {
      v <- per[[o]]
      if (is.null(v) || !length(v)) NA_character_ else as.character(v[1L])
    }, character(1), USE.NAMES = FALSE)
  }
  site_txt <- vapply(site_of, .expert_site_text, character(1), sites = sites, USE.NAMES = FALSE)
  ev_text <- unname(blocks$text[obs])
  line <- paste0(
    "- [ID]", ifelse(is.na(site_txt), "", paste0(" site: ", site_txt)), "\n", ev_text
  )
  key <- paste(site_of, ev_text, sep = "\u0002")
  items <- data.frame(
    .key = key, taxon = NA_character_, rank = NA_character_, .line = line,
    stringsAsFactors = FALSE
  )
  obs_ev <- unname(blocks$names[obs])
  first <- !duplicated(items$.key)

  ctx <- .normalise_context(context)
  if (verbose) {
    message(sprintf(
      "expert_assign: %d observation(s), %d distinct evidence set(s) to ask.",
      length(obs), sum(first)
    ))
  }
  res <- .expert_run(items[first, , drop = FALSE], obs_ev[first], "assign", ctx, target_group,
    marker, data_type, data_details, sites, llm_fn, model_label, per_call,
    max_tokens, max_retries, pause_seconds, cache_dir, verbose
  )
  k <- match(key, res$.key)
  out <- data.frame(obs, stringsAsFactors = FALSE)
  names(out) <- observation_col
  add <- res[k, setdiff(names(res), c(".key", "expert_action")), drop = FALSE]
  rownames(add) <- NULL
  add$expert_n_candidates <- unname(blocks$n[obs])
  add$expert_mode <- "assign"
  out <- cbind(out, add)
  # The column order documented above.
  front <- c(observation_col, "expert_taxon", "expert_rank", "expert_replacement_source",
    "expert_in_evidence", "expert_confidence", "expert_reason", "expert_n_candidates")
  out <- out[, c(front, setdiff(names(out), front)), drop = FALSE]

  miss <- obs[key %in% attr(res, "missing_keys")]
  attr(out, "llm_prompts") <- attr(res, "llm_prompts")
  attr(out, "unreviewed_items") <- as.character(miss)
  attr(out, "n_unreviewed_rows") <- length(miss)
  .expert_residue(miss, length(miss), on_unreviewed, "observation(s)")
  out
}

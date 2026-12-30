# ==============================================================================
# parse_habitat_response.R
# TaxaHabitat -- Parse LLM habitat response
#
# Exported functions:
#   parse_hierarchical_habitat_response()   Provider-neutral habitat response parser
#
# Internal helpers (all @noRd):
#   .validate_habitat_scheme_local() Validate bare dataframe as habitat scheme
#   .is_two_level_local()            .is_two_level for bare-dataframe path
#   .strip_and_extract_csv()         Remove fences, find header, trim preamble/postamble
#   .standardise_taxon_col()         Normalise taxon column -> taxon_name
#   .warn_missing_taxa()             Warn on taxa absent from response
# ==============================================================================


# ==============================================================================
# STEP 3: Parse LLM response (provider-neutral)
# ==============================================================================

#' Parse a Weighted Habitat Response from an LLM
#'
#' Parses the raw text returned by any LLM in response to a
#' \code{\link{build_habitat_prompt}} prompt into a species-by-habitat weight
#' table. Provider-neutral: works with the multi-chunk dispatcher
#' (\code{\link[TaxaTools]{prompt_api}} with any \code{llm_fn}),
#' any direct \code{call_*_api()} function, user-written provider functions,
#' and manually saved response files (\code{\link[TaxaTools]{read_llm_response}}).
#'
#' @param raw_text Character. Length-1 string containing the LLM response.
#'   Markdown code fences, leading/trailing preamble, and postamble text
#'   are handled automatically.
#' @param taxon_list Character vector. Species submitted in the prompt.
#'   Used to detect taxa missing from the response.
#' @param habitat_scheme A \code{habitat_prompt} object from
#'   \code{\link{build_habitat_prompt}}. \strong{Always supply this} --
#'   its \code{$habitat_cols} element is used to identify and validate
#'   the weight columns, and its \code{$scheme} drives IUCN vs. custom
#'   mode. \code{NULL} triggers a reduced IUCN-only mode; passing a
#'   \code{habitat_prompt} object uses the full wide-weighted format
#'   instead.
#' @param extra_covariates Character vector. Names of any additional binary
#'   covariate columns to retain from the parsed output. Default \code{NULL}
#'   (no extra columns retained). Ignored when no matching columns are found.
#' @param parent_rating Named numeric vector (taxon name -> absolute weight of the
#'   prompt's parent node, in `[0, 1]`); required when \code{habitat_scheme} is a
#'   CONDITIONAL tree prompt (\code{build_habitat_prompt(habitat_tree =, parent =)}),
#'   and an error otherwise. The conditional weights (checked for summing to 1 as
#'   given) are multiplied by the taxon's rating, so the children's absolute weights
#'   sum to the parent's. Every taxon in \code{taxon_list} needs a value. Default
#'   \code{NULL}.
#' @param match_variants Logical. \code{TRUE} recovers a returned name that is a
#'   variant of exactly one requested taxon (case, spacing, an author or year in
#'   parentheses or after the name), when no returned row already holds that
#'   taxon. Ambiguous variants are not recovered, and returned names that match no
#'   requested taxon are named in the missing-taxa warning. Default \code{FALSE}
#'   (exact match, as before); the habitat-tree lookup passes \code{TRUE}.
#'
#' @return A data.frame with one row per species and the following columns:
#' \describe{
#'   \item{taxon_name}{Character. Species name as returned by the LLM.}
#'   \item{<habitat columns>}{Numeric. One column per habitat in the scheme,
#'     named exactly as in \code{prompt$habitat_cols}. Values are 0.0-1.0.}
#'   \item{Other_weight}{Numeric. Weight assigned to habitats outside the
#'     scheme. 0 for specialists that fit the scheme.}
#'   \item{habitat_best_guess}{Character. Free-text description of the actual
#'     habitat for species with non-zero \code{Other_weight}. Empty string
#'     otherwise.}
#'   \item{Habitat}{Character. Convenience column: name of the habitat column
#'     with the highest weight (argmax), ties broken by column order.
#'     \code{"Other"} when \code{Other_weight} is the largest, \code{NA} when
#'     all weights are zero. \strong{Diagnostic only} -- see Details; nothing in
#'     the pipeline consumes it as a habitat assignment.}
#'   \item{habitat_breadth}{Numeric. Levins' niche breadth,
#'     \code{B = 1 / sum(p^2)}, over the scheme's habitat columns with the
#'     weights renormalised to sum to 1, in units of \strong{effective number
#'     of habitats}: \code{1} is a pure specialist and the maximum is the
#'     number of habitat columns. \code{NA} when all scheme weights are zero.
#'     See Details for why it exists and how to read it with
#'     \code{Other_weight}.}
#' }
#'
#' @details
#' \strong{Multi-chunk responses:} If \code{raw_text} contains multiple CSV
#' blocks (one per chunk from \code{\link[TaxaTools]{prompt_api}}), duplicate
#' header rows are stripped automatically before combining.
#'
#' \strong{The \code{Habitat} column is diagnostic only.}
#' \code{\link{assign_habitat_biological}} sums each species' full WEIGHT
#' VECTOR per point and never reads it. Audited across all nine TaxaID
#' packages, its only functional consumer is
#' \code{\link{build_habitat_lookup}}, which uses \code{!is.na(Habitat)} to
#' decide whether a verdict is resolved enough to cache. Do not build on it as
#' a habitat assignment: for a per-taxon habitat use the weight columns, for a
#' per-location one use \code{main_habitat}, and to judge how meaningful the
#' label is for a given taxon read \code{habitat_breadth} beside it.
#'
#' \strong{Habitat breadth:} \code{Habitat} is an argmax, so it renders a
#' near-uniform weight vector and a decisive one as the same confident-looking
#' string. On the real PtConception 12S lookup, \emph{Larus delawarensis} and
#' \emph{Chroicocephalus philadelphia} carry identical weights (Marine 0.30,
#' Estuarine 0.20, Freshwater 0.30, Terrestrial 0.20) and both read
#' \code{"Marine"}, while \emph{Gelochelidon nilotica} (0.20/0.20/0.30/0.30)
#' reads \code{"Freshwater"} -- the label is decided by column order.
#' \code{habitat_breadth} recovers what the argmax discards. Standardise it to
#' 0-1 with \code{(B - 1) / (n - 1)} if needed.
#'
#' \code{Other_weight} is deliberately excluded from the breadth calculation:
#' it measures the model failing to place a taxon in the scheme at all, which is
#' a different quantity from a taxon that genuinely spans habitats. Read the two
#' together -- high breadth with low \code{Other_weight} is a real generalist,
#' whereas high \code{Other_weight} means the verdict itself is weak.
#'
#' \strong{Declared weight columns:} the returned data frame carries an
#' \code{"habitat_cols"} attribute naming the weight columns, and
#' \code{\link{assign_habitat_biological}} prefers it over scanning for numeric
#' columns. Do not add a numeric column to this table without checking that
#' attribute is set: the type scan is the fallback, and it would absorb the new
#' column as an extra habitat weight.
#'
#' \strong{Compound labels:} when \code{habitat_scheme} is a prompt object
#' whose scheme declares \code{parts}, the model returns the compounds' PARTS as
#' columns and this function derives each compound label's weight from its
#' parts (the sum of their shares, capped at 1, or the max; see
#' \code{\link{build_habitat_prompt}}'s \code{compound_rule}), so the
#' compound is never below any part. The
#' output then carries the scheme's own labels (the compounds and the plain
#' labels) as its habitat columns, declared in the \code{"habitat_cols"}
#' attribute, with the part columns kept after them for inspection. The
#' sum-to-1 check runs over the columns the model returned, not over the
#' derived ones.
#'
#' \strong{Weight normalisation:} Weights are NOT renormalised. A warning is
#' emitted for any row where weights deviate more than 0.05 from 1.0.
#'
#' \strong{Unrecognised columns:} If the LLM returns habitat column names not
#' in \code{prompt$habitat_cols}, those columns are folded into
#' \code{Other_weight} with a warning.
#'
#' \strong{Missing species:} Taxa in \code{taxon_list} absent from the parsed
#' output trigger a warning listing the first five missing names.
#'
#' @seealso \code{\link{build_habitat_prompt}},
#'   \code{\link[TaxaTools]{prompt_api}},
#'   \code{\link[TaxaTools]{call_anthropic_api}},
#'   \code{\link[TaxaTools]{call_gemini_api}},
#'   \code{\link[TaxaTools]{call_openai_api}},
#'   \code{\link[TaxaTools]{call_ollama_api}},
#'   \code{\link[TaxaTools]{prompt_manual}},
#'   \code{\link[TaxaTools]{read_llm_response}},
#'   \code{\link{assign_habitat_biological}}
#'
#' @importFrom utils read.csv
#' @export
#'
#' @examples
#' \dontrun{
#' prompt <- build_habitat_prompt(c("Gadus morhua", "Oncorhynchus mykiss"),
#'   habitat_scheme = my_scheme
#' )
#' raw_text <- TaxaTools::prompt_api(prompt)
#' hab_tbl <- parse_hierarchical_habitat_response(raw_text, prompt$taxa,
#'   habitat_scheme = prompt
#' )
#' }
parse_hierarchical_habitat_response <- function(raw_text,
                                                taxon_list,
                                                habitat_scheme = NULL,
                                                extra_covariates = NULL,
                                                parent_rating = NULL,
                                                match_variants = FALSE) {
  # ---------------------------------------------------------------------------
  # Argument checks
  # ---------------------------------------------------------------------------
  if (!is.character(raw_text) || length(raw_text) != 1L || !nzchar(trimws(raw_text))) {
    stop("parse_hierarchical_habitat_response: 'raw_text' must be a length-1 non-empty character string.")
  }
  if (!is.character(taxon_list) || length(taxon_list) == 0L) {
    stop("parse_hierarchical_habitat_response: 'taxon_list' must be a non-empty character vector.")
  }
  # Remove NAs and warn about duplicates
  n_na <- sum(is.na(taxon_list))
  if (n_na > 0L) {
    warning(sprintf("parse_hierarchical_habitat_response: removing %d NA value(s) from taxon_list.", n_na))
    taxon_list <- taxon_list[!is.na(taxon_list)]
  }
  n_dup <- sum(duplicated(taxon_list))
  if (n_dup > 0L) {
    warning(sprintf("parse_hierarchical_habitat_response: removing %d duplicate(s) from taxon_list.", n_dup))
    taxon_list <- unique(taxon_list)
  }

  # A CONDITIONAL tree prompt (build_habitat_prompt(habitat_tree =, parent =)) is answered within its parent; the answer is
  # made absolute below with each taxon's parent rating, so a rating must be given for every taxon asked.
  cond_parent <- if (inherits(habitat_scheme, "habitat_prompt")) habitat_scheme$parent else NULL
  if (!is.null(cond_parent)) {
    if (is.null(parent_rating)) {
      stop(sprintf(paste0("parse_hierarchical_habitat_response: the prompt is conditional on '%s'; 'parent_rating' ",
                          "(named numeric: each taxon's absolute weight for '%s') is required."), cond_parent, cond_parent),
           call. = FALSE)
    }
    if (!is.numeric(parent_rating) || is.null(names(parent_rating)) || anyNA(parent_rating) ||
        any(parent_rating < 0 | parent_rating > 1)) {
      stop("parse_hierarchical_habitat_response: 'parent_rating' must be a named numeric vector of values in [0, 1].", call. = FALSE)
    }
    no_rating <- setdiff(taxon_list, names(parent_rating))
    if (length(no_rating) > 0L) {
      stop(sprintf("parse_hierarchical_habitat_response: 'parent_rating' has no value for %d taxon(s): %s.",
                   length(no_rating), paste(head(no_rating, 10), collapse = ", ")), call. = FALSE)
    }
  } else if (!is.null(parent_rating)) {
    stop("parse_hierarchical_habitat_response: 'parent_rating' applies only to a conditional prompt (build_habitat_prompt(parent =)).",
         call. = FALSE)
  }

  # ---------------------------------------------------------------------------
  # Resolve scheme and expected habitat columns from the prompt object
  # ---------------------------------------------------------------------------
  expected_hab_cols <- NULL
  scheme <- NULL

  compounds <- list()
  compound_rule <- "sum"
  scheme_cols <- NULL
  if (inherits(habitat_scheme, "habitat_prompt")) {
    expected_hab_cols <- habitat_scheme$habitat_cols # ordered vector from build_habitat_prompt()
    scheme <- habitat_scheme$scheme # validated dataframe (or NULL for IUCN)
    compounds <- habitat_scheme$compounds %||% list()
    compound_rule <- habitat_scheme$compound_rule %||% "sum"
    scheme_cols <- habitat_scheme$scheme_cols
  } else if (is.data.frame(habitat_scheme)) {
    # A bare dataframe: derive cols the same way build_habitat_prompt() would
    scheme <- tryCatch(.validate_habitat_scheme_local(habitat_scheme), error = function(e) NULL)
    if (!is.null(scheme)) {
      if (.is_two_level_local(scheme)) {
        expected_hab_cols <- unique(scheme$l2_name[!is.na(scheme$l2_name) &
          nzchar(trimws(scheme$l2_name))])
      } else {
        expected_hab_cols <- unique(scheme$l1_name)
        if ("parts" %in% names(habitat_scheme) && any(!is.na(habitat_scheme$parts))) {
          sc2 <- scheme; sc2$parts <- as.character(habitat_scheme$parts)[match(scheme$l1_name, habitat_scheme$l1_name)]
          sp <- .compounds_from_scheme(sc2)
          scheme_cols <- expected_hab_cols
          expected_hab_cols <- sp$asked
          compounds <- sp$compounds
        }
      }
    }
  }
  # NULL habitat_scheme or unrecognised type: expected_hab_cols stays NULL;
  # all numeric columns are treated as habitat weights (IUCN wide mode).

  # ---------------------------------------------------------------------------
  # Strip fences and extract the CSV block
  # ---------------------------------------------------------------------------
  cleaned <- .strip_and_extract_csv(raw_text)

  # A single-taxon request often comes back as one bare data row with no
  # header (the model treats the header as redundant for one line).
  # utils::read.csv() would then read that data row AS the header and report
  # zero rows. When the expected column layout is known from the prompt
  # object, and the row's field count matches it, the header is supplied.
  cleaned <- .supply_missing_header(cleaned, expected_hab_cols, extra_covariates)

  # Strip duplicate header rows that appear when multi-chunk responses are
  # concatenated directly (e.g. via paste() in Path 2, or in tests).
  # .combine_chunk_responses handles this for the API path, but parse() should
  # be robust regardless of how raw_text was assembled.
  cleaned_lines <- strsplit(cleaned, "\n", fixed = TRUE)[[1]]
  if (length(cleaned_lines) > 1L) {
    header_line <- cleaned_lines[1L]
    dup_header <- cleaned_lines[-1L] == header_line
    if (any(dup_header)) {
      cleaned_lines <- c(header_line, cleaned_lines[-1L][!dup_header])
    }
  }

  # Repair rows whose free-text columns (habitat_best_guess,
  # ecoregion_best_guess) contain a literal, unquoted comma -- see
  # .repair_unquoted_commas()'s own docs for the exact failure mode this
  # guards against (a real, confirmed bug: an unquoted embedded comma
  # silently corrupts every column to its right, and -- because the data
  # row then has one MORE field than the header -- utils::read.csv()'s
  # row-name-inference rule kicks in and moves taxon_name into the
  # invisible row name instead of the taxon_name column).
  cleaned_lines <- .repair_unquoted_commas(cleaned_lines)
  cleaned <- paste(cleaned_lines, collapse = "\n")

  # ---------------------------------------------------------------------------
  # Parse CSV
  # ---------------------------------------------------------------------------
  parsed <- tryCatch(
    utils::read.csv(
      text = cleaned, stringsAsFactors = FALSE,
      strip.white = TRUE, check.names = FALSE,
      na.strings = c("", "NA", "N/A")
    ),
    error = function(e) {
      stop(
        "parse_hierarchical_habitat_response: CSV parsing failed: ", e$message,
        "\nFirst line of extracted block: ",
        strsplit(cleaned, "\n")[[1]][1],
        call. = FALSE
      )
    }
  )

  if (nrow(parsed) == 0L) {
    stop(
      "parse_hierarchical_habitat_response: CSV parsed successfully but contains ",
      "no data rows. Check the LLM response."
    )
  }

  # ---------------------------------------------------------------------------
  # Standardise taxon column name
  # ---------------------------------------------------------------------------
  parsed <- .standardise_taxon_col(parsed)

  if (!"taxon_name" %in% names(parsed)) {
    stop(
      "parse_hierarchical_habitat_response: could not identify a taxon name column. ",
      "Column names found: ", paste(names(parsed), collapse = ", ")
    )
  }

  parsed$taxon_name <- trimws(as.character(parsed$taxon_name))
  # nzchar(NA) returns NA (not FALSE) -- must guard explicitly
  parsed <- parsed[!is.na(parsed$taxon_name) & nzchar(parsed$taxon_name), ,
    drop = FALSE
  ]
  # match_variants (SPEC_habitat_omissions_v1, 12-18): a returned name that is not requested is renamed to a requested name only when
  # its normalised key equals the key of EXACTLY ONE requested taxon that no returned row already holds; the rest are kept aside
  # as "unrequested" (named in the missing-taxa warning, names only).
  unrequested <- character(0)
  if (isTRUE(match_variants)) {
    rv <- .recover_variant_names(parsed$taxon_name, taxon_list)
    parsed$taxon_name <- rv$names
    unrequested <- rv$unrequested
  }

  # ---------------------------------------------------------------------------
  # Separate text columns before numeric detection
  # ---------------------------------------------------------------------------
  has_best_guess <- "habitat_best_guess" %in% names(parsed)
  has_ecoregion_guess <- "ecoregion_best_guess" %in% names(parsed)

  # ---------------------------------------------------------------------------
  # Identify numeric weight columns
  # ---------------------------------------------------------------------------
  protected_cols <- c(
    "taxon_name",
    if (has_best_guess) "habitat_best_guess",
    if (has_ecoregion_guess) "ecoregion_best_guess"
  )
  numeric_candidates <- setdiff(names(parsed), protected_cols)

  # A column is a weight col if:
  #   (a) it is named in expected_hab_cols (explicit scheme) -- always include, OR
  #   (b) at least half its non-NA values parse as numeric (heuristic for NULL scheme), OR
  #   (c) all its values are NA -- plausibly numeric; will be coerced to 0.
  # Case (c) matters for single-row inputs where the LLM wrote "NA" for a weight.
  is_weight_col <- vapply(numeric_candidates, function(col) {
    if (!is.null(expected_hab_cols) &&
      (col %in% expected_hab_cols || col %in% c("Other_weight", "Other"))) {
      return(TRUE)
    }
    vals <- suppressWarnings(as.numeric(parsed[[col]]))
    n_numeric <- sum(!is.na(vals))
    n_total <- length(vals)
    n_numeric >= max(1L, as.integer(n_total / 2)) || all(is.na(vals))
  }, logical(1))

  weight_cols <- numeric_candidates[is_weight_col]

  for (wc in weight_cols) {
    parsed[[wc]] <- suppressWarnings(as.numeric(parsed[[wc]]))
    parsed[[wc]][is.na(parsed[[wc]])] <- 0
  }

  # ---------------------------------------------------------------------------
  # Validate / align against expected habitat columns
  # ---------------------------------------------------------------------------
  if (!is.null(expected_hab_cols)) {
    missing_expected <- setdiff(expected_hab_cols, weight_cols)
    if (length(missing_expected) > 0L) {
      warning(sprintf(
        paste0(
          "parse_hierarchical_habitat_response: %d expected habitat column(s) ",
          "absent from LLM response: %s. Added with weight 0."
        ),
        length(missing_expected),
        paste(head(missing_expected, 5), collapse = ", ")
      ), call. = FALSE)
      for (mc in missing_expected) {
        parsed[[mc]] <- 0
      }
      weight_cols <- c(weight_cols, missing_expected)
    }

    # Columns not in expected set and not Other/Other_weight -> fold into Other_weight
    extra_cols <- setdiff(
      weight_cols,
      c(expected_hab_cols, "Other_weight", "Other")
    )
    if (length(extra_cols) > 0L) {
      warning(sprintf(
        paste0(
          "parse_hierarchical_habitat_response: LLM returned %d unrecognised ",
          "habitat column(s): %s. Folded into Other_weight."
        ),
        length(extra_cols),
        paste(head(extra_cols, 5), collapse = ", ")
      ), call. = FALSE)
      other_col <- if ("Other_weight" %in% weight_cols) "Other_weight" else "Other"
      if (!other_col %in% names(parsed)) {
        parsed[[other_col]] <- 0
      }
      for (ec in extra_cols) {
        parsed[[other_col]] <- parsed[[other_col]] + parsed[[ec]]
        parsed[[ec]] <- NULL
        weight_cols <- setdiff(weight_cols, ec)
      }
    }
  }

  # ---------------------------------------------------------------------------
  # Standardise Other_weight column name
  # ---------------------------------------------------------------------------
  if ("Other" %in% weight_cols && !"Other_weight" %in% weight_cols) {
    names(parsed)[names(parsed) == "Other"] <- "Other_weight"
    weight_cols[weight_cols == "Other"] <- "Other_weight"
  }
  if (!"Other_weight" %in% weight_cols) {
    parsed[["Other_weight"]] <- 0
    weight_cols <- c(weight_cols, "Other_weight")
  }

  pure_hab_cols <- setdiff(weight_cols, "Other_weight")

  # ---------------------------------------------------------------------------
  # Warn on rows that don't sum to ~1.0
  # ---------------------------------------------------------------------------
  row_sums <- rowSums(parsed[, weight_cols, drop = FALSE], na.rm = TRUE)
  bad_rows <- abs(row_sums - 1) > 0.05 & row_sums > 0
  if (any(bad_rows)) {
    warning(sprintf(
      paste0(
        "parse_hierarchical_habitat_response: %d row(s) have habitat weights ",
        "not summing to 1.0 (tolerance 0.05). First offenders: %s. ",
        "Weights have NOT been renormalised."
      ),
      sum(bad_rows),
      paste(head(parsed$taxon_name[bad_rows], 3), collapse = ", ")
    ), call. = FALSE)
  }

  # Conditional -> absolute: each weight times the taxon's parent rating (checked against the conditional sums above).
  # A returned name that was not asked has no rating and gets NA weights.
  if (!is.null(cond_parent)) {
    r_row <- unname(parent_rating[parsed$taxon_name])
    for (wc in weight_cols) parsed[[wc]] <- parsed[[wc]] * r_row
  }

  # ---------------------------------------------------------------------------
  # habitat_best_guess column
  # ---------------------------------------------------------------------------
  if (!has_best_guess) {
    parsed[["habitat_best_guess"]] <- ""
  } else {
    parsed[["habitat_best_guess"]][is.na(parsed[["habitat_best_guess"]])] <- ""
    parsed[["habitat_best_guess"]] <- trimws(as.character(parsed[["habitat_best_guess"]]))
  }

  # ---------------------------------------------------------------------------
  # ecoregion_best_guess column (present when geographic_context was used)
  # ---------------------------------------------------------------------------
  if (has_ecoregion_guess) {
    parsed[["ecoregion_best_guess"]][is.na(parsed[["ecoregion_best_guess"]])] <- ""
    parsed[["ecoregion_best_guess"]] <- trimws(as.character(parsed[["ecoregion_best_guess"]]))
  }

  # ---------------------------------------------------------------------------
  # Compound labels: derive each as the max over its parts (see @details).
  # The scheme's own labels become the habitat columns; the parts are kept.
  # ---------------------------------------------------------------------------
  part_cols <- character(0)
  if (length(compounds) > 0L) {
    parsed <- .derive_compound_weights(parsed, compounds, compound_rule)
    part_cols <- setdiff(pure_hab_cols, scheme_cols)
    pure_hab_cols <- scheme_cols
  }

  # ---------------------------------------------------------------------------
  # Habitat convenience column: argmax of all weight columns
  # ---------------------------------------------------------------------------
  all_weight_cols <- c(pure_hab_cols, "Other_weight")
  weight_mat <- as.matrix(parsed[, all_weight_cols, drop = FALSE])
  weight_mat[is.na(weight_mat)] <- 0
  best_idx <- max.col(weight_mat, ties.method = "first")
  col_labels <- sub("^Other_weight$", "Other", all_weight_cols)
  parsed[["Habitat"]] <- col_labels[best_idx]
  parsed[["Habitat"]][rowSums(weight_mat) == 0] <- NA_character_

  # ---------------------------------------------------------------------------
  # Habitat breadth: what the argmax above throws away.
  #
  # Levins' B over the SCHEME columns only (Other_weight excluded -- it measures
  # failure to place the taxon, not a broad niche). Units are effective number
  # of habitats: 1.0 = pure specialist, max = length(pure_hab_cols).
  # ---------------------------------------------------------------------------
  parsed[["habitat_breadth"]] <- .compute_habitat_breadth(parsed, pure_hab_cols)

  # ---------------------------------------------------------------------------
  # Warn on missing taxa
  # ---------------------------------------------------------------------------
  parsed <- .warn_missing_taxa(
    parsed, taxon_list,
    "parse_hierarchical_habitat_response",
    unrequested = unrequested
  )

  # ---------------------------------------------------------------------------
  # Retain any requested extra_covariates columns
  # ---------------------------------------------------------------------------
  covariate_keep <- if (!is.null(extra_covariates)) {
    intersect(extra_covariates, names(parsed))
  } else {
    character(0)
  }

  # ---------------------------------------------------------------------------
  # Canonical column order; drop non-scheme leftovers
  # ---------------------------------------------------------------------------
  col_order <- c(
    "taxon_name", pure_hab_cols, part_cols, "Other_weight",
    "habitat_best_guess",
    if (has_ecoregion_guess) "ecoregion_best_guess",
    "Habitat", "habitat_breadth", covariate_keep
  )
  out <- parsed[, intersect(col_order, names(parsed)), drop = FALSE]

  # Declare which columns ARE the weights, so downstream consumers do not have
  # to infer it from column types. Includes Other_weight, matching exactly what
  # .detect_habitat_cols()'s type scan would have picked up -- this records the
  # existing contract, it does not change it.
  attr(out, "habitat_cols") <- c(
    pure_hab_cols,
    if ("Other_weight" %in% names(out)) "Other_weight"
  )
  out
}


# ==============================================================================
# Internal helpers
# ==============================================================================


#' Local scheme validator used when a bare dataframe is passed as habitat_scheme.
#' Mirrors .validate_habitat_scheme() from build_habitat_prompt.R but kept local
#' to avoid cross-file dependency in this helper path.
#' @noRd
.validate_habitat_scheme_local <- function(scheme) {
  if (!is.data.frame(scheme) || !"l1_name" %in% names(scheme)) {
    return(NULL)
  }
  if (!"l2_code" %in% names(scheme)) scheme$l2_code <- NA_character_
  if (!"l2_name" %in% names(scheme)) scheme$l2_name <- NA_character_
  if (!"realm" %in% names(scheme)) scheme$realm <- NA_character_
  scheme[, c("l1_name", "l2_code", "l2_name", "realm")]
}


#' Local .is_two_level for bare-dataframe scheme validation path
#' @noRd
.is_two_level_local <- function(scheme) {
  if (is.null(scheme)) {
    return(FALSE)
  }
  all(c("l1_name", "l2_name") %in% names(scheme)) &&
    any(!is.na(scheme$l2_name) & nzchar(trimws(scheme$l2_name)))
}


#' Repair data rows whose free-text columns contain an unquoted comma
#'
#' \code{build_habitat_prompt()} asks the LLM to write raw CSV, and instructs
#' it (\code{.build_single_prompt()}'s OUTPUT FORMAT rules) to quote any
#' free-text field that itself contains a comma. LLMs do not reliably follow
#' that instruction: a real, confirmed case had \code{habitat_best_guess} =
#' \code{"Continental shelf demersal (30-200 m), including deeper muddy/sandy
#' bottoms and coastal pelagic waters"} written back UNQUOTED, with its own
#' internal comma left as a bare field separator.
#'
#' Left unrepaired, this corrupts the row silently rather than erroring: the
#' data row then has one MORE comma-separated field than the header, and
#' \code{utils::read.csv()} (via base \code{read.table()}'s documented
#' behaviour for exactly this header/data field-count mismatch) treats the
#' FIRST field as an implicit row name rather than a data column. Every
#' subsequent value shifts one column to the left -- \code{taxon_name} reads
#' as a numeric habitat weight, \code{Other_weight} reads as the first half
#' of the free-text description, and the true taxon name ends up as the
#' (invisible, unless \code{row.names(x)} is checked) row name instead of
#' the \code{taxon_name} column. This is exactly the symptom a reviewer
#' found live-testing this function.
#'
#' Fixes it at the source rather than patching the symptom: merges the
#' overflow field(s) back into \code{habitat_best_guess} (and, if present,
#' \code{ecoregion_best_guess} -- the only two columns this scheme ever asks
#' the LLM to write as free text) and re-quotes the merged value, so
#' \code{utils::read.csv()} parses the row correctly regardless of whether
#' the LLM ever quotes anything. When both free-text columns are present and
#' more than one extra field appears, the LAST extra-span field is assumed
#' to belong to \code{ecoregion_best_guess} (a short place name, the least
#' likely of the two to itself contain an internal comma) and everything
#' else is merged into \code{habitat_best_guess} -- a documented heuristic,
#' not a proof, for the rare case of commas in both free-text fields at once.
#'
#' @param lines Character vector, one CSV line per element, header first
#'   (already fence-stripped and trimmed of preamble/postamble).
#' @return Character vector, same length as \code{lines}, with any
#'   overflowing data row repaired. Rows that already match the header's
#'   field count are returned unchanged. Returns \code{lines} unchanged if
#'   there is no \code{habitat_best_guess} column to repair against.
#' @noRd
.repair_unquoted_commas <- function(lines) {
  if (length(lines) < 2L) {
    return(lines)
  }

  header <- strsplit(lines[1L], ",", fixed = TRUE)[[1]]
  n_header <- length(header)

  guess_idx <- which(header == "habitat_best_guess")
  if (length(guess_idx) == 0L) {
    return(lines)
  }
  guess_idx <- guess_idx[1L]

  eco_idx <- which(header == "ecoregion_best_guess")
  has_eco_next <- length(eco_idx) > 0L && eco_idx[1L] == guess_idx + 1L
  n_free_cols <- if (has_eco_next) 2L else 1L

  for (i in seq(2L, length(lines))) {
    if (!nzchar(lines[i])) next

    # Quote-aware field count FIRST: a row already correctly quoted around
    # its own embedded comma (either because the LLM followed the prompt's
    # quoting instruction, or because a caller pre-cleaned it) already
    # parses correctly via utils::read.csv()'s own quote handling and must
    # be left untouched here -- naive comma-splitting below does not
    # understand quoting and would otherwise "repair" (and corrupt, via
    # double-quoting) a field that was never broken.
    con <- textConnection(lines[i])
    quoted_count <- tryCatch(
      utils::count.fields(con, sep = ",", quote = "\""),
      error = function(e) NA_integer_
    )
    close(con)
    if (!is.na(quoted_count) && quoted_count <= n_header) next

    fields <- strsplit(lines[i], ",", fixed = TRUE)[[1]]
    n_extra <- length(fields) - n_header
    if (n_extra <= 0L) next # already matches the header -- nothing to repair

    mid_start <- guess_idx
    mid_end <- guess_idx + n_extra + (n_free_cols - 1L)
    if (mid_end > length(fields)) next # malformed beyond repair -- leave as-is, read.csv() will error informatively

    before <- if (mid_start > 1L) fields[seq_len(mid_start - 1L)] else character(0)
    mid_fields <- fields[mid_start:mid_end]
    after <- if (mid_end < length(fields)) fields[(mid_end + 1L):length(fields)] else character(0)

    if (n_free_cols == 2L) {
      hbg_raw <- paste(mid_fields[seq_len(length(mid_fields) - 1L)], collapse = ",")
      eco_raw <- mid_fields[length(mid_fields)]
      repaired_mid <- c(.quote_csv_field(hbg_raw), eco_raw)
    } else {
      hbg_raw <- paste(mid_fields, collapse = ",")
      repaired_mid <- .quote_csv_field(hbg_raw)
    }

    lines[i] <- paste(c(before, repaired_mid, after), collapse = ",")
  }

  lines
}


#' Quote a CSV field value, escaping any embedded double quotes
#' @noRd
.quote_csv_field <- function(x) {
  paste0('"', gsub('"', '""', x, fixed = TRUE), '"')
}


#' Remove markdown fences; find header row; trim preamble and postamble.
#' Returns a single character string suitable for utils::read.csv(text = ...).
#' Supply the CSV header when the response carries data rows only
#'
#' Returns `cleaned` unchanged when it already starts with a header naming
#' `taxon_name`, when the expected habitat columns are unknown, or when the
#' first row's field count matches neither expected layout (with or without
#' `ecoregion_best_guess`). Otherwise prepends the header the prompt asked
#' for, so `utils::read.csv()` sees the data row as data.
#' @noRd
.supply_missing_header <- function(cleaned, expected_hab_cols, extra_covariates) {
  lines <- strsplit(cleaned, "\n", fixed = TRUE)[[1]]
  lines <- lines[nzchar(trimws(lines))]
  if (length(lines) == 0L || grepl("taxon_name", lines[1L], ignore.case = TRUE)) {
    return(cleaned)
  }
  if (is.null(expected_hab_cols) || length(expected_hab_cols) == 0L) {
    return(cleaned)
  }
  n_fields <- tryCatch(
    ncol(utils::read.csv(text = lines[1L], header = FALSE, stringsAsFactors = FALSE)),
    error = function(e) NA_integer_
  )
  base <- c("taxon_name", expected_hab_cols, "Other_weight", "habitat_best_guess")
  layouts <- list(
    c(base, extra_covariates),
    c(base, "ecoregion_best_guess", extra_covariates)
  )
  hit <- Filter(function(h) length(h) == n_fields, layouts)
  if (length(hit) == 0L) {
    return(cleaned)
  }
  message(
    "parse_hierarchical_habitat_response: the response had no header row; ",
    "supplied the ", n_fields, "-column header from the prompt."
  )
  paste(c(paste(hit[[1L]], collapse = ","), lines), collapse = "\n")
}

#' @noRd
.strip_and_extract_csv <- function(raw_text) {
  txt <- gsub("```[a-zA-Z]*\n?", "", raw_text)
  txt <- gsub("```", "", txt)
  lines <- trimws(strsplit(txt, "\n")[[1]])

  # Header row must contain "taxon_name" and a comma
  header_idx <- which(grepl("taxon_name", lines, ignore.case = TRUE) &
    grepl(",", lines, fixed = TRUE))[1]
  if (is.na(header_idx)) {
    return(trimws(txt))
  }

  # Trim preamble
  lines <- lines[header_idx:length(lines)]

  # Trim postamble: keep header + any line with a comma
  is_csv_line <- grepl(",", lines, fixed = TRUE) | seq_along(lines) == 1L
  last_csv <- max(which(is_csv_line))
  lines <- lines[1:last_csv]

  # Drop blank lines
  lines <- lines[nzchar(lines)]

  paste(lines, collapse = "\n")
}


#' Standardise the taxon name column to "taxon_name".
#' @noRd
.standardise_taxon_col <- function(parsed) {
  if ("taxon_name" %in% names(parsed)) {
    return(parsed)
  }
  tax_col <- grep("taxon|species|name", names(parsed),
    ignore.case = TRUE, value = TRUE
  )[1]
  if (!is.na(tax_col)) parsed[["taxon_name"]] <- parsed[[tax_col]]
  parsed
}


#' Warn about taxa in taxon_list absent from the parsed response.
#' Returns parsed unchanged (for call-chain compatibility).
#' @noRd
.warn_missing_taxa <- function(parsed, taxon_list, fn_name, unrequested = character(0)) {
  returned <- trimws(parsed[["taxon_name"]])
  missing <- setdiff(taxon_list, returned)
  if (length(missing) > 0L) {
    warning(sprintf(
      "%s: %d taxon/taxa missing from response: %s%s",
      fn_name, length(missing), paste(head(missing, 5), collapse = ", "),
      if (length(unrequested)) sprintf("; the response also named %d taxon/taxa not requested: %s", length(unrequested),
                                       paste(head(unrequested, 5), collapse = ", ")) else ""
    ), call. = FALSE)
  }
  parsed
}


#' Null-coalescing operator (local copy for this file)


#' Normalised key of a taxon name for variant matching: lower case; everything from the first "(" dropped; a trailing author/year
#' dropped; quotes and periods removed; whitespace collapsed; the first 2-3 words kept.
#' @noRd
.taxon_variant_key <- function(x) {
  k <- tolower(as.character(x))
  k <- sub("\\(.*$", "", k)
  k <- sub("[[:space:],]+[a-z][a-z'-]+,?[[:space:]]*[0-9]{4}[[:space:]]*$", "", k)
  k <- gsub("[\"'.]", " ", k)
  k <- gsub("[[:space:]]+", " ", trimws(k))
  vapply(strsplit(k, " ", fixed = TRUE), function(w) paste(utils::head(w, 3L), collapse = " "), character(1))
}

#' Rename returned names that are unrequested variants of exactly one requested taxon (SPEC_habitat_omissions_v1 (b)).
#' Returns list(names = the renamed vector, unrequested = returned names left unmatched).
#' @noRd
.recover_variant_names <- function(returned, requested) {
  out <- returned
  unreq <- which(!returned %in% requested)
  if (!length(unreq)) return(list(names = out, unrequested = character(0)))
  rk <- .taxon_variant_key(requested)
  held <- intersect(requested, returned)
  left <- character(0)
  for (i in unreq) {
    hit <- requested[rk == .taxon_variant_key(returned[i])]
    if (length(hit) == 1L && !hit %in% held) { out[i] <- hit; held <- c(held, hit) } else left <- c(left, returned[i])
  }
  list(names = out, unrequested = left)
}

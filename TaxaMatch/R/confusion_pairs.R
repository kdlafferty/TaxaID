# ==============================================================================
# confusion_pairs: one store for expected confusion between two taxa.
#
# A row says "items of taxon_a are expected to score as taxon_b" (or both
# ways). The same table is written by a user (a known mimic pair), by an
# adjudicated review (an LLM or a person decided a flagged reference is right
# and resembles its partner), and by a measured confusion profile
# (TaxaLikely::train_likelihood_model(expected_confusion =
# "phylogeny_or_profile")). TaxaLikely::add_mimic_candidates() reads it.
# Read and written only through the exported helpers below, so no two
# packages share a hidden path.
# ==============================================================================

.CONFUSION_PAIRS_COLUMNS <- c(
  "taxon_a", "taxon_b", "direction", "source", "data_type", "n_items",
  "share", "decided_at", "decided_by", "note"
)
.CONFUSION_DIRECTIONS <- c("both", "a_to_b", "b_to_a")
.CONFUSION_SOURCES <- c("user", "review_llm", "review_human", "measured")
.CONFUSION_DATA_TYPES <- c("sequence", "image", "acoustic")

.empty_confusion_pairs <- function() {
  data.frame(
    taxon_a = character(0), taxon_b = character(0), direction = character(0),
    source = character(0), data_type = character(0), n_items = integer(0),
    share = numeric(0), decided_at = character(0), decided_by = character(0),
    note = character(0), stringsAsFactors = FALSE
  )
}

#' Validate a confusion-pairs table and fill its default columns
#'
#' The `confusion_pairs` schema holds expected confusion between two taxa:
#' "items of `taxon_a` are expected to score as `taxon_b`" (a Batesian mimic
#' and its model, a song mimic, a cryptic pair, or a marker that cannot
#' separate them). One table serves a user's own list of known pairs, the
#' write-back of an adjudicated review ([confusion_pairs_from_review()]) and
#' the measured profiles of a classifier validation set; see
#' `TaxaLikely::add_mimic_candidates()`, which reads it.
#'
#' @section Columns:
#' \describe{
#'   \item{`taxon_a`, `taxon_b`}{Character, required. Names as in the match
#'     data. Pairs at any rank are allowed; only species rows are added by
#'     `add_mimic_candidates()`.}
#'   \item{`direction`}{`"both"` (default), `"a_to_b"` (when A is a
#'     candidate, B is added; not the reverse) or `"b_to_a"`.}
#'   \item{`source`}{`"user"`, `"review_llm"`, `"review_human"` or
#'     `"measured"`. Filled with `source` when absent.}
#'   \item{`data_type`}{`"sequence"`, `"image"`, `"acoustic"`, or `NA` (applies
#'     to every data type). Filled with `data_type` when absent.}
#'   \item{`n_items`, `share`}{The evidence behind a measured or reviewed
#'     row (independent items of A, and their Jeffreys-smoothed share
#'     scoring as B); `NA` for a user row.}
#'   \item{`decided_at`, `decided_by`, `note`}{Provenance; character.}
#' }
#' Extra columns (for example a measured profile's score mean and variance)
#' are kept. A human row (`"review_human"`) outranks an LLM row for the same
#' pair; the store keeps both.
#'
#' @param pairs Data frame with at least `taxon_a` and `taxon_b`.
#' @param source Character scalar used where `pairs` has no `source` column.
#'   Default `"user"`.
#' @param data_type Character scalar or `NA` used where `pairs` has no
#'   `data_type` column. Default `NA` (every data type).
#' @return `pairs` with every schema column present and typed, rows with a
#'   missing name or a self-pair rejected (an error), exact duplicates
#'   dropped with a message.
#' @seealso [read_confusion_pairs()], [write_confusion_pairs()],
#'   [confusion_pairs_from_review()]
#' @examples
#' as_confusion_pairs(data.frame(taxon_a = "Milesia virginiensis", taxon_b = "Vespula maculifrons"))
#' @export
as_confusion_pairs <- function(pairs, source = "user", data_type = NA_character_) {
  if (!is.data.frame(pairs)) {
    stop("confusion pairs must be a data frame with columns taxon_a and taxon_b.", call. = FALSE)
  }
  names(pairs) <- tolower(names(pairs))
  miss <- setdiff(c("taxon_a", "taxon_b"), names(pairs))
  if (length(miss) > 0L) {
    stop(sprintf("confusion pairs are missing required column(s): %s", paste(miss, collapse = ", ")),
      call. = FALSE
    )
  }
  if (!is.character(source) || length(source) != 1L || !source %in% .CONFUSION_SOURCES) {
    stop(sprintf("source must be one of: %s", paste(.CONFUSION_SOURCES, collapse = ", ")), call. = FALSE)
  }
  if (length(data_type) != 1L || !(is.na(data_type) || data_type %in% .CONFUSION_DATA_TYPES)) {
    stop(sprintf("data_type must be NA or one of: %s", paste(.CONFUSION_DATA_TYPES, collapse = ", ")),
      call. = FALSE
    )
  }
  n <- nrow(pairs)
  fill <- list(
    direction = "both", source = source, data_type = as.character(data_type),
    n_items = NA_integer_, share = NA_real_, decided_at = NA_character_,
    decided_by = NA_character_, note = NA_character_
  )
  for (nm in names(fill)) {
    if (!nm %in% names(pairs)) pairs[[nm]] <- rep(fill[[nm]], n)
  }
  for (nm in c("taxon_a", "taxon_b", "direction", "source", "data_type", "decided_at", "decided_by", "note")) {
    pairs[[nm]] <- as.character(pairs[[nm]])
  }
  pairs$taxon_a <- trimws(pairs$taxon_a)
  pairs$taxon_b <- trimws(pairs$taxon_b)
  pairs$n_items <- as.integer(pairs$n_items)
  pairs$share <- as.numeric(pairs$share)
  pairs$direction[is.na(pairs$direction)] <- "both"
  pairs$source[is.na(pairs$source)] <- source

  bad_name <- is.na(pairs$taxon_a) | is.na(pairs$taxon_b) | !nzchar(pairs$taxon_a) | !nzchar(pairs$taxon_b)
  if (any(bad_name)) {
    stop(sprintf("confusion pairs: %d row(s) with a missing taxon_a or taxon_b.", sum(bad_name)), call. = FALSE)
  }
  self <- tolower(pairs$taxon_a) == tolower(pairs$taxon_b)
  if (any(self)) {
    stop(sprintf(
      "confusion pairs: %d self-pair(s) (taxon_a equals taxon_b), e.g. \"%s\".",
      sum(self), pairs$taxon_a[which(self)[1L]]
    ), call. = FALSE)
  }
  bad_dir <- !pairs$direction %in% .CONFUSION_DIRECTIONS
  if (any(bad_dir)) {
    stop(sprintf(
      "confusion pairs: direction must be one of %s; found %s.",
      paste(.CONFUSION_DIRECTIONS, collapse = ", "),
      paste(unique(pairs$direction[bad_dir]), collapse = ", ")
    ), call. = FALSE)
  }
  bad_src <- !pairs$source %in% .CONFUSION_SOURCES
  if (any(bad_src)) {
    stop(sprintf(
      "confusion pairs: source must be one of %s; found %s.",
      paste(.CONFUSION_SOURCES, collapse = ", "),
      paste(unique(pairs$source[bad_src]), collapse = ", ")
    ), call. = FALSE)
  }
  bad_dt <- !is.na(pairs$data_type) & !pairs$data_type %in% .CONFUSION_DATA_TYPES
  if (any(bad_dt)) {
    stop(sprintf(
      "confusion pairs: data_type must be NA or one of %s; found %s.",
      paste(.CONFUSION_DATA_TYPES, collapse = ", "),
      paste(unique(pairs$data_type[bad_dt]), collapse = ", ")
    ), call. = FALSE)
  }
  key <- do.call(paste, c(lapply(pairs[, c("taxon_a", "taxon_b", "direction", "source", "data_type"), drop = FALSE],
    function(x) tolower(ifelse(is.na(x), "<NA>", x))), sep = "\r"))
  dup <- duplicated(key)
  if (any(dup)) {
    message(sprintf("confusion pairs: %d duplicate row(s) dropped.", sum(dup)))
    pairs <- pairs[!dup, , drop = FALSE]
  }
  extra <- setdiff(names(pairs), .CONFUSION_PAIRS_COLUMNS)
  pairs <- pairs[, c(.CONFUSION_PAIRS_COLUMNS, extra), drop = FALSE]
  rownames(pairs) <- NULL
  pairs
}

#' Read a confusion-pairs store
#'
#' @param path Character. An `.rds` or `.csv` file written by
#'   [write_confusion_pairs()] (or a user's own table with at least
#'   `taxon_a` and `taxon_b`).
#' @return A validated confusion-pairs data frame (see [as_confusion_pairs()]);
#'   zero rows, with a message, when the file does not exist.
#' @seealso [write_confusion_pairs()]
#' @section Loading .rds files:
#' `read_confusion_pairs()` reads `path` with `readRDS()` when it is an
#' `.rds` file. In R before 4.4.0, loading a crafted `.rds` file can run code
#' (CVE-2024-27322). Load only `.rds` files that you or TaxaID wrote, or that
#' come from someone you trust (a shared confusion-pairs store included), and
#' use R 4.4.0 or later to load files from others.
#' @export
read_confusion_pairs <- function(path) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    stop("path must be a single file path.", call. = FALSE)
  }
  if (!file.exists(path)) {
    message(sprintf("read_confusion_pairs: no store at %s; returning an empty table.", path))
    return(.empty_confusion_pairs())
  }
  x <- if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    readRDS(path)
  } else {
    utils::read.csv(path, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  }
  if (nrow(x) == 0L) {
    return(.empty_confusion_pairs())
  }
  as_confusion_pairs(x)
}

#' Write rows to a confusion-pairs store
#'
#' Validates `pairs` ([as_confusion_pairs()]) and writes them to `path`,
#' appending to the rows already there unless `append = FALSE`. Exact
#' duplicates are dropped; rows that differ in `source` (for example an LLM
#' row and a human row for the same pair) are both kept.
#'
#' @param pairs Data frame of confusion pairs.
#' @param path Character. `.rds` (recommended; keeps column types) or `.csv`.
#' @param append Logical (default `TRUE`).
#' @return The full stored table, invisibly.
#' @seealso [read_confusion_pairs()]
#' @export
write_confusion_pairs <- function(pairs, path, append = TRUE) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    stop("path must be a single file path.", call. = FALSE)
  }
  if (!is.logical(append) || length(append) != 1L || is.na(append)) {
    stop("append must be TRUE or FALSE.", call. = FALSE)
  }
  new <- as_confusion_pairs(pairs)
  old <- if (append && file.exists(path)) suppressMessages(read_confusion_pairs(path)) else .empty_confusion_pairs()
  all <- as_confusion_pairs(dplyr::bind_rows(old, new))
  dir <- dirname(path)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    saveRDS(all, path)
  } else {
    utils::write.csv(all, path, row.names = FALSE)
  }
  invisible(all)
}

#' Turn adjudicated "expected confusion" reviews into confusion-pairs rows
#'
#' The write-back of an adjudication. A reviewed reference whose
#' explanation is `"systematic_confusion"` (the label is right; the item
#' resembles its partner: mimicry, convergence, a cryptic pair) becomes one
#' row (`taxon_a` = its `listed_taxon`, `taxon_b` = its
#' `best_disagreeing_taxon`, `direction = "a_to_b"`). Every other explanation
#' writes nothing here: a label error goes the existing way
#' (`reference_action`, [resolve_review_overrides()],
#' [remove_incongruent_references()]).
#'
#' @param review_result Data frame from [review_flagged_accessions()], or the
#'   same table after a person edited `accession_likely_explanation`. Needs
#'   `listed_taxon`, `best_disagreeing_taxon`, `accession_likely_explanation`.
#' @param source `"review_llm"` (default) or `"review_human"`.
#' @param data_type `"sequence"`, `"image"` or `"acoustic"`.
#' @param decided_by Character or `NA`: who decided (a model name, a person).
#' @param explanations Explanations that mean expected confusion. Default
#'   `"systematic_confusion"`.
#' @return A confusion-pairs data frame (possibly zero rows).
#' @seealso [write_confusion_pairs()], [review_flagged_accessions()]
#' @export
confusion_pairs_from_review <- function(review_result,
                                        source = c("review_llm", "review_human"),
                                        data_type = c("sequence", "image", "acoustic"),
                                        decided_by = NA_character_,
                                        explanations = "systematic_confusion") {
  source <- match.arg(source)
  data_type <- match.arg(data_type)
  if (!is.data.frame(review_result)) stop("review_result must be a data frame.", call. = FALSE)
  need <- c("listed_taxon", "best_disagreeing_taxon", "accession_likely_explanation")
  miss <- setdiff(need, names(review_result))
  if (length(miss) > 0L) {
    stop(sprintf("review_result is missing column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
  }
  k <- review_result$accession_likely_explanation %in% explanations &
    !is.na(review_result$best_disagreeing_taxon) & !is.na(review_result$listed_taxon) &
    tolower(trimws(review_result$best_disagreeing_taxon)) != tolower(trimws(review_result$listed_taxon))
  if (!any(k)) {
    return(.empty_confusion_pairs())
  }
  r <- review_result[k, , drop = FALSE]
  as_confusion_pairs(data.frame(
    taxon_a = r$listed_taxon, taxon_b = r$best_disagreeing_taxon, direction = "a_to_b",
    source = source, data_type = data_type, n_items = NA_integer_, share = NA_real_,
    decided_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), decided_by = as.character(decided_by),
    note = if ("accession" %in% names(r)) paste0("accession ", r$accession) else NA_character_,
    stringsAsFactors = FALSE
  ), source = source, data_type = data_type)
}

#' Sequence confusion summary: which clades each species' references hit
#'
#' Aggregates the per-partner votes of [evaluate_reference_accessions()]
#' (the pair table, `reference_pair_cache.rds`) by species pair, over the
#' independent partners in each accession's top `top_n`, so a reviewer sees
#' directly whether a disagreement is systematic (many independent
#' references of X hit Y) or one-off. Report only: no verdict depends on it.
#'
#' The reference screen's expectation is phylogenetic and it is built for
#' sequences: a hit that shares no rank at or finer than
#' `min_congruent_rank` with the reference counts against the label. This
#' summary describes that same table; it does not apply to classifier
#' (image, sound) scores.
#'
#' @param evaluation Data frame from [evaluate_reference_accessions()]
#'   (`accession`, `listed_taxon`).
#' @param cache_dir,pair_table Where the per-partner votes are: the same
#'   `cache_dir` the screen ran with, or a `pair_table` in memory (columns
#'   `id_x`, `id_y`, `p_match`, `pair_finest_common_rank`, `species_y`).
#' @param top_n Integer (default `5L`): the vote window, as in the screen.
#' @param params_key Character or `NULL`. When the pair table carries
#'   `params_key`, keep only votes cast under this key (default: every key
#'   the `evaluation` carries).
#' @return One row per (species_x, species_y) with species_x != species_y:
#'   `species_x`, `species_y`, `n_accessions_x` (accessions of X with votes),
#'   `n_accessions_hitting` (of those, how many have Y in their top `top_n`),
#'   `share` (Jeffreys-smoothed, `(k + 0.5) / (n + 1)`), `best_pident`
#'   (percent), `finest_common_rank`. Zero rows when there are no votes.
#' @seealso [refine_reference_verdicts()], [review_flagged_accessions()]
#' @export
confusion_summary <- function(evaluation, cache_dir = NULL, pair_table = NULL, top_n = 5L,
                              params_key = NULL) {
  empty <- data.frame(
    species_x = character(0), species_y = character(0), n_accessions_x = integer(0),
    n_accessions_hitting = integer(0), share = numeric(0), best_pident = numeric(0),
    finest_common_rank = character(0), stringsAsFactors = FALSE
  )
  if (!is.data.frame(evaluation) || !all(c("accession", "listed_taxon") %in% names(evaluation))) {
    stop("evaluation must be evaluate_reference_accessions() output (accession, listed_taxon).", call. = FALSE)
  }
  if (!is.numeric(top_n) || length(top_n) != 1L || is.na(top_n) || top_n < 1) {
    stop("top_n must be a single positive integer.", call. = FALSE)
  }
  if (is.null(pair_table)) {
    if (is.null(cache_dir)) stop("Supply either cache_dir (holding reference_pair_cache.rds) or pair_table.", call. = FALSE)
    pair_table <- .load_reference_pair_cache(cache_dir)
  }
  need <- c("id_x", "id_y", "p_match", "pair_finest_common_rank", "species_y")
  miss <- setdiff(need, names(pair_table))
  if (length(miss) > 0L) {
    stop(sprintf("pair_table is missing required columns: %s", paste(miss, collapse = ", ")), call. = FALSE)
  }
  if ("params_key" %in% names(pair_table)) {
    keys <- if (!is.null(params_key)) params_key else if ("params_key" %in% names(evaluation)) unique(evaluation$params_key[!is.na(evaluation$params_key)]) else NULL
    if (length(keys) > 0L) pair_table <- pair_table[pair_table$params_key %in% keys, , drop = FALSE]
  }
  pt <- pair_table[pair_table$id_x %in% evaluation$accession & pair_table$id_x != pair_table$id_y, , drop = FALSE]
  if (nrow(pt) == 0L) {
    message("confusion_summary: no per-partner votes for these accessions; empty summary.")
    return(empty)
  }
  # the vote's own window: each accession's top_n partners by identity (ties by id_y)
  pt <- pt[order(pt$id_x, -pt$p_match, pt$id_y), , drop = FALSE]
  pt <- pt[stats::ave(seq_len(nrow(pt)), pt$id_x, FUN = seq_along) <= top_n, , drop = FALSE]
  pt$species_x <- evaluation$listed_taxon[match(pt$id_x, evaluation$accession)]
  pt <- pt[!is.na(pt$species_x) & !is.na(pt$species_y), , drop = FALSE]
  if (nrow(pt) == 0L) {
    return(empty)
  }
  n_x <- tapply(pt$id_x, pt$species_x, function(v) length(unique(v)))
  pt <- pt[tolower(pt$species_x) != tolower(pt$species_y), , drop = FALSE]
  if (nrow(pt) == 0L) {
    return(empty)
  }
  key <- paste(pt$species_x, pt$species_y, sep = "\r")
  first <- !duplicated(key)
  k <- tapply(pt$id_x, key, function(v) length(unique(v)))
  best <- tapply(pt$p_match, key, max)
  fcr <- tapply(pt$pair_finest_common_rank, key, function(v) {
    v <- v[!is.na(v)]
    if (length(v)) names(sort(table(v), decreasing = TRUE))[1L] else NA_character_
  })
  out <- data.frame(
    species_x = pt$species_x[first], species_y = pt$species_y[first],
    stringsAsFactors = FALSE
  )
  kk <- key[first]
  out$n_accessions_x <- as.integer(n_x[out$species_x])
  out$n_accessions_hitting <- as.integer(k[kk])
  out$share <- (out$n_accessions_hitting + 0.5) / (out$n_accessions_x + 1)
  out$best_pident <- as.numeric(best[kk]) * 100
  out$finest_common_rank <- as.character(fcr[kk])
  out <- out[order(-out$n_accessions_hitting, out$species_x, out$species_y), , drop = FALSE]
  rownames(out) <- NULL
  out
}

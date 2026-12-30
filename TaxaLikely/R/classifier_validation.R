# ==============================================================================
# classifier_validation_to_raw_df()
# ==============================================================================

#' Reshape a classifier-scored labelled validation set into training pairs
#'
#' Turns a validation set of images or recordings of KNOWN species, each
#' scored by the classifier (one row per item x returned label x score),
#' into the pair table [train_likelihood_model()] accepts as `raw_df`. Each
#' row becomes one "pair": the item (`id_x`, with its true lineage in the
#' `.x` columns) against one returned label (`id_y`, with the label's
#' lineage in the `.y` columns), scored by the classifier (`p_match`). An
#' item scored on its own species' label is then a conspecific pair, on a
#' congener's label a congener pair, and so on, which is what the model
#' measures: how far below a true match a classifier scores a listed
#' relative, at each rank. Species in the validation set but outside the
#' label set behave as unreferenced species.
#'
#' Nothing in training or evaluation changes for such a table, except the
#' reference screen: [train_likelihood_model()] must use
#' `expected_confusion = "phylogeny_or_profile"` (its default `"auto"` picks
#' it for this table), because the screen's sequence rule (`"phylogeny"`)
#' would read expected resemblance (mimics, shared calls) as mislabelling.
#' The output carries `attr(, "evidence_type") = "classifier"`, which that
#' option requires and `"auto"` reads.
#' `score_transform = "logit"` is the expected setting for softmax-like
#' scores.
#'
#' @param validation_df Data frame, one row per (item, returned label).
#' @param item_col,truth_col,label_col,score_col Column names in
#'   `validation_df`: the item id, its TRUE species, the returned label and
#'   its score. Scores must be on a 0-1 scale (divide percentages by 100).
#' @param independence_col Column name or `NULL` (default). The item's
#'   independence key: items sharing it (one observation's several photos,
#'   one recording session's clips) are not independent evidence. `NULL`
#'   treats every item as its own group.
#' @param taxonomy Data frame or `NULL` (default). One row per species name
#'   (column `species`, matching both the true species and the labels) with
#'   a column for each coarser rank of `rank_system`. Names missing from it
#'   get their genus from the binomial and `NA` above. `NULL` uses the
#'   binomial genus only, so no family or coarser rank is available (the
#'   reference screen then reports "not computed", and only genus-level
#'   structure can be fitted).
#' @param rank_system Character vector, coarse to fine, ending in
#'   `"species"`. Default `c("family", "genus", "species")`.
#' @param data_type `"image"` (default) or `"acoustic"`; recorded as
#'   `attr(, "data_type")`.
#' @param name_groups `NULL` (default: names compared as strings, case
#'   ignored) or the run's name groups ([TaxaTools::taxaid_name_links()], or a
#'   data frame with `name` and `candidate`). Given, the true species, the
#'   returned labels and `taxonomy$species` are compared by their candidate
#'   label ([TaxaTools::taxaid_name_label()]): a truth held under a synonym of
#'   its label is a conspecific pair and finds its ranks in `taxonomy`, and
#'   `species.x`/`species.y` hold the label. `id_y` keeps the classifier's own
#'   label string.
#' @return A data frame with `id_x`, `id_y` (`"label:<name>"`), `p_match`,
#'   `coverage` (1: classifier scores have no alignment coverage),
#'   `independence_group`, and `<rank>.x`/`<rank>.y` for every rank, with
#'   attributes `evidence_type = "classifier"` and `data_type`. Zero rows (a
#'   message) for an empty input.
#' @seealso [train_likelihood_model()], [unreferenced_candidates()]
#' @examples
#' val <- data.frame(
#'   item = c("i1", "i1", "i2", "i2"), truth = "Aus alpha",
#'   label = c("Aus alpha", "Bus beta", "Aus alpha", "Bus beta"),
#'   score = c(0.8, 0.1, 0.7, 0.2), session = c("s1", "s1", "s2", "s2")
#' )
#' tax <- data.frame(species = c("Aus alpha", "Bus beta"), genus = c("Aus", "Bus"), family = "Xidae")
#' raw <- classifier_validation_to_raw_df(val, "item", "truth", "label", "score",
#'   independence_col = "session", taxonomy = tax
#' )
#' @export
classifier_validation_to_raw_df <- function(validation_df,
                                            item_col = "item_id",
                                            truth_col = "true_species",
                                            label_col = "label",
                                            score_col = "score",
                                            independence_col = NULL,
                                            taxonomy = NULL,
                                            rank_system = c("family", "genus", "species"),
                                            data_type = c("image", "acoustic"),
                                            name_groups = NULL) {
  data_type <- match.arg(data_type)
  if (!is.null(name_groups)) TaxaTools::taxaid_name_label(character(0), name_groups) # validates the groups
  if (!is.data.frame(validation_df)) stop("validation_df must be a data frame.", call. = FALSE)
  cols <- c(item_col, truth_col, label_col, score_col, independence_col)
  miss <- setdiff(cols, names(validation_df))
  if (length(miss) > 0L) {
    stop(sprintf("validation_df is missing column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
  }
  rank_system <- tolower(rank_system)
  if (!is.character(rank_system) || length(rank_system) < 2L || utils::tail(rank_system, 1L) != "species") {
    stop("rank_system must be a character vector, coarse to fine, ending in \"species\".", call. = FALSE)
  }
  if (!is.null(taxonomy)) {
    if (!is.data.frame(taxonomy) || !"species" %in% names(taxonomy)) {
      stop("taxonomy must be a data frame with a species column.", call. = FALSE)
    }
    names(taxonomy) <- tolower(names(taxonomy))
  }

  item <- as.character(validation_df[[item_col]])
  truth <- trimws(as.character(validation_df[[truth_col]]))
  label <- trimws(as.character(validation_df[[label_col]]))
  score <- suppressWarnings(as.numeric(validation_df[[score_col]]))
  bad <- is.na(item) | is.na(truth) | is.na(label) | is.na(score)
  if (any(bad)) {
    message(sprintf("classifier_validation_to_raw_df: %d row(s) with a missing item, truth, label or score dropped.", sum(bad)))
  }
  if (any(score[!bad] > 1 | score[!bad] < 0)) {
    stop("scores must lie in [0, 1] (divide percentages by 100).", call. = FALSE)
  }
  grp <- if (is.null(independence_col)) item else as.character(validation_df[[independence_col]])
  grp[is.na(grp)] <- item[is.na(grp)]
  keep <- !bad
  item <- item[keep]
  truth <- truth[keep]
  label <- label[keep]
  score <- score[keep]
  grp <- grp[keep]

  out <- data.frame(
    # paste0() on a zero-length vector returns "label:" (length 1); guard the empty table
    id_x = item, id_y = if (length(label)) paste0("label:", label) else character(0),
    p_match = score, coverage = rep(1, length(item)),
    independence_group = grp, stringsAsFactors = FALSE
  )
  coarser <- setdiff(rank_system, "species")
  no_tax <- character(0)
  lineage <- function(sp) {
    res <- data.frame(species = sp, stringsAsFactors = FALSE)
    k <- if (is.null(taxonomy)) rep(NA_integer_, length(sp)) else match(tolower(sp), tolower(taxonomy$species))
    for (r in coarser) {
      v <- if (!is.null(taxonomy) && r %in% names(taxonomy)) as.character(taxonomy[[r]])[k] else rep(NA_character_, length(sp))
      if (r == "genus") {
        bin <- ifelse(grepl(" ", sp), sub(" .*$", "", sp), NA_character_)
        v[is.na(v)] <- bin[is.na(v)]
      }
      res[[r]] <- v
    }
    no_tax <<- unique(c(no_tax, sp[is.na(k)]))
    res
  }
  # name_groups: the truth, the label and the taxonomy's names meet as one taxon under its label (synonyms),
  # so a true match is a conspecific pair and the truth finds its ranks; the label ids (id_y) stay as scored
  lab <- if (is.null(name_groups)) identity else function(x) TaxaTools::taxaid_name_label(x, name_groups)
  if (!is.null(name_groups) && !is.null(taxonomy)) taxonomy$species <- lab(as.character(taxonomy$species))
  lx <- lineage(lab(truth))
  ly <- lineage(lab(label))
  for (r in rank_system) {
    out[[paste0(r, ".x")]] <- lx[[r]]
    out[[paste0(r, ".y")]] <- ly[[r]]
  }
  if (length(no_tax) > 0L && !is.null(taxonomy)) {
    message(sprintf(
      "classifier_validation_to_raw_df: %d name(s) not in taxonomy (genus from the binomial, coarser ranks NA), e.g. %s.",
      length(no_tax), paste(utils::head(no_tax, 3L), collapse = ", ")
    ))
  }
  if (nrow(out) == 0L) message("classifier_validation_to_raw_df: no usable rows.")
  attr(out, "evidence_type") <- "classifier"
  attr(out, "data_type") <- data_type
  out
}

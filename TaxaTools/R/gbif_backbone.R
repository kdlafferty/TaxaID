# GBIF Backbone keys. TaxaID's GBIF identifiers are GBIF Backbone Taxonomy keys, which are integers.
# rgbif 3.9.0 and later match names against the Catalogue of Life Extended Release by default and
# return its alphanumeric keys (e.g. "Q2M4"), so every name-matching call names the Backbone
# checklist explicitly, and a key that is not an integer stops with an error rather than
# becoming NA.

#' The GBIF Backbone Taxonomy's checklist key, passed as `checklistKey` to rgbif name matching.
#' The ONE copy in the ecosystem: TaxaFetch and TaxaExpect read it through [taxaid_gbif_taxonomy()].
#' @noRd
.GBIF_BACKBONE_CHECKLIST <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"

#' The Catalogue of Life Extended Release's checklist key (rgbif 3.9.0's default)
#' @noRd
.GBIF_COL_XR_CHECKLIST <- "7ddf754f-d193-4cc9-b351-99906754a03b"

#' GBIF checklist keys used by TaxaID
#'
#' The single source of the GBIF checklist (taxonomy) keys that TaxaID passes
#' to GBIF as `checklistKey`. A GBIF taxon key means something only together
#' with the checklist it came from: the same request read against another
#' checklist matches different taxa or none, and GBIF reports no error.
#'
#' @param which `NULL` (default) for the checklist this session uses, or
#'   `"backbone"` (the GBIF Backbone Taxonomy) or `"col"` (the Catalogue of
#'   Life Extended Release) for that checklist's key.
#' @return A character checklist key (a GBIF dataset UUID).
#' @details The session checklist is `getOption("TaxaID.gbif_taxonomy")`,
#'   which must be one of the two keys above. Unset, it is the GBIF Backbone,
#'   because TaxaID 1.0's taxon keys are Backbone keys: name matching asks GBIF
#'   for Backbone keys explicitly, and an occurrence download must be read
#'   against the checklist its keys came from.
#' @examples
#' taxaid_gbif_taxonomy()
#' taxaid_gbif_taxonomy("col")
#' @export
taxaid_gbif_taxonomy <- function(which = NULL) {
  known <- c(backbone = .GBIF_BACKBONE_CHECKLIST, col = .GBIF_COL_XR_CHECKLIST)
  if (!is.null(which)) {
    if (!is.character(which) || length(which) != 1L || !which %in% names(known)) {
      stop("taxaid_gbif_taxonomy: 'which' must be NULL, \"backbone\" or \"col\".", call. = FALSE)
    }
    return(unname(known[[which]]))
  }
  opt <- getOption("TaxaID.gbif_taxonomy", .GBIF_BACKBONE_CHECKLIST)
  if (!is.character(opt) || length(opt) != 1L || !opt %in% known) {
    stop(structure(class = c("taxaid_gbif_unknown_taxonomy", "error", "condition"), list(
      message = sprintf(paste0(
        "taxaid_gbif_taxonomy: option TaxaID.gbif_taxonomy must be the GBIF Backbone (\"%s\") or ",
        "the Catalogue of Life XR (\"%s\"); it is %s."
      ), known[["backbone"]], known[["col"]], paste(deparse(opt), collapse = " ")),
      call = NULL
    )))
  }
  opt
}

#' GBIF taxon keys as integers; any non-NA value that is not an integer is an error
#' (class `taxaid_gbif_key_not_backbone`), never a silent NA
#' @noRd
.gbif_backbone_key <- function(x, what) {
  x <- unlist(x, use.names = FALSE)
  if (!length(x)) return(integer(0))
  if (is.numeric(x)) return(as.integer(x))
  s <- trimws(as.character(x))
  bad <- !is.na(s) & nzchar(s) & !grepl("^[0-9]+$", s)
  if (any(bad)) {
    shown <- unique(s[bad])
    stop(structure(class = c("taxaid_gbif_key_not_backbone", "error", "condition"), list(
      message = sprintf(paste0(
        "%s: %d GBIF taxon key(s) are not GBIF Backbone keys (%s). TaxaID's GBIF keys are Backbone ",
        "integers; rgbif 3.9.0 and later return Catalogue of Life keys unless checklistKey names the ",
        "GBIF Backbone (\"%s\")."
      ), what, sum(bad), paste0("\"", utils::head(shown, 5L), "\"", collapse = ", "), .GBIF_BACKBONE_CHECKLIST),
      call = NULL
    )))
  }
  s[!nzchar(s)] <- NA_character_
  as.integer(s)
}

#' Evaluate `expr`, silencing only rgbif's notice that a function "works by default with the
#' out-of-date GBIF Backbone Taxonomy": TaxaID uses the Backbone deliberately
#' @noRd
.gbif_quiet_backbone_notice <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("works by default with the out-of-date GBIF Backbone Taxonomy", conditionMessage(w), fixed = TRUE)) {
      invokeRestart("muffleWarning")
    }
  })
}

#' Stop unless the installed rgbif can name a checklist: `checklistKey` reached
#' name_backbone() and name_backbone_checklist() in rgbif 3.8.4
#' @noRd
.gbif_require_checklist_rgbif <- function(what, v = utils::packageVersion("rgbif")) {
  if (v < "3.8.4") {
    stop(structure(class = c("taxaid_rgbif_too_old", "error", "condition"), list(
      message = sprintf(paste0(
        "%s: rgbif %s cannot ask GBIF for the Backbone checklist (checklistKey reached name matching in rgbif 3.8.4). ",
        "Install rgbif 3.8.4 or later."
      ), what, v),
      call = NULL
    )))
  }
  invisible(TRUE)
}

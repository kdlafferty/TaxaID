# GBIF taxon keys. A GBIF taxon key means something only together with the taxonomy (checklist) it came
# from: GBIF Backbone keys are integers, Catalogue of Life (COL) keys are short alphanumeric ids (e.g.
# "3TMSV"). Keys are carried as CHARACTER end to end (S6b), so a COL key never becomes NA through an
# integer cast, and every key is checked against the session taxonomy (taxaid_gbif_taxonomy()).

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

#' The GBIF Backbone key as a function, so .gbif_taxon_key() is the SAME text in TaxaTools, TaxaFetch and
#' TaxaExpect (a test compares the three copies)
#' @noRd
.gbif_backbone_checklist <- function() .GBIF_BACKBONE_CHECKLIST

#' GBIF taxon keys as character, checked against a taxonomy (S6b). Backbone keys must be
#' integer-shaped (`^[0-9]+$`); COL keys must match `^[0-9A-Z]+$`. Numeric input is accepted only under
#' the Backbone (numbers are Backbone keys; an old integer cache read under COL stops). A key of the
#' wrong shape is an error (class `taxaid_gbif_key_wrong_taxonomy`, plus `taxaid_gbif_key_not_backbone`
#' under the Backbone), never a silent NA. NA and "" stay NA.
#' @noRd
.gbif_taxon_key <- function(x, what, taxonomy = TaxaTools::taxaid_gbif_taxonomy()) {
  x <- unlist(x, use.names = FALSE)
  if (!length(x)) return(character(0))
  is_bb <- identical(taxonomy, .gbif_backbone_checklist())
  if (is.factor(x)) x <- as.character(x)
  if (is.numeric(x)) {
    if (!is_bb && any(!is.na(x))) {
      stop(structure(class = c("taxaid_gbif_key_wrong_taxonomy", "error", "condition"), list(
        message = sprintf(paste0(
          "%s: %d numeric GBIF taxon key(s) (e.g. %s) under taxonomy %s. Numeric keys are GBIF Backbone keys; ",
          "this session reads keys against the Catalogue of Life. Re-resolve the names, or set ",
          "options(TaxaID.gbif_taxonomy = TaxaTools::taxaid_gbif_taxonomy(\"backbone\"))."
        ), what, sum(!is.na(x)), format(x[!is.na(x)][1L], scientific = FALSE), taxonomy),
        call = NULL
      )))
    }
    s <- rep(NA_character_, length(x))
    s[!is.na(x)] <- format(x[!is.na(x)], scientific = FALSE, trim = TRUE)
  } else {
    s <- trimws(as.character(x))
  }
  s[!is.na(s) & !nzchar(s)] <- NA_character_
  bad <- !is.na(s) & !grepl(if (is_bb) "^[0-9]+$" else "^[0-9A-Z]+$", s)
  # Under COL, an all-digit string of 6+ characters is a Backbone key that arrived as text (cache, CSV): COL
  # issues all-digit ids only up to 5 characters (V9: 279 of 10,002 ids in release 316165, max length 5).
  # Shorter Backbone keys (families, 4 digits) overlap COL's id space; only key provenance (S6b step 4) closes that.
  if (!is_bb) bad <- bad | (!is.na(s) & grepl("^[0-9]{6,}$", s))
  if (any(bad)) {
    shown <- unique(s[bad])
    stop(structure(class = c(if (is_bb) "taxaid_gbif_key_not_backbone", "taxaid_gbif_key_wrong_taxonomy", "error", "condition"), list(
      message = sprintf(paste0(
        "%s: %d GBIF taxon key(s) do not have the shape of %s keys (%s). A key is read against the taxonomy it ",
        "came from: GBIF Backbone keys are integers; Catalogue of Life keys are alphanumeric. rgbif 3.9.0 and later ",
        "return Catalogue of Life keys unless checklistKey names the GBIF Backbone (\"%s\")."
      ), what, sum(bad), if (is_bb) "GBIF Backbone" else "Catalogue of Life",
      paste0("\"", utils::head(shown, 5L), "\"", collapse = ", "), .gbif_backbone_checklist()),
      call = NULL
    )))
  }
  s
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

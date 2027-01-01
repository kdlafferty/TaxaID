# ==============================================================================
# person_fields.R
# TaxaFetch -- person-name and free-text columns left out of the readers' output
# ==============================================================================
#
# sec-fixes-2 item 5 (Kevin "3y", 30 Dec 2026; security audit r2 item 20). GBIF and DataONE records can name the
# people who made, identified or own them (Darwin Core recordedBy, identifiedBy, rightsHolder and their *ID forms;
# observer, diver or collector columns in DataONE tables) and carry free-text remarks that often name people too. TaxaID
# reads none of these. The readers (download_gbif_occurrences(), fetch_gbif_occurrences(), get_gbif_occurrences(),
# fetch_dataone_occurrences(), preview_dataone_occurrences()) drop them from the table they return, after their own
# filtering, unless keep_person_fields = TRUE. One rule, by column name, for every source.
#
# The eDNA check of filter_gbif_quality() reads occurrenceRemarks. So before a remarks column is dropped, whether it names
# eDNA (the same pattern as that filter) is kept as the logical column remarks_edna, which filter_gbif_quality() reads.

#' The eDNA / metabarcoding keyword pattern (case-insensitive), shared by filter_gbif_quality() and remarks_edna
#' @noRd
.EDNA_PATTERN <- paste("edna", "environmental dna", "metabarcod", sep = "|")

#' Column names that hold a person's name, identifier or contact (matched case-insensitively)
#' @noRd
.PERSON_FIELD_RX <- paste0(
  "^(verbatim[._ ]?)?(recorded[._ ]?by|identified[._ ]?by|georeferenced[._ ]?by|rights[._ ]?holder)",
  "|^(creator|owner|divers?|persons?|people|surveyors?)([._ ]?(names?|ids?))?$",
  "|observer|recorder|collector|e[._ -]?mail"
)

#' Free-text columns: Darwin Core remarks (occurrenceRemarks, eventRemarks, identificationRemarks, ...) and DataONE-style
#' notes / comments columns (coordinator 30 Dec 2026: they can hold names)
#' @noRd
.FREE_TEXT_RX <- "remarks?$|^(notes?|comments?)$"

#' The one remarks column filter_gbif_quality() read for eDNA; only it feeds remarks_edna, so the filter removes the same
#' records as before
#' @noRd
.EDNA_REMARKS_COL <- "occurrenceRemarks"

#' Which of `cols` are person or free-text columns
#' @noRd
.person_field_cols <- function(cols) {
  person <- grepl(.PERSON_FIELD_RX, cols, ignore.case = TRUE, perl = TRUE)
  remarks <- grepl(.FREE_TEXT_RX, cols, ignore.case = TRUE, perl = TRUE) & !person
  list(person = cols[person], remarks = cols[remarks])
}

#' Drop person-name and free-text remarks columns from a reader's output (keep = FALSE), adding remarks_edna (TRUE where
#' a dropped occurrenceRemarks names eDNA) when a character occurrenceRemarks was present. Every other column, the row order
#' and the table's attributes are kept. With `what`, one message names the dropped COLUMNS (never a value).
#' keep = TRUE, NULL or a table with no such column: returned unchanged.
#' @noRd
.drop_person_fields <- function(df, keep = FALSE, what = NULL) {
  if (isTRUE(keep) || is.null(df) || !is.data.frame(df)) return(df)
  f <- .person_field_cols(names(df))
  drop <- c(f$person, f$remarks)
  if (!length(drop)) return(df)
  at <- attributes(df)
  at <- at[setdiff(names(at), c("names", "row.names", "class"))]
  rem <- intersect(f$remarks, .EDNA_REMARKS_COL)
  rem <- rem[vapply(rem, function(col) { x <- df[[col]]; is.character(x) || is.factor(x) }, logical(1))]
  if (length(rem)) {
    hit <- rep(FALSE, nrow(df))
    for (col in rem) {
      x <- as.character(df[[col]])
      hit <- hit | (!is.na(x) & grepl(.EDNA_PATTERN, x, ignore.case = TRUE))
    }
    if ("remarks_edna" %in% names(df)) hit <- hit | (df[["remarks_edna"]] %in% TRUE)
    df[["remarks_edna"]] <- hit
  }
  out <- df
  for (col in drop) out[[col]] <- NULL   # by name, so a data.table, tibble or data.frame alike keeps its class
  for (a in names(at)) attr(out, a) <- at[[a]]
  if (!is.null(what)) {
    message(sprintf("%s: left out %d person-name or free-text column(s): %s. keep_person_fields = TRUE keeps them.",
                    what, length(drop), paste(drop, collapse = ", ")))
  }
  out
}

#' The column names a reader returns for a requested schema `cols`: person and remarks columns removed (keep = FALSE), and
#' remarks_edna added when occurrenceRemarks was requested
#' @noRd
.person_fields_schema <- function(cols, keep = FALSE) {
  if (isTRUE(keep) || is.null(cols)) return(cols)
  f <- .person_field_cols(cols)
  out <- setdiff(cols, c(f$person, f$remarks))
  if (.EDNA_REMARKS_COL %in% f$remarks && !"remarks_edna" %in% out) out <- c(out, "remarks_edna")
  out
}

#' keep_person_fields must be TRUE or FALSE
#' @noRd
.check_keep_person_fields <- function(x, caller) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) stop(caller, ": 'keep_person_fields' must be TRUE or FALSE.", call. = FALSE)
  invisible(x)
}

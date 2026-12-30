# consensus_utils.R
# TaxaAssign package
#
# Internal helpers that read back what posterior_consensus() records on its
# output:
#   .report_reference_snapshots()  Report or warn when a consensus table mixes
#                                  reference snapshots (or labelled and
#                                  unlabelled rows).
#   .consensus_settings_of()       The consensus_settings attribute, validated.

#' Report the reference snapshots a consensus table mixes
#'
#' [posterior_consensus()] writes a `reference_snapshot` column only when its
#' `reference_snapshot` argument is set, so the column's presence means the
#' caller is labelling. Rows from several labelled snapshots are the intended
#' result of a partial update and are reported with their counts; rows with NO
#' label beside labelled ones are rows whose reference state is unknown, and
#' warn. A table without the column is not checked and says nothing.
#' @noRd
.report_reference_snapshots <- function(consensus) {
  if (!"reference_snapshot" %in% names(consensus)) return(invisible(NULL))
  snap <- as.character(consensus$reference_snapshot)
  n_unlabelled <- sum(is.na(snap) | !nzchar(snap))
  counts <- table(snap[!is.na(snap) & nzchar(snap)])
  if (n_unlabelled > 0L && length(counts) > 0L) {
    cli::cli_warn(c(
      "{.arg consensus} mixes {n_unlabelled} row{?s} with no {.field reference_snapshot} \\
        and {sum(counts)} labelled row{?s}.",
      "i" = "The unlabelled rows' reference state is unknown, so the table cannot say which \\
        references each call was made against. Label every piece with \\
        {.code posterior_consensus(reference_snapshot = )} before combining."
    ))
  } else if (length(counts) > 1L) {
    cli::cli_inform(c(
      "i" = "{.arg consensus} combines {length(counts)} reference snapshots: \\
        {paste0(names(counts), ' (', as.integer(counts), ' rows)', collapse = ', ')}."
    ))
  }
  invisible(NULL)
}

#' The consensus settings a consensus table was made with
#'
#' Reads `attr(consensus, "consensus_settings")`, which [posterior_consensus()]
#' attaches: the arguments of the call that made `consensus`, so that a later
#' `do.call(posterior_consensus, c(list(posterior_df), settings))` replays the
#' same rule. Aborts, with the fix, when the attribute is missing or malformed,
#' never silently returning defaults.
#' @noRd
.consensus_settings_of <- function(consensus) {
  cs <- attr(consensus, "consensus_settings", exact = TRUE)
  if (is.null(cs)) {
    cli::cli_abort(c(
      "Replaying a consensus needs the settings it was made with, \\
        and {.arg consensus} carries none.",
      "x" = "{.fn posterior_consensus} attaches them as \\
        {.code attr(<consensus>, \"consensus_settings\")}. Row subsetting, {.fn dplyr::filter} and \\
        {.fn dplyr::mutate} keep them; {.fn merge}, {.fn dplyr::summarise}, rebuilding the data \\
        frame, or {.fn rbind} / {.fn dplyr::bind_rows} with a first piece that lacks them do not, \\
        and a consensus saved by a TaxaAssign that predates the attribute has none.",
      "i" = "Re-attach the settings the consensus was made with: \\
        {.code attr(x, \"consensus_settings\") <- attr(<original consensus>, \"consensus_settings\")}, \\
        or for a saved consensus the named list of its {.fn posterior_consensus} arguments \\
        (everything except {.arg posterior_df})."
    ))
  }
  ok <- setdiff(names(formals(posterior_consensus)), "posterior_df")
  bad <- if (is.list(cs)) setdiff(names(cs), ok) else character(0)
  if (!is.list(cs) || (length(cs) > 0L && (is.null(names(cs)) || any(!nzchar(names(cs))))) ||
    length(bad) > 0L) {
    cli::cli_abort(c(
      "{.code attr(consensus, \"consensus_settings\")} must be a named list of \\
        {.fn posterior_consensus} arguments.",
      "x" = if (length(bad)) "Not accepted: {.val {bad}}."
    ))
  }
  cs
}

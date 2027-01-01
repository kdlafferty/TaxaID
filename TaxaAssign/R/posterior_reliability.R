#' Reliability of the Posterior: How Often Calls in Each Band Were Right
#'
#' Bins calls by their posterior (by default
#' [posterior_consensus()]'s `consensus_posterior`) and reports, per band,
#' the mean posterior beside the share of those calls that were right, with a
#' bootstrap interval. A posterior is reliable where the two agree; the gap
#' (`overconfidence`, mean posterior minus share correct) is how far the
#' stated confidence runs ahead of the record.
#'
#' Correctness is supplied, never computed here: it comes from whatever truth
#' the study has -- held-out references, a curated list, a referee -- so the
#' function works for any assignment method and any data type. It may be
#' logical, 0/1, or a fraction in \[0, 1\] (for example a weighted error
#' scored as 1 minus the error). A posterior is relative to the hypotheses
#' offered (see [posterior_consensus()]); this table is the check of what that
#' number meant in practice on the calls scored.
#'
#' @param calls Data frame of calls, one row per call.
#' @param correct_col Column of `calls` saying whether each call was right:
#'   logical, or numeric in \[0, 1\]. Required. Rows where it is `NA` are left
#'   out and counted in `attr(result, "n_no_correct")`.
#' @param posterior_col Column of `calls` holding each call's posterior, in
#'   \[0, 1\]. Default `"consensus_posterior"`. A call with no posterior is
#'   counted in the `"all"` row (and in its `n_no_posterior`) and in no band.
#' @param breaks Band edges, strictly between 0 and 1 and increasing. Bands
#'   are closed on the left: with the default `c(0.9, 0.99, 0.999)` they are
#'   `<0.9`, `0.9-0.99`, `0.99-0.999` and `>=0.999`.
#' @param cluster_col `NULL` (default: each call is its own cluster) or a
#'   column whose values group calls that are not independent, for example
#'   the called taxon; the bootstrap then resamples whole clusters.
#' @param n_boot Bootstrap draws per interval. `0` gives no intervals.
#'   Default `2000L`.
#' @param conf Interval level. Default `0.95`.
#' @param seed Seed set before each interval, so every interval is
#'   reproducible on its own. The caller's random-number state is restored on
#'   exit. Default `20261120L`.
#' @return A data frame with one row per band and a final `"all"` row:
#'   `band`, `n` (calls), `n_clusters`, `n_no_posterior`, `mean_posterior`,
#'   `observed_correct` (mean of `correct_col`), `correct_lo` and
#'   `correct_hi` (percentile bootstrap interval of `observed_correct`; `NA`
#'   when `n_boot = 0` or the band is empty) and `overconfidence`. An empty
#'   band is a row with `n = 0` and `NA` statistics. Attributes:
#'   `n_no_correct`, `breaks`, `n_boot`, `conf`, `seed`.
#' @seealso [posterior_consensus()]
#' @export
#' @examples
#' calls <- data.frame(
#'   consensus_posterior = c(0.6, 0.95, 0.97, 0.999, 1),
#'   correct = c(FALSE, TRUE, FALSE, TRUE, TRUE)
#' )
#' posterior_reliability(calls, correct_col = "correct", n_boot = 0L)
posterior_reliability <- function(calls,
                                  correct_col,
                                  posterior_col = "consensus_posterior",
                                  breaks = c(0.9, 0.99, 0.999),
                                  cluster_col = NULL,
                                  n_boot = 2000L,
                                  conf = 0.95,
                                  seed = 20261120L) {
  if (!is.data.frame(calls)) {
    stop("posterior_reliability: 'calls' must be a data frame.", call. = FALSE)
  }
  if (nrow(calls) == 0L) {
    stop("posterior_reliability: 'calls' has no rows.", call. = FALSE)
  }
  if (missing(correct_col)) {
    stop("posterior_reliability: 'correct_col' is required (the column saying whether each call was right).",
      call. = FALSE
    )
  }
  for (a in c("correct_col", "posterior_col")) {
    v <- get(a)
    if (!is.character(v) || length(v) != 1L || is.na(v) || !v %in% names(calls)) {
      stop(sprintf(
        "posterior_reliability: %s '%s' is not a column of 'calls'.", a, paste(v, collapse = ", ")
      ), call. = FALSE)
    }
  }
  if (!is.null(cluster_col) && (!is.character(cluster_col) || length(cluster_col) != 1L ||
    !cluster_col %in% names(calls))) {
    stop(sprintf(
      "posterior_reliability: cluster_col '%s' is not a column of 'calls'.",
      paste(cluster_col, collapse = ", ")
    ), call. = FALSE)
  }
  if (!is.numeric(breaks) || length(breaks) == 0L || anyNA(breaks)) {
    stop("posterior_reliability: 'breaks' must be a non-empty numeric vector.", call. = FALSE)
  }
  if (any(breaks <= 0 | breaks >= 1)) {
    stop("posterior_reliability: every value of 'breaks' must be strictly between 0 and 1.", call. = FALSE)
  }
  if (length(breaks) > 1L && any(diff(breaks) <= 0)) {
    stop("posterior_reliability: 'breaks' must be strictly increasing.", call. = FALSE)
  }
  if (!is.numeric(n_boot) || length(n_boot) != 1L || is.na(n_boot) || n_boot < 0 ||
    n_boot != round(n_boot)) {
    stop("posterior_reliability: 'n_boot' must be one whole number, 0 or more.", call. = FALSE)
  }
  if (!is.numeric(conf) || length(conf) != 1L || is.na(conf) || conf <= 0 || conf >= 1) {
    stop("posterior_reliability: 'conf' must be one number strictly between 0 and 1.", call. = FALSE)
  }
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed)) {
    stop("posterior_reliability: 'seed' must be one number.", call. = FALSE)
  }

  y <- calls[[correct_col]]
  if (is.logical(y)) {
    y <- as.numeric(y)
  } else if (!is.numeric(y)) {
    stop(sprintf(
      "posterior_reliability: correct_col '%s' must be numeric or logical.", correct_col
    ), call. = FALSE)
  }
  if (any(y < 0 | y > 1, na.rm = TRUE)) {
    stop(sprintf(
      "posterior_reliability: correct_col '%s' has values outside [0, 1].", correct_col
    ), call. = FALSE)
  }
  p <- calls[[posterior_col]]
  if (!is.numeric(p)) {
    stop(sprintf(
      "posterior_reliability: posterior_col '%s' must be numeric.", posterior_col
    ), call. = FALSE)
  }
  if (any(p < 0 | p > 1, na.rm = TRUE)) {
    stop(sprintf(
      "posterior_reliability: posterior_col '%s' has values outside [0, 1].", posterior_col
    ), call. = FALSE)
  }
  cl <- if (is.null(cluster_col)) seq_along(y) else calls[[cluster_col]]

  scored <- !is.na(y)
  n_no_correct <- sum(!scored)
  if (!any(scored)) {
    stop(sprintf(
      "posterior_reliability: no call has a value in correct_col '%s'.", correct_col
    ), call. = FALSE)
  }
  y <- y[scored]
  p <- p[scored]
  cl <- cl[scored]
  if (!is.null(cluster_col) && n_boot > 0 && anyNA(cl)) {
    stop(sprintf(
      "posterior_reliability: cluster_col '%s' is NA on %d scored call(s); every call needs a cluster for the bootstrap.",
      cluster_col, sum(is.na(cl))
    ), call. = FALSE)
  }

  # The caller's random-number state is put back however this exits.
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  } else {
    on.exit(
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
        rm(".Random.seed", envir = globalenv())
      },
      add = TRUE
    )
  }

  alpha <- (1 - conf) / 2
  boot_ci <- function(v, g) {
    if (length(v) == 0L || n_boot == 0) {
      return(c(NA_real_, NA_real_))
    }
    o <- order(as.character(g), v, method = "radix")
    s <- split(v[o], factor(as.character(g[o]), levels = unique(as.character(g[o]))))
    set.seed(seed)
    q <- vapply(seq_len(n_boot), function(i) {
      mean(unlist(s[sample.int(length(s), length(s), replace = TRUE)], use.names = FALSE))
    }, numeric(1))
    unname(stats::quantile(q, c(alpha, 1 - alpha), names = FALSE, type = 7))
  }

  # one edge at a time: format() of a vector pads every element to common decimals ("0.90", "0.990")
  fmt <- function(b) vapply(b, format, character(1), scientific = FALSE, trim = TRUE, digits = 15)
  labs <- c(
    paste0("<", fmt(breaks[1L])),
    if (length(breaks) > 1L) paste0(fmt(breaks[-length(breaks)]), "-", fmt(breaks[-1L])),
    paste0(">=", fmt(breaks[length(breaks)]))
  )
  band <- cut(p, c(-Inf, breaks, Inf), labels = labs, right = FALSE)

  row_of <- function(label, w, n_nopost) {
    pw <- p[w]
    yw <- y[w]
    ci <- boot_ci(yw, cl[w])
    mp <- if (any(!is.na(pw))) mean(pw, na.rm = TRUE) else NA_real_
    oc <- if (length(yw)) mean(yw) else NA_real_
    data.frame(
      band = label,
      n = length(yw),
      n_clusters = length(unique(cl[w])),
      n_no_posterior = as.integer(n_nopost),
      mean_posterior = mp,
      observed_correct = oc,
      correct_lo = ci[1L],
      correct_hi = ci[2L],
      overconfidence = mp - oc,
      stringsAsFactors = FALSE
    )
  }
  rows <- lapply(labs, function(l) row_of(l, which(!is.na(band) & band == l), 0L))
  rows[[length(rows) + 1L]] <- row_of("all", seq_along(y), sum(is.na(p)))
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  attr(out, "n_no_correct") <- as.integer(n_no_correct)
  attr(out, "breaks") <- breaks
  attr(out, "n_boot") <- as.integer(n_boot)
  attr(out, "conf") <- conf
  attr(out, "seed") <- seed
  out
}

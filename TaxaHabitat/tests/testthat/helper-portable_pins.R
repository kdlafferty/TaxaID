# Pinned outputs compared across platforms (CI PR #107, run 52791627277).
#
# A pin written on one machine is not bit-identical on another. R's sum(), mean(), rowSums() and friends accumulate
# in long double, which is 80-bit on x86_64 (CI: Ubuntu) and 64-bit on arm64 macOS (where the pins were written), so
# a pinned double can differ in its last one or two units in the last place: CI read 0.95000000000000007 where the
# pin holds 0.95000000000000018. identical() and a byte md5 of saveRDS() fail on that; the output has not changed.
#
# expect_same_output() is identical() for everything EXCEPT the values of double vectors:
#   - exact: types, names, classes, dims, every attribute (recursively), the NA positions of doubles, and every
#     non-double value (character, integer, logical, factor codes);
#   - double values: ELEMENT BY ELEMENT, |a - b| <= tolerance * max(|a|, |b|), tolerance 1e-12 by default -- four
#     orders of magnitude above the cross-platform differences seen (~2e-16). Element-wise, not all.equal()'s mean
#     relative difference, so one changed value in a long column is not averaged away.
# One expectation, so expect_failure()/expect_success() see exactly one result.
# The same file is in TaxaAssign and TaxaHabitat; keep them identical.
.pin_shape <- function(x) {
  y <- if (is.list(x)) lapply(unclass(x), .pin_shape)
       else if (is.double(x)) ifelse(is.na(x), "NA", "double")
       else x
  at <- attributes(x)
  if (is.list(x) || is.double(x)) attributes(y) <- NULL
  if (!is.null(at)) attributes(y) <- lapply(at, .pin_shape)
  y
}

# Every double vector in x (elements, then attributes in name order), attributes dropped, in a fixed order.
.pin_doubles <- function(x) {
  out <- list()
  if (is.double(x)) out <- list(as.vector(unclass(x)))
  else if (is.list(x)) for (el in unclass(x)) out <- c(out, .pin_doubles(el))
  at <- attributes(x)
  if (!is.null(at)) for (nm in sort(names(at))) out <- c(out, .pin_doubles(at[[nm]]))
  out
}

expect_same_output <- function(object, expected, tolerance = 1e-12, info = NULL) {
  shape_ok <- identical(.pin_shape(object), .pin_shape(expected))
  bad <- character(0)
  if (shape_ok) {
    da <- .pin_doubles(object); de <- .pin_doubles(expected)
    for (j in seq_along(da)) {
      a <- da[[j]]; b <- de[[j]]
      ok <- (is.na(a) & is.na(b)) | (a == b) | abs(a - b) <= tolerance * pmax(abs(a), abs(b))
      ok[is.na(ok)] <- FALSE
      if (!all(ok)) {
        e <- which(!ok)[1L]
        bad <- c(bad, sprintf("double vector %d, element %d: %s vs pinned %s (%d element(s) differ)", j, e,
                              format(a[e], digits = 17), format(b[e], digits = 17), sum(!ok)))
      }
    }
  }
  msg <- c("Output differs from the pin beyond floating-point rounding.",
           if (!shape_ok) c("Structure, types, NA positions or non-double values differ:",
                            all.equal(.pin_shape(object), .pin_shape(expected))),
           bad)
  testthat::expect(shape_ok && !length(bad), paste(msg, collapse = "\n"), info = info)
  invisible(object)
}

# A guard must be able to fail: on a pinned output `x`, a rounding-sized change passes, while a real value change
# and an NA where a value was both fail. Call it once per pin file.
expect_pin_comparison_not_blind <- function(x) {
  cols <- if (is.data.frame(x)) names(x)[vapply(x, function(v) is.double(v) && any(!is.na(v)), logical(1))] else character(0)
  testthat::expect_true(length(cols) > 0L)
  if (!length(cols)) return(invisible(NULL))
  dc <- cols[1L]; i <- which(!is.na(x[[dc]]))[1L]
  r <- x; r[[dc]][i] <- r[[dc]][i] * (1 + 4 * .Machine$double.eps)
  testthat::expect_success(expect_same_output(r, x))
  v <- x; v[[dc]][i] <- v[[dc]][i] * (1 + 1e-9) + 1e-9
  testthat::expect_failure(expect_same_output(v, x))
  n <- x; n[[dc]][i] <- NA
  testthat::expect_failure(expect_same_output(n, x))
  invisible(NULL)
}

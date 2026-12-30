# Before/after pins: the 1.0 source of a changed file (release-1.0.0; posterior_consensus.R
# from 47a1ab33, i.e. after the second pass was removed;
# copied verbatim to fixtures/v1_0_source/ with `git show`), evaluated in a child of
# the package namespace. Only top-level assignments are evaluated (a
# utils::globalVariables() call would write to the namespace), so every function
# of the old file resolves the old file's own helpers first and the rest of the
# package after.
.v10_env <- function(file, pkg = "TaxaAssign") {
  env <- new.env(parent = asNamespace(pkg))
  exprs <- parse(test_path("fixtures", "v1_0_source", file), keep.source = FALSE)
  for (e in exprs) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, env)
  }
  env
}
# Drop the attributes and columns a change ADDS, so the rest can be compared byte for byte.
.v10_strip <- function(x, cols = character(0), attrs = character(0)) {
  for (a in attrs) attr(x, a) <- NULL
  if (length(cols)) x <- x[, setdiff(names(x), cols), drop = FALSE]
  x
}

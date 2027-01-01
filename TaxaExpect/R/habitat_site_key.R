#' Canonical habitat key for a site with one or more habitat-tree nodes
#'
#' The label a site's kernel priors carry in \code{main_habitat}, and the label
#' a driver gives the site's samples, built by the same function so the two
#' match: \code{TaxaAssign::join_priors()} matches \code{main_habitat} by string
#' equality. One node is its own key. Several nodes are reduced to the top-most
#' ones (a node lying under another site node is dropped: node ids are
#' hierarchical, \code{"a.b"} lies under \code{"a"}), de-duplicated, sorted and
#' joined by \code{"+"}, so the order they are given in never changes the key.
#'
#' \strong{Inputs; behaviour without them.} Needs only the node ids; no tree,
#' no network. A flat (non-tree) site habitat is a single name and is returned
#' unchanged. Cost: negligible.
#'
#' @param site_habitat Character vector of one or more habitat node ids, no
#'   \code{NA}.
#' @return A single character string.
#' @examples
#' habitat_site_key("marine.shallow")
#' habitat_site_key(c("marine.shallow", "estuarine"))           # "estuarine+marine.shallow"
#' habitat_site_key(c("marine", "marine.shallow.hard"))         # "marine"
#' @seealso \code{\link{estimate_kernel_priors}}
#' @export
habitat_site_key <- function(site_habitat) {
  if (!is.character(site_habitat) || length(site_habitat) == 0L || anyNA(site_habitat) || !all(nzchar(site_habitat))) {
    stop("habitat_site_key: `site_habitat` must be one or more non-NA, non-empty node ids.", call. = FALSE)
  }
  s <- unique(site_habitat)
  top <- s[!vapply(s, function(n) any(startsWith(n, paste0(setdiff(s, n), "."))), NA)]
  paste(sort(top), collapse = "+")
}

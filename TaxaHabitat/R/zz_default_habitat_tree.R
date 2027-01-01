# Built at package build time, AFTER every other file is collated (it calls habitat_tree() and
# .check_habitat_sentinel_free() from utils_plot.R): hence the zz_ file name (collation is alphabetical).

#' The default habitat tree
#'
#' Four realms at level 1 (marine, estuarine (realm marine), freshwater,
#' terrestrial); marine and estuarine zones (intertidal, shallow, deep) and
#' substrates; lotic and lentic freshwater; the eight IUCN level-1 terrestrial
#' habitats. Only \code{marine.deep} carries a geography rule
#' (\code{"zone:marine_deep"}, deeper than 200 m offshore). 22 tips.
#' @format A \code{habitat_tree}.
#' @export
default_habitat_tree <- .default_habitat_tree()

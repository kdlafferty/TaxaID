# Habitat tree (SPEC_habitat_tree_v1.1, 2026-12-17, step 1): the habitat scheme as a tree of nodes, rated level by level.

.TREE_COLS <- c("node_id", "parent_id", "level", "label", "definition", "realm", "point_rule", "admissible_zones")
# the physical zones habitat_point_zones() returns; admissible_zones names a subset of them
.TREE_ZONES <- c("inland", "coastal", "marine_shallow", "marine_deep", "marine_abyssal", "marine_depth_unknown")   # + depth_unknown 12-18
.TREE_REALMS <- c("marine", "freshwater", "terrestrial")

#' Build and validate a habitat tree
#'
#' A habitat tree has one row per node. \code{node_id} must be CSV-safe and
#' HIERARCHICAL: a child's id is its parent's id, a dot, and a segment
#' (\code{"marine"} -> \code{"marine.shallow"} -> \code{"marine.shallow.hard"}),
#' so a point's deepest node names its whole path. \code{realm} (\code{"marine"},
#' \code{"freshwater"} or \code{"terrestrial"}) is constant down a branch;
#' estuarine nodes carry \code{"marine"}. \code{point_rule} is a geography rule for
#' a point (only \code{"zone:marine_deep"} in the default tree), at most one per
#' set of siblings. \code{admissible_zones} (optional) restricts where a node may
#' label a point: \code{NA} (default) follows the realm's rule, otherwise a pipe list
#' of the physical zones of \code{\link{habitat_point_zones}} (\code{inland},
#' \code{coastal}, \code{marine_shallow}, \code{marine_deep}, \code{marine_abyssal});
#' it is inherited by the node's descendants and a descendant may only narrow it. In
#' the default tree \code{estuarine} is \code{"coastal"} (an estuary lies in the
#' coastal band).
#'
#' @param x Data frame with columns \code{node_id}, \code{parent_id} (\code{NA} at
#'   level 1), \code{label}, \code{definition}, \code{realm} and optionally
#'   \code{point_rule} and \code{admissible_zones}. \code{level} is derived (and
#'   checked if given).
#' @return \code{x} as a \code{habitat_tree} (a data frame) with the columns
#'   \code{node_id, parent_id, level, label, definition, realm, point_rule,
#'   admissible_zones} first.
#' @seealso \code{\link{default_habitat_tree}}, \code{\link{as_habitat_tree}},
#'   \code{\link{tree_tips}}, \code{\link{habitat_matches}}
#' @export
habitat_tree <- function(x) {
  if (!is.data.frame(x)) stop("habitat_tree: `x` must be a data frame (one row per node).", call. = FALSE)
  need <- c("node_id", "parent_id", "label", "definition", "realm")
  miss <- setdiff(need, names(x))
  if (length(miss)) stop("habitat_tree: missing column(s): ", paste(miss, collapse = ", "), ".", call. = FALSE)
  if (!nrow(x)) stop("habitat_tree: the tree has no node (zero rows).", call. = FALSE)
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  for (cc in c(need, "point_rule", "admissible_zones")) if (cc %in% names(x)) x[[cc]] <- as.character(x[[cc]])
  if (!"point_rule" %in% names(x)) x$point_rule <- NA_character_
  if (!"admissible_zones" %in% names(x)) x$admissible_zones <- NA_character_
  id <- x$node_id; par <- x$parent_id
  bad <- is.na(id) | !nzchar(id) | grepl("[,\"\r\n]", id) | id != trimws(id)
  if (any(bad)) stop("habitat_tree: node_id must be non-empty and CSV-safe (no comma, quote or newline; no outer spaces): ",
                     paste(sprintf("'%s'", id[bad]), collapse = ", "), ".", call. = FALSE)
  dup <- unique(id[duplicated(id)])
  if (length(dup)) stop("habitat_tree: node_id must be unique; repeated: ", paste(dup, collapse = ", "), ".", call. = FALSE)
  hasp <- !is.na(par)
  orphan <- hasp & !par %in% id
  if (any(orphan)) stop("habitat_tree: parent_id names no node: ", paste(sprintf("%s (parent '%s')", id[orphan], par[orphan]), collapse = ", "),
                        ".", call. = FALSE)
  if (!any(!hasp)) stop("habitat_tree: no root (every node has a parent): a cycle, or level-1 nodes need parent_id NA.", call. = FALSE)
  # level by walking up; a walk longer than the node count is a cycle
  lev <- vapply(seq_along(id), function(i) { n <- 1L; p <- par[i]
    while (!is.na(p)) { n <- n + 1L; if (n > length(id)) return(NA_integer_); p <- par[match(p, id)] }
    n }, 1L)
  if (anyNA(lev)) stop("habitat_tree: a cycle in parent_id through: ", paste(id[is.na(lev)], collapse = ", "), ".", call. = FALSE)
  if ("level" %in% names(x) && !all(is.na(x$level)) && !identical(as.integer(x$level), lev))
    stop("habitat_tree: the `level` column disagrees with parent_id (it is derived; drop it or fix it).", call. = FALSE)
  notdot <- hasp & !startsWith(id, paste0(par, "."))
  if (any(notdot)) stop("habitat_tree: a child's node_id must be its parent's id + \".\" + a segment (hierarchical ids): ",
                        paste(sprintf("'%s' (parent '%s': use '%s.<segment>')", id[notdot], par[notdot], par[notdot]), collapse = ", "),
                        ". Rename the child ids so each extends its parent's.", call. = FALSE)
  sib <- table(par[hasp])
  lone <- names(sib)[sib < 2L]
  if (length(lone)) stop("habitat_tree: every parent needs at least 2 children (siblings); one child under: ",
                         paste(sprintf("%s (only %s)", lone, id[par %in% lone]), collapse = ", "), ".", call. = FALSE)
  .check_habitat_sentinel_free(c(id, x$label), "habitat_tree")
  rbad <- is.na(x$realm) | !x$realm %in% .TREE_REALMS
  if (any(rbad)) stop("habitat_tree: realm must be one of ", paste(.TREE_REALMS, collapse = ", "), ": ",
                      paste(sprintf("%s ('%s')", id[rbad], x$realm[rbad]), collapse = ", "), ".", call. = FALSE)
  rmis <- hasp & x$realm != x$realm[match(par, id)]
  if (any(rmis)) stop("habitat_tree: realm must be constant down a branch: ",
                      paste(sprintf("%s ('%s' under '%s')", id[rmis], x$realm[rmis], x$realm[match(par[rmis], id)]), collapse = ", "),
                      ".", call. = FALSE)
  grp <- ifelse(hasp, par, "<root>")
  pr <- tapply(!is.na(x$point_rule), grp, sum)
  if (any(pr > 1L)) stop("habitat_tree: at most one point_rule per set of siblings; several under: ",
                         paste(names(pr)[pr > 1L], collapse = ", "), ".", call. = FALSE)
  # admissible_zones: NA = the realm's default rule; else a pipe list of known zones, within the nearest set ancestor's list
  az <- x$admissible_zones
  azl <- lapply(az, function(a) if (is.na(a)) NULL else trimws(strsplit(a, "|", fixed = TRUE)[[1]]))
  zbad <- vapply(seq_along(az), function(i) !is.na(az[i]) && (!length(azl[[i]]) || any(!nzchar(azl[[i]])) ||
                                                            any(!azl[[i]] %in% .TREE_ZONES)), NA)
  if (any(zbad)) stop("habitat_tree: admissible_zones must be NA or a pipe list of ", paste(.TREE_ZONES, collapse = ", "), ": ",
                      paste(sprintf("%s ('%s')", id[zbad], az[zbad]), collapse = ", "), ".", call. = FALSE)
  wide <- vapply(seq_along(az), function(i) {
    if (is.na(az[i])) return(NA_character_)
    p <- par[i]
    while (!is.na(p)) { j <- match(p, id); if (!is.na(az[j])) return(if (all(azl[[i]] %in% azl[[j]])) NA_character_ else id[j]); p <- par[j] }
    NA_character_ }, "")
  if (any(!is.na(wide))) stop("habitat_tree: admissible_zones must lie within the nearest ancestor's that sets them: ",
                              paste(sprintf("%s ('%s' not within %s's '%s')", id[!is.na(wide)], az[!is.na(wide)], wide[!is.na(wide)],
                                            az[match(wide[!is.na(wide)], id)]), collapse = ", "), ".", call. = FALSE)
  x$level <- lev
  x <- x[, c(.TREE_COLS, setdiff(names(x), .TREE_COLS)), drop = FALSE]
  rownames(x) <- NULL
  class(x) <- c("habitat_tree", "data.frame")
  x
}

.tree_check <- function(tree, what) {
  if (!inherits(tree, "habitat_tree")) stop(sprintf("%s: `tree` must be a habitat_tree (see habitat_tree()).", what), call. = FALSE)
  invisible(tree)
}

#' Tips of a habitat tree, or of one node
#' @param tree A \code{habitat_tree}.
#' @param node Optional node_id; NULL = every tip of the tree.
#' @return Character vector of tip node ids (a tip is its own tip).
#' @export
tree_tips <- function(tree, node = NULL) {
  .tree_check(tree, "tree_tips")
  tips <- tree$node_id[!tree$node_id %in% tree$parent_id]
  if (is.null(node)) return(tips)
  if (!node %in% tree$node_id) stop(sprintf("tree_tips: '%s' is not a node of the tree.", node), call. = FALSE)
  tips[tips == node | startsWith(tips, paste0(node, "."))]
}

#' Ancestors of a node, from the root down to the node itself
#' @param tree A \code{habitat_tree}.
#' @param node A node_id.
#' @return Character vector, root first, ending with \code{node}.
#' @export
tree_ancestors <- function(tree, node) {
  .tree_check(tree, "tree_ancestors")
  if (length(node) != 1L || !node %in% tree$node_id) stop(sprintf("tree_ancestors: '%s' is not a node of the tree.", paste(node, collapse = ", ")), call. = FALSE)
  out <- node; p <- tree$parent_id[match(node, tree$node_id)]
  while (!is.na(p)) { out <- c(p, out); p <- tree$parent_id[match(p, tree$node_id)] }
  out
}

#' Does a point's habitat lie within a set of nodes?
#'
#' TRUE when the point's (deepest) node is one of \code{nodes} or lies below one
#' (hierarchical ids: \code{"marine.shallow.hard"} is below \code{"marine.shallow"}).
#' A coarser node, \code{"Uncertain"} and \code{NA} are FALSE.
#' @param path Character vector of node ids (one per point).
#' @param nodes Character vector of site node ids.
#' @return Logical vector, one per \code{path}.
#' @export
habitat_matches <- function(path, nodes) {
  path <- as.character(path)
  if (!length(path)) return(logical(0))
  # assign_habitat_biological()'s habitat_path ("a > a.b > a.b.c"): its last node carries the whole path (ids are hierarchical)
  path <- sub("^.* > ", "", path)
  hit <- rep(FALSE, length(path))
  ok <- !is.na(path)
  for (n in nodes) hit[ok] <- hit[ok] | path[ok] == n | startsWith(path[ok], paste0(n, "."))
  hit
}

# realm of a flat-scheme label, by name (marine words first, as the flagger does)
.flat_realm <- function(label) {
  l <- tolower(label)
  ifelse(grepl("marine|estuar|brackish|ocean|sea|coastal|pelagic|deep|reef|intertidal|tidal|lagoon", l), "marine",
         ifelse(grepl("fresh|lake|lentic|lotic|river|stream|pond|wetland", l), "freshwater", "terrestrial"))
}

#' Convert a flat habitat scheme to a habitat tree
#'
#' A flat scheme (\code{l1_name}, no \code{parts}) becomes a one-level tree whose
#' node ids ARE the labels, so labels and behaviour are unchanged. A scheme with
#' \code{parts} becomes a two-level tree (each compound a parent, its parts the
#' children), with a warning of class \code{taxaid_habitat_tree_from_parts}: tree
#' siblings must be exclusive. A part shared by two compounds cannot sit under two
#' parents: that stops (class \code{taxaid_habitat_tree_shared_parts}); use
#' \code{\link{default_habitat_tree}} instead. A \code{habitat_tree} passes through.
#' @param scheme A data frame with \code{l1_name} (optional \code{parts},
#'   \code{"|"}-separated; optional \code{realm}), or a \code{habitat_tree}.
#' @return A \code{habitat_tree}.
#' @export
as_habitat_tree <- function(scheme) {
  if (inherits(scheme, "habitat_tree")) return(scheme)
  if (!is.data.frame(scheme) || !"l1_name" %in% names(scheme)) stop("as_habitat_tree: `scheme` must be a habitat_tree or a data frame with l1_name.", call. = FALSE)
  l1 <- as.character(scheme$l1_name)
  realm <- if ("realm" %in% names(scheme) && !all(is.na(scheme$realm))) as.character(scheme$realm) else .flat_realm(l1)
  realm[is.na(realm)] <- .flat_realm(l1[is.na(realm)])
  base <- data.frame(node_id = l1, parent_id = NA_character_, label = l1, definition = l1, realm = realm,
                     point_rule = NA_character_, stringsAsFactors = FALSE)
  parts <- if ("parts" %in% names(scheme)) as.character(scheme$parts) else rep(NA_character_, length(l1))
  if (all(is.na(parts) | !nzchar(parts))) return(habitat_tree(base))
  pl <- lapply(parts, function(p) if (is.na(p) || !nzchar(p)) character(0) else trimws(strsplit(p, "|", fixed = TRUE)[[1]]))
  allp <- unlist(pl)
  shared <- unique(allp[duplicated(allp)])
  if (length(shared)) stop(structure(class = c("taxaid_habitat_tree_shared_parts", "error", "condition"), list(
    message = sprintf(paste0("as_habitat_tree: part(s) %s belong to more than one compound; a tree node cannot have two parents. ",
                             "Use default_habitat_tree (or build a tree with habitat_tree()) instead of this parts scheme."),
                      paste(sprintf("'%s'", shared), collapse = ", ")),
    call = NULL)))
  kids <- do.call(rbind, lapply(seq_along(l1), function(i) if (length(pl[[i]]) < 2L) NULL else
    data.frame(node_id = paste0(l1[i], ".", gsub("[^A-Za-z0-9_-]+", "_", pl[[i]])), parent_id = l1[i], label = pl[[i]],
               definition = pl[[i]], realm = realm[i], point_rule = NA_character_, stringsAsFactors = FALSE)))
  warning(structure(class = c("taxaid_habitat_tree_from_parts", "warning", "condition"), list(
    message = "as_habitat_tree: a parts scheme was converted to a two-level tree; tree siblings must be exclusive habitats -- check the parts.",
    call = NULL)))
  habitat_tree(rbind(base, kids))
}

.default_habitat_tree <- function() {
  n <- function(id, par, label, def, realm, rule = NA_character_)
    data.frame(node_id = id, parent_id = par, label = label, definition = def, realm = realm, point_rule = rule, stringsAsFactors = FALSE)
  iucn <- c(forest = "Forest", savanna = "Savanna", shrubland = "Shrubland", grassland = "Grassland",
            rocky_areas = "Rocky Areas (inland)", caves = "Caves and Subterranean Habitats", desert = "Desert",
            artificial = "Artificial - Terrestrial")
  rows <- list(
    n("marine", NA, "Marine", "Sea water, salinity > 30", "marine"),
    n("marine.intertidal", "marine", "Intertidal/shoreline", "Exposed at low tide", "marine"),
    n("marine.intertidal.hard", "marine.intertidal", "Rocky intertidal", "Rock, boulders, tide pools", "marine"),
    n("marine.intertidal.soft", "marine.intertidal", "Soft intertidal", "Sand, mud, cobble beach", "marine"),
    n("marine.shallow", "marine", "Shallow subtidal", "0-200 m, continental shelf", "marine"),
    n("marine.shallow.hard", "marine.shallow", "Shallow hard bottom", "Reef, kelp, rock", "marine"),
    n("marine.shallow.soft", "marine.shallow", "Shallow soft bottom", "Sand, mud, seagrass", "marine"),
    n("marine.shallow.water", "marine.shallow", "Shelf water column", "Water column over the shelf", "marine"),
    n("marine.deep", "marine", "Deep", "Deeper than 200 m", "marine", "zone:marine_deep"),
    n("marine.deep.bottom", "marine.deep", "Deep bottom", "Slope and abyssal bottom", "marine"),
    n("marine.deep.water", "marine.deep", "Oceanic water column", "Oceanic water column", "marine"),
    n("estuarine", NA, "Estuarine", "Brackish, tidally mixed, enclosed by shore", "marine"),
    n("estuarine.intertidal", "estuarine", "Estuarine intertidal", "Exposed at low tide within the estuary", "marine"),
    n("estuarine.intertidal.hard", "estuarine.intertidal", "Estuarine intertidal hard", "Rock, shell, hard substrate", "marine"),
    n("estuarine.intertidal.soft", "estuarine.intertidal", "Estuarine intertidal soft", "Mud and sand flats", "marine"),
    n("estuarine.shallow", "estuarine", "Estuarine subtidal", "Always submerged within the estuary", "marine"),
    n("estuarine.shallow.hard", "estuarine.shallow", "Estuarine subtidal hard", "Rock, shell, hard substrate", "marine"),
    n("estuarine.shallow.soft", "estuarine.shallow", "Estuarine subtidal soft", "Mud, sand, eelgrass", "marine"),
    n("estuarine.shallow.water", "estuarine.shallow", "Estuarine water column", "Water column of the estuary", "marine"),
    n("freshwater", NA, "Freshwater", "Salinity < 0.5", "freshwater"),
    n("freshwater.lotic", "freshwater", "Flowing freshwater", "Streams and rivers", "freshwater"),
    n("freshwater.lentic", "freshwater", "Standing freshwater", "Lakes, ponds, reservoirs", "freshwater"),
    n("terrestrial", NA, "Terrestrial", "Land", "terrestrial"))
  rows <- c(rows, lapply(names(iucn), function(s) n(paste0("terrestrial.", s), "terrestrial", iucn[[s]], paste("IUCN L1:", iucn[[s]]), "terrestrial")))
  x <- do.call(rbind, rows)
  x$admissible_zones <- ifelse(x$node_id == "estuarine", "coastal", NA_character_)   # an estuary lies in the coastal band
  habitat_tree(x)
}

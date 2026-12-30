# Fixtures for the habitat-weight floor tests (SPEC_floor_f_r4 s.1 normalised weight, s.3 smoothed local default mix;
# SPEC_floor_default_fK_r2 DECIDED: f = min(q05, 0.30) with >= 50 local records, else 0.30). Offline.
# A four-tip tree (sea.reef, sea.open, land.a, land.b) under two roots (sea, land). Every lookup row is built from its tip
# ratings; the internal nodes are the sums of their tips, Other_weight the remainder, as build_habitat_lookup() writes them.
.fl_tips <- c("sea.reef", "sea.open", "land.a", "land.b")
.fl_tree <- function() habitat_tree(data.frame(
  node_id = c("sea", "land", "sea.reef", "sea.open", "land.a", "land.b"), parent_id = c(NA, NA, "sea", "sea", "land", "land"),
  label = c("Sea", "Land", "Reef", "Open water", "Upland", "Lowland"), definition = c("Salt water", "Dry ground", "Rocky reef",
  "Water column", "Above the floodplain", "On the floodplain"),
  realm = c("marine", "terrestrial", "marine", "marine", "terrestrial", "terrestrial"), stringsAsFactors = FALSE))
# tips: a matrix, one row per taxon, columns in .fl_tips order (NA allowed: no score)
.fl_lookup <- function(taxa, tips) {
  tips <- matrix(as.numeric(tips), ncol = 4L)
  lk <- data.frame(taxon_name = taxa, stringsAsFactors = FALSE)
  lk$sea <- tips[, 1] + tips[, 2]
  lk$land <- tips[, 3] + tips[, 4]
  for (j in 1:4) lk[[.fl_tips[j]]] <- tips[, j]
  lk$Other_weight <- pmax(0, 1 - rowSums(tips))
  attr(lk, "habitat_tree") <- .fl_tree()
  attr(lk, "habitat_cols") <- c(.fl_tips, "Other_weight")
  attr(lk, "part_cols") <- .fl_tips
  attr(lk, "node_cols") <- .fl_tree()$node_id
  lk
}
# A lookup whose taxa have h = sea.reef rating (the rest on sea.open): with the one-node mix sea.reef = 1, max_share = 1 and
# each taxon's normalised score is exactly its h.
.fl_h_lookup <- function(taxa, h) .fl_lookup(taxa, cbind(h, 1 - h, 0, 0))
# One site at (34, -119). Local records sit at 34.001 (about 0.11 km away), distant ones at 40 (about 670 km).
.fl_site <- data.frame(decimalLatitude = 34, decimalLongitude = -119)
.fl_occ <- function(taxa, local, habitat = "sea.reef") {
  data.frame(taxon_name = taxa, main_habitat = habitat, decimalLatitude = ifelse(local, 34.001, 40),
             decimalLongitude = -119, coordinateUncertaintyInMeters = NA_real_, stringsAsFactors = FALSE)
}
.fl_mix <- function(node, share) data.frame(node_id = node, share = share, stringsAsFactors = FALSE)
.fl_sw <- function(...) suppressMessages(habitat_site_weights(...))
# The replay's normalised weight, written out on its own (rp_mugu_tree.R l.1467-1473, SPEC_floor_replay_r2): the old
# raw weight at floor 0 (p_site for a scored taxon, the raw in-stratum median for an unscored one), then
# min(max(w / max_share, f), 1). Independent of the package code: the reference the s.1 tests compare against.
.fl_replay_norm <- function(occ, lk, mix, site_habitat, f, missing = "median") {
  m <- as.matrix(lk[, mix$node_id, drop = FALSE]); storage.mode(m) <- "double"
  p <- stats::setNames(as.numeric(m %*% mix$share), lk$taxon_name)
  ok <- names(p)[is.finite(p)]
  in_st <- unique(occ$taxon_name[habitat_matches(occ$main_habitat, site_habitat)])
  med <- stats::median(p[intersect(in_st, ok)])
  raw <- ifelse(occ$taxon_name %in% ok, p[occ$taxon_name], if (missing == "median") med else 1)
  pmin(pmax(unname(raw) / max(mix$share), f), 1)
}

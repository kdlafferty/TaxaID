# Habitat tree (SPEC_habitat_tree_v1.1 §1.1, §7; step 1, tests first). One row per node: node_id, parent_id, level (derived), label,
# definition, realm (marine / freshwater / terrestrial, constant down a branch; estuarine nodes carry "marine"), point_rule (only
# "zone:marine_deep" in the default tree). Node ids are hierarchical: a child's id is its parent's id + "." + a segment, so a point's
# deepest node names its whole path (habitat_matches() needs no tree). Offline; no LLM.
.mk <- function(...) {
  r <- list(...)
  data.frame(node_id = vapply(r, `[[`, "", 1), parent_id = vapply(r, function(x) x[[2]], ""), label = vapply(r, `[[`, "", 3),
             definition = paste("def", vapply(r, `[[`, "", 3)), realm = vapply(r, `[[`, "", 4),
             point_rule = NA_character_, stringsAsFactors = FALSE)
}
.ok <- function() {
  d <- .mk(list("marine", NA_character_, "Marine", "marine"), list("freshwater", NA_character_, "Freshwater", "freshwater"),
           list("marine.shallow", "marine", "Shallow", "marine"), list("marine.deep", "marine", "Deep", "marine"),
           list("freshwater.lotic", "freshwater", "Lotic", "freshwater"), list("freshwater.lentic", "freshwater", "Lentic", "freshwater"))
  d$parent_id[d$parent_id == "NA"] <- NA_character_; d
}

test_that("habitat_tree() accepts a valid tree, derives level, and keeps the columns in order", {
  t <- habitat_tree(.ok())
  expect_s3_class(t, "habitat_tree"); expect_s3_class(t, "data.frame")
  expect_identical(names(t)[1:7], c("node_id", "parent_id", "level", "label", "definition", "realm", "point_rule"))
  expect_identical(t$level[match(c("marine", "marine.deep", "freshwater.lentic"), t$node_id)], c(1L, 2L, 2L))
})

test_that("habitat_tree() refuses each invalid tree, naming the offending node(s)", {
  d <- .ok(); d$node_id[4] <- "marine.shallow"
  expect_error(habitat_tree(d), "unique.*marine.shallow")                                       # duplicate id
  d <- .ok(); d$parent_id[3] <- "brackish"
  expect_error(habitat_tree(d), "parent.*brackish")                                             # parent missing
  d <- .ok(); d$parent_id[1] <- "marine.shallow"; d$node_id[3] <- "marine.shallow"
  expect_error(habitat_tree(d), "cycle|root")                                                   # cycle / no root
  d <- .ok()[-4, ]
  expect_error(habitat_tree(d), "sibling.*marine.shallow|at least 2.*marine")                   # a single child
  d <- .ok(); d$node_id[2] <- "Uncertain"; d$label[2] <- "Uncertain"; d$parent_id[5:6] <- "Uncertain"
  d$node_id[5:6] <- c("Uncertain.lotic", "Uncertain.lentic")
  expect_error(habitat_tree(d), "Uncertain")                                                    # the sentinel
  d <- .ok(); d$realm[3] <- "freshwater"
  expect_error(habitat_tree(d), "realm.*marine.shallow")                                        # realm not constant in a branch
  d <- .ok(); d$realm[1:2] <- "brackish"; d$realm[3:6] <- "brackish"
  expect_error(habitat_tree(d), "realm")                                                        # realm outside the three
  d <- .ok(); d$point_rule[3:4] <- c("zone:marine_deep", "zone:marine_deep")
  expect_error(habitat_tree(d), "point_rule.*marine")                                           # two rules among siblings
  d <- .ok(); d$node_id[3] <- "shallow"
  expect_error(habitat_tree(d), "shallow.*marine\\.")                                           # child id must extend the parent's
  d <- .ok(); d$node_id[3] <- "marine.sh,allow"
  expect_error(habitat_tree(d), "CSV|comma")                                                    # not CSV-safe
  expect_error(habitat_tree(.ok()[, c("node_id", "parent_id")]), "label|definition|realm")      # columns missing
  expect_error(habitat_tree(.ok()[0, ]), "no node|empty|zero")                                  # empty tree
})

test_that("default_habitat_tree: the v1.1 structure, the IUCN L1 terrestrial names, realms and the one point rule", {
  t <- default_habitat_tree
  expect_s3_class(t, "habitat_tree")
  expect_identical(sort(t$node_id[t$level == 1L]), c("estuarine", "freshwater", "marine", "terrestrial"))
  expect_setequal(t$node_id[t$parent_id %in% "marine"], c("marine.intertidal", "marine.shallow", "marine.deep"))
  expect_setequal(t$node_id[t$parent_id %in% "marine.intertidal"], c("marine.intertidal.hard", "marine.intertidal.soft"))
  expect_setequal(t$node_id[t$parent_id %in% "marine.shallow"], c("marine.shallow.hard", "marine.shallow.soft", "marine.shallow.water"))
  expect_setequal(t$node_id[t$parent_id %in% "marine.deep"], c("marine.deep.bottom", "marine.deep.water"))
  expect_setequal(t$node_id[t$parent_id %in% "estuarine"], c("estuarine.intertidal", "estuarine.shallow"))
  expect_setequal(t$node_id[t$parent_id %in% "estuarine.intertidal"], c("estuarine.intertidal.hard", "estuarine.intertidal.soft"))
  expect_setequal(t$node_id[t$parent_id %in% "estuarine.shallow"], c("estuarine.shallow.hard", "estuarine.shallow.soft", "estuarine.shallow.water"))
  expect_setequal(t$node_id[t$parent_id %in% "freshwater"], c("freshwater.lotic", "freshwater.lentic"))
  iucn <- c("Forest", "Savanna", "Shrubland", "Grassland", "Rocky Areas (inland)", "Caves and Subterranean Habitats", "Desert", "Artificial - Terrestrial")
  expect_setequal(t$label[t$parent_id %in% "terrestrial"], iucn)                               # exact IUCN L1 names (Q2)
  expect_false(any(c("Wetlands (inland)", "Introduced Vegetation", "Artificial - Aquatic") %in% t$label))
  expect_true(all(t$realm[startsWith(t$node_id, "estuarine")] == "marine"))                     # Q3
  expect_true(all(t$realm[startsWith(t$node_id, "marine")] == "marine"))
  expect_true(all(t$realm[startsWith(t$node_id, "freshwater")] == "freshwater"))
  expect_true(all(t$realm[startsWith(t$node_id, "terrestrial")] == "terrestrial"))
  expect_identical(t$node_id[!is.na(t$point_rule)], "marine.deep")                              # the only rule (v1.1)
  expect_identical(t$point_rule[t$node_id == "marine.deep"], "zone:marine_deep")
  expect_true(all(nzchar(t$definition)))
  expect_length(tree_tips(t), 22L)
})

test_that("tree_tips(), tree_ancestors(), habitat_matches()", {
  t <- default_habitat_tree
  expect_setequal(tree_tips(t, "marine.shallow"), c("marine.shallow.hard", "marine.shallow.soft", "marine.shallow.water"))
  expect_identical(tree_tips(t, "freshwater.lotic"), "freshwater.lotic")                       # a tip is its own tip
  expect_identical(tree_ancestors(t, "marine.shallow.hard"), c("marine", "marine.shallow", "marine.shallow.hard"))
  expect_identical(tree_ancestors(t, "marine"), "marine")
  expect_error(tree_tips(t, "brackish"), "brackish"); expect_error(tree_ancestors(t, "brackish"), "brackish")
  # scope (use 3): a point is in the site's stratum when its deepest node is a site node or lies below one
  p <- c("marine.shallow.hard", "marine.shallow", "marine", "estuarine.shallow.soft", "Uncertain", NA)
  expect_identical(habitat_matches(p, "marine.shallow"), c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_identical(habitat_matches(p, c("marine", "estuarine")), c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE))
  expect_identical(habitat_matches("marine.shallowness", "marine.shallow"), FALSE)              # a prefix of the STRING is not an ancestor
  expect_identical(habitat_matches(character(0), "marine"), logical(0))
})

test_that("as_habitat_tree(): a flat scheme without parts -> a one-level tree whose node ids ARE the labels (identical behaviour)", {
  flat <- data.frame(l1_name = c("Marine", "Estuarine", "Freshwater", "Terrestrial"), stringsAsFactors = FALSE)
  t <- as_habitat_tree(flat)
  expect_s3_class(t, "habitat_tree")
  expect_identical(t$node_id, flat$l1_name); expect_true(all(is.na(t$parent_id))); expect_true(all(t$level == 1L))
  expect_identical(t$realm, c("marine", "marine", "freshwater", "terrestrial"))
  expect_identical(as_habitat_tree(t), t)                                                       # a tree passes through
})

test_that("as_habitat_tree(): exclusive parts -> a two-level tree WITH a classed warning; shared parts (Mugu) -> classed error", {
  sc <- data.frame(l1_name = c("Saltwater", "Lake"), parts = c("Coastal marine|Estuary", NA), stringsAsFactors = FALSE)
  expect_warning(t <- as_habitat_tree(sc), class = "taxaid_habitat_tree_from_parts")
  expect_identical(t$level[t$parent_id %in% "Saltwater"], c(2L, 2L))
  expect_true(all(startsWith(t$node_id[t$parent_id %in% "Saltwater"], "Saltwater.")))
  mugu <- data.frame(l1_name = c("Deepwater", "Coastal-Marine-Estuary-Stream", "Coastal-Stream", "Lake"),
                     parts = c(NA, "Coastal marine|Estuary|Stream", "Stream", NA), stringsAsFactors = FALSE)
  e <- expect_error(as_habitat_tree(mugu), class = "taxaid_habitat_tree_shared_parts")
  expect_match(conditionMessage(e), "Stream"); expect_match(conditionMessage(e), "default_habitat_tree")
})

test_that("admissible_zones (step-1 follow-up): optional pipe list of physical zones, NA = the realm's default; validated; default tree estuarine = coastal", {
  t <- habitat_tree(.ok())
  expect_identical(names(t)[8], "admissible_zones"); expect_true(all(is.na(t$admissible_zones)))   # absent -> NA column
  d <- .ok(); d$admissible_zones <- NA_character_; d$admissible_zones[d$node_id == "marine.shallow"] <- "coastal|marine_shallow"
  expect_identical(habitat_tree(d)$admissible_zones[d$node_id == "marine.shallow"], "coastal|marine_shallow")
  d$admissible_zones[d$node_id == "marine.deep"] <- "coastal|reef"
  expect_error(habitat_tree(d), "admissible_zones.*marine.deep.*reef")                                 # unknown zone named
  d <- .ok(); d$admissible_zones <- NA_character_; d$admissible_zones[d$node_id == "marine.shallow"] <- ""
  expect_error(habitat_tree(d), "admissible_zones.*marine.shallow")                                    # empty string
  d <- .ok(); d$admissible_zones <- NA_character_
  d$admissible_zones[d$node_id == "marine"] <- "coastal"; d$admissible_zones[d$node_id == "marine.deep"] <- "marine_deep"
  expect_error(habitat_tree(d), "admissible_zones.*marine.deep.*within")                               # wider than an ancestor
  dt <- default_habitat_tree
  expect_identical(dt$node_id[!is.na(dt$admissible_zones)], "estuarine")
  expect_identical(dt$admissible_zones[dt$node_id == "estuarine"], "coastal")
})

test_that("habitat_matches() (step 6d) also accepts assign_habitat_biological()'s ' > ' habitat_path, reading its last node", {
  p <- c("marine > marine.shallow > marine.shallow.hard", "marine > marine.shallow", "marine", NA, "marine.shallow.hard")
  expect_identical(habitat_matches(p, "marine.shallow"), c(TRUE, TRUE, FALSE, FALSE, TRUE))
  expect_identical(habitat_matches(p, "marine.shallow.hard"), c(TRUE, FALSE, FALSE, FALSE, TRUE))
  expect_identical(habitat_matches(p, c("freshwater", "marine")), c(TRUE, TRUE, TRUE, FALSE, TRUE))
  expect_identical(habitat_matches(character(0), "marine"), logical(0))
})

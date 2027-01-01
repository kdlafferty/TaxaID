# ==============================================================================
#' Flag Spatially Inconsistent Habitat Assignments
#'
#' For each unique occurrence point, derives the physical spatial zone (inland,
#' coastal, marine shallow, marine deep, marine abyssal) using vector land
#' polygons for land/ocean classification and NOAA bathymetry for ocean depth,
#' then compares that zone against the species-based IUCN habitat assignment.
#' Points whose physical location is implausible given their assigned habitat
#' are flagged for user review.
#'
#' In this project's real usage so far, the most common error this function
#' catches is a marine species assigned a marine habitat but located far
#' inland -- a GBIF georeferencing error. This reflects the datasets this
#' package has been used with to date, not a universal claim about GBIF
#' data quality generally.
#' Terrestrial species appearing in the ocean are also flagged.
#'
#' The function adds four columns to the input dataframe, repeated for every
#' row sharing the same location, so the dataframe structure and row count are
#' unchanged. The augmented object can be passed directly to
#' \code{\link{review_spatial_flags}} for interactive visual review, and
#' filtered numerically using \code{dist_to_coast_km} and \code{elevation_m}
#' for a non-interactive workflow.
#'
#' @section Physical zone classification:
#' Land/ocean classification uses Natural Earth country polygons (vector),
#' which correctly handles enclosed water bodies like bays, estuaries, and
#' inland seas that raster-based approaches misclassify at low resolution.
#' Coastal zone is a buffer around the Natural Earth coastline. Ocean depth
#' for confirmed marine points comes from NOAA GEBCO bathymetry.
#' \describe{
#'   \item{inland}{Inside land polygon and distance to coast >
#'     \code{coast_buffer_m}.}
#'   \item{coastal}{Within \code{coast_buffer_m} of the coastline, on either
#'     side. Captures intertidal and supralittoral zones.}
#'   \item{marine_shallow}{Outside land polygon, outside coastal buffer, ocean
#'     depth 0 to \code{depth_neritic_m} metres.}
#'   \item{marine_deep}{Ocean depth \code{depth_neritic_m} to
#'     \code{depth_oceanic_m} metres.}
#'   \item{marine_abyssal}{Ocean depth > \code{depth_oceanic_m} metres.}
#' }
#'
#' @section Freshwater habitats:
#' Habitats classified as the \code{"freshwater"} realm (via the scheme's own
#' \code{realm} column when present, or by name pattern -- matching
#' "freshwater", "wetland", "aquatic", "lake", "river", "stream", "pond",
#' "marsh", "bog", "fen", or "riparian") are silently assigned
#' \code{spatial_flag = "likely"} with reason
#' \code{"freshwater habitat not spatially verified"}. This avoids false
#' positives for a common and genuinely hard-to-check class.
#'
#' @param occurrence_data A dataframe, typically \code{occurrences_with_habitat} from the
#'   TaxaExpect workflow. Must contain latitude, longitude, and habitat columns.
#' @param lat_col Character. Latitude column name. Default
#'   \code{"decimalLatitude"}.
#' @param lon_col Character. Longitude column name. Default
#'   \code{"decimalLongitude"}.
#' @param habitat_col Character. Habitat assignment column name. Default
#'   \code{"main_habitat"}.
#' @param coast_buffer_m Numeric. Buffer distance (metres) around coastlines
#'   for habitat classification. Points within this buffer are not flagged
#'   as marine/freshwater inconsistencies. The 1 km default accounts for GPS
#'   coordinate uncertainty, tidal zones, and coastal habitat gradients.
#'   Default \code{1000}.
#' @param marine_questionable_km Numeric. If greater than zero, marine species
#'   within this distance (km) of the coastline are flagged as
#'   \code{"questionable"} rather than \code{"likely"}, on the grounds that
#'   very nearshore points may warrant visual verification. Default \code{0}
#'   (disabled) -- all marine species in ocean are \code{"likely"} regardless
#'   of distance to shore. Set e.g. \code{0.1} to flag points within 100 m
#'   of the shoreline.
#' @param depth_neritic_m Numeric. Depth threshold (metres) defining the
#'   neritic (continental shelf) zone. Points shallower than this are
#'   classified as nearshore. The 200 m convention follows the standard
#'   oceanographic definition of the continental shelf edge. Default
#'   \code{200}.
#' @param depth_oceanic_m Numeric. Depth threshold (metres) defining the
#'   boundary between bathyal and abyssal zones. Follows the standard
#'   oceanographic depth zonation. Default \code{4000}.
#' @param resolution Integer. Bathymetry resolution in arc-minutes for the
#'   NOAA GEBCO download. Used only for depth classification of confirmed
#'   marine points -- does not affect land/ocean classification. Default
#'   \code{4}.
#' @param verbose Logical. Print progress messages. Default \code{TRUE}.
#' @param habitat_scheme Optional. A \code{habitat_prompt} object or habitat
#'   scheme dataframe used to resolve habitat names for depth/distance checks.
#'   If \code{NULL}, checks rely on the \code{habitat_col} values directly.
#' @param zones Optional. The output of \code{\link{habitat_point_zones}} for the
#'   same points: the geography is then taken from it, with no Natural Earth or
#'   GEBCO call (compute it once and reuse it). Compute zones on the SAME
#'   occurrence data: GEBCO and Natural Earth are fetched for the bounding box of
#'   the points given, so zones computed on a different point set can differ
#'   slightly (resolution, bbox edges). \code{NULL} (default) computes it.
#' @param habitat_tree Optional \code{\link{habitat_tree}} (or a flat scheme, converted
#'   with \code{\link{as_habitat_tree}}). \code{main_habitat} values are then node ids,
#'   and each point's realm is the tree's (no name matching); a value not in the tree is
#'   skipped and named. Two checks are added, both conservative. The DEPTH check is
#'   flag-only: a \code{marine.deep*} node at a coastal or shelf point, or a
#'   \code{*.intertidal*} / \code{estuarine*} node at a deep point (\code{marine_deep} or
#'   \code{marine_abyssal}, i.e. deeper than \code{depth_neritic_m}), is
#'   \code{"questionable"}, never \code{"unlikely"}. A \code{marine.shallow.water}
#'   (coastal pelagic) node at a deep point is deliberately NOT flagged: pelagic fishes
#'   range offshore. FRESHWATER IN WATER is report-only: a freshwater-realm point in an
#'   ocean zone stays \code{"likely"} and is counted in the verification message.
#'   At a \code{"marine_depth_unknown"} point (no bathymetry there) the depth check is
#'   skipped and the skipped points are counted.
#' @param bathy,bathy_cache_dir Optional local / cached bathymetry, passed to the
#'   geography engine when the flagger computes the zones itself (see
#'   \code{\link{habitat_point_zones}}). An error with \code{zones}: the zones
#'   are then already computed.
#'
#' @return The input \code{occurrence_data} dataframe with six additional columns:
#' \describe{
#'   \item{elevation_m}{Numeric. GEBCO value at the point: negative values
#'     are ocean depth in metres; positive values are approximate land
#'     elevation. Diagnostic only -- land/ocean classification uses vector
#'     polygons, not this value.}
#'   \item{dist_to_coast_km}{Numeric. Distance in kilometres to the nearest
#'     coastline, rounded to 2 decimal places.}
#'   \item{spatial_flag}{Character. One of \code{"likely"}, \code{"questionable"}, or
#'     \code{"unlikely"}.}
#'   \item{spatial_flag_reason}{Character. Plain-English explanation including
#'     numeric context (e.g. distance inland, depth).}
#'   \item{physical_zone}{Character. \code{"coastal"}, \code{"inland"},
#'     \code{"marine_shallow"}, \code{"marine_deep"} or \code{"marine_abyssal"}
#'     (see \code{\link{habitat_point_zones}}).}
#'   \item{in_coastal_buffer}{Logical. Within \code{coast_buffer_m} of the coastline.}
#' }
#'
#' @seealso \code{\link{review_spatial_flags}}
#'
#' @importFrom terra rast vect extract
#' @importFrom sf st_as_sf st_transform st_distance st_intersection st_union st_buffer
#' @importFrom sf st_within st_make_valid st_geometry st_as_sfc st_bbox st_crop sf_use_s2
#' @importFrom marmap getNOAA.bathy as.raster
#' @importFrom rnaturalearth ne_coastline ne_countries
#' @importFrom dplyr left_join
#' @export
#'
#' @examples
#' \dontrun{
#' # A concrete, self-contained example (requires network access for the
#' # Natural Earth polygon and NOAA bathymetry downloads):
#' occurrence_data <- data.frame(
#'   decimalLatitude  = 40.823875,
#'   decimalLongitude = -124.193872,
#'   main_habitat     = "Marine"
#' )
#' occurrences_flagged <- flag_habitat_inconsistencies(
#'   occurrence_data,
#'   coast_buffer_m = 1000
#' )
#'
#' # Review interactively
#' review_spatial_flags(occurrences_flagged)
#'
#' # Filter numerically
#' likely_errors <- dplyr::filter(
#'   occurrences_flagged,
#'   spatial_flag == "unlikely",
#'   dist_to_coast_km > 5
#' )
#' }
flag_habitat_inconsistencies <- function(
  occurrence_data,
  lat_col = "decimalLatitude",
  lon_col = "decimalLongitude",
  habitat_col = "main_habitat",
  coast_buffer_m = 1000,
  marine_questionable_km = 0,
  depth_neritic_m = 200,
  depth_oceanic_m = 4000,
  resolution = 4L,
  verbose = TRUE,
  habitat_scheme = NULL,
  zones = NULL,
  habitat_tree = NULL,
  bathy = NULL,
  bathy_cache_dir = NULL
) {
  # --------------------------------------------------------------------------
  # 0. Validate inputs
  # --------------------------------------------------------------------------

  # Captured here because the reshaping below can drop it; re-attached at the
  # return. See the note there for why this must be explicit.
  .props_in <- attr(occurrence_data, "habitat_proportions")

  for (col in c(lat_col, lon_col, habitat_col)) {
    if (!col %in% names(occurrence_data)) {
      stop(sprintf("Column '%s' not found in occurrence_data.", col))
    }
  }

  required_pkgs <- c(
    "marmap", "rnaturalearth", "rnaturalearthdata",
    "rnaturalearthhires", "sf", "terra"
  )
  missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace,
    logical(1L),
    quietly = TRUE
  )]
  if (length(missing_pkgs) > 0L) {
    # rnaturalearthhires (needed for scale = "large" below) is NOT on CRAN --
    # `install.packages("rnaturalearthhires")` alone fails. Give it its own,
    # correct install line rather than lumping it into a single CRAN-only
    # install.packages() call that would silently mislead the user for
    # exactly this one package.
    cran_missing <- setdiff(missing_pkgs, "rnaturalearthhires")
    msg <- sprintf(
      "flag_habitat_inconsistencies requires %d package(s) not installed: %s",
      length(missing_pkgs), paste(missing_pkgs, collapse = ", ")
    )
    if (length(cran_missing) > 0L) {
      msg <- paste0(msg, sprintf(
        "\n  Install from CRAN with: install.packages(c(%s))",
        paste(sprintf('"%s"', cran_missing), collapse = ", ")
      ))
    }
    if ("rnaturalearthhires" %in% missing_pkgs) {
      msg <- paste0(
        msg,
        "\n  rnaturalearthhires is NOT on CRAN (too large). Install with:\n",
        '    install.packages("rnaturalearthhires", repos = "https://ropensci.r-universe.dev")'
      )
    }
    stop(msg, call. = FALSE)
  }

  # --------------------------------------------------------------------------
  # 1. Extract unique coordinate + habitat combinations
  # --------------------------------------------------------------------------

  pts_all <- data.frame(
    lon = occurrence_data[[lon_col]],
    lat = occurrence_data[[lat_col]],
    habitat = occurrence_data[[habitat_col]],
    stringsAsFactors = FALSE
  )

  # .is_habitat_unassigned(), not !is.na(): an unplaceable point carries the
  # "Uncertain" sentinel, not NA, and it must be excluded from spatial
  # validation for the same reason NA would be -- there is no
  # habitat to check the geography against. Testing NA alone would send
  # "Uncertain" through .realm(), which would report it as
  # "habitat 'Uncertain' not found in habitat scheme" and count it among the
  # genuinely unrecognised vocabulary, hiding it in the wrong bucket.
  complete_rows <- !is.na(pts_all$lon) & !is.na(pts_all$lat) &
    !.is_habitat_unassigned(pts_all$habitat)
  pts_unique <- unique(pts_all[complete_rows, c("lon", "lat", "habitat")])
  n_pts <- nrow(pts_unique)

  if (n_pts == 0L) stop("No complete (non-NA) points found.")

  if (verbose) {
    message(sprintf(
      "\n--- flag_habitat_inconsistencies(): %d unique point(s) ---", n_pts
    ))
  }

  # --------------------------------------------------------------------------
  # 2-6. Per-point geography (land, coastal buffer, distance, GEBCO, physical
  #      zone): habitat_point_zones()'s engine, computed once per unique
  #      coordinate -- or taken from `zones` (precomputed), with no geography
  #      call at all (SPEC_habitat_tree_v1.1 step 2).
  # --------------------------------------------------------------------------
  .zu <- unique(pts_unique[, c("lon", "lat")])
  if (is.null(zones)) {
    .z <- .habitat_zones_compute(.zu, coast_buffer_m, depth_neritic_m, depth_oceanic_m, resolution, verbose,
                                 bathy = bathy, bathy_cache_dir = bathy_cache_dir)
  } else {
    if (!is.null(bathy) || !is.null(bathy_cache_dir)) {
      stop("flag_habitat_inconsistencies: `bathy` / `bathy_cache_dir` cannot be used with `zones`: the zones are already computed ",
           "(pass them to habitat_point_zones() instead).", call. = FALSE)
    }
    .zneed <- c(lon_col, lat_col, "in_land", "in_coastal_buffer", "dist_to_coast_km", "elevation_m", "physical_zone")
    if (!is.data.frame(zones) || !all(.zneed %in% names(zones))) {
      stop("flag_habitat_inconsistencies: `zones` must be habitat_point_zones() output (columns ",
           paste(.zneed, collapse = ", "), ").", call. = FALSE)
    }
    .z <- data.frame(lon = zones[[lon_col]], lat = zones[[lat_col]], on_land = zones$in_land,
                     in_coastal_buffer = zones$in_coastal_buffer, dist_to_coast_km = zones$dist_to_coast_km,
                     elevation_m = zones$elevation_m, physical_zone = zones$physical_zone, stringsAsFactors = FALSE)
    .zmiss <- !paste(.zu$lon, .zu$lat) %in% paste(.z$lon, .z$lat)
    if (any(.zmiss)) {
      stop(sprintf("flag_habitat_inconsistencies: `zones` lacks %d of the %d point(s) to flag; compute it with habitat_point_zones() on the same occurrence data.",
                   sum(.zmiss), nrow(.zu)), call. = FALSE)
    }
  }
  .zm <- match(paste(pts_unique$lon, pts_unique$lat), paste(.z$lon, .z$lat))
  for (.cc in c("on_land", "in_coastal_buffer", "dist_to_coast_km", "elevation_m", "physical_zone")) pts_unique[[.cc]] <- .z[[.cc]][.zm]


  # --------------------------------------------------------------------------
  # 7. Classify habitat realm
  # --------------------------------------------------------------------------

  # Resolve scheme: accept habitat_prompt object, named scheme, or NULL (default 3-category)
  scheme <- if (inherits(habitat_scheme, "habitat_prompt")) {
    habitat_scheme$scheme
  } else if (is.null(habitat_scheme)) {
    data.frame(
      l1_name = c("Marine", "Freshwater", "Terrestrial"),
      l2_name = NA_character_,
      l2_code = NA_character_,
      realm = c("marine", "freshwater", "terrestrial"),
      stringsAsFactors = FALSE
    )
  } else {
    .validate_habitat_scheme(habitat_scheme)
  }

  .realm <- function(hab) {
    hab_lc <- tolower(trimws(hab))

    # If scheme has a realm column, use it first
    if ("realm" %in% names(scheme) && any(!is.na(scheme$realm))) {
      # Try l2_name match, then l1_name match
      idx <- match(hab_lc, tolower(scheme$l2_name))
      if (is.na(idx)) idx <- match(hab_lc, tolower(scheme$l1_name))
      if (!is.na(idx) && !is.na(scheme$realm[idx])) {
        return(scheme$realm[idx])
      }
    }

    # Fall back to name-pattern matching (works for IUCN and sensibly named
    # custom schemes).
    #
    # Both patterns are word-boundary matched, so a realm term is found
    # anywhere in the name, and MARINE IS TESTED FIRST so that a genuinely
    # multi-realm name (coastal/estuarine/stream systems) is validated rather
    # than exempted. Inflections are listed explicitly rather than using a bare
    # prefix, so "Ponderosa Pine" cannot match "pond".
    #
    # This matters because freshwater is deliberately exempt from spatial
    # verification (see the "Freshwater habitats" section): if marine terms
    # were anchored with "^" while freshwater terms matched anywhere in the
    # name, any habitat whose name did not START with a marine word would
    # fall through to the freshwater test and leave QC silently, carrying a
    # reason string that reads like a pass. On the real Mugu output, an
    # anchored marine pattern cannot see "Marine" or "Estuary" mid-name while
    # an unanchored freshwater pattern matches "Stream", so 529,488 rows of
    # "Coastal-Marine-Estuary-Stream" -- 99.8% of that site's rows -- would be
    # classified FRESHWATER and never spatially validated under that scheme.
    if (grepl(.marine_name_pattern, hab_lc, perl = TRUE)) {
      return("marine")
    }
    if (grepl(.freshwater_name_pattern, hab_lc, perl = TRUE)) {
      return("freshwater")
    }

    # For IUCN scheme, also check .iucn_habitat_lookup
    if (.is_iucn_scheme(scheme)) {
      idx <- match(hab_lc, tolower(.iucn_habitat_lookup$l2_name))
      if (is.na(idx)) idx <- match(hab_lc, tolower(.iucn_habitat_lookup$l1_name))
      if (!is.na(idx)) {
        l1 <- .iucn_habitat_lookup$l1_name[idx]
        if (grepl("^Marine", l1)) {
          return("marine")
        }
        if (grepl("Wetland|Aquatic|Freshwater", l1, ignore.case = TRUE)) {
          return("freshwater")
        }
        return("terrestrial")
      }
    }

    "unknown"
  }

  if (is.null(habitat_tree)) {
    pts_unique$habitat_realm <- vapply(pts_unique$habitat, .realm, character(1L))
  } else {
    # step 3: with a tree, main_habitat is a node id and its realm is the tree's (no name matching); a node not in the tree is
    # "unknown" (skipped, named in its reason and in the verification message)
    habitat_tree <- as_habitat_tree(habitat_tree)
    .tr <- habitat_tree$realm[match(as.character(pts_unique$habitat), habitat_tree$node_id)]
    pts_unique$habitat_realm <- ifelse(is.na(.tr), "unknown", .tr)
  }

  # --------------------------------------------------------------------------
  # 7b. Report what will NOT be spatially verified.
  #
  # A checker that only reports what it CHECKED cannot tell you what it skipped.
  # Freshwater is exempt by design and an unrecognised name is skipped entirely
  # -- both return flag = "likely" with a reason that reads like a pass, so a
  # site can go through QC almost untouched and look fine. That is exactly how
  # 529,488 Mugu rows (99.8% of the site) were exempted unnoticed. Name the
  # habitats and the counts, every run, and warn when the skipped share is the
  # majority.
  # --------------------------------------------------------------------------

  .unverified <- pts_unique$habitat_realm %in% c("freshwater", "unknown")
  if (any(.unverified)) {
    .tab <- sort(table(pts_unique$habitat[.unverified]), decreasing = TRUE)
    .pct <- 100 * sum(.unverified) / nrow(pts_unique)
    .lines <- paste0(
      "      ", format(as.integer(.tab), big.mark = ","), "  ", names(.tab),
      " (", pts_unique$habitat_realm[match(names(.tab), pts_unique$habitat)], ")"
    )
    .msg <- sprintf(
      paste0(
        "%d of %d point(s) (%.1f%%) will NOT be spatially verified:\n%s"
      ),
      sum(.unverified), nrow(pts_unique), .pct, paste(.lines, collapse = "\n")
    )
    if (isTRUE(verbose)) message("  ", .msg)
    if (.pct > 50) {
      warning(
        sprintf(
          paste0(
            "flag_habitat_inconsistencies: %.1f%% of points are exempt from spatial ",
            "verification.\n  A habitat named for more than one realm (e.g. ",
            "'Coastal-Marine-Estuary-Stream') is matched MARINE first; a name matching ",
            "neither vocabulary is skipped entirely.\n  Pass habitat_scheme= with a ",
            "'realm' column to classify these explicitly rather than by name."
          ),
          .pct
        ),
        call. = FALSE
      )
    }
  }

  # step 3 (tree path): freshwater in water is REPORT-ONLY -- counted and listed here, flag left "likely"
  if (!is.null(habitat_tree)) {
    .dunk <- pts_unique$physical_zone == "marine_depth_unknown"   # bathy spec 12-18: no depth there, so the depth check is skipped
    if (any(.dunk) && isTRUE(verbose)) message(sprintf("  depth check skipped at %d point(s) without a depth ('marine_depth_unknown').", sum(.dunk)))
    .fw_sea <- pts_unique$habitat_realm == "freshwater" & pts_unique$physical_zone %in% c("marine_shallow", "marine_deep", "marine_abyssal", "marine_depth_unknown")
    if (any(.fw_sea) && isTRUE(verbose)) {
      .tf <- sort(table(pts_unique$habitat[.fw_sea]), decreasing = TRUE)
      message(sprintf("  %d freshwater point(s) lie in ocean zones (reported, not flagged): %s", sum(.fw_sea),
                      paste(sprintf("%s %d", names(.tf), as.integer(.tf)), collapse = ", ")))
    }
  }

  # --------------------------------------------------------------------------
  # 8. Flag each point
  # --------------------------------------------------------------------------

  flag_results <- mapply(
    function(zone, realm, elev, dist_km, hab) {
      if (realm == "freshwater") {
        return(list(flag = "likely", reason = "freshwater habitat not spatially verified"))
      }

      if (realm == "unknown") {
        return(list(
          flag   = "likely",
          reason = sprintf("habitat '%s' not found in habitat %s -- skipped", hab, if (is.null(habitat_tree)) "scheme" else "tree")
        ))
      }

      # --- Marine species ---
      if (realm == "marine") {
        if (zone == "inland") {
          return(list(
            flag = "unlikely",
            reason = sprintf(
              "%s species located inland: %.1f km from coast, elevation %.0f m",
              hab, dist_km, elev
            )
          ))
        }
        # step 3 (tree path): DEPTH check, flag-only -- never "unlikely" (GEBCO cannot resolve nearshore depth; see habitat_point_zones)
        if (!is.null(habitat_tree)) {
          if (startsWith(hab, "marine.deep") && zone %in% c("coastal", "marine_shallow")) {
            return(list(flag = "questionable", reason = sprintf(
              "depth: deep-water habitat '%s' at a %s point (%.2f km from coast) -- verify", hab, gsub("_", " ", zone), dist_km)))
          }
          if ((grepl("\\.intertidal(\\.|$)", hab) || startsWith(hab, "estuarine")) && zone %in% c("marine_deep", "marine_abyssal")) {
            return(list(flag = "questionable", reason = sprintf(
              "depth: shoreline/estuarine habitat '%s' at a %s point (depth %.0f m) -- verify", hab, gsub("_", " ", zone), abs(elev))))
          }
        }
        if (zone == "coastal") {
          if (marine_questionable_km > 0 && dist_km <= marine_questionable_km) {
            return(list(
              flag = "questionable",
              reason = sprintf(
                "marine species within %.0f m coastal buffer (%.2f km from coast) -- verify location",
                coast_buffer_m, dist_km
              )
            ))
          }
          return(list(
            flag = "likely",
            reason = sprintf(
              "marine species in coastal zone (%.2f km from coast)",
              dist_km
            )
          ))
        }
        return(list(
          flag = "likely",
          reason = sprintf(
            "marine species in %s zone (dist to coast: %.2f km)",
            gsub("_", " ", zone), dist_km
          )
        ))
      }

      # --- Terrestrial species ---
      if (realm == "terrestrial") {
        if (zone %in% c("marine_shallow", "marine_deep", "marine_abyssal", "marine_depth_unknown")) {
          return(list(
            flag = "unlikely",
            reason = sprintf(
              "%s species located in ocean: depth %s, %.2f km from coast",
              hab, if (is.na(elev)) "unknown" else sprintf("%.0f m", abs(elev)), dist_km
            )
          ))
        }
        if (zone == "coastal") {
          return(list(
            flag = "questionable",
            reason = sprintf(
              "terrestrial species within coastal buffer (%.2f km from coast)",
              dist_km
            )
          ))
        }
        return(list(flag = "likely", reason = "terrestrial species on land"))
      }

      list(flag = "likely", reason = "no inconsistency detected")
    },
    pts_unique$physical_zone,
    pts_unique$habitat_realm,
    pts_unique$elevation_m,
    pts_unique$dist_to_coast_km,
    pts_unique$habitat,
    SIMPLIFY = FALSE
  )

  pts_unique$spatial_flag <- vapply(flag_results, `[[`, character(1L), "flag")
  pts_unique$spatial_flag_reason <- vapply(flag_results, `[[`, character(1L), "reason")

  # --------------------------------------------------------------------------
  # 9. Join flag columns back to full dataframe
  # --------------------------------------------------------------------------

  if (verbose) {
    n_err <- sum(pts_unique$spatial_flag == "unlikely")
    n_susp <- sum(pts_unique$spatial_flag == "questionable")
    n_ok <- sum(pts_unique$spatial_flag == "likely")
    message(sprintf(
      "  Flagging complete: %d unlikely, %d questionable, %d likely.",
      n_err, n_susp, n_ok
    ))
  }

  pts_join <- pts_unique[, c(
    "lon", "lat", "habitat",
    "elevation_m", "dist_to_coast_km",
    "spatial_flag", "spatial_flag_reason",
    "physical_zone", "in_coastal_buffer"   # step 2: returned (they were computed and dropped)
  )]

  occurrence_data$._lon_ <- occurrence_data[[lon_col]]
  occurrence_data$._lat_ <- occurrence_data[[lat_col]]
  occurrence_data$._hab_ <- as.character(occurrence_data[[habitat_col]])
  pts_join$habitat <- as.character(pts_join$habitat)

  # step 3 FIX: flags are computed per (lon, lat, habitat), so they are joined back on all three. Joining on (lon, lat) alone gave a
  # location carrying two habitats one row per habitat-flag pair (rows multiplied, flags crossed; found by the step-2 pin, 13 -> 29).
  occurrence_data <- dplyr::left_join(
    occurrence_data, pts_join,
    by = c("._lon_" = "lon", "._lat_" = "lat", "._hab_" = "habitat")
  )

  occurrence_data$._lon_ <- NULL
  occurrence_data$._lat_ <- NULL
  occurrence_data$._hab_ <- NULL

  # Rows excluded from flagging (NA habitat or NA coordinates) receive a
  # explicit flag rather than NA, so downstream functions see only valid values.
  na_flag <- is.na(occurrence_data$spatial_flag)
  if (any(na_flag)) {
    na_hab <- .is_habitat_unassigned(occurrence_data[[habitat_col]])
    na_coord <- is.na(occurrence_data[[lon_col]]) | is.na(occurrence_data[[lat_col]])
    occurrence_data$spatial_flag[na_flag] <- "likely"
    occurrence_data$spatial_flag_reason[na_flag] <- ifelse(
      na_coord[na_flag],
      "missing coordinates -- not spatially validated",
      ifelse(
        na_hab[na_flag],
        "habitat uncertain -- not spatially validated",
        "not spatially validated"
      )
    )
    if (verbose) {
      message(sprintf(
        "  Note: %d row(s) with missing habitat or coordinates assigned spatial_flag = 'likely' (not validated).",
        sum(na_flag)
      ))
    }
  }

  if (verbose) message("--- flag_habitat_inconsistencies() complete ---\n")

  # Explicit re-attachment, not reliance on the reshaping above happening to
  # preserve it -- see the capture note near the top of this function.
  if (!is.null(.props_in)) attr(occurrence_data, "habitat_proportions") <- .props_in

  occurrence_data
}

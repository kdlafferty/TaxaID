# habitat_point_zones() (SPEC_habitat_tree_v1.1 step 2): the per-point geography that flag_habitat_inconsistencies() computed inline
# (land polygon, coastline + minor islands, coastal buffer, distance, GEBCO, physical zone), extracted unchanged as an export; the
# flagger calls the same engine (.habitat_zones_compute) and accepts its output as `zones`.

#' Physical zone of each occurrence point
#'
#' Computes, once per unique coordinate, whether the point is on land, whether
#' it lies within \code{coast_buffer_m} of the coastline (Natural Earth, with the
#' 1:10m minor islands), its distance to the coast, its GEBCO elevation, and its
#' \code{physical_zone}: \code{"coastal"} (in the buffer, either side of the
#' shore), \code{"inland"}, or at sea \code{"marine_shallow"} (to
#' \code{depth_neritic_m}), \code{"marine_deep"} (to \code{depth_oceanic_m}) or
#' \code{"marine_abyssal"}. A sea point without a depth (a failed download, no
#' raster value there, or outside a given \code{bathy}) is
#' \code{"marine_depth_unknown"}, with \code{elevation_m} \code{NA}, a warning
#' (failed download) and a count; it was \code{"marine_shallow"} before
#' 2026-12-18. The bathymetry comes from \code{bathy} when given, else from
#' \code{bathy_cache_dir} (a raster covering the points' box at the same
#' resolution), else from the NOAA download (marmap). This is the
#' geography \code{\link{flag_habitat_inconsistencies}} uses; pass the result
#' there as \code{zones} to compute it once.
#'
#' @param occurrence_data Data frame with coordinate columns.
#' @param lat_col,lon_col Coordinate column names.
#' @param coast_buffer_m Half-width of the coastal band, metres (default 1000).
#' @param depth_neritic_m,depth_oceanic_m Depth cuts, metres (200, 4000).
#' @param resolution GEBCO resolution, arc-minutes (default 4).
#' @param verbose Print progress messages.
#' @param bathy Optional bathymetry to use INSTEAD of the download: a
#'   one-layer longitude/latitude \code{terra} SpatRaster, or the path of a
#'   raster file (e.g. a GEBCO or ETOPO GeoTIFF), in metres (negative below sea
#'   level). No download is attempted; points outside its extent are
#'   \code{"marine_depth_unknown"} at sea.
#' @param bathy_cache_dir Optional directory of downloaded bathymetry. A cached
#'   GeoTIFF (\code{bathy_r<resolution>_<box>.tif}) whose extent covers the
#'   points' box is used; otherwise the download is written there (atomically)
#'   for later calls. A failed download writes nothing.
#' @return One row per unique coordinate: \code{lon_col}, \code{lat_col},
#'   \code{in_land}, \code{in_coastal_buffer}, \code{dist_to_coast_km},
#'   \code{elevation_m}, \code{physical_zone}. Rows with a missing coordinate are
#'   dropped; none left stops. Attribute \code{n_depth_unknown}: the number of
#'   sea points without a depth.
#' @seealso \code{\link{flag_habitat_inconsistencies}}
#' @export
habitat_point_zones <- function(occurrence_data,
                                lat_col = "decimalLatitude",
                                lon_col = "decimalLongitude",
                                coast_buffer_m = 1000,
                                depth_neritic_m = 200,
                                depth_oceanic_m = 4000,
                                resolution = 4L,
                                verbose = TRUE,
                                bathy = NULL,
                                bathy_cache_dir = NULL) {
  if (!is.data.frame(occurrence_data)) stop("habitat_point_zones: `occurrence_data` must be a data frame.", call. = FALSE)
  for (col in c(lat_col, lon_col)) {
    if (!col %in% names(occurrence_data)) stop(sprintf("habitat_point_zones: column '%s' not found in occurrence_data.", col), call. = FALSE)
  }
  need <- c("marmap", "rnaturalearth", "rnaturalearthdata", "rnaturalearthhires", "sf", "terra")
  miss <- need[!vapply(need, requireNamespace, logical(1L), quietly = TRUE)]
  if (length(miss)) stop("habitat_point_zones requires package(s) not installed: ", paste(miss, collapse = ", "),
                         " (rnaturalearthhires: install.packages(\"rnaturalearthhires\", repos = \"https://ropensci.r-universe.dev\")).", call. = FALSE)
  pts <- data.frame(lon = occurrence_data[[lon_col]], lat = occurrence_data[[lat_col]], stringsAsFactors = FALSE)
  pts <- unique(pts[!is.na(pts$lon) & !is.na(pts$lat), , drop = FALSE])
  if (!nrow(pts)) stop("habitat_point_zones: no complete (non-NA) point found.", call. = FALSE)
  z <- .habitat_zones_compute(pts, coast_buffer_m, depth_neritic_m, depth_oceanic_m, resolution, verbose,
                              bathy = bathy, bathy_cache_dir = bathy_cache_dir)
  out <- data.frame(z$lon, z$lat, in_land = z$on_land, in_coastal_buffer = z$in_coastal_buffer,
                    dist_to_coast_km = z$dist_to_coast_km, elevation_m = z$elevation_m, physical_zone = z$physical_zone,
                    stringsAsFactors = FALSE)
  names(out)[1:2] <- c(lon_col, lat_col)
  rownames(out) <- NULL
  attr(out, "n_depth_unknown") <- sum(out$physical_zone == "marine_depth_unknown")
  out
}

# The engine: `pts_unique` has columns lon, lat (unique); returns it with on_land, in_coastal_buffer, dist_to_coast_km, elevation_m,
# physical_zone. The body is flag_habitat_inconsistencies()'s sections 2-6 at a9881d36, moved unchanged (message prefixes renamed).
.habitat_zones_compute <- function(pts_unique, coast_buffer_m, depth_neritic_m, depth_oceanic_m, resolution, verbose,
                                   bathy = NULL, bathy_cache_dir = NULL) {
  r_given <- .bathy_raster(bathy)   # validates bathy first: a bad one stops before any geography work
  # Bounding box with margin
  margin <- 0.5
  xmin <- min(pts_unique$lon) - margin
  xmax <- max(pts_unique$lon) + margin
  ymin <- min(pts_unique$lat) - margin
  ymax <- max(pts_unique$lat) + margin

  bbox_poly <- sf::st_as_sfc(
    sf::st_bbox(c(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), crs = 4326L)
  )

  pts_sf <- sf::st_as_sf(pts_unique, coords = c("lon", "lat"), crs = 4326L)

  # Disable S2 spherical geometry for planar buffering operations
  old_s2 <- sf::sf_use_s2()
  suppressMessages(sf::sf_use_s2(FALSE))
  on.exit(suppressMessages(sf::sf_use_s2(old_s2)), add = TRUE)

  # --------------------------------------------------------------------------
  # 2. Land/ocean via vector land polygons
  #    Point-in-polygon is exact -- correctly classifies bays, estuaries, etc.
  # --------------------------------------------------------------------------

  if (verbose) message("  Classifying land/ocean via vector polygons...")

  world_land <- rnaturalearth::ne_countries(scale = "large", returnclass = "sf")
  world_land <- sf::st_make_valid(world_land)

  # suppressWarnings: sf emits "assumes planar coordinates" notices for every
  # spatial operation after sf_use_s2(FALSE).  These are expected -- planar
  # mode is intentional here to allow simple buffering.
  land_crop <- suppressWarnings(tryCatch(
    sf::st_intersection(sf::st_geometry(world_land), bbox_poly),
    error = function(e) sf::st_geometry(world_land)
  ))
  land_union <- sf::st_make_valid(suppressWarnings(sf::st_union(land_crop)))

  in_land <- lengths(suppressWarnings(sf::st_within(pts_sf, sf::st_as_sf(data.frame(geometry = land_union))))) > 0L
  pts_unique$on_land <- in_land

  # --------------------------------------------------------------------------
  # 3. Coastal buffer around Natural Earth coastline
  # --------------------------------------------------------------------------

  if (verbose) message("  Building coastal buffer...")

  # ne_coastline() alone OMITS smaller islands. In the California Channel
  # Islands it contains Santa Cruz, Santa Rosa, San Miguel, San Nicolas,
  # Catalina and San Clemente but NOT Anacapa or Santa Barbara Island. Union in
  # the 10m minor-islands coastline so island records are scored against their
  # own shoreline.
  #
  # MEASURED END TO END (distance from an island point to the
  # coastline geometry, s2 on):
  #
  #                    mainland only   with minor islands
  #   Anacapa              11.78 km          0.77 km
  #   Santa Barbara I.     40.26 km          0.52 km
  #
  # Against the 1 km default `coast_buffer_m`, mainland coastline alone puts
  # both islands well outside the coastal zone, so without the minor-islands
  # layer intertidal island records would be scored as though they sat in
  # open ocean.
  #
  # WHAT THIS DOES NOT FIX. Pacific-side Baja islands are already in the MAIN
  # coastline and were never broken (Isla Guadalupe 1.42 km, Islas San Benito
  # 0.30, Isla Natividad 0.26, Los Coronados 1.53, Isla Cedros 3.70). The known
  # residual is ISLA TODOS SANTOS off Ensenada at 7.94 km from BOTH layers --
  # absent from each, and outside a 1 km buffer. Records there are still
  # mis-scored.
  coast_sf <- rnaturalearth::ne_coastline(scale = "large", returnclass = "sf")
  # Provenance: the vendored layer is Natural Earth's 1:10m minor islands
  # coastline, and the ne_download() call below REPRODUCES it -- that call is
  # also the fallback, so the file can be regenerated and compared from the
  # code that reads it. Stated as what the call fetches, not as this file's
  # own history, which the repository does not record. Natural Earth data are
  # public domain.
  # VENDORED FIRST, download second: a patch that depends on a network call
  # at analysis time is a patch that can silently fail to apply, leaving the
  # tryCatch fallback below -- mainland coastline, plus a warning easy to
  # lose in a long log -- as what actually runs. The layer is 0.24 MB, so
  # shipping it costs nothing next to being wrong by 40 km.
  minor_sf <- tryCatch({
    .v <- system.file("extdata", "ne_10m_minor_islands_coastline.rds",
                      package = "TaxaHabitat")
    if (nzchar(.v) && file.exists(.v)) readRDS(.v) else stop("not vendored")
  }, error = function(e) {
    tryCatch(
      rnaturalearth::ne_download(
        scale = 10, type = "minor_islands_coastline",
        category = "physical", returnclass = "sf"
      ),
      error = function(e2) NULL
    )
  })
  if (is.null(minor_sf)) {
    warning(
      "habitat_point_zones(): could not obtain the Natural Earth ",
      "minor-islands coastline; small islands (e.g. Anacapa, Santa Barbara ",
      "Island) will be scored against the mainland and their ",
      "dist_to_coast_km will be far too large.",
      call. = FALSE
    )
    coast_all <- sf::st_geometry(sf::st_make_valid(coast_sf))
  } else {
    coast_all <- c(
      sf::st_geometry(sf::st_make_valid(coast_sf)),
      sf::st_geometry(sf::st_make_valid(minor_sf))
    )
  }
  coast_crop <- suppressWarnings(tryCatch(
    sf::st_crop(coast_all, bbox_poly),
    error = function(e) coast_all
  ))

  # Buffer in metres using a LOCAL equal-distance projection. EPSG:3857 (Web
  # Mercator) inflates distance by 1/cos(lat) -- 21% at 34 degrees N, 35% at
  # 42 degrees N, 47% at 47 degrees N -- which would make both the buffer and
  # dist_to_coast_km systematically too large, worsening with latitude
  # (3857/geodesic ratio 1.212 vs 1/cos(34.25) = 1.210; UTM matches geodesic
  # to 0.1%).
  utm_crs <- .utm_crs_for(pts_sf)
  coast_utm_buf <- sf::st_transform(coast_crop, crs = utm_crs)
  coast_buffer_geom <- sf::st_make_valid(
    sf::st_union(sf::st_buffer(coast_utm_buf, dist = coast_buffer_m))
  )
  coast_buffer_geom <- sf::st_transform(coast_buffer_geom, crs = 4326L)

  in_coast <- lengths(
    suppressWarnings(sf::st_within(pts_sf, sf::st_as_sf(data.frame(geometry = coast_buffer_geom))))
  ) > 0L
  pts_unique$in_coastal_buffer <- in_coast

  # --------------------------------------------------------------------------
  # 4. Distance to coastline (km)
  # --------------------------------------------------------------------------

  if (verbose) message("  Computing distance to coastline...")

  # Distance in the same local projection as the buffer above -- NOT EPSG:3857.
  pts_utm <- sf::st_transform(pts_sf, crs = utm_crs)
  coast_utm <- sf::st_transform(coast_crop, crs = utm_crs)

  dist_m <- sf::st_distance(pts_utm, coast_utm)
  pts_unique$dist_to_coast_km <- round(
    as.numeric(apply(dist_m, 1L, min)) / 1000,
    2L
  )

  # --------------------------------------------------------------------------
  # 5. GEBCO bathymetry: depth for marine zone subdivision + elevation_m column
  # --------------------------------------------------------------------------

  r_elev <- if (!is.null(r_given)) {
    if (verbose) message("  Bathymetry from `bathy` (no download).")
    r_given
  } else {
    .bathy_cached_or_download(xmin, xmax, ymin, ymax, resolution, bathy_cache_dir, verbose)
  }
  if (!is.null(r_elev)) {
    names(r_elev) <- "elevation_m"
    elev_vals <- terra::extract(r_elev, terra::vect(pts_sf))
    pts_unique$elevation_m <- elev_vals$elevation_m
  } else {
    # no bathymetry: elevation NA everywhere; sea points become "marine_depth_unknown" (section 6)
    pts_unique$elevation_m <- NA_real_
    if (verbose) message("  Bathymetry unavailable -- sea points are 'marine_depth_unknown'.")
  }

  # --------------------------------------------------------------------------
  # 6. Classify physical zone
  #    Land polygon is authoritative for land/ocean.
  #    Coastal buffer overrides (applies to both sides of shoreline).
  #    GEBCO depth used only for marine zone subdivision.
  # --------------------------------------------------------------------------

  pts_unique$physical_zone <- mapply(
    function(on_land, in_coast, elev) {
      if (in_coast) {
        return("coastal")
      }
      if (on_land) {
        return("inland")
      }
      # Ocean: subdivide by depth; no depth -> "marine_depth_unknown" (bathy spec 2026-12-18; was "marine_shallow")
      if (is.na(elev)) {
        return("marine_depth_unknown")
      }
      depth <- abs(elev)
      if (depth <= depth_neritic_m) {
        "marine_shallow"
      } else if (depth <= depth_oceanic_m) {
        "marine_deep"
      } else {
        "marine_abyssal"
      }
    },
    pts_unique$on_land,
    pts_unique$in_coastal_buffer,
    pts_unique$elevation_m
  )
  n_unk <- sum(pts_unique$physical_zone == "marine_depth_unknown")
  if (n_unk && verbose) message(sprintf("  %d sea point(s) without a depth: physical_zone 'marine_depth_unknown'.", n_unk))
  pts_unique
}

# `bathy` (SPEC_bathy_local_cache_v1): NULL, a SpatRaster, or a raster file path -> a one-layer lon/lat SpatRaster (or NULL)
.bathy_raster <- function(bathy) {
  if (is.null(bathy)) return(NULL)
  r <- if (inherits(bathy, "SpatRaster")) bathy
       else if (is.character(bathy) && length(bathy) == 1L && !is.na(bathy)) {
         if (!file.exists(bathy)) stop(sprintf("habitat_point_zones: `bathy` file not found: %s", bathy), call. = FALSE)
         terra::rast(bathy)
       } else stop("habitat_point_zones: `bathy` must be a terra SpatRaster or a file path to a raster.", call. = FALSE)
  if (terra::nlyr(r) != 1L) stop(sprintf("habitat_point_zones: `bathy` must have one layer (elevation, metres); it has %d.", terra::nlyr(r)),
                                 call. = FALSE)
  if (!isTRUE(terra::is.lonlat(r))) stop("habitat_point_zones: `bathy` must be in longitude/latitude (e.g. EPSG:4326).", call. = FALSE)
  r
}

# the NOAA download (marmap), through `bathy_cache_dir` when set: a cached GeoTIFF named for this box (exact), else one that COVERS
# the box, is used; else download, write atomically, use. A failed download warns, writes nothing, returns NULL.
# Covering (12-18 defect fix): NOAA snaps the returned raster to its cell grid, sometimes INWARD by < 1 cell, so a raster's extent
# can fall short of the box it was requested for. A cached file covers the box when the box in its NAME
# (bathy_r<res>_<xmin>_<xmax>_<ymin>_<ymax>.tif, the request it answers) covers it, OR its raster extent covers it within one cell.
.bathy_cached_or_download <- function(xmin, xmax, ymin, ymax, resolution, cache_dir, verbose) {
  key <- NULL
  if (!is.null(cache_dir)) {
    if (!is.character(cache_dir) || length(cache_dir) != 1L || is.na(cache_dir)) {
      stop("habitat_point_zones: `bathy_cache_dir` must be one directory path.", call. = FALSE)
    }
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    f2 <- function(v, dirn) sprintf("%.2f", if (dirn < 0) floor(v * 100) / 100 else ceiling(v * 100) / 100)
    key <- file.path(cache_dir, sprintf("bathy_r%d_%s_%s_%s_%s.tif", as.integer(resolution), f2(xmin, -1), f2(xmax, 1), f2(ymin, -1), f2(ymax, 1)))
    hit <- if (file.exists(key)) key else {
      cand <- list.files(cache_dir, pattern = sprintf("^bathy_r%d_.*[.]tif$", as.integer(resolution)), full.names = TRUE)
      nb_re <- sprintf("^bathy_r%d_(-?[0-9.]+)_(-?[0-9.]+)_(-?[0-9.]+)_(-?[0-9.]+)[.]tif$", as.integer(resolution))
      cov <- vapply(cand, function(f) {
        b <- basename(f)
        if (grepl(nb_re, b)) {   # the requested box in the file name
          nb <- suppressWarnings(as.numeric(regmatches(b, regexec(nb_re, b))[[1]][2:5]))
          if (!anyNA(nb) && nb[1] <= xmin && nb[2] >= xmax && nb[3] <= ymin && nb[4] >= ymax) return(TRUE)
        }
        r <- tryCatch(terra::rast(f), error = function(e) NULL)
        if (is.null(r)) return(FALSE)
        e <- as.vector(terra::ext(r)); tol <- terra::res(r)   # within one cell (x, y)
        e[["xmin"]] <= xmin + tol[1] && e[["xmax"]] >= xmax - tol[1] && e[["ymin"]] <= ymin + tol[2] && e[["ymax"]] >= ymax - tol[2]
      }, logical(1))
      if (any(cov)) cand[cov][1L] else NULL
    }
    if (!is.null(hit)) {
      if (verbose) message("  Bathymetry from cache ", basename(hit), ".")
      return(terra::rast(hit))
    }
  }
  if (verbose) message(sprintf("  Downloading GEBCO bathymetry (resolution = %d arc-min)...", resolution))
  bathy_raw <- tryCatch(
    marmap::getNOAA.bathy(lon1 = xmin, lon2 = xmax, lat1 = ymin, lat2 = ymax, resolution = resolution, keep = FALSE),
    error = function(e) {
      warning(sprintf(paste0("habitat_point_zones: NOAA bathymetry download failed (%s). Sea points will be 'marine_depth_unknown' ",
                             "rather than subdivided by depth. Pass `bathy` (a local raster) or re-run when the service is available."),
                      conditionMessage(e)), call. = FALSE)
      NULL
    })
  if (is.null(bathy_raw)) return(NULL)
  r <- terra::rast(marmap::as.raster(bathy_raw))
  if (verbose) message("  Bathymetry download complete.")
  if (!is.null(key)) {
    tmp <- file.path(cache_dir, sprintf(".tmp_%s_%s", Sys.getpid(), basename(key)))
    terra::writeRaster(r, tmp, filetype = "GTiff", overwrite = TRUE)
    if (!file.rename(tmp, key)) stop("habitat_point_zones: could not move the bathymetry into the cache: ", key, call. = FALSE)
    if (verbose) message("  Bathymetry cached as ", basename(key), ".")
    r <- terra::rast(key)
  }
  r
}

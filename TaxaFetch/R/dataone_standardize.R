utils::globalVariables(c(
  ".classify_entity", ".attempt_dwc_join", ".do_entity_join", ".finalize_entity",
  ".extract_eml_sites", ".find_site_code_column"
))

# ==============================================================================
# dataone_standardize.R
# TaxaFetch -- DataONE / EDI dataset download and standardization
#
# Exported functions:
#   fetch_dataone_occurrences()     Full pipeline: EML -> download -> DWC -> bbox
#
# Internal helpers (all @noRd):
#   .default_dwc_map                Default regex -> DWC column map (data.frame)
#   .parse_eml_metadata()           Fetch and parse EML; return entity list
#   .map_columns_to_dwc()           Fuzzy-match raw column names to DWC terms
#   .report_dwc_mapping()           Print mapping summary (debug aid)
#   .download_data_table()          HTTP fetch + delim detection + read
#   .standardize_to_dwc()           Rename, type-coerce, construct eventDate
#   .filter_to_bbox_df()            Keep records within bounding box
#   .attempt_odm_join()             Join ODM observation+location+taxon tables
#   .process_one_dataset()          Single-dataset pipeline (EML -> tidy tibble)
#
# Dependencies (all in TaxaExpect Imports unless noted):
#   httr2, xml2 (*add to DESCRIPTION Imports*), dplyr, tibble, stringr, readr
#
# Pipeline position:
#   candidates <- search_dataone(bbox)              # discover datasets
#   occ        <- fetch_dataone_occurrences(        # download + standardize
#                   candidates$id, bbox)
#   all_occ    <- combine_occurrence_sources(       # merge with GBIF
#                   gbif_occ, supplemental = occ)
# ==============================================================================


# -- Default Darwin Core column mapping ----------------------------------------
#
# Regex patterns matched case-insensitively against raw column names.
# First match wins. Extend at call time via the `extra_dwc_map` argument.

.default_dwc_map <- data.frame(
  stringsAsFactors = FALSE,
  pattern = c(
    "decimal.?lat|^lat$|^lat_dd|^latitude$",
    "decimal.?lon|^lon$|^lon_dd|^long$|^longitude$",
    "coord.*uncert|location.*acc",
    "^scientific.?name$|scientific.?name[^i]|^taxon.?name$",
    "^species$|species[_.]name|sp\\.?$|spec.?epithet",
    "^genus$|genus[_.]name",
    "family$",
    "common.?name",
    "date$|event.?date|obs.*date|sample.*date|collect.*date",
    "^year$",
    "^month$",
    "^day$",
    "count$|abundance|n_ind|num.*ind|total.*count",
    "observer|recorder|collector",
    "site$|station$|location.?name|plot$|transect$",
    "habitat|veg.*type|substrate",
    "depth$|depth.*m$",
    "elevation|elev.*m",
    "basis|record.?type|obs.?type",
    "institution|org$",
    "dataset$|source$",
    "occurrence.*id|^occid$"
  ),
  dwc_term = c(
    "decimalLatitude",
    "decimalLongitude",
    "coordinateUncertaintyInMeters",
    "scientificName",
    "specificEpithet",
    "genus",
    "family",
    "vernacularName",
    "eventDate",
    "year",
    "month",
    "day",
    "individualCount",
    "recordedBy",
    "locality",
    "habitat",
    "minimumDepthInMeters",
    "minimumElevationInMeters",
    "basisOfRecord",
    "institutionCode",
    "datasetName",
    "occurrenceID"
  )
)


# ==============================================================================
# Exported: fetch_dataone_occurrences
# ==============================================================================

#' Download and Standardize Occurrence Records from DataONE / EDI
#'
#' Given a vector of EDI PASTA dataset identifiers (from
#' \code{\link{search_dataone}}), fetches and parses the EML metadata for each
#' dataset, downloads data tables that contain coordinate and taxon columns,
#' standardizes column names to Darwin Core, filters to the supplied bounding
#' box, and optionally deduplicates against a GBIF occurrence snapshot. Returns
#' a single tibble compatible with \code{\link{stack_occurrences}}.
#'
#' @param dataset_ids Character vector. One or more PASTA package identifiers,
#'   as returned in the \code{id} column of \code{\link{search_dataone}},
#'   e.g. \code{c("knb-lter-sbc.17.18", "knb-lter-sbc.50.9")}.
#' @param bbox A named list with elements \code{west}, \code{east},
#'   \code{south}, \code{north} (decimal degrees). Records outside this box
#'   are removed. Example:
#'   \code{list(west = -121.0, east = -118.5, south = 33.5, north = 35.0)}.
#' @param extra_dwc_map A \code{data.frame} with columns \code{pattern} and
#'   \code{dwc_term}, prepended before the default map so dataset-specific
#'   patterns take priority. \code{NULL} (default) uses the built-in map only.
#' @param timeout Integer. HTTP download timeout in seconds for individual data
#'   table downloads. Default \code{120L}. Increase to \code{600L} or more for
#'   datasets with very large entity files (e.g. multi-hundred-MB event tables).
#' @param site_lookup A \code{data.frame} with columns \code{site_code},
#'   \code{decimalLatitude}, and \code{decimalLongitude}, or \code{NULL}
#'   (default). When supplied, overrides EML \code{geographicCoverage} point
#'   sites for multi-site coordinate injection. Use this when EML site codes do
#'   not match the site labels in the data (e.g. \code{"BC"} in EML vs
#'   \code{"BC I"}, \code{"BC II"} in data). Applies to all datasets in the
#'   current call; for per-dataset overrides call \code{fetch_dataone_occurrences}
#'   separately for each dataset.
#' @param odm_variable Character. The \code{variable_name} value to filter on
#'   when joining LTER Observation Data Model (ODM) tables. Default
#'   \code{"DENSITY"}. Other common values: \code{"PERCENT_COVER"},
#'   \code{"DRY_GM2"}, \code{"AFDM"}. Set to \code{NULL} to keep all variable
#'   rows (produces long-format output with one row per taxon x location x
#'   date x variable).
#' @param verbose Logical. Print per-dataset and per-entity progress messages.
#'   Default \code{TRUE}.
#' @param relational Logical. \code{TRUE} reads a package as related tables: each observation table (one with a
#'   quantity column) is joined to its location table and its code (taxonomy) table by keys found from the data
#'   (see \code{\link{describe_dataone_package}}). Taxa come through the code table, per-size rows of one event and
#'   taxon are summed, a sum of 0 is \code{"absent"}, a missing count is \code{NA} (never present), and rows whose code
#'   or location cannot be resolved are left out and counted. The result carries attribute \code{"relational_report"}
#'   (per dataset id, per observation table). Default \code{FALSE}: behaviour as before.
#' @param join_map With \code{relational = TRUE} and one dataset id: a list that overrides detection,
#'   \code{list(observation = "<entity>", location = list(entity =, by = c(obs = "loc")),
#'   code = list(entity =, by =, partition = list(column =, value =)), event_key = c(...))}. It is checked against the
#'   real columns and stops on a mismatch. Default \code{NULL} (detect).
#' @param observation_entities With \code{relational = TRUE}: the entity names of the observation tables to read.
#'   Default \code{NULL} (every table detected as an observation table).
#' @param cache_dir With \code{relational = TRUE}: a directory where each downloaded table is kept, so it is read once.
#'   Default \code{NULL} (no cache).
#' @param keep_person_fields Logical, default \code{FALSE}. By default the
#'   returned table leaves out columns that name people (\code{recordedBy},
#'   which an observer, recorder or collector column maps to; any other
#'   observer, collector, recorder, diver, surveyor or e-mail column;
#'   \code{identifiedBy}, \code{rightsHolder} and the like) and free-text
#'   columns (names ending in \code{Remarks}, and \code{notes} or
#'   \code{comments} columns), after every filter. Whether an
#'   \code{occurrenceRemarks} value named eDNA is kept in the logical column
#'   \code{remarks_edna}, which \code{\link{filter_gbif_quality}} reads.
#'   \code{TRUE} returns these columns. Tables kept in \code{cache_dir} hold
#'   every column as downloaded.
#'
#' @return A tibble with standardized Darwin Core columns, or \code{NULL}
#'   invisibly if no records survive all filters. Column order:
#'   \code{occurrenceID}, \code{datasetID}, \code{datasetName},
#'   \code{institutionCode}, \code{basisOfRecord}, \code{eventDate},
#'   \code{year}, \code{month}, \code{day}, \code{decimalLatitude},
#'   \code{decimalLongitude}, \code{coordinateUncertaintyInMeters},
#'   \code{scientificName}, \code{genus}, \code{family},
#'   \code{specificEpithet}, \code{vernacularName}, \code{individualCount},
#'   \code{recordedBy}, \code{locality}, \code{habitat};
#'   followed by any unmapped source columns (\code{recordedBy} and other
#'   person-name and remarks columns only with \code{keep_person_fields =
#'   TRUE}). The result carries attribute
#'   \code{"skipped_too_large"}: a data frame (\code{dataset_id}, \code{entity},
#'   \code{url}, \code{bytes}, \code{cap}) with one row per table refused as
#'   larger than the download cap (option \code{TaxaFetch.d1_max_bytes}, default
#'   1 GiB), 0 rows when none. Each such table also raises a warning of class
#'   \code{taxaid_dataone_table_too_large} and a message, and the run ends with a
#'   summary line naming them.
#'
#' @details
#' \strong{EML parsing:} EML is fetched from the PASTA metadata endpoint.
#' Entity data URLs are extracted from \code{<dataTable>} and
#' \code{<otherEntity>} nodes. Only entities whose EML attribute names map to
#' both a latitude and longitude column are downloaded. Namespaces are stripped
#' before XPath queries to handle both EML 2.1 and 2.2.
#'
#' \strong{Column mapping:} Raw column names are matched case-insensitively
#' against the \code{pattern} column using first-match-wins regex. Unmapped
#' columns are retained at the end of the tibble. Use \code{extra_dwc_map}
#' to handle non-standard names without modifying package internals.
#'
#' \strong{Date standardization:} Existing \code{eventDate} columns are
#' normalized to ISO 8601 (\code{YYYY-MM-DD}). If absent but
#' \code{year}/\code{month}/\code{day} are present, \code{eventDate} is
#' constructed from them.
#'
#' \strong{Cross-source deduplication:} this function does not dedupe against
#' GBIF itself. If you combine this output with GBIF occurrences (e.g. via
#' \code{\link{get_gbif_occurrences}}), pass both to
#' \code{\link{stack_occurrences}}, whose
#' \code{collapse_duplicate_occasions} (default \code{TRUE}) collapses
#' records describing the same species x date x location detection occasion
#' across sources -- see that function's Details for the full rationale.
#'
#' @seealso \code{\link{search_dataone}}, \code{\link{fetch_dataone_eml}},
#'   \code{\link{stack_occurrences}}
#'
#' @importFrom httr2 request req_timeout req_perform resp_body_string
#' @importFrom xml2 read_xml xml_ns_strip xml_find_all xml_find_first xml_text
#' @importFrom dplyr mutate rename select filter bind_rows any_of all_of n_distinct left_join
#' @importFrom stats setNames
#' @importFrom tibble as_tibble
#' @importFrom cli cli_progress_bar cli_progress_update cli_progress_done
#' @importFrom stringr str_to_lower str_trim str_pad str_count
#' @importFrom readr read_delim
#' @export
#'
#' @examples
#' \dontrun{
#' bbox <- list(west = -121.0, east = -118.5, south = 33.5, north = 35.0)
#' # search_dataone() has no 'scope' argument -- narrow by dataset scope via
#' # build_geo_prompt(scope_lookup = ...) instead, or filter candidates$scope
#' # yourself after the call.
#' candidates <- search_dataone(bbox)
#'
#' # Single dataset smoke test against a known-good, real, moderate-size
#' # dataset (edi.885.1, ~50k rows) -- fetching EVERY candidate returned by
#' # search_dataone() above can take a very long time (a real run against the
#' # full unrestricted candidate list ran over 20 minutes without finishing);
#' # narrow 'candidates' first, or supply specific dataset_ids as here.
#' occ <- fetch_dataone_occurrences("edi.885.1", bbox)
#'
#' # Fix a non-standard column name
#' extra <- data.frame(
#'   pattern = "spp_name",
#'   dwc_term = "scientificName",
#'   stringsAsFactors = FALSE
#' )
#' occ <- fetch_dataone_occurrences(candidates$id[1], bbox,
#'   extra_dwc_map = extra
#' )
#' }
fetch_dataone_occurrences <- function(dataset_ids,
                                      bbox,
                                      extra_dwc_map = NULL,
                                      timeout = 120L,
                                      site_lookup = NULL,
                                      odm_variable = "DENSITY",
                                      verbose = TRUE,
                                      relational = FALSE,
                                      join_map = NULL,
                                      observation_entities = NULL,
                                      cache_dir = NULL,
                                      keep_person_fields = FALSE) {
  # -- Input validation -------------------------------------------------------
  .check_keep_person_fields(keep_person_fields, "fetch_dataone_occurrences")
  if (!is.character(dataset_ids) || length(dataset_ids) == 0L) {
    stop(
      "fetch_dataone_occurrences: 'dataset_ids' must be a non-empty ",
      "character vector."
    )
  }
  # Coerce c(west, east, south, north) vector to named list
  if (is.numeric(bbox) && length(bbox) == 4L && is.null(names(bbox))) {
    bbox <- list(
      west = bbox[1], east = bbox[2],
      south = bbox[3], north = bbox[4]
    )
  }
  if (!is.list(bbox) ||
    !all(c("west", "east", "south", "north") %in% names(bbox))) {
    stop(
      "fetch_dataone_occurrences: 'bbox' must be a named list with ",
      "elements west, east, south, and north (decimal degrees)."
    )
  }
  if (!is.null(extra_dwc_map)) {
    if (!is.data.frame(extra_dwc_map) ||
      !all(c("pattern", "dwc_term") %in% names(extra_dwc_map))) {
      stop(
        "fetch_dataone_occurrences: 'extra_dwc_map' must be a data.frame ",
        "with columns 'pattern' and 'dwc_term'."
      )
    }
  }
  if (!is.null(site_lookup)) {
    if (!is.data.frame(site_lookup) ||
      !all(c("site_code", "decimalLatitude", "decimalLongitude") %in%
        names(site_lookup))) {
      stop(
        "fetch_dataone_occurrences: 'site_lookup' must be a data.frame ",
        "with columns 'site_code', 'decimalLatitude', and 'decimalLongitude'."
      )
    }
  }

  if (!is.logical(relational) || length(relational) != 1L || is.na(relational)) {
    stop("fetch_dataone_occurrences: 'relational' must be TRUE or FALSE.")
  }
  if (!relational && !(is.null(join_map) && is.null(observation_entities) && is.null(cache_dir))) {
    stop("fetch_dataone_occurrences: 'join_map', 'observation_entities' and 'cache_dir' apply only with relational = TRUE.")
  }
  if (!is.null(join_map) && (!is.list(join_map) || length(dataset_ids) != 1L)) {
    stop("fetch_dataone_occurrences: 'join_map' must be a list and needs exactly one dataset id.")
  }
  if (!is.null(observation_entities) && !is.character(observation_entities)) {
    stop("fetch_dataone_occurrences: 'observation_entities' must be a character vector of entity names.")
  }
  if (!is.null(cache_dir)) {
    if (!is.character(cache_dir) || length(cache_dir) != 1L) stop("fetch_dataone_occurrences: 'cache_dir' must be one path.")
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  }

  dwc_map <- if (!is.null(extra_dwc_map)) {
    rbind(extra_dwc_map, .default_dwc_map)
  } else {
    .default_dwc_map
  }

  pb <- cli::cli_progress_bar("Fetching DataONE datasets",
    total = length(dataset_ids)
  )
  skipped_rows <- list()   # cap-size: tables refused by the download cap, one row each
  results <- lapply(dataset_ids, function(id) {
    cli::cli_progress_update(id = pb)
    withCallingHandlers(tryCatch(
      if (relational) {
        .process_one_relational(id, bbox, dwc_map, verbose, timeout = timeout, join_map = join_map,
                                observation_entities = observation_entities, cache_dir = cache_dir)
      } else {
        .process_one_dataset(id, bbox, dwc_map, verbose,
          timeout = timeout, site_lookup = site_lookup,
          odm_variable = odm_variable
        )
      },
      error = function(e) {
        message(sprintf(
          "fetch_dataone_occurrences: ERROR on %s -- %s",
          id, conditionMessage(e)
        ))
        NULL
      }
    ), taxaid_dataone_table_too_large = function(w) {
      skipped_rows[[length(skipped_rows) + 1L]] <<- data.frame(dataset_id = id, entity = w$entity %||% NA_character_,
        url = w$url %||% NA_character_, bytes = w$bytes %||% NA_real_, cap = w$cap %||% NA_real_, stringsAsFactors = FALSE)
    })
  })
  cli::cli_progress_done(id = pb)
  skipped_too_large <- .d1_skipped_frame(skipped_rows)
  if (nrow(skipped_too_large)) {   # cap-size: loud whatever `verbose` says, and before a possible NULL return
    message(sprintf("fetch_dataone_occurrences: %d table(s) SKIPPED as larger than the download cap: %s. See attr(, \"skipped_too_large\").",
                    nrow(skipped_too_large), paste(sprintf("%s / %s", skipped_too_large$dataset_id, skipped_too_large$entity), collapse = "; ")))
  }

  names(results) <- dataset_ids
  rel_reports <- if (relational) Filter(Negate(is.null), lapply(results, function(r) attr(r, "relational_report"))) else NULL
  results <- Filter(Negate(is.null), results)

  if (length(results) == 0L) {
    if (verbose) message("fetch_dataone_occurrences: no records returned.")
    return(invisible(NULL))
  }

  all_results <- dplyr::bind_rows(results)

  # -- Canonical DWC column order -----------------------------------------------
  # Shared with pdf_extract.R's .pdf_dwc_cols (same literal 20-column list --
  # deduplicated 2026-08 human review; referenced here rather than
  # hand-copied so the two pipelines' output column order can't silently
  # drift apart).
  dwc_cols <- .pdf_dwc_cols
  present_dwc <- intersect(dwc_cols, names(all_results))
  extra_cols <- setdiff(names(all_results), dwc_cols)
  all_results <- dplyr::select(
    all_results,
    dplyr::all_of(present_dwc),
    dplyr::all_of(extra_cols)
  )

  if (verbose) {
    message("\nfetch_dataone_occurrences: summary --------------------------")
    message(sprintf("  Total records      : %d", nrow(all_results)))
    message(sprintf(
      "  Datasets processed : %d",
      dplyr::n_distinct(all_results$datasetID, na.rm = TRUE)
    ))
    if ("scientificName" %in% names(all_results)) {
      message(sprintf(
        "  Unique taxa        : %d",
        dplyr::n_distinct(all_results$scientificName,
          na.rm = TRUE
        )
      ))
    }
  }

  # sec-fixes-2 item 5: person-name and free-text remarks columns left out, after every filter
  all_results <- .drop_person_fields(all_results, keep = keep_person_fields,
                                     what = if (verbose) "fetch_dataone_occurrences" else NULL)

  # S7: per dataset id, per observation table (keys, roles, unresolved codes, unlocated rows, empty events, id conflicts)
  if (relational) attr(all_results, "relational_report") <- rel_reports
  attr(all_results, "skipped_too_large") <- skipped_too_large
  all_results
}


# ==============================================================================
# Internal helpers
# ==============================================================================

#' Fetch and parse EML for a single PASTA dataset ID
#'
#' Fetches EML from the PASTA metadata endpoint (pasta.lternet.edu), then
#' parses entity names, data URLs, and attribute names. Returns a metadata
#' list, or NULL with a message on HTTP or parse failure.
#'
#' @noRd
.parse_eml_metadata <- function(dataset_id) {
  message("  Fetching EML: ", str_trunc_safe(dataset_id, 80))
  # S7 (Q1): the coordinating node first, for every id; PASTA only as a fallback for PASTA-form ids
  # (scope.identifier.revision). A DOI or uuid id used to be sent to a PASTA URL built from it.
  srcs <- c(cn = paste0(.D1_CN, "/object/", utils::URLencode(dataset_id, reserved = TRUE)))
  if (.is_pasta_id(dataset_id)) srcs <- c(srcs, pasta = .pasta_eml_url(dataset_id))
  body <- NULL; eml_source <- NA_character_
  for (k in names(srcs)) {
    r <- .d1_get(srcs[[k]], timeout = 30)
    if (!is.null(r) && identical(r$status, 200L) && nzchar(r$body)) { body <- r$body; eml_source <- k; break }
  }
  if (is.null(body)) {
    message("    HTTP error: EML not available from ", paste(names(srcs), collapse = " or "))
    return(NULL)
  }

  eml <- tryCatch(
    xml2::read_xml(body),
    error = function(e) {
      message("    XML parse error: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(eml)) {
    return(NULL)
  }

  # Strip namespaces so XPath works across EML 2.1.x and 2.2.x
  xml2::xml_ns_strip(eml)

  # -- Package-level metadata -----------------------------------------------
  title <- xml_text_safe(xml2::xml_find_first(eml, ".//dataset/title"))
  creator <- xml_text_safe(xml2::xml_find_first(
    eml, ".//creator/individualName/surName"
  ))
  pub_date <- xml_text_safe(xml2::xml_find_first(eml, ".//pubDate"))
  abstract <- xml_text_safe(xml2::xml_find_first(eml, ".//abstract//para[1]"))
  if (!is.na(abstract)) abstract <- str_trunc_safe(abstract, 200)

  # -- Data entities --------------------------------------------------------
  entity_nodes <- xml2::xml_find_all(eml, ".//dataTable | .//otherEntity")

  entities <- lapply(entity_nodes, function(node) {
    entity_name <- xml_text_safe(xml2::xml_find_first(node, ".//entityName"))
    obj_name <- xml_text_safe(xml2::xml_find_first(node, ".//objectName"))
    url_node <- xml2::xml_find_first(node, ".//online/url")
    data_url <- if (!inherits(url_node, "xml_missing") &&
      length(url_node) > 0L) {
      xml_text_safe(url_node)
    } else {
      NA_character_
    }

    # Iterate individual <attribute> nodes to get one row per attribute
    attr_nodes <- xml2::xml_find_all(node, ".//attribute")
    if (length(attr_nodes) > 0L) {
      attrs <- do.call(rbind, lapply(attr_nodes, function(a) {
        data.frame(
          stringsAsFactors = FALSE,
          attributeName = xml_text_safe(
            xml2::xml_find_first(a, ".//attributeName")
          ),
          attributeDefinition = xml_text_safe(
            xml2::xml_find_first(a, ".//attributeDefinition")
          ),
          storageType = xml_text_safe(
            xml2::xml_find_first(a, ".//storageType")
          )
        )
      }))
    } else {
      attrs <- data.frame(
        stringsAsFactors    = FALSE,
        attributeName       = character(0),
        attributeDefinition = character(0),
        storageType         = character(0)
      )
    }

    list(
      entity_name = entity_name,
      obj_name    = obj_name,
      data_url    = data_url,
      attributes  = attrs
    )
  })

  # -- Geographic coverage -> fixed-site lookup ------------------------------
  # Extracts named point sites for datasets where coordinates are in EML
  # metadata rather than in data columns (e.g. single-site or multi-site
  # LTER datasets with a site_code column in the data).
  sites <- .extract_eml_sites(eml)

  list(
    id       = dataset_id,
    title    = title,
    creator  = creator,
    pub_date = pub_date,
    abstract = abstract,
    entities = entities,
    eml_source = eml_source,
    sites    = sites
  )
}


#' Map raw column names to Darwin Core terms
#'
#' Returns a named character vector: names = raw column names,
#' values = DWC term or NA_character_. First pattern match wins.
#'
#' @noRd
.map_columns_to_dwc <- function(col_names, dwc_map) {
  col_lower <- stringr::str_to_lower(col_names)
  mapping <- stats::setNames(rep(NA_character_, length(col_names)), col_names)

  for (i in seq_len(nrow(dwc_map))) {
    unmatched <- is.na(mapping)
    if (!any(unmatched)) break
    hits <- grepl(dwc_map$pattern[i], col_lower[unmatched],
      ignore.case = TRUE, perl = TRUE
    )
    mapping[unmatched][hits] <- dwc_map$dwc_term[i]
  }

  mapping
}


#' Print column mapping summary (debug aid)
#'
#' @noRd
.report_dwc_mapping <- function(col_names, mapping, entity_name = "") {
  message(
    "  Column mapping",
    if (nzchar(entity_name)) paste0(" [", entity_name, "]")
  )
  df <- data.frame(
    raw = col_names, dwc = mapping,
    stringsAsFactors = FALSE
  )
  mapped <- df[!is.na(df$dwc), ]
  unmapped <- df[is.na(df$dwc), ]
  if (nrow(mapped) > 0L) {
    message(sprintf(
      "    Mapped (%d): %s", nrow(mapped),
      paste(paste0(mapped$raw, "->", mapped$dwc), collapse = ", ")
    ))
  }
  if (nrow(unmapped) > 0L) {
    message(sprintf(
      "    Unmapped (%d): %s", nrow(unmapped),
      paste(unmapped$raw, collapse = ", ")
    ))
  }
}


#' Trusted PASTA/EDI hosts for data-entity downloads
#'
#' \code{data_url} values are read from third-party-authored EML metadata
#' (\code{.standardize_dataone_metadata()}), not generated by this package --
#' an EML record's \code{<online><url>} entry can in principle point anywhere.
#' Verified directly against a real PASTA record (edi.1290.9) that every
#' \code{dataTable}/\code{otherEntity} download URL (\code{function="download"})
#' resolves to \code{pasta.lternet.edu}; \code{pasta.edirepository.org} is
#' EDI's own alternate system host for the same infrastructure. Restricting
#' requests to these hosts closes the SSRF surface (a malicious/malformed
#' \code{data_url} pointing at an internal address) without breaking any
#' legitimate PASTA download.
#'
#' @noRd
.pasta_trusted_hosts <- c("pasta.lternet.edu", "pasta.edirepository.org")

#' Check whether a URL's scheme+host is a trusted PASTA/EDI download host
#' @noRd
.is_trusted_pasta_url <- function(url) {
  parsed <- tryCatch(httr2::url_parse(url), error = function(e) NULL)
  if (is.null(parsed) || is.null(parsed$scheme) || is.null(parsed$hostname)) {
    return(FALSE)
  }
  identical(parsed$scheme, "https") &&
    tolower(parsed$hostname) %in% .pasta_trusted_hosts
}

#' Download a data table from an entity URL
#'
#' Detects CSV vs TSV from first-line delimiter counts.
#' Returns NULL with a message on HTTP or parse failure. Refuses to request
#' any \code{data_url} whose host is not a trusted PASTA/EDI host (see
#' \code{.is_trusted_pasta_url()}) -- \code{data_url} comes from third-party
#' EML metadata, not this package, and is not a safe target for an
#' unrestricted HTTP request.
#'
#' @noRd
.download_data_table <- function(data_url, timeout = 120L, col_types = NULL, entity = NA_character_) {
  if (is.na(data_url) || !nzchar(data_url)) {
    return(NULL)
  }
  # S7 (Q1): a CN resolve URL is followed to its locations (member nodes first, the CN last); every URL requested must be
  # https on a trusted host (PASTA, the CN, or a node in the CN registry)
  cands <- .d1_data_urls(data_url)
  cands <- cands[vapply(cands, .is_trusted_d1_url, logical(1))]
  if (!length(cands)) {
    message("    Skipping: data_url host is not a trusted DataONE/PASTA host (", str_trunc_safe(data_url, 80), ").")
    return(NULL)
  }
  raw_text <- NULL
  refusal <- NULL   # cap-size: the last download-cap refusal among the candidates
  for (u in cands) {
    message("    Downloading: ", str_trunc_safe(u, 80))
    r <- withCallingHandlers(.d1_get(u, timeout = timeout), taxaid_d1_cap_refusal = function(c) refusal <<- c)
    if (!is.null(r) && identical(r$status, 200L) && nzchar(r$body)) { raw_text <- r$body; break }
    message("    Not available there (", if (is.null(r)) "request failed" else paste("HTTP", r$status), ").")
  }
  if (is.null(raw_text)) {
    if (!is.null(refusal)) .d1_warn_too_large(entity, data_url, refusal$bytes, refusal$cap)
    return(NULL)
  }
  if (length(raw_text) != 1L || is.na(raw_text)) {   # S7 encoding fix: any route that still yields NA is named, never parsed
    message("    Skipping: the response body could not be decoded (", str_trunc_safe(data_url, 80), ").")
    return(NULL)
  }
  first_line <- strsplit(raw_text, "\n")[[1L]][1L]
  if (is.na(first_line) || !nzchar(stringr::str_trim(first_line))) {
    message("    Could not read first line -- file may be binary. Skipping.")
    return(NULL)
  }
  n_tab <- stringr::str_count(first_line, "\t")
  n_comma <- stringr::str_count(first_line, ",")
  delim <- if (isTRUE(n_tab > n_comma)) "\t" else ","

  tryCatch(
    # I(): the body is DATA; readr reads a bare string with no newline as a file PATH (1.0 security hardening, fix 3)
    readr::read_delim(I(raw_text),
      delim = delim, col_types = col_types,
      show_col_types = FALSE, name_repair = "minimal"
    ),
    error = function(e) {
      message("    Parse error: ", conditionMessage(e))
      NULL
    }
  )
}


#' Rename and type-coerce a raw data table to Darwin Core
#'
#' col_mapping: names = raw column names, values = DWC terms (or NA).
#' tapply gives dwc_to_raw (names = DWC terms, values = raw names).
#' dplyr::rename(any_of(dwc_to_raw)) renames old_name -> new_name correctly.
#'
#' @noRd
.standardize_to_dwc <- function(raw_df, col_mapping, dataset_meta) {
  mapped_cols <- col_mapping[!is.na(col_mapping)]
  dwc_to_raw <- tapply(names(mapped_cols), mapped_cols, function(x) x[1L])

  std_df <- raw_df |>
    dplyr::rename(dplyr::any_of(dwc_to_raw))

  # Construct scientificName from genus + specificEpithet when absent.
  # Handles datasets (e.g. SONGS UCSB) that split the name into two columns
  # rather than providing a single scientificName field.
  if (!"scientificName" %in% names(std_df)) {
    has_genus <- "genus" %in% names(std_df)
    has_epithet <- "specificEpithet" %in% names(std_df)
    if (has_genus && has_epithet) {
      g <- ifelse(is.na(std_df$genus), "", std_df$genus)
      e <- ifelse(is.na(std_df$specificEpithet), "", std_df$specificEpithet)
      sn <- trimws(paste(g, e))
      std_df$scientificName <- ifelse(nzchar(sn), sn, NA_character_)
    } else if (has_genus) {
      std_df$scientificName <- std_df$genus
    }
  }

  # Coordinate coercion
  if ("decimalLatitude" %in% names(std_df)) {
    std_df$decimalLatitude <- suppressWarnings(as.numeric(std_df$decimalLatitude))
  }
  if ("decimalLongitude" %in% names(std_df)) {
    std_df$decimalLongitude <- suppressWarnings(as.numeric(std_df$decimalLongitude))
  }

  # Date standardization (no lubridate)
  if (!"eventDate" %in% names(std_df)) {
    has_ymd <- all(c("year", "month", "day") %in% names(std_df))
    has_ym <- all(c("year", "month") %in% names(std_df))
    if (has_ymd) {
      std_df$eventDate <- as.character(suppressWarnings(
        as.Date(paste(as.integer(std_df$year),
          as.integer(std_df$month),
          as.integer(std_df$day),
          sep = "-"
        ))
      ))
    } else if (has_ym) {
      std_df$eventDate <- paste0(
        std_df$year, "-",
        stringr::str_pad(as.character(std_df$month), 2, pad = "0")
      )
    }
  } else {
    std_df$eventDate <- .try_parse_date(std_df$eventDate)
  }

  # Required DWC fields
  if (!"basisOfRecord" %in% names(std_df)) {
    std_df$basisOfRecord <- "HumanObservation"
  }
  std_df$datasetName <- dataset_meta$title
  std_df$datasetID <- dataset_meta$id
  std_df$institutionCode <- dataset_meta$creator

  # Construct bibliographic citation from EML metadata
  cite_parts <- c(dataset_meta$creator, dataset_meta$pub_date, dataset_meta$title)
  cite_parts <- cite_parts[!is.na(cite_parts) & nzchar(cite_parts)]
  std_df$bibliographicCitation <- if (length(cite_parts) > 0L) {
    paste(cite_parts, collapse = ". ")
  } else {
    NA_character_
  }

  if (!"occurrenceID" %in% names(std_df)) {
    std_df$occurrenceID <- paste0(
      dataset_meta$id, "_row",
      seq_len(nrow(std_df))
    )
  }

  # Coerce unmapped extra columns to character to prevent type-conflict errors
  # in dplyr::bind_rows() when the same raw column name appears in multiple
  # datasets with different storage types (e.g. id <character> vs id <double>).
  dwc_canonical <- c(
    "occurrenceID", "datasetID", "datasetName", "institutionCode",
    "basisOfRecord", "eventDate", "year", "month", "day",
    "decimalLatitude", "decimalLongitude", "coordinateUncertaintyInMeters",
    "scientificName", "genus", "family", "specificEpithet", "vernacularName",
    "individualCount", "recordedBy", "locality", "habitat"
  )
  extra_cols <- setdiff(names(std_df), dwc_canonical)
  for (col in extra_cols) {
    std_df[[col]] <- as.character(std_df[[col]])
  }

  std_df
}


#' Parse dates from a character vector, trying common formats in order
#'
#' Falls back to the original string for any element that cannot be parsed.
#'
#' @noRd
.try_parse_date <- function(x) {
  formats <- c(
    "%Y-%m-%d", "%Y/%m/%d", "%m/%d/%Y", "%d-%m-%Y",
    "%d/%m/%Y", "%Y%m%d", "%Y"
  )
  result <- rep(NA_character_, length(x))

  for (fmt in formats) {
    unparsed <- is.na(result)
    if (!any(unparsed)) break
    parsed <- suppressWarnings(as.Date(x[unparsed], format = fmt))
    filled <- !is.na(parsed)
    result[which(unparsed)[filled]] <- as.character(parsed[filled])
  }

  still_na <- is.na(result)
  result[still_na] <- as.character(x[still_na])
  result
}


#' Filter a data frame to records within the bounding box
#'
#' @noRd
.filter_to_bbox_df <- function(df, bbox) {
  if (!all(c("decimalLatitude", "decimalLongitude") %in% names(df))) {
    message("    WARNING: missing coordinate columns; cannot apply bbox filter.")
    return(df)
  }
  n_before <- nrow(df)
  out <- dplyr::filter(
    df,
    !is.na(.data$decimalLatitude),
    !is.na(.data$decimalLongitude),
    .data$decimalLatitude >= bbox$south,
    .data$decimalLatitude <= bbox$north,
    .data$decimalLongitude >= bbox$west,
    .data$decimalLongitude <= bbox$east
  )
  message(sprintf("    Bbox filter: %d \u2192 %d records", n_before, nrow(out)))
  out
}


# -- EML fixed-site coordinate helpers -----------------------------------------

#' Extract named point sites from EML geographicCoverage nodes
#'
#' Parses every <geographicCoverage> block. Extracts the site code from the
#' description as the substring before the first ':' or whitespace. Returns a
#' data frame with columns site_code, decimalLatitude, decimalLongitude. Rows
#' where coordinates are NA or where W != E (i.e. true bounding boxes rather
#' than points) are dropped -- only point sites are returned.
#'
#' @noRd
.extract_eml_sites <- function(eml) {
  gc_nodes <- xml2::xml_find_all(eml, ".//geographicCoverage")
  if (length(gc_nodes) == 0L) {
    return(data.frame(
      site_code = character(0),
      decimalLatitude = numeric(0),
      decimalLongitude = numeric(0),
      stringsAsFactors = FALSE
    ))
  }

  rows <- lapply(gc_nodes, function(g) {
    desc <- xml_text_safe(xml2::xml_find_first(g, ".//geographicDescription"))
    west <- suppressWarnings(as.numeric(xml_text_safe(
      xml2::xml_find_first(g, ".//westBoundingCoordinate")
    )))
    east <- suppressWarnings(as.numeric(xml_text_safe(
      xml2::xml_find_first(g, ".//eastBoundingCoordinate")
    )))
    south <- suppressWarnings(as.numeric(xml_text_safe(
      xml2::xml_find_first(g, ".//southBoundingCoordinate")
    )))
    north <- suppressWarnings(as.numeric(xml_text_safe(
      xml2::xml_find_first(g, ".//northBoundingCoordinate")
    )))

    # Only keep point sites (W == E and S == N) with valid coordinates
    if (is.na(west) || is.na(east) || is.na(south) || is.na(north)) {
      return(NULL)
    }
    if (!isTRUE(all.equal(west, east)) || !isTRUE(all.equal(south, north))) {
      return(NULL)
    }

    # Extract site code: everything before the first ':' or whitespace.
    # (?s) is required -- PCRE's "." does not match newlines by default, and
    # real EML geographicDescription text commonly embeds them (e.g. "ABUR:
    # Arroyo Burro Reef is located ...\r\n  near the mouth ..."), which
    # silently left `sub()` unmatched and returned the description
    # unchanged instead of just the leading code (2026-08 human review;
    # same documented footgun as this file's own Known R Footguns entry).
    code <- if (!is.na(desc) && nzchar(desc)) {
      trimws(sub("(?s)^([^:\\s]+)[:\\s].*$", "\\1", desc, perl = TRUE))
    } else {
      NA_character_
    }

    data.frame(
      site_code = code,
      decimalLatitude = south,
      decimalLongitude = west,
      stringsAsFactors = FALSE
    )
  })

  rows <- Filter(Negate(is.null), rows)
  if (length(rows) == 0L) {
    return(data.frame(
      site_code = character(0),
      decimalLatitude = numeric(0),
      decimalLongitude = numeric(0),
      stringsAsFactors = FALSE
    ))
  }
  result <- do.call(rbind, rows)
  result[!is.na(result$site_code) & nzchar(result$site_code), ]
}


#' Find the column in df whose values best overlap with a set of site codes
#'
#' Returns the name of the column with the highest overlap fraction, or
#' NULL if no column exceeds min_overlap_frac (default 0.5).
#'
#' @noRd
.find_site_code_column <- function(df, site_codes, min_overlap_frac = 0.5) {
  if (length(site_codes) == 0L || ncol(df) == 0L) {
    return(NULL)
  }
  site_codes_upper <- toupper(site_codes)

  best_col <- NULL
  best_frac <- min_overlap_frac

  for (col in names(df)) {
    vals <- toupper(as.character(df[[col]]))
    frac <- length(intersect(unique(vals), site_codes_upper)) /
      length(site_codes_upper)
    if (frac > best_frac) {
      best_frac <- frac
      best_col <- col
    }
  }
  best_col
}


# -- DwC Archive join helpers ---------------------------------------------------

#' Classify a DWC column mapping as complete / spatial_only / species_only / unknown
#'
#' Returns one of: "complete" (has coords + species), "spatial_only" (coords only),
#' "species_only" (species only), "no_coords_no_species", or "unknown" (empty mapping).
#'
#' @noRd
.classify_entity <- function(mapping) {
  if (length(mapping) == 0L) {
    return("unknown")
  }
  has_lat <- any(mapping == "decimalLatitude", na.rm = TRUE)
  has_lon <- any(mapping == "decimalLongitude", na.rm = TRUE)
  has_species <- any(mapping %in% c("scientificName", "specificEpithet", "genus"),
    na.rm = TRUE
  )
  if (isTRUE(has_lat && has_lon && has_species)) {
    return("complete")
  }
  if (isTRUE(has_lat && has_lon)) {
    return("spatial_only")
  }
  if (isTRUE(has_species)) {
    return("species_only")
  }
  "no_coords_no_species"
}


#' Attempt to join a spatial-only and a species-only entity data frame
#'
#' Builds a set of candidate join key pairs, then selects the best by the
#' cardinality of the spatial-side key (unique values / nrow). A high-cardinality
#' spatial key (close to 1.0) is the true primary key and avoids many-to-many
#' explosions caused by low-cardinality identifier columns (e.g. a dataset-level
#' eventID repeated across all rows).
#'
#' Candidate strategies:
#'   1. shared "id" column in both tables (id <-> id)
#'   2. spatial$id <-> species$eventID  (DwC Archive asymmetric standard)
#'   3. shared eventID column in both tables (eventID <-> eventID)
#'   4. any other shared event.*id-pattern column across both tables
#'
#' Only candidates with at least one overlapping value are kept.
#' Returns NULL with a message if no candidate survives.
#'
#' @noRd
.attempt_dwc_join <- function(spatial_df, species_df, verbose) {
  s_lower <- tolower(names(spatial_df))
  o_lower <- tolower(names(species_df))

  n_overlap <- function(a, b) {
    length(intersect(as.character(a), as.character(b)))
  }
  cardinality <- function(col) {
    length(unique(col)) / max(length(col), 1L)
  }

  candidates <- list()

  # Strategy 1: shared "id" column (both tables have a column literally named "id")
  if ("id" %in% s_lower && "id" %in% o_lower) {
    s_key <- names(spatial_df)[s_lower == "id"][1L]
    o_key <- names(species_df)[o_lower == "id"][1L]
    n <- n_overlap(spatial_df[[s_key]], species_df[[o_key]])
    if (n > 0L) {
      candidates[["shared_id"]] <- list(
        s_key = s_key, o_key = o_key, n = n,
        card = cardinality(spatial_df[[s_key]]),
        label = "shared id"
      )
    }
  }

  # Strategy 2: DwC Archive asymmetric -- spatial$id <-> species$eventID
  if ("id" %in% s_lower && "eventid" %in% o_lower) {
    s_key <- names(spatial_df)[s_lower == "id"][1L]
    o_key <- names(species_df)[o_lower == "eventid"][1L]
    n <- n_overlap(spatial_df[[s_key]], species_df[[o_key]])
    if (n > 0L) {
      candidates[["asymmetric"]] <- list(
        s_key = s_key, o_key = o_key, n = n,
        card = cardinality(spatial_df[[s_key]]),
        label = "event$id <-> occ$eventID"
      )
    }
  }

  # Strategy 3: shared eventID column
  if ("eventid" %in% s_lower && "eventid" %in% o_lower) {
    s_key <- names(spatial_df)[s_lower == "eventid"][1L]
    o_key <- names(species_df)[o_lower == "eventid"][1L]
    n <- n_overlap(spatial_df[[s_key]], species_df[[o_key]])
    if (n > 0L) {
      candidates[["shared_eventid"]] <- list(
        s_key = s_key, o_key = o_key, n = n,
        card = cardinality(spatial_df[[s_key]]),
        label = "shared eventID"
      )
    }
  }

  # Strategy 4: any other shared event.*id-pattern column
  s_eid <- names(spatial_df)[grepl("event.?id", s_lower, perl = TRUE)]
  o_eid <- names(species_df)[grepl("event.?id", o_lower, perl = TRUE)]
  for (k in intersect(tolower(s_eid), tolower(o_eid))) {
    if (k %in% c("id", "eventid")) next
    s_key <- names(spatial_df)[s_lower == k][1L]
    o_key <- names(species_df)[o_lower == k][1L]
    n <- n_overlap(spatial_df[[s_key]], species_df[[o_key]])
    if (n > 0L) {
      candidates[[paste0("shared_", k)]] <- list(
        s_key = s_key, o_key = o_key, n = n,
        card = cardinality(spatial_df[[s_key]]),
        label = paste0("shared ", k)
      )
    }
  }

  if (length(candidates) == 0L) {
    if (verbose) message("    DwC join: no key with overlapping values found \u2014 skipping.")
    return(NULL)
  }

  # Select candidate whose spatial-side key has highest cardinality.
  # High cardinality (close to 1.0) = true primary key = avoids row explosion.
  best <- candidates[[which.max(vapply(candidates, `[[`, 0, "card"))]]

  if (verbose) {
    message(sprintf(
      "    DwC join (%s): %s <-> %s  [%d overlapping values, spatial cardinality %.2f]",
      best$label, best$s_key, best$o_key, best$n, best$card
    ))
  }
  .do_entity_join(spatial_df, species_df, best$s_key, best$o_key, verbose)
}


#' Execute the actual join, resolving column name conflicts
#'
#' Drops columns from species_df that already exist in spatial_df (except
#' the join key), then performs a left_join expanding events to occurrences.
#'
#' @noRd
.do_entity_join <- function(spatial_df, species_df, s_key, o_key, verbose) {
  # Drop columns from species_df that already exist in spatial_df,
  # except the join keys themselves (both s_key and o_key must be protected).
  overlap <- setdiff(
    intersect(tolower(names(spatial_df)), tolower(names(species_df))),
    c(tolower(s_key), tolower(o_key))
  )
  species_df <- species_df[, !tolower(names(species_df)) %in% overlap, drop = FALSE]

  merged <- tryCatch(
    {
      spatial_df[[s_key]] <- as.character(spatial_df[[s_key]])
      species_df[[o_key]] <- as.character(species_df[[o_key]])
      dplyr::left_join(spatial_df, species_df,
        by = stats::setNames(o_key, s_key)
      )
    },
    error = function(e) {
      message("    Join error: ", conditionMessage(e))
      NULL
    }
  )
  if (!is.null(merged) && verbose) {
    message(sprintf(
      "    Join result: %d rows \u00d7 %d cols",
      nrow(merged), ncol(merged)
    ))
  }
  merged
}


#' Standardize, bbox-filter, and return a tibble for one entity data frame
#'
#' Shared by both self-contained complete entities and DwC Archive join results.
#'
#' @noRd
.finalize_entity <- function(raw_df, mapping, meta, bbox, verbose) {
  std <- tryCatch(
    .standardize_to_dwc(raw_df, mapping, meta),
    error = function(e) {
      message("    Standardization error: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(std)) {
    return(NULL)
  }

  std <- .filter_to_bbox_df(std, bbox)
  if (nrow(std) == 0L) {
    if (verbose) message("    No records within bbox \u2014 skipping entity.")
    return(NULL)
  }

  tibble::as_tibble(std)
}


#' Full pipeline for a single PASTA dataset ID
#'
#' Returns a standardized tibble or NULL if no usable entities were found.
#' Automatically detects Darwin Core Archive structure (separate event and
#' occurrence tables joined on event$id <-> occurrence$eventID) and handles
#' it transparently alongside non-DwC datasets.
#'
#' @noRd
.process_one_dataset <- function(dataset_id, bbox, dwc_map,
                                 verbose, timeout = 120L,
                                 site_lookup = NULL, odm_variable = "DENSITY") {
  if (verbose) message(sprintf("\nProcessing: %s", str_trunc_safe(dataset_id, 70)))

  meta <- .parse_eml_metadata(dataset_id)
  if (is.null(meta)) {
    return(NULL)
  }

  if (verbose) {
    message(sprintf("  Title   : %s", str_trunc_safe(meta$title %||% "(none)", 70)))
    message(sprintf("  Creator : %s", str_trunc_safe(meta$creator %||% "(none)", 50)))
    message(sprintf("  Entities: %d", length(meta$entities)))
  }

  # -- Pass 1: classify every entity from EML attribute names -----------------
  # No downloads yet -- just read the attribute list already in `meta`.
  entity_info <- lapply(meta$entities, function(entity) {
    ename <- entity$entity_name %||% "(unnamed)"
    col_names <- entity$attributes$attributeName
    if (length(col_names) == 0L || all(is.na(col_names))) col_names <- character(0)
    mapping <- if (length(col_names) > 0L) {
      .map_columns_to_dwc(col_names, dwc_map)
    } else {
      character(0)
    }
    list(
      entity   = entity,
      ename    = ename,
      mapping  = mapping,
      category = .classify_entity(mapping),
      raw      = NULL
    )
  })

  # -- Pass 2: download and (re)classify --------------------------------------
  # complete     -> self-contained; process normally in Pass 3
  # spatial_only -> coordinates but no species; hold for DwC join in Pass 4
  # species_only -> species but no coordinates; hold for DwC join in Pass 4
  # unknown      -> no EML attributes; download and classify from file headers
  # no_coords_no_species -> nothing useful; skip without downloading
  download_cats <- c("complete", "spatial_only", "species_only", "unknown")

  for (i in seq_along(entity_info)) {
    ei <- entity_info[[i]]

    if (!ei$category %in% download_cats) {
      if (verbose) {
        message(sprintf("\n  Entity: %s", str_trunc_safe(ei$ename, 60)))
        if (length(ei$mapping) > 0L) {
          .report_dwc_mapping(names(ei$mapping), ei$mapping, ei$ename)
        }
        message("    No lat/lon or species in EML \u2014 skipping.")
      }
      next
    }

    if (is.na(ei$entity$data_url)) {
      if (verbose) {
        message(sprintf(
          "\n  Entity: %s\n    No data URL \u2014 skipping.",
          str_trunc_safe(ei$ename, 60)
        ))
      }
      entity_info[[i]]$category <- "skip"
      next
    }

    if (verbose) message(sprintf("\n  Entity: %s", str_trunc_safe(ei$ename, 60)))

    # Print EML-derived mapping before downloading (if we have one)
    if (length(ei$mapping) > 0L) {
      if (verbose) .report_dwc_mapping(names(ei$mapping), ei$mapping, ei$ename)
    } else {
      if (verbose) message("    No attribute names in EML \u2014 will map from file header.")
    }

    too_large <- FALSE
    raw <- withCallingHandlers(.download_data_table(ei$entity$data_url, timeout = timeout, entity = ei$ename),
                               taxaid_dataone_table_too_large = function(w) too_large <<- TRUE)
    if (is.null(raw) || nrow(raw) == 0L) {
      # cap-size: the reason is named whatever `verbose` says
      message(sprintf("    %s: no data (%s) -- skipping.", str_trunc_safe(ei$ename, 60),
                      if (too_large) "larger than the download cap" else if (is.null(raw)) "not downloaded or not readable" else "0 rows"))
      entity_info[[i]]$category <- "skip"
      next
    }
    if (verbose) {
      message(sprintf("    Downloaded: %d rows \u00d7 %d cols", nrow(raw), ncol(raw)))
    }

    # Reclassify "unknown" entities once we have real column names
    if (ei$category == "unknown") {
      mapping <- .map_columns_to_dwc(names(raw), dwc_map)
      if (verbose) .report_dwc_mapping(names(raw), mapping, ei$ename)
      entity_info[[i]]$mapping <- mapping
      entity_info[[i]]$category <- .classify_entity(mapping)
    }

    entity_info[[i]]$raw <- raw
  }

  # -- Pass 3: process self-contained (complete) entities ---------------------
  entity_results <- list()

  for (ei in entity_info) {
    if (!isTRUE(ei$category == "complete") || is.null(ei$raw)) next
    result <- .finalize_entity(ei$raw, ei$mapping, meta, bbox, verbose)
    if (!is.null(result)) entity_results[[ei$ename]] <- result
  }

  # -- Pass 4: DwC Archive join ------------------------------------------------
  # Triggered only when the dataset has separate spatial-only and species-only
  # entities. All spatial x species pairs are tried; each successful join that
  # survives bbox filtering is kept.
  spatial_eis <- Filter(
    function(ei) isTRUE(ei$category == "spatial_only") && !is.null(ei$raw),
    entity_info
  )
  species_eis <- Filter(
    function(ei) isTRUE(ei$category == "species_only") && !is.null(ei$raw),
    entity_info
  )

  if (length(spatial_eis) > 0L && length(species_eis) > 0L) {
    if (verbose) {
      message(sprintf(
        "\n  DwC Archive detected: %d spatial + %d species entities \u2014 attempting join.",
        length(spatial_eis), length(species_eis)
      ))
    }
    for (sei in spatial_eis) {
      for (oei in species_eis) {
        merged <- .attempt_dwc_join(sei$raw, oei$raw, verbose)
        if (is.null(merged)) next
        merged_mapping <- .map_columns_to_dwc(names(merged), dwc_map)
        result <- .finalize_entity(
          merged, merged_mapping, meta,
          bbox, verbose
        )
        if (!is.null(result)) {
          jname <- paste0(sei$ename, " + ", oei$ename)
          entity_results[[jname]] <- result
        }
      }
    }
  }

  # -- Pass 5: EML coordinate injection ---------------------------------------
  # For species_only entities not already handled by Pass 4 (no spatial entity
  # to join with), try to inject coordinates from EML geographicCoverage or
  # from a user-supplied site_lookup table.
  # Handles two sub-cases:
  #   A. Single point site -> attach that lat/lon to every row.
  #   B. Multi-site with site code column -> join site lookup onto data.
  #
  # already_covered uses grepl so that join results stored as "event + occurrence"
  # correctly block the "occurrence" entity from re-running in Pass 5.
  # ODM table names (taxon, location, observation, taxon_ancillary, etc.) are
  # excluded -- they are handled by Pass 6 and should never receive site injection.
  odm_entity_patterns <- c(
    "^observation$", "^location$", "^taxon$",
    "observation_ancillary", "taxon_ancillary",
    "dataset_summary", "variable_mapping"
  )
  is_odm_entity <- function(ename) {
    any(grepl(paste(odm_entity_patterns, collapse = "|"),
      tolower(trimws(ename)),
      perl = TRUE
    ))
  }

  already_covered <- names(entity_results) %||% character(0)
  unmatched_species <- Filter(
    function(ei) {
      isTRUE(ei$category == "species_only") &&
        !is.null(ei$raw) &&
        !is_odm_entity(ei$ename) &&
        !any(vapply(
          already_covered,
          function(k) grepl(ei$ename, k, fixed = TRUE),
          logical(1L)
        ))
    },
    entity_info
  )

  # Resolve site table: user-supplied lookup takes priority over EML sites.
  # For EML sites, average coordinates for duplicate site codes (multiple depth
  # stations sharing a site name each become one centroid coordinate).
  sites_table <- if (!is.null(site_lookup)) {
    site_lookup
  } else if (nrow(meta$sites) > 0L) {
    codes <- unique(meta$sites$site_code)
    if (anyDuplicated(meta$sites$site_code)) {
      dup_codes <- unique(meta$sites$site_code[duplicated(meta$sites$site_code)])
      if (verbose) {
        message(sprintf(
          "\n  EML site dedup: averaging coordinates for %d site code(s) with multiple entries: %s",
          length(dup_codes), paste(dup_codes, collapse = ", ")
        ))
      }
      # Average lat/lon per site_code using base R (no dplyr dependency here)
      avg_df <- do.call(rbind, lapply(codes, function(code) {
        rows <- meta$sites[meta$sites$site_code == code, ]
        data.frame(
          site_code        = code,
          decimalLatitude  = mean(rows$decimalLatitude, na.rm = TRUE),
          decimalLongitude = mean(rows$decimalLongitude, na.rm = TRUE),
          stringsAsFactors = FALSE
        )
      }))
      avg_df
    } else {
      meta$sites
    }
  } else {
    NULL
  }

  if (length(unmatched_species) > 0L && !is.null(sites_table)) {
    if (verbose) {
      message(sprintf(
        "\n  EML site injection: %d site(s), %d unmatched species-only entity/entities.",
        nrow(sites_table), length(unmatched_species)
      ))
    }

    for (ei in unmatched_species) {
      if (verbose) message(sprintf("\n  Entity: %s", str_trunc_safe(ei$ename, 60)))

      injected <- if (nrow(sites_table) == 1L) {
        # Case A: single site -- attach coords to all rows
        if (verbose) {
          message(sprintf(
            "    EML single-site injection: lat=%.4f lon=%.4f",
            sites_table$decimalLatitude[1L],
            sites_table$decimalLongitude[1L]
          ))
        }
        ei$raw$decimalLatitude <- sites_table$decimalLatitude[1L]
        ei$raw$decimalLongitude <- sites_table$decimalLongitude[1L]
        ei$raw
      } else {
        # Case B: multi-site -- find site code column and join
        site_col <- .find_site_code_column(ei$raw, sites_table$site_code)
        if (is.null(site_col)) {
          if (verbose) {
            # Identify the best candidate character column to show as an example
            char_cols <- names(ei$raw)[
              vapply(ei$raw, function(x) is.character(x) || is.factor(x), logical(1L))
            ]
            eml_codes_str <- paste(
              head(unique(sites_table$site_code), 6),
              collapse = ", "
            )
            data_example <- if (length(char_cols) > 0L) {
              sample_vals <- head(unique(as.character(ei$raw[[char_cols[1L]]])), 5)
              sprintf(
                "column '%s' contains: %s",
                char_cols[1L], paste(sample_vals, collapse = ", ")
              )
            } else {
              "(no character columns found in data)"
            }
            message(sprintf(
              paste(
                "    WARNING: site code matching failed for entity '%s'.",
                "    Site table has %d site(s) with codes: %s",
                "    Best candidate %s",
                "    These do not overlap well enough for automatic joining (threshold 50%%).",
                "    To fix this, supply a site_lookup data.frame to fetch_dataone_occurrences():",
                "      site_lookup = data.frame(",
                "        site_code        = c(\"SiteA\", \"SiteB\", ...),",
                "        decimalLatitude  = c(...),",
                "        decimalLongitude = c(...)",
                "      )",
                "    Use the site labels as they appear in the DATA (not the EML).",
                "    Alternatively, download the data manually and join coordinates yourself.",
                sep = "\n    "
              ),
              str_trunc_safe(ei$ename, 40),
              nrow(sites_table),
              eml_codes_str,
              data_example
            ))
          }
          next
        }
        if (verbose) {
          message(sprintf(
            "    EML multi-site injection: joining on '%s' (%d sites)",
            site_col, nrow(sites_table)
          ))
        }
        lookup <- sites_table
        lookup$site_code <- toupper(lookup$site_code)
        df_join <- ei$raw
        df_join[[site_col]] <- toupper(as.character(df_join[[site_col]]))
        dplyr::left_join(df_join, lookup,
          by = stats::setNames("site_code", site_col)
        )
      }

      if (is.null(injected)) next
      inj_mapping <- .map_columns_to_dwc(names(injected), dwc_map)
      result <- .finalize_entity(
        injected, inj_mapping, meta,
        bbox, verbose
      )
      if (!is.null(result)) entity_results[[ei$ename]] <- result
    }
  }

  # -- Pass 6: LTER Observation Data Model (ODM) join -------------------------
  # Triggered when the dataset has separate observation, location, and taxon
  # entities following the ecocomDP / ODM schema. Recognised by entity names
  # containing "observation", "location", and "taxon" (case-insensitive).
  # The observation table carries location_id and taxon_id foreign keys;
  # coordinates come from the location table and names from the taxon table.
  # Filtered to a single variable_name (default "DENSITY") to produce one row
  # per taxon x location x date.
  if (length(entity_results) == 0L) {
    odm_result <- .attempt_odm_join(entity_info, dwc_map, meta,
      bbox, verbose,
      odm_variable = odm_variable
    )
    if (!is.null(odm_result)) entity_results[["ODM"]] <- odm_result
  }

  if (length(entity_results) == 0L) {
    return(NULL)
  }
  dplyr::bind_rows(entity_results)
}


# -- ODM join helper ------------------------------------------------------------

#' Attempt to join LTER Observation Data Model tables into a DwC-compatible frame
#'
#' Looks for entity names matching "observation", "location", and "taxon"
#' (case-insensitive substring match). Downloads each if not already in
#' entity_info$raw. Joins observation -> location on location_id and
#' observation -> taxon on taxon_id (both coerced to character). Filters to
#' odm_variable (default "DENSITY") for a single numeric measure per row.
#' Renames columns to DwC equivalents and passes through .finalize_entity().
#'
#' Returns NULL with a message if any required table is missing or the join
#' produces no rows within the bbox.
#'
#' @noRd
.attempt_odm_join <- function(entity_info, dwc_map, meta,
                              bbox, verbose,
                              odm_variable = "DENSITY") {
  enames_lower <- tolower(vapply(entity_info, `[[`, "", "ename"))

  find_entity <- function(pattern) {
    idx <- grep(pattern, enames_lower, fixed = TRUE)
    if (length(idx) == 0L) {
      return(NULL)
    }
    # Prefer exact match over partial (e.g. "observation" over "observation_ancillary")
    exact <- which(enames_lower[idx] == pattern)
    if (length(exact) > 0L) idx[exact[1L]] else idx[1L]
  }

  obs_idx <- find_entity("observation")
  loc_idx <- find_entity("location")
  tax_idx <- find_entity("taxon")

  if (is.null(obs_idx) || is.null(loc_idx) || is.null(tax_idx)) {
    return(NULL)
  }

  # ---- helper: get raw data, downloading if needed --------------------------
  get_raw <- function(idx) {
    ei <- entity_info[[idx]]
    if (!is.null(ei$raw)) {
      return(ei$raw)
    }
    if (is.na(ei$entity$data_url)) {
      if (verbose) message(sprintf("    ODM: no data URL for '%s' -- skipping.", ei$ename))
      return(NULL)
    }
    if (verbose) message(sprintf("\n  ODM entity: %s", str_trunc_safe(ei$ename, 60)))
    too_large <- FALSE
    raw <- withCallingHandlers(.download_data_table(ei$entity$data_url, entity = ei$ename),
                               taxaid_dataone_table_too_large = function(w) too_large <<- TRUE)
    if (is.null(raw) || nrow(raw) == 0L) {
      message(sprintf("    ODM %s: no data (%s) -- skipping ODM join.", str_trunc_safe(ei$ename, 60),
                      if (too_large) "larger than the download cap" else if (is.null(raw)) "not downloaded or not readable" else "0 rows"))
      return(NULL)
    }
    if (verbose) message(sprintf("    Downloaded: %d rows x %d cols", nrow(raw), ncol(raw)))
    raw
  }

  obs_raw <- get_raw(obs_idx)
  loc_raw <- get_raw(loc_idx)
  tax_raw <- get_raw(tax_idx)

  if (is.null(obs_raw) || is.null(loc_raw) || is.null(tax_raw)) {
    return(NULL)
  }

  # ---- detect column names case-insensitively --------------------------------
  find_col <- function(df, pattern) {
    idx <- grep(pattern, tolower(names(df)), fixed = TRUE)
    if (length(idx) == 0L) NA_character_ else names(df)[idx[1L]]
  }

  obs_loc_col <- find_col(obs_raw, "location_id")
  obs_tax_col <- find_col(obs_raw, "taxon_id")
  obs_var_col <- find_col(obs_raw, "variable_name")
  obs_val_col <- find_col(obs_raw, "value")
  obs_date_col <- find_col(obs_raw, "datetime")
  loc_id_col <- find_col(loc_raw, "location_id")
  loc_lat_col <- find_col(loc_raw, "latitude")
  loc_lon_col <- find_col(loc_raw, "longitude")
  loc_name_col <- find_col(loc_raw, "location_name")
  tax_id_col <- find_col(tax_raw, "taxon_id")
  tax_name_col <- find_col(tax_raw, "taxon_name")

  required <- c(
    obs_loc_col, obs_tax_col, obs_var_col, obs_val_col,
    obs_date_col, loc_id_col, loc_lat_col, loc_lon_col,
    tax_id_col, tax_name_col
  )
  if (any(is.na(required))) {
    if (verbose) {
      message(sprintf(
        "    ODM join: required columns missing -- skipping.\n    Missing: %s",
        paste(
          c(
            "obs.location_id", "obs.taxon_id", "obs.variable_name",
            "obs.value", "obs.datetime", "loc.location_id",
            "loc.latitude", "loc.longitude",
            "tax.taxon_id", "tax.taxon_name"
          )[is.na(required)],
          collapse = ", "
        )
      ))
    }
    return(NULL)
  }

  # ---- filter location table to rows with coordinates -----------------------
  loc_coords <- loc_raw[
    !is.na(loc_raw[[loc_lat_col]]) & !is.na(loc_raw[[loc_lon_col]]),
  ]
  if (nrow(loc_coords) == 0L) {
    if (verbose) message("    ODM join: location table has no coordinate rows -- skipping.")
    return(NULL)
  }

  # ---- filter observation table to chosen variable --------------------------
  if (!is.null(obs_var_col) && !is.na(obs_var_col) &&
    odm_variable %in% obs_raw[[obs_var_col]]) {
    obs_filt <- obs_raw[obs_raw[[obs_var_col]] == odm_variable, ]
    if (verbose) {
      message(sprintf(
        "\n  ODM join: filtering to variable_name = '%s' (%d of %d rows)",
        odm_variable, nrow(obs_filt), nrow(obs_raw)
      ))
    }
  } else {
    # Requested variable absent -- use all rows and warn
    obs_filt <- obs_raw
    if (verbose) {
      avail <- if (!is.na(obs_var_col)) {
        paste(unique(obs_raw[[obs_var_col]]), collapse = ", ")
      } else {
        "(unknown)"
      }
      message(sprintf(
        "    ODM join: variable '%s' not found; using all rows. Available: %s",
        odm_variable, avail
      ))
    }
  }

  # ---- join observation -> location ------------------------------------------
  obs_filt[[obs_loc_col]] <- as.character(obs_filt[[obs_loc_col]])
  loc_coords[[loc_id_col]] <- as.character(loc_coords[[loc_id_col]])

  merged <- tryCatch(
    dplyr::left_join(obs_filt, loc_coords,
      by = stats::setNames(loc_id_col, obs_loc_col)
    ),
    error = function(e) {
      if (verbose) message("    ODM obs->loc join error: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(merged) || nrow(merged) == 0L) {
    if (verbose) message("    ODM obs->loc join produced no rows -- skipping.")
    return(NULL)
  }
  if (verbose) {
    message(sprintf("    ODM obs->loc join: %d rows", nrow(merged)))
  }

  # ---- join merged -> taxon --------------------------------------------------
  merged[[obs_tax_col]] <- as.character(merged[[obs_tax_col]])
  tax_raw[[tax_id_col]] <- as.character(tax_raw[[tax_id_col]])

  # Keep only id + name from taxon table to avoid column conflicts
  tax_slim <- tax_raw[, c(tax_id_col, tax_name_col), drop = FALSE]

  merged <- tryCatch(
    dplyr::left_join(merged, tax_slim,
      by = stats::setNames(tax_id_col, obs_tax_col)
    ),
    error = function(e) {
      if (verbose) message("    ODM merged->taxon join error: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(merged) || nrow(merged) == 0L) {
    if (verbose) message("    ODM merged->taxon join produced no rows -- skipping.")
    return(NULL)
  }
  if (verbose) {
    message(sprintf(
      "    ODM merged->taxon join: %d rows x %d cols",
      nrow(merged), ncol(merged)
    ))
  }

  # ---- rename to DwC --------------------------------------------------------
  rename_if_present <- function(df, old, new) {
    if (old %in% names(df) && !old == new) {
      names(df)[names(df) == old] <- new
    }
    df
  }

  merged <- rename_if_present(merged, tax_name_col, "scientificName")
  merged <- rename_if_present(merged, obs_date_col, "eventDate")
  merged <- rename_if_present(merged, obs_val_col, "individualCount")
  merged <- rename_if_present(merged, loc_lat_col, "decimalLatitude")
  merged <- rename_if_present(merged, loc_lon_col, "decimalLongitude")
  merged <- rename_if_present(merged, loc_name_col, "locality")

  # Coerce coordinate columns to numeric
  merged$decimalLatitude <- suppressWarnings(as.numeric(merged$decimalLatitude))
  merged$decimalLongitude <- suppressWarnings(as.numeric(merged$decimalLongitude))

  # ---- finalize -------------------------------------------------------------
  final_mapping <- .map_columns_to_dwc(names(merged), dwc_map)
  .finalize_entity(merged, final_mapping, meta, bbox, verbose)
}


# -- Lightweight string helpers -------------------------------------------------

#' Safe xml_text that returns NA_character_ on missing node
#' @noRd
xml_text_safe <- function(node) {
  if (inherits(node, "xml_missing") || length(node) == 0L || is.na(node)) {
    return(NA_character_)
  }
  xml2::xml_text(node, trim = TRUE)
}

#' str_trunc fallback that works without stringr at load time
#' @noRd
str_trunc_safe <- function(x, width) {
  if (is.na(x) || !nzchar(x)) {
    return(x)
  }
  if (nchar(x) <= width) {
    return(x)
  }
  paste0(substr(x, 1L, width - 3L), "...")
}

# ---- S7 piece 1: DataONE coordinating node (CN) routing --------------------------------------------------------------
.D1_CN <- "https://cn.dataone.org/cn/v2"
.d1_state <- new.env(parent = emptyenv())

#' The ONE DataONE/PASTA request (mocked in tests): list(status, body) or NULL on a transport failure or a refused redirect.
#' `follow = FALSE` reads a CN resolve answer (303 + objectLocationList) instead of following it.
#'
#' Redirects (1.0 security hardening, fix 1): curl never follows a redirect itself (`followlocation = 0`). With
#' `follow = TRUE` each Location is resolved against the current URL and followed by hand only if `trust()` accepts it
#' (default `.is_trusted_d1_url`: https on PASTA, the CN or a node in the CN registry), at most `.D1_MAX_HOPS` hops; any
#' other redirect is refused with a message and nothing is requested from that host. The caller still checks the FIRST
#' url (as before). `trust` is an argument only so the registry read itself can use the fixed PASTA + CN set.
#' @noRd
.d1_get <- function(url, follow = TRUE, timeout = 60, range = NULL, trust = .is_trusted_d1_url) {
  cap <- if (is.null(range)) .d1_max_bytes() else NA_real_
  cur <- url
  for (hop in 0:.D1_MAX_HOPS) {
    req <- httr2::request(cur) |> httr2::req_timeout(timeout) |> httr2::req_error(is_error = function(r) FALSE) |>
      httr2::req_user_agent("TaxaID (https://github.com/DOI-USGS/TaxaID)") |> httr2::req_options(followlocation = 0L)
    if (!is.null(range)) {
      # S7 head read: ask for the first `range` bytes; a server that ignores Range (200) is read only up to the same cap.
      # Returns list(status, body, truncated, total): total from Content-Range (NA if absent).
      req <- httr2::req_headers(req, Range = sprintf("bytes=0-%.0f", range - 1))
      col <- .d1_head_collector(range)
      resp <- tryCatch(httr2::req_perform_stream(req, col$cb, buffer_kb = 64L),
                       error = function(e) { message("    HTTP error: ", conditionMessage(e)); NULL })
    } else {
      # 1.0 security hardening, fix 2: curl is told the byte cap, so a real transfer over it stops (and one whose
      # Content-Length is over it never starts); its error is reported as the cap
      req <- httr2::req_options(req, maxfilesize_large = cap)
      resp <- tryCatch(httr2::req_perform(req), error = function(e) {
        m <- conditionMessage(e)
        if (grepl("Maximum file size exceeded|maxfilesize", m, ignore.case = TRUE)) .d1_cap_message(cur, cap, "curl stopped the transfer", NA_real_)
        else message("    HTTP error: ", m)
        NULL
      })
    }
    if (is.null(resp)) return(NULL)
    status <- as.integer(httr2::resp_status(resp))
    if (follow && status %in% .D1_REDIRECT_STATUS) {
      if (hop == .D1_MAX_HOPS) {
        message(sprintf("    Refused: more than %d redirects from %s.", .D1_MAX_HOPS, str_trunc_safe(url, 80)))
        return(NULL)
      }
      loc <- httr2::resp_header(resp, "location")
      nxt <- if (is.null(loc) || !nzchar(loc)) NA_character_ else tryCatch(xml2::url_absolute(loc, cur), error = function(e) NA_character_)
      if (is.na(nxt) || !isTRUE(trust(nxt))) {
        message(sprintf("    Refused: %s redirected to %s, which is not https on a trusted DataONE/PASTA host.",
                        str_trunc_safe(cur, 80), if (is.na(nxt)) "an unreadable Location" else str_trunc_safe(nxt, 80)))
        return(NULL)
      }
      cur <- nxt
      next
    }
    if (!is.null(range)) {
      cr <- httr2::resp_header(resp, "content-range")
      total <- if (is.null(cr)) NA_real_ else suppressWarnings(as.numeric(sub(".*/", "", cr)))
      return(list(status = status, body = .d1_decode_body(col$bytes()), truncated = col$truncated(), total = total))
    }
    # decoded from RAW (S7 encoding fix): httr2::resp_body_string() returns NA, without an error, for a body that is not valid
    # UTF-8 under a charset-less text/csv (PISCO's swath/upc/fish tables), and NA then failed silently downstream
    # 1.0 security hardening, fix 2: the cap is checked again on the Content-Length header and on the bytes received
    cl <- suppressWarnings(as.numeric(httr2::resp_header(resp, "content-length") %||% NA_character_))
    raw <- if (httr2::resp_has_body(resp)) httr2::resp_body_raw(resp) else raw(0)
    if (isTRUE(cl > cap) || length(raw) > cap) {
      .d1_cap_message(cur, cap, if (isTRUE(cl > cap)) sprintf("Content-Length %.0f bytes", cl) else sprintf("%.0f bytes received", length(raw)),
                      if (isTRUE(cl > cap)) cl else as.numeric(length(raw)))
      return(NULL)
    }
    return(list(status = status, body = .d1_decode_body(raw)))
  }
}

#' A fixed PASTA read (revision list, catalog or search Solr page, EML) through .d1_get(), so it has the same timeout, byte
#' cap and hand-checked redirects as every other DataONE read (sec-fixes-2 item 1, audit r2 item 9). Returns the body as
#' one string; any failure is an error that starts with `what` and gives the reason (HTTP status, cap, refused redirect).
#' @noRd
.d1_get_fixed <- function(url, what, timeout = 60) {
  last <- NULL
  r <- withCallingHandlers(.d1_get(url, follow = TRUE, timeout = timeout),
                           message = function(m) last <<- trimws(conditionMessage(m)))
  if (is.null(r)) {
    stop(sprintf("%s: %s", what, last %||% sprintf("request to %s failed.", str_trunc_safe(url, 80))), call. = FALSE)
  }
  if (!identical(r$status, 200L)) stop(sprintf("%s: HTTP %d from %s.", what, r$status, str_trunc_safe(url, 80)), call. = FALSE)
  r$body
}

#' The byte cap on one non-Range DataONE response (a full table, EML, a resolve or registry answer): option
#' `TaxaFetch.d1_max_bytes`, default 1 GiB (1.0 security hardening, fix 2). A table near 1 GiB would need several GB of
#' memory to decode and parse, so the default bounds memory without refusing any table TaxaID is used on.
#' @noRd
.D1_MAX_BYTES_DEFAULT <- 1024^3
.d1_max_bytes <- function() {
  v <- getOption("TaxaFetch.d1_max_bytes", .D1_MAX_BYTES_DEFAULT)
  if (is.null(v)) v <- .D1_MAX_BYTES_DEFAULT
  if (!is.numeric(v) || length(v) != 1L || is.na(v) || v <= 0) {
    stop("option TaxaFetch.d1_max_bytes must be one positive number of bytes (default 1 GiB = 1073741824).", call. = FALSE)
  }
  as.numeric(v)
}
.d1_cap_message <- function(url, cap, what, bytes = NA_real_) {
  message(sprintf(paste0("    Refused: %s is larger than the download cap of %.0f bytes (%.1f MB; %s). Set ",
                         "options(TaxaFetch.d1_max_bytes = <bytes>) to raise it."), str_trunc_safe(url, 80), cap, cap / 1024^2, what))
  # cap-size: tell the caller that knows the entity (.download_data_table); a no-op when nobody listens
  signalCondition(structure(class = c("taxaid_d1_cap_refusal", "condition"),
                            list(message = "cap refusal", call = NULL, url = url, bytes = bytes, cap = cap)))
  invisible(NULL)
}

#' A table refused by the download cap, made LOUD (cap-size, coordinator GO 12-29): a message() now (Rscript defers
#' warnings to exit) AND a classed warning `taxaid_dataone_table_too_large` carrying entity, url, bytes (NA when curl
#' stopped the transfer) and cap, which fetch_dataone_occurrences() collects into attr "skipped_too_large".
#' @noRd
.d1_warn_too_large <- function(entity, url, bytes, cap) {
  entity <- entity %||% NA_character_
  txt <- sprintf(paste0("DataONE table '%s' is larger than the download cap (%s; cap %.0f bytes) and was SKIPPED. ",
                        "Set options(TaxaFetch.d1_max_bytes = <bytes>) to read it. URL: %s"),
                 entity, if (is.na(bytes)) "size unknown: curl stopped the transfer" else sprintf("%.0f bytes", bytes), cap,
                 str_trunc_safe(url, 80))
  message("  ", txt)
  warning(structure(class = c("taxaid_dataone_table_too_large", "warning", "condition"),
                    list(message = txt, call = NULL, entity = entity, url = url, bytes = as.numeric(bytes), cap = as.numeric(cap))))
  invisible(NULL)
}

#' The 0-row (or collected) skipped_too_large table
#' @noRd
.d1_skipped_frame <- function(rows = list()) {
  empty <- data.frame(dataset_id = character(0), entity = character(0), url = character(0), bytes = numeric(0), cap = numeric(0),
                      stringsAsFactors = FALSE)
  if (!length(rows)) return(empty)
  rbind(empty, do.call(rbind, rows))
}

#' Redirect statuses .d1_get() follows by hand, and the most hops it follows
#' @noRd
.D1_REDIRECT_STATUS <- c(301L, 302L, 303L, 307L, 308L)
.D1_MAX_HOPS <- 5L

#' For requests whose redirects curl follows (the preview stream and HEAD, the fixed-PASTA reads): TRUE if the response came
#' from the URL asked for (no redirect; the caller checked it) or its FINAL url passes .is_trusted_d1_url. Otherwise FALSE,
#' with a message (or an error when `stop_on_refusal`), and the caller must not use the body. (1.0 security hardening, fix 1)
#' @noRd
.d1_final_url_ok <- function(requested, resp, what = "    Refused", stop_on_refusal = FALSE) {
  fin <- tryCatch(httr2::resp_url(resp), error = function(e) NA_character_)
  if (identical(fin, requested) || (!is.na(fin) && isTRUE(.is_trusted_d1_url(fin)))) return(TRUE)
  txt <- sprintf("%s: %s redirected to %s, which is not https on a trusted DataONE/PASTA host.", what,
                 str_trunc_safe(requested, 80), str_trunc_safe(fin %||% NA_character_, 80))
  if (stop_on_refusal) stop(txt, call. = FALSE)
  message(txt)
  FALSE
}

#' A response body as one UTF-8 string, never NA: valid UTF-8 is returned as is; otherwise only the LINES that are not valid
#' UTF-8 are decoded as Windows-1252 (a superset of Latin-1 for printable bytes; bytes it leaves undefined become <xx>), so a
#' file mixing valid UTF-8 and single-byte text is not garbled; one message counts the recoded lines. NUL bytes are dropped.
#' @noRd
.d1_decode_body <- function(raw) {
  if (!length(raw)) return("")
  raw <- raw[raw != as.raw(0)]
  s <- rawToChar(raw)
  if (validUTF8(s)) { Encoding(s) <- "UTF-8"; return(s) }
  # split BYTE-wise: strsplit(perl = TRUE) on an invalid-UTF-8 string warns and returns one mangled part that tests as valid
  # (probe_iconv.R, R 4.5.2), so nothing was recoded; useBytes = TRUE never validates. The trailing newline is kept.
  parts <- strsplit(s, "\n", fixed = TRUE, useBytes = TRUE)[[1L]]
  bad <- !validUTF8(parts)
  parts[bad] <- iconv(parts[bad], from = "CP1252", to = "UTF-8", sub = "byte")
  Encoding(parts) <- "UTF-8"   # every part is valid UTF-8 now; useBytes = TRUE may have marked them "bytes", which paste() refuses
  message(sprintf("    the response body is not valid UTF-8 (%d line(s) with %d non-ASCII byte(s)); those lines were decoded as Windows-1252.",
                  sum(bad), sum(as.integer(raw) > 127L)))
  out <- paste0(paste(parts, collapse = "\n"), if (raw[length(raw)] == as.raw(10L)) "\n" else ""); Encoding(out) <- "UTF-8"
  out
}

#' Collects streamed chunks up to `max_bytes`; the callback returns FALSE (stop) once the cap is reached
#' @noRd
.d1_head_collector <- function(max_bytes) {
  buf <- raw(0); cut <- FALSE
  list(cb = function(chunk) {
    room <- max_bytes - length(buf)
    if (length(chunk) >= room) { buf <<- c(buf, chunk[seq_len(room)]); cut <<- TRUE; return(FALSE) }
    buf <<- c(buf, chunk); TRUE
  }, bytes = function() buf, truncated = function() cut)
}

#' A PASTA-form id: scope.identifier.revision (e.g. knb-lter-sbc.17.42)
#' @noRd
.is_pasta_id <- function(id) grepl("^[a-z][a-z0-9-]*\\.[0-9]+\\.[0-9]+$", id)

#' Trusted download hosts: PASTA, the CN, and the baseURL hosts of the CN node registry (read once per session; if it
#' cannot be read, PASTA + CN only, with a message, and that answer is kept for the session too)
#' @noRd
.d1_trusted_hosts <- function() {
  if (!is.null(.d1_state$hosts)) return(.d1_state$hosts)
  base <- c(.pasta_trusted_hosts, "cn.dataone.org")
  # the registry read cannot use the registry to judge its own redirects: PASTA + CN only
  r <- .d1_get(paste0(.D1_CN, "/node"), timeout = 60, trust = function(u) {
    p <- tryCatch(httr2::url_parse(u), error = function(e) NULL)
    !is.null(p) && identical(tolower(p$scheme %||% ""), "https") && tolower(p$hostname %||% "") %in% base
  })
  nodes <- if (!is.null(r) && identical(r$status, 200L)) tryCatch({
    x <- xml2::read_xml(r$body); xml2::xml_ns_strip(x)
    vapply(xml2::xml_find_all(x, ".//node/baseURL"), function(n) tolower(httr2::url_parse(xml2::xml_text(n))$hostname), "")
  }, error = function(e) NULL) else NULL
  if (is.null(nodes)) message("    DataONE node registry not readable: only PASTA and the CN are trusted hosts this session.")
  .d1_state$hosts <- unique(c(base, nodes))
  .d1_state$hosts
}

#' https on a trusted host
#' @noRd
.is_trusted_d1_url <- function(url) {
  p <- tryCatch(httr2::url_parse(url), error = function(e) NULL)
  !is.null(p) && identical(tolower(p$scheme %||% ""), "https") && tolower(p$hostname %||% "") %in% .d1_trusted_hosts()
}

#' The URLs to try for a data URL: a CN resolve URL becomes its objectLocationList's URLs (member nodes first, the CN
#' last); any other URL is itself
#' @noRd
.d1_data_urls <- function(url) {
  if (!grepl("^https://cn\\.dataone\\.org/cn/v[0-9]+/resolve/", url)) return(url)
  r <- .d1_get(url, follow = FALSE, timeout = 60)
  if (is.null(r) || !r$status %in% c(200L, 303L)) return(character(0))
  locs <- tryCatch({
    x <- xml2::read_xml(r$body); xml2::xml_ns_strip(x)
    xml2::xml_text(xml2::xml_find_all(x, ".//objectLocation/url"))
  }, error = function(e) character(0))
  is_cn <- grepl("^https://cn\\.dataone\\.org/", locs)
  c(locs[!is_cn], locs[is_cn])
}

# GBIF taxon-key provenance at FILE BOUNDARIES (S6b step 4a; design decided 12-16 under Kevin's delegation).
#
# A GBIF taxon key means something only together with the taxonomy it came from, and the shapes overlap: COL
# issues all-digit ids up to 5 characters, and Backbone family keys are 4 digits. In memory, .gbif_taxon_key()
# keeps only shape checks (R drops attributes through unique(), c(), [ and column extraction, so an in-memory
# provenance attribute would refuse TaxaID's own keys or prove nothing). Every WRITER of keys stores a
# provenance record instead, and every READER compares it with the session:
#   - another taxonomy: an error for keys and registries (taxaid_gbif_key_wrong_taxonomy); a miss for caches;
#   - no record: read as GBIF Backbone (everything TaxaID wrote before records existed);
#   - under COL, another recorded release: a miss for caches; a classed warning naming both releases for keys
#     (taxaid_gbif_key_release_changed), because keys are mostly stable across releases (V3);
#   - kind "snapshot" (stored GBIF answers a rerun must reuse: name matches, downloads, verdicts, tiles): another
#     taxonomy is a miss, but another COL release warns once per session per `what` and the file is USED, so a
#     rerun after GBIF's monthly COL update reuses its cached downloads;
#   - when the COL release cannot be looked up (offline), keys and snapshots warn (taxaid_col_release_unverified)
#     and are used, so offline reruns work; caches miss.

#' GBIF taxon-key provenance: record, check, save and read keys
#'
#' A GBIF taxon key means something only together with the taxonomy
#' (checklist) it came from, and a Backbone key can have the same shape as a
#' Catalogue of Life id (both can be four digits). TaxaID therefore records
#' where keys came from whenever it writes them to a file, and checks that
#' record whenever it reads them back.
#'
#' @param taxonomy A GBIF checklist key; defaults to the session taxonomy,
#'   [taxaid_gbif_taxonomy()].
#' @param record A provenance record from `taxaid_key_provenance()`, or
#'   `NULL` for a file written before records existed (read as GBIF Backbone).
#' @param what A label naming the file or object, used in messages.
#' @param kind `"keys"` (saved keys or a registry: another taxonomy is an
#'   error, another Catalogue of Life release a warning), `"snapshot"` (a
#'   stored GBIF answer that a rerun must reuse, such as a name match, a
#'   download or a verdict: another taxonomy is a miss; another Catalogue of
#'   Life release warns once per session per `what` and the file is used), or
#'   `"cache"` (another taxonomy or release is a miss). When the Catalogue of
#'   Life release cannot be looked up (e.g. offline), `"keys"` and
#'   `"snapshot"` warn (class `taxaid_col_release_unverified`) and use the
#'   file; `"cache"` misses.
#' @param keys GBIF taxon keys (character; numeric only under the Backbone).
#' @param path The `.rds` file to write or read.
#' @return `taxaid_key_provenance()`: a list with `key_taxonomy` (the GBIF
#'   checklist key) and, under the Catalogue of Life, `col_release` (the
#'   ChecklistBank release GBIF serves: `key`, `alias`, `version`, `doi`; see
#'   [taxaid_col_release()]).
#'   `taxaid_check_key_provenance()`: `TRUE` when the record can be used,
#'   `FALSE` for a miss; it stops (class
#'   `taxaid_gbif_key_wrong_taxonomy`) for keys from another taxonomy, and
#'   warns (class `taxaid_gbif_key_release_changed`) for keys or snapshots
#'   from another Catalogue of Life release.
#'   `taxaid_save_keys()`: `path`, invisibly. It writes
#'   `list(keys, provenance)`.
#'   `taxaid_read_keys()`: the keys as character, after the check. A file
#'   holding a bare vector (written by `saveRDS(valid_keys)` before TaxaID
#'   recorded provenance) is read as GBIF Backbone keys, so under the
#'   Catalogue of Life it stops.
#' @details Keys typed by hand are not checked against any record: under the
#'   Catalogue of Life a hand-typed key is the user's own assertion that it is
#'   a Catalogue of Life id. Only their shape is checked.
#' @examples
#' # GBIF Backbone keys (integers) are checked and saved under the Backbone
#' op <- options(TaxaID.gbif_taxonomy = taxaid_gbif_taxonomy("backbone"))
#' p <- taxaid_key_provenance(taxaid_gbif_taxonomy("backbone"))
#' taxaid_check_key_provenance(p, "example", "cache")
#' f <- tempfile(fileext = ".rds")
#' taxaid_save_keys(c("2333923", "5204019"), f)
#' taxaid_read_keys(f)
#' options(op)
#' @name taxaid_key_provenance
#' @export
taxaid_key_provenance <- function(taxonomy = taxaid_gbif_taxonomy()) {
  .key_provenance_taxonomy(taxonomy)
  rec <- list(key_taxonomy = taxonomy)
  if (!identical(taxonomy, .GBIF_BACKBONE_CHECKLIST)) rec$col_release <- taxaid_col_release()
  rec
}

#' @rdname taxaid_key_provenance
#' @export
taxaid_check_key_provenance <- function(record, what, kind = c("keys", "cache", "snapshot"), taxonomy = taxaid_gbif_taxonomy()) {
  kind <- match.arg(kind)
  .key_provenance_taxonomy(taxonomy)
  rec_tax <- if (is.list(record)) record$key_taxonomy else NULL
  has_tax <- is.character(rec_tax) && length(rec_tax) == 1L && !is.na(rec_tax) && nzchar(rec_tax)
  if (!has_tax) rec_tax <- .GBIF_BACKBONE_CHECKLIST # no record: written before records existed, i.e. Backbone
  if (!identical(rec_tax, taxonomy)) {
    if (kind != "keys") return(FALSE)
    stop(structure(class = c("taxaid_gbif_key_wrong_taxonomy", "error", "condition"), list(
      message = sprintf(paste0(
        "%s: these GBIF taxon keys %s taxonomy %s, but this session reads keys against %s. A key means something ",
        "only in its own taxonomy, and Backbone and Catalogue of Life keys can look alike. Re-resolve the names ",
        "under this session's taxonomy, or set options(TaxaID.gbif_taxonomy = \"%s\")."
      ), what, if (has_tax) "come from" else "carry no provenance record (saved before TaxaID recorded one), so they are read as",
      .key_provenance_label(rec_tax), .key_provenance_label(taxonomy), rec_tax),
      call = NULL
    )))
  }
  if (identical(taxonomy, .GBIF_BACKBONE_CHECKLIST)) return(TRUE)
  was <- if (is.list(record) && is.list(record$col_release)) record$col_release else NULL
  rel <- function(r) if (is.null(r)) "an unrecorded release" else
    sprintf("%s (ChecklistBank %s)", as.character(r$alias %||% r$version %||% "?"), as.character(r$key %||% "?"))
  now <- tryCatch(taxaid_col_release(), taxaid_col_api_error = function(e) e, taxaid_col_release_unresolved = function(e) e)
  if (inherits(now, "condition")) {
    if (kind == "cache") return(FALSE)
    .key_provenance_warn(kind, what, "taxaid_col_release_unverified", sprintf(paste0(
      "%s: saved under the Catalogue of Life release %s; the release GBIF serves now could not be looked up (%s), ",
      "so it is used unverified."
    ), what, rel(was), conditionMessage(now)))
    return(TRUE)
  }
  was_key <- if (is.null(was)) NA_character_ else as.character(was$key %||% NA_character_)
  if (length(was_key) == 1L && !is.na(was_key) && identical(was_key, as.character(now$key))) return(TRUE)
  if (kind == "cache") return(FALSE)
  .key_provenance_warn(kind, what, "taxaid_gbif_key_release_changed", sprintf(paste0(
    "%s: saved under %s; GBIF now serves %s. Most Catalogue of Life keys are stable across releases, but a key ",
    "can be retired or moved; %s"
  ), what, rel(was), rel(now), if (kind == "snapshot") "the saved copy is used (re-run with a fresh cache to refresh it)."
    else "re-resolve the names to be sure."))
  TRUE
}

#' @rdname taxaid_key_provenance
#' @export
taxaid_save_keys <- function(keys, path) {
  keys <- .gbif_taxon_key(keys, "taxaid_save_keys")
  saveRDS(list(keys = keys, provenance = taxaid_key_provenance()), path)
  invisible(path)
}

#' @rdname taxaid_key_provenance
#' @section Loading .rds files:
#' `taxaid_read_keys()` reads `path` with `readRDS()`. In R before 4.4.0,
#' loading a crafted `.rds` file can run code (CVE-2024-27322). Load only
#' `.rds` files that you or TaxaID wrote, or that come from someone you
#' trust, and use R 4.4.0 or later to load files from others.
#' @export
taxaid_read_keys <- function(path) {
  x <- readRDS(path)
  saved <- is.list(x) && !is.data.frame(x) && identical(sort(names(x)), c("keys", "provenance"))
  what <- sprintf("taxaid_read_keys(\"%s\")", basename(path))
  taxaid_check_key_provenance(if (saved) x$provenance else NULL, what, "keys")
  .gbif_taxon_key(if (saved) x$keys else x, what)
}

#' Session state: which (class, what) warnings a snapshot read has already given
#' @noRd
.key_prov_state <- new.env(parent = emptyenv())

#' A classed warning; for snapshots, once per session per (class, what), since a cache is read once per name or key
#' @noRd
.key_provenance_warn <- function(kind, what, class, message) {
  if (kind == "snapshot") {
    id <- paste(class, what, sep = "\r")
    if (isTRUE(.key_prov_state$warned[[id]])) return(invisible(FALSE))
    if (is.null(.key_prov_state$warned)) .key_prov_state$warned <- list()
    .key_prov_state$warned[[id]] <- TRUE
  }
  warning(structure(class = c(class, "warning", "condition"), list(message = message, call = NULL)))
  invisible(TRUE)
}

#' The session taxonomy must be one of the two known checklists
#' @noRd
.key_provenance_taxonomy <- function(taxonomy) {
  if (!is.character(taxonomy) || length(taxonomy) != 1L ||
      !taxonomy %in% c(.GBIF_BACKBONE_CHECKLIST, .GBIF_COL_XR_CHECKLIST)) {
    stop("key provenance: `taxonomy` must be taxaid_gbif_taxonomy(\"backbone\") or taxaid_gbif_taxonomy(\"col\").", call. = FALSE)
  }
  invisible(taxonomy)
}

#' @noRd
.key_provenance_label <- function(taxonomy) {
  if (identical(taxonomy, .GBIF_BACKBONE_CHECKLIST)) "the GBIF Backbone"
  else if (identical(taxonomy, .GBIF_COL_XR_CHECKLIST)) "the Catalogue of Life XR"
  else sprintf("checklist %s", taxonomy)
}

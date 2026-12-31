#' @keywords internal
"_PACKAGE"

#' TaxaFlag: Flag Anomalous Detections in Taxonomic Assignments
#'
#' Identifies and flags anomalous detections in taxonomic assignment results.
#' Detects laboratory and field contamination, flags handler-related artifacts,
#' and provides LLM-based expert review of assignment plausibility.
#'
#' @section Library and run failure:
#' \itemize{
#'   \item \code{\link{flag_failed_libraries}} -- did each library and run
#'     actually sequence? Run first, before anything aggregates reads
#' }
#'
#' @section Sample identity gate:
#' \itemize{
#'   \item \code{\link{classify_sample_identity}} -- does each blank look like a
#'     blank and each sample like a sample? Admits only concordant units or
#'     units with a recorded decision. Run after library failure, before
#'     contaminant checks
#'   \item \code{\link{review_sample_identity}} -- LLM advice on the tubes the
#'     gate holds back (advice only; never admits anything)
#' }
#'
#' @section Contamination:
#' \itemize{
#'   \item \code{\link{flag_contaminant}} -- compare against control samples
#'   \item \code{\link{flag_hopped_detections}} -- per-detection read spillover
#'     (index hopping, tag jumps) on a sequencing run
#' }
#'
#' @section Handler artifacts:
#' \itemize{
#'   \item \code{\link{flag_handler}} -- temporal proximity flagging
#' }
#'
#' @section Post-hoc plausibility and discrimination:
#' \itemize{
#'   \item \code{\link{add_posthoc_assessment}} -- occurrence plausibility
#'     (Axis 1) and evidence discrimination (Axis 2) for a
#'     \code{TaxaAssign::posterior_consensus()} output
#' }
#'
#' @section Spatial context:
#' \itemize{
#'   \item \code{\link{check_gbif_tile_range}} -- cheap, global, approximate
#'     isolation signal from GBIF's occurrence-density map tiles
#'   \item \code{\link{compute_local_occurrence_distance}} -- free, local,
#'     exact distance to the nearest already-fetched occurrence
#'   \item \code{\link{review_spatial_context}} -- interactive click-through
#'     gadget combining both, plus a live GBIF density-tile map
#' }
#'
#' @section Expert review:
#' \itemize{
#'   \item \code{\link{review_assignments}} -- LLM-based plausibility review;
#'     with \code{action_set = TRUE} or \code{mode = "list"}, a method-blind
#'     review of any method's calls that returns keep / remove / coarsen /
#'     replace
#'   \item \code{\link{expert_assign}} -- the expert as the assigner, from the
#'     raw hits and context alone
#'   \item \code{\link{review_prompt_template}} -- the exact, versioned
#'     prompt templates, for publication
#' }
#'
#' @section Reporting:
#' \itemize{
#'   \item \code{\link{report_flags}} -- generate Methods/Results section
#' }
#'
#' @name TaxaFlag-package
#' @aliases TaxaFlag
NULL

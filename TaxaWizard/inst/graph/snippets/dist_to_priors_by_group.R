# Edge: std_occurrences -> priors (grouped by sampling/detection process, kernel path)
# Source: TaxaExpect kernel-priors redesign + sampling_group_col support,
#   e.g. PtConceptionWorkflow_18S_2_single_site.R
# NOTE: {{sampling_group_col}} identifies which DETECTION METHOD/PROCESS
#   each row belongs to (e.g. "fish" vs "birds" vs "phytoplankton" surveyed
#   with different effort) -- this is NOT the same thing as a physical site.
#   Pooling groups with very different sampling effort into one estimate
#   silently distorts every group's estimated composition AND its Good-Turing
#   budget (a barely-sampled group's singletons inflate f1 -- hence
#   chao_missing, quadratically -- while adding almost nothing to
#   missing_mass). Use this path only when {{input_var}} already has a column
#   identifying detection group; otherwise use the plain std_to_priors_kernel
#   path.
# Rewritten from the retired GLMM-path wrapper
#   train_biodiversity_model_by_group() to the kernel-path equivalent. A
#   single estimate_kernel_priors(sampling_group_col=) call handles every
#   group at once (no per-group model-fitting loop needed) -- this snippet
#   works directly on standardized occurrence data, no gridding step
#   (create_sites_from_grid()/the old "distributions" intermediate) needed,
#   so this edge's own `from` is "std_occurrences", not "distributions" --
#   the whole GLMM chain, including "distributions"'s only other consumer,
#   dist_to_priors, is retired.

std_occurrences <- {{input_var}}

# Step 0 (optional): the site's own habitat and its species checklist enter
# the prior. Both are off by default (NULL), and the prior is then exactly the
# unweighted kernel fit.
#   {{site_weight_parts}}: the habitat-lookup columns that make up the site's
#     habitat. Each record is weighted by its taxon's affinity for those parts,
#     max(p_site, f) (TaxaHabitat::habitat_site_weights()). Analyst overrides,
#     {{habitat_overrides}} (NULL, or a data frame decided and frozen before the
#     run), are applied to a copy of the lookup first
#     (TaxaHabitat::apply_habitat_overrides()). The weight enters both the
#     calibration (predictor only) and the estimator.
#   {{site_checklist}}: NULL, or a data frame of taxa known at the site, already
#     matched to the occurrence names (taxon_name) with a `rank` column
#     ("species" or "genus"). {{site_checklist_columns}} names its source-code
#     columns and {{site_checklist_code_key}} what each code means. Each entry
#     becomes k records AT the site, k = its distinct sources
#     (TaxaExpect::checklist_site_records()); they REPLACE any one-row
#     "literature" stand-in for the checklist, so do not add those as well.
#     They enter the estimator only; the bandwidth is calibrated on the
#     occurrence records.
.cal_weight_col <- NULL
if (!is.null({{site_weight_parts}})) {
  .site_lookup <- TaxaHabitat::apply_habitat_overrides({{habitat_lookup_var}}, {{habitat_overrides}})
  std_occurrences$site_weight <- as.numeric(TaxaHabitat::habitat_site_weights(
    std_occurrences, .site_lookup, {{site_weight_parts}}, {{site_stratum}}
  ))
  .cal_weight_col <- "site_weight"
}
if (!is.null({{site_mix}})) {  # [habitat tree] record weighting from the site's habitat mix (off by default)
  .site_lookup <- TaxaHabitat::apply_habitat_overrides({{habitat_lookup_var}}, {{habitat_overrides}})  # [habitat tree]
  std_occurrences$site_weight <- as.numeric(TaxaHabitat::habitat_site_weights(  # [habitat tree]
    std_occurrences, .site_lookup, NULL, {{site_stratum}}, site_mix = {{site_mix}}))  # [habitat tree]
  .cal_weight_col <- "site_weight"  # [habitat tree]
}  # [habitat tree]
std_occurrences_fit <- std_occurrences
.fit_weight_col <- .cal_weight_col
if (!is.null({{site_checklist}})) {
  if (!"genus" %in% names(std_occurrences)) {
    stop("site_checklist needs a genus column in the occurrence data to split genus entries over the local species.")
  }
  .site_recs <- TaxaExpect::checklist_site_records(
    {{site_checklist}},
    columns      = {{site_checklist_columns}},
    code_key     = {{site_checklist_code_key}},
    site_lat     = {{lat}},
    site_lon     = {{lon}},
    site_stratum = {{site_key}},
    pool         = unique(std_occurrences[!is.na(std_occurrences$genus), c("taxon_name", "genus")])
  )
  print(attr(.site_recs, "report"))
  # A site record joins its taxon's own detection process; a taxon with no
  # occurrence record has none to join, and its site records are left out.
  .grp_of <- tapply(as.character(std_occurrences[[{{sampling_group_col}}]]), std_occurrences$taxon_name,
                    function(v) names(which.max(table(v))))
  .site_recs[[{{sampling_group_col}}]] <- unname(.grp_of[.site_recs$taxon_name])
  if (anyNA(.site_recs[[{{sampling_group_col}}]])) {
    message("Checklist site records left out (taxon has no occurrence record, so no sampling group): ",
            paste(unique(.site_recs$taxon_name[is.na(.site_recs[[{{sampling_group_col}}]])]), collapse = ", "))
    .site_recs <- .site_recs[!is.na(.site_recs[[{{sampling_group_col}}]]), , drop = FALSE]
  }
  if (is.null(.fit_weight_col)) {
    std_occurrences_fit$site_weight <- 1
    .fit_weight_col <- "site_weight"
  }
  std_occurrences_fit <- dplyr::bind_rows(std_occurrences_fit, .site_recs[, intersect(
    names(.site_recs), c("taxon_name", "decimalLatitude", "decimalLongitude", "main_habitat", "site_weight", {{sampling_group_col}})
  ), drop = FALSE])
}

# Step 1: calibrate the kernel bandwidth with the SAME sampling_group_col the
# estimator uses below.
#
# (lambda_km does NOT describe spatial decay independent of detection-process
# membership -- calibrating it on pooled data is a real, non-obvious trap.
# lambda_km IS spatial decay, but the quantity MINIMISED to estimate it
# is a multinomial composition log-loss, and a composition is a share WITHIN a
# detection process. Pooling therefore lets the largest group choose the
# bandwidth for all of them. It does not announce itself: the fit succeeds and
# returns a plausible number that is simply wrong for every group but the
# dominant one. On a real fixture with 4 km patches in one group and 55 km in
# another, the groups wanted 5 km and 25 km.)
#
# lambda_grid spans 1-100 km deliberately. A grid that cannot express its own
# answer reports a boundary warning pointing the wrong way: PtConception 12S
# measured its optimum at 10 km, INTERIOR, only once 1/2/5 were offered -- the
# old c(25, 50, 100, 200) could not represent 10 at all and would have invited
# widening UPWARD. Keep this in step with the canonical workflow template.
kernel_cal <- TaxaExpect::calibrate_kernel_bandwidth(
  std_occurrences,
  habitat_tree       = {{habitat_tree_used}}, site_mix = {{site_mix}},  # [habitat tree]
  site_habitat       = {{site_stratum}},
  lambda_grid        = c(1, 2, 5, 10, 25, 50, 100),
  sampling_group_col = {{sampling_group_col}},
  site_weight_col    = .cal_weight_col
)
message(sprintf(
  "Calibrated kernel bandwidth: lambda = %g km (LOBO loss %.3f)",
  kernel_cal$best$lambda_km, kernel_cal$best$weighted_logloss
))

# Step 1b: is the kernel worth having at all? An interior optimum says only
# "best bandwidth offered", never that the kernel beats NOT having one.
# $results carries `regional` and `nearest_block` reference rows, by row name.
.k_loss   <- kernel_cal$best$weighted_logloss
.reg_loss <- kernel_cal$results["regional", "weighted_logloss"]
.nb_loss  <- kernel_cal$results["nearest_block", "weighted_logloss"]
message(sprintf(
  "LOBO log-loss: kernel %.4f | regional %.4f | nearest_block %.4f",
  .k_loss, .reg_loss, .nb_loss
))
.gain <- .reg_loss - .k_loss
.pct  <- 100 * .gain / .reg_loss
if (!is.na(.gain) && .gain <= 0) {
  warning(sprintf(
    paste0("kernel does NOT beat regional (%.4f vs %.4f). The answer is not a ",
           "different lambda but a smaller block_size_deg."),
    .k_loss, .reg_loss
  ), call. = FALSE)
} else {
  message(sprintf("kernel beats regional by %.4f (%.2f%%)", .gain, .pct))
  if (!is.na(.pct) && .pct < 1) {
    warning(sprintf(
      paste0("kernel margin over regional is only %.2f%% -- lambda may be an ",
             "artifact of the CV block geometry rather than a real length scale."),
      .pct
    ), call. = FALSE)
  }
}

# Step 1c: estimate_kernel_priors() takes a SCALAR lambda_km, so it can only
# REPORT a per-group disagreement, never act on one. Read $by_group before
# trusting $best -- calibrate_kernel_bandwidth() warns at >= 2x disagreement.
if (!is.null(kernel_cal$by_group)) {
  message("Per-group optimal lambda (the scalar above is a compromise across these):")
  print(kernel_cal$by_group[
    , intersect(c("sampling_group", "n_records", "n_blocks_scored",
                  "lambda_km", "weighted_logloss"),
                names(kernel_cal$by_group))
  ])
}

# Step 2: estimate site priors, computing composition AND the Good-Turing
# budget WITHIN each sampling_group_col value rather than pooled. With more
# than one group the pooled f1/f2/chao_missing/theta_present scalars are NA
# by design (no single budget exists across detection processes) -- $budget
# is the authoritative per-group table.
kernel_priors_fit <- TaxaExpect::estimate_kernel_priors(
  std_occurrences_fit,
  habitat_tree       = {{habitat_tree_used}}, site_mix = {{site_mix}},  # [habitat tree]
  site_lat           = {{lat}},
  site_lon           = {{lon}},
  site_habitat       = {{site_stratum}},
  lambda_km          = kernel_cal$best$lambda_km,
  site_id            = sprintf("Site_%.2f_%.2f", {{lat}}, {{lon}}),
  sampling_group_col = {{sampling_group_col}},
  site_weight_col    = .fit_weight_col
)
print(kernel_priors_fit)
message("Per-group budget:")
print(kernel_priors_fit$budget)

# Step 3: unseen-taxa floor (Good-Turing/Chao-based dark-diversity mirrors,
# stamped with this site's own id). Each singleton mirror is scaled by its
# OWN group's n_eff (not the pooled total), so this single call correctly
# handles every group at once -- no per-group loop needed.
# No registry is passed here: the run's taxon registry is built AFTER this step
# (tables_to_registry registers this step's finished prior table), so lineage
# comes from std_occurrences.
priors_undetected <- TaxaExpect::generate_undetected_diversity(
  model_obj = kernel_priors_fit,
  taxonomy  = std_occurrences
)

priors <- dplyr::bind_rows(kernel_priors_fit$priors, priors_undetected) |>
  dplyr::mutate(taxon_name_rank = "species")

message(sprintf(
  "Generated priors for %d resident taxa + %d undetected/dark-diversity row(s) across %d sampling group(s)",
  sum(priors$prior_branch %in% c("kernel_estimated"), na.rm = TRUE),
  sum(priors$prior_branch == "resident_undetected", na.rm = TRUE),
  dplyr::n_distinct(std_occurrences[[{{sampling_group_col}}]])
))

# Optional: add named domestic/commensal-animal and food-species priors --
# these are a contamination-risk claim, not an occurrence-plausibility one,
# and are deliberately priced on a POOLED fit, not per-group: a domestic/food
# species isn't scoped to one detection process. Set
# {{include_domestic_priors}} to FALSE to skip this step entirely.
if (isTRUE({{include_domestic_priors}})) {
  kernel_priors_pooled <- TaxaExpect::estimate_kernel_priors(
    std_occurrences,
    habitat_tree = {{habitat_tree_used}},  # [habitat tree]
    site_lat     = {{lat}},
    site_lon     = {{lon}},
    site_habitat = {{site_stratum}},
    lambda_km    = kernel_cal$best$lambda_km,
    site_id      = kernel_priors_fit$params$site_id
  )
  domestic_priors <- TaxaExpect::generate_domestic_food_priors(
    model_obj = kernel_priors_pooled,
    lat       = {{lat}},
    lng       = {{lon}},
    grid_id   = kernel_priors_fit$params$site_id
  )
  priors <- dplyr::bind_rows(priors, domestic_priors)
  message("Added ", nrow(domestic_priors), " domestic/food-species prior row(s)")
}

# verify_taxon_names()'s real formals are
# (name_list, backbone_id, batch_size, timeout_sec, fallback_backbone_id,
# decisions, cache_dir, cache_ttl_days, input_rank, lineage) --
# passing the whole `priors` data frame positionally as
# `name_list` (wrong type: a character vector is expected) and a `taxon_col`
# argument that does not exist, then discarding `priors` by reassigning it
# to the verification result, is a real trap. Verify the taxon names
# informationally without clobbering `priors`.
#
# input_rank is the rank the caller means each name at, one per name_list
# element. A bare name is not a key: "Etheostoma" is a genus and a subgenus,
# and a class-rank name can match a genus of another kingdom. With the rank
# given, a name that resolves to several nodes is settled on the node of that
# rank (NCBI backbone), and a match at another rank is gated on its lineage
# (Global Names backbone). The rank is read from each name's SHAPE, not from
# the priors' taxon_name_rank column: that column is stamped "species" on every
# row above because join_priors() needs a non-NA key, so it is not an
# observation of rank, and asserting "species" for a genus-rank name would pick
# a node and weaken the lineage gate. A plausible binomial is read as species;
# anything else (a single genus name, "sp.", "cf.", an environmental label) as
# genus. Pass your own ranks when your table records them.
# lineage (a pipe-delimited string of ancestor names per name, e.g.
# "Metazoa|Chordata") is the second disambiguator; the priors table carries
# no lineage column, so it is left NULL here -- pass it when your table has one.
.prior_names <- priors[!duplicated(priors$taxon_name) & !is.na(priors$taxon_name), , drop = FALSE]
taxon_verification <- TaxaTools::verify_taxon_names(
  name_list   = .prior_names$taxon_name,
  backbone_id = {{target_backbone_id}},
  input_rank  = ifelse(TaxaTools::is_plausible_binomial(.prior_names$taxon_name),
                       "species", "genus"),
  cache_dir   = {{taxonomy_cache_dir}}
)
message(sprintf(
  "Taxon-name verification: %d of %d unique taxon name(s) did not verify against backbone %s",
  sum(!taxon_verification$verified, na.rm = TRUE), nrow(taxon_verification),
  {{target_backbone_id}}
))
# convert_taxonomy_backbone() has no cache of its own; its verify_fn does the lookups. This wrapper adds the run's
# taxonomy cache. It must DECLARE input_rank: convert_taxonomy_backbone() passes each name's rank only to a verify_fn
# whose formals name it, so a function(...) wrapper would silently drop the rank.
.verify_cached <- function(name_list, backbone_id, input_rank = NULL)
  TaxaTools::verify_taxon_names(name_list, backbone_id = backbone_id, input_rank = input_rank,
                                cache_dir = {{taxonomy_cache_dir}})
priors <- TaxaMatch::convert_taxonomy_backbone(
  priors,
  target_backbone_id = {{target_backbone_id}},
  taxon_col           = "taxon_name",
  verify_fn           = .verify_cached
)
message("Generated priors for ", length(unique(priors$taxon_name)), " taxa across ",
        dplyr::n_distinct(std_occurrences[[{{sampling_group_col}}]]), " sampling group(s)")
priors

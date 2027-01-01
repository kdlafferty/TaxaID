# Edge: reference_df + std_occurrences + likelihoods + priors -> name_links
# Source: TaxaTools taxaid_name_links() + taxaid_split_prior_mass() +
#         taxaid_link_names()
#
# One taxon can reach a run under two names: the references carry the reference
# library's own taxonomy (NCBI for sequences), the occurrence pool and survey
# lists carry Catalogue of Life names. Where the Catalogue of Life does not list
# the two as synonyms, the taxon becomes two candidates: one with references and
# no prior, one with a prior and no references. taxaid_name_links() links every
# name the run joins -- the candidates (the likelihoods' names), the reference
# species, the pool (the standardized occurrences) and the survey list
# ({{site_checklist}}) -- through the Catalogue of Life, the reference authority
# ({{name_reference_authority}}), specialist checklists and your decision rows
# ({{name_decisions}}). Answers are cached in {{taxonomy_cache_dir}}; without
# network the run uses what the cache holds and says which sources were missing.
#
# THE SUPPORTED ROUTE IN 1.0 is this two-step, BEFORE join_priors() (the
# posterior step), which joins on names (or registry ids) and takes no name
# groups of its own:
#   1. taxaid_split_prior_mass() pools each name group's prior mass in each cell
#      and splits it among the group's candidates (1/k each for a decided lump of
#      k taxa the references keep apart), so every prior row carries its
#      candidate's label;
#   2. taxaid_link_names(level = "candidate") relabels the likelihoods' names to
#      the same candidate labels (each row keeps its own in taxon_name_verbatim).
# join_priors() then meets one label on both sides. The run's taxon registry is
# built after this step, from the relabelled tables. posterior_consensus() reads
# name_links as its name_groups (and so do evaluate_likelihoods() and
# add_mimic_candidates() for a classifier model, when name_links exists before
# them).
#
# A cell is the site, habitat, detection process and prior branch, so two
# sampling groups' rows of one taxon are never pooled into one. A prior row
# whose alpha/beta give no share, with no name (the undetected-diversity rows)
# or in an NA cell passes through unchanged: they are kept in
# prior_rows_not_pooled (attr(, "invalid_prior_rows")) and counted by cause
# below. A group of more than 5 names, a chain joining two reference taxa, or a
# "separate" decision whose names stay connected stops the run (classed errors);
# the fix for each is a decision row.
.nl_col <- function(x, col) if (is.null(x) || !col %in% names(x)) character(0) else as.character(x[[col]])
.nl_ask <- sort(unique(stats::na.omit(c(
  .nl_col({{lik_var}}, "taxon_name"),
  .nl_col({{reference_var}}, "species"),
  .nl_col({{std_var}}, "taxon_name"),
  .nl_col({{site_checklist}}, "taxon_name")
))))
.nl_ask <- .nl_ask[nzchar(trimws(.nl_ask))]
name_links <- TaxaTools::taxaid_name_links(
  .nl_ask,
  reference_authority = {{name_reference_authority}},
  decisions           = {{name_decisions}},
  cache_dir           = {{taxonomy_cache_dir}}
)
# 1. the priors: pooled per name group and cell, split among the candidates
.prior_cells <- intersect(c("grid_id", "main_habitat", {{sampling_group_col}}, "prior_branch"), names({{priors_var}}))
{{priors_var}} <- withCallingHandlers(
  TaxaTools::taxaid_split_prior_mass({{priors_var}}, name_links, by = .prior_cells),
  taxaid_name_links_prior_not_pooled = function(w) { message("  ", conditionMessage(w)); invokeRestart("muffleWarning") }
)
prior_rows_not_pooled <- attr({{priors_var}}, "invalid_prior_rows")
if (is.null(prior_rows_not_pooled)) {
  stop("taxaid_split_prior_mass() returned no 'invalid_prior_rows' attribute: update TaxaTools.", call. = FALSE)
}
.np_tab <- table(prior_rows_not_pooled$cause)
message(sprintf("Prior rows not pooled (passed through unchanged): %d%s", nrow(prior_rows_not_pooled),
                if (length(.np_tab)) paste0(" (", paste(names(.np_tab), as.integer(.np_tab), collapse = ", "), ")") else ""))
# 2. the candidates: the likelihoods take the same candidate labels
{{lik_var}} <- TaxaTools::taxaid_link_names({{lik_var}}, name_links, level = "candidate")
message(sprintf("Name links: %d likelihood row(s) and %d prior row(s) now under a group's candidate label",
                attr({{lik_var}}, "name_links_relabelled"),
                sum(!is.na({{priors_var}}$taxon_name) & {{priors_var}}$taxon_name != {{priors_var}}$taxon_name_verbatim, na.rm = TRUE)))
name_links

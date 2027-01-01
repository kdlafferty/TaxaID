# posterior_consensus() inputs and outputs at a0069670 (1.0.0 consensus code + per-family H3, before F5), for
# test-f5_restored.R T5: three calls (credible_node plain, credible_node robust, lca). Exact (hex numerics); read with
# eval(parse()). Regenerate only from a0069670: never from the F5 branch, or the default == 1.0.0 test compares the branch
# with itself.
list(commit = "a0069670", input = list(plain = list(df = structure(list(
    observation_id = c("E1", "E1", "E1", "E1", "E1", "E1", "E1", 
    "E2", "E2", "E2", "E2"), taxon_name = c("Oligocottus snyderi", 
    "Oligocottus a", "Oligocottus b", "Oligocottus c", "Oligocottus d", 
    "Oligocottus e", "Clinocottus analis", "Fundulus parvipinnis", 
    "Fundulus lima", "Fundulus", "Fundulidae"), taxon_name_rank = c("species", 
    "species", "species", "species", "species", "species", "species", 
    "species", "species", "genus", "family"), hypothesis_type = c("specific_candidate", 
    "specific_candidate", "specific_candidate", "specific_candidate", 
    "specific_candidate", "specific_candidate", "specific_candidate", 
    "specific_candidate", "specific_candidate", "unreferenced_species", 
    "unreferenced_genus"), order = c("Perciformes", "Perciformes", 
    "Perciformes", "Perciformes", "Perciformes", "Perciformes", 
    "Perciformes", "Cyprinodontiformes", "Cyprinodontiformes", 
    "Cyprinodontiformes", "Cyprinodontiformes"), family = c("Cottidae", 
    "Cottidae", "Cottidae", "Cottidae", "Cottidae", "Cottidae", 
    "Psychrolutidae", "Fundulidae", "Fundulidae", "Fundulidae", 
    "Fundulidae"), genus = c("Oligocottus", "Oligocottus", "Oligocottus", 
    "Oligocottus", "Oligocottus", "Oligocottus", "Clinocottus", 
    "Fundulus", "Fundulus", "Fundulus", NA), posterior_point_est = c(0x1.999999999999ap-1, 
    0x1.eb851eb851eb8p-6, 0x1.eb851eb851eb8p-6, 0x1.eb851eb851eb8p-6, 
    0x1.eb851eb851eb8p-6, 0x1.eb851eb851eb8p-6, 0x1.999999999999ap-5, 
    0x1.d99999999999ap-1, 0x1.132576b20e04ap-18, 0x1.7dbf487fcb924p-5, 
    0x1.d7dbf487fcb92p-6)), row.names = c(NA, -11L), class = "data.frame"), 
    args = list(rank_system = c("order", "family", "genus", "species"
    ), consensus_method = "credible_node")), robust = list(df = structure(list(
    observation_id = c("E2", "E2", "E2", "E2"), taxon_name = c("Fundulus parvipinnis", 
    "Fundulus lima", "Fundulus", "Fundulidae"), taxon_name_rank = c("species", 
    "species", "genus", "family"), hypothesis_type = c("specific_candidate", 
    "specific_candidate", "unreferenced_species", "unreferenced_genus"
    ), order = c("Cyprinodontiformes", "Cyprinodontiformes", 
    "Cyprinodontiformes", "Cyprinodontiformes"), family = c("Fundulidae", 
    "Fundulidae", "Fundulidae", "Fundulidae"), genus = c("Fundulus", 
    "Fundulus", "Fundulus", NA), species = c("Fundulus parvipinnis", 
    "Fundulus lima", NA, NA), score_likelihood = c(0x1.5a1cac083126fp-4, 
    0x1.b15b573eab368p-4, 0x1p+0, 0x1.3bcd35a858794p-1), prior_mean = c(0x1.d09fc02447ddep-12, 
    0x1.af8eeda8ee55fp-30, 0x1.fb1317701a558p-20, 0x1.fb1317701a558p-20
    ), prior_alpha = c(0x1.5747ae147ae14p+5, 0x1.0ae231380656bp-14, 
    0x1p+0, 0x1p+0), prior_beta = c(0x1.7a28p+16, 0x1.3c92p+15, 
    0x1.0289ep+19, 0x1.0289ep+19), prior_branch = c("kernel_estimated", 
    "resident_undetected", NA, NA), prior_site_records = c(0x1.7a53p+16, 
    0x1.7a53p+16, 0x1.7a53p+16, 0x1.7a53p+16), posterior_point_est = c(0x1.d99999999999ap-1, 
    0x1.132576b20e04ap-18, 0x1.7dbf487fcb924p-5, 0x1.d7dbf487fcb92p-6
    )), class = "data.frame", row.names = c(NA, -4L)), args = list(
    rank_system = c("order", "family", "genus", "species"), consensus_method = "credible_node", 
    robust_prior_s = 0x1p+0)), lca = list(df = structure(list(
    observation_id = c("E1", "E1", "E1", "E1", "E1", "E1", "E1"
    ), taxon_name = c("Oligocottus snyderi", "Oligocottus a", 
    "Oligocottus b", "Oligocottus c", "Oligocottus d", "Oligocottus e", 
    "Clinocottus analis"), taxon_name_rank = c("species", "species", 
    "species", "species", "species", "species", "species"), hypothesis_type = c("specific_candidate", 
    "specific_candidate", "specific_candidate", "specific_candidate", 
    "specific_candidate", "specific_candidate", "specific_candidate"
    ), order = c("Perciformes", "Perciformes", "Perciformes", 
    "Perciformes", "Perciformes", "Perciformes", "Perciformes"
    ), family = c("Cottidae", "Cottidae", "Cottidae", "Cottidae", 
    "Cottidae", "Cottidae", "Psychrolutidae"), genus = c("Oligocottus", 
    "Oligocottus", "Oligocottus", "Oligocottus", "Oligocottus", 
    "Oligocottus", "Clinocottus"), posterior_point_est = c(0x1.999999999999ap-1, 
    0x1.eb851eb851eb8p-6, 0x1.eb851eb851eb8p-6, 0x1.eb851eb851eb8p-6, 
    0x1.eb851eb851eb8p-6, 0x1.eb851eb851eb8p-6, 0x1.999999999999ap-5
    )), class = "data.frame", row.names = c(NA, -7L)), args = list(
    rank_system = c("order", "family", "genus", "species"), consensus_method = "lca"))), 
    output = list(plain = structure(list(observation_id = c("E1", 
    "E2"), consensus_taxon = c("Oligocottus", "Fundulus parvipinnis"
    ), consensus_rank = c("genus", "species"), consensus_reason = c("credible_node", 
    "credible_node"), is_resolved = c(FALSE, TRUE), consensus_posterior = c(0x1.e666666666668p-1, 
    0x1.d99999999999ap-1), consensus_confidence_score = c(NA_real_, 
    NA_real_), n_plausible = c(7L, 1L), tail_mass = c(0x1.3333333333333p-3, 
    0x1.34daedf7bfbfap-4), tail_pooled = c(TRUE, FALSE), unnamed_mass = c(0x0p+0, 
    0x0p+0), robust_lower_posterior = c(NA_real_, NA_real_), 
        consensus_limit = c("threshold", NA), lineage_conflict = c(NA_character_, 
        NA_character_), winner_prior = c(NA_real_, NA_real_), 
        winner_theta_mean = c(NA_real_, NA_real_), winner_likelihood = c(NA_real_, 
        NA_real_), winner_likelihood_cov = c(NA_real_, NA_real_
        ), winner_hypothesis_type = c("specific_candidate", "specific_candidate"
        ), winner_rank_expanded = c(FALSE, FALSE), winner_species_confusion_risk = c(NA_real_, 
        NA_real_), winner_genus_confusion_risk = c(NA_real_, 
        NA_real_), winner_family_confusion_risk = c(NA_real_, 
        NA_real_), winner_own_rank_confusion_risk = c(NA_real_, 
        NA_real_), best_identity = c(NA_real_, NA_real_), best_identity_rank = c(NA_character_, 
        NA_character_), poor_absolute_fit = c(NA, NA), consensus_confusion_risk = c(NA_real_, 
        NA_real_), primary_n_plausible_competitors = c(NA_integer_, 
        NA_integer_), consensus_n_plausible_competitors = c(NA_integer_, 
        NA_integer_), winner_has_occurrence_record = c(NA, NA
        ), consensus_prior = c(NA_real_, NA_real_), consensus_has_occurrence_record = c(NA, 
        NA), plausible_taxa = structure(list(c("Oligocottus snyderi", 
        "Clinocottus analis", "Oligocottus a", "Oligocottus b", 
        "Oligocottus c", "Oligocottus d", "Oligocottus e"), "Fundulus parvipinnis"), class = "AsIs"), 
        plausible_posteriors = structure(list(c(`Oligocottus snyderi` = 0x1.999999999999ap-1, 
        `Clinocottus analis` = 0x1.999999999999ap-5, `Oligocottus a` = 0x1.eb851eb851eb8p-6, 
        `Oligocottus b` = 0x1.eb851eb851eb8p-6, `Oligocottus c` = 0x1.eb851eb851eb8p-6, 
        `Oligocottus d` = 0x1.eb851eb851eb8p-6, `Oligocottus e` = 0x1.eb851eb851eb8p-6
        ), c(`Fundulus parvipinnis` = 0x1.d99999999999ap-1)), class = "AsIs"), 
        unreferenced_taxonomy_lookup = c(NA_character_, NA_character_
        ), likelihood_consensus_taxon = c(NA_character_, NA_character_
        ), likelihood_consensus_rank = c(NA_character_, NA_character_
        ), prior_role = c(NA_character_, NA_character_), likelihood_support = c(NA_real_, 
        NA_real_), consensus_hypothesis_type = c(NA, "specific_candidate"
        )), row.names = c(NA, -2L), report_params = list(cumulative_threshold = 0x1.ccccccccccccdp-1, 
        min_posterior = 0x1.999999999999ap-5, posterior_col = "posterior_point_est", 
        cross_phylum_eps = 0x0p+0), consensus_settings = list(
        rank_system = c("order", "family", "genus", "species"
        ), cumulative_threshold = 0x1.ccccccccccccdp-1, min_posterior = 0x1.999999999999ap-5, 
        posterior_col = "posterior_point_est", lookup_missing_taxonomy = FALSE, 
        backbone_id = NULL, species_reference = NULL, downrank_requires_candidate = TRUE, 
        group_priors = NULL, min_effective_records = 0x0p+0, 
        taxonomy_cache_dir = NULL, pool_tail = FALSE, unnamed_in_threshold = TRUE, 
        consensus_method = "credible_node", likelihood_consensus = TRUE, 
        robust_prior_s = 0x0p+0, cross_phylum_eps = 0x0p+0, reference_snapshot = NULL, 
        registry = NULL), class = "data.frame"), robust = structure(list(
        observation_id = "E2", consensus_taxon = "Fundulus", 
        consensus_rank = "genus", consensus_reason = "credible_node", 
        is_resolved = FALSE, consensus_posterior = 0x1.f17617b451abcp-1, 
        consensus_confidence_score = NA_real_, n_plausible = 1L, 
        tail_mass = 0x1.34daedf7bfbfap-4, tail_pooled = FALSE, 
        unnamed_mass = 0x0p+0, robust_lower_posterior = 0x1.e35cac91e6779p-1, 
        consensus_limit = "robust_prior", lineage_conflict = NA_character_, 
        winner_prior = 0x1.d09fc02447ddep-12, winner_theta_mean = NA_real_, 
        winner_likelihood = 0x1.5a1cac083126fp-4, winner_likelihood_cov = NA_real_, 
        winner_hypothesis_type = "specific_candidate", winner_rank_expanded = FALSE, 
        winner_species_confusion_risk = NA_real_, winner_genus_confusion_risk = NA_real_, 
        winner_family_confusion_risk = NA_real_, winner_own_rank_confusion_risk = NA_real_, 
        best_identity = NA_real_, best_identity_rank = NA_character_, 
        poor_absolute_fit = NA, consensus_confusion_risk = NA_real_, 
        primary_n_plausible_competitors = 1L, consensus_n_plausible_competitors = 0L, 
        winner_has_occurrence_record = TRUE, consensus_prior = NA_real_, 
        consensus_has_occurrence_record = NA, plausible_taxa = structure(list(
            "Fundulus parvipinnis"), class = "AsIs"), plausible_posteriors = structure(list(
            c(`Fundulus parvipinnis` = 0x1.d99999999999ap-1)), class = "AsIs"), 
        unreferenced_taxonomy_lookup = NA_character_, likelihood_consensus_taxon = "Fundulus", 
        likelihood_consensus_rank = "genus", prior_role = "agrees", 
        likelihood_support = 0x1.f2ce7422cb463p-1, consensus_hypothesis_type = "unreferenced_species"), row.names = c(NA, 
    -1L), report_params = list(cumulative_threshold = 0x1.ccccccccccccdp-1, 
        min_posterior = 0x1.999999999999ap-5, posterior_col = "posterior_point_est", 
        cross_phylum_eps = 0x0p+0), consensus_settings = list(
        rank_system = c("order", "family", "genus", "species"
        ), cumulative_threshold = 0x1.ccccccccccccdp-1, min_posterior = 0x1.999999999999ap-5, 
        posterior_col = "posterior_point_est", lookup_missing_taxonomy = FALSE, 
        backbone_id = NULL, species_reference = NULL, downrank_requires_candidate = TRUE, 
        group_priors = NULL, min_effective_records = 0x0p+0, 
        taxonomy_cache_dir = NULL, pool_tail = FALSE, unnamed_in_threshold = TRUE, 
        consensus_method = "credible_node", likelihood_consensus = TRUE, 
        robust_prior_s = 0x1p+0, cross_phylum_eps = 0x0p+0, reference_snapshot = NULL, 
        registry = NULL), class = "data.frame"), lca = structure(list(
        observation_id = "E1", consensus_taxon = "Oligocottus snyderi", 
        consensus_rank = "species", consensus_reason = "single", 
        is_resolved = TRUE, consensus_posterior = 0x1.999999999999ap-1, 
        consensus_confidence_score = NA_real_, n_plausible = 1L, 
        tail_mass = 0x1.3333333333333p-3, tail_pooled = FALSE, 
        unnamed_mass = 0x0p+0, robust_lower_posterior = NA_real_, 
        consensus_limit = NA_character_, lineage_conflict = NA_character_, 
        winner_prior = NA_real_, winner_theta_mean = NA_real_, 
        winner_likelihood = NA_real_, winner_likelihood_cov = NA_real_, 
        winner_hypothesis_type = "specific_candidate", winner_rank_expanded = FALSE, 
        winner_species_confusion_risk = NA_real_, winner_genus_confusion_risk = NA_real_, 
        winner_family_confusion_risk = NA_real_, winner_own_rank_confusion_risk = NA_real_, 
        best_identity = NA_real_, best_identity_rank = NA_character_, 
        poor_absolute_fit = NA, consensus_confusion_risk = NA_real_, 
        primary_n_plausible_competitors = NA_integer_, consensus_n_plausible_competitors = NA_integer_, 
        winner_has_occurrence_record = NA, consensus_prior = NA_real_, 
        consensus_has_occurrence_record = NA, plausible_taxa = structure(list(
            "Oligocottus snyderi"), class = "AsIs"), plausible_posteriors = structure(list(
            c(`Oligocottus snyderi` = 0x1.999999999999ap-1)), class = "AsIs"), 
        unreferenced_taxonomy_lookup = NA_character_, likelihood_consensus_taxon = NA_character_, 
        likelihood_consensus_rank = NA_character_, prior_role = NA_character_, 
        likelihood_support = NA_real_, consensus_hypothesis_type = "specific_candidate"), row.names = c(NA, 
    -1L), report_params = list(cumulative_threshold = 0x1.ccccccccccccdp-1, 
        min_posterior = 0x1.999999999999ap-5, posterior_col = "posterior_point_est", 
        cross_phylum_eps = 0x0p+0), consensus_settings = list(
        rank_system = c("order", "family", "genus", "species"
        ), cumulative_threshold = 0x1.ccccccccccccdp-1, min_posterior = 0x1.999999999999ap-5, 
        posterior_col = "posterior_point_est", lookup_missing_taxonomy = FALSE, 
        backbone_id = NULL, species_reference = NULL, downrank_requires_candidate = TRUE, 
        group_priors = NULL, min_effective_records = 0x0p+0, 
        taxonomy_cache_dir = NULL, pool_tail = FALSE, unnamed_in_threshold = TRUE, 
        consensus_method = "lca", likelihood_consensus = TRUE, 
        robust_prior_s = 0x0p+0, cross_phylum_eps = 0x0p+0, reference_snapshot = NULL, 
        registry = NULL), class = "data.frame")))

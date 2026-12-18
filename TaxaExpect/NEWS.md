# TaxaExpect (development version)

* Habitat trees (`TaxaHabitat::habitat_tree()`): `estimate_kernel_priors()`,
  `calibrate_kernel_bandwidth()` and `estimate_kernel_priors_from_counts()`
  take `site_mix` and `habitat_tree`; `condition_evidence_on_habitat()` takes
  `site_mix`; `generate_uncertain_habitat_evidence()` and
  `apply_undetected_evidence()` take `habitat_tree`. All are new last
  arguments defaulting to `NULL`, which reproduces the flat behaviour. With a
  tree, `site_habitat` may name several nodes, and a record is in the site's
  stratum when every node its label names lies at or under a site node
  (node ids, `" > "` paths and `"+"` site keys are all read). A record with
  no usable habitat weighs the share-weighted sum of the taxon's ratings when
  a `site_mix` is given.
* New `habitat_site_key()`: one label for a site described by several tree
  nodes (the top-most nodes, sorted, joined by `"+"`), used to label the
  priors and the samples of that site alike.
* A site of several tree nodes now runs through the whole kernel path. The
  fit records `site_key`, `habitat_tree` and `site_mix` in `$params`.
  `generate_undetected_diversity()` labels its singleton mirrors with the
  site key (it used the node vector and failed). `kernel_budget_sensitivity()`
  and `plot_theta_surface()` re-fit with the fit's tree, mix and habitat
  weights. `print()` and the plot label name the site by its key.
* `kernel_budget_sensitivity()` also re-fits with the fit's
  `habitat_levels` and `habitat_weights` without a tree, so a fit that
  counted unplaceable records at their habitat weight is reproduced. This
  CHANGES `kernel_budget_sensitivity()` results for flat fits made with
  `habitat_weights`: before, the re-fits silently dropped those records and
  `reproduces_fit` could be `FALSE`.

* `estimate_kernel_priors()` and `calibrate_kernel_bandwidth()` take
  `site_weight_col`, a per-record site weight in [0, 1] (for example from
  `TaxaHabitat::habitat_site_weights()`). `NULL`, the default, gives the
  unweighted fit exactly. The weight leaves the singleton and doubleton
  counts (`f1`, `f2`) on whole detections, and in calibration it weights the
  prediction only, never the held-out target.
* New `checklist_site_records()`: a site species checklist enters the prior as
  presence at the site, k records per taxon (k = its distinct independent
  sources; excluded codes such as molecular detections are dropped), with a
  genus entry split equally over its species in the local pool.
* `kernel_budget_sensitivity()` re-fits with the fit's `site_weight_col`;
  `plot_theta_surface()` refuses a site-weighted fit instead of drawing the
  unweighted field.

# TaxaExpect 1.0.0

* First public release.
* `generate_domestic_food_priors()` compares its species lists with the match
  list and the existing priors by a normalised name (the hybrid sign, case
  and spacing ignored) and, when `registry` is supplied, through the
  registry's accepted ids, so a synonym or a lumped spelling (e.g. *Citrus
  sinensis* under the Catalogue of Life's *Citrus aurantium*) is recognised.
  One-word list entries are genus rows (`taxon_name_rank = "genus"`); the
  "Capsicum spp" and "Zanthoxylum sp." entries are now the genera.
  Six list names that GBIF resolves under neither the GBIF Backbone nor the
  Catalogue of Life were corrected: *Diospyros digyna* → *D. nigra*, *Prunus
  dulcis* → *P. amygdalus*, *Piper methysticum* → *Macropiper methysticum*;
  *Citrus unshiu* and *Chenopodium ambrosioides* removed (*Citrus reticulata*
  and *Dysphania ambrosioides* are already listed); the genus entry *Aronia*
  removed (its species are listed).
* `generate_regional_proximity_evidence()` resolves a synonym to its ACCEPTED
  key (`TaxaTools::taxaid_gbif_accepted_key()`). A synonym's own key retrieves only the records filed under the synonym (Sardinops caeruleus: 519 of 201,197 occurrence records), so taxa matched through a synonym were under-represented before this change.
* `generate_regional_proximity_evidence()` resolves names against the
  session GBIF taxonomy.
* `generate_regional_proximity_evidence()` keeps resolved GBIF keys as
  character.
* Estimates theta priors -- each taxon's expected share of the detections at a
  site -- from occurrence records, for use by TaxaAssign.
* Weights occurrence points by distance from the site with a kernel
  estimator, with optional depth and habitat conditioning.
* Adds evidence layers for undetected diversity, regional proximity,
  iNaturalist ranges, invasive watch lists and domestic or food species.
* Reports how sensitive the result is to the kernel settings, and plots the
  prior surface behind it.
* With a frozen taxon registry, `condition_evidence_on_habitat()`,
  `estimate_kernel_priors()`, `estimate_kernel_priors_from_counts()`,
  `generate_undetected_diversity()`, `apply_undetected_evidence()` and
  `generate_domestic_food_priors()` (`registry =`, off by default) match a
  taxon to its habitat verdict and place rows on the taxonomic tree by registry
  identifier, so a name filed under a synonym is still matched and placed.
* Every `registry =` argument refuses a registry edited after
  `freeze_taxon_registry()`, as `attach_taxon_ids()` does, through the shared
  check `TaxaTools::registry_ids_for_names()` (error class
  `taxon_registry_invalid`).
* `generate_regional_proximity_evidence()` resolves names against the GBIF
  Backbone Taxonomy (`checklistKey`), so its keys are Backbone keys under any
  rgbif version, including rgbif 3.9.0 and later, whose default checklist is
  the Catalogue of Life Extended Release. A key that is not a Backbone integer
  is an error (class `taxaid_gbif_key_not_backbone`), not a species left
  unresolved. Name matching needs rgbif 3.8.4 or later.

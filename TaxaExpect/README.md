---
editor_options:
  markdown:
    wrap: 72
---

# TaxaExpect

Estimate spatially explicit Bayesian priors for expected species
composition: a multi-species distribution model in service of taxonomic
assignment. Part of the [TaxaID](../README.md)
ecosystem.

## Overview

An observation can easily match a similar but implausible species. Such
errors are usually caught afterwards by an expert, or prevented by
cutting the reference list down to known local species; both are slow,
and the second discards real candidates. Bayes' Theorem offers a third
way: quantify the prior plausibility of each candidate at the sampling
site and let the posterior weigh it against the match score. TaxaExpect
estimates those priors from occurrence records.

The prior is theta, a compositional share: the expected relative share
of a species reports at a site, P(a random legitimate detection =
species X), for example (fish A records) / (all fish records). Shares
sum to 1 across similar taxa in a model, which makes theta different
from the occurrence probability an occupancy model estimates (see Shared
detection effort, below, for the formal definition). In practice a
species with several nearby records has a theta orders of magnitude
higher than a similar species from another continent, and that
difference is enough to rescue species-level resolution that defensive
upranking would otherwise discard.

The records I use usually come from GBIF (Global Biodiversity
Information Facility; GBIF Secretariat, Copenhagen, Denmark) through
TaxaFetch, which also handles other providers and user-supplied tables.
The estimate is spatial: each species' theta is its kernel-weighted
share of the related records around the query site, with weight decaying
smoothly with distance and, optionally, with a covariate such as depth,
altitude or temperature, and stratified by habitat. Lightly sampled
sites shrink toward the surrounding region's composition instead of
returning nothing. The kernel bandwidth and the regional back-off are
chosen from the data by leave-one-block-out composition prediction
(`calibrate_kernel_bandwidth()`), not hand-set. Taxa never reported in
the study area are not treated as impossible: TaxaExpect prices a dark
diversity prior for them from a Good-Turing/Chao-anchored
presence-distance curve, so unrecorded diversity is expected to be
higher where sampling has been light.

Priors are organized into three branches (`prior_branch`):

-   `kernel_estimated`: species with kernel-weighted local occurrence
    evidence (direct estimate)
-   `resident_undetected`: species plausibly present but not locally
    recorded (singleton mirrors, a Good-Turing floor, and named
    claimants priced on a shared presence-distance curve)
-   `transport`: domestic/food/cultivar species and other non-resident
    presence hypotheses

The prior field can be mapped continuously over the study area with
`plot_theta_surface()`, which doubles as a species distribution surface
for each candidate taxon.

![Interactive prior-field map produced by `plot_theta_surface()`. The
surface is the estimator evaluated continuously across a lattice, not
one value per grid cell, so it shows how a species' expected share
changes across the region rather than only at the sampling site. Here
theta for the ochre star (*Pisaster ochraceus*) declines with latitude,
the hollow circle marks the focal site. Passing several taxa to `taxon`
adds the layer toggle at top right, so priors can be compared species by
species. The surface is clipped to a supplied search polygon via `mask`,
which is why it stops at the coast instead of painting
inland.](man/figures/PisasterTheta.png)

The figure is the interactive form of this function:
`plot_theta_surface(interactive = TRUE, covariate_at = 0, mask = )` with
three taxa passed to `taxon`, over the California intertidal kernel fits
and their cleaned occurrence records. The map states its own conditions,
which is how it can be checked against the code that drew it: the
subtitle reads `main_habitat: Marine | depth_m = 0 (held constant)`, and
a surface drawn without `covariate_at` says so instead.

## Assumptions

### Occurrence records are informative but biased

Occurrence data are sparse, uneven in effort, and skewed toward
accessible places and charismatic taxa, so priors derived from GBIF and
similar unstandardized sources are coarse. They remain useful because
the question they answer is comparative: which of several candidates
with similar match scores is plausible here. Distinguishing a locally
common species from one with no record within a thousand kilometres does
not need standardized effort. What the bias does affect is the absolute
share, which is why theta is best read within an observation rather than
as an estimate of abundance (see the pooling discussion below).

### Shared detection effort

TaxaExpect models relative reporting: the probability that a randomly
selected observation/report at a site belongs to a given species in a group.
The group denominator `n_total_at_site` is the total count of all "shared"
observations at a site and serves as the shared effort measure for every
taxon in the model.

All taxa in a particular model should be detected through a similar
sampling process. Combining taxa collected by very different methods
conflates effort: a phytoplankton cell count and a bird point-count
sighting are not comparable detections. Mixing them implies that
plankton-sampling effort informs expected bird relative abundance, which
is not true. The two surveys represent independent detection processes.

Clearly invalid pooling:

-   Phytoplankton cell counts + bird point counts
-   Fish from trawl surveys + vegetation transects
-   Arthropods from pitfall traps + bat vocalizations

Clearly valid pooling:

-   Fish species from a trawl survey
-   Bird species detected during point counts
-   Macroinvertebrate taxa from kick-net samples

The more similar the methods and taxa, the more valid the pooling.

This grouping is not automatic. `estimate_kernel_priors()` has no way to
tell, on its own, which taxa share a detection process. So if
`sampling_group_col` is unset, all taxa are pooled into a shared
denominator regardless of detection process, with no warning and no
error. Grouping must be done by 1) manually choosing similar taxa that
are sampled in similar ways, or 2) building separate models for each
survey type and passing the appropriate priors to TaxaAssign for the
relevant taxonomic hypotheses. Although grouping improves accuracy in
the prior, overly fine grouping reduces the effective sample size and
widens the standard deviations of the estimate.

The posterior per observation is more robust to group definitions than the
prior itself, because the posterior is renormalized within each observation
and an observation's candidates are usually related. Inaccuracies remain when
an observation's candidates come
from different detection processes (a marine and a terrestrial candidate for
the same read). If possible, avoid pooling highly dissimilar taxa sampled by
highly dissimilar methods.

## Installation

``` r
# Requires TaxaTools (foundation package)
devtools::install("path/to/TaxaTools")
devtools::install("path/to/TaxaExpect")
```

## Quick Start

``` r
library(TaxaExpect)

# 1. Calibrate the kernel bandwidth (and regional back-off m) by
#    leave-one-block-out composition prediction -- never hand-set.
calib <- calibrate_kernel_bandwidth(
  occurrence_data = occurrences,   # habitat-labelled occurrence records
  site_habitat    = "Marine",
  lambda_grid     = c(10, 25, 50, 100, 200)   # km
)
lambda_km <- calib$best$lambda_km

# 2. Estimate kernel priors at your site (kernel_estimated rows)
kernel_fit <- estimate_kernel_priors(
  occurrence_data = occurrences,
  site_lat        = 34.45,
  site_lon        = -120.47,
  site_habitat    = "Marine",
  lambda_km       = lambda_km
)

# 3. Add resident_undetected rows (singleton mirrors + Good-Turing floor)
undetected <- generate_undetected_diversity(kernel_fit)

# 4. Assemble the prior table for TaxaAssign
priors <- dplyr::bind_rows(kernel_fit$priors, undetected)

# 5. Explore the prior field
plot_theta_surface(kernel_fit, occurrence_data = occurrences,
                    taxon = "Girella nigricans")
```

### Reading values off a surface

A rendered surface is also data. `as.data.frame()` returns the whole
lattice as a long table (lon, lat, taxon, theta, n_eff, W), with masked
cells dropped, so "inside the polygon" comes for free.

``` r
r <- plot_theta_surface(kernel_fit, occurrence_data = occurrences,
                        taxon = c("Girella nigricans", "Pisaster ochraceus"))
grid <- as.data.frame(r)                  # one row per cell x taxon
```

## Key Functions

### Kernel pathway {#kernel-pathway}

Calibration:

-   `calibrate_kernel_bandwidth()`: choose the geographic bandwidth (and
    optional covariate bandwidth, and the regional back-off mass `m`) by
    leave-one-block-out composition prediction

Prior estimation:

-   `estimate_kernel_priors()`: site-centered kernel estimation of
    `kernel_estimated` priors (no grid required, no model fit)
-   `estimate_kernel_priors_from_counts()`: the same estimator and the
    same prior object from GBIF record counts in distance bands
    (`TaxaFetch::fetch_gbif_occurrence_counts()`) instead of records.
    This use of aggregated data may save time when individual records
    are too numerous to download. Both grouped and point records can be
    combined via `extra_occurrences`. No record-level habitat, covariate
    kernel or bandwidth calibration. One site per call: the bands are
    centered on a single site, so each site needs its own count fetch
    and fit; the records path downloads a polygon once and serves every
    site inside it (`estimate_kernel_priors()` per site,
    `TaxaAssign::combine_multisite_priors()` across them). Under the
    default habitat mode a taxon of any habitat enters a site's
    composition if the records put it within the bands, so a freshwater
    species can carry a small prior at a marine site: the prior is not a
    habitat filter and should not be read as one. Pass
    `"taxon_threshold"` with a `habitat_lookup` when habitat should
    constrain it. `main_habitat` on the returned rows records the site's
    habitat, not the taxon's, in both modes
-   `checklist_site_records()`: turn a checklist of taxa known at the
    site into occurrence records at the site coordinates, bound to the
    regional records before `estimate_kernel_priors()`
-   `habitat_site_key()`: the `main_habitat` label for a site with one
    or more habitat-tree nodes, built the same way for the priors and
    for the samples so `TaxaAssign::join_priors()` matches them
-   Only verified, independent records should raise a prior: stack them
    onto the occurrence table with `TaxaFetch::stack_occurrences()`,
    run `TaxaFetch::dedupe_occurrences()` (one row per species,
    calendar day and place) and re-estimate. GBIF `MACHINE_OBSERVATION`
    records are excluded by `TaxaFetch::filter_gbif_quality()` by
    default. See the TaxaFetch vignette, "Adding verified records to
    the prior"
-   `generate_undetected_diversity()`: singleton-mirror and global-floor
    `resident_undetected` priors from a kernel fit
-   `generate_presence_curve_evidence()` /
    `generate_user_specified_evidence()` +
    `apply_undetected_evidence(pricing = "curve")`: price named
    unobserved claimants (regional, watch-listed, or distance-clamped)
    on a shared presence-distance curve
-   `fit_regional_presence_curve()`: fit that presence-distance curve's
    `w_scale`/`d_half` from a study's own data, as a self-calibrating
    alternative to `generate_regional_proximity_evidence()`'s defaults
-   `generate_regional_proximity_evidence()`: evidence rows for taxa
    with no in-bbox occurrence record but a real GBIF record just
    outside the study area, priced by distance to that record
-   `generate_inat_range_evidence()`: evidence rows for taxa inside
    their iNaturalist range polygon, sharing the same evidence-mixture
    framework as the other generators
-   `generate_invasive_watch_evidence()`: evidence rows for a
    user-supplied invasive/nonindigenous watch list, at a flat chosen
    weight and confidence
-   `generate_uncertain_habitat_evidence()`: presence evidence for taxa
    whose nearby records all have unresolved habitat, so they are priced
    instead of dropped by the kernel estimator's habitat filter
-   `condition_evidence_on_habitat()`: multiply any evidence table's
    presence weights by each taxon's weight for the site habitat (from
    the cached LLM habitat lookup), floored at the zero-evidence clamp,
    so evidence obeys the same habitat stratification as the resident
    priors while habitat bleed survives in proportion. A weight that habitat
    conditioning reduces to zero is reported in `habitat_zeroed` and
    warned about, rather than being silently indistinguishable from a
    weight that was always zero
-   `generate_domestic_food_priors()`: `transport`-branch priors for
    domestic, food, and cultivar species

Taxon registry: `estimate_kernel_priors()`,
`estimate_kernel_priors_from_counts()`, `generate_undetected_diversity()`,
`apply_undetected_evidence()`, `condition_evidence_on_habitat()` and
`generate_domestic_food_priors()` take `registry =` (default `NULL`, joining
on names). With a frozen `TaxaTools::build_taxon_registry()` registry they
match a taxon to its habitat verdict and place rows on the taxonomic tree
by identifier, so a name filed under a synonym is still matched and placed;
the TaxaTools README describes the registry.

### External environmental layers and SDMs (not built in)

The Boettiger lab's GLEN server (`hexsdm`,
<https://github.com/boettiger-lab/glen-sdm>) publishes environmental
layers on an H3 hexagon grid. These include Bio-ORACLE ocean temperature,
salinity and seafloor depth at about 5.5 km. It also fits species
distribution models on request, in a terrestrial mode and a prototype
marine mode. Two uses fit TaxaExpect:

-   **A layer as the kernel covariate.** The covariate in
    `estimate_kernel_priors(covariate_col =)` is a value at a place: each
    record is compared with the site, as depth is now. A layer value read
    at each record's location and at the site can therefore serve as the
    covariate, and the layer can fill in a value for records that report
    none.
-   **Modelled suitability as an evidence weight.** A species' modelled
    suitability at the site is one value per species, so it is not a
    kernel covariate. It can weight that species' regional evidence in
    the same way `condition_evidence_on_habitat()` uses habitat weights.

Neither use is built in. Both change priors, so validate before use.
GLEN writes the results of every fit to a public bucket, so send it
published records only.

Diagnostics and reporting:

-   `plot_theta_surface()`: continuous prior-field map, evaluating the
    estimator on a lattice via FFT
-   `as.data.frame()` on a surface: the lattice as a long data frame
    (lon, lat, taxon, theta, n_eff, W)
-   `kernel_budget_sensitivity()`: reports how the Good-Turing budget
    behind `theta_present` moves across counting radius/bandwidth
    choices
-   `report_priors()`: generate report section for `assemble_report()`

## Statistical Methods

TaxaExpect's kernel pathway prices each species' prior as its
kernel-weighted share of occurrence records in the focal-habitat
stratum, shrunk toward the regional composition by `m` pseudo-records (a
Dirichlet back-off):

```
theta_i = (c_i * s + m * p_i) / (n_eff + m)
```

where `c_i` is species i's summed distance-weighted record count
(`w_r = exp(-d_r/lambda_km)`, optionally multiplied by a covariate
factor such as depth), `s = n_eff / W` is an effective-scale factor,
`p_i` is the unweighted regional (habitat-stratified) record share, and
`n_eff = W^2 / sum(w_r^2)` is the Kish (1965) effective sample size of
the weighted neighborhood. `alpha = c_i*s + m*p_i` and
`beta = (n_eff + m) - alpha` are the row's Beta parameters directly: no
delta-method back-transformation, no phi cap/floor, no Jeffreys fallback
are needed, since `alpha`/`beta` are built from non-negative counts and
pseudo-counts by construction and cannot produce the boundary
pathologies a link-scale model can. `lambda_km` (and, if used, a
covariate bandwidth and `m`) is chosen from data by
`calibrate_kernel_bandwidth()`'s leave-one-block-out composition
prediction, never hand-set.

For undetected species, a Good-Turing/Chao-anchored presence-distance
curve (`apply_undetected_evidence(pricing = "curve")`) prices each named
claimant as a two-point presence mixture, `theta = w * theta_present`,
where `theta_present` is the neighborhood's own observed singleton mean
and `w` comes from the claimant's distance to its nearest occurrence
record (or, for iNaturalist range evidence, from independent
verification).

Why doesn't TaxaExpect model on a grid? Leave-one-block-out testing,
holding out blocks of occurrence records and scoring composition
predictions against them by multinomial log-loss, found that single-cell
GLMM prediction scored worse than ignoring space entirely, while the
kernel estimator beat both regional pooling and the single-cell
predictor at every bandwidth tested. On real Great Lakes data, the
kernel estimator achieved 564 species co-detections and 0.868 precision,
compared to 237 and 0.748 for a single-cell GLMM baseline (independently
validated against a held-out checklist).

For the full statistical derivation, assumptions, and references, see
[`inst/TaxaExpect_supplemental_methods.md`](inst/TaxaExpect_supplemental_methods.md).

## Part of TaxaID

TaxaExpect receives habitat-annotated occurrence data from TaxaHabitat
and produces spatially-explicit priors for TaxaAssign (posterior
computation).

Ecosystem: TaxaFetch -\> TaxaHabitat -\> TaxaExpect -\> TaxaAssign

See the [TaxaID README](../README.md) for
ecosystem overview and installation instructions.

## Citation

Lafferty, K.D., TaxaID: A modular R ecosystem for Bayesian taxonomic
assignment: U.S. Geological Survey software release,
<https://doi.org/10.5066/P16BWWPS>.

## Software Requirements

-   R (\>= 4.1.0; R Core Team 2025)
-   TaxaTools (foundation package)
-   TaxaFetch, TaxaHabitat (for fetching and habitat-labeling occurrence
    records upstream of the kernel pathway; in Suggests)

All dependencies are declared in the DESCRIPTION file and installed
automatically.

## AI use and disclaimers

AI-assisted coding tools (generative AI) were used to develop this
package: Anthropic
Claude models (Opus 4.6, 5 and 5.5; Sonnet 4.6, 5 and 5.5; Fable 5, 5.1
and 5.2; Haiku 5.5) through Claude Code (Anthropic PBC, San Francisco, California),
from 20 May 2026 to 30 December 2026, for code, tests, documentation and
review. The root README gives each model and the dates it was used. All code was reviewed, tested and validated by
the author to ensure correctness and reproducibility, and was also
subject to a human code review.

Any use of trade, firm, or product names is for descriptive purposes
only and does not imply endorsement by the U.S. Government.

## References

Chao, A. (1984). Nonparametric estimation of the number of classes in a
population. *Scandinavian Journal of Statistics*, 11(4), 265--270.

Good, I.J. (1953). The population frequencies of species and the
estimation of population parameters. *Biometrika*, 40(3-4), 237--264.

Kish, L. (1965). *Survey Sampling*. New York: Wiley.

R Core Team (2025). R: A Language and Environment for Statistical
Computing. V.4.5.2. R Foundation for Statistical Computing, Vienna,
Austria. <https://www.r-project.org>

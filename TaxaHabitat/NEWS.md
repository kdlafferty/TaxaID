# TaxaHabitat (development version)

* New `habitat_site_weights()`: per-record weights for a site prior, a taxon's
  summed score over the site's habitat parts, floored at
  `min(0.05, smallest positive score)`, with the median used for a taxon the
  lookup does not score. With `local_radius_km` and `site_coords`, a record
  within that radius of any site location keeps weight 1 (coordinate
  uncertainty at most the radius, or missing).
* New `apply_habitat_overrides()`: applies analyst overrides to a habitat
  lookup after the LLM. Listed parts take the override weights, the taxon's
  other parts are rescaled to fill the remainder, compound labels are
  re-derived, and every change is logged on the result.

# TaxaHabitat 1.0.0

* First public release.
* Assigns habitat classifications to occurrence records against a scheme the
  caller supplies, using LLM prompts, with an on-disk cache keyed to the
  question asked rather than to the name alone.
* Performs spatial quality control against a coastline layer and GEBCO
  bathymetry, and fills habitats the consensus left unresolved from point
  geography.
* Flags records whose coordinates fall on museums, universities and other
  institutions, and supports interactive review of flagged points.
* Produces habitat-annotated, spatially screened records for TaxaExpect.

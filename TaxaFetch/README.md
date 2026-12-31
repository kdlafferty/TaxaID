---
editor_options:
  markdown:
    wrap: 72
---

# TaxaFetch

Taxonomic assignments are more accurate when they consider which species
are plausible at the sampling location. Without this context,
classifiers frequently assign detections to ecologically implausible
taxa. TaxaFetch compiles species occurrence records from multiple
sources: GBIF (Global Biodiversity Information Facility; GBIF
Secretariat, Copenhagen, Denmark), DataONE (Data Observation Network for
Earth; University of New Mexico, Albuquerque, New Mexico), and BioTIME
(database maintained by the University of St Andrews, St Andrews,
Scotland, United Kingdom). It can search the published literature for
species records. And it can also extract records from uploaded PDFs.
TaxaFetch then combines occurrence records and standardizes them into a
format for downstream habitat assignment (TaxaHabitat) and prior
estimation (TaxaExpect).

## Data Sources

| Source | Function | What it provides |
|------------------------|------------------------|------------------------|
| GBIF | `fetch_gbif_occurrences()` | Global occurrence records via download API |
| GBIF | `fetch_gbif_occurrence_counts()` | Per-species record counts in distance bands around a site, without downloading records |
| DataONE | `fetch_dataone_occurrences()` | Ecological datasets from DataONE repositories |
| BioTIME | `read_biotime_study()` | Time-series biodiversity data |
| Literature | `search_literature()` | OpenAlex (operated by OurResearch, a nonprofit organization) scholarly search + PDF download |
| PDFs | `extract_pdf_text()` | Extract occurrence data from published PDFs |
| iNaturalist | `fetch_inat_occurrence_counts()`, `check_inat_range()` | Local observation counts and known-range checks via the iNaturalist API |

**Other GBIF access routes considered.** TaxaFetch reaches GBIF through
`rgbif`: the direct search API for small queries and the asynchronous
download API for large ones, which also returns a citable DOI for every
query. We compared this with the GBIF GeoParquet mirror on Source
Cooperative, queried with DuckDB through the `gbifdb` package. Querying
the mirror remotely (`gbifdb::gbif_remote()`) was about ten times slower
than TaxaFetch. Querying a local copy (`gbifdb::gbif_local()`) took
about three quarters of TaxaFetch's time, but first needed a one-time
download of 120-150 GB, about two days. TaxaFetch therefore keeps the
`rgbif` route. A user who already holds a local snapshot can still use
it for exploratory queries, but such records carry no download DOI.

## Installation

``` r
# Requires TaxaTools (foundation package)
devtools::install("path/to/TaxaTools")
devtools::install("path/to/TaxaFetch")
```

## Quick Start

``` r
library(TaxaFetch)

# 1. Define a bounding box (Southern California coast)
bbox <- make_bbox_wkt(lat = 34.0, lon = -119.25, radius_deg = 0.5)

# 2. Get GBIF taxon keys from verified names, with full hierarchy context
#    to avoid homonym errors
hierarchy_df <- data.frame(
  genus   = c("Fundulus", "Atherinops"),
  species = c("Fundulus parvipinnis", "Atherinops affinis")
)
keys <- get_keys_from_context(hierarchy_df)

# 3. Fetch GBIF occurrences
gbif_data <- fetch_gbif_occurrences(keys = keys$usageKey, geometry = bbox)

# 4. Filter to high-quality records
filtered <- filter_gbif_quality(gbif_data, max_coord_uncertainty = 500)

# 5. Stack multiple sources into one table
all_data <- stack_occurrences(gbif = filtered)
```

## Key Functions

GBIF pipeline:

-   `make_bbox_wkt()`: create a WKT bounding box for spatial queries
-   `get_keys_from_context()`: resolve taxon names to GBIF usage keys
-   `lookup_gbif_taxa()`: match names against GBIF's session taxonomy
    (the Catalogue of Life by default) with every
    identifier (own key, accepted key, the key at each rank), for
    `TaxaTools::build_taxon_registry()`
-   `fetch_gbif_occurrences()`: download occurrence records
-   `get_gbif_occurrences()`: unified entry point that picks between
    `fetch_gbif_occurrences()` (small queries) and
    `download_gbif_occurrences()` (large queries) based on the number of
    keys, and standardizes both paths to one column contract
-   `filter_gbif_quality()`: remove low-quality records. Its default
    `basis_keep` (human observations, living and preserved specimens)
    excludes GBIF `MACHINE_OBSERVATION` records, which are identified
    only by a machine and must not raise a prior; they are counted in a
    message and listed in `removed_records`
-   `pool_family_keys()`: each genus's family key from GBIF's own
    classification in the session taxonomy, so the pool is requested by
    the families GBIF's occurrence index files records under (under the
    Catalogue of Life a family name from the match lineage can miss the
    genus). A genus placed only above genus rank is retried with its
    `lineage_family`, one with no family entry is requested by its own
    genus key (`ok_genus_key`), and one with no genus-rank match is
    placed from up to three of its binomials (`species` column).
    A genus GBIF matches only FUZZY (another spelling) is not placed
    by default (status `"fuzzy_match"`, listed in
    `attr(, "pool_family_fuzzy")`); `accept_fuzzy = TRUE` places it.
    Unplaced genera are kept and listed in a warning
-   `check_pool_family_coverage()` / `check_pool_genus_presence()`:
    check, before and after the download, that the pool covers every
    genus GBIF holds records for in the pool's geometry
-   `plan_gbif_fetch()`: size the pull with a few count-only requests
    and price the records path (download every record) against the
    counts path (`fetch_gbif_occurrence_counts()`, feeding
    `TaxaExpect::estimate_kernel_priors_from_counts()`); cost grows with
    records on the first and with species on the second. The counts path
    is priced for one site; a multi-site study should compare one
    records download against as many count fetches as it has sites

DataONE pipeline:

-   `search_dataone()`: find datasets by taxon and location
-   `harvest_dataone_catalog()`: build a dataset catalog with LLM
    screening
-   `build_geo_prompt()` / `parse_geo_screening_response()`: build and
    parse an LLM prompt asking whether each dataset's location falls
    within a bounding box
-   `build_taxon_screen_prompt()` / `parse_taxon_screening_response()`:
    build and parse an LLM prompt asking whether each dataset plausibly
    contains records for a target taxonomic group
-   `screen_eml_columns()`: pre-screen candidates by checking their EML
    metadata for bounding-box overlap and latitude, longitude, and
    species columns
-   `preview_dataone_occurrences()`: check dataset size, a sample taxon
    name, and bounding-box coverage before a full download
-   `describe_dataone_package()`: a dry run listing a package's tables
    and how they join
-   `fetch_dataone_occurrences()`: download and standardize occurrence
    tables. A table larger than the download cap (option
    `TaxaFetch.d1_max_bytes`) is skipped loudly: a message, a warning of
    class `taxaid_dataone_table_too_large`, and a row in the result's
    `"skipped_too_large"` attribute

Literature + PDF pipeline:

-   `search_literature()`: OpenAlex scholarly search
-   `download_literature_pdfs()`: batch PDF download
-   `extract_pdf_text()`: section-aware text extraction
-   `screen_pdf_structure()`: LLM-based relevance screening
-   `build_pdf_extract_prompt()` / `parse_pdf_extract_response()`: LLM
    data extraction
-   `call_api_pdf()`: send selected PDF pages as images to a
    vision-capable LLM and return its raw response

Combining sources:

-   `stack_occurrences()`: row-bind sources into a single standardized
    table
-   `dedupe_occurrences()`: remove duplicate occurrence records, by an
    exact `gbifID` match and by a species x calendar day x location match
-   `report_fetch()`: summarize data acquisition for reports

## API Keys

TaxaFetch uses GBIF credentials for occurrence downloads and OpenAlex
for literature search. See the TaxaTools [API Setup
vignette](../TaxaTools/vignettes/api-setup.Rmd) for configuration.

## Cache

Large downloads take time, so if they fail, repeating them wastes time.
For this reason, `download_gbif_occurrences()`,
`fetch_gbif_occurrences()`, and `check_geographic_outliers()` all cache
to a persistent, per-user directory
(`tools::R_user_dir("TaxaFetch", "cache")`) so re-running the same query
skips the GBIF wait. GBIF download zips in particular can be
multi-gigabyte and are cached permanently, with no automatic expiration.
But to avoid filling up your hard drive, re-running a query with
`overwrite = TRUE` replaces the cached zip (with `allow_prompts = TRUE`,
asking for confirmation first in an interactive session), but otherwise
nothing is automatically cleared. If GBIF itself refuses the download
request (a transient 5xx), the request is retried with backoff, and with
`overwrite = TRUE` a verified cached zip for the identical query is used
instead, with a warning, never silently. So a long run does not die at
the fetch step (`on_submit_failure = "error"` fails instead).

`taxafetch_clear_cache()`: report or prune this package's cache; the
shared signature and the cross-package
`TaxaTools::taxaid_cache_report()` are described in the TaxaID README's
Caching and resources section. `download_gbif_occurrences()` also
reports the cache's total size after every run; once it passes
`cache_prompt_mb` (5 GB by default) it offers to clear it in an interactive
session that was passed `allow_prompts = TRUE`, and otherwise prints the
commands that would.

## Vignettes

-   [Data Acquisition](vignettes/data-acquisition.Rmd): end-to-end guide

## Part of TaxaID

TaxaFetch is the data acquisition layer in the TaxaID ecosystem. Its
output feeds into TaxaHabitat (habitat assignment) and TaxaExpect (prior
estimation).

Ecosystem: TaxaTools -\> TaxaFetch -\> TaxaHabitat -\> TaxaExpect -\>
TaxaAssign

See the [TaxaID README](../README.md) for
ecosystem overview and installation instructions.

## Citation

Lafferty, K.D., TaxaID: A modular R ecosystem for Bayesian taxonomic
assignment: U.S. Geological Survey software release,
<https://doi.org/10.5066/P16BWWPS>.

## Software Requirements

-   R (\>= 4.1.0; R Core Team 2025)
-   TaxaTools (foundation package, installed first)
-   rgbif (Chamberlain et al. 2025; for GBIF occurrence queries)
-   An Application Programming Interface (API) key is needed for
    literature screening and PDF extraction (Anthropic Claude, Google
    Gemini, OpenAI, or local Ollama, see TaxaTools)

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

Chamberlain, S., Barve, V., Mcglinn, D., Oldoni, D., Desmet, P.,
Geffert, L. and Ram, K. (2025). rgbif: Interface to the Global
Biodiversity Information Facility API. R package.
<https://CRAN.R-project.org/package=rgbif>

R Core Team (2025). R: A Language and Environment for Statistical
Computing. V.4.5.2. R Foundation for Statistical Computing, Vienna,
Austria. <https://www.r-project.org>

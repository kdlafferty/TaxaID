---
editor_options:
  markdown:
    wrap: 72
---

# TaxaTools

Shared taxonomic-name and LLM-provider utilities for the
[TaxaID](../README.md) ecosystem. Every other
TaxaID package imports TaxaTools; it has no dependency on any of them,
which makes it the ecosystem's foundation package. It can also be used
standalone for cleaning and verifying taxon name lists, resolving
synonyms across backbones, or calling an LLM from a plain R script with
no other TaxaID package installed. Use it to LLM-boost your R code!

TaxaTools solves three largely independent problems that every
downstream package needs solved consistently:

-   Taxonomic names arrive messy and inconsistent. Field data sheets,
    GenBank records, and citizen-science exports spell the same species
    differently, encode binomials as `Genus_epithet`, attach author
    citations, or use a synonym one backbone has since retired. For
    these reasons, `verify_taxon_names()`, `clean_taxon_names()`,
    `change_backbone()`, and their companion functions reconcile names
    against a chosen taxonomic backbone (GBIF; NCBI, the National Center
    for Biotechnology Information, U.S. National Library of Medicine,
    National Institutes of Health, Bethesda, Maryland; WoRMS, the World
    Register of Marine Species, Flanders Marine Institute (VLIZ),
    Ostend, Belgium; Catalogue of Life, hosted by Naturalis Biodiversity
    Center, Leiden, Netherlands; or ITIS, the Integrated Taxonomic
    Information System). This makes it possible to join species lists
    from different sources (such as when combining priors and
    likelihoods to generate posteriors). Original names can be kept to
    maintain connections with the source data.
-   Every LLM-calling function in the ecosystem uses one interface.
    TaxaHabitat's habitat assignment, TaxaAssign's context inference,
    and TaxaFlag's expert review all submit custom prompts to
    a language model and none of them should have to know which provider
    is configured. `call_api()` dispatches to Anthropic Claude, Google
    Gemini, OpenAI, Azure OpenAI, or a local Ollama model behind one
    signature, auto-detected from whichever API key is present in
    `~/.Renviron`. Because these LLMs are constantly evolving, this
    aspect of the package is designed to be neutral with respect to
    model names where possible, though new models may still require
    updates to these functions.
-   Several functions are reused and repackaged in different downstream
    packages. Barcode/primer registries, common-name lookup, on-disk
    cache management, report-text drafting, and a shared interactive
    spatial gadget exist because more than one downstream package needed
    the same small piece of infrastructure and duplicating it would have
    let the copies drift.

## Function Inventory

### Taxonomy verification and cleaning

| Function | Purpose |
|----|----|
| `verify_taxon_names()` | Verify names against a taxonomic backbone via the Global Names Verifier API (batched). Returns `matched_name`, `matched_rank`, `is_synonym`, `classification_path`, `score`. Prefers a backbone's currently-accepted name over a retired synonym. A name is not a key: on the NCBI path (`backbone_id = 4`) one string can match several unrelated nodes, so `input_rank` lets a caller say which rank each name is meant at and the match is taken when exactly one candidate carries it; `lineage` is the second disambiguator, gating a match at another rank on whether the returned lineage agrees; otherwise the name is reported as ambiguous rather than guessed, and `decisions` records a choice. With `cache_dir`, only answers are cached -- a lookup that failed is never written, so a non-answer cannot be served as one. |
| `clean_taxon_names()` | Normalise, deduplicate, and filter a character vector of names: drops NA, non-capitalized, abbreviated, and bracket-artefact entries; converts underscore-encoded binomials (`Genus_epithet`, common in Jonah Ventures/SILVA output) to space-separated form. |
| `create_taxon_names()` | Add `taxon_name`/`taxon_name_rank` columns to a data frame from separate rank columns (most-specific non-NA rank wins). A rank value that is blank or whitespace-only counts as absent, not as a name, so an empty cell cannot be reported as the finest rank present. A non-blank value is left exactly as supplied. |
| `change_backbone()` | Reshape `verify_taxon_names()` output into wide rank columns, renaming source/translated name columns. |
| `fill_higher_ranks()` | Given species binomials, look up higher ranks via a priority chain: local lookup tables, then a primary backbone, then a fallback backbone. `fill_ranks` chooses which ranks to fill (`"family"` by default) and `input_rank` says which rank each supplied name is meant at, with `lineage` available as the second disambiguator; `record_source` adds a `<rank>_source` column saying where each value came from. A fallback value is accepted only if the primary placed that genus and the two lineages do not contradict each other at phylum, so a genus the primary cannot place is refused rather than trusted; rejected and ambiguous genera are named in a warning. Empty input returns the documented zero-row table rather than failing, so a workflow loop survives its emptiest marker. |
| `escalate_taxonomic_rank()` | Broaden a taxon to the next coarser rank (genus -\> family -\> order) when nothing exists at the current rank, e.g. a singleton with no reference sequences at species level. |
| `parse_classification_path()` | Extract one rank's value from the pipe-delimited classification columns `verify_taxon_names()` returns. |
| `find_taxonomy_conflicts()` | Detect higher-rank inconsistencies in a taxonomy table (e.g. one genus mapped to two different families). |
| `is_plausible_binomial()` | Filter out `"sp."`, `"cf."`, `"aff."`, uncultured/environmental labels, and other non-binomial names. |
| `to_faire()` | Export a TaxaID match/likelihood/posterior table to FAIRe checklist column conventions. |
| `fetch_worms_attributes()` | Look up taxa in the World Register of Marine Species (WoRMS) by name and return curated attributes: the multi-label marine/brackish/freshwater/terrestrial habitat flags, AphiaID, accepted name, taxonomic status, WoRMS classification, and optionally NCBI taxon id and an introduced-species flag. |
| `resolve_ncbi_taxid()` | Resolve a taxon name to one disambiguated NCBI taxonomy id: a name is not a key, since NCBI can hold several nodes with the same name in unrelated lineages, and a plain name-based search silently resolves to whichever node the service prefers. Disambiguates using the caller's own declared rank first, then containment in the caller's own known higher-rank lineage. |
| `check_lineage_agreement()` | A cheap, no-API-call guard: given what a caller declared about a taxon's own higher-rank lineage and what a name-based fetch actually returned for it, decides whether the two share a clade (the same organism reclassified, or an exact match) or share nothing (a likely homonym). |
| `build_taxon_registry()` | Resolve every name a run uses, once, to an identifier under one key authority (by default the session taxonomy's: the Catalogue of Life, `key_backbone_id = 1`, or the GBIF Backbone, 11, under `options(TaxaID.gbif_taxonomy = taxaid_gbif_taxonomy("backbone"))`), recording how each name got there (accepted, synonym, gender variant, run-local, ...). Occurrence-pool keys come first; a name the pool holds under two or more keys, or whose pool key disagrees with the lookup, is reported, and `tiebreak` can decide it by GBIF's own match and then by authorities' lineages. |
| `freeze_taxon_registry()` | Fix the registry's contents before any table is joined; after the freeze an unknown name is an error. |
| `attach_taxon_ids()` | Add a `taxon_id` column and the registry's stamp to a table, from its verbatim name column. |
| `join_by_taxon()` | Join two stamped tables on `taxon_id` only, refusing an unstamped table, two different registries, or a name column in the key, and reporting the rows on each side with no partner. |
| `taxon_in()` | Membership of identifiers in a set of identifiers, never of names. |
| `parent_at()` | The ancestor identifier of each taxon at a given rank, from the registry's tree. The registry tree holds the ranks on the key authority's own classification paths: under the GBIF Backbone its seven major ranks (kingdom to species); under an authority whose paths carry intermediate ranks (WoRMS, for example) those too. A rank the authority's path does not carry gives `NA` from `parent_at()`; such ranks come only from the caller's own lineage columns, which pass through unchanged. |
| `check_taxon_registry()` | The guard: lists every identifier reached by two or more names with the declared relationship, and reports undeclared merges, ambiguous pool keys, a taxon twice in one observation, and table lineages that contradict the registry (a family or order difference is listed, a genus difference is an error). |
| `registry_ids_for_names()` | The one check every `registry =` argument runs before it reads a registry: the registry must be frozen and unedited since the freeze, and each table passed must carry this registry's stamp; any failure is an error of class `taxon_registry_invalid`. Optionally resolves names to identifiers under one of three rules (`"names"`, `"names_then_accepted"`, `"names_or_accepted"`), each fixed by what the caller's names are. No rule guesses: a name with no single id is `NA` and is listed in the result's `"unresolved"` attribute. |

### Session taxonomy and GBIF keys

The session taxonomy defaults to the Catalogue of Life Extended Release, the
checklist GBIF serves; `options(TaxaID.gbif_taxonomy = taxaid_gbif_taxonomy("backbone"))`
reproduces GBIF Backbone keys.

| Function | Purpose |
|----|----|
| `taxaid_gbif_taxonomy()` | The one source of the GBIF checklist key (`checklistKey`) TaxaID sends to GBIF. A GBIF taxon key means something only together with the checklist it came from. |
| `taxaid_col_search()` / `taxaid_col_release()` | Search the Catalogue of Life release GBIF serves (through ChecklistBank) for a name at a rank, and report that release. |
| `taxaid_col_classification()` | Each Catalogue of Life id's own name and rank, with its kingdom to genus, from ChecklistBank (GBIF's species API answers only Backbone keys). |
| `taxaid_gbif_accepted_key()` | The GBIF key to use for a matched name: the accepted key for a synonym or misapplied name, since an occurrence search by a synonym's own key returns only the records filed under the synonym. |
| `taxaid_key_provenance()` / `taxaid_check_key_provenance()` / `taxaid_save_keys()` / `taxaid_read_keys()` | Record which taxonomy keys came from whenever they are written to a file, and check that record when they are read back (a Backbone key and a Catalogue of Life id can look alike). |

### Name links across sources

| Function | Purpose |
|----|----|
| `taxaid_name_links()` | Group the names one taxon carries across the reference library, the occurrence pool and survey lists. Links come from the Catalogue of Life release GBIF serves, the reference authority (NCBI, iNaturalist, eBird/Clements or a user crosswalk), specialist checklists asked only when the Catalogue of Life's answer is weak, and a decisions table. Cross-family and cross-phylum or cross-kingdom links are not followed (a warning and a `conflicts` row; a decided lump still links them), and a placeholder name ("Aus sp. 2", "gen. n.", voucher codes) never makes a link or labels a group. Every link records its source and version; offline, the run says which sources were missing. |
| `taxaid_specialist_sources()` | The default specialist checklists, chosen per name by its higher taxon (WoRMS; ChecklistBank datasets for fungi and birds). Edit the table to add or replace lists. |
| `taxaid_name_label()` | The label each name takes under the run's name groups; compare labels instead of names in a join. A name in no group is returned unchanged. |
| `taxaid_link_names()` | Relabel a table's name column to its name groups, keeping the name as it arrived in `<name_col>_verbatim`. |
| `taxaid_split_prior_mass()` | Pool a group's prior mass within each cell (e.g. site and habitat) and split it among the group's candidates (evenly by default, or by own records where a decision row says so); mass is conserved per group per cell. |
| `taxaid_split_detector()` | Report names that have references but no occurrences in a family where another name has occurrences but no references: a possible split no link source records. Report only; needs no network. |

The groups reach four functions through `name_groups =` (default `NULL`,
names as given): `TaxaLikely::classifier_validation_to_raw_df()`,
`TaxaLikely::evaluate_likelihoods()`, `TaxaLikely::add_mimic_candidates()` and
`TaxaAssign::posterior_consensus()`.

### LLM provider interface

| Function | Purpose |
|----|----|
| `call_api()` | Generic dispatcher: one prompt string (plus optional images) to whichever provider is configured. Handles Anthropic, Gemini, and any OpenAI-compatible endpoint (OpenAI, Azure OpenAI, Ollama). Attaches token-usage and provider/model attributes to the response. `temperature` is optional and defaults to `NULL`, which sends no temperature field at all and so keeps each provider's own default -- deliberately, because some current models reject the parameter outright. |
| `call_anthropic_api()`, `call_gemini_api()`, `call_openai_api()`, `call_azure_openai_api()`, `call_ollama_api()` | Thin provider-specific wrappers around `call_api()`, kept for direct use. |
| `prompt_api()` | Multi-chunk prompt dispatcher; default `llm_fn` read from `getOption("TaxaID.llm_fn")`. |
| `prompt_manual()` / `read_llm_response()` | Write a prompt to a file for manual submission via a web interface, then read the saved response back in: for workflows without a paid API key. |
| `token_usage()` / `reset_token_usage()` | Per-call, per-function, per-provider, or per-session token accounting; optional cost estimate. |
| `%||%` | Null-coalescing operator, exported for every downstream package to import. |
| `list_models()` | Show the model name each tier (`fast`, `mid`, `top`) resolves to for each provider with an API key set, and whether the assignment came from a session pin, live discovery, or the bundled fallback. |
| `refresh_models()` | Query each provider's models endpoint for its latest available models, assign `fast`/`mid`/`top` tiers, and save the result to the local persistent cache; only providers with an API key set are queried. |
| `set_model()` | Pin a specific model version for the current session, overriding dynamic tier resolution, so a result can be reproduced regardless of what a provider currently returns as latest. |
| `register_provider()` | Register a custom OpenAI-compatible provider so `list_models()`, `refresh_models()`, and `set_model()` work with it alongside the built-in providers; picked up automatically by `call_openai_api()` when its `base_url` matches. |

In an interactive session, `library(TaxaTools)`'s `.onAttach()` scans
`~/.Renviron` for API keys (priority: Anthropic \> Gemini \> OpenAI \>
Azure OpenAI) and sets `options(TaxaID.provider = <detected provider>)` and
`options(TaxaID.llm_fn = call_api)` automatically, so no downstream function
needs its own provider-detection logic. Rscript and other non-interactive sessions
skip this: pass `provider =` explicitly or set the option yourself.

### Lower-cost and free LLM routes

Any endpoint that speaks the OpenAI Chat Completions format works
through `register_provider()` with no code changes. `call_api()` then
posts to `base_url` + `/v1/chat/completions`, so give `base_url` without
the trailing `/v1`, and name the model explicitly:

``` r
# National Research Platform (free for US nonprofit research and
# education; open-weight models; key from the NRP portal)
register_provider("nrp", api_key_var = "NRP_API_KEY",
                  base_url = "https://ellm.nrp-nautilus.io")
call_api("What phylum do sea urchins belong to?", provider = "nrp",
         model = "gpt-oss")

# OpenRouter (one key for many providers' models, at the providers' prices)
register_provider("openrouter", api_key_var = "OPENROUTER_API_KEY",
                  base_url = "https://openrouter.ai/api")
```

A campus gateway with an OpenAI-compatible API, such as the UC Santa
Barbara AI Commons, registers the same way with its own base URL. For a
local model, `call_ollama_api()` is built in.

Check each provider's own documentation for its current endpoint, models
and terms; TaxaID has not validated these routes against its reference
runs. Three cautions apply:

-   **A different model gives different answers.** An LLM step (habitat
    lookup, expert review, reference-accession screen) run on another model is a
    different method. Compare its output with a run on your usual model
    before relying on it. Habitat weights feed the priors, so changing
    the habitat model changes calls.
-   **Leave `temperature` at `NULL`** unless the model is known to
    accept it. Some reject the field outright.
-   **Gateway time limits.** A gateway that cuts requests off after a
    short time (30 seconds, for example) can fail calls from models that
    think at length before answering. Use a smaller prompt, a faster
    model, or a direct provider key for those steps.

### Rank and barcode utilities

| Function | Purpose |
|----|----|
| `standard_ranks` / `extended_ranks` | Canonical rank vectors (kingdom through species; extended adds subspecies/variety/form). |
| `detect_ranks()` | Auto-detect which rank columns exist in a data frame. |
| `barcode_length_defaults` | Named list of barcode markers (12S/16S/COI/cytb/ITS/rbcL/matK/trnL/...) to expected amplicon-length ranges. |
| `resolve_barcode_lengths()` | Resolve a min/max bp window from one or more `barcode_term` values. |
| `barcode_primer_defaults` | Named list of specific primer variants (e.g. `"mifish-u"`, `"coi-leray"`) to `list(fwd, rev, amplicon_range)`, each verified against literature and a real GenBank sequence before being added. |
| `resolve_barcode_primers()` | Resolve `fwd`/`rev`/`amplicon_range` for a specific variant; errors rather than guessing on an ambiguous bare term (e.g. `"mifish"` alone) or an unregistered marker. |
| `resolve_barcode_marker()` | Resolve a registered primer-variant term (e.g. `"COI-Folmer"`) to the marker it amplifies, for building a sequence-database query term: a variant name is not itself searchable in GenBank. |

### Common names and LLM text generation

| Function | Purpose |
|----|----|
| `common_to_scientific()` | Convert common names to scientific names via LLM, with optional backbone verification. |
| `scientific_to_common()` | Convert scientific names to English common names via a taxonomic backbone (GBIF or ITIS) with LLM fallback; `location` biases toward regionally appropriate names. `cache_dir` keeps one small `.rds` per name so a re-run asks nothing twice; `verbose` prints a summary and one line per LLM batch. |
| `taxatools_clear_cache()` | Report and prune a `scientific_to_common(cache_dir = )` directory. Uses the shared caching engine described in the TaxaID README's Caching and resources section. |
| `build_report_context()` | Domain-agnostic context object carrying verified facts for grounding LLM-drafted text. |
| `draft_methods_text()` / `draft_results_text()` | Read R code or R objects and draft a Methods or Results section via LLM. |
| `census_genus_species()` | Enumerate described species per genus (or higher rank) in the session taxonomy (ChecklistBank under the Catalogue of Life, the default; GBIF under the Backbone); flags whether a reference set is complete, missing only its rarest member, or genuinely incomplete. |

### Cache management and interactive gadget

| Function | Purpose |
|----|----|
| `list_cache_files()` / `report_and_clear_cache()` | The shared engine behind a downstream package's own `<pkg>_clear_cache()` helper (e.g. `TaxaFetch::taxafetch_clear_cache()`, `TaxaLikely::taxalikely_clear_cache()`): scans a cache directory, reports age/size, and deletes or dry-run-reports what's stale. See the TaxaID README's Caching and resources section for the shared signature and containment rule. |
| `cache_ok()` | Test whether a cache file exists and is not older than any of the artifacts it was derived from, the staleness check every `cache_dir`-taking function shares. |
| `taxaid_cache_report()` | Report every TaxaID cache on the machine in one view, since no single package's `<pkg>_clear_cache()` shows the whole picture; reports only, never deletes. |
| `define_search_polygon()` | Interactive Shiny/leaflet gadget: drag corner markers to define a custom search polygon, returned as a WKT string. Shared by `TaxaFetch`'s search-area fetches and `TaxaMatch::group_observations_by_bbox()`'s spatial grouping. |

### Sampling group classification

| Function | Purpose |
|----|----|
| `assign_sampling_group()` | Classify each row of a taxonomy table into a `sampling_group`, the shared-effort denominator, kernel-fit group, and dark-diversity-floor group used throughout the TaxaID ecosystem, using an ordered, first-match-wins rule scheme. |
| `default_sampling_scheme()` | Return the package's default sampling-group scheme: an ordered, first-match-wins list of rules that classifies a taxon's kingdom/phylum/class/order into one of ten detection-process groups. |

### Report assembly

| Function | Purpose |
|----|----|
| `new_report_section()` | Constructor for the `report_section` S3 class each package's `report_*()` function returns; printable standalone or assembled into a unified report. |
| `assemble_report()` | Assemble any number of `report_section` objects, typically one per package used in a pipeline, into a single markdown document ordered by pipeline position, with citations deduplicated into one Data Sources section. |

### Build provenance

| Function | Purpose |
|----|----|
| `taxaid_build_manifest()` | Version, `Built` timestamp and a hash of the installed code for each TaxaID package. |
| `write_taxaid_manifest()` | Record that manifest beside a run's outputs. |
| `check_taxaid_manifest()` | Compare the current library against a recorded manifest; errors by default. |

A version string does not identify a build: a package can be altered
during development, so a version string cannot tell you whether the
library a run used is the library you think it used: two runs a week
apart can report identical versions and have executed materially
different code. However, I have found run to run variation small enough
that changes in final taxonomic assignments are rare compared with other
aspects that can change (user settings, reference updates, workflow details).

That is why `check_taxaid_manifest()` compares a hash of each package's
installed code rather than its `Built` timestamp. Reinstalling the same
source changes `Built` without changing anything the code does, so a
timestamp comparison would report a difference after every harmless
reinstall -- and a check that reports differences which do not matter is
one people stop running. The hash covers each package's internal
functions as well as its exported ones, because behaviour can change
without any exported signature changing.

A package named in the manifest but missing from the library is reported
first, and packages that are not installed are kept as rows rather than
dropped.

``` r
# in a workflow preamble
manifest <- file.path(OUT_DIR, paste0(OUT_PREFIX, "_build_manifest.rds"))
if (!file.exists(manifest)) write_taxaid_manifest(manifest) else check_taxaid_manifest(manifest)
```

## Installation

TaxaTools has no dependency on any other TaxaID package, so it should be
installed first:

``` r
devtools::install("path/to/TaxaTools")
```

## API Setup

Most of TaxaTools works with no key at all (`clean_taxon_names()`,
`create_taxon_names()`, backbone verification via the public Global
Names Verifier API, barcode/rank utilities). Two categories of function
involve an API key, and only the first requires one:

-   LLM functions (`call_api()` and anything built on it,
    `common_to_scientific()`, `draft_methods_text()`, and every
    LLM-calling function across the ecosystem) need a key from at least
    one provider: Anthropic Claude (`ANTHROPIC_API_KEY`, the default),
    Google Gemini (`GEMINI_API_KEY`, has a free tier), OpenAI
    (`OPENAI_API_KEY`), Azure OpenAI (`AZURE_OPENAI_API_KEY`, DOI
    employees only), or none at all if you run a local Ollama model.
-   NCBI-backed functions (`verify_taxon_names(backbone_id = 4)`, and
    downstream in TaxaLikely/TaxaMatch) work without a key but raise
    NCBI's rate limit from 3 to 10 requests/second with one
    (`ENTREZ_KEY`).

Set keys in `~/.Renviron` (one per line, no quotes):

``` r
usethis::edit_r_environ()
```

```
ANTHROPIC_API_KEY=sk-ant-your-key-here
ENTREZ_KEY=your_ncbi_api_key_here
```

Restart R after editing: environment variables are only read at startup.
In an interactive session, `library(TaxaTools)`'s `.onAttach()` scans
for whichever LLM key(s) it finds and prints which provider was
auto-detected; verify with `getOption("TaxaID.llm_fn")`. See the [API
Setup vignette](vignettes/api-setup.Rmd) for the complete key list used
across the whole TaxaID ecosystem (GBIF, OpenAlex, etc.), where to get
each one, and troubleshooting for common errors (401/429, truncated
responses, key not detected).

## Quick Start

### Clean and verify a messy name list

``` r
library(TaxaTools)

raw_names <- c("Gadus_morhua", "sebastes sp.", "Paracalanus parvus (Claus, 1863)")

cleaned <- clean_taxon_names(raw_names)
#> "Gadus morhua" "Paracalanus parvus" (the "sp." entry is dropped)

verified <- verify_taxon_names(cleaned, backbone_id = 11)  # GBIF
# verified$matched_name / matched_rank / is_synonym / classification_path
```

### Verify the same name against different taxonomic backbones

`backbone_id` selects which authority resolves a name. Backbones don't
always agree: a name can be a live species in one and a retired synonym
in another (`is_synonym`/`matched_rank` will differ), which is exactly
why downstream packages let the caller choose rather than hardcoding
one:

| `backbone_id` | Backbone                                       |
|---------------|------------------------------------------------|
| 1             | Catalogue of Life                              |
| 3             | ITIS (Integrated Taxonomic Information System) |
| 4             | NCBI                                           |
| 9             | WoRMS (World Register of Marine Species)       |
| 11            | GBIF                                           |

``` r
# Same query, five backbones -- compare matched_name/is_synonym across them
backbones <- c(col = 1, itis = 3, ncbi = 4, worms = 9, gbif = 11)

lapply(backbones, function(id) {
  verify_taxon_names("Urobatis halleri", backbone_id = id)[
    , c("matched_name", "matched_rank", "is_synonym")
  ]
})
```

A mismatch here isn't a bug in `verify_taxon_names()`, it's telling you
the backbones themselves disagree, which matters when joining data that
was verified against different ones (e.g. sequence references verified
against NCBI, occurrence records verified against GBIF).

### Call an LLM without knowing which provider is configured

``` r
# .onAttach() already set options(TaxaID.llm_fn) from your ~/.Renviron
response <- call_api("Summarize the habitat preferences of Gadus morhua in one sentence.")
```

### Resolve a barcode marker's expected amplicon length and primers

``` r
resolve_barcode_lengths("MiFish")               # c(min_bp = 130L, max_bp = 210L)
resolve_barcode_primers("MiFish-U")             # list(fwd = ..., rev = ..., amplicon_range = ...)
resolve_barcode_marker("COI-Folmer")            # "COI" -- the term a sequence database actually indexes
```

### Convert between common and scientific names

``` r
common_to_scientific(c("Pacific cod", "sablefish"), taxon_group = "fish")
scientific_to_common("Gadus macrocephalus", backbone_id = 11)
```

## Typical Workflow

``` r
rename_cols()             # align column names to DarwinCore
  |> create_taxon_names()    # derive best taxon name per row
  |> clean_taxon_names()      # deduplicate & clean for API submission
  |> verify_taxon_names()      # check against a taxonomic backbone
  |> change_backbone()          # reshape into wide taxonomy columns
```

## Vignettes

-   [API Setup](vignettes/api-setup.Rmd): configuring an LLM provider
    key and confirming auto-detection
-   [Name Cleaning](vignettes/name-cleaning.Rmd): the full
    clean/verify/backbone-convert pipeline

## Part of TaxaID

TaxaTools is the foundation of the TaxaID ecosystem: every other package
imports it, and it imports none of them:

```
TaxaTools -> TaxaFetch -> TaxaHabitat -> TaxaExpect -> TaxaAssign -> TaxaFlag
TaxaTools -> TaxaMatch -> TaxaLikely -> TaxaAssign -> TaxaFlag
```

See the [TaxaID README](../README.md) for
ecosystem overview and installation instructions.

## Citation

Lafferty, K.D., TaxaID: A modular R ecosystem for Bayesian taxonomic
assignment: U.S. Geological Survey software release,
<https://doi.org/10.5066/P16BWWPS>.

## Software Requirements

-   R (\>= 4.1.0; R Core Team 2025)
-   An Application Programming Interface (API) key for an LLM provider
    (Anthropic Claude, Google Gemini, OpenAI, Azure OpenAI, or local
    Ollama with no key) is needed for `call_api()` and every function
    that calls it (`common_to_scientific()`, `scientific_to_common()`'s
    LLM fallback, `draft_methods_text()`, `draft_results_text()`)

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

R Core Team (2025). R: A Language and Environment for Statistical
Computing. V.4.5.2. R Foundation for Statistical Computing, Vienna,
Austria. <https://www.r-project.org>

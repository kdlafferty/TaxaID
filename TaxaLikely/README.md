---
editor_options:
  markdown:
    wrap: 72
---

# TaxaLikely

Most taxonomic assignments rely on match scores (often percent
similarity). This makes it easy to confuse a similarity score with the
probability that a match is correct. But a 99% similarity between an
observation and a reference is not the same as a 99% chance that the
observation is that species, because several species may be 99% similar.
To link scores to probabilities, matches must first be converted to
likelihoods. TaxaLikely does this by fitting statistical models that
compare within-species scores to between-species scores in a reference
library. In addition to converting scores to likelihoods, this step
clarifies how well species can be distinguished using markers.
TaxaLikely also models the expected likelihoods of species that are
plausible at the site, but absent from the reference library, helping to
reduce false negatives. By replacing arbitrary score thresholds with
continuous likelihoods, TaxaLikely avoids both overconfident assignments
and unnecessary loss of taxonomic resolution. Those likelihoods, calibrated
against reference-to-reference comparisons, can then be multiplied by priors
(see TaxaExpect) to generate Bayesian posterior probabilities for each
hypothesized assignment -- probabilities relative to the hypotheses offered,
not calibrated probabilities that an assignment is correct. Part of the
[TaxaID](../README.md) ecosystem.

## Overview

TaxaLikely trains a hierarchical model on reference-vs-reference match
scores (DNA percent identity, image similarity, acoustic scores) and
applies it to convert per-observation scores into likelihoods. It
supports three hypothesis types:

-   H1 (Known species): target taxon is in the reference database
-   H2 (Unreferenced species): a congener absent from the reference
-   H3 (Unreferenced genus): a taxon from a different genus entirely

### How TaxaLikely compares with softmax and Anacapa/BLCA

Softmax over match scores
(`assign_scores(score_type = "similarity_softmax")`) and Anacapa/BLCA
(Gao et al. 2017, <doi:10.1186/s12859-017-1670-4>; Curd et al. 2019,
<doi:10.1111/2041-210X.13214>) improve on raw percent identity because
they give graded confidence instead of a hard cutoff, and Anacapa also
curates its reference library and reports bootstrap confidence. But
neither learns how match scores behave for a given marker: BLCA treats a
normalized alignment score as its likelihood, with no error model, and
softmax uses a sharpness constant the user chooses. Neither models
species missing from the reference library: BLCA considers only
reference hits, and softmax's unreferenced hypotheses can borrow the scores
of their referenced relatives, though this is rarely done.

The words "prior" and "posterior" also mean different things. BLCA calls
each reference hit's similarity-based weight a "Bayesian posterior
probability", but that weight is a normalised alignment score, not a
posterior in the sense used by TaxaAssign (likelihood x prior,
normalised over all hypotheses). BLCA's flat prior is meant to keep
commonly sequenced taxa from dominating the assignment. TaxaID accounts
for that bias separately, by scoring one hypothesis per taxon rather
than one per reference sequence: `evaluate_likelihoods()` collapses a
taxon's reference matches to their median score before any likelihood is
computed, so a taxon with hundreds of reference sequences carries no
more weight than one with a single sequence. Its prior (from TaxaExpect)
is a different parameter altogether: the plausibility of each taxon at
the site, entered into Bayes' theorem.

TaxaLikely learns marker-specific score distributions from
reference-vs-reference pairs and models unreferenced congeners (H2) and
genera (H3), at the cost of training time, memory and more moving parts.
No head-to-head benchmark against Anacapa/BLCA has been run. On one
benchmark (Great Lakes 12S), softmax was less precise than the trained
model at every sharpness tried.

|   | \% identity cutoff | Softmax | Anacapa/BLCA | TaxaLikely |
|---------------|---------------|---------------|---------------|---------------|
| Graded confidence | no | yes | yes (bootstrap) | yes |
| Learned per marker | no | no | no | yes |
| Missing species | no | borrowed scores | no | modelled (H2/H3) |
| Prior | none | none | flat (against sequencing bias) | site plausibility (TaxaExpect) |
| Needs training | no | no | no | yes |

## Installation

``` r
# Requires TaxaTools (foundation package) and TaxaMatch
devtools::install("path/to/TaxaTools")
devtools::install("path/to/TaxaMatch")
devtools::install("path/to/TaxaLikely")

# Bioconductor (Gentleman et al. 2004) dependency for reference matrix
# building -- DECIPHER (Wright 2016)
BiocManager::install("DECIPHER")
```

## Quick Start

``` r
library(TaxaLikely)

# 1. Fetch reference sequences from NCBI (National Center for
# Biotechnology Information, U.S. National Library of Medicine,
# National Institutes of Health, Bethesda, Maryland)
reference_df <- fetch_ncbi_reference_sequences(
  taxa = c("Fundulidae", "Gobiidae"),
  barcode_term = "12S"
)

# 2. Build pairwise distance matrix
ref_matrix <- build_sequence_matrix(reference_df)

# 3. Screen for mislabeled references (TaxaMatch) -- see "Detecting Mislabeled
#    References" below for the full pattern
# 4. Train the likelihood model
model <- train_likelihood_model(ref_matrix)

# 5. Apply model to match data (from TaxaMatch)
result <- evaluate_likelihoods(match_df, model)
likelihoods <- result$likelihoods
# Columns: observation_id, taxon_name, hypothesis_type,
#           score_likelihood, score_likelihood_mean, score_likelihood_sd,
#           score_likelihood_cov, score_likelihood_evidence, h2_delta_source
```

## Loading Pre-built Reference Databases

TaxaLikely supports several common reference database formats directly.

### CRABS (recommended for eDNA barcode databases)

[CRABS](https://github.com/gjeunen/reference_database_creator) (Creating
Reference databases for Amplicon-Based Sequencing) is a widely-used eDNA
reference database builder. Its internal format is a headerless
tab-delimited file with 11 fixed columns (accession through sequence).
Load it with:

``` r
ref <- read_crabs_output(
  crabs_file  = "mifish_12S_crabs.tsv",
  rank_system = c("family", "genus", "species"),  # or NULL to auto-detect
  max_n_bases = 250,      # optional: drop unusually long sequences
  dereplicate = TRUE      # optional: collapse identical seqs within species
)
```

CRABS + TaxaLikely are complementary. CRABS excels at bulk retrieval,
length filtering, primer trimming, and exact-sequence dereplication at
database-build time. Neither CRABS nor TaxaLikely catches mislabeled
sequences where the species annotation is wrong but the sequence itself
is valid: these produce within-species distances that look like
between-species distances and inflate false-positive rates. The full
screen for this lives in TaxaMatch; training reports a cheaper,
library-internal check (see below):

``` r
ref_matrix <- build_sequence_matrix(ref)
model      <- train_likelihood_model(ref_matrix)
```

See [Detecting Mislabeled References](#detecting-mislabeled-references)
below for the recommended screening step: run it on `ref` before
`build_sequence_matrix()`, not after.

### FASTA + separate taxonomy table

`read_reference_fasta()` accepts a FASTA file and a separate taxonomy
source. Two input formats are supported:

Data frame (custom databases, CRUX, GenBank dumps):

``` r
tax <- data.frame(
  composite_id = c("ACC001", "ACC002"),
  family  = c("Fundulidae", "Atherinopsidae"),
  genus   = c("Fundulus", "Atherinops"),
  species = c("Fundulus parvipinnis", "Atherinops affinis")
)
ref <- read_reference_fasta("sequences.fasta", taxonomy = tax,
                             rank_system = c("family", "genus", "species"))
```

Taxonomy TSV file (QIIME2 / RESCRIPt / SILVA / MIDORI2): supply
`taxonomy_file` instead of `taxonomy`. Both prefix-style
(`k__Kingdom;p__Phylum;...`) and positional (`Kingdom;Phylum;...`)
formats are auto-detected. Header rows are skipped automatically.

``` r
# Works with QIIME2 taxonomy artifacts, RESCRIPt output, or MIDORI2 files
ref <- read_reference_fasta(
  "sequences.fasta",
  rank_system   = c("family", "genus", "species"),
  taxonomy_file = "taxonomy.tsv"
)
```

## Reference Databases at a Glance

The table below summarises the databases commonly used with TaxaLikely,
the data types they cover, and the recommended loading path.

| Database | Focus | Typical size | Loading path | Notes |
|---------------|---------------|---------------|---------------|---------------|
| NCBI GenBank | Universal | API (no local file) | `fetch_ncbi_reference_sequences()` | Per-taxon API query; best for targeted eDNA marker retrieval |
| CRABS output | eDNA amplicons | Varies | `read_crabs_output()` | CRABS handles bulk QC; TaxaLikely adds mislabel detection |
| SILVA SSU | 16S / 18S / 23S rRNA | \~1.3 GB | `subset_local_database()` | Primary database for microbial amplicon eDNA; \~510 k sequences |
| MIDORI2 | COI + nuclear markers | \~4.4 GB (COI) | `subset_local_database()` | Best for metazoan COI and nuclear eDNA markers |
| GTDB | Bacterial / archaeal 16S | \~500 MB (16S subset) | `subset_local_database()` | Phylogenomic taxonomy; differs from NCBI; export via QIIME 2 |
| Greengenes2 | 16S rRNA | \~1.2 GB | `subset_local_database()` | 2022 release; GTDB-derived taxonomy; export from QIIME 2 |
| RDP | 16S / 28S rRNA | \~200 MB | `read_reference_fasta()` | Smaller than SILVA; reformat lineage file to 2-col TSV first |

SILVA, MIDORI2, GTDB, and Greengenes2 are distributed as bulk downloads
(multi-gigabyte FASTA + taxonomy files). `subset_local_database()`
streams these files rather than loading them into memory, so filtering
to the genera or families relevant to your site is fast regardless of
total database size. CRABS can also download from SILVA and BOLD
directly and produce its own internal format, which
`read_crabs_output()` handles. For NCBI, use
`fetch_ncbi_reference_sequences()` to fetch only the taxa you need.

## Subsetting a Large Local Database

`subset_local_database()` filters any large FASTA + taxonomy file to a
user-supplied taxon list. The taxonomy file is parsed first to identify
matching sequence IDs; the FASTA is then streamed, so peak memory scales
with the number of matching sequences rather than the total database
size.

``` r
library(TaxaLikely)

# --- SILVA SSU example: filter to two fish families --------------------------
ref <- subset_local_database(
  fasta_path    = "SILVA_138.1_SSURef_NR99.fasta.gz",
  taxa          = c("Fundulidae", "Gobiidae"),
  rank          = "family",
  rank_system   = c("family", "genus", "species"),
  taxonomy_file = "silva_taxonomy.tsv"
)

# --- MIDORI2 COI example: filter to a genus; discard sequences > 700 bp -----
ref <- subset_local_database(
  fasta_path      = "MIDORI2_UNIQ_NUC_GB260_COI_QIIME.fasta",
  taxa            = "Thunnus",
  rank            = "genus",
  rank_system     = c("family", "genus", "species"),
  taxonomy_file   = "MIDORI2_UNIQ_NUC_GB260_COI_QIIME_taxon.tsv",
  max_n_bases     = 700L,
  require_species = TRUE
)

# Both return a reference_df — continue with the standard workflow (screen
# ref for mislabeled accessions via TaxaMatch first -- see "Detecting
# Mislabeled References" below):
ref_matrix <- build_sequence_matrix(ref)
model      <- train_likelihood_model(ref_matrix)
```

`subset_local_database()` accepts plain-text and `.gz`-compressed FASTA
files. Taxonomy strings in SILVA, MIDORI2, GTDB, and Greengenes2 prefix
(`d__`, `p__`, ...) or positional (no-prefix semicolon) formats are both
auto-detected. For GTDB or Greengenes2 sources, export the FASTA +
taxonomy TSV from QIIME 2 with `qiime tools export` before calling the
function.

## Sizing the Reference Set to Memory

`build_sequence_matrix()` returns one row per pair of reference
sequences, and `train_likelihood_model()` works on several copies of
that table, so on a broad reference set the table is what runs out of
memory. Its size is fixed by how the sequences are spread over genera:
it grows with the square of the sequences in each genus, and with the
square of the number of genera. A few heavily sequenced genera usually
decide whether a run fits: one COI genus held 14,470 sequences, 13,114
of them in a single species.

Two caps in `fetch_ncbi_reference_sequences()` control the first part.
Use `max_per_species` first: it thins over-sequenced species and never
removes one. `max_per_genus` is the second lever and the safety net: it
samples across the whole genus, so a genus with more species than the
cap allows loses whole species. No cap reduces the part that grows with
the number of genera; only a narrower taxon list does.

Choose the caps from numbers rather than by trial:

``` r
dry <- fetch_ncbi_reference_sequences(
  taxa = genera, barcode_term = "COI-Leray",
  cache_dir = "cache_reference", dry_run = TRUE
)
dry$grid             # sequences kept, species lost, predicted GB, fits?
dry$species_dropped  # which species each choice removes, by name

# Try other settings without touching NCBI, e.g. the cap the build will apply:
estimate_sequence_matrix_size(dry$sequences, max_seqs_per_taxon = 20L)
```

The dry run downloads the metadata the real run needs and caches it, so
running it first costs no extra NCBI requests; the real run then
downloads sequences only for what the caps keep. The prediction is exact
about how many pairs the alignment can produce and estimates how many
survive the distance filter; each `build_sequence_matrix()` result
records what it measured (`attr(x, "size_calibration")`), and passing
that to `estimate_sequence_matrix_size(calibration = )` sizes a similar
reference set from measured rather than default rates.

## Building a Site-Specific Reference Library

Build a curated local reference matched to your site's expected taxa by
chaining three functions directly: fetch sequences from NCBI, audit
which described species have no barcode sequences at all (the
unreferenced gap list), then export a FASTA + taxonomy TSV ready for
BLAST or QIIME 2.

``` r
library(TaxaLikely)

# Genera expected at your site (from TaxaExpect or user-supplied)
site_genera <- c("Fundulus", "Gambusia", "Lepomis", "Micropterus")

reference_df <- fetch_ncbi_reference_sequences(
  taxa         = site_genera,
  barcode_term = "MiFishU",
  max_date     = "2024/12/31"          # reproducible: fix GenBank state
)

coverage <- audit_barcode_coverage(reference_df, barcode_term = "MiFishU")
coverage$unreferenced   # species with NO barcode in NCBI -- cannot be detected
coverage$census         # per-genus completeness summary

# Reshape the gap list for ghost hypothesis handling
unref_df <- data.frame(species = coverage$unreferenced)

write_reference_fasta(
  reference_df,
  file          = "site_reference/reference.fasta",
  taxonomy_file = "site_reference/reference_taxonomy.tsv" # QIIME2-compatible; reload with read_reference_fasta()
)

# Train model on the curated reference
model <- train_likelihood_model(
  build_sequence_matrix(reference_df)
)
```

## Key Functions

Reference acquisition and export (DNA):

-   `subset_local_database()`: stream a large local FASTA + taxonomy
    file (SILVA, MIDORI2, GTDB, Greengenes2) and extract sequences for a
    user-supplied taxon list; memory scales with matches, not database
    size
-   `write_reference_fasta()`: export any `reference_df` to FASTA +
    optional taxonomy TSV (round-trippable with
    `read_reference_fasta()`)
-   `read_crabs_output()`: load a CRABS internal-format database
    (taxonomy embedded; no separate file needed)
-   `fetch_ncbi_reference_sequences()`: download from NCBI by taxon +
    barcode marker; `taxa_lineage` resolves each name to one NCBI taxid
    before searching, so a homonym cannot pull another lineage's
    sequences. The cache key encodes the taxid, so adopting
    `taxa_lineage` on an existing project refetches that project's
    references once. `max_per_species` and `max_per_genus` (default 500
    per genus) are applied to cached metadata, so changing them
    refetches nothing already downloaded; `dry_run = TRUE` reports what
    each choice of caps would cost before any sequence is downloaded
    (see "Sizing the Reference Set to Memory" below)
-   `fetch_bold_reference_sequences()`: download from BOLD Systems by
    taxon name, the BOLD analog of `fetch_ncbi_reference_sequences()`
-   `read_reference_fasta()`: load local FASTA + data-frame taxonomy (or
    `taxonomy_file` TSV for QIIME2/RESCRIPt/MIDORI2)
-   `trim_to_amplicon()`: in-silico PCR, extract just the amplicon
    region from an over-length sequence (e.g. a full mitogenome swept up
    by an NCBI fetch) via primer matching, instead of discarding it
    outright; run between `fetch_ncbi_reference_sequences()`/
    `read_reference_fasta()` and `build_sequence_matrix()`. Primer pairs
    come from `TaxaTools::barcode_primer_defaults`: see
    `?barcode_primer_defaults` (in TaxaTools) for the full list of
    verified primer sets and their known limitations (e.g. `coi-
    folmer`'s documented vertebrate mismatches, `coi-leray`'s reduced
    discriminatory power relative to full-length COI) before trusting a
    result on real data.

Model training (DNA):

-   `build_sequence_matrix()`: pairwise distance matrix via DECIPHER;
    required for `train_likelihood_model()` (screen for mislabeled
    references via TaxaMatch first: see "Detecting Mislabeled
    References" below); checks its predicted memory before aligning and
    stops, naming caps that fit, when it would not fit
-   `estimate_sequence_matrix_size()`: predict that memory for a grid of
    `max_per_species` and `max_per_genus` values, and name the species
    each choice removes
-   `train_likelihood_model()`: fit hierarchical Bayesian model (pair-
    coverage floor and empirical Bayes shrinkage on by default; see
    "Reference Coverage Quality Filtering" and "Statistical Design"
    below). `expected_confusion = "auto"` (default) screens a
    classifier validation table against each species' measured
    confusion profile (`"phylogeny_or_profile"`) and a sequence library
    by relatedness (`"phylogeny"`)
-   `classifier_validation_to_raw_df()`: reshape an image or sound
    classifier's scores on a labelled validation set into training
    pairs for `train_likelihood_model()`, marked as a classifier table
-   `reference_fetch_scope()`: the taxa a reference fetch covers: the
    genera or families the matches hit (default), or also those of
    every species in a prior table (`scope = "pool"`)
-   `compute_rank_thresholds()`: derive marker-specific percent-identity
    thresholds at each taxonomic rank from a pairwise distance matrix,
    using per-rank Youden's J

Inference:

-   `calibrate_query_noise()`: correct H1's mean for query-vs-reference
    technical noise invisible to reference-vs-reference training pairs;
    optional `evidence_col` also establishes a baseline for
    `evaluate_likelihoods(evidence_col=)`'s gated sigma rescale
-   `evaluate_likelihoods()`: convert match scores to likelihoods using
    a trained model. With a classifier model that carries a measured
    confusion profile, the default `confusion_profile = NULL` (auto)
    adds each measured look-alike as a candidate wherever its partner
    label is scored; a sequence model is evaluated as with
    `confusion_profile = FALSE`
-   `filter_top_hypotheses()`: keep finest-rank candidates per query
-   `unreferenced_candidates()`: expand a consensus assignment with
    H2/H3 placeholder rows (no model required; used in no-score and
    acoustic/image pathways). `rings = "auto"` (default) builds rings at every rank
    (`"all_ranks"`) when `reference_species` (the label set) is given,
    and one genus and one family ring next to the best label
    (`"anchor"`, the 1.0 rows) otherwise; `rings_mode` on each row
    records the choice
-   `add_mimic_candidates()`: add the listed look-alike of each
    candidate (a Batesian or vocal mimic, a cryptic pair; the
    `TaxaMatch::as_confusion_pairs()` schema) as a restored candidate row
-   `detect_suppressed_candidates()`: detect whether an upstream tool
    suppressed lower-scoring candidate rows in a match object
-   `restore_suppressed_candidates()`: check whether a top candidate's
    apparent win is real or an artifact of upstream suppression, and add
    back same-genus congeners as `suppressed_candidate` rows so
    downstream consensus can back off from a falsely resolved call
-   `assign_scores()`: set `score_likelihood` values, uniform
    (`"none"`), passed through unchanged (`"direct"`, for use after
    `restore_suppressed_candidates()`, which pre-imputes scores for
    restored rows), ratio-normalised (`"probability"`), softmax
    (`"similarity_softmax"`), or prepare for the bivariate-normal model
    (`"similarity"`). For the DNA scored pathway, real callers train a
    model (`train_likelihood_model()`) and call `evaluate_likelihoods()`
    directly on the match object rather than continuing from
    `assign_scores()`'s `"similarity"` output
-   `expand_unreferenced_hypotheses()`: models likelihoods for named
    unreferenced species (borrowed from the generic H2/H3 values) and
    expands them so they can join TaxaExpect priors directly; requires a
    TaxaExpect-derived unreferenced-species list, so it runs after both
    TaxaLikely and TaxaExpect and before
    `TaxaAssign::compute_posterior()`
-   An unreferenced species is named on its own genus's ring where this
    unit has one, rather than on a borrowed family ring: a genus with
    local reference coverage already says what its members score like,
    so its own ring is the honest comparison. A species whose genus has
    no ring here is never named from a family ring at all: it is listed
    in `attr(result, "unreferenced_withheld")` with `reason` either
    `"genus_referenced_unmatched"` (the genus has references for this
    marker that did not match the read) or `"no_own_genus_ring"` (it has
    none), and the generic family row still stands for it.
-   Alongside the confusion-risk columns, each unit carries
    `best_identity` (numeric, percent), `best_identity_rank` and
    `poor_absolute_fit`. These answer a different question from the
    likelihood ratio: the ratio says which hypothesis fits best relative
    to the others, while `poor_absolute_fit` says the best raw match
    identity reaches no rank's marker-specific threshold.
    `score_likelihood` is normalised to the unit's maximum, so an 86%
    identity match can score 0.998 when it is the best of a bad set. The
    three columns are a flag only and never change a likelihood or which
    hypothesis wins. A unit can win decisively and still be flagged,
    which is the case worth seeing -- it weakens the name, not the
    ecology.

Reference preparation:

-   `match_reference_region()`: trim every reference to the stretch of
    the gene the study's own ESVs cover, learned from the ESVs rather
    than from primers. The model is trained on reference-vs-reference
    identities and applied to ESV-vs-reference identities, and the two
    scales are comparable only if both describe the same region

Reference QC:

-   `audit_barcode_coverage()`: find unreferenced species (no barcode
    sequence; eDNA/DNA only). The result carries `census_date` and
    `census_time`, because a coverage census describes a reference
    database at a moment and a saved one is otherwise indistinguishable
    from a current one. A group NCBI could not be asked about is
    reported with `lookup_failed = TRUE`, is never written to the
    checkpoint, and contributes nothing to `unreferenced`, so the
    returned set is an incomplete census rather than a census; a failure
    is named in a warning by default, and `on_lookup_failure = "error"`
    stops instead, which suits an unattended run whose later steps would
    otherwise cache the gap as an answer
-   `infer_exclude_predicted()`: infer from accession numbers whether a
    BLAST reference database excluded computationally predicted NCBI
    sequences, the value `audit_barcode_coverage()`'s
    `exclude_predicted` argument should take
-   `suggest_unreferenced_species()`: fast, LLM-first alternative to
    `audit_barcode_coverage()` (also supports acoustic/image via
    `data_type`); its names reshape into
    `expand_unreferenced_hypotheses()`'s `unreferenced_df`
-   `audit_acoustic_coverage()`: find plausible species absent from
    classifier's known list (acoustic/image)
-   `fetch_xc_recording_locations()`: fetch per-recording
    latitude/longitude from Xeno-canto for one or more species
-   `audit_inat_coverage()`: check whether each species in a list has
    enough iNaturalist observations to be represented in its computer
    vision training data
-   `audit_reference_coverage()`: taxonomic completeness check
-   `apply_coverage_constraints()`: constrain the unsequenced-congener
    hypothesis for a genus whose species are all referenced. For such a
    "closed" genus there is no unsequenced congener for the query to be,
    so by default (`constraint_behavior = "relabel"`) the placeholder's
    posterior is moved onto the genus's referenced species
    (`TaxaAssign::compute_posterior()` makes the move); `"zero"` instead
    multiplies the placeholder's likelihood by `penalty_factor`.
    Mislabel screening and match-object cleaning for flagged accessions
    live in TaxaMatch, not here. See "Detecting Mislabeled References"
    below.

Diagnostics and reporting:

-   `interpret_model()`: summarize trained model parameters
-   `check_cross_genus_sampling_noise()`: report how much a random
    cross-genus draw (the one `build_sequence_matrix(by_genus = TRUE)`
    uses to build the H3 sample) moves the resulting pair distribution
    across repeated draws
-   `report_likelihood()`: generate report section for
    `assemble_report()`
-   `annotate_reference_support()`: add information-only columns saying
    how much per-species reference data the model had for each call's
    taxon. Nothing thresholds or filters on them, and a low count is not
    evidence a call is wrong; read the `reference_basis` column, since a
    missing count marks taxa too thinly referenced for a per-species row
    at all, and a count at the model's maximum is censored by the matrix
    build's `max_seqs_per_taxon`.

Cache: `fetch_ncbi_reference_sequences()` and `audit_barcode_coverage()`
cache to a persistent, per-user directory so re-running the same
taxon/marker/params combination skips the NCBI fetch; neither expires
automatically. `taxalikely_clear_cache()`: report or prune this
package's cache; the shared signature and the cross-package
`TaxaTools::taxaid_cache_report()` are described in the TaxaID README's
Caching and resources section.

Taxon registry: `restore_suppressed_candidates(registry = )` (default
`NULL`, deciding by name) compares registry identifiers with a frozen
`TaxaTools::build_taxon_registry()` registry, so a reference species held
under a synonym of a candidate's name is that candidate, not a congener to
restore; the TaxaTools README describes the registry.

## Detecting Mislabeled References {#detecting-mislabeled-references}

The full screen runs upstream, via TaxaMatch's [Reference Accession
Quality](../TaxaMatch/README.md#reference-accession-quality)
section: it compares each reference with GenBank deposits outside the
library and gives the verdicts.

`train_likelihood_model()` also reports a library-internal check,
`attr(model, "reference_consistency")`: the same screen's functions run on
the library's own pairs, with no network. It flags references whose label
disagrees with their closest relatives in the library, including ones no
query ever matches. For a species with only two references it names the
member whose closest other-species match is higher and backed by at least
two references of that species. By default the model is fitted without the
flagged references, which remain candidates for queries;
`exclude_reference_suspects = FALSE` makes the table a report only and fits
on everything. A flag is not a verdict: use it to choose what the full
screen should examine.

``` r
model <- train_likelihood_model(ref_matrix)
rc <- attr(model, "reference_consistency")
rc[rc$suspect, c("accession", "species", "local_tier", "reference_action",
                 "best_disagreeing_taxon_species", "pair_rule_suspect")]
```

### Data types other than DNA sequences

| Reference source | Screen for mislabeling? | Notes |
|------------------------|------------------------|------------------------|
| NCBI nucleotide (via `fetch_ncbi_reference_sequences()`) | Yes, using the pattern above | NCBI has well-known curation issues: automated submissions, misidentified vouchers, contamination. |
| Curated libraries (CRUX, custom expert-built FASTA) | Optional | Lower mislabeling rate than NCBI. If your library has a quality column, use that filter instead. |
| Xeno-canto\* bird sounds (acoustic) | No | Xeno-canto is expert-curated; species identity mislabeling is rare. The dominant noise source is recording conditions (distance, background), not wrong species. Filter on the recording's own quality grade (A-E) instead: the acoustic `seq_matrix`'s `coverage` column encodes quality grade categorically. A dedicated threshold-calibration helper is not provided, since a real A/B test found the accuracy gain came with a real coverage cost. Apply a threshold directly (e.g. `seq_matrix[seq_matrix$coverage >= threshold, ]`) if you need one. |
| Camera trap images (Animl/SpeciesNet) | Not applicable | This screen is DNA-specific (BLAST + sequence alignment). Camera trap ground-truth labeling has different error modes (occlusion, blur, multiple animals, handler setup) needing a different mechanism, not built. |

\* Xeno-canto (Xeno-canto Foundation, Netherlands, with support from
Naturalis Biodiversity Center, Leiden; <https://xeno-canto.org/>).

## Reference Coverage Quality Filtering

Match scores (`p_match`) measure how similar two sequences or audio
clips are, but they do not capture how much of each observation
contributed to that score. A 99% DNA identity computed from a 50 bp
fragment of a 600 bp barcode is far less reliable than the same identity
computed from a 580 bp overlap, yet both produce the same score.

`build_sequence_matrix()` attaches a `coverage` column to its output:
alignment coverage is the number of positions where both sequences
contribute a non-gap character, divided by the shorter unaligned
sequence length. Values near 1.0 indicate nearly complete overlap;
values near 0.0 indicate highly gappy or partial alignments.

`train_likelihood_model()` uses that column itself: its
`min_pair_coverage` floor (default `0.8`) decides which pairs may define
a reference's best foreign, best congener and best conspecific match. It
removes no pair from the data and drops no species: a reference with no
conspecific pair above the floor falls back to its best one. The floor
exists because a pairwise alignment between a short deposit and an
unrelated sequence can be 100% identical over a few percent of the
sequence; on real 12S data that was the "best foreign match" for 86% of
references, so the trained gap was negative for 89% of them while every
real BLAST candidate at inference had coverage of at least 80. The floor
must equal the coverage floor the match object was built under
(`TaxaMatch::blast_sequences(min_query_coverage = 80)` is `0.8`);
`blast_sequences()` records that value in the match object and
`evaluate_likelihoods()` warns if the two disagree.

``` r
ref_matrix <- build_sequence_matrix(reference_df)
model      <- train_likelihood_model(ref_matrix, min_pair_coverage = 0.8)
```

Be cautious about excluding low-coverage pairs from training. A coverage
or quality floor produces a genuine likelihood-quality improvement on
the pairs it keeps, but can leave some taxa without references and bias
the reference database so that it no longer resembles real observations
(which are often poor quality). See `apply_coverage_constraints()` and
`TaxaFetch::filter_gbif_quality()` (both of which flag rather than
exclude for the same reason). If you filter by coverage, check whether
the excluded pairs are a random cross-section or systematically
concentrated in particular species before trusting the result.

## Statistical Design

TaxaLikely models two features of each match, for each hypothesis type,
as a bivariate normal: the transformed match score (absolute fit) and
the gap to the best alternative (relative uniqueness). The joint density
captures their interaction: a small gap is more tolerable when the score
is very high. Derivations and validation are in
[`inst/TaxaLikely_supplemental_methods.md`](inst/TaxaLikely_supplemental_methods.md);
section numbers are given below. As in TaxaAssign, each argument is
written as `function(argument = default)`.

### Features

-   Transform (`train_likelihood_model(score_transform = "sqrt_mismatch")`):
    `-sqrt(1-p)`, Anscombe's (1948) variance stabilizer. `"logit"` is the
    opt-in alternative: scores are moved to an unbounded scale, and the gap
    is computed on the same scale, so differences near 100% are amplified.
    Logit stretches the scale most
    near 100% identity, where real matches concentrate; on real 12S
    congener data this reversed the sign of genus-tightness comparisons
    (r = +0.47 under logit against -0.55 on the raw scale;
    `sqrt_mismatch` gives -0.24). H1, H2 and H3 always share one
    transform. Supplemental Section 3A-i.
-   Pair coverage (`train_likelihood_model(min_pair_coverage = 0.8)`):
    only reference pairs aligned over at least this fraction define the
    gap during training, matching what queries see at inference. No pair
    or species is removed. On Great Lakes, scored against the
    independent Lamar species list, precision rose from 0.805 to 0.818
    and species detected from 29 to 41 of 61, with none lost.

### Training: `train_likelihood_model()`

-   H1 (the query is the referenced species) is fitted from
    reference-vs-reference pairs.
-   Shrinkage (`train_likelihood_model(shrinkage = "empirical_bayes")`):
    each species' mean score and mean gap are shrunk toward the global
    mean (Efron and Morris 1973) with weight
    `tau^2 / (tau^2 + sigma^2/N)`, where `tau^2`, the real
    between-species variance, is estimated from the data. Without real
    between-species signal, every species gets the global mean. On 12S,
    score means carry none (weight 0) while gap means do (0.34-0.72).
    `"fixed"` uses `N / (N + prior_weight)` instead. Variances always
    use the fixed weight.
-   H2 and H3 (an unreferenced species or genus) use the H1 distribution
    shifted down by learned offsets, anchored on the best-matching
    referenced species. Where a genus has a real congener pair,
    `H2_Lookup` supplies a genus-specific offset; otherwise a pooled one
    is used. `h2_delta_source` (`"genus_specific"` or
    `"global_fallback"`) says which.
-   Perfect-match anchoring: synthetic 100% matches stop the density
    from peaking below 100%.

### Calibration: `calibrate_query_noise()`

Reference pairs carry none of the noise a real query picks up (PCR,
sequencing, degradation, ASV inference), so a correct match often scores
below the trained H1 mean and loses to the unreferenced hypotheses.
`calibrate_query_noise()` estimates one marker-wide offset from
observations identified independently, by occurrence priors rather than
by the match scores being calibrated, and shifts H1; H2 and H3 move with
it. The offset must be re-estimated for each marker and dataset. With
`calibrate_query_noise(evidence_col = )` (e.g., read depth),
`evaluate_likelihoods(evidence_col = )` also widens H1 for
lower-evidence observations, but only where that cannot lower the
candidate's density.

### Inference: `evaluate_likelihoods()`

-   Sigma floor: each species' sigma is floored at the global H1 sigma,
    because tight reference pairs (many near-identical accessions)
    understate the variation real queries show.
-   H1 clamp (`evaluate_likelihoods(h1_clamp = TRUE)`, the default): the
    H1 score term is evaluated at `min(score, mean)`, so a match better
    than a species' trained mean is never scored lower than one at the
    mean. This matters for a species trained on few divergent reference
    pairs, where the unclamped density could rank a 100% match below a
    much weaker match to a congener. The gap term, the outlier test and
    H2/H3 use the raw score; `h1_clamp = FALSE` gives the unclamped
    density.
-   Outlier filter (`evaluate_likelihoods(alpha = 0.001)`): a candidate
    whose score is inconsistent with its species' H1 distribution (a
    score-only chi-squared test, df = 1) gets likelihood 0. The gap is
    left out of the test so that confusable congeners are not rejected;
    the bivariate density already handles them. 0.001 is about 3.3
    sigma: it drops, e.g., freshwater Cyprinidae at 91-93% identity in a
    marine sample, and keeps a coastal species at 99% (about 2.7 sigma).
-   Monte Carlo uncertainty: each candidate's trained mean is perturbed
    by its estimation uncertainty (`Var(mu) ~= w^2 * sigma^2 / N`, with
    the shrinkage weight `w`), and the observed score is re-evaluated
    against each draw, giving `score_likelihood_mean` and
    `score_likelihood_sd`. H2 and H3, which borrow a shifted mean, come
    out wider than a well-referenced H1.
-   Coverage filter (`evaluate_likelihoods(min_coverage = NULL)`):
    optionally drops low-coverage candidates before scoring; acoustic
    and image data can supply a quality grade instead. See "Reference
    Coverage Quality Filtering" above.
-   Coverage-adjusted likelihood (`score_likelihood_cov`): when the
    match object has a `coverage` column, H1 sigma is widened by
    `1 / sqrt(coverage)`, because a proportion estimated from fewer
    aligned positions is less precise. A good match at partial coverage
    then scores lower than the same match at full coverage; a poor match
    scores slightly higher (the crossover is at one sigma), which rarely
    changes a call. It is applied at inference rather than fitted,
    because training pairs are nearly all full-length. To use it, pass
    `score_likelihood_cov` in place of `score_likelihood` to
    `TaxaAssign::compute_posterior()`. Without coverage, or at coverage
    1, the two columns are identical.

### Benchmarked, not argued

A score-only softmax, BLAST-derived training pairs, pooled per-species
parameters, thinned reference depth and an uncalibrated model were each
scored against a held-out survey benchmark, and each lost to the model
as shipped. Supplemental Section 17.

## Acoustic and Image Workflows

For acoustic (BirdNET) and image (SpeciesNet, Animl, iNaturalist CV)
data, TaxaLikely works as a post-classifier layer. Users bring
classifier output files that already contain candidates and confidence
scores. TaxaLikely converts those scores to likelihoods and expands the
candidate set using TaxaExpect priors.

There are two entry points depending on how many candidates the
classifier provides per observation:

### Multiple candidates per observation (e.g., SpeciesNet top-k)

When the classifier returns ranked candidate lists (top-k species with
scores), the match data maps directly to the scored pathway. Use
`evaluate_likelihoods()` exactly as in the DNA workflow:

``` r
library(TaxaLikely)
library(TaxaMatch)

# Read SpeciesNet / Animl top-k output → canonical match object
# (scientific names required; use TaxaTools::common_to_scientific()
#  if your classifier outputs common names)
match_df <- read_animl_output("animl_results/", min_confidence = 0.3) |>
  subset(!species %in% c("empty", "human", "vehicle"))

# Check coverage: which plausible species are absent from classifier's
# known species list?
census <- audit_acoustic_coverage(
  plausible_species = c("Ursus americanus", "Puma concolor", "Cervus canadensis"),
  reference_species = speciesnet_species_list
)
census$unreferenced  # species the classifier has never seen

# Evaluate likelihoods (requires a trained model or use no-score pathway)
result     <- evaluate_likelihoods(match_df, image_model)
likelihoods <- result$likelihoods
```

### Single best candidate with a score (e.g., BirdNET top-1)

`assign_scores()` anchors H2/H3 likelihoods at the median H1 likelihood
across all candidates for that observation. With only one H1 row per
observation (top-1 output), that median is always 1.0, so the confidence
score has no effect and all three rows receive `score_likelihood = 1.0`.

Recommendation: keep BirdNET's full ranked output (multiple candidates
per segment) and use `score_type = "probability"`. BirdNET's default
output already includes ranked species with confidence scores:

``` r
library(TaxaLikely)

# BirdNET full output — multiple candidates per clip, each with confidence
# (use TaxaTools::common_to_scientific() first if output has common names)
birdnet_df <- data.frame(
  observation_id  = c("clip_001", "clip_001", "clip_001"),
  taxon_name      = c("Melospiza melodia", "Passerella iliaca", "Junco hyemalis"),
  taxon_name_rank = c("species",           "species",           "species"),
  family          = c("Passerellidae",     "Passerellidae",     "Passerellidae"),
  genus           = c("Melospiza",         "Passerella",        "Junco"),
  species         = c("Melospiza melodia", "Passerella iliaca", "Junco hyemalis"),
  score_original  = c(0.87, 0.09, 0.04)   # BirdNET confidence scores
)

# Step 1: add H2/H3 placeholder rows: one genus ring per matched genus and one
# family ring per matched family. BirdNET's label set is published
# (BirdNET_GLOBAL_6K_V2.4_Labels.txt, "Scientific_Common" per line); passing it
# makes rings = "auto" resolve to "all_ranks" (a ring at every rank). Without it
# the call uses rings = "anchor" (one genus and one family ring) and prints why.
birdnet_labels <- sub("_.*$", "", readLines("BirdNET_GLOBAL_6K_V2.4_Labels.txt"))
hyp_df <- unreferenced_candidates(birdnet_df,
            rank_system = c("family", "genus", "species"),
            reference_species = birdnet_labels)

# Step 2: ratio-normalise; top candidate = 1.0, lower ones proportionally less
likelihoods <- assign_scores(hyp_df, score_type = "probability")

# Feed directly to TaxaAssign:
joined     <- TaxaAssign::join_priors(likelihoods, my_priors,
                                      backbone_id = 11)   # 11 = GBIF; 4 = NCBI
posteriors <- TaxaAssign::compute_posterior(joined)
```

If you only have top-1 BirdNET output and cannot recover the full ranked
list, use `score_type = "none"`: posteriors will be proportional to
TaxaExpect priors alone (the confidence score is ignored).

### What `score_type = "probability"` assumes

This path uses a classifier's softmax score as a likelihood, which needs
two cautions. First, a softmax score is closer to a posterior than to a
likelihood. It carries the frequencies of the classes the classifier was
trained on, and sometimes a built-in location prior (see the TaxaMatch
README on iNaturalist's `combined_score`). Second, H2 and H3 receive the
median ratio of their referenced relatives, so their likelihood never
exceeds the best referenced candidate's. The evidence alone can never
favour an unreferenced species over the best match; only its prior can.
A trained model avoids both problems when reference-vs-reference scores
exist for the classifier (`train_likelihood_model()`, then
`evaluate_likelihoods()`). There, each hypothesis's likelihood is a
density of the observed score and gap, and a weak match can favour H2
over H1.

### Common names in classifier output

If your classifier outputs common names rather than scientific names,
convert them first with `TaxaTools::common_to_scientific()`:

``` r
library(TaxaTools)

sci <- common_to_scientific(
  common_names = c("White-tailed Deer", "Raccoon", "Wild Turkey"),
  taxon_group  = "mammals and birds",
  location     = "Eastern USA"
)
sci[, c("common_name", "scientific_name_verified", "verified")]
```

## No-Score Pathway

When match scores are unavailable, morphology-based identifications,
expert IDs, upranked consensus outputs from a previous run, or any
source that yields a taxon name but no similarity score,
`unreferenced_candidates()` + `assign_scores(score_type = "none")`
builds a degenerate likelihood object that bypasses `TaxaMatch` and
`evaluate_likelihoods()` entirely.

Two placeholder rows are added per observation:

- H2
(unreferenced_species), a placeholder for any species in the same genus
not in the reference database
- H3 (unreferenced_genus), a placeholder
for any genus in the same family not in the reference database

All `score_likelihood` values are set to 1.0 (uniform), so posteriors
are proportional to TaxaExpect priors once joined by
`TaxaAssign::join_priors()` and passed to
`TaxaAssign::compute_posterior()`.

``` r
library(TaxaLikely)

# Consensus taxon assignments with no match scores
consensus_df <- data.frame(
  observation_id  = c("obs1", "obs2", "obs3"),
  taxon_name      = c("Salmo salar", "Salvelinus", "Cyprinus carpio"),
  taxon_name_rank = c("species",     "genus",      "species"),
  family          = c("Salmonidae",  "Salmonidae",  "Cyprinidae"),
  genus           = c("Salmo",       "Salvelinus",  "Cyprinus"),
  species         = c("Salmo salar", NA_character_, "Cyprinus carpio")
)

# Step 1: add H2/H3 placeholder rows. Expert IDs have no label set, so
# rings = "auto" uses "anchor" (and says so): one genus and one family ring
# next to the best label.
hyp_df <- unreferenced_candidates(
  match_df    = consensus_df,
  rank_system = c("family", "genus", "species")
)

# Step 2: set all score_likelihood = 1.0
likelihoods <- assign_scores(hyp_df, score_type = "none")

# Three rows per observation (H1 + H2 + H3); all score_likelihood = 1.0.
# Feed directly to TaxaAssign; posteriors will be proportional to priors:
joined     <- TaxaAssign::join_priors(likelihoods, my_priors,
                                      backbone_id = 11)   # 11 = GBIF; 4 = NCBI
posteriors <- TaxaAssign::compute_posterior(joined)
```

### When to use this pathway

-   Morphology or expert IDs that have no match scores
-   Consensus outputs upranked to genus or family (score discrimination
    failed; use priors to probe which species is most likely)
-   Stability checks: does an unreferenced congener have a higher prior
    than the consensus species? If so, flag for review.
-   Mixed datasets: run `evaluate_likelihoods()` on scored observations
    and `unreferenced_candidates()` + `assign_scores()` on unscored
    ones, then `dplyr::bind_rows()` the outputs before calling
    `compute_posterior()`.

See `inst/workflows/6_no_score_pathway_workflow.R` for a full example.

## Vignettes

-   [Score to Likelihood](vignettes/score-to-likelihood.Rmd): full
    workflow

## Part of TaxaID

TaxaLikely receives match data from TaxaMatch and produces likelihoods
calibrated against reference-to-reference comparisons for TaxaAssign (posterior computation).

Ecosystem: TaxaMatch -\> TaxaLikely -\> TaxaAssign

See the [TaxaID README](../README.md) for
ecosystem overview and installation instructions.

## Citation

Lafferty, K.D., TaxaID: A modular R ecosystem for Bayesian taxonomic
assignment: U.S. Geological Survey software release,
<https://doi.org/10.5066/P16BWWPS>.

## Software Requirements

-   R (\>= 4.1.0; R Core Team 2025)
-   TaxaTools (foundation package, installed first)
-   DECIPHER (Wright 2016) and Biostrings (Bioconductor, Gentleman et
    al. 2004; required for `build_sequence_matrix()` only)
-   rentrez and xml2 (for NCBI reference fetching and coverage auditing)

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

Anscombe, F.J. (1948). The transformation of Poisson, binomial and
negative-binomial data. *Biometrika*, 35(3/4), 246--254.

Efron, B. and Morris, C. (1973). Stein's estimation rule and its
competitors: an empirical Bayes approach. *Journal of the American
Statistical Association*, 68(341), 117--130.

Gentleman, R.C., Carey, V.J., Bates, D.M., Bolstad, B., Dettling, M.,
Dudoit, S., Ellis, B., Gautier, L., Ge, Y., Gentry, J., Hornik, K.,
Hothorn, T., Huber, W., Iacus, S., Irizarry, R., Leisch, F., Li, C.,
Maechler, M., Rossini, A.J., Sawitzki, G., Smith, C., Smyth, G.,
Tierney, L., Yang, J.Y.H. and Zhang, J. (2004). Bioconductor: open
software development for computational biology and bioinformatics.
*Genome Biology*, 5, R80.

R Core Team (2025). R: A Language and Environment for Statistical
Computing. V.4.5.2. R Foundation for Statistical Computing, Vienna,
Austria. <https://www.r-project.org>

Wright, E.S. (2016). Using DECIPHER v2.0 to analyze big biological
sequence data in R. *The R Journal*, 8(1), 352--359.

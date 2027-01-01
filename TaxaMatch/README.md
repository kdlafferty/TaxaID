---
editor_options:
  markdown:
    wrap: 72
---

# TaxaMatch

Store and standardize biological match data for the
[TaxaID](../README.md) ecosystem. Ingests raw
match results from external classification tools and produces a
canonical match object for input to TaxaLikely (likelihood conversion)
or TaxaAssign (direct assignment).

The main input to TaxaID is a table where each row pairs an observation
(sequence, image, or sound recording) with a candidate taxon from a
reference database and a match score indicating their similarity. An
observation often matches more than one candidate (typically \>1 row per
observation). TaxaMatch standardizes column names and taxonomy so that
downstream packages can interpret this table. Standardization is a
prerequisite for calibrating scores into likelihoods: without it, raw
scores may be mistaken for probabilities, leading to overconfident or
inconsistent assignments.

TaxaMatch can also produce match tables from raw sequence data via NCBI
(National Center for Biotechnology Information, U.S. National Library of
Medicine, National Institutes of Health, Bethesda, Maryland) BLAST
(Basic Local Alignment Search Tool; Altschul et al. 1990), though most
users will start from an existing bioinformatics pipeline.

## Supported Data Types

| Data type | Input format | Function |
|------------------------|------------------------|------------------------|
| DNA sequences | DADA2 seqtab, FASTA, DNAStringSet | `read_sequence_table()` |
| BLAST results | Remote NCBI or local rBLAST | `blast_sequences()` |
| Images | Animl CSV export | `read_animl_output()` |
| Images (iNat CV) | iNaturalist CV API (live submission) | `score_image_inat()` |
| Acoustics | BirdNET-Analyzer CSV | `read_birdnet_output()` |

## Installation

``` r
# Requires TaxaTools (foundation package)
devtools::install("path/to/TaxaTools")
devtools::install("path/to/TaxaMatch")
```

## Quick Start {#quick-start}

``` r
library(TaxaMatch)

# 1. Read DADA2 output (a sequence table is a matrix, so read it first)
seqs <- read_sequence_table(readRDS("seqtab_nochim.rds"))

# 2. Filter by length and abundance
filtered <- filter_sequences(seqs, min_length = 100, max_length = 300,
                             min_abundance = 10)

# 3. BLAST against NCBI
blast_hits <- blast_sequences(filtered, database = "nt",
                              barcode_term = "12S",
                              min_score = 80)

# 4. Standardize to canonical match object
match_df <- standardize_match_data(blast_hits,
                                   observation_id_col = "qseqid",
                                   score_col = "pident")

# 5. Remove redundant higher-rank hypotheses
match_df <- filter_redundant_hypotheses(match_df)
# Result: one row per observation_id x taxon hypothesis, ready for TaxaLikely
```

## Key Functions

-   `read_sequence_table()`: ingest DADA2 seqtab matrix, FASTA, or
    DNAStringSet. When reading a data frame it auto-detects the
    abundance columns, screening them both by name and by value (read
    counts are non-negative and whole) so a BLAST-annotated table's
    `pident`/`bitscore`/`evalue` are not summed into abundance.
    Auto-detection cannot be made complete (an integer metric under an
    unrecognised name would still be summed), so pass `abundance_cols`
    explicitly when you need certainty.
-   `filter_sequences()`: filter ASVs by length range and minimum
    abundance
-   `blast_sequences()`: remote NCBI BLAST or local rBLAST with score
    window filtering and taxonomy resolution
-   `read_birdnet_output()`: ingest BirdNET-Analyzer CSV files;
    `observation_id` encodes recording + time window
    (`"{stem}_{start_s}-{end_s}"`); `score` is BirdNET confidence (0--1)
-   `read_animl_output()`: ingest Animl (MegaDetector + SpeciesNet)
    camera trap CSV; `observation_id` = image filename stem;
    configurable column names; supports long and wide (`n_candidates`)
    formats
-   `standardize_match_data()`: canonical column names, taxonomy
    derivation via `TaxaTools::create_taxon_names()`; with `registry`,
    the taxon registry's identifiers as a `taxon_id` column
-   `filter_redundant_hypotheses()`: drop coarser-rank rows superseded
    by finer-rank rows within the same lineage and observation
-   `report_match()`: summarize matching for `assemble_report()`
-   `corroborate_references_locally()`: free, zero-NCBI-cost first-pass
    reference check using your own reference set; see [Reference
    Accession Quality](#reference-accession-quality)
-   `evaluate_reference_accessions()`: BLAST-based reference-accession
    quality screen; see [Reference Accession
    Quality](#reference-accession-quality). The trimming gate asks
    whether a deposit exceeds its marker's longest plausible length, not
    the amplicon the queries actually cover, so a full-length deposit
    can be screened whole and its percent identities then describe a
    wider region than the queries. `query_over_amplicon` marks every
    such row and a call containing any of them warns once with the count
    and the median and longest submitted length; `query_len_submitted`
    and `query_trim_path` report what was submitted and how it was
    trimmed. What is submitted is unchanged -- this makes the
    miscalibration visible rather than correcting it
-   `score_reference_labels()`: combines the local and BLAST checks into
    one `reference_action` verdict per accession
-   `flag_incongruent_references()` / `remove_incongruent_references()`:
    annotate or remove candidates flagged by
    `evaluate_reference_accessions()`
-   `review_flagged_accessions()`: LLM second-look review of
    flagged/borderline reference accessions. `on_unreviewed` decides what happens when
    accessions in scope come back with no verdict -- `"warn"` (default),
    `"error"` or `"ignore"` -- and the unreviewed accessions are recorded
    on the result either way, because `NA` in the appended columns cannot
    distinguish "not reviewed" from "reviewed and found acceptable"

Site and spatial grouping:

-   `build_site_table()`: produce one standardized site table
    (`observation_id`, `lat`, `lon`, `observed_on`) regardless of which
    data-type pathway produced the match object
-   `join_event_site_metadata()`: join an event-level detections table
    to a separately maintained site metadata table to build a `site_df`
-   `group_observations_by_bbox()`: let the user draw bounding boxes to
    group observations into spatial groups for a pooled occurrence and
    reference fetch; observations outside any drawn box keep their own
    grid-snapped group rather than being dropped
-   `assign_spatial_group()`: manually set `spatial_group_id` for a
    named set of observations, guarding against silently expanding an
    existing group's membership

Taxonomy backbone:

-   `add_lowest_consistent_rank()`: find the finest taxonomic rank that
    is unambiguous across all of an observation's candidate rows
-   `convert_taxonomy_backbone()`: replace a match object's rank columns
    with a target taxonomic backbone's hierarchy, column by column,
    wherever the target backbone provides a value

Reference accession quality, additional tools:

-   `match_driving_accessions()`: find accessions that are the
    max-scoring match for their species for at least one observation,
    the only ones whose reference-quality verdict can change an
    assignment
-   `refine_reference_verdicts()`: re-run
    `evaluate_reference_accessions()`'s verdicts weighting each
    corroborating neighbour by its own trustworthiness, iterated to a
    fixpoint
-   `resolve_review_overrides()`: turn `review_flagged_accessions()`'s
    LLM second-look verdicts into `remove_incongruent_references()`'s
    `override_accessions` argument
-   `verify_removal_candidates()`: re-evaluate only the accessions a
    screen would remove, at a wider evidence window, and report which
    stop being removable, without writing anything back

The reference screen above is for sequences. For an image or sound
classifier's labelled validation set, use
`TaxaLikely::train_likelihood_model()` (its default
`expected_confusion = "auto"` judges each item against its species'
measured confusion profile) and
`review_flagged_accessions(data_type = "image")` or `"acoustic"`.

Confusion pairs (expected confusion between two taxa: a mimic, a cryptic
pair, a marker that cannot separate them):

-   `as_confusion_pairs()`: validate a confusion-pairs table and fill its
    default columns
-   `read_confusion_pairs()` / `write_confusion_pairs()`: read and write
    a confusion-pairs store
-   `confusion_pairs_from_review()`: turn adjudicated "systematic
    confusion" reviews into store rows
-   `confusion_summary()`: which clades each species' references hit in
    the sequence screen, by species pair (systematic or one-off)

`TaxaLikely::add_mimic_candidates()` reads the store.

## Acoustic Workflow

BirdNET-Analyzer is a free tool, written in Python (Python Software
Foundation, Wilmington, Delaware), from the Cornell Lab of Ornithology
(Cornell University, Ithaca, New York) that classifies bird
vocalizations in audio files.

Install BirdNET-Analyzer (requires Python 3.9+, \~100 MB model
download):

``` bash
pip3 install birdnetlib
```

Analyze audio files and read results into R:

``` r
library(TaxaMatch)

# Run BirdNET-Analyzer on a directory of audio files
script <- '
from birdnetlib import Recording
from birdnetlib.analyzer import Analyzer
import os, csv

os.makedirs("birdnet_results", exist_ok=True)
analyzer = Analyzer()
for fname in os.listdir("reference_audio/"):
    if not fname.endswith(".mp3"):
        continue
    rec = Recording(analyzer, os.path.join("reference_audio/", fname),
                    lat=37.5, lon=-122.0, min_conf=0.1)
    rec.analyze()
    out = os.path.join("birdnet_results", fname.replace(".mp3", ".BirdNET.results.csv"))
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["Start (s)", "End (s)", "Scientific name", "Common name", "Confidence"])
        for d in rec.detections:
            w.writerow([d["start_time"], d["end_time"],
                        d["scientific_name"], d["common_name"], d["confidence"]])
'
writeLines(script, "/tmp/run_birdnet.py")
system("python3 /tmp/run_birdnet.py")

# Read results into match object format
match_df <- read_birdnet_output("birdnet_results/",
                                min_confidence = 0.1,
                                top_n          = 3L)

# Standardize and pass to TaxaLikely
match_df <- standardize_match_data(match_df,
                                   observation_id_col = "observation_id",
                                   score_col          = "score")
```

Expected BirdNET output format: one CSV per audio file, named
`recording.BirdNET.results.csv`, with columns `Start (s)`, `End (s)`,
`Scientific name`, `Common name`, `Confidence`. The BirdNET-Analyzer
default produces up to 3 detections per 3-second window. Use `top_n = 1`
to keep only the best candidate per window.

Reference training workflow: download ground-truth recordings from
Xeno-canto (Xeno-canto Foundation, Netherlands, with support from
Naturalis Biodiversity Center, Leiden; <https://xeno-canto.org/>) with
`TaxaLikely::fetch_xc_recording_locations()`, run BirdNET-Analyzer on
the downloaded audio, then join detections back to the known species via
`source_file` to label H1/H2/H3 training examples.

## Camera Trap Image Workflow

`animl` (Swanson and Tobler; Conservation Technology Lab, San Diego Zoo
Wildlife Alliance, San Diego, California) is an R package on CRAN that
wraps MegaDetector (Microsoft AI for Earth; Microsoft Corporation,
Redmond, Washington) and SpeciesNet (Google LLC, Mountain View,
California) to classify camera trap images, an approach with a long
track record in ecology (Tabak et al. 2019). Install it with
`install.packages("animl")` (requires Python \>= 3.12 via `reticulate`).

Read Animl results into match object format:

``` r
library(TaxaMatch)

# Long-format Animl CSV (one row per image x candidate species)
match_df <- read_animl_output(
  "animl_results/",        # directory of Animl export CSVs
  min_confidence = 0.5     # drop low-confidence detections
) |>
  # Remove non-wildlife detections before standardizing
  subset(!species %in% c("empty", "human", "vehicle"))

# Wide-format output (pred1/score1, pred2/score2, pred3/score3 per row)
match_df_wide <- read_animl_output(
  "animl_results/wide.csv",
  species_col  = "pred",
  score_col    = "score",
  n_candidates = 3L
)

# Standardize and pass to TaxaLikely
match_df <- standardize_match_data(match_df,
                                   observation_id_col = "observation_id",
                                   score_col          = "score")
```

Expected Animl output format (long): one or more CSV files with columns
`FileName`, `prediction`, `confidence`. `FileName` is the image path;
`prediction` is the species label (scientific name, `"empty"`,
`"human"`, or `"vehicle"`); `confidence` is the classifier posterior
(0--1). Column names are configurable via `file_col`, `species_col`, and
`score_col`.

Coverage audit: check which expected species are absent from the
classifier's known list with
`TaxaLikely::audit_acoustic_coverage(plausible_species, reference_species)`.
Reshape the result's `$unreferenced` vector into the `unreferenced_df` taken
by `TaxaLikely::expand_unreferenced_hypotheses()`, which needs `species`,
`genus` and `family` columns.

### Confirmed vs. Unconfirmed Assignments

Animl output typically contains two classes of predictions: confident
species-level assignments and lower-confidence results where SpeciesNet
falls back to a coarse "Animal" label. TaxaID handles both:

-   Confirmed species proceed directly through the likelihood pipeline
-   "Animal" / unconfirmed can be re-scored with `score_image_inat()`
    (iNaturalist CV API), flagged for manual review, or carried forward
    as prior-only assignments

### MegaDetector

MegaDetector (Microsoft AI for Earth) detects whether an image contains
an animal, human, or vehicle. It does not classify to species. Animl
wraps MegaDetector as its first stage to remove empty frames before
species classification. If you run MegaDetector standalone (without
Animl), filter its output to `detection_conf >= threshold` before
passing images to a species classifier; TaxaID does not read
MegaDetector output directly.

Coverage column: `read_animl_output()` can retain the bounding box area
(width × height, normalised 0--1) as a `coverage` column when
`bbox_cols` are specified. Smaller bounding boxes indicate a partially
visible or distant animal: lower evidence per detection, directly
analogous to DNA alignment coverage and acoustic recording quality.
Apply a minimum-coverage threshold directly against this column before
model training (e.g. `df[df$coverage >= threshold, ]`) if desired, but
be cautious: hard exclusion on an imperfect quality proxy risks
systematically dropping whole taxa rather than just trimming noise.
Check whether the excluded records cluster in particular species before
trusting the result.

## Other Image Classifiers

The match object format is classifier-agnostic. Three dedicated reader
functions are available; any other tool that returns a species label and
a confidence score per image can be adapted manually.

iNaturalist computer vision (direct submission): iNaturalist (a joint
initiative of the California Academy of Sciences and the National
Geographic Society, San Francisco, California). `score_image_inat()`
submits image files directly to the iNaturalist CV API and returns a
match object in one step. Supply a directory, file vector, or single
image. If images have GPS EXIF metadata, location is read automatically;
otherwise supply `lat`, `lng`, and `observed_on`. Scores are in
iNaturalist's 0--100 softmax scale (do not rescale). Requires an
iNaturalist API token (`INAT_API_TOKEN` environment variable; free
account).

``` r
match_df <- score_image_inat(
  "photos/",
  lat = 34.10, lng = -119.07, observed_on = "2024-09-15"
)
```

Scores that already contain a prior: `combined_score` is the vision score
weighted by iNaturalist's geomodel, so it already carries a geographic
prior, and when location is sent iNaturalist also chooses which candidates
to return by it. If TaxaExpect priors are joined downstream, geography would
be counted twice. So both iNaturalist functions use the image-only vision
score by default: `score_image_inat(score_source = "vision")` sends the image
without location (the location is still returned for TaxaExpect), and
`read_inaturalist_cv_output(score_type = "vision")` reads `vision_score`
(save those responses without location too). Use `"combined"` only when no
TaxaExpect prior is used. The same applies to any classifier run with
its own location or species-list filter: run it without the filter, or
treat its candidate list as already screened by its own range model.
`read_speciesnet_output()` reads SpeciesNet's scores from before
geofencing, so it needs no change.

iNaturalist computer vision (saved JSON): returns a ranked list of up to
10 candidate taxa (species, genus, or family) with confidence scores on a
0--100 scale via the public API (the v1 `computervision/score_image`
endpoint that `score_image_inat()` also calls).
Its 108,000+ taxon training set covers general wildlife globally. Use
`read_inaturalist_cv_output()` on saved JSON response files:

``` r
# Save API response as JSON (one file per image), then:
inat_df <- read_inaturalist_cv_output(
  "inat_results/",        # directory of per-image JSON files
  score_type     = "vision",   # the default; image-only score
  min_confidence = 5,          # scores are on the 0--100 scale
  top_n          = 5L
) |> subset(taxon_rank == "species")
```

SpeciesNet (Google, `google/cameratrapai`) processes camera trap images
with an EfficientNetV2-M classifier + MegaDetector ensemble, covering
2,000+ labels spanning any taxonomic rank (species down to class) plus
non-animal categories. Use `read_speciesnet_output()` on the batch
predictions JSON:

``` r
# Run SpeciesNet: python -m speciesnet.scripts.run_model \
#   --folders images/ --predictions_json speciesnet_predictions.json
sn_df <- read_speciesnet_output(
  "speciesnet_predictions.json",
  min_confidence = 0.3
) |> subset(!is.na(taxon_rank))
```

InsectNet (Chiranjeevi et al. 2025; Iowa State University, Ames, Iowa;
<https://insectapp.las.iastate.edu>) targets insects (2,526 species, 17
orders) with 96.4% top-1 accuracy. Unlike the classifiers above, it
returns conformal prediction sets rather than a single ranked-confidence
list: a set of species guaranteed to contain the true species with
≥97.5% probability. It also flags out-of-distribution images with an
energy-based OOD score. The conformal output format is not currently
compatible with the score-based likelihood model in TaxaLikely without
access to the underlying softmax scores. A web interface is available;
programmatic access to model weights is described in the paper but no
public API exists at time of writing.

| Classifier | Reader function | Score type | R package |
|------------------|------------------|------------------|------------------|
| Animl / SpeciesNet | `read_animl_output()` | Confidence 0--1 | `animl` (CRAN) |
| iNaturalist CV (direct) | `score_image_inat()` | Softmax 0--100 | Free API (token required) |
| iNaturalist CV (saved JSON) | `read_inaturalist_cv_output()` | Softmax 0--100 | `rinat` (indirect) |
| SpeciesNet (`google/cameratrapai`) | `read_speciesnet_output()` | Confidence 0--1 | Python `speciesnet` |
| InsectNet | (not yet compatible) | Conformal sets | Web app only |

## Reference Accession Quality {#reference-accession-quality}

A mislabeled reference in the underlying database produces confident
but wrong assignments that propagate to every query matching it. Yet
mislables are rare, and defining a mislabel is a serious accusation.
Mistakenly removing evidence that is not mislabled can weaken downstream
likelihood models by making evidence appear more discriminating than it
is. Thus, I recommend taking time to assess suspicious references before
condemning them.

TaxaMatch can screen the actual candidate accessions your queries match
against, before they're trusted as candidates or used to train a
likelihood model, independent of whatever else happens to be in a
caller's own taxon list. This applies equally to a training reference
set (screen it before
`TaxaLikely::build_sequence_matrix()`/`train_likelihood_model()`; training
itself reports only a library-internal check, built from these same
functions) and to the accessions your query candidates actually matched.

Unfortunately, screening many thousands of references by for mislabeling
can be very time consuming. Pack a lunch.

### The recommended screen: a free check first, then investigate only where needed

`corroborate_references_locally()` is a free, low-effort first pass:
does an independent conspecific (a different submission batch) already
in your own reference set corroborate each accession's label at high
identity over real sequence overlap? Here it is tuned for DNA sequences
but should be adaptable to other data types. Run this before BLASTing
anything. `evaluate_reference_accessions()`'s
`skip_locally_corroborated = TRUE` (the default) skips every accession
this step already resolves, so only the genuinely ambiguous remainder
ever costs a BLAST call.

How much effort this saves depends on how densely your own reference set
covers the taxa in it. On one real multi-marker set of 6,618 accessions
it resolved 53% in about three tenths of a second without BLAST. Note
that `same_batch_only` is deliberately not counted as corroborated: a
submission corroborating itself is not independent evidence.

``` r
# 1. Free, zero-NCBI-cost: does an independent conspecific already in your
#    own reference set corroborate each accession's label?
local_corr <- corroborate_references_locally(seq_matrix, reference_df)
table(local_corr$local_tier)   # singleton / same_batch_only / disagree / corroborated

# 2. BLAST against a broad, independent database -- only for accessions the
#    free check couldn't resolve.
ref_eval <- evaluate_reference_accessions(
  unique(reference_df$composite_id),
  barcode_term = "MiFishU",
  local_corroboration = local_corr,
  skip_locally_corroborated = TRUE,
  cache_dir = "ref_eval_cache"   # persists across reruns
)

# 3. Combine both signals into one keep/remove verdict per accession.
ref_labeled <- score_reference_labels(ref_eval, local_corroboration = local_corr)
bad_accessions <- ref_labeled$accession[ref_labeled$reference_action == "remove"]

# 4. Exclude before training a likelihood model.
reference_df_clean <- reference_df[!reference_df$composite_id %in% bad_accessions, ]
```

On a real Great Lakes fish reference set (\~2,650 accessions), this
pattern resolved most accessions for free via local corroboration and
BLASTed only the remainder: of the \~230 accessions that ever looked
questionable under any measure tried, only 3 of these were confirmed
genuine mislabels. Most apparent problems are same-submission-batch
artifacts or tight-congener confusion a broad, independent database can
correctly clear.

`score_reference_labels()`'s `reference_action` is `"keep"`/`"caution"`/
`"inspect"`/`"remove"`/`"untested"`. `"caution"`/`"inspect"` mark
accessions worth a human look without being confident enough to remove
outright, and a locally-corroborated accession can veto an
otherwise-`"remove"` BLAST verdict down to `"inspect"`
(`action_reason = "vetoed_by_local_corroboration"`). See
`score_reference_labels()`'s own documentation for the full decision
framework, and `review_flagged_accessions()` (below) for an optional LLM
second look at ambiguous cases before removing anything.

`evaluate_reference_accessions()` BLASTs each accession's own deposited
sequence against a broad, unrestricted NCBI database, keeps hits that
are genuinely independent (not the same submission batch), and asks
whether the closest independent hits agree with the accession's own
listed taxon.

Getting an accession list from your own downloaded/BLASTed sequences:
`evaluate_reference_accessions()` takes NCBI accessions, not sequences
directly, but you don't need to look any up by hand. `blast_sequences()`
(see [Quick Start](#quick-start) above) already returns the reference
database's own accession for every hit, so the accessions worth
screening are just the candidates your own queries actually matched:

``` r
blast_hits <- blast_sequences(filtered, database = "nt", barcode_term = "12S")

qc <- evaluate_reference_accessions(
  unique(blast_hits$accession),
  cache_dir = tools::R_user_dir("TaxaMatch", "cache")
)
qc[, c("accession", "listed_taxon", "hierarchy_flag", "finest_common_rank")]
```

If instead you're starting from a locally downloaded reference FASTA
(e.g. fetched via `TaxaLikely::fetch_ncbi_reference_sequences()` or
downloaded by hand from NCBI) rather than your own BLAST hits,
`read_sequence_table()` already extracts the accession from each
header's first whitespace-delimited token (default
`header_format = "none"`), no manual header parsing needed:

``` r
ref_seqs <- read_sequence_table("my_reference_sequences.fasta")
qc <- evaluate_reference_accessions(unique(ref_seqs$accession))
```

`evaluate_reference_accessions()` re-fetches each accession's own
sequence from NCBI directly (it doesn't take a sequence as input). This
only needs the accession strings, not the downloaded sequence content
itself.

`hierarchy_flag` is `"congruent"` / `"incongruent"` /
`"insufficient_independent_evidence"`. `"incongruent"` is not a verdict
on its own: a genuine mislabel and "this marker has poor resolving power
for this lineage" produce the same flag. The identity diagnostics
(`best_agreeing_pident`, `best_disagreeing_pident`,
`best_disagreeing_taxon`, `congruent_evidence_exists_anywhere`)
distinguish them. Read
[`inst/reference_accession_evaluation_guide.md`](inst/reference_accession_evaluation_guide.md)
before acting on a flagged accession.

Consume the result with `flag_incongruent_references()` (the recommended
default: annotates a match object, never removes a row) or
`remove_incongruent_references()` (a deliberate, reviewed opt-in that
drops `"incongruent"` rows):

``` r
match_df <- flag_incongruent_references(match_df, qc)
```

For a deeper dive on one specific flagged accession,
`investigate_flagged_accession()` (singular) /
`investigate_flagged_accessions()` (batch) re-BLAST against the
accession's own listed species and its top disagreeing taxon
specifically, with cached results. `check_marker_mismatch()` is a cheap
pre-check: does the record's own annotated `/gene`/`/product` qualifier
actually match the marker an evaluation was scoped to (catches e.g. a
16S sequence deposited under a 12S-scoped audit).

A large accession list is resilient to NCBI rate-limiting/CPU-budget
throttling by default. `evaluate_reference_accessions()` processes
accessions `chunk_size` at a time (default `200L`), writing the
persistent cache after each chunk rather than once at the end, so an
interruption only loses whatever chunk was still in flight. If
`blast_sequences()`'s own circuit breaker
(`max_consecutive_batch_failures`, default `3L`) detects sustained batch
failures, `evaluate_reference_accessions()` stops itself early rather
than grinding through every remaining accession at up to 30 minutes per
doomed BLAST batch. Everything evaluated so far stays cached, and a
`message()` reports how much completed and recommends a pause before
calling the exact same command again to resume (already-cached
accessions are read straight from cache, not re-BLASTed):

``` r
qc <- evaluate_reference_accessions(large_accession_list, cache_dir = my_cache_dir)
# if NCBI throttles partway through:
#   evaluate_reference_accessions(): stopped early -- NCBI appears to be
#   rate-limiting or CPU-throttling this connection.
#     412 of 1183 accession(s) resolved this call (34.8%); 771 still pending.
#     ...
#   Recommended: wait at least 15 minutes, then call evaluate_reference_
#   accessions() again with the SAME accessions and cache_dir.
attr(qc, "run_summary")  # n_total, n_evaluated_this_call, pct_complete, ...
```

LLM second-look review: `review_flagged_accessions()` sends the
flagged/borderline subset
(`hierarchy_flag %in% c("incongruent", "insufficient_independent_evidence")`
plus non-species-resolved accessions) to an LLM for a free-text second
look, the same "narrative judgment layer on top of statistical flags,
never replacing them" pattern `TaxaFlag::review_assignments()` uses for
posterior assignments. It adds what the statistical check can't,
recognizing a known hybrid-cross name or an informal specimen code, but
never re-decides `hierarchy_flag` itself. LLM calls require the expense
of an API, so this also caches: an accession already reviewed with
unchanged inputs is served from `cache_dir` instead of a fresh call, but
a genuine change (e.g. re-running `evaluate_reference_accessions()`
flips `hierarchy_flag` or `best_disagreeing_taxon` for that accession)
triggers a real re-review automatically. The cache is keyed on a content
fingerprint of the review-relevant columns, not just the accession name:

``` r
qc_reviewed <- review_flagged_accessions(qc, cache_dir = my_cache_dir)
qc_reviewed[!is.na(qc_reviewed$accession_review_comment),
           c("accession", "accession_likely_explanation", "accession_review_comment",
             "accession_review_cache_hit")]

# Re-running the same call makes zero new LLM calls -- everything with
# unchanged inputs is served from cache_dir.
```

## Downstream Tools

TaxaMatch produces a match object; TaxaLikely converts scores to
likelihoods; TaxaAssign computes Bayesian posteriors. From there:

-   cameratrappr: detection rates, activity patterns, survey design from
    camera trap data
-   Distance / unmarked: occupancy and abundance modeling
-   TaxaFlag: flags anomalous detections (lab contamination, geographic
    outliers)

TaxaMatch's `observation_id` (image filename stem for camera traps,
`{recording}_{start}-{end}` for acoustics) links posteriors back to the
original media files for review.

## Match Object Output

The canonical match object has one row per `observation_id` x reference
match:

| Column | Description |
|----|----|
| `observation_id` | Query identifier (ESV/ASV ID) |
| `score_original` | Raw match score (original scale, never modified) |
| `taxon_name` | Best taxon label at finest available rank |
| `taxon_name_rank` | Rank of `taxon_name` (species, genus, etc.) |
| `family`, `genus`, `species`, ... | Taxonomy columns |

`blast_sequences()` also attaches `attr(match_obj, "report_params")`
(`method`, `database`, `min_score`, `min_query_coverage`, `n_samples`).
`min_query_coverage` is the alignment-coverage floor the match object
was built under;
`TaxaLikely::train_likelihood_model(min_pair_coverage =)` must equal it
as a fraction, and `TaxaLikely::evaluate_likelihoods()` reads it from
here to warn on a mismatch.

## Vignettes

-   [Match Standardization](vignettes/match-standardization.Rmd): full
    workflow

## Part of TaxaID

TaxaMatch standardizes match data for two downstream paths: TaxaLikely
(Bayesian likelihood model) or TaxaAssign (direct LLM-based assignment).

Ecosystem: TaxaTools -\> TaxaMatch -\> TaxaLikely -\> TaxaAssign

See the [TaxaID README](../README.md) for
ecosystem overview and installation instructions.

## Citation

Lafferty, K.D., TaxaID: A modular R ecosystem for Bayesian taxonomic
assignment: U.S. Geological Survey software release,
<https://doi.org/10.5066/P16BWWPS>.

## Software Requirements

-   R (\>= 4.1.0; R Core Team 2025)
-   TaxaTools (foundation package, installed first)
-   httr2 and rentrez (for remote NCBI BLAST)
-   Biostrings and rBLAST (Hahsler and Nagar 2024; optional, for local
    BLAST)
-   Python 3.9+ and birdnetlib (`pip3 install birdnetlib`; optional, for
    acoustic analysis via BirdNET-Analyzer)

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

Altschul, S.F., Gish, W., Miller, W., Myers, E.W. and Lipman, D.J.
(1990). Basic local alignment search tool. *Journal of Molecular
Biology*, 215(3), 403--410.

Chiranjeevi, S., Saadati, M., Deng, Z.K., Koushik, J., Jubery, T.Z.,
Mueller, D.S., O'Neal, M., Merchant, N., Singh, Aarti, Singh, A.K.,
Sarkar, S., Singh, Arti and Ganapathysubramanian, B. (2025). InsectNet:
Real-time identification of insects using an end-to-end machine learning
pipeline. *PNAS Nexus*, 4(1), pgae575.
<https://doi.org/10.1093/pnasnexus/pgae575>

Hahsler, M. and Nagar, A. (2024). rBLAST: R Interface for the Basic
Local Alignment Search Tool. R package version 0.99.4. Bioconductor.
<https://doi.org/10.18129/B9.bioc.rBLAST>

R Core Team (2025). R: A Language and Environment for Statistical
Computing. V.4.5.2. R Foundation for Statistical Computing, Vienna,
Austria. <https://www.r-project.org>

Tabak, M.A., Norouzzadeh, M.S., Wolfson, D.W., Sweeney, S.J.,
Vercauteren, K.C., Snow, N.P., Halseth, J.M., Di Salvo, P.A., Lewis,
J.S., White, M.D., Teton, B., Beasley, J.C., Schlichting, P.E.,
Boughton, R.K., Wight, B., Newkirk, E.S., Ivan, J.S., Odell, E.A.,
Brook, R.K., Lukacs, P.M., Moeller, A.K., Mandeville, E.G., Clune, J.
and Miller, R.S. (2019). Machine learning to classify animal species in
camera trap images: applications in ecology. *Methods in Ecology and
Evolution*, 10(4), 585--590.

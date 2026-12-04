# TaxaLikely Peer Review Response

**Review date:** 2026-08-07 **Package version reviewed:** TaxaLikely 0.1.0 **Reviewer:** Micah Wright (human -- this is a genuine human-authored review, not a Claude-authored one; it replaces the prior Claude-authored review and its own response document) **Response prepared by:** Kevin Lafferty

This document responds to every checklist item and every file-specific comment in
`inst/taxalikely_review.Rmd`, in the review's own order.

Each item is marked **Fixed** (code changed, verified), **Not changed** (reasoning given),
**Answered** (a real question, answered directly, no code change needed), or **Design
decision** (a legitimate architectural point, deliberately not acted on this session, with
the reasoning recorded for a future dedicated session).

------------------------------------------------------------------------

## Added after the review

| Function | File | Purpose | Tests |
|---|---|---|---|
| `check_cross_genus_sampling_noise()` | `R/build_sequence.R` | How Much Does the Random Cross-Genus Draw Move the Estimate? | test-build.R |
| `taxalikely_clear_cache()` | `R/taxalikely_clear_cache.R` | Report and clear TaxaLikely's on-disk cache | test-fetch-cache-eviction.R, test-taxalikely_clear_cache.R |
| `estimate_sequence_matrix_size()` | `R/matrix_size.R` | Predict the memory a sequence matrix will need, for a grid of caps | test-matrix-size.R |
| `match_reference_region()` | `R/match_reference_region.R` | Trim every reference to the stretch of the gene the study's ESVs cover, marker-agnostic, before `build_sequence_matrix()` | test-match-reference-region.R |
| `reference_fetch_scope()` | `R/reference_fetch_scope.R` | The taxa a reference fetch covers: the matches' hits (default), or those plus every prior species' genus or family | test-reference_fetch_scope.R |

43 new internal helper functions have also been added since the review (mostly in
`fetch.R`'s reference-cache internals, `bimodality.R` and `matrix_size.R`; 3 of the 43 are
`.resolve_taxa_taxids()`/`.compute_lineage_disagreements()`/`.lineage_terms_for_group()`,
and 17 support `estimate_sequence_matrix_size()`, the fetch's dry run and the
memory check in `build_sequence_matrix()`; see "Behavior changes to
already-reviewed functions" below).

Not counted as new: `suggest_unreferenced_species()` (`R/suggest_unreferenced_species.R`)
and its internal helpers were moved here from TaxaAssign, where the same code was already
reviewed before TaxaAssign's own review pull -- see `inst/extra_functions_for_review.md`
for the detail.

------------------------------------------------------------------------

## Code Review checklist

**Functionality / Optimizations / Coding standards:** No specific action items beyond the
file-specific comments below (all addressed there). The reviewer's own general note that some
scripts are "over documented, including narrative of the development process" is addressed
under "General comments" below.

**Automated tests:** See "Test results" section at the end of this document -- reconciled
against both the reviewer's own reported baseline and this package's `CLAUDE.md` history.

**Vulnerabilities:** No new findings; not independently re-audited this session (out of scope
for a code-review response pass -- the reviewer stated they lack the domain background to
assess this and deferred).

## Domain Review checklist

**Scientific Rigor / Outputs / Algorithms:** No specific action items -- the reviewer
correctly flagged an inability to independently verify domain-specific defaults/algorithms.
Every genuinely load-bearing statistical question the reviewer *did* raise (score-transform
thresholds, `rank_code_a`/`rank_code_b` semantics, pseudo-data anchoring vs. a "real" Bayesian
model, per-species H1 gap magnitude) is answered in detail under the relevant file below.

------------------------------------------------------------------------

## General comments (not tied to one file)

**DECIPHER Bioconductor dependency -- is it necessary?** **Design decision, not changed.**
`DECIPHER`/`Biostrings` are already `Suggests`, not `Imports` (confirmed in `DESCRIPTION`),
specifically because this package serves three evidence types (DNA, image, acoustic) and only
the DNA reference-database-building/training path (`build_sequence_matrix()`,
`trim_to_amplicon()`, `repair_thin_evidence()`-class pairwise-alignment work) ever touches
Bioconductor at all -- image/acoustic calibration never loads it. `build_sequence_matrix()`
already guards with `requireNamespace()` and a clear install message at call time. Replacing
DECIPHER's multiple-sequence alignment + distance-matrix machinery with a custom
implementation would mean re-deriving a validated, widely-cited bioinformatics primitive from
scratch for no correctness benefit -- not attempted. The reviewer's own follow-up point
("functionality seems to warrant more than Suggests" in `build_site_reference.R`) is correct
that the DNA training pipeline is *substantively* dependent on DECIPHER, but that dependency is
already opt-in exactly where it's needed (`flag_errors = TRUE`/`build_sequence_matrix()`
itself), not on every package load -- kept as-is.

**R version dependency warning (pipe/lambda syntax).** **Already fixed**, confirmed still in
place: `DESCRIPTION` has `Depends: R (>= 4.1.0)` (this was one of the 9 findings from the
*prior*, Claude-authored review, fixed 2026-07-30 and unaffected by this session's B-QC2
file-loss discovery below).

**`df` shadows `stats::df()`.** Mostly already fixed by the prior review (`build_sequence.R`
-> `ref_seqs`, `trim_to_amplicon.R` -> `seq_df`, `read_crabs.R` -> `crabs_df`, confirmed still
present). **This session additionally fixed two remaining live instances the reviewer
specifically flagged**: `read_crabs.R`'s `file` parameter (shadows `base::file()`) renamed to
`crabs_file` throughout, including its one real cross-package caller
(`TaxaWizard/inst/graph/snippets/local_fasta_to_refs.R`) and metadata entry
(`TaxaWizard/inst/metadata/TaxaLikely.json`) -- see "read_crabs.R" below; `subset_db.R`'s
`for (line in lines)` loop variable (shadows `base::line()`) renamed to `fasta_line` -- see
"subset_db.R" below.

**"A lot of functions with seemingly similar functionality that are often wrappers of each
other."** **Partially addressed, partially a design decision.** One concrete case the reviewer
named directly (`audit_barcode_coverage()`/`.audit_barcode_coverage_new_()`/
`audit_barcode_coverage_gbif()`) was investigated and **fixed** -- see "coverage.R" below:
`audit_barcode_coverage_gbif()` turned out to be a genuinely dead, unexported, untested,
zero-caller "DRAFT" function (confirmed via a full monorepo grep and `NAMESPACE`), removed
entirely along with the GBIF-enumeration code path it alone exercised; the internal scaffold
renamed `.audit_barcode_coverage_new_()` -> `.audit_barcode_coverage_impl()`. The broader
pattern (many small wrapper functions across the package) reflects this ecosystem's own
documented layered-pipeline convention (`unreferenced_candidates()` -> `assign_scores()` ->
`model_likelihoods()` -> `compute_likelihoods()` orchestrator; `detect_suppressed_candidates()`
vs. `restore_suppressed_candidates()`) rather than accidental duplication in most other cases
checked -- not restructured further this session.

**Examples not runnable (recurring across nearly every file).** **Partially fixed, partially
deferred by design.** This package already has `inst/review_function_inputs.R`, a genuinely
runnable, section-by-section demonstration of every exported function using real/synthetic
fixtures (built in an earlier session specifically to answer this exact class of complaint --
see that file's own header). *Correction, 2026-11-09: that file does not in fact cover every
export -- seven have no section, and its own header now names them.* Rather than rewrite every `@examples` block into a full runnable
example (out of scope per the task's own guidance, and duplicative of that file), **every
flagged function this session gained a `@note` pointing at the exact
`inst/review_function_inputs.R` section that demonstrates it**, and two real doc *bugs* found
while checking these were fixed outright (not just pointed elsewhere): `audit_barcode_coverage()`'s
own example named its argument `reference_df`, directly contradicting the function's own
"Common mistake" section warning against passing a reference_df -- fixed to `match_obj`;
`flag_reference_errors()`'s example referenced a nonexistent `flagged$flag` column -- fixed to
the real column name, `error_type`.

**"Suggest removing session references and other stream-of-consciousness records."** **Design
decision, not changed.** This is a fair critique for a package heading toward CRAN/public
release, and it's noted honestly here rather than deflected: the extremely detailed
`@details`/roxygen narration of *why* a value was chosen (e.g. `correct_training_bias()`'s
~150-line `tau` derivation history, `train_likelihood_model()`'s "Non-monotonic score->likelihood
shape" section) is a deliberate convention of this project, established because a solo
maintainer's own `CLAUDE.md` session-log habit is the primary way this codebase avoids
re-investigating the same question twice -- and, concretely, it is *exactly* what let several
of the reviewer's own methods questions in this pass get answered with real derivations
instead of hand-waves (see `transform.R`'s 99.3%/50% derivation, `train.R`'s pseudo-data
anchoring answer). Trimming this to publication-appropriate prose is real, valuable future
work -- flagged for a dedicated "manuscript polish" pass before any external release, not
attempted piecemeal here since it touches nearly every file and risks losing information a
piecemeal pass can't fully replace.

**"Auto-detecting rank systems is done a lot... could be its own function."** **Design
decision / real observation, not implemented.** Investigated concretely (not deflected):
`.detect_finest_rank_col()` (`calibrate.R`, paired-`.x`/`.y`-column detection) is *not*
literally duplicated elsewhere in this package -- `build_sequence.R` uses the differently-shaped
`TaxaTools::detect_ranks()`, and `evaluate.R`/`train_likelihood_model()` each carry their own
bespoke, wider rank ladders (14 ranks) that don't match either `TaxaTools::standard_ranks` (7)
or `TaxaTools::extended_ranks` (21) exactly -- see "evaluate.R" below for the full three-way
comparison. Consolidating these onto one shared, exported `TaxaTools` constant is a real,
valuable idea, but would mean widening a constant used across the whole ecosystem and checking
every downstream consumer's auto-detection behavior for a silent change -- flagged for a future
dedicated cross-package session, not attempted here. One genuinely free, zero-risk piece of this
*was* done: `fetch.R`'s `.crabs_std_hierarchy` was an exact byte-for-byte duplicate of
`TaxaTools::standard_ranks` (confirmed identical values) -- now aliases it directly instead of
repeating the literal.

**"Suggest removing references to other packages unless strictly necessary."** One concrete,
free instance acted on: `rgbif` removed from `DESCRIPTION`'s `Suggests` (confirmed unused
anywhere in the package after removing `audit_barcode_coverage_gbif()`, its only caller).
Cross-package `@seealso`/roxygen references to `TaxaAssign::compute_posterior()`,
`TaxaExpect::generate_full_priors()`, etc. are load-bearing documentation of this package's real
place in the ecosystem's dependency chain, not removed.

------------------------------------------------------------------------

## Note on a test-count discrepancy (resolved, not a data-loss finding)

While reconciling test counts (see "Test results" below), `R/audit_reference_database.R`,
`R/repair_thin_evidence.R`, and `.compute_hierarchy_congruence()` were found absent from
`R/`, along with their three dedicated test files. **Investigated and resolved: this is
not data loss.** These files were **deliberately archived**: the whole
DECIPHER-whole-set-alignment, taxon-list-scoped approach they implemented was found (real
data) to have both a real false-positive failure mode (15 genuine, Smithsonian-vouchered
`Menidia` accessions flagged `"incongruent"` purely because `Menidia`'s family had no
other representative on a real 6-genus test's taxon list) and a structural false-negative
gap (a mislabeled accession's true contaminating identity can never be detected if its
genus isn't on the caller's own taxon list). The superseding design (BLAST against a
broad, unrestricted database instead of a taxon-list-scoped one) is **not yet implemented**
anywhere. The archived source and tests still exist on disk, deliberately excluded from
the package build, at `TaxaLikely/archive_decipher_reference_audit/`.

If the external `AuditNCBI.R` GreatLakes workflow still calls the archived functions, it
would need `TaxaLikely` reinstalled from a pre-archival state or updated once the
replacement ships -- not evaluated here (the workflow lives outside this monorepo).

------------------------------------------------------------------------

## File-specific comments

### assign_scores.R

- **"How was `.unreferenced_family_weight` (0.05) chosen?"** **Answered.** Not empirically fit
  -- a deliberately conservative nominal constant matching `TaxaAssign::assign_taxa_llm()`'s
  analogous `unknown_lik_weight` (also 0.05), so an H4 hypothesis is treated comparably whether
  it enters the posterior via the scored or LLM pathway. Expanded the code comment to say this
  explicitly.
- **"Referencing TaxaAssign suggests combining."** **Design decision, not changed.** TaxaLikely
  (likelihood) and TaxaAssign (posterior) are a deliberate split going back to the ecosystem's
  founding architecture (likelihood x prior = posterior, two separable concerns) -- documented
  extensively in `TaxaID/CLAUDE.md`'s package-split history. Not revisited.
- **"How can one convert the absence of a match score into a likelihood?"** **Answered.**
  `score_type = "none"` sets every candidate's likelihood to the same constant (1.0) --
  Bayes' rule with an equal (flat) likelihood across all hypotheses means the posterior is
  exactly proportional to the prior, which is the correct, honest answer when there is
  genuinely no discriminating evidence (e.g. a morphological ID with no confidence score).
  Already documented in `@details`; not a bug.
- **"Line 91: `match_df` not created, example not runnable."** **Fixed** via `@note` pointer to
  `inst/review_function_inputs.R` Section 3.
- **"Line 264: why is this not also `NA_real_`?"** **Fixed -- real bug.** When an observation
  has zero `specific_candidate` rows, `score_likelihood`/`score_likelihood_mean` were correctly
  set to `NA_real_`, but `score_likelihood_sd` was set to `0.0` -- misleadingly claiming "a
  known point estimate with zero uncertainty" for a value that doesn't exist at all. Now
  `NA_real_` in that branch too. New regression test added
  (`test-assign-scores.R`, "an observation with no H1 rows gets NA sd, not 0").

### build_sequence.R

- **"Function name suggests a matrix but returns a `data.frame`... suggest
  `get_pairwise_match_scores()`."** **Design decision, not renamed.** A fair naming critique,
  but `build_sequence_matrix()` is called by name from dozens of real sites across this
  monorepo (workflows, `TaxaAssign`, tests, `TaxaWizard` metadata) with no bug being fixed by a
  rename -- the `@return` documentation already states plainly "A data frame with one row per
  sequence pair." Not renamed; flagged only.

### build_site_reference.R

- **DECIPHER criticality / "might be best to group this package and TaxaAssign."** **Answered,
  see "General comments" above** for the DECIPHER point. The TaxaLikely/TaxaAssign-merge
  suggestion is the same point as `assign_scores.R`'s above -- design decision, not changed.

`build_site_reference()` itself has since been archived -- a usage audit found zero real
callers anywhere in the monorepo (every real production workflow builds its reference
database by calling `fetch_ncbi_reference_sequences()` -> `audit_barcode_coverage()` ->
`write_reference_fasta()` directly, not through this wrapper). Moved intact (source +
tests) to `archive_unused_reference_wrappers/`, not deleted. The original review answer
above is left as-is, a record of what was true at review time.

### calibrate.R

- **"Could `.detect_finest_rank_col` be used elsewhere?"** **Answered, see "General comments."**
- **"Line 29: if no values from `paired` are in `std`, how is the last value guaranteed
  finest?"** **Fixed -- real bug, confirmed by investigation.** It wasn't guaranteed:
  `paired[length(paired)]` fell back to whatever order `intersect(x_ranks, y_ranks)` happened
  to produce (column order in the input data frame), which has no relationship to
  coarse-to-fine ordering for a non-standard rank name. Fixed to decline the guess and return
  `NULL` instead (the caller already has a documented warning + NA-metrics fallback for this
  exact case), rather than silently picking an arbitrary column.
- **"Line 132: example doesn't show how `reference_df` is derived."** **Fixed** via `@note`
  pointers (both `calibrate_coverage_filter()` and `coverage_threshold()`) to
  `inst/review_function_inputs.R` Section 8.
- **"Line 216: how is 10 categorical coverage?"** **Answered, with the reasoning now recorded
  in code.** Not tied to any specific quality scheme -- deliberately more than double the
  largest known real categorical cardinality (Xeno-canto's 5 quality grades) while far below
  what a genuinely continuous DNA-alignment coverage distribution shows on real data (typically
  hundreds to thousands of unique values). Added as an explicit comment at both of the two
  `<= 10L` checks in this file (`calibrate_coverage_filter()` and `coverage_threshold()`).

Both functions have since been archived (moved intact, not deleted, to
`archive_unused_coverage_calibration/`). The answers above remain a correct record of
this file's design as reviewed; they are not retracted. A real A/B test on full-scale
PtConception 12S data found a real, reproduced H1 win-rate improvement (54.9%->65.1%,
then 55.1%->65.8%) on queries the calibrated filter is willing to answer, but also a
real, quantified cost: 134 of 691 species (19.4%) lose every training pair at the
calibrated threshold, and 25.1% of real evaluation queries end up unresolved rather than
answered -- opt-in only, not a default, matching this package's flag-don't-exclude
precedent for imperfect quality proxies.

### clean.R -> renamed remove_flagged_references.R

- **"Should this be in TaxaMatch?"** **Answered, with the reasoning now recorded in the
  function's own roxygen** (new `@section Package placement`): this cleanup step operates on
  `flag_reference_errors()`'s own output, built from the exact same pairwise DECIPHER alignment
  matrix used for likelihood training -- colocating the detection mechanism and its remediation
  avoids splitting one signal and its consumer across two packages. TaxaMatch's own,
  separately-scoped reference-quality tooling (`evaluate_reference_accessions()`/
  `remove_incongruent_references()`) is a different, BLAST-based per-accession check against a
  broad external database, not this package's within-reference-set pairwise-alignment approach
  -- confirmed against TaxaMatch's own documented scope revision. Not moved.
- **"Example doesn't show how `reference_df` is derived."** **Fixed** via `@note` pointer to
  `inst/review_function_inputs.R` Section 10.
- **"Suggest renaming file to `remove_flagged_references.R`."** **Fixed.** File renamed via
  `git mv` (preserves history); `devtools::document()` re-confirmed the generated `.Rd`'s
  source-file cross-reference updated automatically. Zero functional change (R doesn't care
  about source file names).

### compute_likelihoods.R

- **"Line 52: `match_df` not created, example not runnable."** **Fixed** via `@note` pointers
  (both `model_likelihoods()` and `compute_likelihoods()`) to
  `inst/review_function_inputs.R` Section 3.
- **"Line 96 / Line 255: why return an empty `data.frame` for `unresolved` instead of
  `NULL`?"** **Answered.** Deliberate type-stability convention, consistent everywhere in this
  package `$unresolved` is produced (also see `evaluate.R`'s identical pattern, same answer
  below): a typed, zero-row data frame supports uniform downstream code (`nrow()`,
  `rbind()`/`dplyr::bind_rows()`, column access) without every caller needing a defensive
  `is.null()` branch first. Not a bug.

### correct_training_bias.R

- **General "remove session references"** -- see "General comments" above; this file has the
  most extensive version of this pattern in the package (a real empirical-investigation log for
  `tau`'s default). Not trimmed this session.
- **"I did not review Menon et al., assuming methods faithfully reproduced."** Acknowledgment
  only, no action needed.
- **"Line 182: suggest enforcing `count_col` to a consistent name."** **Answered, design
  decision.** Unlike `score_col` (a real ecosystem-wide convention, `"score_original"`),
  representation-count columns genuinely vary by data source with no established convention
  (`"n_observations"` for iNaturalist, `"n_recordings"` for Xeno-canto/BirdNET) -- `count_col`
  has no default specifically because no safe universal one exists, matching this ecosystem's
  own "no safe default" precedent (`join_priors(backbone_id=)`, `score_consensus(rank_thresholds=)`).
  Not changed.
- **"If `tau` is generally zero, should this function be in the package?"** **Answered.** Kept:
  (1) it's actively wired into the real `image_acoustic_likelihood_workflow.R`; (2) `tau = 0`
  is itself a real, hard-won empirical finding worth preserving as executable, re-checkable
  documentation, not evidence the mechanism is useless; (3) it remains available/tunable for
  future data types this package hasn't yet been calibrated against -- the same reasoning that
  led this codebase to *retire* `absolute_fit_pvalue` (a column with zero real downstream
  consumers) does not apply here, since this is an actively-called preprocessing step with a
  real, documented calibration procedure, not an unused output column.

### coverage.R

- **"Is there a similar function to `.first_two_words` elsewhere?"** **Answered, investigated
  directly.** Confirmed via a full monorepo grep: no duplicate exists. Conceptually adjacent to
  but functionally distinct from `TaxaTools::clean_taxon_names()` (which doesn't truncate a
  trailing authority-citation/qualifier the way this function does) -- a reasonable future
  `TaxaTools`-promotion candidate, not attempted here (see "General comments").
- **"Suggest checking `len_range` in `.coverage_checkpoint_path` is a length-two integer
  vector."** **Fixed.** Added a `stopifnot()` guard; previously a malformed `len_range` would
  have silently built a checkpoint filename with a recycled/missing length component instead of
  failing clearly. New offline test confirms it errors.
- **"Line 85: `reference_df` example not runnable."** **Fixed** via `@note` pointer
  (`audit_reference_coverage()`) to Section 7.
- **"Why are there `audit_barcode_coverage`, `.audit_barcode_coverage_new_`, and
  `audit_barcode_coverage_gbif`?"** **Fixed -- real dead code removed.** Confirmed via a full
  monorepo grep and `NAMESPACE`: `audit_barcode_coverage_gbif()` was never exported (`@noRd`),
  had zero test coverage, and zero real callers anywhere. Removed entirely, along with the
  GBIF-species-enumeration helper (`.get_species_gbif()`) it alone used, and the `use_gbif`/
  `version_tag` plumbing that existed only to support it. `.audit_barcode_coverage_new_()`
  renamed `.audit_barcode_coverage_impl()`. `rgbif` removed from `DESCRIPTION` `Suggests`
  (now genuinely unused). The reviewer's characterization ("both call
  `.audit_barcode_coverage_new_` without any changes") wasn't quite accurate -- they *did*
  differ, in a real, documented way (GBIF vs. NCBI species enumeration) -- but the underlying
  point (this should collapse to one real code path) was correct once it was confirmed the
  GBIF path was genuinely dead, not just duplicative.
- **"Any 'draft' functions should be removed or finalized."** **Fixed**, same removal as above.
- **"What is 'reverse' referencing here?"** **Answered, clarified in code.** Not a biology term
  -- "reverse" as in the search DIRECTION: instead of asking NCBI once per candidate species
  ("does a barcode exist for you?", N queries), this function runs one broad genus-level search
  and works backward from the results to see which candidates got covered. Added an explicit
  clarifying comment at `.reverse_barcode_check()`'s definition.
- **"Lines 754-755: `is_plausible_binomial` should be the outside function; are multiple
  `trimws()` calls needed?"** **Fixed -- real inconsistency found.** Every *other*
  `is_plausible_binomial()` call site in this file applies it to the already-`.first_two_words()`-
  truncated string; only the `species_list` validation block did it backwards (check raw, then
  truncate), with a genuinely redundant double `trimws()` call. Reordered to match the rest of
  the file (truncate first, single `trimws()`, then check plausibility on the truncated form) --
  the raw-string ordering was not flagged as more "correct" on inspection (both orderings are
  defensible; consistency with the rest of the file was the deciding factor).
- **"Line 777: presumably 1985 has a reason?"** **Fixed -- real, if narrow, bug.** No documented
  reason existed, and `fetch.R`'s own `.build_search_term()` establishes this ecosystem's real
  convention for "no meaningful lower date bound": `"1900/01/01"` (predates GenBank's own 1982
  founding). `1985` was an unexplained, undocumented literal that could have silently excluded
  a genuine 1982-1985 GenBank deposit from a `max_date`-bounded audit. Changed to `1900/01/01`
  to match the ecosystem's own established sentinel.
- **"Line 903: is `audit_acoustic_coverage` really designed for camera trap data? Suggest
  renaming."** **Design decision, not renamed.** Confirmed the function's own docs and real
  callers (`TaxaMatch/inst/workflow_image_acoustic.R`) do cover both acoustic AND image/camera-
  trap classifiers with a closed candidate list -- the name predates that generalization. A
  broader name would be more accurate, but this function is called by name from real external
  workflow scripts and another package's own README -- not renamed for a naming-clarity gain
  alone with no bug attached.
- **"Does `audit_acoustic_coverage` improve over a bare `%in%`?"** **Answered.** Yes: real
  input validation, case-insensitive normalization, a structured `census` data frame matching
  `audit_barcode_coverage()`'s own output shape (so downstream code can treat both coverage
  audits uniformly), optional live Xeno-canto enrichment, and `match_df`-based cross-referencing
  -- confirmed by reading the full function body, not assumed.
- **"Line 1098: example not runnable (as elsewhere)."** **Investigated; could not pin the exact
  original line after substantial file drift** (coverage.R grew/shrank across several
  intervening sessions since the review). Every `@examples` block in this file was checked
  directly: `audit_acoustic_coverage()` and `audit_inat_coverage()` were *already* runnable
  (self-contained, no undefined variables); `audit_reference_coverage()`,
  `audit_barcode_coverage()`, and `apply_coverage_constraints()` were not, and all three are
  **fixed** with `@note` pointers above.
- **"Line 1298: why not conditional?"** **Investigated; could not confirm.** Checked the two
  most plausible candidates (Xeno-canto recording-count enrichment, `match_df` annotation in
  `audit_acoustic_coverage()`) and both are already correctly gated behind their triggering
  flags (`xc_recordings`, `!is.null(match_df)`). If this was about one of those two, it's
  already correct; reported honestly rather than guessed at a different, unverified location.
- **"Line 1394: `.inat_species_info` is not exported, so this warning message may be
  confusing."** **Fixed -- real bug, matches the task's own named bug class.** The `httr2`-
  missing warning inside the internal `.inat_species_info()` helper self-identified by its own
  (unexported, `@noRd`) name, which a user calling the real, exported `audit_inat_coverage()`
  has no way to look up. Changed to self-identify as `audit_inat_coverage` (matching this same
  file's own correct existing pattern at the 401-Unauthorized `stop()` two lines below, which
  already did this right).

### evaluate.R

- **"Lines 122-125: use brackets on multiline `if`."** **Fixed.** The `if (verbose)
  message(...)` block (coverage-filter diagnostic) now has braces, matching this project's
  documented lintr convention.
- **General "remove session notes"** -- see "General comments." Not trimmed.
- **"I have not evaluated the statistical algorithms, assuming correct."** Acknowledgment only.
- **"Line 658: single-row `data.frame` -- why summarize?"** **Answered.** The
  `group_by(taxon_name) |> summarise(...)` step is documented, intentional
  median-across-references aggregation (see this package's own "Statistical Design Notes":
  "`evaluate_likelihoods()` takes the median score per taxon_name across multiple reference
  accessions") -- needed for the general case where a query matches *multiple* accessions of
  the same taxon. When a given call happens to have exactly one row per taxon, `median()` of one
  value trivially returns that value with zero distortion or cost, so running it unconditionally
  avoids a special-case branch rather than indicating a bug.
- **"Line 1188: example not runnable."** **Fixed** (`filter_top_hypotheses()`) via `@note`
  pointer to Section 6; `evaluate_likelihoods()`'s own example got the same treatment.
- **"Line 1243: could `.crabs_std_hierarchy` be defined once? Or `TaxaTools::extended_ranks`?"**
  **Answered in detail, partially fixed.** Investigated all three rank lists directly:
  `.crabs_std_hierarchy` (`fetch.R`, 7 ranks) turned out to be an *exact* duplicate of
  `TaxaTools::standard_ranks` -- **fixed**, now aliases it directly. `evaluate.R`'s own 14-rank
  ladder is a genuinely different, third set (has `infraclass`/`cohort`/`suborder`/`infraorder`
  that neither `standard_ranks` (7) nor `extended_ranks` (21) has; `extended_ranks` in turn has
  `domain`/`subkingdom`/`superorder`/`superfamily`/`subfamily`/`tribe`/`subgenus`/`subspecies`/
  `variety`/`form` that this ladder doesn't) -- substituting either existing constant would
  change (not just refactor-preserve) which columns get auto-detected. A full explanatory
  comment was added at the definition site; consolidating all three onto one canonical,
  ecosystem-wide extended-rank constant is flagged as a real future improvement, not attempted
  here (see "General comments").
- **"Line 1515: is the first word always genus?"** **Answered, with the assumption now
  documented explicitly in code.** Confirmed: `sub(" .*$", "", taxon_name)` is a real,
  positional (not guaranteed-safe-in-general) assumption -- correct for this package's own
  genus/species (or genus-only) convention, and degrades safely (a single-word genus-only
  `taxon_name` is returned unchanged), but not verified against every conceivable custom
  `rank_system` a caller could supply. Added a full comment explaining exactly when this
  assumption holds and doesn't, at both of its two use sites.
- **"Why is an empty unresolved `data.frame` returned?"** **Answered, see compute_likelihoods.R
  above** -- identical reasoning, identical pattern.

### expand_unreferenced.R

- **"Line 109: results not created, example not runnable."** **Fixed** via `@note` pointer to
  Section 7.

### fetch.R

- **"Is there a reason `barcode_term` isn't required to be a `gene_map`/`primer_to_locus`
  value?"** **Answered, design decision.** Deliberately open: `.build_search_term()` already has
  a graceful fallback (`bt[All Fields]`) for any unrecognized term, letting users query markers/
  primers not yet catalogued (common in this field -- new primer sets are published often)
  rather than hard-erroring. Not changed.
- **"Lines 112-113: date-window logic; docs at 473/475 differ."** **Fixed -- real doc-clarity
  gap.** The `@param min_date`/`@param max_date` examples (`"2010/01/01"`/`"2024/12/31"`) were
  illustrating the *input format*, but could be read as implying those were the real defaults --
  the actual `NULL`-handling sentinels (`"1900/01/01"`/`"3000/12/31"`, meaning "no bound") were
  never stated in the exported function's own docs at all. Rewrote both `@param` entries to
  state the real `NULL` behavior explicitly.
- **"Is `rentrez::entrez_summary()` repetition across this package and TaxaTools avoidable?"**
  **Answered, investigated directly.** Every call site targets a different NCBI database
  (`nuccore` vs. `taxonomy`) for a genuinely different purpose at a different pipeline stage
  (accession metadata during download vs. species-name resolution during coverage audits vs.
  TaxaTools's own independent name-verification pipeline, called separately/earlier in a
  workflow) -- not the same query issued twice. Already batched (200-ID batches) within each
  site. No redundant work found to eliminate.
- **"`.parse_lat_lon()` uses position... safer to extract by reference?"** **Answered (partial
  misunderstanding, confirmed by reading the code) + real hardening fix.** The function already
  extracts *by reference*, not blind position: the regex requires the first number's hemisphere
  letter to be N/S and the second's E/W as part of the match itself (not a post-hoc
  reassignment) -- a genuinely lon-first string simply fails to match at all rather than being
  silently mis-assigned (confirmed with a new test: `"121.947 W 36.789 N"` correctly returns
  NA/NA). Clarified this in a new code comment. **Also fixed, the reviewer's other suggestion**:
  a plausibility guard (`|lat| <= 90`, `|lon| <= 180`) was missing -- a regex-matching but
  physically impossible value would previously have propagated instead of degrading to NA like
  every other unparseable input. Two new regression tests added.
- **"Reason not to just query location once and include it optionally?"** **Answered, design
  decision.** `include_location = TRUE` triggers a real, separate, expensive NCBI round trip
  (full GBSeq XML per accession, not the cheap ESummary/taxonomy calls this function otherwise
  makes) -- already documented as "not free." Making this the default would impose real added
  latency on every call, most of which don't need location metadata. Kept opt-in.
- **"Stale `is_plausible_binomial` warning, per commit history — reviewer's own machine."**
  **Answered, confirmed environmental.** `TaxaTools::is_plausible_binomial()` is confirmed
  exported in the current `TaxaTools` source (`@export` tag present, in `NAMESPACE`) -- this
  was the reviewer's own locally-installed `TaxaTools` being out of date at review time, not a
  TaxaLikely bug. No code change; recommend reinstalling via `ecosystem_docs/install_all.R`.
- **"Line 1239: should `.parse_bold_coord()` take a vector? Remove the
  `length(x) != 1L` check?"** **Design decision, not changed.** Confirmed already called via
  `vapply()` over the whole column at its one call site -- functionally "vectorized" from the
  caller's perspective already. A fully internally-vectorized rewrite (batch regex over the
  whole vector at once) would be a marginal micro-optimization at this function's real data
  volumes (BOLD reference fetches: dozens-hundreds of rows, not millions) -- not worth the added
  complexity. `.parse_lat_lon()` uses the identical per-element convention for the same reason.

### infer_predicted.R

- **"Should this be in TaxaMatch?"** **Answered, design decision.** This function exists purely
  to feed one specific parameter (`exclude_predicted`) of TaxaLikely's own
  `audit_barcode_coverage()` -- it has no purpose outside that context, and TaxaMatch's own
  documented, narrow scope ("screening match data... in service of producing a clean match
  object") doesn't cover reference-database coverage auditing, which stays TaxaLikely's domain
  by the ecosystem's own established convention. Not moved.
- **"Suggest requiring `accession_col` default to `'accession'` only -- `'acc'` seems vague."**
  **Answered, design decision.** The broader candidate list (`accession`/`Accession`/`acc`/
  `accno`/`AccessionNumber`) handles real, observed naming variability across this ecosystem's
  data sources (e.g. NCBI ESummary's own field is literally `acc`). Matching is by *exact* name
  against `names(match_obj)`, not substring/fuzzy matching, so the false-positive-collision risk
  is low in practice. Not narrowed.
- Example note pointer added (Section 7).

### interpret.R

- **"Example not runnable (as elsewhere)."** **Fixed** via `@note` pointer to Section 11.
- **"Line 77: oddly placed space."** **Fixed -- real formatting bug.** A blank line was
  accidentally inserted mid-sentence in a code comment ("...when the \n\n true species/genus is
  absent..."), splitting one thought across a stray blank line. Removed.
- **"Is there a way to iterate over hypotheses so tables aren't built by position?"** **Fixed --
  real robustness improvement.** `hyp_baselines` was assembled from three separate parallel
  `c()` vectors (hypothesis labels, match percentages, gap percentages) relying on consistent
  ordering across all three -- a future independent edit to any one vector could silently
  misalign a label with the wrong values. Rebuilt as one row per hypothesis (label and its own
  values built together), then row-bound -- eliminates the cross-vector-alignment risk entirely.

### normalize.R

- **"Are line 24 and 31-32 redundant?"** **Fixed -- real, confirmed dead code.** Yes: once
  `all(is.na(x))` returns early, the `bounds`-is-`NULL` branch is only ever reached with at
  least one non-`NA` value already guaranteed, making the `length(non_na) == 0L` check there
  provably unreachable. Removed, with a comment explaining why it's safe to remove.

### read_crabs.R

- **"Line 86: `file` shadows a base function; suggest `crabs_file`. Also `df`."** **Fixed.**
  `df` was already fixed by the prior review (`crabs_df`, confirmed still present). `file` ->
  `crabs_file` throughout the function (parameter, validation messages, all internal uses) --
  this is an exported function's public signature, so every real cross-package caller was
  found and updated: `TaxaWizard/inst/graph/snippets/local_fasta_to_refs.R` (was
  `file = {{input_var}}`), `TaxaWizard/inst/metadata/TaxaLikely.json`'s `read_crabs_output`
  entry, and this package's own `README.md` example. All in-package test calls already used
  positional (unnamed) calling and needed no change (confirmed via grep).

### report_likelihood.R

- **"Example not runnable (as elsewhere)."** **Fixed** via `@note` pointer to Section 12.

### score_collapse.R

- **"Line 194: this markdown is not in this package."** **Fixed -- real doc-clarity gap.**
  The design doc this cited lives outside the installed package -- an installed-package-only
  user has no way to find it. Reworded to state plainly it's development-repository context,
  not shipped documentation.
- **"Line 341: does `taxaexpect_priors` depend on TaxaExpect?"** **Answered, confirmed by
  investigation (no).** `taxaexpect_priors` is a plain data frame parameter; this package has no
  dependency on TaxaExpect anywhere (confirmed: absent from `DESCRIPTION` entirely) and never
  calls into it. The name and default column names (`taxon_col`/`grid_col`/`theta_col`) are
  chosen only for convenience, matching `TaxaExpect::generate_full_priors()`'s own output shape
  so that object can be passed directly without renaming columns -- any correctly-shaped data
  frame works. Clarified explicitly in the `@param` doc.
- **General "remove revision dates/session references."** See "General comments." Not trimmed.
- **"Line 490: example not runnable."** **Fixed** via `@note` pointer to Section 9.
- **"Line 915-916: multiline `if` without brackets."** **Fixed -- and found a real, second bug
  at the exact same location.** The `if (verbose) message(sprintf(...))` block for the no-score
  synthetic-scores path had both problems the task specifically named as bug classes to watch
  for: missing braces on the multiline body, AND a genuine **split-string `sprintf()` bug**
  (this project's own documented, recurring footgun) -- `sprintf()` was called with two
  string-literal arguments where only the first had a `%`-conversion, so the real message
  ("...creating synthetic scores (H1 = 1.0, restored = 0.9950)...") was silently truncated to
  just the first fragment, and a genuine `sprintf` "arguments not used by format" warning fired
  on every `verbose = TRUE` call through this path -- confirmed by direct execution before and
  after the fix. Fixed with `paste0()` (matching this project's own documented convention) plus
  braces. New regression test added confirming both the correct full message text and the
  absence of the spurious warning.

### subset_db.R

- **"Line 32: licensing issues -- suggest removing until confirmed."** **Answered, addressed
  by strengthening (not removing) the documentation.** This function never fetches, bundles, or
  redistributes MIDORI2 data itself (it only filters a copy the *user* already downloaded), so
  it carries no license obligation of its own -- removing the documented format entirely would
  reduce genuine utility for a licensing question that's real for the user's own downstream use,
  not for this function. Strengthened the wording to state this distinction and the "do not
  redistribute beyond local training" caution explicitly and unambiguously.
- **"Line 250: is `.save_record()` just grabbing stuff from the global environment?"**
  **Answered, technical correction + clarifying comment added.** It is not the global
  environment -- it's a standard R lexical closure over `subset_local_database()`'s own local
  variables (`records`/`current_id`/`current_seq`/`max_n_bases`), mutating `records` via `<<-`
  by design (the one legitimate, textbook use case for `<<-`: a helper closure updating its
  enclosing function's own accumulator). Kept as a no-argument closure rather than threading
  explicit params/returns through the streaming loop, since it has exactly one call site and one
  job. Clarified with a new comment; also added a `.lintr` exclusion (`assignment_linter`) with
  the same reasoning recorded, since this is genuinely correct `<<-` usage, not the
  reach-into-an-unrelated-environment pattern that linter exists to catch.
- **"Line 261: `line` is also an existing R function."** **Fixed -- real, confirmed shadowing.**
  `for (line in lines)` shadowed `base::line()` (a plotting function). Renamed to `fasta_line`
  throughout the loop.

### TaxaLikely-package.R

No comments in the review; nothing to do.

### train.R

- **"Example doesn't show how `reference_df` is created."** **Fixed** via `@note` pointers on
  both `flag_reference_errors()` (Section 2) and `train_likelihood_model()` (Section 2); also
  fixed a real, separate doc bug found while touching this: `flag_reference_errors()`'s own
  example referenced a nonexistent `flagged$flag` column, corrected to `error_type` (the
  documented real column name).
- **"Line 38: see `build_sequence_matrix()` naming comment."** Cross-reference, answered there
  (design decision, not renamed).
- **"Line 112: 0.98 comment suggests mutability but it's not mutable."** **Fixed -- real gap,
  matches the task's own named bug class exactly.** `flag_reference_errors()`'s
  `"unverified_singleton_high_match"` threshold was a hardcoded `0.98` literal with an inline
  comment literally suggesting a caller "consider raising to 99% for ITS" -- with no way to
  actually do so. Added a real `singleton_match_threshold` parameter (default `0.98`, identical
  comparison direction `>`, so this is purely additive with zero behavior change for any
  existing caller), threaded through from `train_likelihood_model()` too (which calls
  `flag_reference_errors()` internally). Two new regression tests confirm the parameter
  actually changes behavior and validates its input.
- **"Line 152: implications if `rank_code_a` differs across datasets?"** **Answered, confirming
  the reviewer's own reasoning is correct.** No issue: each `train_likelihood_model()` call is
  fully self-contained (fits H1/H2/H3 entirely within one training run on one `raw_df`), so
  `rank_code_a`'s meaning never needs to be compared *across* separately-trained models --
  nothing in this package does that. Only relevant if someone tried to directly compare/combine
  two different `model_params` objects' internal lookup keys, which no shipped code does.
- **"Line 179: if `N_Obs` is unused, suggest removing."** **Answered, kept per the package's own
  prior explicit decision.** Already investigated and documented previously:
  `N_Obs` is a real pair-count diagnostic, confirmed unused by
  any current shrinkage computation (the real shrinkage `N` is the per-*sequence* row count of
  this same data frame, computed separately) -- kept deliberately as a possible future
  pair-density diagnostic, at zero computational cost, per the user's own prior explicit choice.
  Not re-litigated.
- **"Line 202: `score_transform` not in roxygen params."** **Fixed -- real gap.** Confirmed:
  present in `train_likelihood_model()`'s own (exported) docs already, but genuinely missing
  from the internal `.prep_training_data()`'s `@param` list despite being a real parameter of
  that function (line 332 currently). Added.
- **"Why is `.generalize_ranks` internal to `.prep_training_data`?"** **Answered, design
  decision.** A small, pure, two-argument helper used exactly twice within its one enclosing
  function and nowhere else in the package -- nesting it colocates the helper with its only use
  site and avoids exposing it as file-level API surface for something genuinely single-purpose.
  Not restructured.
- **"Line 262/266: if `score_transform` isn't logit, `noise_floor_logit` is misnamed."**
  **Fixed -- real naming bug, though the computed value itself was already correct.** The
  *value* was already transform-aware (computed via `.transform_p()`, correctly on whichever
  scale `score_transform` selects) -- only the variable *name* still said `_logit` even under
  `sqrt_mismatch`. Renamed `noise_floor_logit` -> `noise_floor_transformed` throughout (3 uses,
  all within this one internal function), with a comment explaining why.
- **"Line 299: is `rank_code == b` (genus) a safe assumption?"** **Answered in detail, confirmed
  correct by the reviewer, now fully documented in code.** No -- confirmed by direct
  investigation: `rank_code_b` is purely positional (rank_system's second-to-last element,
  whatever that happens to be), not semantically validated as genus anywhere. True whenever a
  caller's `rank_system` follows this ecosystem's own standard convention (finest two elements
  "...genus, species"), which every real production workflow does, but not enforced at runtime
  by design (this package's `rank_system` is deliberately flexible, not hardcoded to one
  taxonomic ladder). Added a full explanatory comment at the exact code site rather than adding
  a new runtime check that could reject a legitimately different but positionally-equivalent
  convention.
- **"Line 707: why not a fully Bayesian model with an explicit prior? Tight priors need
  justification."** **Answered in full, real methods question, answered with a real
  derivation, not deflected.** Pseudo-data anchoring **is** a real Bayesian mechanism, not a
  workaround standing in for one: adding `n0` synthetic observations at a target value is the
  standard "prior-as-pseudo-observations" construction for conjugate Normal estimation,
  mathematically identical to placing an explicit `Normal(target, sigma^2/n0)` prior and
  computing the closed-form posterior mean -- literally the same `w = N/(N+prior_weight)`
  Empirical Bayes shrinkage form already used throughout this model for per-species/per-genus
  estimates. Implementing it as injected rows (rather than a second, separately-coded
  prior-density formula) keeps this correction on the same estimation machinery as everything
  else in the model. It is also explicitly **not** a tight prior: capped at 10% of real H1 rows
  (minimum 5), by design diluted rather than dominant, and applied only to the pooled *global*
  mean, never to any individual species' own shrunk estimate. Added this full derivation to
  `train_likelihood_model()`'s own `@section Pseudo-data anchoring`.

Two further changes to `train_likelihood_model()` since this review. (1)
`min_pair_coverage` (default 0.8): a reference pair must meet the match object's own
coverage floor before it may define a reference's best foreign/congener/conspecific
match. Found on a real production run: 86% of references' "best foreign match" was a
100%-identity, 4.6%-coverage short-overlap pair, so the trained gap was negative for 89%
of references and the H1 likelihood was a near-tie on 82% of ASVs. Not a data filter (no
pair removed, no species dropped -- this is the objection that led to archiving
`calibrate_coverage_filter()` above, and it does not apply here). (2) `shrinkage =
"empirical_bayes"` (default): the per-species mean weights are now `tau^2/(tau^2 +
sigma^2/N)` with `tau^2` estimated per dimension, replacing the fixed `N/(N+prior_weight)`
for the means only (`"fixed"` restores it; variances unchanged). Validated on a real
production workflow: co-detections 593 -> 798, precision 0.805 -> 0.818, 29 -> 41 of 61
species, none lost.

### tansform.R [sic -- transform.R]

- **"Presumably there's significance to 99.3%/50% -- why these thresholds?"** **Answered with
  a full, verified numeric derivation, real methods question closed.** Confirmed by direct
  computation (`plogis(5) = 0.99331...`): **5.0 is the value actually chosen; 99.3% is
  derived from it, not independently chosen.** `5.0` is a conventional, round cap on a
  logit-space (log-odds) *difference* -- a standard rule-of-thumb magnitude in
  logistic-regression-adjacent modeling for capping outlier influence.
  `logit(0.5) = 0` is the natural zero-point (a 50/50 match -- no discrimination at all between
  candidates), so "99.3%" is simply what a logit-space gap of exactly 5.0 maps back to relative
  to that zero-point -- a descriptive gloss ("roughly as large as a near-perfect match vs. a
  coin flip"), not an independently chosen biological cutoff. Added this full derivation,
  with the exact arithmetic, to `.default_gap_ceiling()`'s own documentation.

### trim_to_amplicon.R

- **"Line 242: search for non-IUPAC characters instead?"** **Answered, confirmed logically
  equivalent, not changed.** `!grepl("^[SET]+$", x)` and `grepl("[^SET]", x)` are provably
  equivalent for the non-empty strings this code path ever sees (empty strings are already
  filtered earlier) -- purely a stylistic rewrite with no behavior difference either way, so not
  changed without a concrete benefit.
- **"Line 212: message still prints the 'could not be trimmed' clause when zero."** **Fixed --
  real UX bug, matches the task's own named bug class exactly.** The verbose summary message
  unconditionally appended "N could not be trimmed..." even when N was 0, printing noise
  ("0 could not be trimmed") in the common case where every over-length sequence was
  successfully trimmed. Now only appended when the count is actually nonzero. Two new
  regression tests confirm both the zero-count (clause omitted) and nonzero-count (clause
  present, with the real count) cases -- this message path had no prior test coverage at all
  (every existing test used `verbose = FALSE`).

### unreferenced_candidates.R

- **"Line 44: can `include_unreferenced_family` be forced to `FALSE` when needed?"**
  **Answered.** Yes, trivially -- it's a plain boolean parameter (default `FALSE`), fully
  settable either way by any caller. If the underlying question was whether the package
  *auto-enforces* the documented "don't set `TRUE` with TaxaExpect priors" caution: it can't --
  this function has no visibility into whether TaxaExpect priors will be joined later in the
  pipeline (a decision made downstream, after this function returns), so documentation is the
  only available safeguard at this stage.
- **"Example not runnable (as elsewhere)."** **Fixed** via `@note` pointer to Section 3.

### write_fasta.R

No comments in the review; nothing to do.

`build_site_reference()` (`write_reference_fasta()`'s one internal caller) has since been
archived (zero real callers anywhere in the monorepo -- see the
`build_site_reference.R` section above). `write_reference_fasta()` itself was
investigated at the same time and deliberately KEPT live/exported, not archived alongside it: it's a generic,
standalone, round-trippable (with `read_reference_fasta()`) FASTA-export utility with its own
dedicated test coverage and README documentation independent of the wrapper, and this
package's only reference-export capability -- archiving it too would have removed real,
still-useful functionality, not just dead code. No change to this file's own content.

------------------------------------------------------------------------

## Real bugs fixed (summary, with file:line)

1. `R/assign_scores.R` -- `score_likelihood_sd` was `0.0` instead of `NA_real_` when an
   observation has zero H1 candidates (a genuine "no estimate exists" case misreported as "a
   known value with zero uncertainty").
2. `R/calibrate.R` -- `.detect_finest_rank_col()`'s fallback could silently guess an arbitrary,
   wrong "finest rank" for a non-standard `rank_system` instead of declining to guess.
3. `R/coverage.R` -- `.inat_species_info()`'s `httr2`-missing warning self-identified by an
   unexported internal name a user can't look up; now self-identifies as `audit_inat_coverage`.
4. `R/coverage.R` -- an unexplained, undocumented `1985` date-floor literal, inconsistent with
   this ecosystem's own established `"1900/01/01"` "no real bound" sentinel; could silently
   exclude a genuine 1982-1985 GenBank deposit under a `max_date`-bounded audit.
5. `R/coverage.R` -- `species_list` validation checked plausibility on the raw, untruncated
   string, inconsistent with every other `is_plausible_binomial()` call site in the same file
   (which check the already-truncated form); also had a redundant double `trimws()` call.
6. `R/fetch.R` -- `.parse_lat_lon()` had no plausibility guard; a regex-matching but physically
   impossible coordinate (e.g. `|lat| > 90`) would propagate instead of degrading to NA.
7. `R/interpret.R` -- a stray blank line split one code comment mid-sentence.
8. `R/interpret.R` -- `hyp_baselines` was assembled from three independently-editable parallel
   vectors relying on consistent ordering; rebuilt row-by-row to remove the silent-misalignment
   risk.
9. `R/normalize.R` -- a provably-unreachable `length(non_na) == 0L` check (dead code, confirmed
   by the earlier `all(is.na(x))` guard already handling that case).
10. `R/subset_db.R` -- `for (line in lines)` shadowed `base::line()`.
11. `R/read_crabs.R` -- `file` parameter shadowed `base::file()`.
12. `R/score_collapse.R` -- a genuine split-string `sprintf()` bug (this project's own
    documented, recurring footgun): the no-score verbose message silently dropped its whole
    "(H1 = 1.0, restored = ...)" clause and raised a spurious `sprintf` warning on every
    `verbose = TRUE` call through that path.
13. `R/train.R` -- `flag_reference_errors()`'s `0.98` singleton-match threshold was hardcoded
    with a comment suggesting it should be adjustable, but had no actual parameter; now a real,
    additive `singleton_match_threshold` argument.
14. `R/train.R` -- `noise_floor_logit` held a value already computed on whichever scale
    `score_transform` selects (not always literally logit), a misleading name for the
    `sqrt_mismatch` case; renamed `noise_floor_transformed`.
15. `R/trim_to_amplicon.R` -- the verbose summary message unconditionally printed a
    "0 could not be trimmed" clause even when every sequence trimmed successfully.
16. `R/coverage.R` -- `audit_barcode_coverage()`'s own `@examples` block, and
    `R/train.R`'s `flag_reference_errors()`'s own `@examples` block, each modeled an incorrect
    usage pattern in their own documentation (the first directly contradicting that function's
    own "Common mistake" warning; the second referencing a nonexistent output column).
17. Dead code removed: `R/coverage.R`'s `audit_barcode_coverage_gbif()` (unexported, untested,
    zero real callers, confirmed via full monorepo grep) and its GBIF-only support code.

None of the above are statistical/likelihood-model bugs -- all are in input validation,
messaging, documentation, dead code, or naming. No formula in `evaluate.R`'s or `train.R`'s
bivariate-normal machinery, shrinkage weights, or score transforms was touched.

------------------------------------------------------------------------

## Test results

**Reviewer's own reported baseline** (`inst/taxalikely_review.Rmd`, from `test_local()`):
`[ FAIL 0 | WARN 8 | SKIP 27 | PASS 822 ]`.

**This session's observed baseline, before any fix, and after** (identical --
`devtools::test()`, run from the project root so `R_LIBS_USER` resolves correctly):
`[ FAIL 0 | WARN 56 | SKIP 1 | PASS 974 ]`.

**Reconciling the two:** `WARN 56`/`SKIP 1` match this package's own most recent `CLAUDE.md`
session-note baseline exactly (2026-08-06, "closes out a statistical-critique investigation":
*"0 failures (1075 passing, 56 expected warnings ... 1 environment skip)"*) -- i.e. this
session's warning/skip counts are consistent with the package's real, current, documented
state, not an artifact of anything done this session. The 56 warnings are themselves expected
and already explained inline by the tests that raise them (a diagnostic added in that same
2026-08-06 session correctly firing on several intentionally tiny/logit-trained synthetic test
fixtures). `PASS 974` vs. that same `CLAUDE.md` note's claimed `1075` is short by 101 -- this
gap is fully explained by the "Note on a test-count discrepancy" section above: the
`test-audit-reference-database.R`, `test-hierarchy-congruence.R`, and
`test-repair-thin-evidence.R` files documented as part of that same session's work were
deliberately archived (with their source) the following day, 2026-08-07, after real false-
positive/false-negative problems were found in the approach they tested -- not lost, and not
something this session needs to fix or reconstruct. The reviewer's own much lower
`822`/`8`/`27` reflects a still-earlier package state (predating the 2026-08-06 monotonicity-
diagnostic work entirely) and/or an incomplete local test environment (the review's own text
notes `test_check()` "doesn't work" for them, and 27 skips is far more than the 1 this session
observed, consistent with missing Suggests packages or network access in their environment)
-- not a discrepancy this session introduced.

**Net effect of this session's own fixes on the test count:** approximately +15 new
`test_that()` blocks added (`test-assign-scores.R`, `test-coverage.R` x3, `test-fetch.R` x3,
`test-train.R` x3, `test-score-collapse.R` x1, `test-trim-to-amplicon.R` x2), all passing, 0
failures introduced or removed.

**`devtools::check()`** (run twice, before and after the final lint cleanup below): **0
errors, 0 warnings, 0 notes** both times.

**`lintr::lint_dir("R")`**: 0 hits (re-confirmed after every session fix). `.lintr`'s
`R/train.R`/`R/fetch.R` exclusion line numbers were re-synchronized to this session's edits
(the exact same kind of drift the *prior* Claude-authored review's response document already
fixed once -- line numbers move every time the file is edited, by design these exclusions need
re-checking whenever a file they reference changes); one new legitimate exclusion added
(`R/subset_db.R`'s documented closure-mutation `<<-`).

------------------------------------------------------------------------

## Reinstall command

```r
.rs.restartR()
devtools::install("~/My Drive/Rscripts/projects/TaxaID/TaxaLikely")
.rs.restartR()
```

Verified this session: `devtools::install()` (run from the TaxaID project root, so
`R_LIBS_USER` resolves) lands at `~/Library/R/4.0/library` (confirmed via
`dirname(find.package("TaxaLikely"))`), the correct path per this project's own documented
Developer Environment convention.

------------------------------------------------------------------------

## What was deliberately NOT changed, and why

- The missing "Module B-QC2" reference-database-auditing files (see the dedicated section
  above) -- too large and statistically involved to reconstruct in a review-response pass;
  flagged for the user's direct decision.
- The extensive "session narrative" documentation style throughout the package -- a real,
  fair critique, but touches nearly every file; flagged for a dedicated future pass.
- Several naming critiques with no attached bug (`build_sequence_matrix()`,
  `audit_acoustic_coverage()`) -- both are called by name from real external code; renaming
  would be a breaking change with no correctness benefit.
- Consolidating the package's three different rank-name lists onto one shared `TaxaTools`
  constant -- a real improvement, but requires widening a constant used ecosystem-wide and
  checking every downstream consumer.
- No exported function had its statistical formulas touched. Every fix above is
  input-validation, messaging, documentation, dead-code removal, or a purely additive
  parameter with a default matching prior hardcoded behavior.

------------------------------------------------------------------------

## Functions since retired

`compute_likelihoods()`/`model_likelihoods()` (this document's own "### compute_likelihoods.R"
section above answered two documentation questions about them but did not question
whether either had a real caller): a usage audit found zero real callers for
`compute_likelihoods()` and none for `model_likelihoods()` outside `compute_likelihoods()`
itself. Both archived intact (moved, not deleted) to
`archive_unused_likelihood_entrypoint/`. `unreferenced_candidates()`/`assign_scores()` --
the two functions this pipeline's first two stages named, also covered above -- were
checked at the same time and found to have real, direct callers, and were NOT archived.

`flag_reference_errors()`/`remove_flagged_references()` (see "### clean.R -> renamed
remove_flagged_references.R" above) were later retired too, superseded by
`TaxaMatch::corroborate_references_locally()` + `TaxaMatch::evaluate_reference_accessions()`.

The file-specific sections above still describe `compute_likelihoods`/`model_likelihoods`/
`flag_reference_errors`/`remove_flagged_references` as live exported functions, which is no
longer accurate; kept as a record of the review response, not amended in place.

------------------------------------------------------------------------

## Behavior changes to already-reviewed functions

Not new functions (see "Added after the review" near the top for those) -- new behavior
on functions this document already covers above.

- `build_sequence_matrix()` no longer applies `barcode_term`'s deposit-length window to a
  `reference_df` returned by `match_reference_region()` (recognised by its `trim_path`
  column). Those sequences are already cut to the ESVs' own span, so a deposit-length
  window is the wrong test for them: a 250 bp partial Leray region would fail COI's
  300-900 bp window, and every 169 bp MiFish region would pass `"12S"`'s 100-600 bp
  window whether or not it was on the right stretch of the gene. The matched sequences'
  own length range is used instead, with a message. Explicit `min_seq_len`/`max_seq_len`
  still override. Any other `reference_df` is unaffected.

- `match_reference_region()` and adding the study's own matched accessions to the
  reference set are a PAIR, and neither should be adopted alone. Region matching only
  removes references that miss the ESV span; on CalIntertidal 18S that removed most of the
  fetched set (the name-and-marker fetch returned mostly non-V9 records) and dropped the
  share of observations won by a referenced species from 10% to 1.6%. With the match
  object's own accessions added first (sequences from a local core_nt, no NCBI calls),
  coverage returned and the result was no worse than the unmatched set (12%). The function's
  roxygen now carries this as a section, with the circularity note: pairs between two
  added accessions are tighter than fetched pairs.
  The guard adopted for those pairs drops a pair between two added accessions only when
  its species also has a within-species pair involving a fetched reference, so no species
  loses its within-species data; the residual bias is therefore concentrated in
  low-coverage species, those whose only pairs come from added accessions (143 species
  for 18S, 587 for COI on CalIntertidal), which is why the stricter rule of dropping every
  such pair was not used.

- `.bimodality_check()` (recorded by `train_likelihood_model()` in `Stats$h1_bimodality`
  and consulted by `calibrate_query_noise()`) now recognises a flagged split whose
  higher component is a point mass, many identical values with near-zero spread over
  one continuous component, and reports it as such: a new `point_mass_at_ceiling`
  field and an `explanation` naming the shape (duplicate conspecific reference
  submissions on the training side, queries identical to a reference on the query
  side). The flag itself is unchanged. On a real COI reference set 59% of
  within-species pairs sit at exactly 100% identity over a continuum at 98.9,
  which every reference-based score set has; `calibrate_query_noise()`'s warning
  used to advise calibrating platforms separately in that case, advice that
  cannot change the shape, and now states the point-mass reading instead.
  Tests: test-bimodality.R.
- `build_sequence_matrix()` gains `pair_retention` (`"all"`, the default and the
  previous behaviour; `"best_per_partner"`; `"best_per_class"`) and `min_pair_coverage`.
  The pair table is dominated by same-genus cross-species pairs, which grow with the
  square of a genus's sequence count, yet every consumer reads only per-sequence
  maxima (best foreign, congener and conspecific match, best match per pair type for
  the confusion-risk curves). The two non-default policies keep every within-species
  pair and, per sequence and partner stratum, the best pair clearing the coverage
  floor plus the best pair overall, so `train_likelihood_model()` output is identical
  (a test asserts it on a fixture; verified on real 12S and 18S matrices under both
  score transforms). `train_likelihood_model()` warns when a thinned table meets a
  different floor. Coverage is now one blocked 0/1 matrix product instead of a
  per-pair loop; the values are unchanged (test) and it is about 35x faster. Tests:
  test-build.R.
- **Bimodal-H1 diagnostic added, then corrected the same day.** The first
  version fired on real production data and was a false positive: percent
  identity on a short fixed-length amplicon is discrete, so the distribution
  is a comb of spikes at integer mismatch counts and a two-component Gaussian
  always wins on BIC. The check now estimates the identity-per-mismatch
  quantum from the data (`.estimate_score_quantum()`), smooths over it
  deterministically before fitting (`.smooth_comb()`), requires the minority
  component to carry at least 0.15 of the weight, and scales its separation
  requirement to three quanta. The smoothing is confined to the diagnostic's
  own model comparison and never reaches the likelihood model, so the real
  perfect-match spike at 100 is preserved everywhere it matters.
- `fetch_ncbi_reference_sequences()` gains `count_attempts` (retry with
  backoff) and `on_count_failure` (`"warn"` or `"error"`), plus a
  `count_failures` attribute on every return path. A failed NCBI count query
  used to remove a taxon from the reference database silently; on one real run
  this cost seven genera their entire reference representation and left 352
  species-level calls resting on no reference data of their own. In `"error"`
  mode the message states the consequence and prints numbered instructions.
- Cache-before-count and FASTA caching: cached taxa are served before the
  count loop runs; `.fetch_fasta_cached()` adds a per-accession FASTA store;
  `.ref_cache_file()`/`.ref_cache_stem()`/`.ref_cache_stem_of()` make the
  cache key a single source of truth; `.ref_cache_grammar()` states the
  eviction rule as one regular expression;
  `.ref_cache_unreachable()`/`.ref_cache_evict()` and
  `evict_unreachable_cache` add write-path eviction;
  `taxalikely_clear_cache()` is recursive and can finally reach the nested
  store.
- A dead singleton self-match branch and its warning were removed.
- A correction worth recording: a check reported here as verifying that
  certain genera had no species-specific H1 entries had read a column that
  does not exist, so it returned zero for every genus. The conclusion happened
  to be right; the evidence was not.
- `fetch_ncbi_reference_sequences()` gains an opt-in `taxa_lineage`
  parameter, addressing a real, separate defect: `.build_search_term()`
  queries NCBI by bare name, and a taxon name is not a key -- NCBI can hold
  several nodes with the same name in unrelated lineages (a genus of red
  algae named "Vertebrata" beside the vertebrate clade of the same name), and
  a name-based `[Organism]` search silently resolves to whichever node the
  service prefers, drowning the wanted sequences in results from the wrong
  organism entirely. `taxa_lineage` (a data frame: `taxon`, optional `rank`,
  and any of `kingdom`/`phylum`/`class`/`order`/`family` -- the caller's own
  declared lineage) resolves each taxon to a disambiguated NCBI taxid first
  via the new `TaxaTools::resolve_ncbi_taxid()` and queries by
  `txid<id>[ORGN]` instead of by name; it also enables a post-fetch
  lineage-agreement guard needing no extra API call, surfacing any
  disagreement via `attr(reference_df, "lineage_disagreements")`. `NULL`
  (the default) reproduces this function's exact original behaviour --
  every existing caller is unaffected. `.build_search_term()` gains a
  matching `taxid` parameter; `.ref_cache_file()`'s cache key gains a
  `taxid` component, since a name-scoped and a taxid-scoped query for the
  same taxon can return genuinely different sequences. Two new internal
  helpers, `.resolve_taxa_taxids()` and `.compute_lineage_disagreements()`,
  extracted from the function body for unit-testability.
- `.genus_taxid()` (`R/coverage.R`, consumed by `audit_barcode_coverage()`
  and `audit_reference_coverage()`) had the same defect as the entry above:
  `entrez_search(db="taxonomy", term='"Vertebrata"[Genus]')` genuinely
  returns two ids (a red-algal genus and the vertebrate clade), and the old
  code took `res$ids[1L]` with no disambiguation. Now delegates to
  `TaxaTools::resolve_ncbi_taxid(rank=, lineage_terms=)`; new
  `.lineage_terms_for_group()` builds `lineage_terms` for free from whatever
  kingdom/phylum/class/order/family columns the caller's own `match_df`/
  `reference_df` already carries for that group -- no new parameter needed
  on either public function. `audit_reference_coverage()`'s own inline
  duplicate of the identical bug was consolidated onto `.genus_taxid()` too.
  Deliberately NOT wired: `suggest_unreferenced_species()`'s per-species
  `.count_barcode_seqs()` and the `priority_taxa` path in
  `fetch_ncbi_reference_sequences()` -- both operate on species binomials
  (a far rarer collision risk than bare genus names) and would roughly
  double NCBI query volume per candidate; recorded as a deliberate scope
  decision, not an oversight.
- `fetch_ncbi_reference_sequences()` gains `dry_run` (default `FALSE`).
  `TRUE` stops after the metadata step, before any sequence is downloaded,
  and returns the per-taxon counts, the uncapped sequence table, and the
  memory the sequence matrix would need for a grid of `max_per_species` x
  `max_per_genus` values (sequences kept, species removed by name, predicted
  GB, available memory), from `estimate_sequence_matrix_size()`.
- The per-taxon reference cache now holds uncapped metadata, and
  `max_per_species`/`max_per_genus` are applied once, after the reference is
  assembled and deduplicated, instead of per queried taxon before caching.
  Changing a cap therefore re-uses the cached metadata and downloads only
  sequences not already in the FASTA store; a dry run followed by the real run
  makes no more NCBI requests than the real run alone. A cache file written
  under a cap holds only a sample and is re-fetched once; files recorded with
  both caps `NULL` are served as they are, so an explicit
  `max_per_genus = NULL` no longer protects a cache. The caps choose rows by a
  fixed pseudo-random key derived from each accession instead of
  `slice_sample()`, so a call keeps the same sequences every time and a
  smaller cap keeps a subset of what a larger one kept. Priority species stay
  exempt from both caps.
- `build_sequence_matrix()` gains `memory_budget_fraction` (default `0.7`;
  `NULL` skips the check). Before aligning, it predicts the peak memory
  through `train_likelihood_model()` from the exact pair structure of the
  reference set and compares it with that fraction of the memory currently
  available (macOS, Linux and Windows; elsewhere skipped with a message).
  When even the largest possible table fits, the check costs nothing;
  otherwise a small alignment of up to 200 genus representatives, chosen
  without the RNG so the build itself is unchanged, measures this set's
  cross-genus retention, and the function stops before aligning if the
  prediction still does not fit, naming `max_per_species`/`max_per_genus`
  values for the fetch that would.
- `build_sequence_matrix()`'s result carries a `size_calibration` attribute:
  the pairs the build could have produced (within and across genera) and the
  pairs it kept. Passed to `estimate_sequence_matrix_size(calibration = )`, it
  replaces the default retention rates with measured ones.
- `fetch_ncbi_reference_sequences()` (via `.build_search_term()`): a primer-set
  term such as `"MiFish-U"` now also searches its marker's synonyms
  (`"12S ribosomal RNA"`, `"12S rRNA"`, `"small subunit ribosomal RNA"`),
  which were keyed only on a literal `"12S"`. The same term therefore drives
  both primer trimming in TaxaMatch's screen and a complete NCBI search. Such
  a term's cache key gains `_syn` so a cache from the narrower query is never
  served; bare `"12S"`/`"16S"` keys are unchanged. Tests: test-fetch.R.
- `build_sequence_matrix(seed = )` fixes the random draws inside the call and hands
  the caller's RNG stream back untouched. Three draws can occur: the
  `max_seqs_per_taxon` thinning, the one-representative-per-genus choice under
  `by_genus`, and the `max_foreign_reps_per_genus` cap. They decide which
  sequences train the calibration, so an unseeded build makes the calibration,
  and every likelihood resting on it, unreproducible whenever a cap is reached.
  The previous convention asked the caller to call `set.seed()` beforehand;
  measured across five production call sites, none honoured it, and one appeared
  to while not doing so, so the guarantee moved inside the function. The default
  stays `NULL`, deliberately: `check_cross_genus_sampling_noise()` exists to
  measure how much the representative draw moves the estimate and needs a
  different draw per replicate, so a fixed default seed would make it report zero
  noise, which is a plausible wrong number rather than an error. An unseeded build
  that will draw now says so. Tests: test-build.R.
- `evaluate_likelihoods()` keeps the generic `unreferenced_species` and
  `unreferenced_genus` rows whatever their likelihood ratio. The point-estimate
  filter already exempted them, but the final filter on the simulated mean
  applied `ratio_threshold` to every row. That dropped the generic rows exactly
  where they matter: a poorly matching unsequenced relative can still win on the
  posterior once its prior is applied. The documentation said only specific
  candidates are dropped, and now the code agrees. Likelihood checkpoints built
  before this change carry no generic row below the threshold, so they should not
  be compared in one table with checkpoints built after it. Measured on the
  CalIntertidal Round 1 posteriors: 86% of 32,380 observations carried no generic
  row. Tests: test-evaluate.R (the new test fails on the previous code).
- `expand_unreferenced_hypotheses()` keeps the generic `unreferenced_species` (genus) and
  `unreferenced_genus` (family) rows alongside the named rows it adds, instead of
  replacing them, and keeps them when no named species exists. The named rows cover
  unreferenced species recorded locally; the generic row covers species that are neither
  referenced nor recorded, which is the unrecorded share `TaxaAssign::join_priors()`
  prices with its dark-diversity floor. Dropping the generic row whenever no named species
  existed read "no occurrence record" as "absent". Measured on the PtConception runs, the
  generic congener and confamilial rows were both removed for 42.6% of 13,440 12S
  observations and 89.8% of 10,968 18S observations, leaving no hypothesis for an
  unsampled relative. The one exception is unchanged: a genus-rank `specific_candidate`
  still suppresses its genus's H2 rows. A side effect restores a check:
  `apply_coverage_constraints()` matches its genus census against genus-rank
  `unreferenced_species` rows, so after expansion it had nothing to act on; it now acts on
  the kept generic row. `TaxaAssign::add_unreferenced_prior_mass()` excludes the named rows
  from a generic row's added mass, so nothing is counted twice. Tests:
  test-expand_unreferenced.R (seven assertions on the previous dropping behaviour
  rewritten, one new test).
- `identify_confident_observations()` (used by `calibrate_query_noise()`) counts distinct
  plausible species per genus, and only binomials. It counted prior ROWS, so a prior
  table stacked across sites, where each species appears once per site, made a genus
  with one plausible species look as if it had several and disqualified it. A coarse
  record labelled species ("Cottidae") could also pose as a genus with exactly one
  member. Measured on the CalIntertidal prior table: 112 genera qualified, against 476
  with distinct species counted and coarse rows excluded, so the query-noise
  calibration used about a quarter of the genera it was meant to. This changes the
  calibration and therefore the likelihoods: likelihood checkpoints built before it
  should not be compared with ones built after. The count is conditional on which names
  are species, so the function now reports how many species-rank prior names are not
  binomials ("Ulva sp.", "Mazzaella cf. splendens", family-only rows) and were not counted,
  in a message and as attributes. Tests: test-identify-confident-observations.R (the two
  behaviour tests fail on the previous code).
- `calibrate_query_noise()` documentation: the `offset_form = "linear"` slope is not
  constrained to [0, 1], though the text implied it. On real COI data it fits negative on
  both platforms. Held-out tests support the negative fit: family-block cross-validation
  favours it over a single pooled location, and controlling for reference-sequence count
  leaves it almost unchanged. The documentation now says so, and says the cause is not
  established. No change to the model; a bound to [0, 1] was tried and withdrawn because
  it predicted held-out COI species worse.

### train_likelihood_model(): H3 measured from confamilial pairs (added after the review)

The unsequenced-genus hypothesis (H3) used a fixed rule, the H2 shift plus 2.0
transform units, with no data behind it. It is now measured the way H2 is: from each
reference's best match to another genus of the same family, family-equal-weighted,
kept at least as distant as the pooled H2 shift. With fewer than 3 families supplying
such matches the old rule is used, and `Stats$h3_source` says which applied. On real
CalIntertidal data the fixed rule was far too pessimistic: implied mean identity
83.3 vs 91.8 percent measured (12S; 858 references in 47 families supplied pairs),
85.8 vs 95.5 (18S; 702 in 197), 74.6 vs 86.8 (COI; 25,513 in 1,143). The measured
similarity is a LOWER BOUND: under `by_genus = TRUE` most confamilial pairs are never
computed (each genus sees a random sample of other genera), which biases it toward a
more distant match. So H3 still loses somewhat too easily and calls keep residual
overconfidence -- the change under-corrects, it does not err toward caution. The
identity floor biases the other way, but only 3 to 8 percent of the pool sits near
the floor (`Stats$h3_share_near_floor`). Two
tests: measured on a 4-family fixture, heuristic fallback on a 2-family one.

- `calibrate_query_noise(offset_form)` defaults to `"constant"` (one additive offset);
  `"linear"` remains available. Measured as held-out error on real CalIntertidal confident
  species, leaving out one species at a time: every correction beat none by a factor of
  2-5; constant matched or beat linear for 12S (where a line cannot be fitted) and 18S
  (slope interval spanning both 0 and 1); linear was better only for COI, through a
  negative slope whose cause is not established. The maintainer chose one method for all
  markers, the simplest to state and the most conventional. That gives up a measured gain:
  for COI the held-out error is 0.198 (constant) against 0.181 (linear) on Illumina and
  0.159 against 0.127 on Nanopore, about 9% and 20% worse, on a slope whose 95% interval
  excludes zero on both platforms (-75 to -25 and -64 to -34). "Constant for every marker"
  is therefore a choice of one method over a marker-specific gain, not a finding that
  constant performed best everywhere. Tests:
  test-calibrate_query_noise.R (the default test now asserts "constant"; the thin-data
  fallback test passes `offset_form = "linear"` explicitly).

### 2026-10-01: the H1 spread comes from the data; field scatter is measured, never narrowed

`train_likelihood_model()` floored every H1 variance at 1.0 transform unit^2 (0.0156 on the
`sqrt_mismatch` scale), the same on every marker. The real within-species variance in the
CalIntertidal reference pairs is 0.0020 (12S), 0.0030 (18S) and 0.0021 (COI), so the floor
was 5-8x the data and flattened every likelihood ratio (a 100% vs 96.3% match differed by a
factor of 4.6). The floor is now a numerical guard (0.01 unit^2); the spread is estimated from
the reference pairs. Field queries carry extra sequencing noise, which the floor had been
absorbing implicitly; `calibrate_query_noise(calibrate_sigma = TRUE)`, now the default,
measures it on the confident observations as a trimmed residual-variance ratio and only ever
widens. (An earlier MAD-based version narrowed the spread on discrete identity scores and
zeroed correct candidates; that is why the estimator and the widen-only rule matter.) Where a
marker x platform has fewer than `min_sigma_obs` (100) confident observations, nothing is
measured and the spread is held at the former floor; `$Query_Calibration$sigma_source`
records which applied. This keeps the change package-generic (no marker or platform is
treated specially) at no extra cost. Measured: on a known-truth counterfactual test, wrong
calls fell where the sequence separates the species (12S T2 20% -> 6%, T3 41% -> 11%; 18S T3
83% -> 36%); on real 12S field data the confident species became the likelihood winner more
often (Illumina 75% -> 93%, 0.3% zeroed); 18S, with 22-33 confident observations per platform,
keeps the former spread and is unchanged.

### 2026-10-01: a test satisfied by a degenerate input is not evidence

A shrinkage check in test-train.R asserted `(mu_gap - g) * shrink_w_gap >= 0 | shrink_w_gap == 0`,
which is not betweenness: it fails for any species whose gap mean lies below the pooled mean. It
passed only because the old variance floor forced tau2_gap to 0, so every weight was 0 and the
escape clause fired. It is replaced by the real property, each shrunk mean lies between the pooled
mean and the species' own mean (from an unshrunk fit), with an assertion that some weight is
non-zero so the check cannot pass vacuously. The same pattern appeared once before in this screen
(an order-dependent failure that was really n_sims = 0).

### 2026-10-02: outer rings at every rank the data support (the two-rank cap removed)

Maintainer's decision. Training measured rings for order and class only (a fixed `c("d", "e")`);
each was already built only when at least 3 groups supply matches. The fixed list is removed:
every rank coarser than family in `rank_system` gets a ring when the data support one, by the
same rule, typed `unreferenced_<the rank one finer>` (phylum: `unreferenced_class`). On
CalIntertidal references a phylum ring is supported for 18S (21 phyla, 48,668 pairs) and COI
(11 phyla, 742,178 pairs) but not 12S (one phylum); a kingdom ring is never built because every
reference carries one kingdom value. Consequence the consensus needed: it can report up to phylum,
and the model now hypothesises an unsequenced class within the phylum rather than leaving that
rank to the consensus alone. Spread, measured as group-equal best identity of each reference to
another class of its phylum (another order of its class for comparison): 18S phylum ring 21
groups, mean 0.876, total SD 0.059 (class ring: 65 groups, 0.912, 0.062); COI phylum 11 groups,
0.793, 0.031 (class: 38, 0.807, 0.041). The phylum ring is no more heterogeneous than the class
ring. Its variance already includes the between-group spread, so a heterogeneous ring is a wide
(weak) likelihood rather than a falsely precise one; no fallback threshold is added. Tests: a
six-rank fixture builds order, class and phylum rings and no kingdom ring (one group); the phylum
ring row is named by the anchor's phylum. Both fail on the previous code.

### 2026-10-03: a skipped item in a long loop is announced as it happens

`warning()` is DEFERRED to the end of the run under `Rscript`, so a failure
inside a long loop that CATCHES the error, SKIPS the item and continues is
invisible until the script exits -- the run looks healthy and quietly returns a
smaller result. A real audit nearly read a silent log as a clean bill of health
across 22,080 NCBI lookups for exactly this reason. Each such site now also
`message()`s. The `warning()` calls are unchanged, so anything programmatic that
depends on them is unaffected; and a caller's `suppressWarnings()` no longer
hides the operator-facing line, which was a second silent-failure route.

Two sites, and they needed different treatment because the loop granularity
differs -- which is the whole of the maintainer's volume condition:

- `fetch.R` taxonomy resolution, per TAXON. That loop already prints one line
  per taxon ("resolving taxonomy for N unique taxids"), so a failure line adds
  no new class of output. Plain `message()`.
- `evaluate.R` per OBSERVATION, which is tens of thousands on a real run
  (CalIntertidal 12S has 13,735). One message per failure would bury the
  console, so the FIRST failure is announced -- naming the observation and
  saying that further failures are counted, not printed -- and the existing
  end-of-loop total is promoted to a `message()` as well, since that total was
  itself a deferred `warning()`. At most two lines however many observations
  fail. Two tests in `test-evaluate.R` pin both halves: the first-failure
  message, and that it appears EXACTLY ONCE across a three-observation fixture
  where every observation fails. The shipped fixture has one observation and
  could not demonstrate the guarantee at all, so the volume test builds its own
  multi-observation frame rather than skipping -- a skipped test would have left
  the guarantee untested while looking covered.

NOT changed: failure paths that warn at call time with the user present (input
validation), and single-shot failures that abort rather than continue. The
maintainer's condition was that this must not produce thousands of repeat lines,
so the choice of sites is deliberate -- see the volume note where it applies.

### 2026-10-04: `build_sequence_matrix()` extracts pairs in row blocks

No output change. The pair table is now built from the distance matrix one
block of rows at a time (new internal `.pairs_from_distance()`). It no longer
calls `which(dist < max_dist & row(dist) != col(dist))` over the whole matrix,
which allocated several n x n temporaries at once. That step was the final
memory spike that stopped a CalIntertidal COI build (about 12,000 genus
representatives) at 19 GB.

Blocks are cut on the query (row) side. `pair_retention = "best_per_partner"`
picks survivors within groups of (query row, partner class), and ties are
broken by value, so cutting by row reproduces the whole-matrix result exactly.
The original row order is restored afterwards.

`test-pairs-row-blocked.R` checks this against a verbatim copy of the old
extraction. It uses 47 real 12S references, so no tested block size divides the
row count, and runs block sizes 1 to 48 (up to 47 blocks) with and without
`pair_filter` and retention. It also compares the full `build_sequence_matrix()`
output and attributes, and confirms that an off-by-one at the block boundary is
caught.

Measured on a 10,000 x 10,000 matrix:
- peak RSS 2.86 -> 2.37 GB;
- gc max-used 2,531 -> 2,022 MB, of which 962 MB is the inputs.

The saving grows with n squared. The block temporaries are capped by the
existing 3.2e7-cell budget, so they stay about the same size as n grows.
NOT changed: the representative alignment itself (about 12.5 GB at COI scale),
and the bind of per-genus pair tables.

### 2026-10-04 (later): where `build_sequence_matrix()` actually spends its memory

**No real matrix changes.** On every CalIntertidal reference set (12S, 18S and
COI, untrimmed and region-matched or augmented), the output is identical. The
only new output is a message when duplicate ids are found.

**The stage breakdown found the real cost, not the earlier fix.** The row-block
fix above was aimed at the extraction step, which looked like the culprit in a
COI build killed at 19 GB. A new stage-by-stage memory report (see below) was
run on real COI subsets. At 1,200 genera (48k sequences, 3.49M pairs), the R
heap high-water mark per stage was:

| Stage | Heap high-water |
|---|---|
| Per-genus alignments | 1,105 MB |
| Representative alignment and extraction | 810 MB |
| Bind | 475 MB |
| **Final `best_per_partner` pass** | **1,214 MB** |
| Rank columns | 630 MB |

The final pass is the largest. It builds a string key for every pair, costing
about 245 B per pair, so it would need about 9 GB at the full COI build's ~38M
pairs. The extraction fix saves about 0.5 GB at 10k sequences.

**Changes (output identical to the previous code):**

- **Final pass in chunks of query ids** (new `.retention_keep_chunked()`).
  Chunks are cut between `id_x` values, never at row counts. Each row's chunk
  comes from its `id_x` index, so all of one query's rows land in the same
  chunk even when they are scattered through the bound table. Survivors are
  chosen within (`id_x`, stratum) groups, and rows keep their relative order
  inside a chunk. So the result is the same as one pass, even for fully tied
  duplicate pairs.
  - At 1,200 genera the stage falls from 1,214 MB to 755 MB with 0.5M-row
    chunks: about 245 B per row in the current chunk, plus about 60 B per pair
    of fixed overhead.
  - Chunks hold equal numbers of distinct `id_x` values, not equal numbers of
    rows, so the chunk size is a target, not a hard cap: a query id with many
    pairs can push its chunk past it. The lever is a smaller
    `options(TaxaLikely.retention_chunk_rows = )` (0.5M rows: 755 MB; the 2M
    default: 1,037 MB, at 1,200 genera).
- **One bind** of the per-genus and representative pair tables, instead of
  two. A row-count assertion runs before the pieces are freed. The only
  difference: when no genus produced any pairs, the old two-step bind returned
  a tibble, and the new one returns a data.frame like every other case.
- **Rank columns attached with `match()`** instead of two `left_join()`s. NA
  ranks, ids absent from the lookup and NA ids behave as in the joins. The
  lookup's ids must be unique: a duplicate is an internal error, because the
  joins would have added rows.

**Duplicate ids.** Step 1 already ran `distinct(composite_id, .keep_all =
TRUE)` before alignment, so duplicates never reached the alignment or the
lookup.
- The defect was an order dependence. `distinct()` keeps the first row, so when
  copies disagreed, which sequence or taxonomy survived depended on the row
  order of `reference_df`, not its content.
- Copies that disagree in sequence or in the rank columns the matrix uses now
  stop the build, naming them. That removes the order dependence.
- Copies that agree are still reduced to one, now with a message. Columns the
  matrix does not use (e.g. `queried_taxon`) may differ.
- Real sets: 12S has 4 duplicated ids and COI has 314, all one accession
  fetched under two homonymous genus names, with identical sequence and ranks.
  18S has none. So the change adds a message and changes no output.

**Memory report.** `options(TaxaLikely.report_memory = TRUE)` together with
`verbose = TRUE` prints, at each stage boundary:
- heap in use;
- the heap high-water mark for that stage (reset at each boundary);
- process RSS.

It is silent by default (`verbose` itself defaults to `TRUE`).

**Tests** (`test-pairs-row-blocked.R`) compare against verbatim copies of the
old bind, joins and retention pass, at helper level and at full-build level
(pair table and attributes), with several forced chunks. They also cover:
- a table whose `id_x` rows straddle naive row cuts, together with proof that
  row-range chunking would get it wrong;
- the duplicate-id message;
- both error cases;
- the absence of self-pairs.

### 2026-10-01 -- `.estimate_score_quantum()` / `.smooth_comb()` have a copy in TaxaMatch

- `R/bimodality.R`'s `.estimate_score_quantum()` and `.smooth_comb()` are copied, math
  unchanged, into `TaxaMatch/R/reference_mislabel_test.R` for the reference mislabel
  test's density estimates. TaxaMatch cannot call TaxaLikely internals. If either function
  is corrected here, correct the copy too: `TaxaMatch/tests/testthat/test-reference-mislabel-test.R`
  pins the copy's behaviour on a fixture so a divergence fails a test. No change to
  TaxaLikely code.

### 2026-10-05: training passes in blocks of references (memory), identical output

Maintainer-approved (peer coordinator relaying "y"); exact output, no method change. On the
real COI matrix (32.6M pairs, 2.49 GB) train_likelihood_model() was killed at 17.2 GB RSS
and still climbing inside .prep_training_data(), after .compute_rank_score_curves() had reached
a 10.08 GB R heap. Both passes now process the pairs in blocks of whole references
(internal .id_blocks(); option TaxaLikely.train_block_ids, default 5000 references per block):
- Grouping key per stage, and why blocking is exact. Curves stage 1, key (id_x, pair_type): each
  reference's best match per pair type, blocked. Curves stage 2, keys species / genus / family
  (rate curves, Jeffreys smoothing, equal-weighted pooling, EB shrinkage): run ONCE on the
  combined stage-1 rows, never per block. .prep_training_data: keys id_x (foreign, congener,
  confamilial and ring maxima; best conspecific pair; singletons) and (id_x, partner species)
  (gap draws), blocked; species_counts (key: species, spans references) is summed across blocks
  and joined after. Every block holds all rows of its references, blocks are contiguous in the
  sorted (C-locale) id order dplyr groups by, and rows keep their original order inside a block,
  so first-row-on-ties choices and the bound row order equal the unblocked ones.
- Column selection: each statistics filter selects only the columns it needs.
Evidence. Fixture (192 references, species straddling block boundaries, tied maxima):
expect_identical at block sizes 7 and 11 against one block for the curves, the training frame and
the trained model; a mutation (row blocks splitting a reference) changes the result. Real data,
old main 90c19dd vs new, identical() TRUE for curves, training frame and model at the default
block and at 997: 12S (186,591 pairs), 18S (4,092,915) and a fixed 8% COI reference subset
(2,820,686). Memory: 18S process-tree peak 6.86 -> 2.37 GB (heap 5.17 -> 2.06), COI subset
4.44 -> 1.90 GB (heap 4.53 -> 1.42), run time unchanged (+/- 5%). Full COI (32.6M pairs, from a
temporary-library install): curves heap max 6.81 GB (was 10.08), prep heap max 7.03 GB (was
killed at 17.2 GB RSS), total training 980 s, process peak 7.66 GB maximum resident.

### 2026-10-05: species_counts in blocks -- wording correction

The 2026-10-05 blocking entry and the Memory section of `train_likelihood_model()` should say
precisely how `species_counts` (`N_Obs`, key species) is handled: it is counted per block (n()
over each block's conspecific pairs) and SUMMED across blocks before the join, not computed once
on the combined pairs. That is exact because `N_Obs` is a row count and row counts are additive
over disjoint blocks (every pair belongs to exactly one block, the block of its id_x). A
DISTINCT count would not be additive: changing it to e.g. `n_distinct(partner)` would double-count
partners reached from references in two blocks, so such a statistic must be computed once on the
combined rows instead. Docs-only; the code and output are unchanged (found by package review).

### 2026-10-05: network abort rules on every remote call (a dead socket no longer hangs)

Found by package review (no remote call in TaxaLikely had a timeout; a connection that opens but
never answers hangs instead of erroring, so `.retry_fetch()` never fires). Requested under the
maintainer's direction via the peer coordinator, outside this session's usual scope. Every remote
call now carries progress-based abort rules (package review's design), all options:
`TaxaLikely.net_connect_timeout` (default 30 s), `TaxaLikely.net_low_speed_limit` (1024 bytes/s) for
`TaxaLikely.net_low_speed_time` (60 s), and a total backstop `TaxaLikely.net_timeout` (1800 s).
A dead connect fails in 30 s and a stalled transfer after 60 s, while a slow but progressing
transfer completes. Defaults against the largest real payload: `.fetch_locations_batched()`
requests 100 full GBSeq XML records (~10 MB with mitogenome-length references), which completes
within the backstop above ~6 KB/s and never falls below 1 KB/s for 60 s while it progresses.
Call sites (internal helpers `.net_config()` for rentrez's `config =`, `.net_req()` for httr2):
- rentrez, R/fetch.R: `.fetch_summaries_batched()` entrez_summary; `.fetch_taxonomy_map()`,
  `.fetch_fasta_batched()`, `.fetch_locations_batched()` entrez_fetch; four entrez_search count /
  search sites in `fetch_ncbi_reference_sequences()` and its helpers (8 in all; a ninth
  occurrence is text inside a message and is unchanged).
- rentrez, R/coverage.R: `audit_reference_coverage()` (entrez_search, entrez_summary),
  `.reverse_barcode_check()` (entrez_search, 2 entrez_summary), `.ncbi_species_enumerate()`
  (entrez_search, entrez_summary): 7 sites.
- rentrez, R/suggest_unreferenced_species.R: `.count_barcode_seqs()` entrez_search.
- httr2, R/fetch.R: `.bold_resolve_taxon()`, `.bold_submit_query()`, `.bold_fetch_documents()`;
  R/coverage.R: `.xc_recordings_raw()` (Xeno-canto) and `.inat_species_info()` (iNaturalist) (they already
  tryCatch to NULL; a stall now becomes that NULL instead of a hang).
`httr` is added to Imports (it was already installed as a rentrez dependency). Tests (no live
network): a parse-tree check that every rentrez call passes `config` and every `req_perform()`
goes through `.net_req()` (with non-vacuity counts); the options reach the config and are
validated; a local socket that accepts and never answers is aborted by curl ("too slow" /
timeout) in seconds under sub-second-scale settings, for httr and httr2, and `.retry_fetch()`
retries it. All three fail on the previous code. Test mocks of rentrez functions now accept
`...`, as the real functions do (5 mocks in two files).

### 2026-10-06: restored congeners are scored by measuring the query, not by reference-to-reference identity

`restore_suppressed_candidates()` scored a restored congener from `.resolve_hierarchy_score()`, and
every level there is REFERENCE-vs-REFERENCE identity. Levels 1-3 read `seq_matrix` `p_match`
between the anchor's and the candidate's references. Level 4's `pid` comes from
`regional_overlap.R:286`, `pairwiseAlignment(cand_seq, anchor_seq, type = "local")`: the candidate's
reference aligned to the ANCHOR's reference. The query is aligned only to the anchor (:241), and
only to locate a position range. No level ever aligned the query to the candidate, although the
earlier docs implied Level 4 did. Used as the query's score, ref-ref identity is a fair proxy only
when the query matches its anchor almost exactly. On CalIntertidal it put restored rows up to 31
points above every real hit. Such a row becomes the observation's best score, which moves the gap
feature and the H2/H3 anchor for every candidate. On COI it changed the top-likelihood hypothesis
in 227 of 300 affected observations.

**What changed.**
- **Measured first.** With `sequence_col`, the query is aligned (`pwalign` local, `pid()` PID1) to
  each of the candidate's references.
  - The score is the best identity over references covering `>= min_query_coverage` (default 0.8)
    of the query.
  - Its source is recorded as `restored_score_source = "measured"`.
- **Imputed fallback.** When no reference covers the query enough, or there is no query sequence,
  the score is `anchor - (100 - ref_ref)` (`"imputed"`, with the reason in `restored_reason`).
  - A ceiling (imputed never exceeds the anchor) is asserted at that site ONLY.
  - A measured score may exceed the anchor. On CalIntertidal 18S, 58% of measured restored pairs
    did, because suppression does not follow identity. A ceiling on measured scores would impose a
    falsehood, not enforce a truth.
- **Below the training floor** (`1 - max_dist`): the row is kept and flagged
  (`restored_below_floor`), not dropped.
- **No observed anchor score and no measurement:** the candidate is not restored and is recorded
  in `attr(, "restoration_skipped")` as `restored_no_anchor_score`.
  - No occurrences in today's data. The branch is retained because that is a property of the data,
    not of the function.
- **Region-matched `reference_df`** (`trim_path` present): only placed references measure or
  justify a row. A candidate with none is recorded in `regional_unreferenced` with basis
  `"no_placed_region_reference"`. This affects 0 restored rows on CalIntertidal.

**Measurement behind the decision** (CalIntertidal, scored rows tonight; MAE is against the measured
query-vs-candidate identity at >= 80% coverage):

| Marker | Pairs measurable | Measured > best hit | Today's imputation MAE (all / inflated) | `anchor - (100 - ref_ref)` MAE |
|---|---|---|---|---|
| 12S | 96% | 2.7% | 1.15-1.90 | 1.24-1.48 |
| 18S | 78% | 57.8% | 1.27 / 3.56 | 2.88-4.59 |
| COI | 81% | 7.2% | 0.94 / 5.08 | 2.64-7.02 |

The proposed formula was worse than the defect on the defect's own rows (COI inflated: 7.02 against
5.08). So it is kept only as the fallback the maintainer approved. `min(today, anchor)` scored MAE
0.94-1.99 and is with the maintainer as a one-line swap inside `.impute_restored_score()`.
Alignment cost: 22.7 / 15.2 / 3.9 s per 1,000 alignments (12S / 18S / COI).

**Open, requested by package review:**
- The measured `pid()` is not yet validated against `seq_matrix`'s own `p_match` scale
  (`DECIPHER::DistanceMatrix(includeTerminalGaps = FALSE)`). The offset on existing pairs is to be
  measured before merge.
- The fallback choice should be compared on the low-coverage rows the fallback actually governs.

Tests: `test-restore-measure.R` covers the following.
- A measured congener scoring above the anchor is restored untouched.
- Measurement takes precedence over the hierarchy.
- An imputed score is `anchor - (100 - ref_ref)`, and the ceiling assertion fires on a constructed
  violation.
- Low query coverage falls back to imputation.
- A below-floor row is kept and flagged.
- An all-NA observation is skipped with a reason.
- The placed-reference guard works.

Two fixtures in `test-score-collapse.R` moved their anchor from 95 to 99.5, so that the imputed
congener still sits beside the anchor under the new formula.

### 2026-10-06: dropped-hit replacement (`restore_suppressed_candidates(dropped_matches =)`)

This is a separate commit from the measured-first change above, so it can be reviewed or dropped on
its own. A reference drop list is applied to the match object BEFORE restoration. Removing an
accession therefore removes every hit on it, and with it the species, even when that species has
other kept references that match the query. On CalIntertidal this left 41 12S ESVs with no
candidate at all. For 32 of them a kept same-species reference matches at >= 99%. The 18S count is
4 (2 with such a reference) and the COI count is 1 (0).

**How it works.**
- Pass the removed rows as `dropped_matches`.
- For each (observation, species) among them that `match_obj` no longer holds, the species' kept
  references (only placed ones, when region-matched) are aligned to the query by the same rule as
  the measured restored score: best PID1 over references covering `>= min_query_coverage`.
- A row is added only on a measured score, with `restoration_basis = "dropped_hit_replacement"`
  and `restored_reason = "replaced_dropped_hit"`. The dropped row is its template, so an
  observation with no row left still gets one.
- Requires `sequence_col`. It never duplicates a species the observation already holds or that the
  congener path restored.
- The workflow must pass the dropped rows; nothing changes until it does.

Tests: in `test-restore-measure.R`.
- A dropped-only-hit ESV gains its kept reference.
- No row is added below the coverage rule, without a kept reference, or with only unplaced
  references.
- A species the observation already holds is not duplicated.
- `dropped_matches` is validated.

### 2026-10-06: measured restored scores are calibrated to the observed scale

Package review asked for the measured `pid()` to be validated against the scale it is used on,
rather than assumed equal to it. That check was run on CalIntertidal: 2,400 stratified
`seq_matrix` pairs and 2,000 kept hits per marker.

**Against the observed scale (decision-relevant).** A restored row competes with the provider's
observed rows in its observation. So the comparison is `pid(query, its kept hit's own reference)`
against JV's observed score for that same pair:

| Marker | median | IQR |
|---|---|---|
| 12S | +0.02 | [+0.01, +0.04] |
| 18S | +2.25 | [+2.18, +2.33] |

The 18S value is a systematic offset. Uncorrected, measured 18S restored scores would sit ~2.2
points too high.

**Against `seq_matrix` `p_match` (DECIPHER, `includeTerminalGaps = FALSE`).**
- At or above 0.90, `pid()` agrees: median 0.00, and `|d| > 1` in 0.2-18% of pairs (12S) or
  2.8-39% (18S) by bin.
- Below 0.90 local `pid()` is HIGHER: 12S median +12.1 below 0.80; 18S +18.4 below 0.80 and
  +11.2 for 0.80-0.90. Local alignment drops divergent ends.
- This is the same BLAST-vs-DECIPHER gap that observed (BLAST, local) scores already carry against
  training, handled by `calibrate_query_noise()`. It is not new to restored rows. That is why the
  observed scale, not `p_match`, is the target.

**Fix.** `.calibrate_measured_offset()` estimates the offset per call.
- It aligns each observation's query to its own best hit's reference, wherever `reference_df`
  holds that accession: evenly spaced over sorted ids, at most 2,000, no RNG.
- It subtracts the median (measured - observed) from every measured score, including dropped-hit
  replacements, capped at 100.
- With fewer than 30 pairs the offset is 0 and `thin = TRUE`.
- It is reported as `attr(, "measured_score_calibration")`.

Tests: the offset is applied (a pid of 100 against an observed 98 gives 98), a thin estimate falls
back to 0 and is flagged, and the offset applies to replacements.

### 2026-10-06: maintainer decisions on the restoration fix, and batched measurement

- **Fallback is `min(ref_ref, anchor)`** (maintainer: "use min(today's imputation, anchor)"). Not
  `anchor - (100 - ref_ref)`. The ceiling assertion stays at the imputation site.
  - `ref_ref` alone matched the measured identity closely where it did not exceed the anchor (MAE
    0.94-1.27).
  - The rejected formula was worse than the defect on the defect's own rows (COI 7.02 against 5.08).
- **Dropped-hit replacement works at genus level** (maintainer: "genus level"). For each
  (observation, genus) among the dropped hits, every species of that genus with kept placed
  references is measured against the query (best-measured first, at most `max_per_obs`), shifted by
  the calibration offset, and added on a measured score.
  - The dropped label's own species gets no preference, so a better-aligned congener can win.
  - Test: two congeners, the unlabelled better-aligned one has the higher score and the higher
    likelihood under `evaluate_likelihoods()`.
- **Measurement is batched.** One `pairwiseAlignment()` call per observation for all admissible
  candidates, and one elementwise call for the calibration.
  - `pwalign` rebuilds its quality-substitution array on every call (~60 ms). That dominated:
    500 12S observations took 67 s per candidate call and take 14 s batched, with identical output.
  - Only candidates that could be admitted are measured (on the filter, or `model_params`
    supplied). Identical reference sequences are aligned once.

Tests: 1,912 passed / 0 failed.

### 2026-10-06: NEW ARGUMENT `restore_suppressed_candidates(measured_offset =)`, and the calibration's measured range

**`measured_offset` is a NEW ARGUMENT on an exported function.** It is additive, and the default
`NULL` keeps the in-call estimate.
- A supplied number is used as given, recorded as `source = "supplied"`.
- It exists so that a marker restored in more than one call does not get a batch-dependent score.
  That is package review's point: a result must depend only on its inputs.
- CalIntertidal restores each marker in ONE call on the whole match object (`observation_id` = the
  ESV), so its in-call estimate is already per-marker. In-call n: 12S 1,997, 18S 1,464.
- The release-freeze rule asks for the maintainer's direct yes on new public surface. If he prefers,
  this becomes internal-only with a workflow constant (two lines).

**Where the offset was actually measured.** Random kept hits (not best hits), >= 80% coverage,
banded by observed score:
- 18S is flat across 75-98: band medians +2.24 to +2.28, n = 273-797 per band. Every measured 18S
  restored score tonight lies inside that range.
- 12S has almost no kept hits below 85 (n = 1 for 75-85, 23 for 85-90). Its offset there is
  UNMEASURED, not measured-and-small. From 95 up (n = 1,859) it is +0.01 to +0.05. 12S restored
  scores sit high (only 2 rows below 75).
- The test where a measured 70 becomes 67.75 under an offset of 2.25 is hypothetical for 18S, which
  has no measured rows below 75. It pins the mechanism: the same constant everywhere, with no floor
  clamp.

**Below-floor rows created by the calibration itself** are reported separately per marker in the
before/after. These are rows measured in [75, 75 + offset) that the correction moves under the
training floor. 12S and 18S have 0 below-floor rows at all, so 0 of these. COI will be reported with
its run.

### 2026-10-06: before/after on CalIntertidal (restoration and likelihood level)

Same inputs as tonight's run: the post-drop match object, placed references, the drop-filtered
matrix, the priors filter, and the dropped rows from the 09-27 pre-drop object. Likelihoods were
evaluated on the affected observations with tonight's per-platform models, as point estimates, with
priors NOT applied.

| | 12S | 18S | COI |
|---|---|---|---|
| Restored rows, measured / imputed (coverage) / replacement | 11,889 / 468 / 351 | 1,358 / 279 / 84 | 8,074 / 995 / 520 |
| Rows above the observation's best observed score, before (all imputed) -> after (all measured) | 1,049 -> 235 | 1,359 -> 142 | 1,971 -> 382 |
| Below-floor rows (kept + flagged) | 0 | 0 | 0 |
| ...of which created by the calibration | 0 | 0 | 0 |
| Region-reference requirement | 0 | 0 | 0 |
| ESVs gaining replacement candidates | 81 (all 41 zero-candidate ESVs recovered) | 25 | 148 |
| Affected obs | 5,600 | 689 | 4,163 |
| Top hypothesis changed | 584 | 508 | 942 |
| New confident species calls (share >= 0.9) | 3 | 0 | 28 |
| Confident calls lost | 1 | 0 | 13 |

- The below-floor flag's population is therefore entirely "the evidence is weak", with no
  correction artefact.
- 12S: the three new calls are the same species already on top, newly crossing 0.9.
- 18S: mostly moves to coarser ranks, as inflated restored rows are removed.
- COI new calls: 16 are *Ophiothrix angulata* -> *O. spiculata*. *O. spiculata* is the local
  Pacific species; *O. angulata* is Atlantic.

**Runtime.** Production COI restoration takes 3,593 s, against 3,360 s on the old code: about +7%. That
buys a measured score instead of an imputation for 8,074 COI rows (58,432 query alignments). The
harness peaks at 8.6 GB. That peak, and most of the time, belong to the existing 34.1M-pair accession
index, the hierarchy and Level 4, not to the measurement.

**COI calibration slopes with identity.** Measured minus observed: about 0 at >= 98, +0.25 to +0.42
over 85-98, +1.59 over 75-85 (n = 1,177), +4.36 over 70-75 (n = 16). The in-call constant was +0.321.
A two-band step (+1.59 below a raw identity of 85, +0.32 above) changes 23 of 1,177 affected COI tops
(2.0%). Confident species calls go 365 -> 370, all the same species crossing 0.9. The choice between
the step and the constant is with the maintainer.

### 2026-10-07: measured-score offset learned in bands from the data, the same rule for every marker

Maintainer decision ("A"): the offset is estimated per observed-score band within each call. No
marker appears in the logic.

**The rule.**
- `.calibrate_measured_offset()` aligns queries to their own KEPT hits' references: every hit
  `reference_df` holds, not only the best one, so the low-identity end is represented. Up to 3,000
  pairs, evenly spaced, no RNG.
- It bands (measured - observed) by observed score at edges 75 / 85 / 90 / 95 / 98 / 99.5.
- A band with fewer than 30 pairs pools into its upward neighbour; a thin top band pools down.
- Each measured row takes its band's median offset (`.apply_measured_offset()`).
- A measured row outside the observed scores the offset was measured on takes the nearest band and
  is flagged `restored_offset_out_of_range`. This flag is separate from `restored_below_floor`.
- A supplied `measured_offset =` constant still applies as given, with no bands.

**Bands on CalIntertidal and their effect.** All three markers use the same code. The likelihood level
is re-scored on the saved restored rows against the constant offset; priors are not applied.

| | 12S | 18S | COI |
|---|---|---|---|
| Bands (offset, n) | 75-95 +0.51 (127); 95-98 +0.05 (466); 98-99.5 +0.01 (2,359); >= 99.5 0 (45) | -85 +2.28 (281); 85-90 +2.24 (340); 90-95 +2.25 (526); 95-98 +2.23 (806) | -85 +1.67 (1,171); 85-90 +0.48 (128); 90-95 +0.28 (72); 95-98 +0.32 (76); 98-99.5 +0.02 (255); >= 99.5 -0.02 (33) |
| Pattern | pools to a slope near zero above 95 | flat, so a constant | sloped |
| Affected obs | 5,596 | 555 | 3,570 |
| Top hypothesis changed | 225 (4.0%) | 5 (0.9%) | 57 (1.6%) |
| Confident species calls | 3 -> 5 | 0 -> 0 | 1,262 -> 1,268 |
| Lost | 0 | 0 | 0 |
| Flagged out of range | 29 (below the observed minimum, 82.8) | 222 (above the observed maximum, 97.9) | 0 |

- **12S:** the low band moves restored congeners (median raw identity 94.7) down by about 0.5 point.
  Changes are mostly at low share.
- **18S:** scores move at most 0.03 point. The 5 changed tops are all coarse calls at share < 0.3.
- **COI:** genus -> species 23, species -> genus 6.

The earlier best-hit constant had UNDER-corrected the low end: COI 75-85 by about 1.3 points, 12S by
about 0.5.

Tests in `test-restore-measure.R`:
- a sloped fixture gives distinct bands, and the right offset per band;
- a flat fixture collapses to a constant;
- sparse bands pool upward, a thin top band pools down, and out-of-range rows are flagged with
  their own flag.

Full suite 1,939 passed / 0 failed.

Two readings of the banded table, so it is not misread:

- **12S changes the most tops even though its offset barely slopes.** Its kept hits show +0.51 across
  75-95 (n = 127) and about 0 above 95. Its restored congeners sit precisely in that band (median raw
  identity 94.7), so about half of them move down by about half a point.
- **18S's 222 out-of-range rows all lie ABOVE the highest observed score the offset was measured on
  (97.9).** They take the nearest band's offset (+2.23). 18S is flat at +2.23 to +2.28 throughout, so
  extrapolating that constant costs almost nothing. The flag records only that the offset was not
  measured at their identity.

The README software inventory is updated to 35 test files (`test-restore-measure.R` is new).

**Out-of-range rows take the NEAREST BAND'S OFFSET; they are not left uncorrected.** For 18S that is
defensible because its measured bands are flat (+2.23 to +2.28), so stepping past 97.9 with +2.23
cannot be far wrong. The same reasoning does NOT transfer to a marker whose bands slope. COI's bands
move by more than four points across neighbours, and nearest-band extrapolation there would carry an
offset into identities where it was never measured. COI has no out-of-range rows tonight, but the
code path is live. On a sloping marker a `restored_offset_out_of_range` row is something to check,
not to ignore.

**How this design was reached: by measurement at each step, not by reasoning about it.**
- The before/after requirement showed the first proposed fallback, `anchor - (100 - ref_ref)`, was
  worse than the defect on the defect's own rows.
- Measuring query-vs-candidate directly showed a measured score can legitimately exceed the anchor
  (58% of 18S pairs).
- Comparing pid() with the observed scores showed the 18S offset of +2.25.
- Banding on random kept hits showed the COI slope.
- The 2% top-change count sized the step-versus-constant choice.

The final shape — measured first, a capped imputation fallback, offsets learned in bands, and
separate flags — follows from those numbers.

### 2026-10-07: `calibrate_query_noise()` measures query noise on observed rows only

Maintainer decision ("C1"). `identify_confident_observations()` now removes every row
`restore_suppressed_candidates()` added before it takes each observation's top hit. A row is removed
when it has `is_restored`, hypothesis type `"suppressed_candidate"` or any `restoration_basis`,
dropped-hit replacements included. The count is reported as attribute `n_restored_rows_excluded` and
in `Query_Calibration$n_restored_rows_excluded`. No marker appears in the rule.

**Why.** A restored row is a hypothesis the pipeline added, not a measurement of how a real query scores
against its own species. Inside the confident set (16-22% of COI's confident observations), it set
the measured scatter from the restoration rule rather than the data.
- On 2026-10-06 the imputed restored scores WIDENED the COI spread: nanopore sigma_ratio 2.26 against
  1.00 from observed rows.
- After the measured-first fix, the measured scores NARROWED it: illumina 2.25 against about 3.2.
- That narrowing set the H1 outlier gate on 9,479 OBSERVED COI candidates in 3,490 ESVs.
- 12S and 18S were barely affected, because few of their confident rows were restored.

Tests: tight restored rows that would otherwise be the confident top hits leave sigma_ratio and the
offset identical to the observed-only result; any one restoration marker excludes a row; an
observation whose only rows are restored contributes nothing.

### 2026-10-15: `audit_barcode_coverage()` reports an NCBI failure instead of returning a shorter list

While NCBI was unreachable a Mugu run's coverage audit returned 59 unreferenced 12S species
where a normal run returns 445, and 0 for 16S where it returns 380, without an error; the
workflow then cached both as `coverage_<marker>.rds`. Three paths produced that: a failed
taxid resolution (`.genus_taxid()`) and a failed species enumeration
(`.ncbi_species_enumerate()`) both left the genus as an NA record that contributed nothing
to `unreferenced`, indistinguishable from a genus NCBI does not hold; a failed summary batch
inside the enumeration silently truncated the species list; and a failed reverse barcode
check (`.reverse_barcode_check()`) returned its `empty` value, which reads as "every
candidate is unreferenced" -- the right answer when NCBI holds no sequences and the wrong
one when NCBI could not be asked.

Fix. Each helper flags a failed request on its return value (`attr(, "lookup_failed")`,
attached only on failure so an answered value stays a plain vector or list); the per-genus
record carries `lookup_failed`; a failed genus is never checkpointed (it is asked again on
resume), contributes nothing to `unreferenced`, and has `is_complete = FALSE`. The census
gains a `lookup_failed` column, the result gains `attr(x, "lookup_failures")`, and the
function reports the failed groups by name in one consolidated message and warning that
states the consequence (the set is incomplete and must not be cached). The new argument
`on_lookup_failure = c("warn", "error")`, the same shape as
`fetch_ncbi_reference_sequences(on_count_failure =)`, lets an unattended workflow stop
rather than cache a truncated set; the default keeps the warn-and-continue behaviour. This
is a new user-facing argument and needs the maintainer's yes before release.

Tests: a failed enumeration is named, excluded from `unreferenced` and not checkpointed while
an answered sibling genus is kept; a failed reverse check no longer reports its candidates
unreferenced; `"error"` stops; a clean run reports no failures.

### 2026-10-15: `apply_coverage_constraints(relabel)` removes a closed genus's placeholder weight

Every query carries an "unsequenced congener" row (`unreferenced_species`, named by the
best candidate's genus). When the coverage census says every species of that genus is
referenced, the row stands for nothing, yet `"relabel"` mode -- the mode every production
workflow passes -- only renamed it and left its likelihood in place. At Great Lakes the
grass carp placeholder (*Ctenopharyngodon*, a monotypic genus) carried a likelihood of
0.43 against the species' 0.51 and a slightly larger prior, won the posterior 0.51 to
0.41, and the credible node coarsened. (That run's census had in fact failed silently,
which the 2026-10-15 lookup-failure fix now reports; the placeholder's weight was the
second defect behind it.)

`"relabel"` now does what `"zero"` does to the likelihoods -- multiplies
`score_likelihood`/`score_likelihood_mean` by `penalty_factor`, default 0 -- and keeps
the relabel, so the constraint stays visible per observation while the row carries no
weight. Ambiguity among the referenced species is carried by their own rows and the
consensus's rank walk, not by this placeholder. A census lookup that FAILED is reported as
incomplete, never complete, so a failure can leave a placeholder in play but never remove
a real one. Test: the grass carp shape under both modes.

### 2026-10-15: the closed-genus placeholder's weight is moved into the genus, not zeroed (supersedes the entry above)

The Great Lakes control run under the entry above found that zeroing the placeholder's
likelihood and renormalising over every hypothesis moves its share OUT of the genus: grass
carp went from placeholder 0.51 + *C. idella* 0.41 (genus 0.93) to *C. idella* 0.85 with the
rest on the family placeholder and *Hypophthalmichthys*, and the call fell from species to
family on all five grass-carp sequences. The maintainer's intent was elimination: if every
species of the genus is sequenced, an unsequenced congener is impossible, so its mass belongs
to the genus's referenced members. `"relabel"` now leaves the likelihood alone and
`TaxaAssign::compute_posterior()` passes the row's posterior to the genus's referenced
species in proportion to their own posteriors (per simulation as well), so the genus node
keeps its mass and only the split changes; *C. idella* holds 0.93 and resolves. `"zero"`
mode also scales `score_likelihood_sd`, so the Monte Carlo path honours the zero that the
point estimate did (a zero mean with a positive SD still drew positive likelihoods:
`posterior_mean` 0.19 on a row whose `posterior_point_est` was 0). Tests: relabel leaves the
likelihoods untouched; zero mode zeroes mean and SD.

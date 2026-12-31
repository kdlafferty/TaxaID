# TaxaLikely 1.0.0

* First public release.
* Trains a hierarchical Bayesian model on reference-against-reference match
  scores -- DNA percent identity, image similarity, acoustic scores -- and
  uses it to convert per-observation scores into likelihoods.
* Produces score_likelihood, score_likelihood_mean and score_likelihood_sd
  across candidate taxa for each observation, the columns TaxaAssign requires.
* Builds and audits reference databases: fetches reference sequences, removes
  cross-lineage (homonym) contamination from them, and reports taxonomic
  completeness against the taxa a study could plausibly encounter.
* Expands the candidate set to taxa that have no reference of their own, so a
  species absent from the database can still be considered.
* `evaluate_likelihoods()` evaluates the species (H1) density's score term at
  `min(score, mean)` by default (`h1_clamp = TRUE`), so a match better than a
  species' trained mean is never scored lower than one at the mean. This
  matters for a species trained on one divergent reference pair, where the
  unclamped density could rank a 100% match below a much weaker match to a
  congener. `h1_clamp = FALSE` gives the unclamped density.
* `train_likelihood_model()` attaches a reference-consistency table,
  `attr(model, "reference_consistency")`, built from the library's own pairs
  with TaxaMatch's reference-screen functions plus one stated rule for species
  with two references. By default (`exclude_reference_suspects = TRUE`) the
  model is fitted without the references the table marks suspect; they stay
  candidates at evaluation. `exclude_reference_suspects = FALSE` makes the
  table a report only and fits on every reference. Exclusion is the default
  because most users will not screen references separately, and on held-out
  leave-species-out and leave-genus-out folds on two fish 12S libraries no
  cell's mean log score (the log posterior of the true identity) is more than
  0.01 below fitting on everything. TaxaLikely imports TaxaMatch.
* `restore_suppressed_candidates(registry = )` (off by default): with a frozen
  taxon registry, a reference congener whose identifier equals a candidate's is
  not restored as a second candidate, and `candidate_species_filter` matches a
  reference species under any registered name.
* Every `registry =` argument refuses a registry edited after
  `freeze_taxon_registry()`, as `attach_taxon_ids()` does, through the shared
  check `TaxaTools::registry_ids_for_names()` (error class
  `taxon_registry_invalid`).
* `evaluate_likelihoods()` returns `ring_member_clades`. When the candidates
  tied with an observation's ring anchor (the top transformed score, within
  1e-9, with a real hit preferred over a restored row) hold two or more values at an outer
  ring's rank, that ring is named at their lowest common rank, searching the
  match table's coarser lineage columns too and requiring every tied candidate
  to hold the common value, and `ring_member_clades` lists their values at the
  ring's own rank, separated by `|`; `ring_lca_status` is `"lca"`. When no
  rank among the available lineage columns is common to them, the ring keeps
  the anchor's label, `ring_lca_status` is `"anchor_fallback"`, the members are
  still listed, and `evaluate_likelihoods()` reports the count in a message.
  Both columns are `NA` on every other row. The ring's likelihood is unchanged:
  it is still evaluated at the anchor the tie-break picks, which shares the
  tied candidates' score.

## Changes since the first 1.0.0 build (19 November 2026)

* Measured confusion profiles for image and sound classifiers are on by
  default, through two "auto" defaults; no argument moved.
  `train_likelihood_model(expected_confusion = )` gains `"auto"` as its first
  choice and default: `"phylogeny_or_profile"` for a table marked
  `attr(, "evidence_type") = "classifier"` (from
  `classifier_validation_to_raw_df()`), `"phylogeny"` otherwise.
  `evaluate_likelihoods(confusion_profile = )` now defaults to `NULL`, auto:
  `TRUE` when the model is a classifier model whose `Confusion_Lookup` has a
  usable row, else `FALSE`. Each prints one message naming its choice, for
  classifier tables and models only. Sequence libraries and models carry no
  classifier mark, so their results and messages are those of the explicit
  `"phylogeny"` and `FALSE`, byte for byte. The explicit values keep their
  meaning: `confusion_profile = TRUE` still stops on a sequence model, and
  `"phylogeny_or_profile"` still stops on a table not marked as a classifier
  table.

* New `classifier_validation_to_raw_df()`: turns an image or sound
  classifier's scores on a labelled validation set into training pairs for
  `train_likelihood_model()`, marked `attr(, "evidence_type") = "classifier"`
  (an empty table gives 0 rows). Under `expected_confusion =
  "phylogeny_or_profile"` the reference-consistency screen reads independence
  from the table's own `independence_group` column and treats a label a
  species' items regularly score as as its measured confusion profile
  (`Confusion_Lookup`), not as a mislabel. `evaluate_likelihoods(confusion_profile
  = TRUE)` then adds one row per lookup species whose partner label is a
  candidate (`evidence_source`, `confusion_partner` columns).
* New `add_mimic_candidates()`: given a confusion-pairs table
  (`TaxaMatch::as_confusion_pairs()` schema: the user's own pairs, reviewed
  pairs, or a model's measured lookup), each observation holding taxon A as a
  candidate, and not its listed partner B, gets one restored row for B.
* `unreferenced_candidates()` gains `rings` (`"auto"` default, `"per_clade"`,
  `"anchor"`, `"all_ranks"`) and `reference_species` (both last). `"auto"` is
  `"all_ranks"` (a ring at every coarser rank, so a plausible unreferenced
  species with no relative among the candidates is still reachable) when
  `reference_species` is given and `"anchor"` (the 1.0 rows) when it is not
  (see the 30 December 2026 entry below); `"per_clade"` gives one genus and
  one family ring per candidate clade. Every row
  carries `rings_mode`, and `attr(, "referenced_names")` holds the label set.
  `assign_scores()` values the coarser rings from their own clade.
  `expand_unreferenced_hypotheses()` lists the species no ring reaches in
  `attr(, "unreferenced_unreachable")`.
* `classifier_validation_to_raw_df()`, `evaluate_likelihoods()` and
  `add_mimic_candidates()` gain `name_groups` as their last argument (default
  `NULL`, output unchanged): given `TaxaTools::taxaid_name_links()` groups,
  their label joins compare `TaxaTools::taxaid_name_label()` labels, so a
  name held under a synonym still meets its partner.

* `assign_scores()` gains `unreferenced_evidence` (default `"median"`, which
  is unchanged). On the `"probability"` and `"similarity_softmax"` paths an
  unreferenced species or genus gets the median likelihood ratio of its listed
  relatives, so evidence could at most tie it with a listed taxon, and the
  classifier's absolute confidence was discarded. `"residual"`
  (`score_type = "probability"` only) keeps the listed taxa's raw scores and
  gives every unreferenced row the classifier's mass on unlisted taxa,
  `1 - sum(p)`, so a low-confidence image or recording backs off to a coarser
  call. It assumes softmax shares over one full label set, which the user
  asserts: the function rejects scores above 1 or summing above 1, but not
  per-class scores (such as BirdNET's, which are not a softmax over one label
  set) that sum below 1; those must use `"median"`.

* New `reference_fetch_scope()`: the taxa a reference fetch covers.
  `scope = "hits"` (default) is the genera or families the matches hit, the
  list the workflow template has always fetched. `scope = "pool"` adds the
  genus or family of every species in a prior table, placed by a lineage
  table, so a species the prior expects is referenced even when no read
  matched its genus or family. `in_stratum_only = TRUE` keeps only
  `kernel_estimated` prior rows. At genus rank a binomial whose lineage gives
  no genus takes the first word of its name; families are never inferred. The
  result carries `attr(, "report")`.
* `trim_to_amplicon()` now cuts references with TaxaMatch's primer matcher,
  the one `TaxaMatch::trim_query_to_amplicon()` uses for queries, instead of
  its own copy, so references and queries are cut by one rule. The matcher
  counts only primer hits that lie wholly inside the sequence. With
  `max.mismatch > 0`, `Biostrings::matchPattern()` also reports partial
  sites that overhang a sequence end; such a hit could previously be taken
  as the primer site, stopping the trim or masking a full site further
  along. Affected: records that begin or end inside a primer site; they now
  get a note instead of a stop, and a full site further along is used.
* `match_reference_region()` prefers in-bounds primer hits when it anchors a
  record by one primer site. A partial site overhanging a record end is used
  only when it is the only hit; it no longer wins over a full site further
  along. Affected: records with a partial primer at an end, whose placed
  region can move.
* The primer-exclusive `amplicon_range` fix in TaxaTools changes the span
  `trim_to_amplicon()` accepts when `min_seq_len`/`max_seq_len` are not
  given; see TaxaTools' NEWS.
* `evaluate_likelihoods(confusion_profile = TRUE)` (or its auto choice for a classifier model): an added mimic row now
  carries a lineage. Its rank columns are the mimic's own row anywhere in the call (`likelihoods`, then `match_df`);
  otherwise its genus is the binomial's first word and its coarser ranks are its partner's when the two share that genus.
  When they do not, the ranks above genus stay `NA` and the rows are counted in a message (fill them with
  `TaxaTools::fill_higher_ranks()`). This is the rule `add_mimic_candidates()` uses. Before, every rank column of an
  added row was `NA`, so the mimic belonged to no family or coarser node while its weight was counted in every node's
  total, and a family call could be lost. Sequence models are unaffected. No extra cost.
* `unreferenced_candidates(rings = "auto")` (the default) chooses the rings from one fact, whether you give
  `reference_species` (Kevin Lafferty, 30 Dec 2026). In plain words: when a classifier label may be a species that is not
  in your reference set, TaxaID adds "unreferenced" hypotheses: another species of the same genus, of the same family,
  and so on up. By default it adds the rings next to the best label (`"anchor"`, one genus ring and one family ring per
  observation: the rows TaxaID gave before 30 Dec 2026, so an existing image, acoustic or no-score call without
  `reference_species` gives exactly the output it gave before). If you give `reference_species` (the species your
  classifier or reference actually covers), it adds rings at every rank (`"all_ranks"`), because it can then tell which
  relatives are missing. You can set `rings = "all_ranks"`, `"anchor"` or `"per_clade"` explicitly. A message says which
  mode was chosen and why; an explicit value that differs from the auto choice is used, with a line naming that choice.
  Inputs: `reference_species` only. Cost: `"all_ranks"` adds at most one row per observation per clade per rank.
  `TaxaAssign::generate_report()`'s methods sentence for `"all_ranks"` no longer says the label set was unavailable.

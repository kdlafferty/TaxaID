# TaxaLikely: Statistical Background

## From Match Scores to Likelihoods -- A Generative Bayesian Framework for Open-Set Taxonomic Recognition

*This document provides the statistical rationale behind TaxaLikely. It is
intended as a manuscript-ready methods reference for the TaxaID ecosystem.*

---

## 1. Problem Statement

Traditional DNA barcoding (Hebert et al. 2003) is in practice most often applied
through "top hit" approaches such as BLAST (Altschul et al. 1990), which assign
taxonomy based strictly on the highest percentage match. This approach fails in the context of **open-set recognition** (Scheirer
et al. 2013) -- the scenario where the true species or genus of the query
sequence is absent from the reference database.

For example, a 91% match to *Luciogobius* could imply a poor-quality sequence of
a known species, a novel species within *Luciogobius*, or a novel genus entirely.
Distinguishing these scenarios requires a probabilistic framework that evaluates
not just the magnitude of the match, but the distribution of matches expected at
each taxonomic rank.

Previous work has addressed the open-set problem by placing prior probabilities
over both known and unknown taxa: PROTAX spreads probability across a taxonomy
tree that includes unnamed branches, so that a query need not be forced onto a
described species (Somervuo et al. 2016), and BayesANT uses species-sampling-model
priors that allow unobserved taxa to be discovered at each rank (Zito et al.
2023). Applied metabarcoding pipelines have adopted PROTAX for exactly this
property, because it can account for incomplete reference databases (Axtner et
al. 2019). TaxaLikely extends
this approach by explicitly separating the likelihood estimation from the prior,
training a generative model on reference-vs-reference pairwise distances
(`build_sequence_matrix()` + `train_likelihood_model()`) and then applying that
model to convert per-query match scores into calibrated likelihoods
(`evaluate_likelihoods()`). Priors are estimated independently by TaxaExpect.

---

## 2. Statistical Framework: Generative vs. Discriminative

While discriminative models (e.g., logistic regression, random forests) quantify
the boundary between classes (Ng & Jordan 2001), they inherently incorporate the
class imbalance of the training data as an implicit prior. This biases assignments toward species
that are commonly represented in the reference library, rather than species that
are ecologically plausible at the sample location.

To separate the likelihood from the prior -- allowing flexible, user-defined priors
based on geographic or ecological knowledge -- the TaxaID ecosystem employs a
**generative Bayesian framework**.

The posterior probability that hypothesis *H_i* is correct given data *D* is:

    P(H_i | D) = [ P(D | H_i) * P(H_i) ] / sum_j[ P(D | H_j) * P(H_j) ]

The pipeline decomposes this into three independent stages:

| Stage | Package | Responsibility |
|-------|---------|---------------|
| **Likelihood** P(D \| H) | **TaxaLikely** | Learn class-conditional score distributions from reference data |
| **Prior** P(H) | **TaxaExpect** | Estimate each taxon's expected share of detections at the site (theta) from geographic, habitat, and ecological data; not an occupancy probability |
| **Posterior** P(H \| D) | **TaxaAssign** | Combine likelihood and prior via Bayes' theorem; compute posteriors with Monte Carlo uncertainty |

This separation means the same likelihood model can be reused across sites with
different priors, and priors can be updated independently as new ecological
information becomes available.

---

## 3. Feature Engineering

To calculate the likelihood P(D | H), TaxaLikely uses two features derived from
the pairwise distance matrix: the **transformed match score** (absolute fit) and
the **gap to the best alternative** (relative uniqueness). Together, the joint
distribution of these features defines the statistical fingerprint of an
identification.

### 3A. The Transformed Match Score (Logit)

Raw percentage matches (*p*, ranging from 0 to 1) are ill-suited for Gaussian
density estimation because they are bounded and asymptotic. A 1% difference at
99% is biologically far more significant than a 1% difference at 50%.

TaxaLikely applies a logit transformation to map the bounded score to an
unbounded domain:

    S = ln(p / (1 - p))

This is implemented in `.normalize_scores()`, which auto-detects the input scale
(0--1 or 0--100) and clips values at `logit_epsilon` to prevent infinite logits.
`score_transform = "logit"` selects this scale.

### 3A-i. Transform choice and the genus-tightness problem

The logit transform is not the only defensible choice, and for one specific
purpose -- comparing how *variable* different genera's congeneric matches are -- 
it is demonstrably the wrong one. This subsection derives why, and documents
the alternative (`score_transform = "sqrt_mismatch"`) that corrects it.

**The intuition being tested.** A genus whose species are hard to distinguish
morphologically or genetically (a "tight" genus -- congeners routinely match a
query almost as well as the true species does) should show *low, consistent*
divergence among its unreferenced relatives' scores: most congener comparisons
land close to one typical value. A genus whose species are easy to
distinguish (a "loose" genus) should show *higher* divergence: congener scores
scatter more widely around whatever their typical value is, because being
"easy to tell apart" means individual congener pairs differ substantially in
how much they resemble one another. On the raw match-proportion scale, this
predicts a **negative correlation between mean congeneric similarity and its
variance** -- tight genera cluster at high, low-variance similarity; loose
genera sit lower, with more scatter.

**Confirming the raw-scale prediction.** Across 87 real congener genus-pairs
in the 12S reference database (`n_pairs >= 5`), mean congeneric match
proportion and its variance are indeed negatively correlated (Pearson
r = -0.55, Spearman r = -0.65), robust to the `n_pairs` threshold chosen (5,
10, 15, 20) and to controlling for `n_pairs` directly in a regression (ruling
out "more data means both a more precise mean and a smaller estimated
variance" as the sole explanation).

**The reversal under logit.** The identical genus-pairs, transformed to the
logit scale before computing mean and variance, show the OPPOSITE sign
(Pearson r = +0.465, Spearman r = +0.577) -- the model's own working scale
gets the qualitative direction backwards. Confirmed directly at the
observation level: two real
congener genera matched at the same real 99.4% identity, one genuinely tight
(*Sardinops*, 5 known congener pairs, mean raw similarity 99.9%, raw variance
~1.3e-6) and one genuinely loose (*Symphurus*, mean raw similarity 90.5%,
meaningfully larger raw variance) -- under logit, the loose genus (*Symphurus*)
received a HIGHER H2/H1 likelihood ratio (2.79) than the tight genus
(*Sardinops*, 2.80, statistically indistinguishable from the loose case) -- 
exactly backwards from both the stated intuition and the raw-scale evidence.

**Why: a derivative argument.** A transform `f` stretches a small raw
difference `dp` into a transformed difference `f'(p) * dp` (the delta method).
Near `p = 1`, where essentially all real barcode matches concentrate, the
logit's derivative

    f'(p) = 1 / (p (1-p))

diverges as `(1-p)^-1` -- a genuinely tiny, tight-genus-scale raw imprecision
near the ceiling gets mechanically stretched into a large logit-scale number,
inflating apparent variance exactly where the raw data is most tightly
clustered. This is a property of the transform, not of the data: any transform
whose derivative diverges quickly as `p -> 1` will tend to manufacture
apparent variance out of real precision at the ceiling.

**Comparing candidate transforms by their `p -> 1` divergence rate**
(checked, not assumed, against the same 87-genus dataset before choosing a
replacement):

| Transform | `f(p)` | `f'(p)` near `p = 1` (`epsilon = 1-p -> 0`) | Observed sign (Pearson r) |
|---|---|---|---|
| Probit | `Phi^-1(p)` | `~ exp(z^2/2)`, faster than any power of `epsilon` (Gaussian tail) | worst -- diverges fastest of all |
| Logit | `ln(p/(1-p))` | `~ epsilon^-1` | +0.465 (wrong sign) |
| Complementary log-log | `ln(-ln(1-p))` | `~ [epsilon * ln(1/epsilon)]^-1` | +0.212 (flattest in absolute terms, still wrong sign) |
| Arcsine-square-root (Fisher) | `2 asin(sqrt(p))` | `~ epsilon^-1/2` | -0.253 (correct sign) |
| `sqrt_mismatch` (Anscombe) | `-sqrt(1-p)` | `~ epsilon^-1/2` | -0.235 (correct sign, essentially identical to arcsine) |

Only the two transforms whose derivative diverges at the slower `epsilon^-1/2`
rate -- arcsine and `sqrt_mismatch` -- recover the correct sign. This is not a
coincidence of curve-fitting: both transforms are classical variance
stabilizers derived from *different* starting assumptions about the data
(arcsine for a binomial proportion directly; `sqrt_mismatch` from treating the
*mismatch* `1-p` as a rare-event count, the regime real high-identity barcode
data actually lives in, for which square-root is the classical Anscombe
1948 stabilizer) that happen to share the same asymptotic behavior exactly
where it matters. Two independent derivations converging on the same
empirical correction is stronger evidence this is a real effect than either
transform's performance alone would be.

`sqrt_mismatch` was chosen over arcsine for implementation simplicity -- no
trigonometric function, and a simpler statement of the mechanism ("the
divergence is a rare-event count, so use the standard count-based
stabilizer") -- given the two are empirically equivalent on this data.

**Implementation.** `train_likelihood_model(score_transform = "sqrt_mismatch")`
moves H1's own fitting onto this scale as well as H2/H3's, not just the
generic unreferenced-relative hypotheses. This is necessary, not a
convenience: H1 and H2/H3 are compared via density *ratios* evaluated at one
shared observed point, and mixing transforms across hypotheses would require
an explicit change-of-variables (Jacobian) correction that is not built -- 
comparing a `sqrt_mismatch`-scale H2/H3 density against a logit-scale H1
density at "the same" point is not a valid likelihood ratio without one.
`model_params$Score_Transform` records which scale a given trained model uses;
`evaluate_likelihoods()` reads it automatically. `score_transform =
"sqrt_mismatch"` is the default and `"logit"` remains available. The default
is validated directly against real congener data via the actual package
functions (not just the aggregate correlation above): the *Sardinops*/*Symphurus* case reproduces the correct,
well-separated direction under `sqrt_mismatch` (H2/H1 = 1.68 for the tight
genus, competitive as expected; 0.65 for the loose genus, H1 clearly winning
as expected) where logit could not distinguish the two cases at all.

**Scope of this finding.** It concerns only the *shape* of the score axis, not
the surrounding machinery -- Empirical Bayes shrinkage (Section 5), the gap
feature (Section 3B), and the bivariate-normal likelihood (Section 6) are all
unchanged in form, just evaluated on a different scale. `H3`'s own sigma
remains pooled rather than genus-specific either way (see Section 4) -- that
limitation is independent of transform choice. Whether `sqrt_mismatch`'s
correction generalizes beyond DNA barcode congener data (e.g. to image or
acoustic similarity scores, which are not literally "percent aligned bases")
has not been tested.

### 3B. The Gap to Best Alternative

To simultaneously assess confidence (for top hits) and rank (for lower hits),
TaxaLikely computes the gap relative to the best competing hypothesis. This
calculation is performed on the logit-transformed scores, ensuring that a 1%
difference at the high end (99.9% vs. 98.9%) produces a larger statistical gap
than the same arithmetic difference at the low end (50% vs. 49%).

    Gap = S(candidate) - S(best alternative)

Interpretation:

- **Positive gap:** The candidate is the top hit. A large positive gap implies a
  confident identification; a small positive gap implies ambiguity (open-set
  territory).
- **Negative gap:** The candidate is ranked below another taxon. The magnitude
  measures how inferior this candidate is compared to the leader.
- **Gap near zero:** Multiple candidates are nearly tied -- characteristic of
  unreferenced species whose true identity is absent from the reference.

The gap is capped at `max_gap_ceiling` (default 5.0 logit units) to prevent
extreme outliers from dominating the training distribution. Gap computation is
implemented in `.prep_training_data()` for training and in
`.evaluate_one_query()` for inference.

**Which pairs may define the "best alternative" at training time.** At
inference the best alternative is the best-scoring *other* candidate the
matching step returned, and every such candidate covers at least the match
step's coverage floor (`TaxaMatch::blast_sequences(min_query_coverage = 80)`
by default). The reference-vs-reference matrix contains no such floor: a
pairwise alignment between a short deposit and an unrelated sequence can be
100% identical over a few percent of the sequence, and on real 12S data
(2,750 references) such a pair was the best foreign match for 86% of
references (median coverage 4.6%), so 89% of references trained with a gap at
or below zero and the model learned that the true species is normally beaten
by a foreign one -- a gap no query can produce. `train_likelihood_model()`
therefore applies the same floor (`min_pair_coverage`, default 0.8) to *pair
selection*: only a pair at or above it may define a reference's best foreign,
best congener (Section 4, H2) or best conspecific match. This is
train/inference distribution matching for one feature, not a data-quality
filter: no pair is removed and no species is dropped (a reference with no
conspecific pair above the floor falls back to its best one; one with no
foreign pair above it is treated as having no foreign comparison, exactly as a
reference with no foreign pair at all). `evaluate_likelihoods()` reads the
floor the match object was built under and warns if it is lower than the
model's. Validated on the real GreatLakes 12S workflow against the independent
Lamar species list, an out-of-sample check: species co-detections 593 to 798,
precision 0.805 to 0.818, 29 to 41 of 61 species recovered, none lost.

---

## 4. The Three Hypotheses

For any query sequence, TaxaLikely evaluates three classes of hypothesis:

### H1: Known Species (`specific_candidate`)

The sequence belongs to a species present in the reference database.

- **Training profile:** Derived from within-species pairwise matches (sequence X
  matched against other sequences of the same species). Computed by
  `.prep_training_data()`.
- **Expected fingerprint:** High match score, large positive gap.
- **Per-species parameters:** Species-specific mean and variance, shrunk toward
  the global mean via Empirical Bayes (see Section 5).

### H2: Unreferenced Species (`unreferenced_species`)

The sequence belongs to a species absent from the reference database, within a
genus that *is* represented. This is the "sister species" scenario -- the query
matches its closest relative but not itself.

- **Training profile:** Derived from the best cross-species match within the same
  genus. TaxaLikely parameterizes this as the H1 distribution shifted left by
  `H2$delta` logit units (typically ~3.0, estimated from observed foreign-match
  scores in the training data).
- **Expected fingerprint:** Moderate match score (~90--95%), gap near zero
  (multiple congeners match similarly).

### H3: Unreferenced Genus (`unreferenced_genus`)

The sequence belongs to a genus absent from the reference database, within a
family that *is* represented. The query's best match is to a different genus
entirely.

- **Training profile:** H1 mean shifted further left by `H3$delta` (= `H2$delta`
  + 2.0 logit units -- one additional taxonomic rank step).
- **Expected fingerprint:** Lower match score (typically <90%), small gap.

Both H2 and H3 are evaluated at the best-scoring candidate's position in the
(score, gap) space. This means the model asks: "Given the best match we see,
how likely is it that the true taxon is actually absent?" These generic H2/H3
rows can later be expanded into named unreferenced species by
`TaxaLikely::expand_unreferenced_hypotheses()` using taxonomic plausibility
information.

### A load-bearing assumption, and where it breaks down

The entire H2/H3 construction -- using a referenced congener's match profile to
stand in for an unreferenced relative's -- rests on one assumption:
**related taxa are more similar in the evidence trait used for matching than
unrelated taxa are.** For DNA sequence identity this is close to true by
construction, since sequence divergence *is* the recorded output of the
evolutionary process being modelled (marker-specific homoplasy aside). For
image and acoustic evidence the assumption is considerably weaker: visual and
acoustic phenotypes are shaped by ecological pressures -- predator-avoidance
mimicry, environmental convergence in call structure -- that can run
orthogonal to phylogeny. A Batesian mimic or an acoustically convergent
species produces evidence indistinguishable, to the classifier, from a
genuine confusable congener, yet H2/H3 have no way to represent "resembles
candidate X, but is not related to X" -- they only ever anchor on the
best-scoring candidate's own genus. This is not a parameter that can be
tuned away: it is a structural limitation of borrowing evidence across a
taxonomic relationship that the evidence itself may not track. Species with
known or suspected unreferenced mimicry/convergence complexes are exactly the
priority candidates for direct reference-database expansion (sequencing,
voucher photographs, reference recordings), since no statistical correction
substitutes for reference data on the mimic itself.

A narrower, second problem affects H2 even for sequence data, where the
assumption largely does hold: `H2$delta` (the logit-scale shift applied to
every genus) is a single value pooled across every genus in the training set,
so a genus with unusually tight congeneric divergence (a cryptic species
complex, where the real divergence is much smaller than the pooled average)
gets the same shift as a genus with unusually loose divergence -- and the
pooled constant will *overstate* confidence in the known-species hypothesis
exactly where a taxonomist most needs the model to hedge. Where the reference
database has at least one true congener pair for a genus, `H2_Lookup`
(`train_likelihood_model()`) now estimates a genus-specific delta from that
pair and shrinks it toward the pooled value by the same Empirical Bayes form
used for per-species means (Section 5), rather than always falling back to
the pooled constant; `evaluate_likelihoods()` marks which delta a given H2/H3
row actually used (`h2_delta_source`: `"genus_specific"` or
`"global_fallback"`) so a `"global_fallback"` row -- including every genus
with only one referenced species, where no local divergence estimate is
possible at all -- can be treated with appropriate caution. This addresses
only the *magnitude* of the shift for the correct genus; it does nothing for
the mimicry/convergence case above, where the true relative may not even be
the best-scoring candidate's genus.

Two further corrections to the H2/H3 construction, motivated by the same
"tight vs. loose genus" intuition and validated together with the transform
choice in Section 3A-i:

- **Mean anchor.** H2/H3's mean was originally `H1_Global_Mu - delta` -- the
  *population-wide* H1 mean, shifted -- discarding any information about
  whether the specific best-matching referenced species itself sits above or
  below that population average. It is now `used_mu1 - delta`, the anchor
  candidate's own resolved species mean (falling back to the global mean only
  when no species-specific estimate exists, exactly as before). A species
  whose own trained mean sits notably above or below the population average
  now passes that signal on to its unreferenced relatives, rather than losing
  it to averaging.
- **Genus-specific variance.** `H2$sigma` was a single pooled value, just
  like the pre-fix `H2$delta` above. `H2_Lookup` (`train_likelihood_model()`)
  now also carries `var_shrunk`, a genus-specific congener-score variance,
  shrunk toward a properly-sourced pooled default (congener-only comparisons,
  not the broader cross-any-genus population `H2$delta`'s default previously,
  and still, mistakenly, drew on) via the same `w = n/(n+prior_weight)` form.
  This directly operationalizes the tight/loose intuition this section opened
  with: a genus with several observed congener pairs clustering tightly gets
  a correspondingly tight H2 variance, and one with scattered congener scores
  gets a wide one, rather than both sharing one population-average width.

Both corrections require the transform choice from Section 3A-i to be
meaningful -- variance estimated on a scale that gets the sign of
genus-tightness backwards cannot be trusted regardless of how well it is
subsequently shrunk.

---

## 5. Hierarchical Parameter Estimation

Many taxa are rare or sparsely sampled, making it difficult to estimate robust
means and covariances directly. TaxaLikely addresses this with two complementary
strategies:

### 5A. Empirical Bayes Shrinkage

Per-species parameters are shrunk toward the global mean using a James-Stein /
Empirical Bayes estimator (Efron & Morris 1973):

    mu_species = w * mu_observed + (1 - w) * mu_global

For the two *means* (score and gap) the weight is, by default
(`shrinkage = "empirical_bayes"`), the normal-normal empirical Bayes weight

    w_i = tau^2 / (tau^2 + sigma^2 / N_i)

where `sigma^2` is the global within-species variance of that dimension and
`tau^2`, the real between-species variance of the species means, is estimated
by method of moments from the species means themselves (`var(means) -
mean(sigma^2 / N)`, floored at zero; the perfect-match anchor pseudo-species of
Section 5C is excluded). When the species means spread no more than their own
sampling noise, `tau^2 = 0` and every species takes the global mean; when they
carry real structure, well-referenced species keep more of their own mean. The
weight is estimated separately for score and gap, because the two behave
differently in practice: on real 12S data the per-species score means carry no
signal beyond noise (`tau/sigma = 0.00`, every species at the global score
mean -- the same conclusion Section 11A reached from the query side), while the
gap means do (`tau/sigma = 0.50`, weights 0.34-0.72). A weighted average of two
finite means cannot leave the interval between them, so this cannot produce an
implausible value for a thinly referenced species. `shrinkage = "fixed"`
restores the original weight

    w = N_obs / (N_obs + prior_weight)

exactly, with `prior_weight` (default 10.0) as the equivalent pseudo-sample
size; the estimated `tau^2` values are reported in the model's `Stats`.

The per-species score *variance* is always shrunk by the fixed weight `w =
N_obs / (N_obs + prior_weight)`, applied directly to the variance itself (no
further transformation of `w`):

    var_species = w * var_observed + (1 - w) * var_global

`H1_Lookup$sigma_score` stores this quantity as a variance throughout the
package (used directly as a `dnorm(sd = sqrt(sigma_score))`/
`dmvnorm(sigma = ...)` covariance-diagonal entry downstream) -- it is not
itself a standard deviation. The same `w = n/(n+prior_weight)` form is reused
for `H2_Lookup`'s genus-specific delta and variance (Section 4) and, at
inference time, for the Monte Carlo uncertainty on the trained mean itself
(Section 8): `Var(mu_species) ~= w^2 * sigma^2/N_obs` -- the squared shrinkage
weight discounts the naive `sigma^2/N_obs` uncertainty-in-a-mean formula by
however much the estimate was already pulled toward the (better-known) global
mean, so a species with `N_obs = 2` does not appear falsely more uncertain
than its shrinkage-adjusted point estimate actually is.

### 5B. Optional lme4 Random Intercepts

When `use_hierarchy = TRUE`, `train_likelihood_model()` fits linear mixed-effects
models with random intercepts per taxonomic rank (genus, family, etc.) using
`lme4::lmer()`. This "borrows strength" from related groups, ensuring that a rare
species with only a single validation sequence shrinks toward its genus-level mean
rather than having a variance of zero. The lme4 fit is used to refine the global
intercept; if it fails (e.g., insufficient rank diversity), training falls back
gracefully to the simple global mean.

### 5C. Pseudo-Data Anchoring

When `anchor_perfect = TRUE` (the default), synthetic "perfect match"
observations are injected into the H1 training data before fitting the global
mean. This prevents the **perfection penalty** -- a pathology where a 100% match
receives a lower likelihood than the training mean (e.g., 98.5%) because the
Gaussian density peaks at the estimated mean.

Anchoring shifts the H1 mean toward the theoretical maximum and expands the
covariance, producing a monotonically increasing likelihood surface as match
quality approaches 100%. The number of anchor points is 10% of the H1 training
rows (minimum 5), and the anchor gap is set to the 95th percentile of observed
positive gaps.

---

## 6. Likelihood Calculation

To capture the interaction between score and gap (e.g., a small gap is more
tolerable if the score is extremely high), TaxaLikely models the joint
distribution using a **bivariate normal density**:

    L(H) = P(score, gap | mu_H, Sigma_H)

Where `mu_H` is the 2D mean vector and `Sigma_H` is the 2x2 covariance matrix
for hypothesis H. This is evaluated via `mvtnorm::dmvnorm()` (Genz & Bretz 2009)
inside `.evaluate_one_query()`.

For queries with only a **single candidate taxon** (no meaningful gap), TaxaLikely
automatically falls back to a 1D normal over score alone.

An optional Mahalanobis distance check (`alpha` parameter) rejects extreme
outliers before density evaluation, preventing numerically spurious likelihoods.

### Likelihood Normalization

Raw density values are normalized to likelihood ratios: each hypothesis's
density is divided by the maximum density across all hypotheses for that query.
The best hypothesis always has a likelihood ratio of 1.0; weaker hypotheses have
ratios less than 1.0. Candidates below `ratio_threshold` (default 0, which keeps every candidate) are
dropped -- TaxaAssign treats absent rows as likelihood = 0.

### Closed-World Assumption and Posterior Inflation

Any step that reduces the hypothesis set before posterior computation introduces
a **closed-world assumption**: the model implicitly treats the retained candidates
as an exhaustive partition of the possibility space. Because TaxaAssign normalizes
posteriors by summing likelihood × prior over retained hypotheses only, removing
low-scoring candidates from the denominator inflates the posteriors of all
remaining hypotheses relative to what a full-denominator calculation would yield.
The normalized posteriors still sum to 1.0, but that 1.0 now means "probability
of being correct, *given that the true taxon is among the retained candidates*"
 -- not "unconditional probability of being correct."

This is a general property of truncated hypothesis-space classifiers and is not
unique to TaxaLikely. The same inflation arises in BLAST top-hit approaches, RDP
Naive Bayes (Wang et al. 2007), and any classifier that filters before
normalization. It is worth noting explicitly because it means posterior values
near 1.0 should be interpreted with some caution: they indicate strong evidence
*among the evaluated hypotheses*, not necessarily strong evidence in an absolute
sense.

Two structural features of TaxaID partially mitigate this inflation:

1. **H2 and H3 catch-all hypotheses.** `evaluate_likelihoods()` always generates
   an unreferenced-species (H2) and unreferenced-genus (H3) row for each query.
   These act as a continuous "none of the above" probability sink -- when the
   observed (score, gap) pattern is more consistent with an absent taxon than with
   any referenced species, H2/H3 absorbs probability mass and suppresses the H1
   posteriors accordingly.

2. **Unreferenced-species expansion.** `TaxaLikely::expand_unreferenced_hypotheses()`
   and `TaxaLikely::unreferenced_candidates()` widen the denominator by adding
   placeholder rows for unreferenced congeners before posterior
   computation, further limiting the inflation from a short H1 list.

`ratio_threshold = 0` is the default: every candidate is retained, including
very weak ones, which maximizes denominator coverage at the cost of a larger
likelihood object. Raise it to drop the weakest specific candidates.

---

## 7. Multi-Candidate Evaluation

Rather than evaluating only the top hit, `evaluate_likelihoods()` evaluates **all
candidate taxa** for every query (`observation_id`):

- **For each known candidate:** The H1 likelihood is calculated using the
  candidate's species-specific parameters (with hierarchical fallback to genus,
  then global mean).
- **For unreferenced hypotheses:** The H2 and H3 likelihoods are calculated using
  the best available match's position in (score, gap) space and the shifted
  distributions.

These likelihoods are then passed to TaxaAssign, where they are combined with
candidate-specific priors (from TaxaExpect) to calculate final posterior
probabilities across the entire candidate set.

---

## 8. Monte Carlo Uncertainty

When `n_sims > 0`, `evaluate_likelihoods()` propagates uncertainty in the
**trained candidate mean itself** -- not the query's own observed score, which
is a fixed, already-known quantity for a given observation -- through the
model via Monte Carlo simulation. In each iteration:

1. Each candidate's trained mean is perturbed by drawing from a normal
   distribution centered on its point estimate, with standard deviation
   `sqrt(Var(mu))` from Section 5A's shrinkage-consistent formula
   (`Var(mu) ~= w^2 * sigma^2/N_obs` for H1; the analogous form using
   `n_pairs`, or `prior_weight` as a conservative stand-in for genera/species
   with no local congener data at all, for H2/H3 -- see below).
2. The query's real, fixed observed `(score, gap)` point is evaluated against
   each perturbed mean.
3. Likelihoods are recalculated and normalized.

The result, `score_likelihood_mean` and `score_likelihood_sd` across
simulations, measures **how confidently the candidate's own trained
parameters are known**, not how sensitive the result is to re-drawing the
query's score from the population's overall spread (an earlier version of
this mechanism did the latter -- a sensitivity-to-population-dispersion
question, not a confidence-in-the-estimate question, and one that never
touched per-candidate reference sample size at all). Because H2/H3 borrow a
shifted mean from a referenced relative rather than observing their own
species directly, they systematically receive a wider `score_likelihood_sd`
than a well-referenced H1 candidate, all else equal -- the intended behavior
this redesign was built to produce, since a borrowed estimate is genuinely
less certain than a directly observed one.

**A fallback that matters in practice.** For a candidate or genus with *no*
local reference/congener data at all (falling back entirely to the pooled
global mean or delta), the correct "N" for the `Var(mu) ~= w^2*sigma^2/N`
formula is `prior_weight` (this package's own "equivalent sample size of the
prior," already used identically for the shrinkage weight `w` itself) -- not
the true pooled training count, which can be in the thousands. Using the true
pooled count there would make a fallback candidate with *no* local evidence
look *more* confidently known than one with some, but imperfect, local
evidence -- exactly backwards. Confirmed on real 12S training data: a genus
with a single observed congener pair had an implied delta-SD of 3.09 logit
units, while naively using the true pooled foreign-match count (`n = 2294`)
for a fully-unreferenced genus's fallback delta gave an implied SD of only
0.065 -- roughly 47x too confident for a case with strictly less information.

---

## 9. Reference Quality Control

Mislabeled reference sequences can corrupt model training. Reference-quality
screening is not TaxaLikely's own concern (see 9A below); TaxaLikely's
pre-training quality check is coverage auditing (9B).

### 9A. Error Detection

Reference-quality screening lives entirely in TaxaMatch
(`corroborate_references_locally()` → `evaluate_reference_accessions()`),
applied by the caller to `reference_df`/`raw_df` *before* calling
`train_likelihood_model()`. TaxaLikely does not screen its own training
input.

### 9B. Coverage Auditing

Two functions assess whether the reference database is complete enough for
reliable inference:

- **`audit_barcode_coverage()`** -- For DNA barcoding: queries NCBI to identify
  described species within each genus that have no barcode sequence at all
  (unreferenced species that can never appear as a match candidate).
- **`audit_reference_coverage()`** -- For non-barcode applications: queries NCBI
  taxonomy to identify all described species and compares against the reference.

Coverage audit results feed into `apply_coverage_constraints()`, which suppresses
H2 (unreferenced species) hypotheses for genera that are fully sampled in the
reference.

---

## 10. Visualizing the Likelihood Landscape

The two-panel figure used in presentations shows the H1 and H2 probability
density surfaces in (score, gap) space, with labeled example points
illustrating how different match outcomes map onto the landscape. It is drawn
from a trained model's own `H1`/`H2` parameters, so it can be reproduced from
`train_likelihood_model()` output alone.

This visualization shows that taxonomy assignment is not a simple threshold on
match percentage -- it is a joint evaluation of how well the score matches the
expected distribution *and* how distinct the match is from competing
alternatives. A 95% match with a large gap (clear winner) is a more confident
H1 identification than a 98% match with a tiny gap (several species nearly
tied). Conversely, a moderate score with no gap is consistent with H2 -- the true
species is absent and the query is matching its closest relative in the
reference.

---

## 11. From match scores to likelihoods: the calibration problem

Automated identification tools return a *match score* -- BLAST percent identity for
sequence data, cosine or embedding similarity for images, or classifier confidence
for acoustic recordings. These scores are bounded, monotonically related to match
quality, and superficially probability-like, which invites the temptation to read
them directly as probabilities of correct identification. This temptation should be
resisted. As Wood & Kahl (2024) state for the BirdNET classifier, confidence scores
"are not probabilities". Knight et al. (2017) do not make that claim directly, but
they recommend that recognizer scores be assessed empirically against validated
detections rather than taken at face value. The same caution applies to BLAST percent identity: a score
of 98% is not a 98% probability that the query and reference are conspecific, and a
score of 100% is not certainty. A match score is an *unitless* quantity whose
relationship to identification accuracy must be learned, not assumed.

In a multi-hypothesis discrimination setting -- *which taxon produced this
observation?* -- the quantity we need is not a calibrated success probability but a
*likelihood*: the probability of observing the score we observed, given each
candidate taxon hypothesis $H$. Writing $s$ for the (transformed) score, the
likelihood is $L(H \mid s) = f_H(s)$, the value of the score density under $H$, and
posterior assignment follows from Bayes' rule,
$P(H \mid s) \propto f_H(s)\, \pi(H)$, with $\pi(H)$ the prior. Likelihoods require a
*generative* model of the score distribution under each hypothesis, which is exactly
what TaxaLikely estimates from reference data. This is also the structure underlying
model-based, decision-theoretic species assignment in the DNA-barcoding literature
(Abdo & Golding 2007), where assignment is driven by the probability of the data
under each candidate group rather than by a fixed similarity cutoff.

Our approach can be read as a generalization of the logistic-regression calibration
recommended by Wood & Kahl (2024). Their procedure regresses a binary
correct/incorrect outcome on the score to recover $P(\text{correct} \mid s)$; this is
a two-hypothesis, univariate calibration. TaxaLikely instead models the full bivariate
feature $(s, g)$ -- score together with the *gap* to the next-best competing match -- 
under multiple competing hypotheses, yielding per-hypothesis likelihoods rather than a
single success probability. The bivariate generative model and the logistic
calibration agree in the two-class, gap-free limit, but the generative form extends
naturally to the open, multi-taxon problem that eDNA and survey identification
present.

### 11A. Calibrating to the inference-time score scale

The generative model of Section 4 is estimated entirely from *reference-vs-reference*
comparisons: within- and between-species pairwise scores among curated database
sequences, produced here by a multiple-sequence alignment and a pairwise
distance (`build_sequence_matrix()`, DECIPHER). At inference, however, the query's
score is produced by a *different* process -- a pairwise BLAST search, or, for
externally supplied match tables, an undocumented laboratory bioinformatics pipeline.
The model's H1 location parameters are therefore learned on one score scale and
applied on another.

This matters because "percent identity" is not a single, well-defined quantity. It is
*operationally* defined: its value for a fixed pair of sequences depends on the
alignment method, the gap-handling convention, and -- critically -- the choice of
denominator, and these choices are usually left implicit (May 2004). Raghava & Barton
(2006) quantify the resulting spread directly, showing that the same sequences can
differ by several percentage points in reported identity across alignment approaches.
(Both studies concern protein alignments; the mechanism -- how gaps, terminal regions,
and the denominator enter the metric -- is general, and we observe the same phenomenon
between MSA-derived and pairwise-search-derived identity on DNA barcode markers.) A
model whose species-level means are anchored on one scoring process should therefore
not be assumed to be correctly located on another. In the language of Quiñonero-Candela
et al. (2009), the training and inference stages are subject to a *dataset shift*
induced by the change of scoring instrument.

We correct for this shift by *post-hoc calibration* against an independent anchor set,
in the same spirit as the logistic recalibration of Section 11 and as Platt scaling
for classifier outputs (Platt 1999): a low-parameter map from the model's own scale to
the observed inference scale, estimated on held-out data and applied without
re-estimating the underlying model. Two properties make the anchor set trustworthy.
First, it is *non-circular*: we use only observations in genera where independent
occurrence information confirms exactly one locally plausible species -- the internal
step of `calibrate_query_noise()` that builds this anchor set -- so the true species is
known without reference to the match scores or the likelihood model being calibrated.
Second, calibration is
estimated in bulk and then *frozen* into the model, so scoring a single new observation
later requires no re-calibration.

Write $\mu_k$ for species $k$'s trained H1 score-location and $\bar s_k$ for the median
(transformed) inference-scale score of anchor observations of species $k$. A pure
additive correction ("constant" form) assumes the scale shift is a location shift
common to all species,
$$\mu_k \;\mapsto\; \mu_k + \hat\delta, \qquad
  \hat\delta = \operatorname{median}_k(\bar s_k - \mu_k),$$
and leaves the *relative* structure -- the gap feature and the H2/H3 divergence
offsets, which are defined relative to $\mu_k$ (Section 4) -- unchanged. This is the
simplest correction, but it *assumes* rather than tests that the discrepancy is
location-only. The more general "linear" (affine) form estimates
$$\mu_k \;\mapsto\; \hat\alpha + \hat\beta\,\mu_k,$$
by a robust regression of $\bar s_k$ on $\mu_k$ across anchor species (fit on
per-species medians, weighted by observation count, and clamped to the range of scores
actually observed in the anchor set to guard against extrapolation). The affine form
*nests* the constant form as the special case $\hat\beta = 1,\ \hat\alpha = \hat\delta$,
so the fitted slope $\hat\beta$ is itself a diagnostic: it measures how much of the
per-species location structure learned from reference-vs-reference data actually
transfers to the inference scale. A slope near 1 recovers the constant offset; a slope
near 0 indicates that the reference-derived per-species means carry no inference-scale
location information beyond their common average, and the map collapses every species
to a single calibrated location $\hat\alpha$.

Empirically, the second case is what we observe. Across five real datasets -- a 12S
metabarcoding run scored by an external pipeline, and 12S, 16S, and COI datasets scored
by BLAST -- the fitted slope collapsed toward 0 ($\hat\beta \in [-0.28, 0.02]$), and in
five-fold cross-validation on the anchor set a single pooled location predicted real
correct-species scores as well as, or slightly better than, the per-species-mean-plus-
offset model (e.g. root-mean-square error 0.028 vs. 0.030 for the external-pipeline
12S data; the BLAST datasets were similar with smaller margins). The reference-derived
per-species means, in other words, do not survive the change of scoring instrument.
The practical consequence for assignment is real but modest and directional: correcting
the location recovers correctly-referenced species that would otherwise lose to the
open-set (unreferenced) hypotheses -- H1 recovery improved by roughly one to two
percentage points on the datasets tested -- while the affine form additionally declines
to manufacture discrimination between congeners whose scores are genuinely tied, a
case in which a correctly-calibrated likelihood *should* report equal support and defer
to the prior. We found no case in which either correction was net-negative for
assignment on real data.

Two boundaries are worth stating plainly. The correction acts only on the H1 *location*;
the gap and the H2/H3 offsets -- the features that discriminate a referenced species
from its unsampled relatives -- are untouched, so collapsing the per-species locations
removes only structure shown not to transfer, not the model's discriminating signal.
And because the anchor set contains, by construction, exactly one plausible species per
genus, it validates the H1 *location* but cannot directly test congener *discrimination*;
for that reason the affine form is retained as an opt-in generalization with a graceful
fallback to the constant offset whenever too few anchor species span a range of trained
means (as for a marker with only a handful of referenced species), rather than being
imposed unconditionally. The individual ingredients here -- affine recalibration of
model outputs, calibration against an independent validation set, and a dataset-shift
framing of a train/inference mismatch -- are standard; their composition for open-set,
reference-based taxonomic assignment, anchored on independent occurrence data, is to our
knowledge new.

---

## 12. The open-reference problem: closure belongs in the prior

A reference database is almost never a complete census of the taxa that could have
generated an observation. Many species in a study region have no reference sequence,
and a species with no reference simply *cannot* produce a high-scoring match to itself.
We quantify this incompleteness with a closure parameter
$\varphi = N_{\text{referenced}} / N_{\text{related}}$, where $N_{\text{related}}$
counts only the species in the genus (or family) from which the match was drawn -- 
the set of taxa that could plausibly have generated the observed score -- not all
species in the study region. The central modelling decision is where $\varphi$ enters
the inference.

**Closure belongs in the prior, not the likelihood.** The likelihood
$f_H(s, g)$ is conditioned on the score actually observed; it answers "how probable is
this score under hypothesis $H$?" The existence -- or non-existence -- of an unreferenced
alternative taxon does not change the probability of observing a given score under any
of the *stated* hypotheses, so it cannot belong in $f_H$. Instead, $\varphi$ shapes the
prior probability that an unreferenced taxon is present at all. Because an unreferenced
species produces no match of its own, it can be inferred only indirectly, through
dark-diversity modelling (TaxaExpect), which supplies a prior probability of presence
for taxa absent from the reference. This is precisely the logic of occupancy models
with imperfect detection (MacKenzie et al. 2002): non-detection does not imply absence,
and the probability that a species is present given that it was not detected depends on
detection probability and occupancy (the prior), not on the value of any detection
score. Mixing $\varphi$ into the likelihood would double-count this information and
conflate "the score is low" with "the true taxon may be unreferenced."

TaxaLikely therefore frames three hypothesis types for any observation:

- $H_1$ -- the match is to the *correct referenced species* (a conspecific reference
  exists and was matched);
- $H_2$ -- the true species is *unreferenced but congeneric* with a referenced taxon
  (the best attainable match is to a congener, at genus level);
- $H_3$ -- the true species is *unreferenced and only family-level* reference exists.

Under $H_2$ and $H_3$ no conspecific match is possible, so the observed score is
generated by a *cross-taxon* process. Their likelihoods are evaluated from the
cross-species feature distribution; $\varphi$ and TaxaExpect determine how much prior
weight these unreferenced hypotheses carry.

---

## 13. Truncation and censoring in match reporting

Match-reporting pipelines rarely return every comparison. Common retention rules
include *all-above-floor* (keep every match with score $\ge T$, e.g. $\ge 90\%$),
*100%-only* (keep only exact matches), *max-score-only* (keep the single best match per
query), and *gap-within-threshold* (keep all matches within $\delta$ of the best). Each
rule is a *selection effect*: we observe a score only conditional on its having passed
the rule. A naive likelihood that ignores this conditioning is biased.

Let $R$ denote the region of $(s, g)$ space that passes the retention rule. For an
observation retained at $(s, g)$, the corrected likelihood is

$$
L(H \mid s, g, \text{retained}) \;\propto\;
\frac{f_H(s, g)}{P(\text{retained} \mid H)},
\qquad
P(\text{retained} \mid H) = \iint_{R} f_H(s', g')\, ds'\, dg'.
$$

The denominator $P(\text{retained} \mid H)$ answers: assuming hypothesis $H$ is true
and that $H$ produces a match with score $s$ drawn from $f_H(s, g)$, what fraction of
such matches would pass the pipeline's retention rule? Crucially, $P(\text{retained} \mid H)$
does **not** cancel between $H_1$ and $H_2/H_3$, because the within-species density
$f_{H_1}$ and the cross-species densities $f_{H_2}, f_{H_3}$ have different means and
shapes. Ignoring the correction when a floor $T$ is applied gives biased likelihoods
whenever $F_{H_1}(T) \ne F_{\text{cross}}(T)$ -- that is, whenever some genuine
within-species matches fall below the floor. The bias is in the direction of
over-favouring whichever hypothesis loses *less* probability mass to truncation.

Three special cases recur in practice. (i) *All-above-floor at* $T \le \min_{\text{self}}$:
if every within-species match exceeds $T$, then $P(\text{retained} \mid H_1) = 1$ and
$H_1$ needs no correction, but the cross-species hypotheses still do, since congeneric and
familial matches fail the floor more often. (ii) *Max-score-only*: the correction for
$H_1$ becomes $P(\text{best score} = s^* \mid H_1)$, the probability that the observed
score is simultaneously the maximum and equal to $s^*$; the gap dimension is degenerate
and uninformative here. (iii) *100%-only* is max-score-only at $s^* = 1.0$, so the
correction for $H_1$ is $P(\text{exact match} \mid H_1) = p_{\text{self}}$ and for $H_2$
it is $p_{\text{cross}}$. The empirical diagnostics on real California reference databases
are decisive on this last case: for 12S MiFish, $p_{\text{self}} = 0.048$ versus
$p_{\text{cross\,congeneric}} = 0.078$ (LR $= 0.61$); for 18S,
$p_{\text{self}} = 0.080$ versus $p_{\text{cross\,congeneric}} = 0.291$ (LR $= 0.27$).
For both markers the likelihood ratio of $H_1$ to congeneric $H_2$ under the 100% rule is
*below one* -- a 100% BLAST hit is more consistent with a congeneric than with a conspecific
hypothesis. The familiar "100% identity = species match" heuristic is therefore not merely
imprecise but, at these markers, *anti-informative*. All reliable species-level signal lives
in the continuous score distribution, not in a binary threshold.

---

## 14. The continuous bivariate-normal as the unifying model

Rather than maintain a separate rule for each retention scheme, TaxaLikely uses a single
generative model and lets the truncation correction of Section 13 absorb the differences.
We model the transformed feature
$\mathbf{x} = \big(\operatorname{logit} s,\ \operatorname{logit} g\big)$ as bivariate
normal under each hypothesis. The logit transform maps the bounded score and gap onto the
real line, so that a Gaussian is a reasonable approximation and so that means and covariances
are unconstrained.

The transform itself is configurable (`score_transform`, Section 3A-i):
`"logit"` (the default, described above) is unbounded, but its derivative diverges fastest
exactly where real barcode data concentrates (near $p = 1$), which was found to distort
genus-level variance comparisons for the H2/H3 unreferenced-relative hypotheses (Section
4). `"sqrt_mismatch"` corrects this but is bounded to $[-1, 0]$ rather than the whole real
line -- a Gaussian fit to it is technically an approximation for that reason, though a mild
one in practice: real observations concentrate near $0$ (good matches), far from the $-1$
boundary the transform cannot avoid. Whichever transform a given model uses, H1/H2/H3 are
always fit and compared on that one shared scale (never mixed) -- the bivariate-normal
framework, the shrinkage machinery, and the truncation correction below apply identically
either way.

An alternative formulation is a discrete-continuous hybrid model: a point mass at
$(s, g) = (1.0, 0.0)$ combined with a continuous density for $s < 1.0$. This is
appropriate when exact matches occur far more often than the continuous distribution
predicts -- signalled by a *spike ratio* (count of exact matches divided by count in the
immediately sub-perfect bin $[0.995, 1.0)$) substantially greater than one, roughly $\geq 5$.
However, the empirical evidence from real reference databases supports the unified continuous
representation over the hybrid: the spike ratio was 0.30-0.40 for both 12S MiFish and 18S
rDNA (temperate marine taxa, California). Values below 1 indicate that exact matches are
*less* common than sub-perfect matches -- the opposite of what would justify a discrete atom.
There is no point mass at 1.0; the continuous bivariate-normal model is the correct
representation for these markers, and no special-case discrete rules are needed. A
discrete-continuous hybrid model is not currently implemented; it is noted as a potential
extension for markers that show a spike ratio well above 5, which can be assessed using the
diagnostic script `diagnostics/seq_matrix_score_distribution.R` before model fitting.
Among continuous parameterizations, model choice can be guided by AIC in the standard
multimodel framework (Burnham & Anderson 2002).

Under $H_1$ the distribution is *species-specific* -- each taxon has its own mean and
covariance -- but estimated with Empirical Bayes shrinkage toward the global (pooled) mean.
Species with few reference sequences shrink strongly toward the pool; well-sequenced species
retain their own parameters. This delivers, hierarchically and automatically, the
species-specific performance evaluation that Wood & Kahl (2024) and Knight et al. (2017)
recommend, without the manual per-species validation those papers describe. The $H_2$ and
$H_3$ distributions are obtained by shifting the mean (parameters `H2$delta`, `H3$delta`):
cross-species matches have systematically lower scores and larger gaps, and the shifts encode
this.

A subtlety at the boundary requires explicit regularization. Because $p_{\text{self}}$ is
*low but non-zero* (4-8% for the 12S and 18S markers examined in temperate-marine fish and
eukaryote communities), a continuous bivariate normal fit to the observed within-species cloud
assigns near-zero density at the corner $(s, g) = (1.0, 0.0)$, which would wrongly penalize the
genuine -- if rare -- exact self-match. `train_likelihood_model()` corrects this by injecting
synthetic `anchor_perfect` pseudo-observations at $(1.0, 0.0)$ before fitting, regularizing the
density at the boundary so that real exact matches are scored as plausible rather than anomalous.
The anchor is not an arbitrary fudge: it encodes the established fact that conspecific exact
matches occur at a small positive rate, and it prevents the model from over-interpreting their
rarity. Because all of these parameters are marker-dependent, they must be re-estimated for each
marker from a clean reference matrix; the diagnostic in
`diagnostics/seq_matrix_score_distribution.R` reports $p_{\text{self}}$,
$p_{\text{cross\,congeneric}}$, the spike ratio, and the LR at the 100% rule, which together
confirm that the continuous model is appropriate before it is applied. The same diagnostic can
also be used to assess the appropriateness of different matching thresholds, minimum-score
floors, and gap cutoffs for a given marker.

---

## 15. Reference-database requirements for model estimation

The bivariate-normal parameters are estimated from a *sequence matrix* (`seq_matrix`) that pairs
all reference sequences within a distance threshold and records, for each pair, whether it is
within- or cross-species together with its score and gap. The quality of the resulting
likelihood model is only as good as the cleanliness of these pairs, and four preprocessing steps
are required.

The table below maps the key quantities computed from the sequence matrix to the bivariate-normal
parameters they inform:

| seq_matrix quantity | Model parameter | How used |
|---|---|---|
| Within-species `p_match` values (`score_transform`-scale) | `H1_Global_Mu[score_logit]`, `H1_Sigma[1,1]` | Pooled H1 score mean and variance; per-species means shrunk toward this |
| Within-species `gap` values (`score_transform`-scale) | `H1_Global_Mu[gap_logit]`, `H1_Sigma[2,2]`, `H1_Sigma[1,2]` | H1 gap mean, gap variance, and score-gap covariance |
| Within-species pair count per species ($N$) | Empirical Bayes weight $w = N / (N + \text{prior\_weight})$ | Controls per-species shrinkage strength; low-$N$ species pulled toward pooled H1 |
| Congeneric cross-species `p_match` mean - within-species mean | `H2$delta` (pooled) or `H2_Lookup$delta_shrunk` (genus-specific) | Score-axis shift from H1 to H2 distribution |
| Congeneric cross-species score and gap variances | `H2$sigma` (2×2 matrix, pooled) or `H2_Lookup$var_shrunk` (genus-specific score variance) | H2 distribution width and shape |
| Family-level cross-species score mean | `H3$delta` (= `H2$delta` + 2.0 `score_transform`-scale units by default, rescaled per-transform via `.transform_unit_ratio()`) | Additional rank-step offset from H2 to H3 |

`score_logit`/`gap_logit` column names are retained regardless of `score_transform`
for backward compatibility; the values themselves are on whichever scale
`model_params$Score_Transform` selects (Section 3A-i). The "2.0 logit units" H3
offset, the `max_gap_ceiling` default, and the H2 variance floor mentioned
elsewhere in this document are all logit-scale reference points, rescaled by a
single conversion factor (`.transform_unit_ratio()`) rather than each being
given its own ad hoc `sqrt_mismatch`-scale value.

First, **binomial name cleaning** (step 0; `TaxaTools::clean_taxon_names()`). Reference
sequences are frequently annotated with taxonomic authority strings appended to the binomial
name (e.g., *Gadus morhua* Linnaeus, 1758). If authority suffixes are not removed before
pairing, identical species annotated with and without an authority string will generate spurious
cross-species pairs, because the two label forms are treated as distinct taxa. Applying
`TaxaTools::clean_taxon_names()` to the species column before calling
`build_sequence_matrix()` ensures all records of the same species share a canonical label,
preventing this class of spurious cross-species pairing.

Second, **error correction**, the caller's own responsibility rather than a
built-in step (see Section 9A). Mislabelled reference sequences
create false within-species pairs -- cross-species comparisons masquerading as
conspecific -- which simultaneously inflate $p_{\text{cross}}$ and deflate
$p_{\text{self}}$ and so bias the likelihood ratio toward the unreferenced
hypotheses $H_2/H_3$. Screening `reference_df` via
`TaxaMatch::corroborate_references_locally()`/`evaluate_reference_accessions()`
before it ever reaches `build_sequence_matrix()` protects the within-species
distribution from this contamination.

Third, **blank-name filtering** (`filter_unnamed = TRUE` in `build_sequence_matrix()`).
Sequences lacking a species-level identifier generate spurious within-species pairs whenever two
unnamed records are compared (blank matched to blank). The magnitude of this artifact is large: in
an 18S rDNA database, blank-name pairs accounted for 69% of apparent within-species pairs before
filtering, badly distorting the estimated $f_{H_1}$. Excluding unnamed sequences from the
within-species count is therefore not optional housekeeping but a prerequisite for an unbiased fit.

Fourth, **thinning** (`max_seqs_per_taxon` in `build_sequence_matrix()`). Heavily sequenced model
organisms -- domestic livestock, common laboratory species -- contribute combinatorially many
within-species pairs and can dominate the pooled within-species distribution. In a 12S MiFish
database, *Ovis aries* (domestic sheep) accounted for 89% of within-species pairs before thinning.
Capping each taxon at roughly 10-20 sequences balances contributions across species so that the
fitted $f_{H_1}$ reflects the community rather than a handful of over-represented taxa. These four
steps together implement, at the level of the reference matrix, the balanced and species-specific
validation design that Wood & Kahl (2024) recommend for score-performance assessment.

---

## 16. Application: mapping the theory to TaxaLikely functions

The theoretical pieces above correspond directly to stages of the TaxaLikely workflow.
`build_sequence_matrix()` constructs the within-/cross-species pair table and applies the
blank-name filtering (Section 15, step 3) and thinning (step 4) needed for an unbiased fit;
mislabel error correction (step 2) is now the caller's own upstream step
(`TaxaMatch::corroborate_references_locally()`/`evaluate_reference_accessions()` on
`reference_df`, before it ever reaches this function -- see Section 9A); binomial name
cleaning (step 1) is applied upstream via `TaxaTools::clean_taxon_names()` before building
the matrix. The diagnostic script `diagnostics/seq_matrix_score_distribution.R` then verifies
the modelling assumptions of Section 14 -- continuity (spike ratio), $p_{\text{self}}$,
$p_{\text{cross\,congeneric}}$, and the LR at the 100% rule -- confirming that the continuous
bivariate-normal model is appropriate for the marker at hand. `train_likelihood_model()`
estimates the species-specific $H_1$ distribution with Empirical Bayes shrinkage and the shifted
$H_2/H_3$ distributions, and injects the `anchor_perfect` pseudo-observations that regularize
the boundary (Section 14). When the query scores originate from a different scoring instrument
than the reference matrix (BLAST, or an externally supplied match table, rather than the
training MSA), `calibrate_query_noise()` performs the post-hoc calibration of Section 11A,
recalibrating the $H_1$ locations to the inference-time score scale against the non-circular
anchor set its internal `identify_confident_observations()` step returns -- a constant additive offset by
default, or the nested affine map (`offset_form = "linear"`) that estimates, rather than
assumes, how much per-species location structure transfers. Finally, `evaluate_likelihoods()`
applies the calibrated generative model (Section 11) together with the truncation correction
appropriate to the reporting rule in
force (Section 13), returning per-hypothesis likelihoods $L(H_1), L(H_2), L(H_3)$ for a given
$(s, g)$. The closure parameter $\varphi$ and the dark-diversity priors from TaxaExpect
(Section 12) are combined with these likelihoods at the posterior-assignment stage, keeping
reference incompleteness firmly in the prior where it belongs.

---

## 17. Model-form decisions and the benchmarks behind them

The structural choices in this model -- a bivariate normal on (score, gap) rather than a
simpler monotone kernel, per-species parameters rather than pooled ones, alignment-derived
training pairs rather than BLAST-derived ones, a constant calibration offset -- were each
tested against a held-out benchmark rather than adopted by argument. This section records
the comparisons so that a reader can weigh the decisions, and so that a rejected
alternative is not re-proposed without new evidence.

**The benchmark.** The GreatLakes 2023 12S pipeline scored against the Lamar survey species
list for the same samples: species-level precision (Lamar-confirmed species calls divided
by all species calls) and the number of the 61 Lamar species recovered.

The released figures come from the product run `GreatLakes2023BurnsHarbor_v106finalr8`:
794 of 914 species-level comparisons, precision 0.869, under `consensus_method = "lca"`,
and 786 of 893, precision 0.880, under `"credible_node"`, the weighted LCA by node
summing. Those two are the numbers to cite for this release.

The comparisons in this section rest on a different baseline and are not commensurable
with those two. They are scored against the lca arm of a separate run of the same
pipeline: 840 of 963 comparisons, precision 0.872, 42 of 61 Lamar species. Every delta
below is a difference from that baseline, and its 963 comparisons are a different set from
the released run's 914, so no difference may be read across the two. Each comparison
reproduced that baseline bit for bit from cached objects before anything was changed, then
changed only the likelihood model, leaving priors, Monte Carlo seeds, consensus rules and
review verdicts identical -- which holds because the scripts name the consensus arguments
they were run under (`consensus_method = "lca"`, `robust_prior_s = 1`,
`cross_phylum_eps = 0.05`) instead of taking the package defaults.

The benchmark is one dataset and one marker; decisions resting on it should be re-checked when
a second held-out truth exists. The A/B scripts behind it are development
diagnostics, held outside this repository and not distributed with the package;
the arguments each was run under are named above so the comparisons can be
reproduced from the exported functions alone.

### 17A. Why not a softmax over scores

A likelihood proportional to $\exp(s_i / T)$ over the returned candidates is the simplest
score-only model and costs nothing to fit. With unreferenced hypotheses scored at the
anchor's score minus the genus delta (Section 4), and five temperatures spanning two orders
of magnitude:

| likelihood | precision | Lamar species |
|---|---|---|
| bivariate normal (baseline) | 0.872 | 42 |
| softmax, best precision ($T = 2$, no unreferenced hypotheses) | 0.841 | 37 |
| softmax, best recall ($T = 0.25$) | 0.829 | 59 |

No temperature matches both benchmark numbers, and including or excluding the
unreferenced pseudo-candidates moves the result by one to three points. The failure is
structural: an exponential kernel with H2 as a shifted copy of H1 gives an H1-to-H2 ratio
that is constant in the score, so it cannot prefer an unreferenced relative when the best
hit is a poor match. The Gaussian's curvature is what makes the ratio increase with the
score (Section 6), and that is what the benchmark rewards.

### 17B. Why training pairs come from the reference alignment, not from BLAST

Training on distances from a multiple alignment while predicting on BLAST identities is an
instrument mismatch, and a model trained on the references BLASTed against themselves
removes it. The two training tables give the same pooled parameters -- global H1 mean
within 0.01, H2 delta 0.092 against 0.089, per-genus deltas with a rank correlation of
0.92 to 0.94 across genera -- yet the BLAST-trained model scores 0.836 calibrated and
0.844 uncalibrated on the benchmark, with the training population held identical. The
per-row likelihoods differ by a median of 0.02 to 0.04. The cause is in the gap dimension:
BLAST's local-alignment coverage, at the same 0.8 floor, disqualifies more conspecific
pairs (more species fall to the singleton path, 434 against 363) and halves the gap
variance. The residual offset between training and query scores is the same under both
instruments (Section 11A), so it is query-side noise rather than an instrument artefact,
and the constant calibration is the right correction for it. A local BLAST database still
has a role at inference (Section 17F), not in training.

### 17C. What the per-species parameters carry

The Empirical Bayes estimate of the between-species variance of the H1 score mean is zero
on every reference set tested, at every reference depth, under both training instruments:
every species' shrunk score mean equals the global mean exactly. The gap mean is
different. Per-species gap means differ from the global by a median of 0.03 and up to
0.14 on the model scale, and a handful of common species carry a score variance up to
1.6 times the global. Replacing all per-species parameters by the global values costs
five precision points (0.824, with 46 species recovered and false species calls rising
from 123 to 185), and the model's own no-lookup fallback path gives exactly the same
result as an explicitly pooled entry. So the species-specific information in this model
lives in the gap -- how close each species' nearest referenced relative sits -- not in the
score. That is also why 17A and 17B lose: both flatten the gap structure. The model is
best described as score pooled across species, gap species-specific, one shift per genus,
one calibration constant.

### 17D. What the calibration is worth

Removing `calibrate_query_noise()` from the model drops precision from the baseline 0.872
to 0.823, the largest single effect measured. Its linear form falls back to a constant
whenever trained means do not vary across the confident species, which, given 17C, is
always, so the constant offset is the operative form. The offset is the same whichever
instrument trained the model.

### 17E. Reference depth as a cost dial

Training on at most $k$ references per species (`max_seqs_per_taxon`) trades accuracy
for a cheaper alignment:

| references per species | precision | Lamar species |
|---|---|---|
| all | 0.872 | 42 |
| 5 | 0.857 | 40 |
| 3 | 0.866 | 40 |
| 2 | 0.849 | 35 |

The loss is not monotone in $k$ and the fitting step itself takes seconds at any depth;
the cost thinning removes is the alignment, which grows faster than linearly in sequence
count and dominates on a taxonomically broad marker. The pair table's memory, by
contrast, is controlled without loss by `build_sequence_matrix(pair_retention =)`, which
keeps every within-species pair and the best cross-species pair per partner stratum:
every quantity this model reads from the table is a per-reference maximum, so the fitted
model is identical.

### 17F. The training statistic and the reference count

At training each reference's H1 feature is its best conspecific match, its H2 feature its
best congener; at inference a candidate's score is the median of its returned hits. Both
statistics rise with the number of references a species has, so the asymmetry to control
is not max against median but a capped training set against an uncapped search database:
a query's best hit to a species with hundreds of GenBank references is a best-of-hundreds,
while training saw a best-of-$k$. The levers are `TaxaMatch::blast_sequences(max_hits_per_taxon =)`
and, where a local BLAST database is built from the same reference set the model was
trained on, equality of the two by construction.

## Glossary

| Term | Definition |
|------|-----------|
| **score_transform** | Which scale `(score, gap)` are modeled on: `"logit"` (default) or `"sqrt_mismatch"`. Stored per-model in `model_params$Score_Transform`; H1/H2/H3 always share one transform (Section 3A-i) |
| **score_logit** | Match score transformed onto the model's working scale: `ln(p / (1-p))` under `"logit"`, `-sqrt(1-p)` under `"sqrt_mismatch"` (the column name is retained for both, for backward compatibility) |
| **gap_logit** | Transformed score of candidate minus transformed score of best alternative, on the same working scale as `score_logit` |
| **sqrt_mismatch** | `-sqrt(1-p)`, Anscombe's (1948) classical variance-stabilizing transform for a rare-event count, applied to the match *mismatch* `1-p`; corrects a sign reversal in genus-tightness comparisons that `"logit"` produces (Section 3A-i) |
| **H1 / specific_candidate** | Query belongs to a species in the reference |
| **H2 / unreferenced_species** | Query belongs to a species absent from the reference, in a represented genus |
| **H3 / unreferenced_genus** | Query belongs to a genus absent from the reference, in a represented family |
| **delta** | Offset from H1's mean (population-wide or, when available, the specific anchor species' own resolved mean) used to position H2/H3 distributions, on whichever scale `score_transform` selects |
| **h2_delta_source** | Diagnostic on H2/H3 output rows: `"genus_specific"` when a real congener pair backed a local delta/variance estimate for that genus, `"global_fallback"` when the pooled value was used instead |
| **prior_weight** | Controls Empirical Bayes shrinkage strength (higher = more shrinkage); also used as the fallback "N" for Monte Carlo uncertainty (Section 8) when no local reference/congener data exists at all |
| **anchor_perfect** | Pseudo-data injection to prevent penalizing perfect matches |
| **taxa_model_params** | S3 class returned by `train_likelihood_model()` containing all fitted parameters |
| **spike ratio** | Count of exact matches ($p = 1.0$) divided by count in the immediately sub-perfect bin $[0.995, 1.0)$; values $\geq 5$ suggest a discrete atom at exact match |
| **$\varphi$ (phi)** | Reference closure: $N_{\text{referenced}} / N_{\text{related}}$, where $N_{\text{related}}$ is the number of species in the relevant genus or family that could plausibly have generated the observed score |

---

## Key Functions (TaxaLikely)

| Function | Role in Pipeline |
|----------|-----------------|
| `fetch_ncbi_reference_sequences()` | Acquire reference sequences from NCBI |
| `read_reference_fasta()` | Load local reference FASTA + taxonomy |
| `build_sequence_matrix()` | Align sequences, compute pairwise distance matrix |
| `TaxaMatch::corroborate_references_locally()` / `evaluate_reference_accessions()` | Detect mislabeled references (screen `reference_df` before this function; see Section 9A) |
| `train_likelihood_model()` | Fit hierarchical model, produce `taxa_model_params`; `score_transform = "sqrt_mismatch"`/`"logit"` (Section 3A-i) |
| `interpret_model()` | Summarize model parameters in human-readable form |
| `calibrate_query_noise()` | Correct H1's mean for query-vs-reference technical noise not visible to reference-vs-reference training pairs |
| `evaluate_likelihoods()` | Apply model to queries, produce likelihood ratios |
| `filter_top_hypotheses()` | Retain finest-rank candidates per query |
| `audit_barcode_coverage()` | Identify unreferenced species (DNA barcoding) |
| `audit_reference_coverage()` | Identify unreferenced species (general) |
| `apply_coverage_constraints()` | Suppress H2 for fully-sampled genera |

---

## Pipeline Position

```
TaxaMatch (standardize scores)
    |
    v
TaxaLikely (this package)
    |-- train_likelihood_model() on reference-vs-reference data
    |-- evaluate_likelihoods() on query match scores
    |-- audit coverage, apply constraints
    |
    v
TaxaAssign
    |-- combine with TaxaExpect priors
    |-- compute_posterior()
    |-- posterior_consensus()
```

---

## References

Abdo, Z., and G. B. Golding. 2007. A step toward barcoding life: a model-based,
decision-theoretic method to assign genes to preexisting species groups.
*Systematic Biology* 56(1):44-56. doi:10.1080/10635150601167005

Altschul, S.F., Gish, W., Miller, W., Myers, E.W. and Lipman, D.J. (1990).
Basic local alignment search tool. *Journal of Molecular Biology*, 215(3),
403-410. doi:10.1016/S0022-2836(05)80360-2

Anscombe, F. J. (1948). The transformation of Poisson, binomial and
negative-binomial data. *Biometrika*, 35(3/4), 246-254.
doi:10.1093/biomet/35.3-4.246

Axtner, J., Crampton-Platt, A., Hörig, L.A., Mohamed, A., Xu, C.C.Y.,
Yu, D.W. and Wilting, A. (2019). An efficient and robust laboratory workflow
and tetrapod database for larger scale environmental DNA studies.
*GigaScience*, 8(4), giz029.
doi:10.1093/gigascience/giz029

Burnham, K. P., and D. R. Anderson. 2002. *Model selection and multimodel inference: a
practical information-theoretic approach.* 2nd ed. Springer, New York.

Efron, B. and Morris, C. (1973). Stein's estimation rule and its
competitors -- an empirical Bayes approach. *Journal of the American
Statistical Association*, 68(341), 117-130.
doi:10.1080/01621459.1973.10481350

Genz, A. and Bretz, F. (2009). *Computation of Multivariate Normal and t
Probabilities*. Lecture Notes in Statistics. Springer-Verlag, Heidelberg.
ISBN 978-3-642-01688-2. (Citation designated by the mvtnorm package.)

Hebert, P.D.N., Cywinska, A., Ball, S.L. and deWaard, J.R. (2003).
Biological identifications through DNA barcodes. *Proceedings of the
Royal Society of London B*, 270(1512), 313-321.
doi:10.1098/rspb.2002.2218

Knight, E. C., K. C. Hannah, G. J. Foley, C. D. Scott, R. M. Brigham, and E. Bayne. 2017.
Recommendations for acoustic recognizer performance assessment with application to five
common automated signal recognition programs. *Avian Conservation and Ecology* 12(2):14.
doi:10.5751/ACE-01114-120214

MacKenzie, D. I., J. D. Nichols, G. B. Lachman, S. Droege, J. A. Royle, and C. A. Langtimm.
2002. Estimating site occupancy rates when detection probabilities are less than one.
*Ecology* 83(8):2248-2255. doi:10.1890/0012-9658(2002)083[2248:ESORWD]2.0.CO;2

May, A. C. W. (2004). Percent sequence identity: the need to be explicit.
*Structure*, 12(5), 737-738. doi:10.1016/j.str.2004.04.001

Ng, A.Y. and Jordan, M.I. (2001). On discriminative vs. generative
classifiers: a comparison of logistic regression and naive Bayes.
*Advances in Neural Information Processing Systems*, 14, 841-848.

Platt, J. C. (1999). Probabilistic outputs for support vector machines and
comparisons to regularized likelihood methods. In A. J. Smola, P. L. Bartlett,
B. Schölkopf, & D. Schuurmans (eds.), *Advances in Large Margin Classifiers*,
pp. 61-74. MIT Press, Cambridge, MA.

Quiñonero-Candela, J., Sugiyama, M., Schwaighofer, A., and Lawrence, N. D.
(eds.) (2009). *Dataset Shift in Machine Learning*. MIT Press, Cambridge, MA.

Raghava, G. P. S., and Barton, G. J. (2006). Quantification of the variation in
percentage identity for protein sequence alignments. *BMC Bioinformatics*,
7, 415. doi:10.1186/1471-2105-7-415

Scheirer, W.J., de Rezende Rocha, A., Sapkota, A. and Boult, T.E. (2013).
Toward open set recognition. *IEEE Transactions on Pattern Analysis and
Machine Intelligence*, 35(7), 1757-1772.
doi:10.1109/TPAMI.2012.256

Somervuo, P., Koskela, S., Pennanen, J., Nilsson, R.H. and Ovaskainen, O.
(2016). Unbiased probabilistic taxonomic classification for DNA barcoding.
*Bioinformatics*, 32(19), 2920-2927.
doi:10.1093/bioinformatics/btw346

Wang, Q., Garrity, G.M., Tiedje, J.M. and Cole, J.R. (2007). Naïve Bayesian
classifier for rapid assignment of rRNA sequences into the new bacterial
taxonomy. *Applied and Environmental Microbiology*, 73(16), 5261-5267.
doi:10.1128/AEM.00062-07

Wood, C. M., and S. Kahl. 2024. Guidelines for appropriate use of BirdNET scores and other
detector outputs. *Journal of Ornithology* 165:777-782. doi:10.1007/s10336-024-02144-5

Zito, A., Rigon, T. and Dunson, D.B. (2023). Inferring taxonomic placement
from DNA barcoding aiding in discovery of new taxa. *Methods in Ecology
and Evolution*, 14(2), 529-542.
doi:10.1111/2041-210X.14009

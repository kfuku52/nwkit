# Unsupervised copy-number modules

The experimental Python interface takes one rooted bifurcating ETE tree,
a tip order, unique family IDs and a complete family-by-tip matrix of
nonnegative integer counts. No trait, seed gene or functional annotation
enters discovery. A zero is an observed count. Do not encode missing counts
as zeros.

```python
from nwkit.copy_modules import discover_modules

fit = discover_modules(tree, names, ids, counts, channel="presence")
for label, score in enumerate(fit.scores, 1):
    members = [name for name, group in zip(ids, fit.labels) if group == label]
    print(label, len(members), fit.concentration[label - 1])
```

Run `dosage` (default) and `presence` separately. By default the first bins counts
as 0, 1, 2–3, 4–7 and successive doubling intervals through 1024–2047
and 2048+. The highest bin starts at `dosage_top`, a power of two from
16 to `2**52`. Higher counts stay in the last bin.
Use the same value for all refits. Set `dosage_top=16` to reproduce
the six-state analysis. Extending the state space changes the root prior
and the reflecting boundary, so even smaller families can change their
posterior probabilities. The second distinguishes zero from
positive counts. `variable` marks variation in those states. Model the
states with a symmetric continuous-time nearest-neighbor walk, with
each allowed off-diagonal rate equal to half the interior rate. Use a uniform
root and equal prior weights on interior rates 0.25, 1 and 4 per mean
root-to-tip length. A single rate applies to the whole family. In two
states the single outgoing rate is half the grid value in both directions.

Scaled pruning and an outside pass yield parent-child joint state
probabilities. Sum their strict upper and lower triangles and mix each
using whole-tree likelihood weights. The resulting family-by-edge arrays
`increase` and `decrease` describe net changes in ordered endpoint states.
Neither multiple hits nor duplications, losses or changes within a bin are
identified individually. The default model does not correct systematic failure
to detect genes. `edges` lists descendant tip tuples in canonical preorder.
Unary paths may repeat a tuple, so use the array position as the edge key.

## Continuous dosage

Set `dosage_model="brownian"` for a continuous model of `log1p(counts)`.
The input is still raw integer counts. Omit `dosage_top`. Presence always
uses the binary CTMC. The default `dosage_model="ctmc"` keeps the binned
model above. Fit the same model in subsamples as in the full data.

For each family assume independent zero-mean Gaussian increments with
variance **r** times branch length, exact tip observations, a flat root
prior and a prior proportional to 1/r on the diffusion rate. Normalize
lengths by mean tip depth. Integrate out the root and rate separately for
each family. The rate scale is the sum of squared standardized independent
contrasts divided by the number of tips minus one.

Cutting an edge of length L gives independent endpoint estimates with
difference D (child minus parent) and summed estimation variance rV.
Gaussian pruning and a second pass from the root compute these estimates.
The posterior increment has a Student t distribution with n−1 degrees
of freedom, location DL/(L+V) and squared scale equal to the rate scale
times LV/(L+V). Use its probability above and below zero for `increase`
and `decrease`. An uninformative stem has equal sign probabilities. For
constant observations the rate posterior is improper, so mark the row
invariant, set both entries to zero by convention and exclude it.

Unlike binned changes, the two signs exhaust the probability for variable
families. They measure direction, not the probability that a discrete
duplication or loss occurred. Even a one-copy contrast within a bin can
matter. Log-scale Brownian motion is a working approximation with
unbounded ancestral states. It has no observation error, zero inflation
or special mechanism for absence. Examine stability under tip removal
and sample-source changes, especially for short branches and many zeros.

## Clustering and module scores

For variable families take increase minus decrease. Project each signed
profile off the mean profile across variable families, without an intercept.
Apply average linkage to cosine distances between the residuals, cut at
0.35 and keep clusters of at least five families by default. The distance
matrix requires quadratic memory. A condensed double array for 10,000
families alone requires about 381 MiB, with additional clustering workspace.
Sort clusters by decreasing size and then smallest member ID. Label zero
covers invariants, numerically null residuals and small clusters. Cluster
labels are local to a dataset, channel and cut. Compare membership across fits.

Within each cluster, standardize each family's log1p counts (or presence
indicators) over tips with population standard deviation, then average over
members at each tip. The resulting module-by-tip scores can be tested as
predictors. The concentration diagnostic is the largest edge contribution
to total squared signed change across all members before projection.
A high value can flag dependence on one lineage.

Set discovery parameters before inspecting trait tests. Include all planned
channels in the multiplicity correction. Use distinct training folds for
prediction, including re-estimation of clusters, standardization and feature
selection. Check coverage, technical covariates and background shifts before
interpreting a cluster as repeated biological evolution.

## Optional support across edges

For a broader candidate search, try `cut=0.72, min_support=0.35` with
`discover_modules`. The original defaults (`cut=0.35, min_support=0`)
preserve the unpruned clustering. Fix both options before inspecting traits
or annotations. The example is exploratory and has no universal error bound.

For each member, normalize its background-adjusted signed profile to unit
length. Compute its cosine with the normalized sum of the **other** unit
profiles, then subtract the largest positive edge contribution to that dot
product without renormalizing. A vanishing reference vector has support zero.
Repeatedly remove the lowest-scoring member (smallest ID in an exact tie)
and recompute until all remaining members pass or the group falls below
the minimum size. Removed members remain unassigned. A zero threshold
turns pruning off. Final per-family `support` is NaN outside retained groups.

This score penalizes matches driven by a single edge. Nearby edges can
represent the same ancestral event. Check lineage dependence, annotation
redundancy and detection quality separately. The default dosage includes state
zero, so agreement between channels can reflect shared absences alone.

## Joint occupancy and dosage

With `dosage_model="hurdle"` both channels use one joint likelihood. Omit
`dosage_top`. Use the three default walk rates, with half that rate for
both complete loss and gain. Gains start at one copy. The positive states
approximate reflecting diffusion on log2 copies (0 to 12, step 0.75,
jump rate per direction equal to the walk rate divided by twice the squared
step). The root has equal mass on absence and presence, uniform within
presence. This finite grid is an approximation, with observation noise
of 0.375 log2 units, rounded counts and tails folded into 1 and 4096+.
Optional `false_negative` maps every tip to a probability in [0,1) of
recording zero despite presence. The default is zero. These are user
assumptions, not estimated from counts. Missing measurements are invalid.

Presence measures net occupancy changes. Dosage integrates the positive
subgenerator killed on loss, excluding paths with reacquisition even
when both endpoints are positive. Tip dosage scores standardize log
counts among positive observations only, giving zero contribution to
a nondetection. Constant positive dosage provides no clustering information.
Keep channels separate and account for searching both in association tests.

## Evidence after discovery

`nwkit.copy_evidence.module_evidence(tree, names, ids, counts, fit,
strata=source, minimum=5, cut=.72, min_support=.35, seed=1)` takes
the original fit and its exact discovery settings. A binary source vector
is optional. Module strength sums the leave-one-out support values after
removing each member's strongest shared edge. Two diagnostics differ:

* `matched_tail` compares a fixed set with 99 sets sampled without
  replacement per draw from the variable catalog, matching binned signed
  change norm, detection fraction (quintiles) and source difference
  (tertiles). The selected group can itself contribute to the pool.
* The default 19 independent shuffles permute each family's changes within
  edge strata (size 1, 2 or larger, length tertiles, source fraction below
  .25, .25 to below .75, or higher). Each shuffle repeats clustering,
  pruning and maximization over modules in the channel. Singleton strata
  cannot move. Neither reference is a calibrated evolutionary null.
  Correlation between nearby branches may be destroyed by shuffling.

For each variable family, `score` sums the expected log predictive ratio
of up, down and residual probability against a smoothed variable-catalog
background, using five background pseudofamilies in the module profile.
Edges are dependent, so this is a composite score. Members leave themselves
out of the module profile. Each unassigned family tries every module.
`proposed` requires the best score to exceed zero and the module's tenth
percentile of held-out scores, with support at least min_support. Review
stability and technical confounding separately. This never changes membership.

## Trait association on frozen profiles

Use `nwkit.copy_branch.module_branch_tests(tree, names, response, profiles,
tip_scores, replicates=49999, seed=1, strata=source, covariates=quality)`.
Provide mean signed changes (modules by canonical edges) and tip scores
(tips by modules). Pass a two-dimensional covariate matrix. Optional
`common` rows are genome-wide signed branch profiles to project out.

Each simulated trait preserves the number of positive tips within binary
source strata and the number of maximal all-positive clades. With
`match_sizes=True`, sparse pruning additionally fixes the full histogram
of their sizes (1, 2, 3–4, 5–8, ...). A fully positive subtree can merge
upwards even if its own size bin is absent. Backward sampling draws from
the conditional mixture directly. The number of feasible summaries can
grow rapidly with larger trees. Check distinct draws and size matches.

For each tip pattern, integrate parent-child gain and loss probabilities
under the same stationary rate and frequency mixture as ConditionalBinaryNull.
Remove intercept, log length, terminal indicator, descendant covariate means,
parent contrasts and optional common directions from the copy profiles.
The simultaneous score is the inner product with net trait change.
Contributions include the unadjusted score, separate adjusted gain and loss
terms and deletions of the strongest edge or each maximal positive clade's
incoming edge. Deletions hold ancestral estimates fixed. They are influence
diagnostics, not origin counts or refitted tests.

The sustained score accumulates changes from the root to edge midpoints
(half weight on the current edge) and computes a length-weighted centered
cross-product. This approximates persistent correspondence without identifying
event times or causal order. The tip score takes the weaker absolute GLS
correlation with its common sign, or zero on disagreement. Here it is ranked
as one statistic, unlike the larger component P in ConditionalBinaryNull.test.
For every test, center and standardize across all draws including the observed
row. Compare absolute deviations with ties included. Constant scores get
P = 1. The maxT reference takes the largest absolute standardized value over
all three statistics and all profiles per row. It controls the global-null
search under exchangeability. Strong control under partial alternatives is
not assumed. Continuous covariates adjust the statistics but do not alter
the conditional trait-generating probabilities. Assess sensitivity separately.

## Calibrating the BUSCO Missing scale

```python
from nwkit.copy_calibration import calibrate_detection

# One Missing fraction per tip, computed as missing markers / markers searched.
cal = calibrate_detection(tree, names, ids, counts, missing, folds=5, seed=986101)
print(cal.alpha, cal.fold_alpha)
held_loss = np.average(cal.cross_fitted(cal.log_loss).mean(axis=1), weights=cal.fold_sizes)
fit = discover_modules(tree, names, ids, counts, dosage_model="hurdle",
                       false_negative=cal.false_negative)
```

The common multiplier alpha scales each species' Missing fraction. Use
fractions in [0, 1] for this Python API. At least one must be positive.
Missing excludes Fragmented. The default grid uses 0 to 1 in steps of
0.025, excluding invalid probabilities, and 12 geometrically spaced
points above 1 up to 0.999 / max(missing) when that limit exceeds 1.
A custom `alphas` sequence must give probabilities in [0, 1) for every tip.
Prefer the smaller alpha for equal loss. Inspect the full profile,
especially for a boundary optimum.

For each family and tip, the outside message predicts occupancy from the
other tips. The predicted probability of an observed zero is the absence
probability plus the presence probability times the assumed error. Divide
each rate's likelihood by the predictive likelihood of the omitted count
before mixing rates. This excludes both detection and dosage of that tip.
Minimize binary log loss with equal weight per family and tip. The objective
is a predictive score, not the full likelihood of the count matrix.

Sort family IDs and permute them with the supplied seed before dividing
them into balanced outer folds. Select alpha on training families only
and score the held families with that choice. The returned summary arrays
are candidate by fold by species. Use `cross_fitted` and fold-size weights
to report out-of-fold log loss, Brier score and predicted zero fraction.
The final `alpha` and `false_negative` use all families. Selection is
conditional on the input catalog and assumes its rows are suitable
validation units. Related families and ascertainment can bias evaluation.
The result calibrates recorded zeros. It cannot identify true losses,
undetected copies within a detected family, or a physical assay error rate.

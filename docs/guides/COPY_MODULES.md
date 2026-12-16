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
identified individually. No observation model corrects a systematic failure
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
redundancy and detection quality separately. Dosage still includes state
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

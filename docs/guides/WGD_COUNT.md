# Native gene-count DL/WGM analysis

`nwkit wgd-count` searches non-root species-tree branches for one retained
genome multiplication at a time. It is an experimental, native count model,
not a substitute for synteny, gene-tree attribution, or an allopolyploid model.
No known WGD branch is required. Multiplicity is supplied, not inferred.

```sh
nwkit wgd-count -i species.nwk --counts families.tsv \
  --bootstrap 199 --seed 71 -o events.tsv --model-out count-model.json
```

For a long scan, keep one `--fit-checkpoint` outside the result directory.
With `--background-only`, the command stops after the verified background fit.
Run again with the same inputs and search settings and without that flag to
complete the observed branch scan. Each completed position or burst fit is
saved in the same atomic checkpoint, so a run interrupted during a branch
reuses those fits as well as the completed branches. A third run can
enable bootstrap and add
`--bootstrap-checkpoint`, reusing the completed observed fits. The fit
checkpoint binds the tree, counts, fitting settings, and numerical runtime.
Both checkpoint types also bind NWKIT's Python sources except the standalone
tree drawing modules and the version-only package declaration. From 0.48.0,
they also bind the SHA-256 of the compiled `nwkit._kernels` extension.
Changes to shared helpers, fitting code or the extension binary require a
fresh checkpoint. Resume earlier runs in their original installation.

With `--bootstrap-checkpoint`, successful background and position fits in
unfinished draws are also saved in a sibling `*.partial.sqlite3` file.
Keep both files for restart. The sidecar is removed when calibration completes.
Convergence failures leave the affected fits unfinished and retain successful
fits for restart. No calibrated table is published while any draw is unfinished.

With the default `--bootstrap 0`, results are exploratory candidates: p-values
are `NA` and `count_support=not_calibrated`. Increasing the number of bootstrap
datasets improves Monte Carlo precision, not model adequacy. A p-value is never
an event posterior probability. The command can be computationally expensive.

With `--model-out`, optionally set `--background-adequacy-draws 999` to compare
the observed species means, zero-copy and multiple-copy fractions, and the
within-family mean count difference between each clade and its complement
with simulated datasets. Both sides of each contrast need observations in a
family. The diagnostic preserves the original missingness and ascertainment,
uses an independent seeded random stream, and does not refit each dataset.
The JSON includes pointwise 95% simulated ranges and a joint discrepancy
within each group of summaries. Half the draws set the standardization;
the remaining draws show the empirical range of the standardized RMS with
the dependence between taxa and branches preserved. Constant or entirely
unobserved summaries cannot contribute to that joint discrepancy. Low tail
fractions flag limitations of the fitted background; they are descriptive,
not goodness-of-fit P-values, and do not change genome-event P-values or calls.

See the [scientific audit](../validation/WGD_SCIENTIFIC_VALIDATION.md) for
independent numerical and simulation evidence. In its small deliberately
misspecified local-SSD pilot, the branch-burst AIC gate still admitted conditional
WGD support in 1/12 datasets. This is not calibrated protection against SSD, and
the pilot does not establish population error rates.

## Relative detection from conserved orthogroups

For a sensitivity analysis, reserve a random panel from the **unfiltered**
OrthoFinder table before root-clade filtering or subsampling. Use the same
remaining families for both fits. The estimator requires no target species list.

```sh
nwkit wgd-detection -i Orthogroups.GeneCount.tsv --seed 71 --panel-fraction 0.2 \
  --panel-out calibration.tsv --counts-out fit.tsv --report-out coverage.tsv -o detection.tsv
nwkit wgd-count -i species.nwk --counts fit.tsv -o reference.tsv
nwkit wgd-count -i species.nwk --counts fit.tsv --detection-tsv detection.tsv -o sensitivity.tsv
```

Input starts with `Orthogroup` (optional trailing `Total` must match) or
`family_id`, then at least three unique species columns of complete,
nonnegative integer counts. Use exact tip names. Supply an optional
`--counts eligible.tsv` to restrict the fit to an existing subset, for
example one satisfying `--ascertainment root-clades` in both subsequent
commands. Species and per-family counts must agree before capping.
Without this option all remaining rows enter the fit. At least two must
remain and each needs an observed copy.

The split reserves the floor of the fraction times the number of raw
families (default fraction 0.2, seed 1), permuting sorted IDs with PCG64.
It excludes **all** reserved IDs from the fit, even those that fail the
conservation criteria. Each focal tip uses families present in at least
90% of the other tips and single-copy in at least 80% of those other tips.
Inspect `panel_size` and `coverage` (fraction present) for each tip.
Small panels can be unstable. Repeat with other seeds to check sensitivity.

If every marker was truly present and copies are independently detected
with probability p, the observed count generating function H satisfies
H(1 − 1/p) = 0. The estimator searches for the first sign crossing from
p = 1 down to 0.55, reports the root as `uncalibrated`, then divides by
the median across tips and caps at one. Empty panels or unresolved roots
stop estimation. The median assumes a relatively complete reference
cohort. Common deficits are invisible, and true lineage losses, isoforms,
correlated expression and grouping errors can distort the proxy. This is
an exploratory relative estimate. The count likelihood and bootstrap treat
it as fixed. Keep checkpoints separate for each dataset, split and condition.

## Inputs

The rooted species tree needs unique named tips and all non-root lengths,
expressed in consistent units. Polytomies are allowed; unary nodes are not.
Rooting follows the shared [CLI conventions](CLI_TSV_CONVENTIONS.md).

The count TSV has `family_id` plus exactly one column per species-tree tip.
Rows have unique nonempty family IDs and nonnegative integer counts. Missing
markers follow `--missing-values`; absence of a gene is `0`, unavailable data is
missing. Every included family must have at least one observed copy.

The default `--copy-number-cap 0` retains all counts. With a positive cap,
choose the observation rule before fitting.

- `--copy-number-cap 100` uses `--copy-number-cap-mode clip` by default.
  Values above 100 enter the likelihood as exactly 100.
- `--copy-number-cap 100 --copy-number-cap-mode censored` treats both 100
  and 851 as “at least 100”. For a detected tip count Y and cap C, the final
  observation category has probability P(Y ≥ C). Smaller counts remain exact.
  The terminal kernel sums this tail without truncating it at the ancestral
  state bound. Ancestral and pulse states still require the doubling check.

The observation rule applies after detection, including in bootstrap refits
and adequacy draws. Both modes preserve families, zeros and missing cells.
Model JSON records the cap, mode and number of values reduced (`num_clipped_cells`,
strictly above C). In censored mode `num_censored_cells` includes equality.
Changing modes requires a fresh fit. Heavy censoring can leave expansion rates
poorly constrained. Inspect boundary and convergence diagnostics.

```text
family_id	A	B	C
f001	2	2	1
f002	1	NA	0
```

The observation/ascertainment contract matters:

- Families must descend from an ancestral family present at the species root.
  Later de novo family origins, horizontal transfer, arbitrary gene-family
  splitting/merging, and filtering to selected count patterns are not modeled.
- The likelihood is conditional on at least one observed copy, with separate
  conditioning for each missingness pattern. `--ascertainment root-clades`
  instead requires observation in every immediate root-child clade and uses
  that selection probability in the likelihood. This conservative selection
  excludes lineage-restricted families without treating the excluded rows as
  losses. Every supplied row must satisfy the selected condition. Arbitrary
  additional count-pattern filters are not implemented.
  Exact conditioning for a multifurcating root has exponential cost in the
  number of root-child clades; a highly unresolved root can be computationally
  prohibitive. Do not resolve it arbitrarily to accelerate inference.
- `--detection-tsv` accepts `leaf_name,detection_probability` for known binomial
  detection probabilities in `(0,1]`. It must exactly cover the tips. These
  probabilities are supplied, not estimated, and are not substitutes for
  modeling correlated annotation failures or uncollapsed isoforms/haplotypes.

Background rates default to separately estimated duplication/loss rates on
terminal and internal branches. `--rate-model homogeneous` uses one pair.
`--rate-groups-tsv` overrides these with `branch_id,regime` rows covering every
non-root branch. IDs are the input IDs from `nwkit nwk2table`, not row numbers.
Too many unconstrained rate groups can make a genome event unidentifiable.

Family rates default to a four-category, mean-one gamma quantile approximation
with fixed shape 1. `--family-gamma-shape none` selects homogeneous families;
otherwise vary the fixed shape/category count to check sensitivity. It is not
continuous gamma integration or inference of the gamma shape.

## Probability Model

Each copy follows a linear birth-death process with group-specific duplication
rate lambda and loss rate mu. For a single copy, extinction probability is `a`
and the positive descendant count is geometric with parameter `b`. Independent
ancestral copies are convolved. These branch probabilities include paths that
temporarily exceed the represented state range and then return.

At multiplication factor `m` and retention `q`, `n` copies become
`n + Binomial(n*(m-1),q)`. This retains the original copy at the event, with
subsequent loss in the branch DL process. `q=0` exactly recovers the background.
This is a retained-copy pulse, not an instantaneous complete chromosome-doubling
and correlated-loss model. The positive geometric root mean is estimated.

Pruning sums latent copy counts and averages family rate categories. Survival
conditioning is applied **after** averaging categories. Missing tips have a
flat observation likelihood. Zero observed copies have a binomial observation
likelihood, not the same treatment as missing data.
When survival probabilities approach the floating-point limit, the likelihood
computes observation conditioning in log space for the affected missingness
patterns.

When the likelihood stalls close to a constrained optimum, the fitter can
take a Newton step along the free parameters. It checks positive curvature,
compares the likelihood to the independent starts, and verifies the projected
gradient at two difference scales against the same tolerance of `1e-5`.
Both scales use fourth-order differences. Near a parameter bound the stencil
shifts toward the available side while keeping all evaluations inside the box.

State probabilities and root tails are never renormalized to hide omitted
mass. Every fitted model is checked by doubling the maximum count state and
requiring the maximum per-family log-likelihood change to be below
`--state-tolerance`. Failed optimization or truncation checks abort the scan.
The initial upper count is `max(8, largest observed count + 2)`, so
`--max-states` must allow at least twice that value. If the input does not
fit, the command reports the largest observed count, its family and species,
and the lower bound on the required setting. This is not a recommendation to
discard high-copy families or a guarantee of convergence at that setting.
This is a numerical convergence diagnostic, not a mathematical uniform error
bound over all parameter values. Numerical rate bounds and root-mean upper
bounds are recorded in JSON; inspect `nuisance_bound_reached`.
The TSV reports this event-fit flag separately from
`background_nuisance_bound_reached` and `branch_burst_nuisance_bound_reached`.
Inspect all three: an event fit away from numerical bounds does not certify
its fitted null or SSD competitor. These diagnostics do not change the native
support status or provide calibration against SSD heterogeneity.

## Search And Calibration

Default event fractions `.25,.5,.75` are a finite grid measured from the branch
parent. Each candidate is separately refitted with one genome event. This is
not a simultaneous multiple-event search and does not produce dated-event
confidence intervals. `--candidate-branches` restricts the search; bootstrap
calibration repeats that exact branch set and fraction grid.

`--fixed-events-tsv` can condition the search on prespecified events at
distinct positive-length branches. Columns are `branch_id`, `retention`
in `(0,1]`, `event_fraction` in `[0,1]` measured from the parent, and
integer `multiplicity` of at least two. Those branches are excluded from the
search. Their pulses remain fixed in the background, candidate, branch-burst,
and simulated-null models; JSON records them in `fixed_background_events`.
This is a conditional sensitivity analysis, not joint event inference or
calibration over the selection of background events. `wgd-tree` can use these
models when every fixed event is a doubling, and marks origins only at the
additional candidate under test.

The statistic is twice the event-versus-background log-likelihood improvement.
The bootstrap simulates from the fitted null, preserves tip detection and each
family's missingness mask, conditions on observation, refits the null, and
repeats the complete candidate search. A candidate's corrected p-value uses
the simulated **maximum** statistic over all searched branches. The plus-one
estimate is `(1 + exceedances)/(1 + draws)`. Failed simulated refits abort;
draws are not silently discarded. This handles the finite search and retention
boundary but remains a plug-in, model-conditional calibration, not a supremum
test over nuisance parameters or guaranteed composite-null error control.
The model JSON's `bootstrap_tail_audit` reports the exceedance count and a
pointwise 95% Clopper-Pearson interval for the underlying simulated tail
probability. `alpha_resolution=overlaps` means more draws may be needed to
resolve Monte Carlo uncertainty near `--alpha`. This interval is not a
confidence interval for a biological event and does not change the TSV call.
Use `--bootstrap-workers` to run multiple null refits concurrently. Use one
BLAS thread per worker (for example, set `OPENBLAS_NUM_THREADS=1` and
`OMP_NUM_THREADS=1` before launching the command) and allow memory for one
fit per worker. Simulation and reduction order stay the same for a fixed seed.
Use `--scan-workers` to fit WGD positions and the branch-burst comparison on
the observed counts concurrently after the common background fit. A single
candidate branch with the default three event positions can use up to four
workers. Reserve one core and memory for a fit per worker. The observed scan
and null bootstrap run in sequence, so their worker pools do not multiply
each other.

For long scans, `--bootstrap-checkpoint /path/to/bootstrap.json` saves each
completed null refit. Rerun with the same file inputs, search settings, seed,
and implementation to fill missing draws; worker counts may change.
The draw target may stay the same or increase, but not decrease. Decide the
new total independently of the interim result; this is not a sequential test
or an adjustment for optional stopping. The observed fit is recomputed and
checked before reuse. The original draw order is preserved even after
out-of-order worker completions. This file
is separate from the final TSV and model JSON and cannot replace an input or
another output. Do not edit or share checkpoints between distinct analyses.

Each candidate also has an independently fitted branch-burst alternative:
the branch gets its own continuous DL rates without a genome pulse. The
`burst_minus_event_aic` comparison is a conditional diagnostic, not a calibrated
test of arbitrary SSD heterogeneity. It counts the fitted continuous parameters,
not the searched event-fraction grid. The bootstrap, not AIC, handles grid search.

## Outputs And Interpretation

The primary TSV uses stable `species_event_id` clade hashes, input `branch_id`,
descendant taxa, event fraction, retention, likelihoods, branch-burst diagnostic,
bootstrap p-value/Monte Carlo SE, state error and explicit support status.
`count_supported_conditional` requires a bootstrap p-value at/below `--alpha`
and a positive branch-burst diagnostic. It is **not** a WGD conclusion: synteny,
family-definition quality, detection and rate sensitivity remain necessary.

JSON records rates in inverse input branch-length units, conditioning, root
prior, family categories, branch groups, state checks, bootstrap statistics,
seed and limitations. Each candidate also records its branch-burst group
assignments, so those fitted rates can be mapped back to branches. Related file
outputs are staged together and cannot
replace declared inputs. Only the primary TSV may use standard output.

Count likelihoods cannot classify individual gene-tree duplication nodes.
They also cannot distinguish allopolyploid donor divergence from the genome
multiplication time. Use unresolved labels when those distinctions are needed.

## Verification

`tests/test_wgd_count_model.py` compares transitions with an independently
constructed large-state CTMC matrix exponential, brute-force pruning,
probability normalization, limiting cases, units and unbounded simulations.
`tests/test_wgd_count_fit.py` checks candidate recovery and branch-burst
comparisons on small examples. These checks validate implementation behavior,
not empirical false-positive rates across real genome-analysis conditions.

The scientific foundation is the gene-count birth-death/retained-WGD class of
[Rabier, Ta and Ane (2014)](https://doi.org/10.1093/molbev/mst263), with the
importance of rate heterogeneity and event-search calibration illustrated by
[Zwaenepoel and Van de Peer (2020)](https://doi.org/10.1093/molbev/msaa111).
This command is an independent, limited implementation, not a claim of software
or inferential equivalence to those studies.

## Partially pooled branch rates

Use `--rate-model relaxed --bootstrap 0` to compare a branch-variable
background with that same background plus a genome pulse. The mean log rates
are grouped into internal and terminal branches by default. A
`--rate-groups-tsv` can specify other groups. Each positive-length branch has
two normally distributed log-rate deviations. All groups share a bivariate
covariance, regularized by one prior branch with log-rate standard deviation
0.5. Zero-length branches have identity transitions.

The background uses empirical Bayes updates from a Gaussian approximation
around the fitted rate mode. The covariance of this approximation uses the
full family-score cross-product plus prior precision. With a numeric
`--family-gamma-shape` the background starts from that value and estimates
the shape. Use `none` for homogeneous family rates. The background's group
means, covariance, and gamma shape are shared across the pulse scan. Root
mean, branch rates, and retention are fitted for each candidate. Retention is
evaluated at each specified branch position. The approximate marginal
likelihood integrates the log-rate deviations with the Fisher-curvature
Laplace approximation. Model JSON also reports convergence of the
hyperparameter updates and the fitted branch rates.

The count table adds `comparison`, the two approximate marginal log
likelihoods, and `delta_marginal_aic` (pulse minus background). Negative values
favor the pulse. `likelihood_ratio_statistic` records twice the marginal
likelihood gain in this mode. The branch-burst columns are unavailable.
These scores are exploratory and the position grid is unpenalized.
`--fit-checkpoint` saves the in-progress background every ten optimizer
iterations as well as completed background updates and position fits. Increase
`--max-iterations` or `--relaxed-hyper-iterations` to resume after the
corresponding limit. Candidate fitting starts after the background
hyperparameters converge. A separate background job can run with
`--background-only`; then use the same fit checkpoint for the scan.
Checkpoint matching allows different compute nodes with the same numerical
build, Python and package versions, processor architecture, and explicit
numerical environment settings. NWKIT lists mismatched fields on rejection.
Relaxed checkpoints also check the compiled extension. Keep the original
checkpoint and start a separate scan if the build or runtime has changed.
`--scan-workers` limits parallel WGD positions, gamma categories in background
fitting, and the two independent starts of the initial shared-rate fit.
The starts are considered in the same order as in a serial fit and use the
same convergence checks. Set BLAS threads to one when using multiple workers.
`--background-adequacy-draws` checks the observed counts against simulations
conditional on the fitted branch rates.

### Memory and concurrency

Use `--memory-gb` to plan memory use across concurrent relaxed fits and
`--scan-workers` to bound the number of workers. The memory setting is an estimate
in GiB. Allow headroom for latent state expansion and numerical-library
allocations. `--family-batch-size` limits the families in each block; zero
automatically selects a block size. Large worker pools map read-only observations from one temporary local copy.
The blocks contribute to the same
likelihood, gradient, Fisher information and independent convergence checks.
The observation cap and its censored tail probability are separate from the
latent state bound. Batching includes all input families.

### Joint pulse selection

Add `--max-joint-events N` (N ≥ 2) to the relaxed count scan. NWKIT starts
from the best single pulse if it improves marginal AIC. It then tries adding
one pulse on each remaining candidate branch, at each position on the grid.
Every fit re-estimates the branch rates, root mean, and retention of all its
inferred pulses together. NWKIT checks each accepted pulse by dropping it
and refitting, and continues checking additions and removals until marginal
AIC stops improving or the event limit prevents further additions. The
background rate hyperparameters stay fixed. By default the locations of
accepted pulses also stay fixed during subsequent fits. Supplied fixed events remain fixed and are
outside the inferred event limit.

The single-pulse columns remain available. The joint columns record selection,
joint retention and position, and how much marginal AIC increases when the
pulse is removed and the remaining model is refitted. The model JSON
`joint_selection` records the final model, selected pulses, and whether
the event limit was reached. The search is stepwise and can miss combinations
that improve the fit only when added together. The position grid and search
over event sets are unpenalized. Use the scores as exploratory evidence.

Use `--joint-refine` to reconsider accepted positions at each round,
including when the event budget is full. The search can move a pulse to
an eligible parent, child or sister, or collapse a pair sharing a split
onto one of its branches or a shared stem. Each proposed set re-estimates
all free retention probabilities and branch rates. This can be expensive
and remains a local search. It never moves a supplied fixed event.

With `--joint-null-draws N --model-out model.json`, simulate N replicates
under the fitted relaxed background including supplied fixed events.
Each draw starts a fresh background fit and repeats the same branch,
position and joint search. In `joint_selection.null_search` the statistic
is the largest final removal cost, zero for an empty selection. Branch
tails equal (1 + number of maxima at least as large) / (N + 1). Results
are conditional on the fitted rates, detection and observation model.
This is a complete-null diagnostic for additional pulses, not conditional
error control when other true pulses have also been inferred. It does
not change candidate labels. A prespecified ancestral pulse can be
included through `--fixed-events-tsv`. Null replicates do not reuse fits
or resume from the observed checkpoint. Select the draw count in advance.

For sensitivity analysis use
`nwkit.wgd_count_profile.pulse_profile(model, rates, root_mean, max_count, event)`.
Put other pulses in `model.fixed_events` and keep the focal branch free.
`active_fraction` mixes the focal scenario with no focal pulse across
families before ascertainment. For example, a 50% active fraction with
q = 0.4 has the same mean retention as a uniform q = 0.2. A positive
`post_loss_factor` scales loss between the event and the child. For the
SSD alternative set q = 0 and add `ssd_extra_rate` to the duplication
rate on the focal branch in active families, before family-rate scaling.
The result contains conditional per-family log likelihoods and the maximum
state-doubling error. Compare scenarios with the same observations and
nuisance parameters. These fixed-parameter contrasts are separate from
refitted marginal AIC and are not independent tests of WGD.

With `--joint-search screened`, the first refits in each forward round cover
the top `--joint-screen-branches` branches from each of two rankings. One ranking
uses the one-sided score for retention at zero under the current model, and the
other uses the single-pulse marginal AIC. The shortlist includes every grid
position for each of those branches. If no shortlisted fit improves marginal
AIC, NWKIT checks the remaining additions. A successful shortlist can miss a
better addition and change subsequent rounds. The initial single-pulse scan
and removal fits still cover all eligible branches or selected pulses,
respectively. The default `--joint-search exhaustive` checks all additions
in every round.

`--scan-workers` also parallelizes the joint candidate fits. The same
`--fit-checkpoint` carries completed joint fits across retries; the
usual input, source, and runtime checks apply. In large relaxed scans or when
`--memory-gb` is active, newly fitted joint trials are saved in a companion
`<fit-checkpoint>.joint.sqlite3` file. Keep it alongside the JSON to reuse
those trials.

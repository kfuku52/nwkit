# Reconciled gene-tree dating

`nwkit radte` dates a rooted gene tree while **sharing one age parameter for
every species speciation event**. All corresponding paralog nodes receive
exactly that age, including in uncertainty samples. The default native backend
needs neither R, Notung, nor MCMCTree.

This is a new, experimental estimator, not a reproduction of `ape::chronos` or
MCMCTree posteriors. Numerical tests check likelihoods, derivatives, integration,
constraints, and serialization. Broad simulation-based accuracy and interval
coverage validation is still needed before treating it as an established
replacement for a Bayesian dating analysis.

The objective functions and rate integration are derived in [RADTE_MATH.md](RADTE_MATH.md).
Measured workloads and their limitations are recorded in [RADTE_VALIDATION.md](../validation/RADTE_VALIDATION.md).

External species-age intervals, fixed/bounded/ensemble comparisons, and separate
input versus conditional uncertainty summaries are described in
[Species-age uncertainty](RADTE_SPECIES_UNCERTAINTY.md).

## Inputs and quick start

```sh
nwkit radte --gene-tree examples/radte/gene.nwk \
  --species-tree examples/radte/species.nwk \
  --species-map-tsv examples/radte/species-map.tsv \
  --reconcile lca --max-age 30 --out-prefix results/family
```

The species tree must be rooted, binary, ultrametric, and measured in time units.
The rooted gene tree must have positive substitution branch lengths. Tip ages
are zero. Species node ages are fixed to the species tree unless supplied in
`--species-node-bounds-tsv` with columns `node`, `age_min`, `age_max`.
Internal species names used in that file must be unambiguous. Time units are
preserved; estimated rates are substitutions per site per time unit.

Choose one reconciliation source:

* `--generax-nhx family.nhx`: retain GeneRax `S` and `D` annotations; transfers
  are rejected because a bifurcating dating model cannot represent them. If its
  species-node names differ from the dated species tree, supply
  `--reconciliation-species-tree generax-species.nwk`. This reads names (including
  numeric labels) in Newick format 1 and maps identical rooted descendant clades;
  only the dated `--species-tree` supplies ages. Incompatible topologies fail.
* `--gene-tree family.nwk --notung-parsable family.parsable.txt`: read existing
  Notung output; no Notung executable is needed.
* `--gene-tree family.nwk --reconciliation events.tsv`: reuse a `nwkit
  reconcile` table or a RADTE `.events.tsv` table.
* `--gene-tree family.nwk --reconcile lca`: run the existing native LCA
  reconciliation directly. Use the standard species-map options. LCA assumes
  duplication/loss and a correct rooted topology; it is not a GeneRax likelihood
  search or a model of incomplete lineage sorting.

Duplications are constrained to their reconciled species branch; duplications
above the species root require an explicit `--max-age`. All time-order and
calibration constraints are retained. Inconsistent or infeasible constraints
fail with an error instead of being silently removed.

## Native statistical models

Without an alignment, branch lengths are treated as exact observations:
`log(b_e / duration_e) = mu + u_e`. Gaussian log rates are marginalized, their
mean and variance are profiled, and a constrained optimizer estimates ages.
The default has independent log rates. `--rate-correlation rho` uses a stationary
Gaussian AR(1) process per gene-tree edge, integrating the root rate. It is not
a continuous-time Brownian clock. This mode conditions on the supplied root
split, branch lengths, topology, and calibration domain; it does not measure
sequence sampling uncertainty.

Add `--alignment aligned.fasta` to use sequence information. The alignment
must contain exactly the gene tips. DNA defaults to `GTR+G4` and proteins to
`LG+R4` with four fitted FreeRate classes. Use `-m LG+G4` to reproduce the
previous protein default. Explicit choices include JC69, HKY, F81, Poisson,
and LG-F. HKY kappa, GTR relative exchangeabilities, and gamma shape are fitted
on the unclocked tree unless fixed with their corresponding options. Frequencies
and other fitted substitution parameters are conditional in the dating step.
Use an explicit model when a protein alphabet can also be interpreted as DNA.

```sh
nwkit radte --gene-tree family.nwk --species-tree species.nwk \
  --species-map-tsv species-map.tsv --reconcile lca --max-age 100 \
  --alignment family.fasta -m HKY+G4 \
  --uncertainty bootstrap --bootstrap-replicates 100 --out-prefix results/family
```

### Native site-rate mixtures

Append a site model to any native DNA, protein or codon model in
`-m` or `--model`. The following arguments extend the alignment example above.

| Model string | Site rates |
|---|---|
| `GTR+R4` | Four estimated rates and weights (FreeRate) |
| `LG+R4` | Four estimated rates and weights with the LG matrix and frequencies |
| `LG+I+R6` | Invariant sites and six variable classes |
| `GY+F3X4+R4` | Four classes shared across codon sites |
| `ECMK07+R4` | Four classes, retaining the native nucleotide-change unit |
| `HKY+I+G4` | Invariant sites and four equal-probability gamma categories |
| `JC69+I` | One variable rate and invariant sites |

A bare model such as `-m GTR` uses one homogeneous rate. Use `-m GTR+G4`
to request four gamma categories. `GY` and `JC` are aliases for native
`GY94` and `JC69`. `GTR+F`, `HKY+F` and `F81+F` make their existing
empirical frequency estimates explicit. Omitting the model enables automatic
alphabet detection. An explicit gamma shape or category count keeps gamma
rates even when the detected alphabet is protein.

The legacy `--substitution-model`, `--gamma-categories`, `--codon-frequencies`
and `--iqtree-model` options still work with their previous defaults and
emit a deprecation warning. For example, replace `--substitution-model gy94`
with `-m GY+F3X4+G4`, or `--substitution-model gtr --gamma-categories 1`
with `-m GTR`. Do not mix these options with `-m`.

`+R` and `+G` each default to four categories.
Specify 2–1024 variable classes explicitly with `+Rk` or `+Gk`. Choose one
distribution and omit `--gamma-categories` with a rate suffix. `--gamma-shape`
fixes gamma shape only. Use `LG+F` for empirical protein frequencies, or append
`+F`, `+FQ`, `+F1X4` or `+F3X4` to a codon model instead of
`--codon-frequencies`. With `--sequence-engine iqtree`, `-m` passes the complete IQ-TREE model.

For a fixed mixture supply both `--free-rate-rates 0.2,0.8,1.3,2` and
`--free-rate-weights 0.2,0.3,0.4,0.1`. Rates must be nonnegative with at least
one positive value and weights must be positive. With `+I` specify
`--invariant-fraction 0.15` to fix the invariant probability in [0,1).
The lists describe variable sites only. Weights sum to one after normalization.
With invariant fraction *p*, variable weights are multiplied by 1−*p* and
rates divided by 1−*p*, keeping the expected rate across **all** sites at one.
A site draws its category once for the whole tree.

The unclocked prefit estimates unfixed parameters. FreeRate uses two starting
mixtures and jointly optimizes log rate and weight ratios relative to the last
variable class, bounded at ±16. Fitted invariant probability uses a logit from
−18 to log(99). These are local optima. Dating and conditional intervals hold
the mixture fixed. Bootstrap fits re-estimate the same free parameters.
The manifest and quadratic summary metadata include effective `category_rates`
and `category_weights`, the invariant fraction, ordered variable-only
`free_rates` and `free_weights` for replay, and prefit boundary diagnostics.
Inspect `indistinguishable_categories` before interpreting individual classes.
Tied rates and a zero variable rate alongside invariant sites can leave
individual weights unidentified.

Native pruning groups sites with identical observations below each node.
The C++17 kernel releases the Python GIL and calls SciPy BLAS for dense protein
and codon projections. NWKIT builds this kernel with the package. There is no
separate aioi installation. See [aioi attribution](../../LICENSE.aioi).

### Starting a native GTR or LG fit from previous estimates

Keep `-m` as the model to fit. Pass IQ-TREE's fitted parameter string from
the AliSim example in its `.iqtree` report separately, for example

```sh
nwkit radte --gene-tree family.nwk --species-tree species.nwk \
  --species-map-tsv species-map.tsv --reconcile lca --max-age 100 \
  --alignment family.fasta -m GTR+R4 \
  --initial-model 'GTR{1,2,1,1,3}+F+R4{0.2,0.1,0.3,0.6,0.3,1,0.2,2.5}' \
  --out-prefix results/family
```

For proteins, use the same command with a protein alignment and the model
arguments `-m LG+R4 --initial-model 'LG+R4{0.2,0.1,0.3,0.6,0.3,1,0.2,2.5}'`.
LG retains its published exchangeabilities and amino acid frequencies.

For discrete gamma rates, the number in braces is the initial shape α.
For example, `-m GTR+G4 --initial-model 'GTR{1,2,1,1,3}+F+G4{0.6}'` or
`-m LG+G6 --initial-model 'LG+G6{0.8}'` starts a single fit that re-estimates
α. The separate `--gamma-shape` option fixes α and cannot be combined with
these starts.

Use estimates from the same alignment. Each FreeRate pair is a weight
followed by its rate. All values must be finite and positive. The base model,
rate distribution (`+R` or `+G`) and category count must match. For GTR, supply AC, AG, AT, CG, CT and
optionally GT (default 1). RADTE recomputes empirical nucleotide frequencies
even if the string includes the optional `+F{...}`.

The first start uses the supplied parameters within the existing optimizer
bounds. FreeRate retains its independent second start and selects the best
converged fit. Every fit re-estimates branch lengths, site-rate parameters
and, for GTR, exchangeabilities. Local optima, run time and inferred dates can change. The run
manifest records the supplied string under `options.initial_model`.
Bootstrap refits follow the usual procedure. This option requires native
alignment inference with GTR or LG and `+Rk` or `+Gk`, no `+I` and no fixed GTR
exchangeabilities or FreeRate vectors. `LG+F` is a different model and
cannot use an LG start.

### Using multiple CPU cores

Add `--sequence-threads auto` to a native alignment fit, or specify a limit
such as `--sequence-threads 8`. The default is 1. For example, using the
alignment inputs above,

```sh
nwkit radte --gene-tree family.nwk --species-tree species.nwk \
  --species-map-tsv species-map.tsv --reconcile lca --max-age 100 \
  --alignment family.fasta -m GTR+R4 \
  --sequence-threads auto --out-prefix results/family
```

NWKIT first distributes the positive-rate categories. When additional cores
are available, workers share the transition tables for each category and
split the matrix calculations and independent subtrees. Workers take the
next batch of subtrees as they finish, so a single-rate model can also use
multiple cores. Threads and work buffers are reused across optimizer
iterations. For DNA, RADTE can combine more sites in a block when their
subtree patterns compress well. It uses a dedicated four-state transition
calculation and reconstructs normalized partials from the child messages
during differentiation. The block layout and gradient summation order are
independent of the thread count. Changing the layout between software
versions can produce small floating-point differences.

- `auto` estimates work from tree size, distinct patterns, states and positive
  categories. It uses up to eight available CPUs, and one thread inside each
  bootstrap worker process. Small inputs often run fastest on one core.
- An explicit count applies **per fit**, including bootstrap refits. For
  example, `--bootstrap-workers 2 --sequence-threads 4` can use eight CPU
  threads for the refits. Concurrent profile searches share the fit's
  thread budget. Limit BLAS threads separately to avoid nested pools.
- The requested count is an upper limit. The number of categories and tree
  shape can leave some cores idle. Highly unbalanced trees expose fewer
  independent subtrees. Extra concurrent categories require additional
  transition matrices and workspace, especially for codon models. RADTE
  estimates the space for each category's transition and derivative tables
  assuming distinct branch lengths. When multiple pairs would exceed 1 GiB,
  it limits concurrent categories and assigns remaining cores to subtrees.
  One pair can exceed this target. When the tables fit in cache, RADTE can
  compute site probabilities and gradients one block at a time. This avoids
  repeating the forward traversal on long alignments. If the working set
  still exceeds the cache budget, RADTE recomputes partials as needed.

Use `--iqtree-threads` with the external IQ-TREE engine.

### Codon alignments

Select `-m GY+F3X4+G4`, `-m ECMK07+G4`, or `-m ECMrest+G4` explicitly for CDS.
DNA/codon content cannot be distinguished reliably by alphabet or sequence length,
so the standalone command does not infer a coding frame from DNA input.

| Model | Exchangeabilities | Default frequencies |
|---|---|---|
| `gy94` | One-base changes, transition multiplier κ and nonsynonymous multiplier ω | `f3x4` |
| `ecmk07` | Published unrestricted Kosiol et al. (2007) matrix, including multi-base changes | Published matrix frequencies |
| `ecmrest` | Published restricted matrix; direct changes differ at one base | Published matrix frequencies |

GY94 estimates one shared κ and ω in the unclocked prefit; `--kappa` and `--omega`
fix them. Dating and profile intervals condition on those fitted values. Plain ECM
has no fitted κ or ω multiplier; specifying these controls for ECM is an error.

The `+F` suffix replaces frequencies with observed unambiguous codon counts
plus a 0.5 pseudocount per sense codon (the analogue of `+F`, with explicit smoothing).
`f3x4` uses position-specific base counts, `f1x4` pools positions, and `fq` uses equal
sense-codon frequencies. Base-count modes add 0.5 per base per position, then
normalize products over sense codons. Ambiguous codons contribute a base only when
that position is resolved by all compatible sense codons. `model` selects published
frequencies for ECM and is invalid for GY94.

The first implementation supports **standard genetic code 1 only**, for all three
models. `--genetic-code` rejects other codes. Sequence lengths must be multiples of
three. In-frame `---` and ambiguous codons are integrated over compatible sense
states; partial gaps and codons compatible only with stops are errors, including
terminal stops. Stops must be dealt with explicitly during upstream alignment
preparation. Bootstrap resamples complete codon columns.

All codon branch lengths and rates use **expected nucleotide changes per codon
site**, or that quantity per time unit. Multi-base ECM transitions contribute their
Hamming distance to the normalization. This differs from unit codon-event rate:
for a fixed matrix, convert to event units by multiplying by `-sum(pi * diag(Q))`.
Do not reuse DNA-per-nucleotide branch lengths or unconverted external codon
likelihood summaries as if their units were identical. The unclocked sequence
prefit estimates branch lengths from the alignment in the selected model's units.
The manifest records the unit, state order, genetic code, frequencies, and fitted
parameters. Independent IQ-TREE tests compare fixed-tree ECM likelihoods after
converting its codon-event branch units.

```sh
nwkit radte --gene-tree family.nwk --species-tree species.nwk \
  --species-map-tsv species-map.tsv --reconcile lca --max-age 100 \
  --alignment family.cds.fasta -m GY+F3X4+G4 \
  --uncertainty profile --interval-level 0.95 --out-prefix results/family \
  --figure-out results/family.pdf
# Use -m ECMK07+F+G4 for empirical exchangeabilities
# with frequencies estimated from this alignment.
```

The original ECM numerical data are packaged with their source recorded in each
file: [Goldman laboratory supplementary material](https://www.ebi.ac.uk/research/goldman/empirical-codon-models/),
Kosiol, Holmes & Goldman (2007), *Molecular Biology and Evolution* 24:1464–1479.

The sequence likelihood uses scaled pruning and analytic branch derivatives.
The two edges adjacent to the root are combined into their unrooted length
before constructing a full-covariance quadratic approximation in log lengths.
Native marginal inference integrates Gaussian log rates analytically conditional
on one root-rate contrast, then integrates that contrast by adaptive-order
Gauss-Hermite quadrature. It estimates the log-rate mean and SD together with
ages. This construction avoids treating a reversible likelihood's root split
as an independently observed branch length.

The default `--inference auto --likelihood auto` uses this marginal method when
the quadratic approximation is usable and passes exact likelihood and
standardized-score checks at fitted rate states. If the approximation is
unavailable or fails those checks (including checks during profile-interval
exploration), it refits the point estimate and requested profile intervals using exact sequence likelihood
and conditional joint MAP. That fallback estimates rate SD from the non-root
branches and holds it fixed; it is a different estimator, explicitly recorded
in diagnostics and the manifest. Numerical quadrature failures are reported.
`--inference marginal` forbids fallback. `--likelihood exact` selects exact
conditional joint MAP. No native output is labeled an MCMC posterior.

`--rate-sd` fixes log-rate SD. Zero specifies the strict-clock limit for
sequence inference. Two-tip sequence dating requires this option because rate
variance cannot be estimated from one unrooted length.
In tree-only mode, zero SD requires branch lengths consistent with a strict
clock under the chronology constraints; inconsistent inputs are rejected.
Rate-bootstrap intervals are unavailable at the strict-clock limit.

## Large native trees

For point estimates on trees with thousands of leaves, use the usual tree
inputs. For alignments, add `--sequence-threads auto` and limit BLAS to one
thread per worker. Memory also depends on the number of distinct patterns,
the alphabet and the number of concurrent fits. Start with one fit at a time.

- Tree-only and native joint MAP fits with more than 256 free parameters
  use L-BFGS-B. RADTE represents each free age as a fraction of its feasible
  interval, respecting all parent ages, shared events, hard calibrations and
  minimum durations. The optimizer stores a short update history and sparse
  constraints. The manifest identifies these attempts with `solver` set to
  `L-BFGS-B`.
- Above 600 unrooted lengths, the native unclocked sequence fit uses square
  roots of lengths and rescales shared model parameters. Physical length
  bounds and the likelihood are unchanged. As with smaller fits, numerical
  optima and estimated rate variance can depend on the starting point,
  especially with short alignments. Inspect all optimizer attempts and
  diagnostics for failed starts and alternative age solutions.
- The dense quadratic approximation still requires at most 600 rooted
  edges. Larger trees with `--inference auto` use exact sequence
  likelihood and conditional joint MAP. Explicit marginal inference still
  requires a validated approximation. Curvature intervals retain their
  separate 600-parameter limit. Profile and bootstrap methods require refits
  and can be much more expensive than a point estimate.

## Uncertainty and diagnostics

The native default `--uncertainty none` reports missing values in both interval columns.
For `profile` and `rate-slice`, the event determines which ages can vary.

| Event in the reconciled gene tree | Age and interval when the method returns intervals |
|---|---|
| Duplication | One age per gene clade within the reconciliation and chronology bounds. A duplication above the species root needs `--max-age`. |
| Speciation | The dated species tree fixes the age. With distinct `age_min` and `age_max` in `--species-node-bounds-tsv`, the copies mapped to that species event share one free age and one interval. |
| Leaf | Age zero, with both endpoints zero. |

The root follows its event type. Transfer and unresolved events are rejected.
A loss has no separate dated node in the surviving gene tree. A fixed age
appears as two equal endpoints. An unavailable interval has missing endpoints.
The `interval_status` field describes the run, so a domain-limit flag can appear
on rows whose individual endpoints did not reach a bound. External
`--species-node-intervals-tsv` annotations leave the fitted ages fixed
unless separate calibration bounds allow them to vary. See
[species-age uncertainty](RADTE_SPECIES_UNCERTAINTY.md).

The native methods have different interpretations.

* `laplace`: conditional curvature intervals, refused at active bounds,
  singular information, or the strict-clock limit. This is an unadjusted normal
  approximation; estimating rate variance from a few branches can give severe
  undercoverage even with a long alignment.
* `studentized`: small-sample adjusted curvature intervals. When rate variance
  is estimated, this uses residual branch degrees of freedom, an `n/df` variance
  correction, and a Student t critical value. Intervals use a logit transformation
  of the feasible age domain, preserving all hard bounds without clipping.
  Supplied `--rate-sd` uses a normal critical value without variance inflation.
  This is an approximate alternative, not a posterior or a guarantee of 95%
  coverage. Point ages and rates are unchanged. Active bounds, singular
  information, the strict-clock limit, and absent residual degrees of freedom
  still make intervals unavailable.
* `profile`: conditional likelihood-ratio intervals; endpoints limited by
  calibrations are explicitly marked. These use asymptotic reference thresholds.
  With sequence input and a supplied `--rate-sd 0`, the likelihood is profiled
  under a known strict clock. An estimated zero rate variance remains an
  unavailable nuisance-boundary case.
* `rate-slice` offers a fast exploratory sensitivity interval for large trees
  with independent rates. Use branch-only data or `--inference joint-map`
  with sequences. For each age, hold the other ages, log-rate mean, SD,
  and fitted substitution lengths (including the root split) fixed. Affected
  log rates change by the log ratio of old to new duration. The program
  brackets the first crossing on each side using the change in summed
  squared log-rate residuals divided by the fitted variance and a one-degree
  chi-square threshold. The Cython search releases the GIL and only visits
  incident edges. It subdivides a bracket if curvature could hide an earlier
  crossing. It needs no sequence likelihood reevaluation or dense Hessian.
  `conditional-rate-slice-domain-limited` flags a search reaching a chronology
  limit. The range ignores uncertainty in all held quantities. In a
  [paired simulation](../../examples/radte/rate-slice-20261215/README.md),
  nominal 95% slices included the true duplication age in 78.0% of short
  and 78.4% of long GTR+R4 families. Use these ranges for sensitivity checks.
  Choose `profile` to refit nuisance parameters. A strict clock has no rate
  slice. With sequences, set `--inference joint-map` explicitly because
  `auto` can select an incompatible marginal fit.
* `exact-log-duration`: a finite-sample Gaussian contrast interval for branch-only
  input with one free age, where every affected duration is a positive multiple
  of `age - offset`. A root duplication above fixed species ages is a common
  eligible case. The method checks this structure and rejects other models.
  It uses a t pivot with estimated variance, or a normal pivot with supplied
  positive `--rate-sd`, then intersects the transformed confidence set with the
  hard domain. It conditions on known rate correlation, the supplied branch
  lengths and root split. It does not apply to sequence likelihoods or general
  internal duplications. See [the derivation](RADTE_MATH.md#exact-log-duration-contrasts).
* `bootstrap`: site resampling with an alignment, or parametric Gaussian-rate
  simulation for branch-only input. It refits each replicate. Marginal sequence
  replicates must pass exact approximation checks; fewer than 90% successful
  fits (and fewer than 20) makes intervals unavailable.
* `input-ensemble`: refit supplied gene-tree and/or species-chronogram samples
  as described below. Percentiles describe variation between conditional fits.

Laplace, studentized, exact-log-duration, profile, and site/rate bootstrap condition on the supplied topology,
reconciliation, and species calibration domain. Shared ages reduce parameter
count but do not ensure identifiability. Inspect nonunique/local-optimum,
boundary, approximation, and interval diagnostics. Fixed species calibrations
are assumptions, not independent evidence of estimation accuracy.

### How the profile search works

Profile intervals refit the other free ages and nuisance parameters. The
search moves outward from the point estimate on each side. When all ages
directly constraining a target are fixed, the native independent clock can
reuse the optimizer constraints and nearby fitted solutions. Coupled ages
use feasible interpolation toward a chronology extreme.

For branch-only and exact joint-MAP fits with independent rates, the search
can prove that a trial age lies inside the interval before optimization.
Holding the fitted substitution lengths constant gives one feasible
objective value. If it is already below the likelihood-ratio cutoff, the
constrained minimum cannot exceed that value. This shortcut skips interior grid
points. The endpoint still requires the profile likelihood. A sequence
refit with multiple starts seeds the second start from rates adjusted to
preserve the fitted lengths before the usual seeded perturbation. This
helps when a branch becomes very short near a calibration.

With the large-tree solver and multiple starts, a single-start search can
propose a bracket. The manifest labels these attempts
`profile-proposal`. Both sides of a proposed crossing must pass full
`--starts` refits within the original normalized age tolerance of `1e-6`.
If the proposal fails, the search repeats with the full start count.
Calibration-limited proposals also receive a full check near the bound.

For large trees, budget time by the number of free age groups. For example,
a 10,000-tip tree with 5,000 independently dated duplications needs 5,000
profile searches. Each search still fits the rest of the tree. The number
of distinct site patterns, optimizer starts and iterations all affect the
cost. With the limited-memory solver, a native sequence fit can search
several groups at once when all free ages have only fixed neighbors.
Coupled ages still benefit from parallel likelihood evaluations within
each search.

For native joint-MAP sequence profiles with independent branch rates,
positive log-rate SD and only fixed neighbors around each free age, the
limited-memory solver also adjusts its coordinates. A change in age can
be offset by a change in branch rate. RADTE estimates this relationship
at the first refit for each target and uses it to scale and move the
variables together. Each evaluation still uses the full likelihood,
rate penalty and analytic gradient. The age and rate bounds, requested
starts and interval cutoff are unchanged. Iteration counts and the final
digits of the endpoints can differ.

RADTE allocates threads to keep rate categories and optimizers busy. For
example, a large `GTR+R4` fit with `--sequence-threads 8` can run four
searches with two threads each. Each pair processes the four categories in
two passes. With less memory or fewer free groups, RADTE can instead run
two searches with four threads each.

Concurrent searches share the tree and site patterns. Each search needs its
own optimization state and likelihood buffers. RADTE targets 512 MiB for
the combined transition tables and traversal buffers when splitting the
work. Total process memory can be higher. The thread count does not change
the number of starts, the endpoint tolerance or the order of diagnostics.

`--starts`, `--maxiter` and `--seed` control the full fits. Numerical solver
failures during the regular search trigger intermediate half-steps, with
at most 32 failed attempts per requested age.
Approximation-validation failures are propagated immediately. A constrained
profile objective improving on the reference by more than
a scale-aware tolerance aborts interval publication and asks for a point-estimate
refit with more starts; only smaller numerical differences are clamped to zero.
For branch-only residual objectives, this tolerance is `1e-7` times the larger
of the absolute reference objective and the specified rate variance (zero when
unspecified). Sequence objectives use `1e-7 * max(1, abs(reference objective))`.
This prevents a unit-sized tolerance from hiding a materially better fit when
the log-rate variance is very small.

### Interval diagnostics

For example, add `--uncertainty studentized --interval-level 0.95` to a native
dating command to request the adjusted intervals. The manifest records
`conditional-studentized-curvature` (or `conditional-bounded-normal-curvature`
with a supplied SD), observation count, residual degrees of freedom, variance
factor, and age transformation in its uncertainty status and diagnostics.
See [the derivation](RADTE_MATH.md#small-sample-curvature-adjustment) and
[the independent-family coverage checks](../validation/RADTE_VALIDATION.md#small-sample-interval-validation).

For eligible branch-only data, `--uncertainty exact-log-duration` records
`conditional-exact-log-duration-t` or `conditional-exact-log-duration-normal`
in the existing tables and manifest. An empty confidence-set intersection is
reported as `unavailable-empty-exact-log-duration-set`; an interval is never
replaced by a point at the boundary. Point estimates are unchanged by this method.

Marginal sequence inference now optimizes nonnegative rate **variance**, including
zero, rather than imposing a positive log-SD floor. An estimated zero variance
is a scientific boundary and is recorded as `estimated_rate_variance_at_zero_boundary`.
Curvature intervals remain unavailable there (`unavailable-estimated-zero-rate-variance`);
reaching zero is not evidence that rate-variance uncertainty disappeared.
The general calibrated-profile prototype remains in the research validation
tool, not the public CLI: current sequence pilots do not pass its availability
criteria. [Boundary validation and limits](../../examples/radte/interval-boundary-validation/README.md)
separate exact numerical checks from statistical acceptance criteria.

The manifest's `optimizer_attempts` records profile fits with `phase` (`profile`
or `profile-quadrature`), `profile_group`, `profile_age` in input time units,
`successful_starts`, and `objective_spread`, alongside each attempt's success,
objective, iteration count, and solver message. `diagnostics` also flags profile
local optima and nonunique age solutions. Failed runs retain diagnostics on the
in-memory fit and report an error; the existing output bundle is preserved.

When all positive ages can be multiplied by a common factor inside their hard
bounds, dividing the mean rate by that factor gives exactly the same likelihood.
Such runs explicitly report `absolute-scale-unidentified`; their point ages are
representatives of a likelihood ridge, not uniquely estimated dates. Anchor at
least one positive age, or use an appropriate probabilistic calibration analysis
such as the reference backend. Extra optimizer starts cannot resolve this lack
of absolute-time information.

### Input-tree samples

Use `--species-tree-ensemble species-samples.nwk --uncertainty input-ensemble`
to propagate complete species chronograms, preserving correlations among all
node ages. Each Newick must retain the same species topology and tips. The full
chronogram is held fixed during each conditional refit. If a bounds TSV is also
supplied, samples must lie inside its resulting calibration domain.

`--gene-tree-ensemble gene-samples.nwk` supports sampled branch lengths and
topologies with the same gene tips. Use internal LCA for changing topologies,
or fully annotated GeneRax samples when the primary source is GeneRax.
Reconciliation files remain specific to their original clades. When both
ensembles are provided, they must have equal counts and are paired **by Newick
order**; nodes are never sampled independently. No tree files are modified.

The main dated tree keeps the reference-input point estimate. `.age-samples.tsv`
retains input sample indices, and the manifest records failed samples and
inference methods. Intervals require at least 20 successful fits, at least 90%
overall success, and at least 90% representation of a reference age parameter.
Nodes report `sample_event_presence` and `sample_clade_presence`: a shared
species age can remain defined even when a particular gene clade is absent.
Duplication percentiles are conditional on the same reference duplication
clade/event being represented. Missing intervals are not replaced by zero width.

These percentiles propagate the uncertainty supplied by the input ensemble;
they do not additionally integrate within-fit uncertainty or automatically
combine different posterior distributions. If the tree samples and alignment
derive from the same data, interpreting their combination requires care about
double use of information. A single-tree likelihood summary cannot be reused
for a gene-tree ensemble; supply the original alignment or use branch-only mode.

## Files and reuse

Use `--figure-out report.pdf` (or `.svg` / `.png`) to publish a dated-tree and
interval report with the results. Saved bundles can be redrawn using
`nwkit draw --radte-prefix family --species-tree species.nwk --outfile report.svg`
without running inference. See [reconciliation and dating figures](RECONCILIATION_PLOTS.md).

`--out-prefix family` writes `.dated.nwk`, `.nodes.tsv`, `.species.tsv`,
`.events.tsv`, `.shared-ages.tsv`, `.age-samples.tsv`,
`.conditional-intervals.tsv`, `.uncertainty-components.tsv`, `.likelihood.json`,
`.mcmctree-trace.tsv`, and `.manifest.json`. Empty sample/trace tables are normal
when their methods were not requested. The manifest records inputs and hashes,
options, estimator, diagnostics, and output hashes. Outputs are staged together
and rolled back on write failure. Gene names and NHX annotations survive dating;
time branch lengths retain double precision.

The likelihood JSON contains a reusable quadratic summary when available and
an explicit unavailable marker otherwise. Use `--likelihood-summary` with the
same gene topology and identifiers to reuse it. Without the original alignment,
only a local log-length trust-region check is possible; exact validation and
site bootstrap are unavailable. A saved summary is conditional on the fitted
substitution model and alignment used to create it.
Joint-MAP rate-variance estimation uses the summary's unclocked non-root branch
lengths, so reusing a summary does not substitute the input Newick lengths.

## Optional MCMCTree reference

`--backend mcmctree --alignment family.fasta` invokes an installed executable
directly. `--mcmctree-bin` selects its path.
Mirrored node labels enforce the same speciation-age groups in every sample.
DNA supports JC69 and HKY, with HKY and exact sequence likelihood as defaults.
Protein uses LG and requires approximate likelihood. RADTE detects the alphabet
when no substitution model is given. Use `--substitution-model lg` to select
protein explicitly when the alignment letters can also be read as DNA.
PAML treats protein gaps and unknown residues as missing. RADTE converts the
protein ambiguity codes `B`, `J`, and `Z` to unknown residues (`X`).

Approximate likelihood runs PAML `usedata=3` once with CODEML and the bundled
LG matrix for protein, or with BASEML for DNA when
`--mcmctree-likelihood approximate` is selected. The precomputation executable
must be beside the selected MCMCTree executable or on PATH. Each chain then
uses `usedata=2` with the same approximation. The manifest records the
effective model and likelihood. Up to two chains run concurrently by default.
Use `--mcmctree-workers 1` for serial execution, or set a higher limit when
running more chains. See `nwkit radte --help` for chain count, burn-in,
thinning, sample count, and rate and variance priors.
PAML uses soft calibration priors, unlike the native hard intervals, and not
every duplication bound can be selected. Tables and the manifest distinguish
these policies. Unrepresented species events are not posterior estimates.

Scratch directories retain control files and logs. Basic split R-hat and
autocorrelation ESS are reported; convergence requires both their thresholds,
and is not established by a short smoke run. These diagnostics are not
rank-normalized R-hat. Native MAP/marginal estimates and PAML posterior means
need not agree, particularly under weak data or different prior support.

## Reproducible validation workloads

```sh
python tools/benchmark_radte.py --outdir /tmp/radte-benchmark \
  --species 2 8 32 --families 20 --sites 2000 --warmups 1 --repeats 3
# Optional direct and approximate PAML references on the same simulations:
python tools/benchmark_radte.py --outdir /tmp/radte-paml-benchmark \
  --species 2 --families 20 --methods branch sequence paml paml-approximate
```

Use a new output directory, and avoid concurrent CPU-intensive work while
timing. Each family has two copies of a balanced species tree, a true root
duplication age of 20, species-root age 10, and independently simulated lognormal
rates (default SD 0.3). JC69 alignment simulation is independent of likelihood
pruning. Vary `--sites` and `--rate-sd` to assess sensitivity. Every repeat
includes process startup, input parsing, model prefit, inference, and output.
The JSON records commands, environment, failures, root-age errors, interval
availability/coverage, equality checks, diagnostics, wall time, and peak RSS
of the largest process (not total simultaneous process-tree memory).

Use one result per simulated family for bias/RMSE/coverage; timing repeats are
not independent replicates. Report interval availability alongside coverage,
and separate failed PAML convergence diagnostics from converged comparisons.
These balanced root-duplication cases do not establish robustness to losses,
topology errors, internal duplications, or correlated calibration uncertainty.
Additional workloads use `--scenario nested` (at least four species),
`--scenario loss`, `--calibration-width 0.2` (non-root species ages ±20%, root
fixed), `--copy-rate-ratio 3` (a clade-wide rate shift), or `--mapping-errors 1`
(a deliberately wrong tip-to-species assignment). Mapping-error results measure
sensitivity to violated assumptions, not recovery under the stated model.

## References

* Original [RADTE](https://github.com/kfuku52/RADTE).
* dos Reis and Yang (2011), [approximate likelihood dating](https://academic.oup.com/mbe/article/28/7/2161/1051613).
* Le and Gascuel (2008), [LG model](https://doi.org/10.1093/molbev/msn067).
  The bundled numerical LG parameters follow the published model as tabulated
  in IQ-TREE; no IQ-TREE implementation code is included.

The native marginal root-contrast integration above is this implementation's
construction; the references do not establish its accuracy or coverage.

## Optional IQ-TREE sequence engine

The native sequence implementation remains available and is the default.
`--backend native --sequence-engine iqtree` delegates substitution-model fitting,
sequence log likelihoods and branch scores to the `iqtree` executable. NWKIT still
handles reconciliation, shared speciation ages, the clock model, conditional
intervals and report generation. MCMCTree is never executed by this adapter.

```sh
nwkit radte --gene-tree gene.nwk --species-tree dated_species.nwk \
  --alignment cds.fasta -m GY+F3X4+G4 \
  --sequence-engine iqtree --uncertainty profile --out-prefix iqtree_dates

# Complete IQ-TREE model syntax replaces separate frequency/gamma controls.
nwkit radte --gene-tree gene.nwk --species-tree dated_species.nwk \
  --alignment cds.fasta --sequence-engine iqtree \
  -m 'GY+F3X4+R4' --uncertainty profile --out-prefix freerate_dates
```

Use the reconciliation/species-mapping arguments appropriate to the input tree,
as in the examples above. `--iqtree-executable` selects an executable path and
`--iqtree-threads` sets threads per evaluation (default 1). The executable defaults
to `iqtree3` and must be IQ-TREE 3 or later with standard IQ2MC export support.
NWKIT uses the unmodified [official IQ-TREE 3](https://github.com/iqtree/iqtree3)
CLI for the initial model fit. An optional external library worker retains the
frozen model between later evaluations; no upstream source changes are required.
See [library setup and Conda packaging](IQTREE_LIBRARY.md).

Supported base models are JC, HKY, GTR, F81, Poisson, LG, WAG, JTT, GY, MG,
ECMK07 and ECMrest. Supported modifiers are IQ-TREE's compatible combinations of
`+F`, `+FQ`, `+F1X4`, `+F3X4`, `+I`, `+Gk` and `+Rk` (explicit category counts,
minimum 2). Substitution and rate parameters can be supplied in braces using IQ-TREE syntax;
explicit frequency vectors are not exposed. GY braces
contain omega followed by kappa. A model without gamma/FreeRate has homogeneous
sites. ModelFinder, partitions, ascertainment corrections, nonreversible models
and mixture models are not exposed by this adapter. Codon inputs currently require
standard genetic code 1, and IQ-TREE requires at least three sequences. Unsupported
models or failed evaluations raise errors; they do not select the native engine
implicitly.

Without `--model` or `--iqtree-model`, automatic detection uses `LG+R4` for
proteins and `GTR+G4` for DNA. Explicit substitution, frequency and gamma
options keep their legacy behavior. GY94 still defaults to F3x4 and four gamma categories. For that
interface, fix both GY94 kappa and omega or estimate both. A complete
`--iqtree-model` cannot be combined with separate frequency/gamma/parameter
controls. It takes precedence over `--substitution-model`.

IQ-TREE frequency estimation follows IQ-TREE's definitions, including its treatment
of absent states; native frequency pseudocounts are not imposed. IQ-TREE branch
rates use its substitution-per-site normalization. In particular ECMK07 counts
codon replacement events, whereas native ECMK07 counts nucleotide changes per
codon; absolute rates from those two engines therefore need a unit conversion.
The model string, frozen parameters, executable version/hash, normalization label
and alignment hash are recorded in the manifest and likelihood metadata.

The adapter first fits the supplied reconciled topology without a clock, freezes
its model parameters and checks that the fixed-model likelihood reproduces the
fit. Tip aliases preserve identifiers and identical sequences. Subsequent calls
fix topology and branch lengths; bipartitions map IQ-TREE's unrooted edges back
to NWKIT, summing the two root branches. Explicit tree-output precision preserves
very short positive branches. Standard IQ2MC exports provide branch scores;
the export's approximate cross derivatives are
**not** treated as the observed Hessian. NWKIT forms the
full log-length curvature by differencing IQ-TREE scores, retaining the existing
exact likelihood/gradient checks and exact profile refit when auto's quadratic
approximation fails. Substitution parameters remain conditional throughout dating.
Bootstrap replicates resample complete codons (or NT/AA columns) and refit the
requested IQ-TREE model.

Use `--bootstrap-workers 4` with bootstrap uncertainty to fit replicates in four
independent processes. The default is one worker. Branch-only simulations and
site resampling use the same draw order for a fixed seed at any worker count.
For IQ-TREE, `--iqtree-threads` applies to each refit. Keep the product of workers
and IQ-TREE threads within the CPU allocation, and reserve memory for each refit.

Model prefit and frozen-model consistency checks require the likelihood and model
parameters, without consuming IQ2MC derivatives. Exact clock optimization
evaluates trial likelihoods before requesting derivatives.
A standard IQ2MC trial with a finite likelihood can be rejected by line search
without consuming its nonfinite gradient or Hessian. Accepted points still require
finite derivatives, including when their likelihood is cached; nonfinite
likelihoods always fail. This does not clip branch lengths, change models, or
switch likelihood engines.

Marginal profile fits share immutable covariance and likelihood matrices across
age constraints; a changed model, Hessian, mapping or correlation invalidates
that shared structure. This does not alter the profile search or its validation.

After the separate unclocked prefit, `--iqtree-interface auto` uses an installed
external library worker when available, otherwise the standard CLI. `library`
requires the worker; `cli` explicitly selects standard IQ2MC exports. No analysis
downloads or compiles IQ-TREE. A bounded cache reuses results for repeated lengths.
Each bootstrap replicate refits its own model. The manifest records
`iqtree_interface=library-worker-v1` or `standard-cli-iq2mc` and the library/worker
identity when used. The ordinary `iqtree3` executable remains required for prefit.

Run `python tools/benchmark_radte_iqtree.py --output benchmark.json` inside the
target runtime to record setup time, uncached evaluation time, likelihoods,
gradients and largest-child peak RSS across repeated simulated codon workloads.
Use `--interface library` to measure an externally installed worker.
These measurements do not establish full dating/profile throughput. Earlier
custom-session measurements do not apply to this standard CLI implementation.

IQ-TREE exports can be numerically unstable near zero-length codon branches.
NWKIT rejects nonfinite likelihoods or derivatives; it does not floor branches,
patch IQ-TREE or switch engines. Such failures belong to the upstream likelihood
implementation and require an upstream fix. No claim of support for every
numerical boundary follows from ordinary-input validation.

The unmodified official IQ-TREE 3.1.4 validation also compares sibling codon
branches near `8e-11` and `6e-11` with independent SciPy matrix-exponential
pruning. The original run passed the IQ2MC text-export tolerances of `2e-5`
absolute for NLL and `1e-5` relative plus `3e-4` absolute for the score.
Replaying the same FASTA, Newick, frozen `GY{0.5,2}+FQ` model and seed directly
with the official ARM64 3.1.4 CLI binaries gave the following negative log
likelihoods. The CLI columns come directly from `CandidateSet.0` in the IQ-TREE
checkpoint. Independent SciPy 1.17.1 matrix-exponential pruning agreed on both
platforms at the precision shown.

| Branch lengths | Linux ARM64 CLI | macOS 27.0.1 ARM64 CLI | SciPy reference |
| --- | ---: | ---: | ---: |
| Ordinary | 1320.67130570 | 1320.67130570 | 1320.67130570 |
| Tiny sibling branches | 1574.15402982 | 1574.15409235 | 1574.15403550 |
| Ordinary scaled by 1.02 | 1319.10190084 | 1319.10190084 | 1319.10190084 |

The macOS tiny-branch NLL differs from the reference by `5.68e-5`, already in
the external executable's output. The Linux difference is `5.68e-6`. The
gradient passed its existing tolerance on both platforms. The regression case
is `tests/test_radte_iqtree.py::test_official_cli_tiny_codon_branches_match_matrix_exponential`.

### Sequence initialization at a chronology boundary

In joint sequence fits, when one endpoint of a branch has a fixed age, the
optimizer applies the minimum duration as a bound on the other age. This
prevents a short branch from collapsing within the solver's tolerance for
linear constraints. The optimizer omits a linear constraint if the age
bounds already guarantee the required gap. The final check uses every edge.

A branch-only warm start can collapse a duration to the minimum allowed value,
creating an ill-conditioned sequence start even for feasible ages. When this
happens in the joint sequence path, NWKIT uses the existing interior chronology
start and records `sequence_initial_ages_reset_from_duration_boundary`. This
changes initialization only; the fitted objective, calibration constraints and
final minimum duration remain unchanged. See the [external GY94 validation
record](../../examples/radte/default-profile-validation/README.md) for the retained
failure, regression fixture and separate post-fix checks. The repair does not
establish nominal profile-interval coverage.

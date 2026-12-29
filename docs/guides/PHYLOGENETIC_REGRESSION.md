# Phylogenetic regression and reconciled speciation contrasts

`nwkit regress` supports conventional tip-level phylogenetic regression,
including Gaussian PGLS and non-Gaussian PGLMMs, as well as reconciled
gene-tree analyses. The input mode is selected explicitly by its input paths.
Modeling and output options never select a mode by themselves, and primary
inputs from different modes cannot be combined.

| Workflow | Required primary inputs | Options available only in this workflow |
|---|---|---|
| Conventional tip-level | `--tree`, `--data` | `--evolution-model`, `--intercept`, model comparison, conventional covariance/summary outputs |
| End-to-end reconciled | exactly one of `--gene-tree` or `--gene-tree-ensemble`, plus `--species-tree`, `--expression`, `--species-traits`, `--tree-id` | reconciliation, branch/evolution transforms, `--out-prefix`, categorical-origin diagnostics |
| Precomputed reconciled contrasts | `--response-contrasts`, `--predictor-contrasts` | response/predictor contrast-covariance inputs |

Response and predictor typing, factor encoding, replicate aggregation, and
coefficient regularization require original tip observations, so they are
available in conventional and end-to-end workflows but are rejected in the
precomputed workflow. Reconciled-model, event-weighting, lineage, and
random-effect options apply to both end-to-end and precomputed reconciled
workflows. Inference and computational controls apply wherever the selected
family and model support them.

## Conventional tip-level regression

For one binary foreground and continuous responses, the separate
[`regress-scan` command](REGRESSION_SCAN.md) compares the common Brownian
PGLS effect with a directional scan over unknown subsets of foreground clades.
It tests global association. Reported clade membership is descriptive, and
several positive subtrees can arise from a single ancestral gain with losses.
With `--mode clade-effect`, the optional
[partial-conjunction test](REGRESSION_SCAN.md#fixed-design-partial-conjunction)
addresses a separate question under a fixed Gaussian design. It tests
whether at least a prespecified number of joint coefficients share a sign.
Choose Bonferroni or the hybrid method before fitting. Strong foreground
stem volatility can mimic mean shifts and distort the fixed-label scan
and count test. Both need externally justified Brownian variance lengths.
The scan is opt-in and leaves the `regress` workflows unchanged.

Supply one rooted species tree and one table containing the response and
predictor values:

```sh
nwkit regress \
  --tree species_tree.dated.nwk \
  --data species_data.tsv \
  --responses expression \
  --predictors body_size,temperature \
  --evolution-model lambda \
  --outfile ordinary-pgls.tsv
```

The table has one `leaf_name` row per species in the simple case. The model
includes an intercept by default; use `--intercept no` for a regression through
the origin. The following evolutionary residual covariance models are
available:

| `--evolution-model` | Parameter and tip covariance |
|---|---|
| `brownian` | No shape parameter. Covariance is shared root-to-MRCA path length; the default. |
| `lambda` | `lambda` in `[0, 1]`. Multiplies Brownian off-diagonal covariance while preserving each tip variance. |
| `ou` | `alpha > 0`. Fixed-root Ornstein-Uhlenbeck covariance. |
| `kappa` | `kappa >= 0`. Raises every branch length to the power `kappa`. |
| `delta` | `delta > 0`. Raises relative node depths to `delta`; requires an ultrametric tree. |
| `eb` | `rate_change <= 0`. Integrates an exponentially decreasing rate through time; zero is Brownian motion. |
| `acdc` | Finite signed `rate_change`. Negative values decelerate and positive values accelerate the evolutionary rate through time. |
| `independent` | No shape parameter. Identity covariance, equivalent to ordinary least squares. |
| `custom` | No shape parameter. A user-supplied positive-definite named covariance matrix. |

Parameterized models estimate their shape parameter by default. Use the generic
`--evolution-parameter FLOAT` option to fix it. Identity points are
`lambda=1`, `kappa=1`, `delta=1`, and `rate_change=0`; OU approaches Brownian
motion as `alpha` approaches zero. Branch lengths must be positive and finite
unless `--branch-length unit` is selected. Both ML and REML are available, as
are Wald and variance/model-refitted parametric-bootstrap inference.
`independent` and `custom` do not consume tree branch lengths and report their
branch-length mode as `not-applicable`.

Automatic estimation uses finite, scale-aware search regions: `[0, 1]` for
lambda, `[0, 3]` for kappa, `[1e-4, 1e4]` for delta,
`[1e-6 / tree_height, 1e3 / tree_height]` for OU alpha,
`[-50 / tree_height, 0]` for EB rate change, and
`[-50 / tree_height, 50 / tree_height]` for ACDC rate change. Fits at or near a
search boundary are flagged. A scientifically justified fixed value may use
the broader domains in the model table, provided the transformed covariance
remains finite and positive definite.

Biological and technical response replicates use
`--response-biological-id`, `--response-technical-id`,
`--response-technical-aggregation`, `--response-batch`, and
`--response-within-variance`. Known response means and standard errors use
`--response-within-variance known-se`. Estimated species-mean
sampling covariance is added to the evolutionary covariance rather than being
treated as extra species.

Predictors independently support the corresponding
`--predictor-biological-id`, `--predictor-technical-id`,
`--predictor-technical-aggregation`, `--predictor-batch`, and
`--predictor-within-variance` options. Known predictor SE and sample-size
columns use `--predictor-standard-error-columns` and
`--predictor-sample-size-columns`. Thus either role or both roles may be
replicated. When only one role is replicated, values for the other role must be
identical within each tip. A shared raw-replicate table may also contain traits
with different replication depths. Under `pooled`, a trait having exactly one
observation at every fitted tip is treated as ordinary exact tip data (zero
sampling variance), while genuinely replicated traits retain their estimated
sampling covariance.

Predictor uncertainty is not added to response covariance as though it were
response noise. NWKIT fits a phylogenetic latent predictor and integrates its
posterior covariance into the response likelihood; this is an
errors-in-variables PGLS and avoids the usual attenuation from treating noisy
predictor means as exact. Because this covariance depends on the fitted slope,
the errors-in-variables Gaussian model is fitted by ML even when `--reml yes`
is requested; the result records `reml=no`.
`--response-sampling-covariance-out` and `--response-tip-summary-out` audit
the response calculation, while
`--predictor-sampling-covariance-out` and `--predictor-tip-summary-out` audit
the predictor calculation. For independent tip errors, ordinary PGLS writes
only the nonzero diagonal rows instead of enumerating known-zero pairs.
Reconciled scalar response and predictor contrasts write explicit covariance
pairs through 500 contrasts. Above that size the covariance is written as
numerically lossless sparse factor loadings (only values at most 16 machine
epsilons relative to a row's largest loading are discarded):
`covariance_representation=factor-loading`,
`contrast_id_1` names a contrast, `contrast_id_2` names a latent tip-error
column, and `sampling_covariance` contains the loading rather than a covariance
entry. NWKIT retains $U$ through latent-predictor conditioning and the final
errors-in-variables likelihood; it does not materialize $M=UU^T$.

### Typed predictors and response likelihoods

Predictors may be continuous, unordered categorical, or ordered categorical.
Non-numeric columns are detected as unordered factors; numeric category labels
must be declared explicitly. Use
`--categorical-predictors habitat,feeding_mode`, choose references with
`--predictor-reference habitat=water`, and select treatment or sum coding with
`--predictor-factor-coding`. Use
`--ordered-predictors 'stage=juvenile|subadult|adult'` for orthogonal
polynomial contrasts. The coefficient table records the original source term,
encoded level, reference, coding, and an omnibus Wald test over all columns
from one factor.

Responses are handled by a likelihood appropriate to their scale:

| Input | `--response-family` | Model and link |
|---|---|---|
| Continuous numeric | `gaussian` (default) | Gaussian PGLS, identity |
| Two unordered levels | `binomial`, or automatic non-numeric detection | Binomial phylogenetic GLMM, logit |
| Three or more unordered levels | `multinomial`, or automatic non-numeric detection | Multinomial phylogenetic GLMM, reference-category logit |
| Ordered levels | `ordinal` plus `--ordered-responses 'state=low|middle|high'` | Proportional-odds phylogenetic GLMM, cumulative logit |
| Counts | `poisson` or `negative-binomial` | Count phylogenetic GLMM, log |
| Excess-zero counts | `zero-inflated-poisson`, `zero-inflated-negative-binomial`, `hurdle-poisson`, or `hurdle-negative-binomial` | Mixture/hurdle phylogenetic GLMM, log plus structural-zero probability |
| Positive continuous | `gamma` or `lognormal` | Phylogenetic GLMM, log-scale mean |
| Proportion in `(0,1)` | `beta` | Beta phylogenetic GLMM, logit mean |
| Success count with trials | `beta-binomial` | Beta-binomial phylogenetic GLMM, logit mean |
| Exact, left-, right-, or interval-censored continuous | `censored-gaussian` | Censored Gaussian phylogenetic model, identity |

Use `--response-reference state=absent` to choose the binomial or multinomial
reference. Numeric binary or category codes are not guessed: declare them with
`--categorical-responses` so an actually continuous numeric response cannot be
silently reclassified. Ordinal order is never inferred from lexical order.

Non-Gaussian models use maximum likelihood with a Laplace approximation. Their
phylogenetic random effect has covariance
`sigma_phylo^2 C(theta)`, where `C(theta)` is built by the same Brownian,
lambda, OU, kappa, delta, EB/ACDC, independent, or custom model used by
Gaussian PGLS. A missing shape parameter is estimated jointly; a supplied parameter is fixed.
Unpenalized fits support Wald, parametric-bootstrap percentile, likelihood-ratio,
and profile-likelihood inference. Regularized fits retain point estimates;
the default Wald request does not attach frequentist standard errors, intervals,
or p-values to penalized curvature. Use `--inference null-bootstrap` to calibrate
an objective-difference statistic under each coefficient's constrained null.
Every generated dataset is refitted under both hypotheses with the same penalty.
`--coefficient-penalty none` selects the unpenalized likelihood methods.
The reported Laplace log likelihood excludes the penalty; `penalty_value` and
`objective_value` record the other parts separately. Non-Gaussian fits use ML,
not REML; evolutionary-model comparison remains Gaussian-only.

Censored Gaussian bootstrap requires a known observation mechanism for all
biological observations, including originally exact rows:

- `--response-observation-model TRAIT=detection-limits` with
  `--response-detection-lower TRAIT=COLUMN` and/or
  `--response-detection-upper TRAIT=COLUMN` supplies the detection limits.
- `--response-observation-model TRAIT=interval-bins` with quoted
  `--response-observation-bins 'TRAIT=0|1|2'` supplies a complete interval
  partition, including the two unbounded exterior intervals.
- `--response-observation-model TRAIT=uncensored` explicitly specifies an
  uncensored Gaussian observation process.

The simulator draws latent effects and unobserved responses, then applies this
mechanism to regenerate values, censoring labels, and bounds together. Observed
`--response-censor-lower/upper` columns remain separate inputs for the observed
likelihood; they do not define a bootstrap mechanism. Bounds-only data still
support observed-data fitting. Informative censoring and truncation require a
different model and are not implemented by these options.

For penalized coefficients, optional quoted
`--coefficient-profile-grid='-2|-1|0|1|2'` evaluates the null-bootstrap test at
each candidate for each coefficient. `coefficient_profile` contains candidate
values, p-values, Monte Carlo errors, and acceptance flags. This is inversion
on an explicit grid, **not** a continuous confidence interval: points between
or outside the grid have not been tested. Disconnected acceptance is retained;
NWKIT does not invent finite interval endpoints from these results. Ordinary
unpenalized profile likelihood remains available for continuous intervals.

Use `--response-offset count=log_library_size` for a count exposure,
`--response-trials successes=trials` for beta-binomial data, and
`--response-censor-lower`/`--response-censor-upper` for censor bounds. A
missing lower or upper bound means that side is open. Distribution parameters
are estimated unless fixed with `--response-dispersion`. Exact observations
must have both bounds missing; censored observations must have a missing
response and at least one finite bound. The dispersion value is NB
dispersion (`size=1/dispersion`), Gamma shape, lognormal SD, beta/beta-binomial
precision, or censored-Gaussian SD as appropriate. Structural-zero probability
is estimated unless fixed strictly inside `(0,1)` with
`--response-zero-probability`.

Negative-binomial log probabilities use stable log-gamma ratios and `log1p`
expressions near zero dispersion, retaining the NB2 likelihood and its smooth
Poisson limit. This also applies to its zero-inflated and hurdle variants.

Sparse categorical and count data can produce separation or effectively
infinite coefficients. Non-Gaussian coefficients therefore use a weak
Student-t penalty with scale 2.5 by default. Select `--coefficient-penalty
none|gaussian|student-t` and set `--coefficient-prior-sd` explicitly. The
result records the penalty and a separation/ill-conditioning warning. Because
the scale is on the supplied linear-predictor coefficients, rescale continuous
predictors when a common prior scale is scientifically intended.

An optimizer result is emitted only when both the outer parameter optimization
and every inner random-effect mode solve converge to a finite state.
Unpenalized scalar and categorical fits also check multiple bounded starting
points: a successful first optimization can otherwise have a worse Laplace
objective than an embedded intercept-only model. This improves the numerical
search; it does not certify a global optimum or calibrate Wald inference.
Failed profile or bootstrap refits abort the requested inference; failed simulated
datasets are not replaced by successful ones. If the nuisance-adjusted Wald
information is singular, coefficients and the fit are retained but Wald
standard errors, intervals, and p-values are left missing with an explicit
`inference_status`. Null-bootstrap tests do not require a nonsingular
Wald covariance, but still require successful full and null fits.

For dense, unpenalized binary logit models with one phylogenetic variance,
fixed covariance shape and no predictor uncertainty, NWKIT uses whitened
random effects and differentiates the mode and Laplace determinant analytically.
The separation flag here tests for complete or quasi-complete separation of
the fixed design. A large intercept alone does not set it. Wald inference
is withheld at either log-variance limit, for separation, a nonstationary
optimum or inadequate joint information. Check the coefficient-level
`inference_status` and the boundary flag. A finite likelihood-ratio statistic
at a boundary still requires calibration.

Changing inference method is not a guarantee of calibrated small-sample tests.
In particular, the current coefficient bootstrap uses centered coefficient
samples for p-values and percentile intervals, not a null-constrained test or
a studentized pivot. Re-estimating variances in every refit alone does not
remove its small-sample plug-in error. See [regression calibration](../validation/REGRESSION_CALIBRATION.md)
for the fixed-model validation protocol and recorded limitations.

Categorical biological replicates are not averaged. Response replicates enter
the binomial/multinomial/ordinal likelihood as per-tip category counts.
Predictor replicates must agree by default; with
`--predictor-categorical-replicate-policy latent`, their empirical state probabilities
are encoded as the expected factor columns. The full covariance of the
biological-replicate mean is divided by the biological sample size, so 20
replicates carry one tenth the sampling covariance of two replicates with the
same proportions. That covariance is propagated with all negative
cross-column terms and enters the likelihood through a moment-matched Gaussian
linear-predictor approximation; it is not exact enumeration of every discrete
latent-state combination. Technical replicates
must agree within a biological observation. Known SE and batch adjustment do
not apply to categorical traits. Thus continuous and categorical replicates
may coexist in either role in one input table.

Numeric biological replicates for a non-Gaussian response likewise remain
separate likelihood observations while sharing one tip-level phylogenetic
effect; they are not reduced to a mean and Gaussian SE. This is the appropriate
unit distinction for repeated expression counts. Known Gaussian SE and batch
adjustment do not apply to this likelihood-replicate branch. Offsets, trials,
and censor bounds must align with the biological observations. Missing values
for a censored-Gaussian response are retained when a finite censor bound defines
their likelihood contribution.

For example, a table with known uncertainty for both roles can be fitted with:

```sh
nwkit regress \
  --tree species_tree.dated.nwk \
  --data species_means.tsv \
  --responses expression \
  --predictors body_size \
  --response-within-variance known-se \
  --response-standard-error-columns expression_se \
  --predictor-within-variance known-se \
  --predictor-standard-error-columns body_size_se \
  --outfile ordinary-pgls.tsv
```

### Multivariate responses and partial missingness

Use `--multivariate-responses yes` with two or more Gaussian responses to fit
one joint phylogenetic model. Each response has its own fixed-effect
coefficients, and NWKIT estimates a full evolutionary covariance matrix among
responses. `--reml yes` (the default) uses a restricted likelihood; `--reml
no` uses ML. Covariance estimates are written as `response-covariance` rows.

With `--allow-missing-responses yes`, a tip is retained when at least one
response is observed. The likelihood selects the observed components of the
joint response vector and covariance directly; it does not mean-impute missing
values or create complete pseudo-observations. Every retained tip needs at
least one response, and each response needs more observed tips than fixed
coefficients. This also applies to raw biological replicates and known-SE
input: replicate means and sampling variances are estimated for observed
trait-tip combinations, while the joint likelihood omits missing components.
Each response's design matrix must remain full rank after its missing values
are removed, in both ML and REML and in dense and sparse fits. For example, a
response observed only in one predictor group cannot estimate a between-group
coefficient; NWKIT rejects that fit instead of reporting a zero standard error.
The observed covariance must be positive definite: no undocumented diagonal
noise is added to make singular exact observations fit. Known measurement
errors must be supplied as part of the model when appropriate.
For example:

```sh
nwkit regress \
  --tree species_tree.dated.nwk \
  --data multivariate_traits.tsv \
  --responses expression,protein_abundance \
  --predictors body_size \
  --multivariate-responses yes \
  --allow-missing-responses yes \
  --outfile multivariate-pgls.tsv
```

Within-response sampling covariance from Gaussian replicates or known SE is
added as a fixed covariance block. Cross-response measurement-error covariance
and predictor measurement error are not yet combined with the multivariate
fit; NWKIT rejects the latter combination instead of silently treating the
predictor as exact. Multivariate response models currently use Wald coefficient
inference and do not participate in `--compare-evolution-models`.

### Custom evolutionary covariance

Select `--evolution-model custom` and supply `--evolution-covariance` as a wide
TSV. Its first column and row names are `leaf_name`; its remaining column names
must be exactly the same tree-tip names:

```tsv
leaf_name	A	B	C
A	2.0	0.7	0.2
B	0.7	1.8	0.4
C	0.2	0.4	1.5
```

Rows and columns may be in any order, but their names must match exactly. The
matrix must be numeric, finite, symmetric, and positive definite. NWKIT
estimates one evolutionary rate multiplying this fixed covariance. This
interface also permits externally constructed multi-rate or other covariance
models without hard-coding their parameterization into NWKIT. Tree branch
lengths are not used by `custom`, although the rooted tree still defines and
validates the species set and regression row order.

### Evolutionary-model comparison

Conventional PGLS can compare models on the same response data and design:

```sh
nwkit regress \
  --tree species_tree.dated.nwk \
  --data species_data.tsv \
  --responses expression \
  --predictors body_size,temperature \
  --evolution-model lambda \
  --compare-evolution-models brownian,lambda,ou,kappa,delta,eb,acdc,independent \
  --model-comparison-out evolutionary-models.tsv \
  --outfile ordinary-pgls.tsv
```

Comparison fits always use ML, even when the selected coefficient model uses
REML. Every parameterized comparison model estimates its own shape parameter;
`--evolution-parameter` fixes only the selected main model. The comparison TSV
reports log likelihood, AIC, AICc, BIC, parameter/convergence diagnostics,
delta AIC and AIC weights, and delta AICc and AICc weights. The likelihood
parameter count includes all regression coefficients, the evolutionary rate,
and a model shape parameter when present. An individual AICc is empty when
`n_species <= n_likelihood_parameters + 1`; delta AICc and AICc weights are
left empty for the whole response comparison if any candidate lacks AICc. AIC
weights remain available.
Include `custom` in the list only when `--evolution-covariance` is also
supplied.

## Reconciled gene-tree regression

NWKIT separates tree reconciliation, contrast calculation, and statistical
inference. This keeps every mapping decision inspectable and prevents repeated
observations of one species-tree split from being treated as independent.
The exact reconciliation rule, PIC recursion, covariance propagation, and a
hand-calculated two-species/two-paralog example are given in
[`RECONCILED_SPECIATION_CONTRAST_MATH.md`](RECONCILED_SPECIATION_CONTRAST_MATH.md).

## Required trees and ordering of operations

Use the reconciler-annotated tree to identify events, but use a time-calibrated
version of the same rooted topology to calculate model-aware contrasts.
GeneRax branch lengths are sequence-substitution lengths and should not be used
as divergence times. In a GeneGalleon workflow, run GeneRax, date the complete
tree with RADTE, and only then prune the annotated and dated trees to the same
set of tips. Dating before pruning avoids unconstrained old duplication ages.

When pruning an NHX tree with NWKIT, preserve its properties:

```sh
nwkit prune \
  --infile gene_tree.nhx \
  --pattern '^(gene1|gene2|gene3)$' \
  --invert-match yes \
  --preserve-properties yes \
  --outfile gene_tree.pruned.nhx
```

If pruning collapses a duplication or transfer node with only one retained
child, NWKIT records `NWKIT_COLLAPSED_EVENT_BOUNDARY=Y` on the surviving
lineage. `reconcile` exposes this as `collapsed_event_boundary` and starts a new
lineage cluster there, while correctly omitting a contrast for the removed
binary event.

## Workflow

The recommended interface runs reconciliation, both PIC calculations, and the
final model with one command. Expression is the response and the species trait
is the predictor:

```sh
nwkit regress \
  --gene-tree gene_tree.pruned.dated.nwk \
  --reconciliation-tree gene_tree.pruned.nhx \
  --species-tree species_tree.dated.nwk \
  --expression gene_expression_replicates.tsv \
  --species-traits species_traits.tsv \
  --responses expression \
  --predictors body_size \
  --response-biological-id sample_id \
  --response-batch sequencing_batch \
  --predictor-biological-id organism_id \
  --predictor-batch phenotyping_batch \
  --event-source nhx \
  --species-map-tsv gene_to_species.tsv \
  --tree-id OG000001 \
  --gene-evolution-model kappa \
  --gene-evolution-parameter auto \
  --species-evolution-model delta \
  --species-evolution-parameter auto \
  --out-prefix OG000001
```

`--gene-tree` supplies the dated tree whose branch lengths define expression
PICs. `--reconciliation-tree` is optional and defaults to `--gene-tree`; use it
when event annotations are retained on a separate GeneRax/NHX tree. The two
gene trees must have identical rooted topology and tip names, although their
branch lengths and annotations may differ. Intermediate tables are constructed
in memory.

### Gene-tree and reconciliation uncertainty

Use `--gene-tree-ensemble posterior_trees.nwk` instead of `--gene-tree` to
propagate a bootstrap or posterior sample of dated gene trees. The file is a
multi-Newick stream with at least two trees. NWKIT reconciles and fits every
tree independently, so topology, branch-length, and reconciliation-event
uncertainty all enter the result. For NHX-based event assignments, embed the
annotations in each sampled tree; one fixed `--reconciliation-tree` is rejected
with an ensemble.

```sh
nwkit regress \
  --gene-tree-ensemble dated_gene_trees.nwk \
  --species-tree species_tree.dated.nwk \
  --expression gene_expression.tsv \
  --species-traits species_traits.tsv \
  --responses expression \
  --predictors body_size \
  --tree-id OG000001 \
  --outfile ensemble-pgls.tsv
```

For a coefficient present in sampled trees, NWKIT reports the mean estimate
and total variance
`T = mean(U) + (1 + 1/m) B`, where `U` is within-tree coefficient variance,
`B` is between-tree variance, and `m` is the number of contributing trees.
Intervals and p-values use Rubin's finite-`m` t degrees of freedom. The output
records `ensemble_size`, `between_tree_variance`, and
`tree_support_fraction`. Variance/covariance parameters without a within-tree
SE are averaged descriptively and do not receive a fabricated inferential SE.
Omnibus p-values are deliberately not combined with Fisher's method because
the sampled trees reuse the same observations and are not independent studies.
Trees currently receive equal weight; resample a weighted posterior before
input if unequal weights are required.

`--gene-evolution-model` controls expression contrasts on the gene tree, and
`--species-evolution-model` independently controls predictor contrasts on the
species tree. Both default to `brownian`. In raw end-to-end mode, omitting a
parameter or selecting `auto` estimates one gene-tree parameter per response
and one species-tree parameter per predictor. A numeric value fixes the same
parameter across the selected traits.

Gene parameters maximize the final reconciled ML/REML likelihood. Every trial
rebuilds ancestral estimates, raw contrasts, evolutionary variances, and the
replicate-derived sampling covariance while reusing the topology-dependent
reconciliation. Predictor parameters are instead estimated by marginal ML from
the species-tip trait and species tree. This prevents the response association
from selecting the predictor transformation. The final results report fixed or
estimated status, convergence, boundary, and predictor marginal-likelihood
diagnostics. The contrast tables retain the exact selected transforms.
All columns generated from one multi-level factor share one shape parameter,
estimated with a matrix-normal marginal likelihood; the estimate is invariant
to an invertible change of factor coding.

Non-Gaussian gene-tip responses follow a separate, non-contrast branch because
a category, count, positive-value, proportion, or censored likelihood cannot be
recovered from a Gaussian PIC. Raw-input mode fits the selected likelihood
directly at gene-tree tips with a gene-phylogenetic random effect. When several
paralogs map to the same species, a second shared species effect prevents their
repeated organismal predictor value from being treated as independent
information. The result therefore reports
`contrast_transform=not-applicable-tip-pglmm`; its header-only
`gene-contrasts.tsv` is intentional. This branch is unavailable from
precomputed contrast files because the original observations and likelihood
auxiliaries cannot be reconstructed from numeric contrast tables.
Likewise, the full cross-column uncertainty of a replicated categorical
predictor is fitted only in raw-input mode. Its covariance sidecar is an audit
table with both `trait` and `trait_2`; the scalar
`--predictor-sampling-covariance` precomputed interface is intentionally not a
lossy fallback for that tensor.

When parametric-bootstrap inference is requested with an automatically
estimated gene parameter, every bootstrap replicate simulates in tip space,
re-estimates that parameter, rebuilds the response contrasts and sampling
covariance, and refits the variance components. Species-trait transforms remain
conditional on the observed predictors. This can be substantially slower than
a fixed-parameter bootstrap. Non-Gaussian bootstrap uses the analogous
family-specific tip simulation and Laplace-model refit.

`--multivariate-responses yes` selects a reconciled tip-level multivariate
Gaussian model rather than separate speciation contrasts. It estimates a full
response covariance for the gene-phylogenetic component and, when paralogs are
present, a separate full response covariance for the shared species component.
Partial response vectors are retained with `--allow-missing-responses yes`.
This branch reports `model=reconciled-tip-multivariate-pgls` and intentionally
has no gene-contrast rows.

`--out-prefix OG000001` writes an inspectable bundle:

| Path | Contents |
|---|---|
| `OG000001.reconciliation.tsv` | Reconciliation decisions and event mappings |
| `OG000001.gene-contrasts.tsv` | Expression contrasts with reconciliation context |
| `OG000001.species-contrasts.tsv` | Species-trait predictor contrasts |
| `OG000001.response-sampling-covariance.tsv` | Replicate-derived response covariance; explicit pairs for at most 500 contrasts and a roundoff-pruned sparse factor-loading table above that size |
| `OG000001.response-tip-summary.tsv` | Biological/technical replicate audit, when applicable |
| `OG000001.predictor-sampling-covariance.tsv` | Predictor uncertainty after the species-tree PIC transform: explicit or sparse-factor scalar covariance plus `trait_2` cross-column factor covariance, when applicable |
| `OG000001.predictor-tip-summary.tsv` | Predictor biological/technical replicate audit, when applicable |
| `OG000001.random-effects.tsv` | Conditional event and lineage effects; header-only when none are fitted |
| `OG000001.sensitivity.tsv` | Lineage and mapped trait-origin leave-one-out refits, when requested |
| `OG000001.trait-origins.tsv` | Mk stochastic-map transition support on species-tree branches, when requested |
| `OG000001.regression.tsv` | Final coefficient and variance-component results |

NWKIT stages every applicable table before committing the bundle. A per-prefix
lock serializes concurrent writers. If ordinary staging or commit fails, newly
installed files are removed and pre-existing bundle members are restored. An
audited run records the planned paths even when no new bundle is committed.
Explicit multi-file output sets are also protected by per-target locks acquired
in deterministic order, so concurrent successful runs cannot leave a mixture
of result and sidecar files from different analyses.

Without `--out-prefix`, only `--outfile` (or standard output) and explicitly
requested `--random-effects-out`, `--sensitivity-out`, and
`--trait-origins-out` sidecars are written. This is useful for scripted runs
that do not need retained intermediates.

### Inspecting or reusing individual stages

For a binary species foreground, the separate
[`regress-scan --mode reconciled` example](REGRESSION_SCAN.md#reconciled-sister-contrasts)
uses direct, complete speciation contrasts from exact quantitative gene
traits with original Brownian lengths. It randomizes labels and keeps
one oriented extreme per parent split for each family and trait.
Replicate and measurement-error workflows below require their own
covariance treatment and are outside that scan.

`reconcile` and `contrast` remain available as low-level commands. Use them to
inspect event assignments, reuse one reconciliation across several expression
datasets, or start from an externally prepared reconciliation. Precomputed
gene and species contrasts can still be fitted by supplying
`regress --response-contrasts` and `--predictor-contrasts`; end-to-end and
precomputed inputs cannot be mixed.

First map the pruned, rooted GeneRax tree onto the rooted species tree. Supply a
stable family identifier whenever multiple trees will later be combined:

```sh
nwkit reconcile \
  --infile gene_tree.pruned.nhx \
  --species-tree species_tree.nwk \
  --event-source nhx \
  --species-map-tsv gene_to_species.tsv \
  --tree-id OG000001 \
  --outfile reconciliation.tsv
```

`--event-source lca` applies LCA reconciliation. `nhx` reads GeneRax-style
`S`, `D`, and `H` properties, including transfer annotations of the form
`H=Y@source@destination`. A valid `S` value is the primary species-tree
placement, which is essential when transfer makes descendant-species LCA
incorrect. Missing `S` falls back to descendant LCA; an unknown, ambiguous, or
species-map-conflicting `S` is reported as unmapped instead of being silently
replaced. Internal `S` values therefore require the corresponding GeneRax
species-node labels to be retained in `--species-tree`. `species-overlap` is
available as an explicit heuristic.

Calculate organismal-trait contrasts on a time-calibrated version of the same
species-tree topology used above. The reconciliation step uses topology, but
the PIC calculation must not reuse arbitrary GeneRax or substitution-scale
branch lengths:

```sh
nwkit contrast \
  --infile species_tree.dated.nwk \
  --trait species_traits.tsv \
  --columns body_size \
  --evolution-model delta \
  --evolution-parameter 1.2 \
  --tree-id species_tree \
  --outfile species_contrasts.tsv
```

Then calculate expression contrasts on the matching pruned, time-calibrated
gene tree—not on the raw GeneRax substitution-length tree. The recommended
input has one row per biological observation and gene-tree tip:

```sh
nwkit contrast \
  --infile gene_tree.pruned.dated.nwk \
  --trait gene_expression_replicates.tsv \
  --columns expression \
  --evolution-model kappa \
  --evolution-parameter 0.8 \
  --biological-id sample_id \
  --batch sequencing_batch \
  --within-variance pooled \
  --reconciliation reconciliation.tsv \
  --event-type speciation \
  --tree-id OG000001 \
  --sampling-covariance-out expression_sampling_covariance.tsv \
  --tip-summary-out expression_tip_summary.tsv \
  --outfile gene_contrasts.tsv
```

The low-level `contrast` command supports `brownian`, `lambda`, `ou`, `kappa`,
`delta`, `eb`, `acdc`, and `independent`. A parameter is required for every
parameterized model. NWKIT calculates PICs on the exactly equivalent
transformed tree and records the model, parameter, and branch-length mode in
each output row. `delta` and contrast-based `ou` require an ultrametric tree.
Their variance transforms use the original edge length so that short positive
branches survive rounding in root-to-node depths.
An arbitrary `custom` tip covariance is not accepted here because it need not
factor into independent local tree contrasts; use it only in conventional
tip-level PGLS.

If technical replicates are present, identify them with `--technical-id` and
request `--technical-aggregation mean`. This averages already transformed
continuous expression values within a biological observation; technical rows
never increase `n_biological`. The default `error` policy prevents accidental
pseudoreplication. A categorical `--batch` is fitted as a fixed observation-
level effect. Leaf and batch effects must be separable; confounded designs are
rejected.

`--within-variance pooled` estimates one residual biological variance shared
across gene-tree tips when replicate residual degrees of freedom exist. If a
selected trait instead has exactly one observation at each fitted tip, `pooled`
records `variance_method=single-observation` and preserves those exact tip
values without inventing within-tip variance. `leaf` estimates one variance per
tip and requires at least two biological observations for every tip; it cannot
be combined with batch adjustment. If means and standard errors have already
been estimated, use `--within-variance known-se` and columns named `<trait>_se`, or name them
with `--standard-error-columns`. Optional `--sample-size-columns` add sample
sizes to the audit without changing the supplied standard errors.

The contrast output contains each contrast's sampling variance, while the
sidecar contains the full covariance. NWKIT computes the PIC coefficient
matrix `L` and propagates the tip-mean covariance `D` as `M = L D L'`.
Off-diagonal elements are retained because tip sampling error and batch
adjustment can correlate contrasts. The tip summary records biological and
technical counts, fitted means, within-tip SDs, standard errors, variance
method, and batch status.

Fit precomputed contrasts through the low-level PGLS input mode:

The species-trait command above treats `body_size` as exact tip data and does
not generate a predictor sampling-covariance file. Only the replicated
expression response needs a covariance sidecar in this example.

```sh
nwkit regress \
  --response-contrasts gene_contrasts.tsv \
  --predictor-contrasts species_contrasts.tsv \
  --response-sampling-covariance expression_sampling_covariance.tsv \
  --responses expression \
  --predictors body_size \
  --reconciled-model hierarchical \
  --random-effects-out random_effects.tsv \
  --outfile regression.tsv
```

If `body_size` instead has supplied standard errors, include one non-negative
`body_size_se` value per tip in `species_traits.tsv` and rerun the species-tree
`contrast` command with `--within-variance known-se`,
`--standard-error-columns body_size_se`, and
`--sampling-covariance-out body_size_sampling_covariance.tsv`. Then add
`--predictor-sampling-covariance body_size_sampling_covariance.tsv` to the
`regress` command. Biological predictor replicates can generate the same
sidecar through the replicate options described above.

`regress` performs and validates the join
`gene_contrasts.species_event_id = species_contrasts.branch_clade_id`. It also
requires exact agreement between `species_event_taxa` and `descendant_taxa`,
and between the numerator and denominator event IDs. These SHA-256 clade
identifiers depend only on sorted descendant tip labels, so they remain stable
when Newick child order changes. Numeric `species_branch_id` is retained for
inspection within one exact serialization but is not a cross-file join key.
Both input tables must be direct `nwkit contrast` outputs: selected rows require
`tree_id`, `evolution_model`, `evolution_parameter_name`,
`evolution_parameter`, and `branch_length_mode`. NWKIT rejects mixed or
internally inconsistent transforms within a response or predictor contrast
group, and all selected predictor rows must come from one non-empty species-tree
ID. The coefficient table records that predictor-tree ID and the exact response
and predictor transforms on every row.
When `--predictor-sampling-covariance` is supplied, the species-contrast table
must retain its positive `contrast_variance` column. An explicit covariance
table must contain every selected predictor-contrast pair; a factor-loading
table must contain every selected contrast. The cluster-HC1 estimator
rejects both response and predictor covariance sidecars; use `hierarchical` or
`replicate-reml`. Both response and predictor sidecars accept NWKIT's sparse
`factor-loading` representation. A model cannot mix explicit covariance and
factor-loading rows.

The [shared TSV specification](CLI_TSV_CONVENTIONS.md#sampling-covariance-representations)
defines the representation column, ID meanings, and completeness rules.

## Regression models and pseudoreplication control

The model is a regression through the origin on signed reconciled contrasts:

```text
expression contrast = species-trait contrasts * fixed slopes + error
```

The default `--reconciled-model hierarchical` fits the Gaussian covariance

```text
V = sigma^2 G + M + tau_event^2 Z_event Z_event'
    + sum_s tau_s^2 Z_s Z_s'
```

`G` is the diagonal transformed-tree evolutionary variance of each selected
gene-tree contrast and `M` is the fixed sampling covariance propagated from
biological replicates.
`Z_event` gives paralog contrasts at the same `species_event_id` a shared
response deviation. Each `s` is one source predictor group (all coding columns
of one categorical predictor stay together). `Z_s` is its event-weighted,
whitened predictor design crossed with `lineage_clade_id`. This gives every
source its own partially pooled lineage-slope variance and makes the fitted
likelihood invariant to continuous unit changes and invertible factor
recodings. Results are transformed back to the supplied coefficient units.
The model does not add an uninterpretable lineage intercept. Evolutionary,
event, and lineage variances are estimated by REML by default. `--reml no`
selects ML.

With predictor replicates, the observed species contrast is modeled as

```text
x_hat_j = x*_j + eta_j,       eta_j ~ N(0, Mx_j)
x*_j ~ N(0, rho_j Kx_j)
```

Here `Kx_j` contains the predictor contrast variances from the transformed
species tree and `rho_j` is estimated by marginal likelihood. Gaussian
conditioning gives posterior mean `m_j` and covariance `S_j` for each latent
predictor. If `R` maps one value per species event onto repeated gene-tree rows,
the response likelihood is

```text
y | x_hat ~ N(sum_j beta_j R m_j,
              V + sum_j beta_j^2 R S_j R')
```

The added covariance depends on the fitted slope and is optimized jointly with
the response variance components. Repeated paralog rows therefore reuse the
same latent species-event value and covariance; they do not become independent
predictor measurements. Output distinguishes raw predictor sampling variance
from remaining posterior latent-predictor variance and reports the fitted
predictor evolutionary rate and its diagnostics.
For conventional tip-level PGLS, the same calculation is performed in tip
space with `R = I` and an estimated predictor ancestral mean.

For a categorical predictor expanded to a vector `z` of factor columns, the
same principle is multivariate. If a biological observation has covariance
`Omega_i` and there are `n_i` independent biological replicates, the covariance
of the encoded mean is `barOmega_i = Omega_i / n_i`. The species-tree contrast
transforms give the full block
covariance `S_ab = L_a diag(barOmega[:,a,b]) L_b'`. The response likelihood adds
`B S B'`, including negative cross-column covariance; it does not pretend that
the dummy variables are independent measurements. This is a Gaussian
moment-matching approximation to uncertainty in the encoded predictor, not an
exact discrete-state likelihood. Repeated paralog rows map the same
species-event block into every occurrence.

For a non-Gaussian response at gene tips, the reconciled raw-input model is

```text
g(E[y_g]) = X_species(g) beta + u_g + a_species(g)
u ~ N(0, sigma_gene^2 C_gene(theta))
a_s ~ N(0, tau_species^2)
```

Here `g` is the family link: binary/reference-category/cumulative logit, count
log, proportion logit, or the corresponding positive/censored likelihood.
`X_species(g)` assigns a species predictor to a gene copy, but `a_species(g)`
shares the unexplained species deviation among paralogs. The gene-tree effect
models residual phylogenetic dependence. This is not a reconciled
speciation-contrast estimator, so non-Gaussian and Gaussian responses in the
same command deliberately use different, scale-correct likelihood branches.
When a continuous species predictor has replicates, `X_species(g)` contains
its species-tree posterior mean rather than its raw replicate mean, and the
lifted posterior covariance is included in the Laplace likelihood. Changing
the selected species evolutionary model therefore changes both its latent
mean and its remaining uncertainty.

For two or more Gaussian responses, the multivariate tip model replaces each
scalar component variance by a trait covariance matrix:

```text
vec(Y) ~ N(vec(X B), Sigma_gene (x) C_gene(theta)
                        + Sigma_species (x) Z_species Z_species' + M)
```

`(x)` denotes the Kronecker product and `M` is fixed within-response sampling
covariance. The observed submatrix is used for partial response vectors.

`--event-random-effect auto` and `--lineage-random-slope auto` include only
identifiable covariance components. `yes` requires the component and fails if
the data cannot identify it; `no` removes it.
`--reconciled-model replicate-reml` retains `sigma^2 G + M` but omits both
random effects. `--reconciled-model cluster-hc1` keeps the older event-cluster
HC1 estimator only as a sensitivity analysis. Its historical variance-normalized
loss is retained and labeled `estimand=legacy-variance-weighted-sensitivity`;
the event-average/common estimand definitions below apply to the covariance models.

The default `--regression-estimand event-average` estimates the equally
weighted event association. In raw contrast units it solves
`sum_e (1/k_e) sum_i x_ei (y_ei - x_ei' beta_E) = 0`.
The weights depend only on event membership, not fitted residual variances.
Equal total *loss weight* does not mean equal statistical information: design,
measurement error and within-event dependence still matter. This estimator
can differ from standard variance-normalized PIC even with one paralog per
event when evolutionary variances differ.

`--regression-estimand common` explicitly selects the auxiliary common-coefficient
Gaussian hierarchical likelihood. Legacy `--event-weighting event|contrast`
aliases select event-average or common, respectively; conflicting new/old
options are rejected. Neither option inflates biological covariance by the
number of paralogs. Covariance components use the normalized observation-level
likelihood, with the full determinant and actual row count. The former event
pseudo-determinants are no longer used.

For event-average estimates, write `L=(X'WX)^-1 X'W`. Their sampling covariance
is `L C L'`, not inverse GLS information. The implementation uses the fitted
auxiliary biological covariance C, and in EIV evaluates the conditional
covariance at beta_E. This is model-based plug-in uncertainty, conditional on
the supplied design and estimated predictor model. It does not provide general
robust coverage for arbitrary unmodeled dependence or mean heterogeneity.
Identical copies leave the event-average coefficient unchanged. Distinct
biological observations may improve precision, so variance estimates, standard
errors and likelihoods are no longer forced to be copy invariant.

Outputs distinguish `estimand`, `objective_kind`, `covariance_basis`, and
`nuisance_estimator`. For event-average rows, `reml=not-applicable`: REML may be
used for the auxiliary covariance fit, but the coefficient estimating equation
is not a REML likelihood. `log_likelihood_basis=auxiliary-common-fit` identifies
that separate likelihood. Gaussian Wald tests use asymptotic normal inference,
except a common-coefficient single-scale REML model with no sampling/EIV
covariance, where the exact t reference uses n-p. Event counts are reported
separately; m-p is not assigned as a universal inferential degree of freedom.

Lineage random slopes have a separate variance component for each source
predictor group. Before fitting, the columns within a group are whitened by
their event-weighted second moment. Continuous unit changes and invertible
recodings of a categorical factor therefore leave the likelihood unchanged;
reported slope variances and intervals are transformed back to the original
coefficient units. Heterogeneity and joint fixed-plus-lineage tests are emitted
per source group, with joint degrees of freedom equal to the number of fixed
columns in that group plus one variance component.

For Gaussian reconciled contrasts, Wald inference is the default.
`--inference parametric-bootstrap` simulates
from the biological fitted covariance, refits variance components and the
selected coefficient estimator, reports bootstrap standard errors and percentile
intervals, and computes a centered empirical p-value. This centered coefficient
bootstrap is a plug-in approximation, not the GLMM null-bootstrap test. `--bootstrap-replicates` and `--seed` make it reproducible. Models
with fewer than 20 unique species events and fits at a variance boundary are
flagged. Conditional event deviations and lineage slopes can be written with
`--random-effects-out`.

`--bootstrap-workers 4` fits bootstrap replicates with four processes. The
default is one worker. Ordinary and reconciled regression retain the same draws,
retry rules and reduction order for a fixed seed. Each null-bootstrap replicate
refits both hypotheses in the same worker. Use one BLAS thread per worker
(for example `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1`) and reserve memory
for each fit.

`--inference studentized-bootstrap` is an opt-in Gaussian coefficient method.
Each draw refits the covariance and computes the selected coefficient and its
model-based standard error. It compares `(beta* - beta_hat)/SE*` with
`beta_hat/SE_hat` and inverts bootstrap quantiles for the interval. For the
event-average estimand, both estimates and standard errors use the event-average
operator; the auxiliary common-coefficient fit supplies covariance only. Raw
input with an estimated gene evolutionary parameter also refits that parameter
for each draw. A failed refit aborts inference after the specified number of
attempts. This method addresses scale uncertainty missed by the centered
coefficient bootstrap in simple small-event Gaussian models. It remains a
plug-in approximation conditional on the design and fitted covariance, and
does not establish calibration under mean heterogeneity, misspecified covariance,
uncertain reconciliation, or estimated latent-predictor evolutionary variance.
When that predictor variance approaches zero, its slope can become unidentified
and coefficient inference is withheld. It is not the auxiliary common-coefficient
likelihood null bootstrap.

### Delayed trait acquisition and paralog-specific responses

The ordinary reconciled contrast associates the expression contrast and trait
contrast at the same species split. It does **not** assert that the molecular
change happened at the instant of speciation, but those two contrasts alone
cannot identify their within-branch order. A trait gained later on a descendant
branch can therefore be diluted when only one duplicated lineage responds.

NWKIT provides three complementary diagnostics for this case:

1. `--random-effects-out` reports each lineage's empirical-Bayes slope
   deviation, conditional interval, total slope (auxiliary common coefficient
   plus deviation),
   total interval, and reliability (the data-supported fraction of lineage
   variance). These distinguish an average
   gene-family association from a response concentrated in one paralog lineage.
2. `--lineage-inference likelihood-ratio` tests whether the lineage-slope
   variance is nonzero using the 50:50 boundary mixture approximation. It also
   reports the average-plus-lineage joint likelihood ratio, but deliberately
   leaves its P-value blank because that mixed fixed/boundary null is not a
   regular chi-square problem. `--lineage-inference parametric-bootstrap`
   supplies null-generated empirical P-values for both tests. This does not by
   itself establish finite-sample calibration; joint boundary and nuisance
   effects require independent validation.
3. `--lineage-leave-one-out yes` removes each `lineage_clade_id`, refits the
   model, and writes coefficient changes to `--sensitivity-out` or the bundle.

For a categorical species predictor, raw-input mode can estimate plausible
gain/loss branches rather than assigning a single observed tip state to one
speciation event:

```sh
nwkit regress \
  --gene-tree gene.nwk \
  --species-tree species.nwk \
  --expression expression.tsv \
  --species-traits traits.tsv \
  --responses expression \
  --predictors habitat \
  --categorical-predictors habitat \
  --tree-id OG000001 \
  --categorical-origin-diagnostics stochastic-map \
  --origin-map-replicates 1000 \
  --origin-min-posterior 0.5 \
  --origin-leave-one-out yes \
  --out-prefix OG000001
```

This fits an equal-rates Mk model, propagates categorical replicate proportions
as tip likelihoods, and samples transition histories. For each transition whose
posterior frequency reaches `--origin-min-posterior`, origin leave-one-out
removes reconciled species events nested below that branch. The origin table
retains all sampled branch/direction combinations, their posterior frequencies,
the estimated Mk rate, descendant taxa, and the exact omitted event IDs.

These are sensitivity analyses, not a claim that stochastic mapping identifies
the causal time of expression change. A terminal gain with no later sampled
speciation has no descendant speciation contrast to remove. Likewise, a wide
lineage interval or an unstable leave-one-out coefficient is evidence that the
average slope is weakly localized, not proof that a particular paralog caused
the trait.

The command fits one model per non-empty `tree_id` and response trait;
accidental pooling of unnamed gene families is rejected. Multiple predictor
traits are supported, and each can have its own replicate design or known SE.
The current likelihood assumes zero measurement-error covariance between
different predictor traits and between a predictor and response. If one assay
induces material cross-trait measurement covariance, fit or propagate a joint
measurement model externally rather than assuming those errors are independent.

## Coverage policy and gene loss

An eligible speciation event must have both immediate gene-tree children map
unambiguously to different daughter clades of the mapped species-tree node.
Eligibility permits gene loss, but `coverage_status` records whether both full
species daughter clades are represented. Numerator and denominator observed
taxa, full clade taxa, counts, and coverage fractions are all emitted.

For safety, `--event-type speciation` uses `--eligible-only auto` and
`--speciation-coverage complete`, retaining only completely sampled daughter
clades. A sensitivity analysis that admits explicitly reported partial coverage
can be requested with:

```sh
nwkit contrast \
  --infile gene_tree.pruned.dated.nwk \
  --trait gene_expression.tsv \
  --columns expression \
  --reconciliation reconciliation.tsv \
  --event-type speciation \
  --speciation-coverage any
```

Whether the complete-coverage analysis, the partial-coverage sensitivity
analysis, or a matched-sampling trait estimator is the primary estimand is a
scientific decision. NWKIT reports the information needed to make that choice
explicit rather than treating partial and complete events as equivalent.

## Repeated species events and downstream inference

An ancient duplication can produce several paralog lineages that cross the
same species split. NWKIT intentionally writes one row per gene-tree speciation
node. It does not average those expression contrasts and does not claim they
are independent replicates of the organismal-trait contrast.

Use these identifiers downstream:

- `tree_id`: caller-supplied gene-family identifier;
- `gene_clade_id`: stable gene-tree node identifier;
- `species_event_id`: stable species-tree event identifier and cluster;
- `lineage_clade_id`: stable lineage segment descended from the most recent
  observed or collapsed non-speciation event.

Inference must account for repeated `species_event_id` values. `nwkit regress`
does so with equal total event weighting and, when identifiable, a shared
species-event effect. The effective information for an organismal predictor
therefore comes from unique species events, not from the number of paralogs
carrying a repeated predictor contrast. `lineage_clade_id` supplies the
partially pooled lineage-specific slopes.

`--eligible-only auto` means yes for `--event-type speciation` and no for
`all`, `duplication`, `transfer`, or `unresolved`. Thus `--event-type all`
actually reports all internal event categories, and selecting duplication or
transfer no longer silently produces an empty table.

## Validation and limitations

- Both trees must be rooted and strictly bifurcating. Polytomies are not
  silently resolved.
- Standardized contrasts require positive finite branch lengths and finite
  intermediate calculations. Use `--branch-length unit` only when unit lengths
  are scientifically intended.
- Univariate Gaussian contrasts and replicate-derived tip means require every
  tree tip to be observed. Multivariate Gaussian likelihoods can retain a tip
  with a partial response vector, but not a tip missing every response.
- Reconciliation rows are matched to the contrast tree by `gene_clade_id`, not
  traversal-order branch numbers. Enum values, coverage state, orientations,
  tree identity, and exact clade coverage are validated before calculation.
- LCA reconciliation maps duplication/speciation events under a
  duplication-loss model but does not enumerate loss events. It does not model
  incomplete lineage sorting or horizontal transfer; use reconciler NHX
  annotations when those processes matter.
- Conventional PGLS can estimate supported evolutionary shape parameters and
  compare models by ML. Reconciled raw PGLS estimates gene parameters within
  each response model and predictor parameters from species-trait marginal ML.
  Precomputed mode and the low-level `contrast` command require fixed
  parameters because they do not have both trees and original tip values.
- `delta` and reconciled/contrast `ou` require ultrametric trees. Conventional
  fixed-root OU can also use a non-ultrametric tree. Arbitrary `custom`
  covariance is available only for conventional tip-level PGLS because it need
  not admit independent local contrasts.
- Cross-response measurement-error covariance is not accepted, and
  multivariate response models do not yet combine predictor measurement error.
  Separate source traits otherwise assume zero measurement-error covariance;
  cross-column covariance created by encoding one categorical predictor is
  fitted.
- Tree-supported non-Gaussian phylogenetic GLMMs use a sparse GMRF over all
  non-root tree nodes and are validated through 5,000 gene tips. Same-species
  paralog effects and diagonal-sampling continuous/categorical predictor
  replicate uncertainty remain structured in that calculation. Fits above
  5,000 tips are attempted with a validation warning rather than rejected.
  Non-Gaussian parametric bootstrap draws directly from the same sparse latent
  model, including group effects and structured predictor uncertainty, and
  streams one simulated response/refit at a time. A custom dense covariance or
  unsupported dense uncertainty term above 500 tips reports its estimated
  working-memory requirement and requires `--allow-large-dense yes` before
  allocation. Multinomial models above 20,000
  tip-by-non-reference-level linear predictors are attempted with a validation
  warning. Multivariate Gaussian PGLS uses
  a sparse KKT solve for tree-supported components and diagonal or sparse-factor
  fixed sampling covariance and is likewise validated through 5,000 tips and
  20,000 total tip-trait cells. Larger sparse fits are attempted with a
  validation warning. Its general dense fallback requires
  `--allow-large-dense yes` above 2,000 observed tip-trait cells. The same
  multivariate sparse likelihood estimates the shared shape parameter of a
  categorical predictor, including its per-species replicate covariance,
  without constructing a dense tip-by-factor covariance.
  For conventional PGLS with more than 500 tips, diagonal or diagonal-plus-
  factor predictor sampling covariance is conditioned with the same sparse
  tree precision backend; this changes only the linear-algebra backend, not the
  likelihood.
  Conditional EIV Gaussian fits retain diagonal, event/group, response
  factor-loading, and predictor posterior-precision components. They are validated
  through 5,000 contrasts and attempt larger structured fits with a warning;
  a general dense covariance requires `--allow-large-dense yes` above 2,000.
  Shape-refitted Gaussian bootstrap simulates through tree recursions and
  structured factors rather than an eigendecomposition of the full tip
  covariance. Wald, parametric-bootstrap,
  likelihood-ratio, and profile-likelihood inference all use the same selected
  likelihood backend; they differ only in how coefficient uncertainty is
  calculated.

For ordinary Gaussian models with a non-diagonal tree covariance, the 2,000-tip
dense limit is checked before constructing trial covariances. An automatic
lambda search that cannot evaluate its nonzero candidates fails explicitly; it
does not report lambda=0 as an estimated optimum. `--allow-large-dense yes`
explicitly permits the full search with a memory warning. Diagonal models remain
eligible for diagonal fitting, and a resource error is never treated as a poor
likelihood candidate.

Gaussian fits with an explicit, certain intercept remove its response offset
before solving and calculate variance bounds from residual/sampling scales.
Adding a constant to the response therefore shifts the intercept without changing
the slope uncertainty. Latent-predictor and conditional EIV fits use the same
origin-independent calculation. Models without an intercept are not centered.
An exactly fitted constant response with zero sampling variance has a zero-variance
likelihood boundary; NWKIT uses a small positive limiting covariance and reports
`boundary_warning` rather than claiming a regular interior optimum.
Conditional EIV fits also profile feasible variance lower bounds explicitly.
When a variance is fixed at an active bound, coefficient information conditions
on that bound instead of inverting numerical noise in its log-variance curvature.
- Tree ensembles are equally weighted. They propagate the supplied tree and
  reconciliation sample but do not infer a tree distribution or model
  incomplete lineage sorting internally.
- `regress` deliberately fits separate models by `tree_id` rather than silently
  pooling gene families. Branch lengths must be comparable within each model.
- Small-sample inference remains uncertain. Results with fewer than 20 unique
  species events are flagged. Regularization, profile likelihood, and
  parametric bootstrap improve specific failure modes but do not manufacture
  organismal replication absent from the species tree.

The PIC calculation follows Felsenstein's independent-contrasts recursion.
Applying PICs to internal speciation and duplication annotations follows Dunn
et al. (2018). Begum and Robinson-Rechavi (2021) show why gene-tree sampling,
event ages, branch scaling, pruning order, and contrast dependence require
special care.

References:

- Felsenstein J. 1985. Phylogenies and the comparative method. *The American
  Naturalist* 125:1–15. https://doi.org/10.1086/284325
- Dunn CW et al. 2018. Pairwise comparisons across species are problematic
  when analyzing functional genomic data. *PNAS* 115:E409–E417.
  https://doi.org/10.1073/pnas.1707515115
- Begum T, Robinson-Rechavi M. 2021. Special care is needed in applying
  phylogenetic comparative methods to gene trees with speciation and
  duplication nodes. *Molecular Biology and Evolution* 38:1614–1626.
  https://doi.org/10.1093/molbev/msaa288
- Huelsenbeck JP, Nielsen R, Bollback JP. 2003. Stochastic mapping of
  morphological characters. *Systematic Biology* 52:131–158.
  https://doi.org/10.1080/10635150390192780
- Ives AR, Midford PE, Garland T Jr. 2007. Within-species variation and
  measurement error in phylogenetic comparative methods. *Systematic Biology*
  56:252–270. https://doi.org/10.1080/10635150701313830

## Exploratory multi-predictor selection

Use [`nwkit regress-select`](REGRESSION_SELECTION.md) for lasso/elastic-net
selection with nested phylogenetic-group CV. Gaussian, binary, Poisson and
negative-binomial responses are supported. Its outputs contain predictions
and selection frequencies, not post-selection coefficient P-values.

### Shared-cohort binary scans in Python

For dense rooted Brownian trees, `nwkit.binary_scan.BinaryScan(tree, names,
response, covariates=None)` fits one unpenalized 0/1 logit model per supplied
predictor. Align all arrays to the same complete tip names. Covariates are
a two-dimensional matrix without the automatic intercept. Construct a new
scan for every trait, tip mask, or adjustment set.

- `scan.test(x, method="wald")` fits one slope. The `likelihood-ratio` and
  `null-bootstrap` methods reuse the intercept/covariate fit. They test the
  slope only and supply no Wald interval. Both include that constrained
  optimum among the starts for the free fit.
- `scan.scores(X)` returns the slope scores and nuisance-adjusted observed
  information at the null. `scan.test(x, method="score")` reports the
  asymptotic squared-score test. Unusable curvature yields missing inference.
- `scan.bootstrap_scores(X, replicates=999, seed=1)` returns signed scores
  and two-sided Monte Carlo P-values. Each simulated response from the fitted
  null is shared across columns. It refits the null once per draw and compares
  absolute scores, without dividing by possibly indefinite information.
  Score tests do not estimate slopes. Check error rates under realistic
  trait, variance and missingness settings before selection.

Both bootstrap methods use a minimum P-value of one over the number of draws
plus one. A constant simulated response has a limiting statistic of zero as
the unpenalized intercept diverges. It counts in the comparison, including
ties. Failed fits stop calibration. An observed trait still needs both states.

### Conditional randomization of binary traits

`nwkit.conditional_binary.ConditionalBinaryNull` implements an experimental
association test for a rooted bifurcating tree with positive branch lengths.
Supply one complete binary response and a finite tip-by-predictor matrix in
the same order as the tip names. Use a separate tree and null for each mask.
Unary paths left by pruning preserve the original height and shared history.

```python
from nwkit.conditional_binary import ConditionalBinaryNull

null = ConditionalBinaryNull(tree, names)
n_positive, n_clades = null.summary(y)
weights = null.model_weights(y)
result = null.test(y, X, replicates=19999, seed=986)
```

The simulation preserves both the number of positive tips and the number of
maximal all-positive subtrees, counting singletons. Losses, reversals and
ancestral states make the number of independent gains uncertain. Never equate
the subtree count with an observed number of evolutionary origins.

The reference model is a stationary two-state continuous-time Markov chain.
The sum of directional rates per mean root-to-tip length takes values
`(0.25, 1, 4, 16)`, crossed with stationary probabilities `(0.2, 0.5, 0.8)`.
Specify `rates=` and `frequencies=` to use a different grid before testing.
Each pair has equal prior probability. A pruning recursion computes the
probability of the two counts under each pair. Sampling picks one pair for
the entire tree with probability proportional to this mass, then samples
states and child counts down the tree conditional on those counts. This is
conditioning on two summaries, without fitting rates to particular predictors.

For each column, compute the intercept-adjusted GLS correlation with the
binary response using both `K + 0.1 I` and `K + I`, where K is the Brownian
shared history divided by mean tree height. For each weighting, use the
absolute correlation and include ties in the upper tail. The same simulated
responses serve both weights and all predictors. The Monte Carlo P-value is
`(1 + exceedances) / (1 + replicates)`. Require agreement in sign and use the
larger P-value. Discordant or zero signs give P = 1. The reported statistic
is the smaller absolute correlation with the common sign, or zero on
disagreement. Constant predictors have missing results. The component arrays
are ordered by the diagonal increments above.

This conservative rule targets stability across two phylogenetic weightings.
Validity under the stipulated conditional mixture does not guarantee
calibration for other trait processes, observation bias, selected predictors
or an adjusted multiple-testing procedure. Validate each study design.
The statistic has no regression slope or causal interpretation.

#### Binary strata and continuous covariates

For a complete tip-aligned binary source vector and a numeric quality column:

```python
adjusted = null.test(
    y, X, replicates=99999, seed=17,
    strata=source_indicator,
    covariates=quality[:, None],
)
print(adjusted.effective_replicates)
```

Both strata must be represented. The binary indicator
enters both GLS projections automatically. The test keeps only simulated
responses matching the observed positive count in each stratum, in addition
to the overall count and clade constraints. The fixed budget counts proposals.
The returned effective count, after any gain-count restriction too, determines
the P-value denominator and attainable resolution. Fewer than two matching
draws raise `ConditionalTestUnavailable`.

Supply continuous covariates as an n-by-k array without an intercept or the
stratum column. Partial GLS correlations remove their linear effects from
predictors, the observed response and each simulated response under both
weightings. Continuous covariate balance is not a simulation constraint.
A simulated response fully explained by the design contributes a zero
statistic including ties. An explained observed response or a deficient
adjustment design makes the test unavailable. Predictors explained by the
design receive missing values individually. The procedure cannot identify
unobserved detection probabilities or remove arbitrary trait-dependent bias.

#### Direct stratification and multiple testing

For rare matching counts, pass `conditioning_strata` to the constructor.
The pruning tables then track positive tips in each group and maximal
positive clades. Each draw already matches both groups. This also applies
to `sample`, `sample_histories`, `model_weights` and `test`. The original
`test(strata=...)` on an unstratified object still uses a proposal budget.
Do not expect the same random stream between methods. Both use the binary
indicator automatically in the statistic. Direct stratification requires
larger tables. The dense root workspace alone scales with the product of
both group sizes, the tip count and the model count. Construction rejects
a root workspace estimate above 512 MiB. Total memory can exceed this.

```python
from nwkit.conditional_binary import ConditionalBinaryNull
from nwkit.conditional_multiple import test_family

model = ConditionalBinaryNull(tree, names, conditioning_strata=source_indicator)
family = test_family(
    model, y, X, covariates=quality[:, None],
    replicates=19999, seed=17, alpha=0.05, workers=1,
)
print(family.raw.p_value, family.discrete_by, family.tarone_reject)
```

Use one prespecified family, tip set, tree and design per call. Pass
`planned=` to include additional untestable columns. Constant and skipped
columns count as point masses at one for adjustment. Reported P-values
for unavailable predictors remain missing and rejection flags are false.
Workers share the draws and parallelize ranking across predictors.
Two float64 matrices of shape tips × N hold transformed responses,
where N includes the observed row. Predictor batches avoid materializing
all N × predictors ranks at once.

For every row in this pool, compute both two-sided component ranks with
inclusive ties and the same numerical tolerance. The raw rank is the
larger rank, or N for conflicting or zero signs. Keep duplicate patterns.
Write F_i(t) for the fraction of rows with raw rank/N at most t in column
i, and S(t) for the sum of those fractions over all m planned columns.

| Field | Interpretation |
|---|---|
| `raw_bh`, `raw_by` | Standard BH and BY adjusted values from the original test |
| `calibrated_p`, `calibrated_bh` | F_i at the observed value and its BH adjustment, exploratory under dependence |
| `discrete_by` | BY step-up on S(t)/m, using the shared finite pool |
| `minimum_p` | Minimum raw value in that pool, not the minimum across every possible CTMC pattern |
| `tarone_k`, `tarone_testable` | Smallest k with at most k minima ≤ alpha/k, and that count |
| `tarone_reject` | Raw value ≤ alpha/k at the specified alpha |
| `discrete_bonferroni` | S(t) capped at one |
| `minp` | Fraction of rows whose across-column minimum is at most the observed raw value |

The following argument is conditional on the unordered pool and fixed design.
Each true null must have the stated conditional CDF, as when its observed
row is uniform among the N positions. For discrete BY let H be the harmonic
sum through m. At step j take the largest grid value t_j with
S(t_j) ≤ alpha j/H, using zero if needed. A null falling in
(t_{j−1}, t_j] can contribute at most 1/j to the false discovery proportion.
Summing gives the bound S(t_m)/m + sum over j < m of
S(t_j)/(j(j+1)), at most alpha. This uses the
[BY dependence argument](https://www.math.tau.ac.il/~ybenja/MyPapers/benjamini_yekutieli_ANNSTAT2001.pdf)
with pooled CDFs. No independence of columns enters that bound.

The [Tarone](https://pubmed.ncbi.nlm.nih.gov/2364136/) and
[discrete Bonferroni](https://arxiv.org/abs/1711.08147) comparisons target
familywise error. Shared-row minP is a global-null comparison. Mixed true
and false hypotheses can change the conditional distributions because all
columns share one trait. Neither subset pivotality nor conditional
exchangeability is ensured by residualizing covariates. Evaluate these
assumptions and simulate false discoveries and power for the application.
Do not select a correction by its number of rejections.

#### Sensitivity to the number of gains

```python
histories = null.sample_histories(y, replicates=99999, seed=17)
sensitivity = null.test(y, X, replicates=99999, seed=17, gain_count=7)
print(sensitivity.effective_replicates)
```

Use a nonnegative integer seed. The history sampler returns the same tip
patterns as `sample` for that seed and budget. A separate random stream
draws CTMC bridges between successive node states, including changes that
reverse within a branch. The counter records all 0-to-1 jumps below the
first branching node. A positive root contributes zero gains. These are
simulations under the conditional null. The resulting distribution of
counts cannot estimate the observed trait's actual history.

Specify a gain count independently of the association results. The example
uses seven only to illustrate the API. The test retains matching histories
within the fixed simulation budget, counts ties, and uses the retained count
in the denominator. Fewer than two matching histories raise an error.
Always check the Monte Carlo resolution of that subset. The ordinary
conditional test integrates over possible gain counts and uses all draws.

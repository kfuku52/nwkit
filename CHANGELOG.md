# Changelog

All notable changes made after the `v0.21.1` tagged release are tracked here.

## [Unreleased]

## [0.50.28] - 2027-01-01

- Add the [`copy-match` test](docs/guides/REGRESSION_SCAN.md#independently-targeted-copies)
  to `regress-scan`. Use `--copy-targets` to specify fixed, independently
  prioritized copies in at least two foreground clades.

## [0.50.27] - 2026-12-30

- Add the optional `upper_scale` parameter to `build_scene` in Python.
  For a single embedded reconciliation, it draws the dated species tree
  with branch lengths proportional to elapsed time. Gene event positions
  along branches remain schematic.
  See the [reconciliation guide](docs/guides/RECONCILIATION_DOCUMENT.md#time-scaled-species-tree-in-python).

## [0.50.26] - 2026-12-30

- Extend reconciled `regress-scan` with directional copy subsets, null draws
  matched on clade coverage or copy counts, and paths through duplications
  after speciation. Add exact and paired PIC sign tests for these paths.
  See the [scan guide](docs/guides/REGRESSION_SCAN.md) for assumptions and
  compatible options.

## [0.50.25] - 2026-12-30

- Let `subtree` write the selected tree, a companion tree and matching FASTA
  records in one operation. The two exact intersections preserve sequence
  order and the original companion tree's support values.

## [0.50.24] - 2026-12-29

- Reject a regular file before `..` in gzip tree and companion output paths
  on Windows to prevent overwriting an unintended file.

## [0.50.23] - 2026-12-29

- Support a final `.gz` suffix in the shared Newick and NHX readers and
  writer, including collection input, staged tree output and `convert`.

## [0.50.22] - 2026-12-29

- Add [`regress-scan`](docs/guides/REGRESSION_SCAN.md) and the Python
  `regress_scan` API to test directional association across foreground
  clades. Compare joint clade effects or conditional stem changes with
  pooled Brownian PGLS. Calibrate the search over both signs and support
  sizes by conditional CTMC randomization or parametric bootstrap, with
  BH and BY adjustments across responses. Report summaries, directional
  components and descriptive clade selections.
- Add optional [partial-conjunction tests](docs/guides/REGRESSION_SCAN.md#fixed-design-partial-conjunction)
  for a prespecified number of same-sign joint coefficients. Choose
  Bonferroni or hybrid tests and report simultaneous Holm lower bounds.
- Support [reconciled scans](docs/guides/REGRESSION_SCAN.md#reconciled-sister-contrasts)
  of oriented gene contrasts at mapped speciation events. Test each family
  and trait pair using conditional species-label draws and adjust across
  the full catalog.
- Speed up large conditional scans by reusing compact SVD factors across
  response batches, sharing ordered scores between signs and computing
  inclusive rank probabilities at the required thresholds.

## [0.50.21] - 2026-12-28

- Add [RSC event diagnostics and matched coverage](docs/guides/RSC_EVENT_SUPPORT.md)
  to identify influential species splits and match each predictor contrast
  to the species observed on each side of the gene split.
- Add [group deletion sensitivity, exploratory family pooling and optional
  slope tests](docs/guides/RSC_INFERENCE.md). Speed up opt-in
  [cross-fitted covariance calibration](docs/guides/RSC_CALIBRATION.md)
  and reduce memory use for families of different sizes.
- Keep PICs exactly zero for constant traits. Exclude reconciliation events
  with unmapped descendant tips from contrasts and avoid capping variance
  estimates on very short branches.

## [0.50.20] - 2026-12-27

- Update the project logo for the README and software listings with a five-dot
  design inspired by Darwin’s branching tree sketch.

## [0.50.19] - 2026-12-27

- Fix test fixtures for ASR output paths and quoted TSV newlines on Windows
  and for tree weight headers containing NUL on Python 3.10.

## [0.50.18] - 2026-12-27

- Protect input files and audit logs when output paths contain symlinks and
  `..`. On failure, distinguish saved diagnostic reports from untouched or
  restored files in [audit records](docs/guides/CLI_TSV_CONVENTIONS.md).
- Stage related [ASR tables and annotated trees](docs/guides/ASR.md#publishing-a-table-and-annotated-tree)
  together. Preserve requested compression and archive names, and reuse
  observation tables from standard input across model and tree fits.
- Preserve branch-length precision across tree edits and conversions. Use
  `--preserve-properties yes` with `label` or `rename` to keep NHX annotations.
- Distinguish tips from identically named internal nodes when transferring
  roots, checking monophyly and sampling. Determine strict consensus by clade
  occurrence and sum tree weights exactly for frequency comparisons.
- Reject malformed TSV records before they can shift columns or truncate
  identifiers. Accept piped leaf lists with `prune --keep-file -` and write
  image metadata in UTF-8 across locales.

## [0.50.17] - 2026-12-26

- Add a square project logo for software listings.

## [0.50.16] - 2026-12-26

- Add icons to the README command index and remove the legacy `nhx2nwk` entry.

## [0.50.15] - 2026-12-23

- Color [numeric node markers](docs/guides/CLI_TSV_CONVENTIONS.md#numeric-node-markers)
  by support or an NHX property with `nwkit draw --node-marker-property`.
  Choose the palette, value range and circle diameter in points.
- Speed up large tree drawings by rendering branches together, reusing
  label measurements and reducing repeated work in collision checks.

## [0.50.14] - 2026-12-22

- Label a tree scale with `nwkit draw --scale-bar-unit` without changing
  branch lengths. The layout report records the displayed unit.
- Add square tip markers, adjustable marker sizes and an optional symbol
  legend to [circular annotations](docs/guides/CIRCULAR_ANNOTATIONS.md).

## [0.50.13] - 2026-12-21

- Add [sparse labels and clade arcs](docs/guides/CIRCULAR_ANNOTATIONS.md)
  to circular trees with `nwkit draw --circular-annotations`. Tip weights
  change angular spacing while preserving radial branch lengths.
- Speed up drawing by avoiding per-branch autoscaling, reusing the branch
  geometry during collision checks and loading pandas only for tables that
  need it.

## 0.50.12 (2026-12-21)

- Dependabot dependency update (automated metadata).

## [0.50.11] - 2026-12-16

- Reduce startup time and memory for [pairwise Ks estimation](docs/guides/KSD.md)
  by loading SciPy clustering and gamma distributions only when needed.

## [0.50.10] - 2026-12-16

- Add continuous log dosage and joint occupancy and dosage models for
  [copy-number modules](docs/guides/COPY_MODULES.md), with per-tip
  detection probabilities and cross-validated BUSCO Missing calibration.
- Evaluate module support and expansion, and test frozen modules against
  binary trait changes using shared conditional draws and maxT correction.

## [0.50.9] - 2026-12-16

- Add [`nwkit ksd`](docs/guides/KSD.md) and a Python API for pairwise
  GY94 estimates, fit diagnostics and average-linkage node weights.

## [0.50.8] - 2026-12-16

- Discover [copy-number modules](docs/guides/COPY_MODULES.md) from posterior
  changes on a tree, with cross-edge support and adjustable high-copy bins.
- Add conditional binary trait sampling, covariate-adjusted tests, batched
  scores and multiplicity comparisons for phylogenetic association studies.
- Differentiate the dense binomial Laplace fit and withhold unstable Wald
  results at singular or boundary solutions.

## [0.50.7] - 2026-12-16

- Export GeneRax, UFBoot and topology trees with
  [tool_trees](docs/guides/TOOL_TREES.md). Extract several ASTRAL support
  labels from a single input in one call.
- Preserve branch length precision in pruned trees so that rounding does
  not break equal root-to-tip distances in dated trees.

## [0.50.6] - 2026-12-15

- Write each `mapdnds` branch on one TSV line on Windows. Leave newline
  translation to the output stream so file and stdout results agree.

## [0.50.5] - 2026-12-15

- Infer unrooted BioNJ and neighbor-joining trees directly from square distance
  tables with [`nj`](docs/guides/NJ.md). Choose whether to retain negative
  branch lengths or clip them to zero.
- Combine tree preparation steps when pruning, marking and rooting trees.
  Stream gzip FASTA input and bound storage for nearest-tip searches.

## [0.50.4] - 2026-12-15

- Add [`mapdnds`](docs/guides/MAPDNDS.md) to fit a shared codon model
  and map synonymous and nonsynonymous substitutions onto a rooted tree.
  Report expected counts separately from opportunity-normalized dN and dS,
  and save fitted models for checked replay.
- Read compressed CDS alignments, annotated trees and species genetic-code
  overrides directly. Use parallel subtree and site blocks to limit memory
  on large trees.

## [0.50.3] - 2026-12-15

- Speed up RADTE profile intervals with verified bracket proposals, reusable
  optimizer state and concurrent searches for independent ages. Reduce native
  sequence pruning workspace and improve convergence of joint-MAP refits.
- Add optional `radte --uncertainty rate-slice` sensitivity ranges for
  independent clocks. The ranges hold other ages and substitution lengths
  fixed. They can have low coverage and remain opt-in.
- Index external species intervals by node and clade ID, then attach the
  validated values in batches. These annotations leave fitted ages unchanged.
- Reduce drawing work for large trees and RADTE reports, bound memory during
  native OU screening and parallelize large MAD rooting calculations.

## [0.50.2] - 2026-12-15

- Add `radte --initial-model` to start native GTR and LG fits from
  matching IQ-TREE estimates for FreeRate or discrete gamma models.
  Re-estimate the supplied parameters and keep the second FreeRate start.
- Use `LG+R4` for automatically detected protein alignments in RADTE.
  Explicit models and legacy gamma settings keep their previous behavior.

## [0.50.1] - 2026-12-15

- Add opt-in WGD joint position refinement and repeated full-search
  null diagnostics. Expose per-family conditional sensitivity profiles
  for heterogeneous retention, post-pulse losses and local SSD.

## [0.50.0] - 2026-12-15

- Accept complete RADTE models with `-m` or `--model`, including native
  `GY+F3X4+R4`, `GTR+R4`, invariant sites and fixed mixtures. Keep legacy
  model options and their previous defaults with a deprecation warning.
- Add native RADTE thread budgets, compressed subtree patterns and sparse,
  limited-memory dating for large trees. Source builds now need C++17 and
  SciPy in addition to the C and Cython toolchain.
- Accelerate rooting, species parsing, reconciliation, ASR, regression,
  native OU shifts and reconciled speciation contrasts.

## 0.49.2 (2026-12-14)

- Dependabot dependency update (automated metadata).

## [0.49.1] - 2026-12-13

- Skip the Bioconda Python 3.10 build on Linux aarch64 where a compatible
  ETE4 package is unavailable. Other platforms and pip retain Python 3.10 support.

## [0.49.0] - 2026-12-13

- Move Matplotlib and Pillow out of the base pip installation. Install the
  `plot` extra for figures or `image` for figures and SVG rasterization.
  The Bioconda recipe adds a lightweight `nwkit-core` package and keeps
  drawing support in `nwkit`.

## [0.48.1] - 2026-12-13

- Reduce startup time for tree commands, accelerate MAD rooting and clade
  identification, and stream reconciliation tables to TSV.
- Speed up tip distances, Gaussian covariance and whitening, sparse draws,
  Mk likelihoods, native SHIFT screening and simulations, WGD count
  transitions and RADTE sequence processing. Keep the original installation
  for replaying earlier SHIFT models and resuming WGD checkpoints.
- Add model benchmarks with output checks and optional peak allocation
  measurements. Include the C standard library in generated Bioconda recipes.

## [0.48.0] - 2026-12-12

- Compile shared tree and numerical routines with Cython. These cover clade
  names, path distances, Gaussian covariance, multivariate ASR geometry,
  tree whitening, DTT simulations and large WGD count transitions.
  [Benchmarks](docs/validation/CYTHON_KERNELS.md) include a fitted κ regression.
- Compute independent rows of large unit-loading covariance matrices with
  up to four threads by default. Set `NWKIT_COVARIANCE_THREADS=1` for serial use.
- Require a C compiler for source installs. Pip installs Cython at build time.
  Build platform wheels and generate a Bioconda recipe for the release sdist.
- Include the compiled extension in native SHIFT replay and WGD checkpoint
  fingerprints. Keep the original installation to resume older analyses.
- Recognize version-only declarations with Windows line endings during replay
  checks. In RADTE joint sequence fits, enforce the existing minimum duration
  directly in the optimizer bounds when one endpoint has a fixed age.

## [0.47.24] - 2026-12-12

- Add experimental `wgd-detection` to estimate relative per-copy detection
  from held-out conserved orthogroups and prepare matched count inputs
  for sensitivity analyses with `wgd-count`.

## [0.47.23] - 2026-12-12

- Speed up relaxed WGD scores and finite differences by grouping identical
  family observations on either side of an edge. Defer independent score
  confirmation until state doubling passes.
- Keep transition caches and their memory accounting private to each family
  block. Restore fitted parameters after numerical score checks.
- Correct optimizer diagnostics for joint candidates and fits that converge
  at the initial point of a wider state space.

## [0.47.22] - 2026-12-12

- Speed up relaxed WGD fits by reusing branch messages and work buffers
  for gradients and independent finite differences in joint pulse searches.
- Reuse the ordinary likelihood during state doubling and cached subtrees for
  root-mean perturbations when the represented root states stay the same.

## [0.47.21] - 2026-12-08

- Batch relaxed WGD likelihood and score calculations, share large count inputs
  across workers, and size concurrent fits from a memory target.
- Add optional screening of joint WGD additions and incremental checkpoints
  for large searches. Use analytic ascertainment scores for supported roots.

## [0.47.20] - 2026-12-08

- Add optional joint WGD pulse selection with relaxed branch rates. Refit
  retained pulses together, test removals, and checkpoint completed fits.

## [0.47.19] - 2026-12-08

- Run independent starts of the relaxed WGD shared-rate initialization in
  parallel when scan workers are available. Log its elapsed wall time.
- Reduce count pruning allocations and compute only the transition columns
  required by the observed exact tip counts.

## [0.47.18] - 2026-12-08

- Add right-censored tip copy counts to the WGD count scan, with analytic
  scores and the same observation rule in bootstrap and adequacy draws.
- Evaluate the censored tail directly. For wide copy-count ranges, use the
  geometric recurrence over all ancestral counts in each step.

## [0.47.17] - 2026-12-07

- Resume WGD count scans across nodes using the same numerical build and report
  the exact fields on incompatible checkpoints. Reuse verified relaxed count
  fits from 0.47.16 under the matching runtime.
- Refine disputed relaxed WGD convergence scores with fourth-order finite
  differences at two step sizes and retain successful positions across failures
  in serial as well as parallel scans.

## [0.47.16] - 2026-12-07

- Use analytic edge scores, parallel gamma categories and Fisher preconditioning
  in the relaxed WGD count fit. Verify the final gradient independently and
  resume unfinished background modes after increasing an iteration budget.

## [0.47.15] - 2026-12-06

- Compare a WGD pulse with a duplication–loss background that partially pools
  branch rates. The relaxed count scan estimates family-rate heterogeneity and
  checkpoints background updates and completed candidate positions.

## [0.47.14] - 2026-12-02

- Preserve fourth-order accuracy when WGD count gradient checks approach a
  parameter bound and report the confirmation gradient for stalled fits.

## [0.47.13] - 2026-12-02

- Protect analysis inputs, outputs and WGD checkpoint files from conflicting
  audit or output paths, including SQLite bootstrap progress files.
- Preserve leading zeros in tip labels and reject duplicate TSV headers and
  rows with extra fields before they can shift values into the wrong columns.
- Preserve the variance of repeated nodes in Gaussian covariance calculations
  and retry MCMCtree segments when their saved checksum records are malformed.
- Reuse native SHIFT models and WGD checkpoints after drawing-only changes.
  Checkpoints created with the earlier fingerprint require their original
  installation for replay.
- Decompress GeneRax alignments once per search and reduce temporary storage
  when building branch statistics tables.
- Document the macOS ARM64 IQ-TREE 3.1.4 likelihood discrepancy on extremely
  short codon branches, with a Linux comparison and an independent reference.

## [0.47.12] - 2026-12-01

- Recover near-stationary WGD fits with a curvature-based correction on free
  parameters and independent gradient checks at two step sizes.

## [0.47.11] - 2026-12-01

- Clip observed and simulated WGD tip counts with an optional per-cell cap.
- Recover stalled WGD count optimizations with an independently checked
  bounded solve and retain successful fits when other candidates fail.
- Resume incomplete bootstrap draws from their saved backgrounds and
  candidate positions.

## 0.47.10 (2026-11-30)

- Dependabot dependency update (automated metadata).

## [0.47.9] - 2026-11-28

- Accelerate WGD count likelihoods with blocked log-space transitions,
  narrower transition matrices for exactly observed tips, and pruning
  restricted to the represented root-prior support.

## [0.47.8] - 2026-11-27

- Save completed WGD position and competing branch-burst fits in the observed
  checkpoint so interrupted branches can reuse them.

## [0.47.7] - 2026-11-27

- Run native SHIFT calibration and support, RADTE dating intervals, and
  regression bootstrap refits concurrently with `--bootstrap-workers`.
- Preserve seeded draw order and each method's handling of failed refits when
  using multiple workers.

## [0.47.6] - 2026-11-27

- Resume observed WGD count fits and retain completed bootstrap draws.
- Reuse identical subtree observations, avoid dense log-space WGD pulse
  composition, and speed up pruning over large copy-count state spaces.
- Run WGD position fits and the branch-burst comparison concurrently within a
  candidate branch while preserving the search and tie order.

## 0.47.5 (2026-11-23)

- Dependabot dependency update (automated metadata).

## [0.47.4] - 2026-11-22

- Check MCMCtree convergence at shorter intervals near the stopping criteria.
- Optionally confirm the smallest passing common burn-in cutoff before using it for diagnostics and dating.
- Reject failing burn-in windows early and keep the diagnostic and pooled sample ranges in sync.

## [0.47.3] - 2026-11-22

- Add `mcmctree-run` for four independent PAML chains, diagnostic-guided extensions, checkpoint restart, and a pooled dated tree.
- Rename calibration and posterior-tree utilities to `mcmctree-tree`, retaining `mcmctree` as a compatibility alias.
- Bound concurrent sampler and diagnostic workers, skip MCSE during intermediate checks, and stream traces into the final PAML summary.

## [0.47.2] - 2026-11-20

- Retry transient Windows sharing violations when releasing cache and output locks, checking the owner again before deletion.

## [0.47.1] - 2026-11-20

- Preserve reconciliation schema digests in Windows checkouts and exercise Unicode input and audited file paths across platforms.

## [0.47.0] - 2026-11-20

- Report taxonomy and backbone matches for partial constraints and check inferred trees against alignment tips and unrooted constraint splits.

- Leave ambiguous NCBI name matches free and detect output label collisions after normalization.

## [0.46.12] - 2026-11-20

### Added

- Draw labelled grids of Newick trees from a panel TSV with shared drawing options.
- Colour a whole clade from one annotated stem with `--branch-color-scope clade`.
  A nested annotation sets the colour of its own subtree.

### Changed

- Reduce repeated collision checks and bound crossing candidates by their actual
  segment extents when validating tree figures.

## [0.46.11] - 2026-11-16

### Changed

- Rank photos that show the organism ahead of preserved specimens, product
  packaging, and other fallback photos using provider metadata.
- Try later providers for suitable images before downloading fallback photos
  in first-available mode.

## [0.46.10] - 2026-11-16

### Added

- Import verified leaf images from local files or HTTPS URLs with source,
  attribution, and license metadata.
- Retry unambiguous same-TaxID names, preserve infraspecific queries, and
  optionally prioritize Wikimedia Commons structured depiction matches.
- Checkpoint completed images per taxon, optionally stop provider lookup
  after successful downloads, and pace API requests across worker threads.

## [0.46.9] - 2026-11-16

### Changed

- Reuse validated HTTPS connections for image lookups and downloads, use
  sufficiently large Wikimedia previews when resizing, and limit connection
  retries for unreachable media hosts.

### Fixed

- Require GBIF matches at the requested taxonomic rank. Preserve occurrence
  links for attribution when image references are missing, and use HTTPS for
  media served by verified collection hosts.

## [0.46.8] - 2026-11-16

### Changed

- Allow callers to transfer explicitly labelled split supports from partially
  labelled trees. The mapper reuses its validated split index directly,
  avoiding two tree copies and a second split lookup.

## [0.46.7] - 2026-11-15

### Fixed

- Mk transition matrices preserve rare multi-step changes on short branches
  and remain stochastic on very long branches. Asymmetric generators retain
  their directionality under reciprocal changes of rate and branch-length units.
  Mk rate mixtures combine extreme branch lengths and category rates without
  first rounding the scaled generator to zero or infinity.
- Sparse Mk transition graphs use a nonnegative Poisson series to resolve
  probabilities for endpoints separated by many jumps.
- Recover slow Mk transitions that would otherwise underflow during the
  time scaling used to exponentiate generators on very long branches.
- Compute stationary Mk root probabilities without cancellation when
  transitions between groups of states are much slower than transitions
  within each group.
- Validate large labelled Mk generators without overflowing intermediate
  row sums, and retain GTR frequencies when unnormalized weights sum to
  more than the floating-point range.
- Threshold ASR samples disjoint ordinal intervals by their log probability
  mass, preserves the width of narrow intervals after centering, and draws
  far-tail liabilities relative to their truncation boundary.
- Threshold ASR scales conditional precisions so positive subnormal branch
  lengths retain nonzero innovation standard deviations.
- Keep rounded threshold liabilities inside their observed categories and
  accumulate scaled posterior variances so large draws keep finite summaries.
  Keep estimated cuts within the adjacent representable category boundaries.
- Preserve fixed ordinal thresholds exactly in posterior summaries.
- Report unrepresentable liability draws before they contaminate MCMC
  summaries.
- Estimate threshold-model ESS from a positive monotone sequence of
  autocorrelations across lags and account for disagreement between chains.
- Preserve finite MCMCtree posterior means and medians when intermediate sums
  overflow.
- Profile-likelihood intervals resolve crossings near the edge of the finite
  likelihood domain, across extreme parameter ranges, and when the maximum
  log likelihood is large relative to the cutoff drop.
- Search regression profile-likelihood intervals in units of each
  coefficient's standard error.
- Scale extreme Gaussian posterior predictive values before computing moments
  to avoid overflowing statistics that are finite in the original units.
- Preserve exact observations and fixed roots across zero-variance identity
  branches in Gaussian marginals and joint draws.
- Fit shared MV-OU attraction in normalized time units so the initialization
  and search remain finite under extreme branch-length rescaling.
- Normalize branch times when computing complete-case MV-BM contrasts so
  branch rescaling preserves the likelihood and ancestral marginals.
- Fit incomplete MV-BM relative to the common ancestor of the observed tips
  so long unobserved stems preserve downstream differences. Propagate stem
  uncertainty to nodes outside the observed clade.
- Restore trait and time scales together for multivariate Gaussian
  covariances, and preserve exact observed trait coordinates after conditioning.
- Fit diagonal MV-OU with row-scaled diffusion so the stationary covariance
  and representable diffusion remain finite across extreme attraction rates
  and rate differences between traits.
- Fit shared and regime-specific Brownian directional drift in normalized
  trait and time units so branch rescaling preserves the fitted trends.
- Apply the same ultrametricity tolerance to delta and OU contrasts across
  branch-length units.
- Preserve short positive branches under the delta time transformation,
  including branches shorter than one ULP of their parent depth at large delta.
- Validate custom covariance on relative scales so overflow and tiny input
  units cannot hide invalid entries.
- Preserve small sampling covariances and avoid cancellation when computing
  latent predictor posterior uncertainty in Gaussian regression.
- Fit multivariate PGLS in normalized response units and keep sparse latent
  precision well scaled near a zero trait variance.
- Fit Gaussian regression in normalized units for extreme responses and
  restore the coefficients, variances, and likelihood to the input units.
  Keep PGLS null-model statistics and bootstrap standard errors on stable
  working scales. Use pivoted QR for poorly conditioned dense PGLS designs.
- Preserve tail likelihoods in ordinal, multinomial, count and interval-censored
  GLMMs. Keep positive count draws on the support of the truncated distribution
  when bootstrapping hurdle models.
- Preserve negative-binomial likelihoods and bootstrap draws near the Poisson
  limit.
- Evaluate large-count Poisson log probabilities without subtracting the
  large terms shared by the power and factorial of the count. Preserve small
  log-mean residuals in extreme Poisson and negative-binomial likelihoods
  and scores.
- Preserve likelihoods at extreme Gamma shapes, extreme fixed beta and
  beta-binomial precisions, and large beta-binomial trial totals. Preserve
  log-mean residuals for highly concentrated Gamma likelihoods and analytic
  curvature in ordinal-logit tails.
  Simulate Gamma and count bootstrap responses in the fitted units.
- Preserve small sampling variances in replicate estimates and independent
  contrasts. Scale replicate moments so finite means and sampling variances
  survive overflowing intermediate sums and variances.
- Use analytic score and curvature for exact and censored Gaussian responses,
  and integrate narrow intervals without subtracting nearly equal CDFs.
- Apply observation-specific scales when projecting sparse predictor uncertainty
  into a phylogenetic GLMM.
- Check mean and covariance information separately when determining whether
  Gaussian tree parameters are identifiable.
- Compute OU contrast branch variances directly so short branches and weak
  attraction retain their Brownian-limit behavior.
- Keep EB and ACDC branch variances finite when an intermediate exponential
  overflows or underflows at an otherwise representable rate and tree scale.
- Report EB and ACDC fit boundaries using relative distances within the
  search interval.
- Apply the shared transformed-Brownian search to the legacy two-sided EB
  API so its fitted rate is stable across time units.
- Check BMS rate identifiability from observed tree splits so a regime remains
  estimable when its informative branches are much shorter than other branches.
- Search for BMS diffusion rates in normalized time units and keep reported
  bounds representable in the input units.
- Retain finite OU stationary variances at extreme attraction rates and
  reconstruct diagnostics with the root variance recorded by the fit.
  Preserve fixed diffusion rates during trait scaling in stationary OU fits.
- Preserve OU branch innovations and mean shifts when attraction times length
  underflows before multiplication by the stationary variance or optimum.
- Retain weak attraction in stationary OU optimum profiles and regime designs.
- Compute finite OU branch innovations without a representable stationary
  variance when the fitted root convention supplies its own variance.
- Preserve representable affine-Gaussian branch variances when squaring a
  transition coefficient alone would overflow or underflow.
- Keep finite Brownian and stationary OU residual log likelihoods in the tails
  when the full squared residual would overflow.
- Initialize nonstationary and regime OU attraction from the midpoint of
  the log bounds so multiplying extreme bounds cannot overflow or underflow.
- Normalize nonstationary and regime OU optima and identifiability calculations
  so estimated diffusion and trait means remain consistent across trait units.
- Condition dense and sparse latent Gaussian predictors in normalized trait
  units and retain small posterior variances on diagonal covariances.
- Preserve sparse Gaussian solves with subnormal sampling variances and small
  loading-aligned solutions in strongly grouped covariance models.
- Refine scalar likelihoods in normalized parameter units, prioritizing the
  strongest grid minima and reporting convergence for the selected fit.
- Keep scalar likelihood evaluations inside bounds that differ by a single
  floating-point step.
- Reject COVARION and MK-MIXTURE fits when no positive-length branch can
  affect an informative tip observation.
- Mk mixture marginals average only categories with positive posterior mass
  and reject characters with zero likelihood before calculating posteriors.
- COVARION, MK-REGIME, and MK-MIXTURE reuse the bounded Powell retry when
  SciPy rejects a finite-difference point that rounds outside a bound.

### Performance

- Reuse generator scaling across branches and reduce small-state Mk
  likelihood messages with NumPy in log space. Reuse upward messages for
  posterior reconstruction.
- Batch Mk mixture likelihoods and posteriors across characters. Fit one
  category at a time to bound transition-matrix storage during optimization.
- Read ASR trait and standard-error values from their selected table columns
  without creating a pandas Series for each tip.
- Release child likelihood messages after they have contributed to a
  likelihood-only Mk tree traversal.
- Reuse logged tip likelihoods and parsed branch lengths during Mk rate
  optimization. Reuse generator preparation in MK-REGIME and a fixed
  generator and stationary prior across Mk mixture iterations. Pack Mk
  mixture tip likelihoods in a shared array for batched log conversion.
- Reuse prepared stochastic mapping contexts without copying branch rate
  matrices into each worker specification.
- Precompute child-state conditional probabilities before sampling
  stochastic maps.
- Compute Gaussian posterior predictive statistics for all replicates in
  one pass per statistic. Condition only the root for posterior prediction.
- Retain only observed-tip draws and active parent states during Gaussian
  posterior predictive simulation.
- Batch joint Gaussian posterior draws using precomputed branch conditionals.
- Build posterior sample table metadata once per node and repeat it across draws.
- Reuse the fixed simulation root and compiled tree across parametric bootstrap replicates.
- Reuse fixed regime parameters from the original fit and skip ancestral
  smoothing when Brownian, OU, and regime-model bootstrap refits only return
  parameter estimates.
- Skip ancestral reconstruction during continuous and discrete ASR model
  comparison.
- Reuse multivariate ASR branch distances across observations at the same node.
- Reuse the same tree pass for all traits in complete-data multivariate
  Brownian ancestral reconstruction.
- Batch common-ancestor lookups when building dense Gaussian covariances.
- Reuse the same Gaussian interval quantile throughout ancestral output tables.
- Solve for dense multivariate posterior covariances in bounded node batches.
- Reuse multivariate covariance indices and factor dense observation
  covariances in place during optimization.
- Check BMS-DRIFT rate identifiability from observed subtree splits without
  constructing every pairwise path.
- Compute transformed and directional-drift Brownian likelihoods without
  reconstructing every node during parameter searches and confidence-interval
  profiling. Reuse the tree geometry, tip observations, and likelihood
  evaluations during transformed Brownian fits.
- Contract raw zero-length branches without allocating a separate Brownian
  process first.
- Share order statistics between MCMCtree posterior medians and credible
  intervals.
- Draw threshold liabilities with scalar log-space normal quantiles when
  supported by SciPy. Reuse liability bounds across sweeps with fixed thresholds.
- Reuse continuous predictor loadings during dense errors-in-variables PGLS
  optimization, including automatic evolutionary-parameter searches. Reuse
  augmented sparse systems and fixed predictor precision factors in sparse fits.
- Reuse projected categorical predictor factors for observations sharing a
  species in errors-in-variables regression.
- Read singleton likelihood-group variances directly from the dense
  covariance diagonal and index larger groups once.
- Reuse sparse precision solves for marginal variances when multiple
  observations load the same latent state.
- Index comparison groups once when assigning counts in ASR comparison tables.
- Reuse tree covariance and Cholesky factors across phylogenetic GLMM trials.
  Reuse accepted sparse-mode evaluations, batch multinomial curvature
  calculations, and avoid redundant assembly of sparse latent covariance
  components. Reuse sparse Hessian row indices, build multinomial blocks
  directly in CSR format, and prepare sampling factors only when bootstrapping.
- Reuse fixed predictor covariance projections in dense regression fits and
  evaluate only coefficient point estimates during GLMM bootstrap refits.
- Reduce covariance copies and reuse sparse tree components in multivariate
  PGLS. Whiten the dense design and response in one triangular solve.
- Use scalar branch updates for single Gaussian tree simulations.
- Reuse branch parameters across Gaussian ASR bootstrap simulations.
- Reuse branch variances, sampling coefficients, and clade metadata across
  traits in independent contrasts. Reuse the selected PGLS fit when bootstrap
  replicates estimate an evolutionary parameter.
- Enumerate wide, dense clade masks by byte while preserving clade IDs and
  descendant order.
- Reuse the same covariance across Pagel's lambda trials when tips share no
  nonzero branch variance.
- Scale sparse tree simulation innovations in one array operation before
  propagating them through the tree.
- Group regression inputs and replicate observations by tip before processing
  individual traits. Build ancestral and sampling covariance output tables
  by column.

## [0.46.6] - 2026-11-14

### Added

- Support resumable WGD count bootstraps, supplied background genome doublings,
  and diagnostics for the fitted count background.

### Fixed

- Preserve rare WGD transition and ascertainment probabilities in log space.
- Preserve short branches in Brownian, OU, and SHIFT calculations and keep
  estimates stable at extreme trait scales in DTT, phylogenetic signal, and PCA.
- Preserve small differences in Ks corrections and weighted tree distances,
  and stabilize minimum-variance rooting and MCMC diagnostics.

### Performance

- Reuse WGD transitions and prune unrepresented species from gene-topology
  likelihood calculations. Share tree indexing across MUL hypotheses.
- Reduce Gaussian fitting and simulation work in ASR and SHIFT, and solve
  fixed-covariance multivariate OU optima directly with GLS.
- Reduce work and memory for Ks summaries, phylogenetic signal permutations,
  DTT simulation and drawing, and path distances between large trees.

## [0.46.5] - 2026-11-13

### Added

- Date gene trees from amino acid alignments with the RADTE MCMCTree backend
  using CODEML, the bundled LG matrix and approximate likelihood (issue #32).

### Fixed

- Normalize unknown DNA bases for PAML and reject incomplete or invalid
  MCMCTree traces before publishing RADTE results.
- Stop PAML child processes on timeout on POSIX.

### Performance

- Run independent MCMCTree chains concurrently and read each alignment and
  chain trace once. Build RADTE age-sample tables from arrays.

## [0.46.4] - 2026-11-13

### Fixed

- Score the same gene trees for every MUL hypothesis when a caller supplies
  a single-pass iterable.

### Performance

- Validate and index gene topologies and resolve species labels once per
  D+L search instead of repeating those operations for each MUL hypothesis.

## [0.46.3] - 2026-11-13

### Fixed

- Enforce minimum RADTE age gaps at fixed calibration boundaries and report
  why a converged optimizer candidate failed validation (issue #31).
- Preserve minimum age gaps at RADTE profile endpoints and reject infeasible
  fixed chronologies before calculating likelihoods.

### Performance

- Keep the RADTE branch-initialization precision matrix sparse, reuse the
  age-gradient design, and compute feasible profile endpoints in one pass.

## [0.46.2] - 2026-11-11

### Fixed

- Preserve small nonzero weighted path differences and accumulate large
  topological and weighted path distances in exact branch units before rounding.
- Normalize staged package permissions for reproducible wheel builds.

### Performance

- Index clades, leaf intervals, projected splits and repeated tree mappings
  across comparison, reconciliation, annotation, sampling and subtree commands.
- Reduce retained drawing layouts, posterior samples, annotation buffers and
  temporary containers during Newick and table processing.
- Reuse Gaussian factors, branch transitions and fixed covariance models in
  ASR, regression, GLMM, phylogenetic signal and PCA calculations.
- Reuse WGD emissions, transitions and topology terms, and prepare shared-family
  Ks bootstrap observations and trio indices once per calculation.
- Stream DTT simulation tables and IQ-TREE Hessian exports, reuse codon state
  masks, pack DNA site patterns and inspect FASTA alphabets record by record.
- Share MUL species indexes and gene-tree inputs across candidate evaluations
  and worker processes.

## [0.46.1] - 2026-11-09

### Added

- Use the checksum-verified VertLife amphibian consensus as a reference for
  topology constraints, dated branch lengths, rooting, and divergence-age reports.
- Support offline reference files and cached downloads. Include species matching
  and source provenance in the reports.

### Fixed

- Preserve input branch precision and annotations in VertLife rooting and age
  reports. Accept rooted polytomies in the age-report mode.
- Read UTF-8 species lists with an optional byte-order mark.

### Performance

- Check repeated-species groups and projected root splits without rescanning
  descendant tip sets. Share downloads across concurrent cache misses.

## [0.46.0] - 2026-11-05

### Added

- Provide reusable parent/LCA, branch-feature, constraint, foreground, tool-tree,
  calibration, reconciliation-record and presentation APIs for workflows.
- Add opt-in `extended-taxonomic` species parsing, ASTRAL support-label
  conversion, comment removal and optional R tree/chain diagnostic backends.

### Fixed

- Preserve strict support transfer and ordered raw reconciliation evidence;
  reject invalid result taxa, repeated chain inputs and malformed samples.
- Stage validated GeneRax exports before publication and protect input paths.

### Performance

- Avoid quadratic ancestor and foreground-clade storage on deep trees, batch
  numbered clade keys, and avoid unused split reports during property transfer.

## [0.45.3] - 2026-11-03

### Added

- Export stable species-clade IDs for every implied LCA loss, including repeated
  losses of separate copies on one species edge. Counts retain the existing
  duplication/speciation convention and exclude losses above the gene root.
- Keep loss locations unavailable for NHX/overlap or unmapped events; mapped
  LCA gene leaves explicitly have an empty loss list.

## [0.45.2] - 2026-10-27

### Changed

- Draw one observed gene tree inside the species tree by default for X1
  documents, preserving its topology and compatible recorded D/T/L events.
- Start transferred copies on fresh recipient branches, preserve opposite-arm
  S/D forks, and retain X-replaced source events in selectable HTML details.
- Reduce display crossings with bounded branch rotations and use centered,
  uniformly spaced turns and equal-width sibling species corridors.
- Accept display schema 0.2.0 while retaining legacy saved views and the
  unchanged scientific document schema.

## [0.45.1] - 2026-10-26

### Changed

- Remove tests for unreachable internal inputs and unsupported helper use cases,
  plus helper assertions already covered by higher-level numerical regressions.

## [0.45.0] - 2026-10-24

### Added

- Read validated reconciliation documents from canonical JSON, recPhyloXML,
  phyloXML, Newick/NHX and saved reconciliation tables through `nwkit draw`.
- Render embedded, paired and nested histories and arbitrary comparison panels
  as PDF, SVG, PNG or offline HTML with selectable events and embedded PDF.
- Preserve source trees, recorded events and provenance in normalized document
  output, with explicit display selections and recoverable output bundles.

### Fixed

- Keep nested copy paths orthogonal, separate concurrent forks, retain terminal
  loss versus marginalized-empty-side distinctions, and include labels and
  transfer curves in export bounds.

## [0.44.0] - 2026-10-23

### Changed

- Reduce repeated ancestor and descendant traversal in LCA queries, consensus
  construction, clade summaries, monophyly checks and tree-to-table output.
- Reduce temporary allocations in Gaussian covariance construction, Brownian
  DTT batches, TSV input and sampling-covariance validation.
- Reuse trait-independent contrast metadata and requested descendant-taxon
  summaries while preserving trait-specific calculations and output order.
- Document two rounds of measured performance candidates, including rejected
  approaches, exact-output checks and workload-specific tradeoffs.

## [0.43.57] - 2026-10-22

### Changed

- Reuse a resolved correlation spectrum across exact-observation signal lambda
  profiles, preserving sampling-error and ill-conditioned-spectrum calculations.
- Fill large Gaussian covariances by descendant blocks with bounded temporary
  storage, retaining arbitrary node order, repeated nodes and stable fallbacks.
- Reuse final PCA whitening and adjacent full-OU moment products without
  changing ML divisors, rank diagnostics or matrix multiplication order.
- Batch rare-family log pruning within a workspace estimate, preserving count
  tails, ascertainment and missing-subtree likelihoods.
- Reuse validated uniformization preparation within each stochastic-map request
  while retaining work/storage guards, conditional tails and indexed seeds.
- Accelerate final ER posterior pruning only for fixed rates and at least 32
  states, checking the actual transition structure exactly. Rate optimization
  retains its existing calculation.

## [0.43.56] - 2026-10-22

### Fixed

- Accept rounded dated-tree branches using the existing tolerance against the
  whole tree height, preserving supplied ages, intervals and branch lengths.
  Reject excessive root-to-tip spread, including accumulated differences that
  local child-mean comparisons could miss, before attaching inferred ages.
- Reject nonfinite or negative dated-tree branches and invalid tolerances.

## [0.43.55] - 2026-10-22

### Changed

- Reuse covariance factors in exact-observation K permutations and existing Cholesky factors throughout dense GLMM fits.
- Group cluster scores without repeated observation scans while retaining their original reduction order; batch grouped predictor covariance products within a workspace budget.
- Accelerate exact numeric diagonal checks and log-domain count transitions without changing object-array behavior or branching-process probabilities.
- Batch Brownian DTT simulations within a bounded workspace while preserving indexed random streams and exact serial/parallel results.
- Construct only observed covariance during large, highly missing dense multivariate PGLS optimization, retaining the full final covariance for callers.

### Fixed

- Preserve consumed random draws on failed K permutations and lazy input handling for empty simulation requests.

## [0.43.54] - 2026-10-17

### Changed

- Run complete CI regression suites in parallel on each platform and combine worker branch coverage without lowering the coverage floor or changing scientific studies.

## [0.43.53] - 2026-10-15

### Changed

- Allow Python callers of `root_compare_main` to retain exact midpoint, MAD and MV rooted trees from the comparison pass, avoiding repeated rooting and lossy table round trips.

## 0.43.52 (2026-10-13)

- Notify the central Dependabot controller after prepared updates finish CI.

## [0.43.51] - 2026-10-13

### Changed

- Update development-tool constraints after validating the current regression and release checks.

## [0.43.50] - 2026-10-09

### Fixed

- Stabilize negative-binomial log probabilities near the Poisson limit instead
  of subtracting large log-gamma values. Preserve the NB2 model, optimizer
  convergence checks and bounds; include zero-inflated and hurdle likelihoods
  and independent high-precision probability/dispersion-score regressions.

## [0.43.49] - 2026-10-09

### Fixed

- Apply the existing near-machine-precision alpha-grid coordinate contract to
  archived SHIFT replay comparisons as well as probability metadata validation.
  Platform-dependent `geomspace` rounding no longer rejects identical statistics,
  probabilities and decisions; changed probabilities, grid entries and ordering
  are still rejected.

## [0.43.48] - 2026-10-09

### Fixed

- Replay archived SHIFT bootstrap fits from their exact stored observations
  after independently verifying regenerated data. Keep input-roundoff allowances
  separate from exact probability/decision checks, and report both test records
  when a seeded replay still disagrees.

## [0.43.47] - 2026-10-09

### Changed

- Keep replicated WGD count and Ks coverage studies behind pytest's explicit
  `--run-studies` option; run their original protocols once in weekly/manual
  CI instead of every platform and coverage job. Retain small real-bootstrap
  and independent-reference regressions, and reduce signal CLI bootstrap draws
  where tests check metadata, ordering and missing data rather than significance.

### Fixed

- Keep weekly/manual scientific studies in a separate concurrency group so
  ordinary pushes do not cancel the only scheduled study run.
- Allow the existing bounded non-Gaussian elastic-net curvature resets after a
  finite line-search failure, retaining successful termination, stationarity,
  objective and iteration-budget checks.
- Replay the archived SHIFT experiment with its declared single-thread BLAS
  protocol, initialized before numerical imports; keep all 480 replays and
  exact discrete-decision comparisons.

## [0.43.46] - 2026-10-09

### Fixed

- Exclude automatic AngioCal stem calibrations when the candidate divergence or
  either child branch conflicts with sampled NCBI clades. Report
  `conflicting_tree_taxonomy` instead of placing fossil minima on nodes created
  by an incompatible rooting; retain projections where the local rooted split is
  taxonomically compatible.

## [0.43.45] - 2026-10-09

### Changed

- Replace the optional `xlrd` reader with a dependency-free XLS parser for
  AngioCal. Preserve bundled official records, original source metadata and
  date/boolean/error-cell validation; read custom XLS files and reproduce the
  normalized TSV without an Excel-reading package. Remove `xlrd` from test and
  development dependencies; retain `xls` as an empty compatibility extra.

### Fixed

- Reject overlapping XLS sheet and OLE stream allocations before repeated
  parsing or calibration import, invalid nested worksheet substreams and rows
  beyond the BIFF version's limit. Preserve physical/directory sheet ordering
  differences and support legacy Macintosh Icelandic and Turkish text.
- Avoid quadratic scans of malformed number-format brackets and repeated
  date-format classification across cells sharing one format.

## [0.43.44] - 2026-10-09

### Changed

- Remove `xlrd` from mandatory runtime dependencies. Verify the official
  AngioCal v1.0 workbook and use its bundled, independently verified normalized
  records without changing source hashes, metadata or original worksheet rows.
  Custom XLS input retains an optional `xls` extra; TSV input needs no extra.
  Preserve the bundled TSV's checksum during Windows Git checkout by fixing
  its line endings to LF.

## [0.43.43] - 2026-10-08

### Added

- Import pinned AngioCal v1.0 fossil minima through `mcmctree`, with local
  XLS/TSV inputs, conservative crown/stem placement, explicit fossil anchors,
  Ma-unit conversion, source/reference reports, nominal-bound validation and
  staged tree/report output. Reject combining AngioCal with TimeTree.

### Fixed

- Preserve MCMCtree tip labels containing `NoName` or colon-number text while
  omitting branch lengths from calibration-tree output.
- Preserve prior-parameter precision and exact fossil IDs; protect automatic
  AngioCal caches from audit/output collisions and include first downloads in
  audit input hashes. Reject incompatible PAML topologies/names, ineffective
  `@age` fossil annotations, invalid bounded priors and inconsistent crown/stem
  metadata in AngioCal mode.
- Normalize existing AngioCal prior constructors for PAML and reject unsupported
  annotations instead of discarding them. Exclude digit-only PAML tip identifiers,
  distinguish internal clade assertions from tip names, and detect original XLS
  inputs without relying on filename extensions.
- Reject Excel Boolean/date cells and error codes rather than importing them as
  fossil ages or identifiers.

### Changed

- Document standard local release validation for the affected CPython 3.12.14
  timed-traceback hang, preserving complete test coverage and scientific settings.

## [0.43.42] - 2026-10-07

### Fixed

- Write BOM-bearing test fixtures as UTF-8 and assert native relative GeneRax
  paths on Windows, retaining the same inputs and worker protocol.

### Changed

- Add opt-in, bounded test-start markers, CI test progress, a diagnostic stack
  dump for long tests, and
  allowlisted Python/package/BLAS metadata. Identify the cell, replicate, lane
  and seed on an archived replay mismatch without changing scientific checks,
  test selection, job deadlines or retry behavior.

## [0.43.41] - 2026-10-06

### Changed

- Default leading rooted/unrooted output tokens to off across tree-writing CLI
  commands; add `--rooting-token yes` for explicit output, using one shared
  policy for common writers, RADTE, MUL trees and gene-tree-search outputs.
- Preserve existing annotations and root interpretation without adding NHX to
  ordinary rooted binary trees. Retain metadata when topology cannot express
  the state; strict plain-Newick conversion rejects information loss before
  replacing files. NEXUS retains its format-specific declaration.
- Keep dated branch precision, companion-output transactions, saved-model
  compatibility and native external-worker/calibration syntax unchanged.

## [0.43.40] - 2026-10-06

### Added

- Add `gene-tree-search` to detect species-overlap covers and LCA cuts, propose
  joint tip/clade regrafts, and compare complete-tip topologies with independent
  GeneRax EVAL fits under DL or DTL models. Report finite-search coverage,
  per-round likelihoods, score-rounding bounds and input provenance.
- Include the supplied BMI1 regression fixture, exhaustive small-tree reference
  checks and real GeneRax checks for both reconciliation models and root policies.

### Fixed

- Retain and warm-start the best fit across equal refit rounds for every topology,
  including the baseline; select only candidates with resolved joint improvement.
- Preserve canonical move metadata when duplicate candidates are reserved;
  distinguish protein asparagine from unknown DNA and validate fitted trees.
- Support inline/stdin tree provenance, reject absent output directories before
  search, and protect all companion outputs from audit collisions.
- Write round-relative GeneRax paths so spaces, quotes and comment characters
  in work-directory names do not corrupt family-file paths or native workers.
- Stop local POSIX workers when a launcher exits unsuccessfully, as well as on
  timeout or cancellation.
- Use iterative tree copies for gene-tree proposals, GeneRax serialization and
  MUL mapping annotations, preserving support for deep trees on Python 3.10/3.11.
- Exclude SciPy 1.18.0 and 1.18.1 after reproducing a finite-input matrix
  exponential hang outside NWKIT; document the input and removal condition.
- Preserve probability-one survival in count-WGM ascertainment algebra, avoiding
  a rounded probability above one and invalid pulse logarithm without clipping.

### Changed

- Document the command, reproducible BMI1 evidence, component-preserving and
  pairwise-coupling restrictions, and the limits of biological interpretation.

## [0.43.39] - 2026-10-03

### Fixed

- Preserve original-coordinate floating-point roundoff when centering exact
  Gaussian observations and fixed roots, avoiding false deterministic
  conflicts on platforms with slightly different OU coefficients. Keep real
  conflicting observations rejected in likelihood, smoothing and sampling.
- Allow the complete scientific test and quality jobs to finish on hosted CI
  runners by increasing their execution budget from 30 to 120 minutes, without
  removing checks or reducing scientific replicate counts.

## [0.43.38] - 2026-10-03

### Added

- Add opt-in conditional MUL/MSC likelihoods and bounded age/Ne estimation,
  with explicit parameter-identifiability and optimization diagnostics.
- Add experimental locus DL + ILS null/allopolyploid comparison, finite-grid
  search-wide calibration, detection/hybrid conditional integration, and
  conservative Chernoff-KL score-bank uncertainty bounds.
- Add D+L `--node-out` for complete node assignments across every globally
  tied best hypothesis, with rooted topology/clade identities and explicit
  resource-limit failures. Preserve the legacy first-best detailed report.
- Add independent reference checks, frozen research protocols and validation
  reports, including fixed-data MC budget diagnostics. These experimental
  models do not establish production WGD detection or node-origin posteriors.

### Fixed

- Restore saved histogram strata when replaying research banks, preserving
  exact probabilities and scores instead of using pooled-count approximations.
- Reject incompatible model-specific options and protect all related outputs
  and inputs through shared staged publication and provenance contracts.

### Changed

- Extend command documentation and retain alphabetical feature listings;
  D+L remains the default model and existing output contracts are preserved.
- Include MUL research scripts and protocols in reproducible source archives.

## [0.43.37] - 2026-10-02

### Added

- Add `ksrate` for focal-lineage Ks correction, shared-family bootstrap
  diagnostics, and conservative simultaneous pair-median intervals.
- Add `mul-reconcile` for exact minimum duplication-plus-loss reconciliation
  of auto-/allopolyploid MUL-tree hypotheses, including all optimal mappings,
  explicit resource limits, and GRAMPA-compatible score/detail columns.
- Add experimental `wgd-count` gene-count DL/WGM scans with missing-data and
  detection handling, branch-burst diagnostics, numerical convergence checks,
  and search-wide parametric bootstrap.
- Add `wgd-tree` fixed-topology DL/WGD likelihoods and conditional node-origin
  assignments from supplied count fits, with analytic branch transport.
- Document command contracts, independent reference checks, scientific audits,
  and the limits of parsimony, model-conditional support, and Ks uncertainty.

### Changed

- Alphabetize the complete README and Wiki Home subcommand lists and add
  dedicated Wiki pages for the four new commands.

## [0.43.36] - 2026-10-01

### Changed

- Keep `[&R]`/`[&U]` declarations in shared Newick output by default instead
  of converting them to root NHX. Add `--rooting-nhx yes` for the previous
  representation, retaining existing NHX and otherwise-lost unknown states.

## [0.43.35] - 2026-09-28

### Fixed

- Reject CLI output paths that would overwrite input trees, tables, mappings,
  or sequence files, while retaining supported in-place tree edits.
- Include the missing input and output roles in provenance records and prevent
  audit logs from replacing those paths.
- Stage image metadata outputs together and restrict frozen SHIFT audit replay
  to a trusted archived engine digest.
- Include repository tools in the security gate, correct coverage terminology,
  and repair local-only links in historical reviews.

## [0.43.34] - 2026-09-28

### Added

- Add opt-in studentized bootstrap inference for Gaussian phylogenetic
  regression and an opt-in parametric-bootstrap test for Pagel's lambda.
- Retain independent calibration records and audit tools for regression,
  RADTE interval methods, and phylogenetic signal.

### Fixed

- Preserve event-average coefficient inference during regression bootstrap
  refits and clarify errors-in-variables identifiability diagnostics.
- Guard RADTE profile intervals against inferior reference fits and improve
  their constrained-search diagnostics.
- Skip lambda bootstrap draws when the observed likelihood ratio is zero and
  reduce repeated work in known-SE likelihood evaluations.

### Validation

- Document remaining limits: RADTE profile undercoverage, predictor-error
  regression undercoverage, and uninformative eight-tip lambda profile
  intervals. These findings do not change the default inference methods.

## [0.43.33] - 2026-09-23

### Fixed

- Recognize a converged refinement of the selected scalar-search interval when
  a flat objective has equal values at separated coordinates, without borrowing
  convergence from another interval.

## [0.43.32] - 2026-09-22

### Fixed

- Reject duplicate or empty headers and ragged rows in shared and image-specific
  species mapping TSVs instead of silently overwriting or ignoring fields.
- Read species and rename mapping files as UTF-8 with an optional BOM, while
  preserving literal keys and support for standard input.

## [0.43.31] - 2026-09-22

### Changed

- Share descendant flag propagation between the two mark clade-selection modes,
  preserving their separate ancestor selection, traversal order, and outputs.

## [0.43.30] - 2026-09-22

### Fixed

- Report stdin and inline tree input accurately in `info`, while retaining
  resolved file paths for file input.
- Document and verify a same-version SciPy wheel recovery for the Python 3.10
  native-extension import failure on macOS 27 ARM64, without changing runtime
  dependency constraints.

## [0.43.28] - 2026-09-22

### Fixed

- Correct the annotated-tree conversion example to remove all properties
  explicitly before plain-Newick output, and route documentation links to
  their respective command guides.
- Add a runnable first analysis and clarify installation isolation, table
  columns and units, configuration precedence, cache controls and rerun behavior.

## [0.43.27] - 2026-09-22

### Changed

- Add repository-specific agent guidance and a change-validation skill; centralize
  environment preflight, affected-test selection, and check cost boundaries in
  the development guide.

### Fixed

- Replace the removed wiki-example test path in source-distribution CI checks
  with the maintained CLI/TSV interface suite.

## [0.43.26] - 2026-09-22

### Changed

- Consolidate redundant test scenarios and replace weak output smoke checks with
  exact behavior assertions; remove internal/library self-checks and excessive
  numerical repetitions while retaining independent scientific and failure-path
  regression coverage. See `reviews/test-suite-2026-09-22/README.md` for decisions.

## [0.43.25] - 2026-09-22

### Fixed

- Protect shift simulation inputs and truth/latent outputs from audit-log
  collisions and include their hashes in audit records.
- Reject annotation outputs that replace input trait tables, and reports that
  replace input trees; preserve intentional in-place tree annotation.
- Stage standalone Newick file writes so handled write failures preserve
  existing results, and reject ambiguous rename-table headers and row widths.
- Refine the best scalar-search basin before less promising minima and report
  convergence for the selected solution rather than an unrelated basin.
- Validate Mk boundary diagnostics against the fitted rates and an independent
  likelihood calculation across numerical environments.

## [0.43.24] - 2026-09-21

### Fixed

- Separate IQ-TREE trial likelihoods from derivative requests so exact dating
  can reject poor trial points with nonfinite unused IQ2MC derivatives.
  Keep finite-score checks and strict derivative validation wherever derivatives
  are consumed, including cached evaluations; avoid requiring unused derivatives
  during model prefit and frozen-model consistency checks.

## [0.43.23] - 2026-09-20

### Changed

- Group repository documentation under `docs/guides/` and `docs/validation/`,
  update links and CLI references, and keep the documentation in distribution
  archives.

## [0.43.22] - 2026-09-18

### Added

- Add `constrain --backbone ncbi_apgv` with a 68-tip backbone transcribed from
  APG V Figure 1 (66 orders plus Huaceae and Columelliaceae), preserving its
  polytomies and prioritizing the two unplaced families in taxonomy matching
  ([DOI](https://doi.org/10.1111/jse.70096)).

## [0.43.21] - 2026-09-17

### Changed

- Remove tests that duplicated production implementations, inspected private
  optimization details, or re-tested mock data without exercising the product
  path. Consolidate transport and numerical boundary cases in their canonical
  suites.

## [0.43.20] - 2026-09-17

### Fixed

- Propagate affine-operation roundoff bounds for exact Gaussian messages through
  cancellation to zero while retaining rejection of conflicting observations.
- Read the Unicode process-output fixture explicitly as UTF-8 on Windows.

## [0.43.19] - 2026-09-14

### Fixed

- Factor small errors-in-variables covariance roots with QR to retain likelihood
  curvature near zero residual variance without Woodbury cancellation.
- Limit deterministic Gaussian-message and archived nuisance-grid comparisons
  to machine-roundoff tolerance, while rejecting substantive changes.
- Retain hard regression-calibration timeouts on Windows with a reusable spawned
  worker that is terminated and replaced after a timeout.
- Preserve LF source bytes for calibration hashes and make Unicode, fake-worker,
  and table-output test fixtures portable across Windows and POSIX systems.

## [0.43.18] - 2026-09-14

### Fixed

- Keep archived calibrated-shift audits stable when equivalent branch
  representations differ only by numerical-library roundoff, while retaining
  exact tip-partition and calibration decisions.
- Make regression-calibration peak-memory reporting portable to Windows, where
  the POSIX `resource` module is unavailable.

## [0.43.17] - 2026-09-11

### Fixed

- Link the external IQ-TREE worker with the system zlib selected by its CMake
  build, fixing unresolved gzip symbols when zlib is not bundled into the
  static IQ-TREE library. Preserve the selected Debug/Release library path.

## [0.43.16] - 2026-09-11

### Added

- Add experimental native multivariate OU shift inference with bounded path
  search, automatic search caps, AIC/AICc/BIC, calibrated selection and bootstrap
  support. Support joint trait covariance, shared or trait-specific attraction,
  bounded dense GLS with checked analytic gradients, and reproducible
  `shift-simulate` generation from explicit parameters or fitted models.
  See `NATIVE_SHIFT.md` and `SHIFT_JOINT.md`.

- Export all optimal reconciliation roots with `root --candidates-out` as a
  transactional Newick collection. Add nullable per-event `implied_losses` to
  LCA reconciliation tables for downstream duplication/loss summaries.

### Changed

- Require a same-process numerical capability probe for pBIC backends; export
  boundary-family and calibration-scope metadata. Retain independent null audits
  and close the final confidence-set calibration attempt without adoption after
  its prespecified power-improvement screen failed.

- Make event-average estimating equations the default reconciled coefficient
  estimand, with a separate common-coefficient likelihood option and explicit
  inference metadata. Remove event pseudo-determinants and row-count inflation
  from biological covariance and bootstrap generation.
- Require an explicit observation mechanism for censored-Gaussian bootstrap;
  regenerate censoring labels and bounds from detection limits or interval bins.
- Separate penalized point estimates from frequentist Wald/LR/profile inference.
  Add null-generated GLMM objective-difference tests and optional pointwise
  test inversion on an explicit coefficient grid, with Monte Carlo error.
  Bootstrap failures abort inference rather than being replaced.

### Fixed

- Preserve exact stationary modes in sequence and symmetric Mk transition
  matrices, including extremely long branches and disconnected Mk graphs.
- Avoid constructing empty optimizer bounds for fixed-age, branch-only RADTE
  diagnostics and calibrated profiles with recent SciPy versions.
- Resolve numerically tied marginal rate-variance fits by explicitly refitting
  the zero boundary and checking its one-sided score, retaining genuine small
  positive variances and the corresponding interval diagnostics.
- Keep missing bootstrap Monte Carlo standard errors numeric so shape-refitted
  regression bootstrap can populate them with pandas 3.
- Restore the `root --candidates_out` compatibility alias and four historical
  review artifacts recovered from an archived worktree.
- Make archived shift audits portable across numerical libraries: tolerate only
  near-machine roundoff in generated arrays, LR statistics and confidence bounds,
  while retaining exact seeds, counts, Monte Carlo p-values and decisions.

- Preserve requested shift regimes and duplicate validation when Python callers
  supply a one-pass iterator of branch IDs.
- Read simulation parameter/model JSON and regression predictor lists as UTF-8
  so non-ASCII trait and predictor names work under non-UTF-8 locales.

- Preserve branch-fit likelihood resolution for extremely poor initial rates,
  center large trait offsets before fitting, and reject nonfinite convergence
  gradients. Include the supplied initial model in local identifiability checks.

- Allow replicate-observation aggregation to fill missing ASR tips without
  requiring pre-existing measurement-error entries for unobserved values.

- Harden joint individual ASR against premature covariance-optimizer stopping,
  unit-dependent matrix validation, variance underflow during unit restoration,
  and cancellation in conditional covariance calculations. Make normalization
  independent of row order and verify every reported converged start.

- Harden signal diffusion-rate profiling for widely separated sampling-error
  scales and exact observations; use logarithmic search and stable unit
  restoration instead of losing small optima or overflowing intermediate scales.

- Diagnose all THRESHOLD node liabilities, second moments, categories and free
  thresholds using rank/split/folded R-hat, multi-lag bulk/tail ESS and probability
  MCSE. Distinguish structural constants from unvisited/stuck quantities; add
  `--liability-diagnostics-out`, dispersed reproducible initialization, temporary
  disk-backed traces, and diagnostic method metadata. Existing aggregate ESS
  columns now summarize the new diagnostics, not lag-one ESS.
- Preserve the relative probability of disjoint threshold observation intervals
  in extreme Gaussian tails using log-domain interval masses.

### Added

- Add opt-in fixed-assignment BM/OU parameter estimation to
  `asr --model BRANCH-GAUSSIAN --branch-fit`: explicit parameter sharing and
  bounds, numerical identifiability and convergence checks, fitted model
  replay, ASR plots and diagnostic refits. Jumps and root parameters stay
  fixed; process JSON schema 2 records the estimation diagnostics.

- Add paired known-error shift diagnostics and research-only nuisance-envelope
  calibration with explicit unresolved results and certified variance-tail
  extension. Retain the production CLI calibration limitations.

- Add `asr --model BRANCH-GAUSSIAN` with strict direct/regime TSV assignments,
  explicit root priors, fixed-parameter summary/likelihood/prior samples,
  normalized model TSV and process JSON export, and transactional outputs.
  Support common ASR figures, posterior diagnostics, and conditional/prior
  histories with each prescribed Gaussian end jump shown exactly once.

- Audit stochastic mapping: control truncation relative to rare endpoint
  probabilities; stabilize duration variance and local-coordinate time-bin
  integration; reject unresolved root coordinates and overflowing summaries;
  bound probability-grid work and dense simulation arrays; render labels
  literally even when they contain dollar signs.

- Extend discrete ASR stochastic maps with conditional event-time histories,
  branch/state duration summaries, lineage-time bin summaries, probability
  grids, and PNG/PDF/SVG ribbons. Preserve seeded transition-count output and
  worker-count reproducibility, and commit combined ASR exports transactionally.
  See `STOCHASTIC_MAPS.md`.

- Add individual-keyed multivariate BM ASR with simultaneous ML/REML estimation
  of evolutionary Sigma and full/diagonal within-species W, partially observed
  individuals, latent species/ancestor reconstruction, individual predictions,
  and explicit identifiability and conditional-uncertainty diagnostics.
  See `ASR_INDIVIDUALS.md`.

- Add `nwkit pca` with BM/shared-lambda covariance or correlation PCA, score and
  loading tables, evolutionary eigenvalues, reusable model JSON, conditional
  ancestral scores and phylomorphospace figures. See `PCA.md`.

- Add `nwkit signal` for batch Blomberg K and Pagel lambda estimation, known
  sampling errors, K permutation tests, lambda profile intervals and likelihood
  ratio tests, per-method BH correction, and explicit unestimable-trait rows.
  See `SIGNAL.md` for statistical conventions and examples.

- Audit calibrated shift selection: count only enabled candidates, use QR
  least squares, batch bootstrap residual calculations, reject unbounded mixed
  zero-error likelihoods, and calibrate the no-error null across the alpha grid.
  Export explicit probability bounds in schema 7, reconstruct/replay evidence,
  and add independent random-tree and weak-pull validation.

- Default small-tree OU shift selection to complete-search parametric bootstrap
  calibration. Include exact Brownian and independent α limits, suppress weakly
  identified optima, and retain IC inference through explicit `--selection ic`.
  Add versioned model output and independently seeded validation studies.

- Add a frozen 520-dataset OU selection study comparing BIC/pBIC, two-stage/joint
  search and alpha bounds, with paired recovery/error metrics, independent
  likelihood audits, complete candidate ledgers and a portable technical report.

- Record the kfl1ou pBIC coordinate/fitted-alpha correction and its before/after
  reproduction; replay the joint-search grid with the corrected local backend
  and mark historical pBIC evidence as belonging to the old implementation.

- Add `nwkit dtt` for scalar or joint continuous-trait disparity through time,
  fitted Brownian simulations, MDI, transactional TSV/JSON outputs and figures
  with aligned observed-trait trees, compact heatmaps by default for any trait count, and independent
  display-column selection and color scaling.
  Include geiger reference checks and a reproducible example. Harden deep-tree
  pruning, event-time rounding, extreme-unit color scales, and literal/Unicode
  figure labels.
- Add a small-tree joint shift/convergence reference, held-out candidate ledgers
  and independent likelihood verification. Audit score equivalence and flag
  kfl1ou pBIC representation discrepancies instead of reporting improvements.

- Audit shift simulation exports against regenerated truth, actual inputs and
  saved model results; reject stale summaries, publish bundles transactionally,
  and reject duplicate grid entries or invalid bootstrap counts before a run.

- Add an independent branchwise OU simulation harness for shift/convergence
  validation, paired BIC/pBIC pilot evidence, truth-partition recovery metrics,
  Monte Carlo intervals and explicit outer/inner failure denominators.

- Make shift result checks account for cancellation along each ancestral path,
  while preventing unrelated large effects from masking invalid shared optima.
  Retain directly fitted optima instead of cancellation-prone reconstructions,
  and keep search-bound metadata attached to the original discovery fit.

- Add opt-in `nwkit shift --convergence`: refit shared OU optima using backward
  search, preserve unconstrained diagnostics, propagate shared labels to ASR,
  and repeat both discovery stages in bootstrap. Model JSON uses schema 5.

- Add parametric bootstrap selection support to `nwkit shift`, with successful
  refit denominators, failure counts/messages, branch and configuration support,
  and tip-partition frequencies in model JSON schema 4. Preserve counts for
  failures whose messages the backend omits and warn on partial failure.

- Add experimental `nwkit shift` with an external kfl1ou backend for single-trait
  OU optimum-shift discovery, ASR-compatible branch-regime maps, candidate/model
  metadata and optional RDS fits. Preserve original time units and validate
  clade mappings independently of backend edge numbering. Include shift effects,
  conditional regime optima, tip predictions/residuals and structured search
  diagnostics; verify fixed-parameter moments and likelihoods against kfl1ou
  across root models, nested shifts, the BM boundary and time rescaling.
  Add named known-SE input, preserving observations and variances in output;
  canonicalize all-zero errors, validate error variance range and search
  diagnostics, and make result checks robust to trait units and short branches.
  See `SHIFT.md`.

- Restore the common underscore compatibility aliases for `regress-select`
  options while retaining kebab-case help and canonical spellings.

- Add `nwkit regress-select` for Gaussian, binomial, Poisson and negative-binomial
  phylogenetic lasso/elastic net with nested group CV, baseline predictions,
  coefficient paths, selection frequencies and audited transactional bundles.
  These exploratory outputs deliberately omit post-selection P-values.
  Refine Gaussian fits by GLS coordinate minimization, enforce independent
  KKT convergence checks, and flag rank-deficient lasso equicorrelation designs.
- Verify and polish scalar GLMM latent-mode scores when objective rounding near
  the negative-binomial Poisson limit stalls the numerical optimizer.

- Add a fixed-parameter branch-specific scalar Gaussian Python API combining
  BM, OU and prescribed Gaussian end jumps, with explicit roots and shared
  likelihood, ancestral-state conditioning and simulation.

## [0.43.15] - 2026-09-10

### Changed

- Use unmodified official IQ-TREE 3 for sequence dating. An optional external
  library worker keeps the fitted model, alignment and topology resident;
  auto discovery uses ordinary CLI evaluations when no worker is installed.
- Keep IQ-TREE source, libraries and executables outside the MIT NWKIT package.
  Document external library/adapter setup and separate Conda packaging.
- Replace the unpublished custom IQ-TREE session interface while retaining
  complete-export caching and shared marginal-profile matrices.

## [0.43.14] - 2026-09-09

### Added

- Add opt-in `nwkit radte --uncertainty studentized` with residual branch degrees
  of freedom, a small-sample t correction, and bounded age coordinates. Preserve
  point estimates and hard constraints; record unavailable intervals explicitly.
  Document paired coverage, availability and width on the original 200 families
  and 900 new independent families, with a reproducible validation runner.


## [0.43.13] - 2026-09-09

### Added

- Add `convert --node-label PROPERTY` and explicit `--properties keep|drop`
  for NHX-to-Newick workflows, preserving loss-aware defaults and tip names.
  Copy rooting properties before canonicalization, validate generated labels
  independently of input quoting policy, and reject ambiguous reserved NHX keys.
- Add reconciliation/RADTE result plots, species-age uncertainty propagation,
  and comparison reports with worked examples and validation guidance.

## [0.43.12] - 2026-09-09

### Changed

- Report cyclomatic-complexity increases as review warnings while enforcing a
  common per-function ceiling and documented, tested exceptions. Keep mandatory
  formatting checks and separate interval-bound expansion from drawing-axis setup.

### Added

- Add experimental `nwkit radte` with shared speciation ages, GeneRax/Notung
  input adapters, internal LCA reconciliation, native branch and sequence
  relaxed-clock estimation, conditional uncertainty, and an optional MCMCTree
  reference backend. See `RADTE.md` for estimator assumptions and validation limits.

### Fixed

- Keep root-age interval endpoints inside the saved drawing axes.
- Preserve joint-MAP rate variance when reusing a RADTE likelihood summary,
  reject incompatible zero-variance tree inputs, and avoid degenerate
  rate-bootstrap intervals at the strict-clock limit.

## [0.43.11] - 2026-09-08

### Fixed

- Read tree and trait-table files as UTF-8, with optional BOM, independently of
  the operating system locale; this fixes Japanese ASR input on Windows.
  Tree writers also use UTF-8 so names survive file round trips.

## [0.43.10] - 2026-09-08

### Fixed

- Protect species-map inputs from every ASR output, including file aliases.
- Refine full OU trait optima with a tree-based GLS solve and recompute the
  likelihood and posterior after covariance optimization.
- Reject excessive multivariate history matrix memory before refining the tree.
- Size equal-width figure columns to prevent overlapping tip labels in larger
  multivariate ASR and comparison figures.
- Apply Unicode font selection to standalone ASR figures and support observed
  heatmaps when the root is the only tip.

## [0.43.9] - 2026-09-08

### Added

- Add optional, value-ordered full tip labels below ASR and simulation panels,
  with thin connectors, shared value scales and explicit first-history labeling.

### Changed

- Give phylogeny, ASR and simulation plots equal widths and include labeled
  examples in the figure guide.

## [0.43.8] - 2026-09-08

### Added

- Add continuous ASR figures with shared-depth phylogeny, ancestral summaries,
  exact Gaussian sampled histories, observed-tip heatmaps and species-overlap
  event colors; include a reproducible 16-tip example.
- Add single-page per-model ASR comparison panels and computed `branch_id`
  labels for tree drawings.
- Expand ASR with bootstrap prediction-error intervals, tip/clade predictive
  cross-validation, phylogenetic predictive statistics, clade/MRCA-aligned tree
  ensembles and likelihood-compatible model averaging.
- Add discrete tip-likelihood/misclassification inputs, correlated continuous
  measurement covariance and known-error within-species replicate reduction.
- Add vector Gaussian pruning for missing/noisy multivariate traits, joint
  posterior samples, predictive simulation and bootstrap refitting; retain
  dense fitting for smaller supported problems.
- Add stable full-attraction multivariate OU with local identifiability checks,
  and fixed-parameter CTMC-modulated BM/OU and Gaussian compound-Poisson jump
  models with weighted history integration and Monte Carlo diagnostics.

## [0.43.7] - 2026-09-08

### Added

- Add `convert` for Newick, NHX, FigTree NEXUS and MCMCtree output, with explicit
  time scaling, interval retention/removal and selection of ambiguous trees.
  Preserve node names, support, interval methods/levels and unrelated comments;
  reject implicit property loss and unsupported NEXUS translation tables.
- Add `label --start` for configurable sequential numbering and
  `validate --require-all-lengths` for complete non-root branch lengths.

### Changed

- Share quote-aware container and age-annotation parsing across tree readers
  and conversion. Recognize MCMCtree's topology and paired dated-tree views.

## [0.43.6] - 2026-09-08

### Fixed

- Sampling keeps missing text ranks last and retains metadata whose names
  resemble internal sort keys.
- MCMCtree posterior readers reject duplicate raw column headers before pandas
  can silently rename and ignore conflicting age data.
- ER transitions avoid intermediate overflow when large rates are paired with
  short branches.
- Discrete rate-matrix validation scales rows before checking their sums, and
  stationary distributions normalize rate units before solving, preventing
  overflow from admitting invalid generators and underflow from rejecting valid
  stationary priors.
- Mk multistart fitting records SciPy's finite-difference bound-roundoff failure
  and runs the existing bounded Powell fallback instead of aborting the analysis.

## [0.43.5] - 2026-09-07

### Fixed

- Write BOM-bearing table2nwk regression fixtures explicitly as UTF-8 so they
  also run on Windows with a non-UTF-8 default text encoding.

## [0.43.4] - 2026-09-07

### Fixed

- Stage tree/companion-table output sets for sample, skim, annotate, transfer,
  and compose, restoring previous files on handled write/installation failures.
  Preserve intentional strict-mode diagnostic reports with atomic writes.
- Avoid generated label collisions with retained node names; recognize the
  root clade when every tip matches mark's target-only selection.
- Separate skim's internal mixed-clade sentinel from user category strings and
  reject duplicate table2nwk headers instead of silently discarding columns.
- Construct deep consensus trees iteratively without a Python recursion limit,
  assembling compatible clades once instead of repeatedly sorting all candidates.

### Performance

- Reuse Gaussian Cholesky factors with specialized solves, represent RF splits
  with bitmasks, iterate leaf intervals without consuming their prefixes, and
  obtain sister IDs without copying all siblings. Ranked sampling computes
  ancestor paths only for selected candidates.
- Warmup plus three-run medians on macOS x86_64, Python 3.10.14, NumPy 1.26.4,
  SciPy 1.15.2 and one BLAS thread: 400-tip ladder consensus construction changed
  from 2.988 to 0.0311 seconds; 1,600-tip ladder RF from 176.16 to 6.29 ms, with
  peak Python allocations reduced from 155.85 to 1.47 MiB; 8,000-tip star sister
  ID collection from 454.83 to 1.71 ms. RF/sister outputs and Gaussian numerical
  results were checked for equivalence. These are workload-specific measurements,
  not general speedup or process-RSS guarantees.

## [0.43.3] - 2026-09-06

### Fixed

- Reject multivariate PGLS coefficients that are not identifiable after
  response-specific missingness, for both ML/REML and dense/sparse fits; remove
  implicit diagonal jitter that changed singular covariance models without
  reporting the added noise.
- Make multivariate Brownian covariance/rank and Gaussian identifiability
  checks invariant to tree-time units. Accumulate OU path lengths without
  subtracting large root depths, and use observed distances for multivariate
  OU time normalization and default alpha bounds.
- Preserve covariance scale when a sparse covariance component is fitted by
  the dense multivariate PGLS path.

### Changed

- Reuse validated PGLS covariance components and use Cholesky/triangular solves
  instead of repeated general matrix factorizations. Replace quadratic tip-name
  searches in partial replicate expansion with a single index mapping.
  In `tools/benchmark_multivariate.py` workloads, warmup plus three-run medians
  changed from 74.69 to 18.24 ms for 80-tip/two-response PGLS and from 182.03 to
  1.21 ms for 8,000-tip half-observed replicate expansion (4.1x and 149.9x).
  macOS x86_64, Python 3.10.14, NumPy 1.26.4, SciPy 1.15.2, and one BLAS thread
  were used for both revisions. Maximum PGLS differences were `7.2e-13` in
  log likelihood, `2.5e-16` in coefficients, and `2.0e-8` in covariance elements;
  the fixed-alpha multivariate comparison workload returned identical fits.
  These are workload-specific measurements, not general speedup guarantees.
- Multivariate ASR comparison now skips ancestral reconstruction and shares
  observed tree geometry. Dense ASR generates node cross-covariances on demand
  instead of storing nodes-by-observations matrices, with an explicit 256 MiB
  estimated posterior-result storage guard.

## [0.43.2] - 2026-09-03

### Added

- Added `MK-DESIGN`, which reads a directed edge/rate-class TSV and jointly fits
  arbitrary shared transition rates, with class-aware metadata and exact
  duplicate-model detection.
- Added Pagel independent and dependent models for two binary traits as nested
  four-state CTMCs with four or eight rates, partial-trait missingness,
  stochastic maps, and isolated joint-likelihood comparison groups.
- Added stationary `MV-OU-DIAG` with one attraction rate per trait, a full
  positive-definite diffusion covariance, fixed shared or per-trait alpha
  controls, complete conditional reconstruction, and covariance/model outputs.

### Changed

- Specialized Pagel's structured-rate multistart schedule from 17--21 redundant
  starts to six deterministic homogeneous/patterned starts, reducing a
  representative independent-plus-dependent fit from median 54.3 to 13.3
  seconds (4.1x across two runs). Maximum differences were `4.3e-7` in log
  likelihood and `8.2e-4` in any node-state posterior probability along
  near-flat high/low-rate directions.

## [0.43.1] - 2026-09-03

### Changed

- One-regime OUM/OUMA/OUMV/OUMVA fits now reduce to the canonical stationary OU
  implementation, removing duplicate optimization and guaranteeing identical
  parameters, likelihoods, boundary status, and posterior marginals.
- Structured Mk fitting now stops before optimization above 256 free transition
  parameters, and every discrete ASR entry point requires at least two model
  states while low-level one-state generator construction remains consistent.

### Fixed

- Excluded fitted diffusion/stationary-variance lower-bound limits from regular
  information-criterion ranking, including the legacy comparison interface;
  legacy binary ER/SYM and ARD/F81 aliases are now retained without duplicate
  IC weight.
- Made dense multivariate covariance-rank diagnostics invariant to trait units,
  validated complete all-zero measurement-error mappings before selecting the
  MV-BM fast path, and removed observation-count growth from Gaussian process
  identifiability tolerance.
- Preserved tiny positive ER transition probabilities with `expm1`, distinguished
  floating-point underflow from overflow diagnostics, and corrected ASR PDF font
  errors to name genuinely missing glyphs with predictable-text preflight.

## [0.43.0] - 2026-09-02

### Added

- Added `nwkit asrcompare`, a `rootcompare`-style batch interface that resolves
  every applicable discrete or continuous ASR model, isolates automatic-fit
  failures, records non-rankable candidates, separates flat/stationary/proper
  root likelihood conventions, and writes grouped AIC/AICc/BIC rankings with an
  optional single-page, rank-sorted table that places every candidate under an
  explicit compatible-comparison-set heading.
- Added continuous ASR for Pagel lambda/kappa/delta, separate declining EB and
  two-sided ACDC transforms, fixed/Gaussian-root OU, stationary correlated
  MV-OU, OUMA/OUMV/OUMVA regime variants, and regime-specific Brownian drift.
  Multivariate BM/OU now support per-trait missingness and known diagonal
  measurement errors.
- Added discrete COVARION, joint multi-character gamma/free Mk rate mixtures,
  and an identified Bayesian threshold/liability model with seeded MCMC,
  R-hat/ESS diagnostics, and optional latent-liability output.
- Added compatible-model AIC/AICc/BIC comparison, transformed-parameter profile
  intervals, exact joint Gaussian node samples, posterior-predictive checks, and
  missingness/measurement-error-preserving parametric bootstrap outputs.
- Expanded discrete ASR with F81 and GTR frequency models, jointly fitted
  branch-regime Mk generators, and hidden-rate models whose latent classes are
  marginalized in standard output and projected out of stochastic maps.
- Expanded continuous ASR with branch-regime Brownian rates (BMS),
  branch-regime OU optima (OUM), exponential early-burst rates, directional
  Brownian drift, and multivariate Brownian covariance inference.
  New regime, covariance, model, and NHX outputs retain parameter, likelihood,
  boundary, optimizer, and conditional-uncertainty metadata.

### Changed

- `asrcompare --models all` now records HRM without fitting it because HRM is
  non-rankable; explicitly naming HRM still runs the diagnostic fit. Shared
  input preparation is timed separately from candidate fits, and model-specific
  options are routed only to applicable consumers.
- Scalar Gaussian ASR extensions now use one compiled topology, generic affine
  branch-conditioner, shared deterministic scalar/multistart optimizers, and the
  same evolutionary model registry/process builders as regression. Across-
  character Mk mixtures cache transition matrices per category and unique
  branch length instead of exponentiating them once per character.
- Continuous ASR and phylogenetic regression now derive BM, OU, and
  exponential rate-change branches from one linear-Gaussian tree-process layer.
  Flat, fixed, and stationary root semantics and optional covariance
  normalization remain explicit, so ASR polytomies/zero edges and regression
  covariance conventions retain their existing behavior.
- `nwkit asr --state-column` accepts comma-separated traits for MV-BM, while
  scalar/discrete behavior and automatic trait-type selection remain unchanged.
- Regime models use one validated branch-ID map shared across discrete and
  continuous inference, including an explicit root regime for stationary-root
  definitions.

### Fixed

- ASR batch comparison now keeps discrete root priors in separate likelihood
  groups, preserves flat-root semantics for singular fits, uses dense joint-best
  ranks for exact IC ties, counts finite candidates for the selected criterion,
  and excludes structurally equivalent parameterizations from duplicate IC
  weights. Its TSV preserves integer count fields, and its single-page PDF
  aligns headers and values while safely shortening long diagnostics.
- Tightened ASR comparison equivalence to keep bounded binary GTR independent
  from ARD/F81 while deduplicating exact neutral and one-regime reductions;
  made IC tie clustering offset-invariant and non-transitive; left finite-
  likelihood-free fits unassigned; and included tree/trait parsing in shared
  preparation timing. Unicode-aware font selection and rendered-width fitting
  prevent missing or clipped PDF text.
- Unified MV-BM/MV-OU comparison sample sizes on distinct observed phylogenetic
  positions, retained the linear MV-BM path for explicit all-zero SE input, and
  removed repeated tree-name traversals from BM-DRIFT without changing output.
- Audit provenance and output-collision checks now include ASR rate matrices,
  regime maps, regime-parameter tables, and transition-graph files.
- Constrained COVARION hidden-class effective rates to the requested rate bounds,
  rejected boundary-degenerate information-criterion fits, and added an aggregate
  stochastic-mapping work guard. Symmetric Mk generators now reuse one stable
  eigendecomposition across branch lengths.
- Preserved DELTA's non-ultrametric diagnostic through parameter search, corrected
  MV-OU boundary warnings when a finite likelihood exists, and reduced the dense
  multivariate coordinate cap to a measured practical limit.

## [0.42.0] - 2026-09-01

### Added

- Stationary-root OU1 ancestral reconstruction for continuous traits, with
  fixed or ML-estimated attraction, optimum, and diffusion parameters; known
  measurement errors; linear-time all-node Gaussian smoothing; transparent
  optimizer/boundary metadata; and conditional TSV/NHX intervals.
- Ordered or directed transition graphs for discrete ER/SYM/ARD models, fixed
  labelled custom Q matrices, and stationary discrete root priors derived from
  the fitted or fixed generator. These structures also drive stochastic maps.

### Changed

- ASR model defaults, valid priors, and trait-mode compatibility now come from
  one registry. Existing complete-graph ER/SYM/ARD and flat-root BM defaults and
  outputs remain compatible.
- OU theta is profiled exactly and covariance fitting now searches deterministic
  grids, competing basins, and exact boundaries; strong-attraction propagation,
  constant traits, competitive-only optimizer fallbacks, and observation/position
  metadata are handled explicitly.
- Structured Mk rate fitting now uses deterministic multistart optimization and
  reports convergence and rate-boundary metadata. Fixed-Q validation uses
  scale-relative generator tolerances, and long-branch matrix-exponential
  roundoff is distinguished from material invalid probabilities.
- Stochastic mapping no longer stores every dense uniformization power and all
  endpoint distributions for high-event branches, reducing persistent memory
  while retaining seeded results in the cached low-event path.

### Fixed

- Variance-component multistart fitting now selects the best converged result,
  so a marginally lower non-converged endpoint cannot mask valid primary or
  Powell solutions on different Python/SciPy platforms.

## [0.41.0] - 2026-09-01

### Added

- Continuous ancestral reconstruction and missing-tip imputation under Brownian
  motion, with fixed or REML-estimated variance rates, optional known measurement
  SEs, and conditional mean/variance/interval TSV and NHX outputs. Gaussian tree
  passes handle root/internal polytomies, non-ultrametric trees, and exact
  zero-length constraints without fixing the inferred root value. Zero-rate and
  non-identifiable cases are reported explicitly. See `ASR.md`.
- Shared `--input-rooted auto|yes|no` interpretation and independent auxiliary-tree
  overrides. Leading `[&R]`/`[&U]` tokens and root NHX declarations distinguish
  rooted polytomies from unrooted or unknown inputs without using names or
  support values as rooting evidence. Explicit/forced interpretations survive
  Newick and node-table round-trips, copies, and topology-preserving operations.
- Rooting state/source columns in validation and declaration/override provenance
  in audit summaries. See the rooting section of `CLI_TSV_CONVENTIONS.md`.

### Changed

- ASR now defaults to `--trait-type auto`, detecting numeric versus categorical
  data from matched non-missing tip values. Use `--trait-type discrete` to retain
  categorical inference for numeric codes, or `continuous` to require numeric
  values. Detection is reported on STDERR and in model metadata; type-specific
  options are validated instead of overriding the inferred type. Existing
  discrete ER/SYM/ARD models, root priors, and stochastic mapping remain available.

### Fixed

- Continuous ASR retains centered confidence intervals at extremely small valid
  confidence levels, rejects numeric-looking infinities during automatic trait
  detection even when text categories are also present, preserves resolvable
  subnormal branches through numerical scaling, and avoids redundant local REML
  searches and transient per-edge messages while retaining the exhaustive
  likelihood bound.
- Sparse Gaussian covariance and precision factors now share a symmetric,
  no-pivot inertia check across regression, EIV, and GLMM paths. They reject
  floating-point-indefinite matrices, including zero-Schur-pivot row swaps and
  even negative inertia, instead of accepting `log(abs(det))` as an SPD result.
- Continuous ASR checks competing REML likelihood modes with a bounded global
  rate search. Large rate-independent measurement residuals no longer mask the
  optimum, and unresolvable dynamic ranges fail instead of returning a spurious
  rate at a floating-point boundary.
- ASR applies custom missing markers to the original standard-error text before
  numeric conversion, including numeric-looking markers.
- Stabilized negative-binomial hurdle derivatives at extremely small means on
  platforms with inaccurate extended-precision `log1p` tails. Sparse Gaussian
  factorization now reports singular trial matrices with the same exception as
  dense factorization, allowing EIV optimization to reject those candidates
  without hiding unrelated backend failures or adding covariance jitter.
- ASR accepts declared or explicitly forced root polytomies and uses log-space
  likelihood, outside, and sampling messages to prevent underflow at high-degree
  nodes, including zero-length branches. Binary-only analyses retain their
  existing restrictions.
- Rooted RF distance, root comparisons in `diff`, and same-root validation handle
  all root-child clades without assuming a binary root. Tree-stream readers preserve
  per-tree NEXUS rooting tokens for files, inline input, and standard input.

## [0.40.9] - 2026-08-31

### Fixed

- Corrected documentation for contrast unmatched-row defaults, scalar
  covariance and factor-loading sidecars, categorical predictor inputs, and
  the exact-predictor example in the low-level regression workflow.
- Updated Wiki ASR model values, midpoint rooting and Newick output examples,
  and the corresponding tree figures. Clarified node-age medians, MAD
  diagnostics, recoverable output installation, and the audit boundary for
  argument-parsing failures. These are documentation corrections; analysis
  behavior is unchanged.

## [0.40.8] - 2026-08-31

### Fixed

- Profile feasible zero-variance boundaries explicitly in conditional EIV fits,
  then calculate coefficient information over the remaining free parameters.
  This avoids vanishing log-variance gradients and replaces the globally tighter
  stopping rules from 0.40.7, which caused line-search failures in sparse EIV
  models on Linux. Boundary likelihood and coefficient covariance are checked
  against independent calculations.

## [0.40.7] - 2026-08-31

### Fixed

- Improved conditional EIV gradient accuracy and convergence near a zero
  variance component. Equivalent dense and structured covariance fits now
  agree with an independently profiled likelihood reference, including the
  Windows case exposed by the 0.40.6 validation run.

## [0.40.6] - 2026-08-31

### Fixed

- Reject oversized dense Gaussian searches before allocating trial covariances
  instead of silently reporting lambda=0 when nonzero candidates exceed the
  resource limit. Explicit dense opt-in still explores the complete model.
- Stabilized Gaussian, latent-predictor, and conditional EIV calculations under
  response/predictor offsets, using residual and sampling scales for Gaussian
  variance bounds and reporting exact fits as variance-boundary cases.
- Restored ASR's default equal root prior, preserved numeric internal-node names
  and missing support through the common Newick writer, and made stochastic maps
  invariant to inverse rate/time scaling. Impossible state bridges now fail
  explicitly instead of returning zero transitions.
- Protected drawing inputs and paired image/report outputs against hard-link,
  symbolic-link, and case aliases. Drawing, root comparison, regression, and
  intersection now share recoverable file installation with failure rollback,
  permission preservation, and retained backups when recovery itself fails.
- Removed hurdle-likelihood overflow warnings with stable zero-truncation
  derivatives, and made categorical sampling factors explicitly use sparse
  matrices across SciPy's sparse-array migration.

### Changed

- Moved shared model metadata out of numerical imports, keeping CLI help/version
  startup lightweight. Scalar searches retain at most two full fits, and ordinary
  automatic lambda fitting reuses one validated Brownian covariance.
- Split the drawing renderer into typed setup, rendering, quality, and output
  stages while preserving deterministic SVG/report output.
- Added real parser-to-handler smoke coverage for every subcommand and numerical,
  filesystem-failure, and cache-lifetime regression tests.
- Made `quick` use incremental mypy and skip explicitly marked slow tests, with
  pytest target/option forwarding. Full checks and source CI retain all tests.
- Replaced the average-complexity gate with per-function ceilings and a checked
  baseline updater. Added a reproducible checkout-comparison benchmark runner and
  a dedicated development guide.
- Scoped CI to changed paths while retaining full platform/version coverage for
  dependency changes, weekly/manual runs and release versions; cached the verified
  ETE Windows wheel and validated documentation-only distributions without the
  numerical runtime dependencies.

## [0.40.5] - 2026-08-29

### Changed

- Updated the pinned development tools to diff-cover 10.5.1, Hypothesis
  6.165.10, mypy 2.3.1, and Ruff 0.16.4.

## [0.40.4] - 2026-08-28

### Fixed

- Made MV rooting treat the two displayed root branches of a two-tip tree as
  one physical edge. The root is now placed at that edge's midpoint without
  shortening the tip-to-tip distance, including in `rootcompare` evaluations.
- Counted a direct one-tip tree's branch length in de novo consensus length
  aggregation, making one-tip `mean` and `median` consensus output idempotent.
- Clamped the RF maximum reported by `shuffle` to zero for a one-tip tree, and
  skipped RF calculation for whitespace-only tip labels as well as missing
  labels.
- Treated whitespace-only tip labels as empty wherever unique named tips are
  required. `intersection` and `subtree` now use the same validation as other
  tip-identity-dependent commands.
- Made singleton-node removal also promote one-tip roots, preserving the tip's
  metadata and the complete finite root-to-tip branch length. Consequently,
  `intersection`, `prune`, `sample`, `skim`, de novo `consensus`, `collapse`,
  and `sanitize` now write a direct leaf such as `A:4;` instead of `(A:4);`.
- Collapsed singleton nodes after `constrain --collapse` removes duplicate gene
  tips, so that gene collapsing cannot leave unary internal nodes.
- Normalized singleton root wrappers before midpoint, outgroup, MAD, MV, and
  taxonomy rooting, and before validating a `root --method transfer` source.
  This prevents rerooting from turning a wrapped root into an empty artificial
  tip while preserving pairwise distances and the root stem length.

## [0.40.3] - 2026-08-28

### Fixed

- Kept the source-distribution mode assertion POSIX-only so the reproducibility
  regression test also passes on Windows, where `chmod(0644)` is not represented
  as POSIX permission bits.

## [0.40.2] - 2026-08-28

### Changed

- Updated Ruff to 0.16.2, GitHub Actions checkout to 7.0.1, and setup-python
  to 7.0.0 after validating the selected Dependabot updates against the
  current codebase.

### Fixed

- Normalized source-distribution archive metadata and added a byte-for-byte
  comparison of two independent sdist builds to the release gate.

## [0.40.1] - 2026-08-26

### Changed

- Reduced the README to installation and subcommand navigation, linked
  `rootcompare` to its Wiki guide, and moved non-duplicated workflow details to
  the corresponding Wiki pages.

## [0.40.0] - 2026-08-25

### Added

- Added `rootcompare`, which runs applicable rooting methods by default, writes
  every best position (including ties and automatic-method failures) to TSV,
  and reuses the unrooted `draw` renderer to mark the selected branches in PDF.
  Taxonomy sources are evaluated independently and are enabled automatically
  when species names can be parsed or NCBI taxids are supplied. Physically
  identical endpoint ties are merged while their equivalent split IDs remain
  available in TSV, reference root-edge ratios are retained when usable, large
  trees automatically use equal-angle layout with density-aware labels and
  canvas sizing, and the output files are staged before replacement.

### Fixed

- Midpoint rooting now places the root at the exact tree-diameter midpoint,
  including midpoints that coincide with a branch endpoint.
- Avoided retaining per-edge taxon sets during ordinary MAD and MV rooting,
  restoring linear-memory behavior when tie details are not requested.

## [0.39.0] - 2026-08-22

### Added

- Added `root --method reconciliation` to select the minimum-cost gene-tree
  root over all physical edges using weighted LCA-reconciliation duplication
  and implied-loss counts, without requiring Notung.

### Fixed

- Prevented reconciliation rooting from creating an unnamed tip when the gene
  tree has a singleton root, and made large finite total scores printable
  without floating-point overflow.
- Made LCA duplication/loss scoring safe for one-pass child iterators and
  replaced quadratic reroot-annotation split construction with compact
  bitmask indexing. Reconciliation rooting now avoids a redundant analysis-tree
  copy and per-edge rational-number allocation, and skips split indexing when
  branch annotations or missing lengths do not require it.

## [0.38.0] - 2026-08-18

### Changed

- Reorganized `nwkit regress` help around its three input workflows and the
  response, predictor, reconciled-model, inference, and diagnostic roles. The
  command now selects a workflow only from primary input paths and reports
  mixed or incomplete inputs in that workflow's terms.
- Replaced ambiguous regression options with role-specific names, including
  `--response-contrasts`, `--reconciled-model`, `--predictor-reference`,
  response-prefixed replicate and audit options, and the `event|contrast`
  event-weighting choices. Removed the replaced spellings and hidden
  underscore aliases from `regress`.
- Renamed the earlier reconciled cluster-robust estimator from `legacy` to
  `cluster-hc1` in the CLI, Python API, and output metadata.

### Fixed

- Rejected every explicitly supplied precomputed-mode option that requires
  original tip observations or trees instead of silently ignoring factor
  coding, categorical-replicate, or coefficient-regularization settings.

## [0.37.0] - 2026-08-18

### Changed

- Renamed the phylogenetic regression command from `pgls` to `regress`
  without a compatibility alias, reflecting that it fits Gaussian PGLS as
  well as non-Gaussian phylogenetic GLMMs.
- Renamed the command-facing implementation modules and end-to-end output
  bundle terminology. The primary bundle output now ends in
  `.regression.tsv`, and its transaction lock ends in
  `.regression-bundle.lock`.

## [0.36.5] - 2026-08-15

### Changed

- Rejected SVG document type declarations before XML parsing instead of
  stripping them with an unsafe backtracking expression.
- Corrected the cyclomatic-complexity ratchet to record non-increasable legacy
  renderer ceilings while retaining the strict budget for all other blocks.

### Fixed

- Removed an SVG validation denial-of-service path caused by exponential
  regular-expression backtracking on malformed document type declarations.
- Restored clean formatting and the complete quality and distribution gates.

## [0.36.4] - 2026-08-15

### Changed

- Made sparse reconciled errors-in-variables PGLS use exact, bounded-memory
  precision diagonals at every dataset size, removing a hidden stochastic
  objective change above 512 observations while retaining practical scaling.
- Cached repeated grouped marginal-variance calculations outside optimization
  and used deterministic small posterior factorizations for reproducible
  cross-platform inference.

### Fixed

- Fixed exact posterior-variance diagnostics for sparse factor-loading models
  and strengthened threshold, dense-equivalence, and cache-reuse regression
  coverage.
- Fixed drawing type annotations and made image tests robust to legitimate
  font-rendering differences and unavailable optional Cairo support.

## [0.36.3] - 2026-08-15

### Fixed

- Allowed one shared biological-replicate table to contain both replicated
  traits and traits with exactly one observation per tip. The latter now keep
  ordinary exact-tip semantics instead of failing pooled residual-variance
  estimation.

## [0.36.2] - 2026-08-14

### Changed

- Added versioned variants of the NWKIT logo and updated the README to use the
  logo describing phylogenetic tree processing, visualization, and analysis.

## [0.36.1] - 2026-08-14

### Added

- Added rectangular, slanted, cladogram, circular/fan, radial, unrooted,
  spiral, and fractal tree layouts, with optional tidy subtree packing,
  label-aware spacing, automatic display-only clade collapsing, annotation
  tracks, branch-property styling, scale/depth guides, collision auditing, and
  reproducible layout reports.
- Added common readers for PAML treefile headers, MCMCtree `FigTree.tre` and
  annotated main-output trees, posterior node-age conversion to dated NHX, and
  fixed- or varying-topology DensiTree overlays and empirical path envelopes.

### Changed

- Updated the README, package metadata, and CLI description to present NWKIT as
  a toolkit for phylogenetic tree processing, visualization, and comparative
  analysis rather than only Newick tree processing.

### Fixed

- Fixed batch-adjusted response replicates in conventional PGLS, rejected
  duplicated raw TSV headers, serialized overlapping explicit output sets, and
  retained sparse factor-loading and posterior-precision representations
  throughout reconciled errors-in-variables PGLS.
- Made equal-event Gaussian pseudo-likelihood invariant to uneven identical
  paralog copies, including shared predictor uncertainty; separated and
  whitened lineage-slope variance components by predictor source; propagated
  predictor-dependent covariance into lineage intervals; tightened sampling
  covariance and grouped-uncertainty validation; and bounded categorical
  covariance audits to marginal sparse products for large datasets.

## [0.36.0] - 2026-08-12

### Added

- Added `reconcile` and `contrast` commands for auditable reconciled
  speciation contrasts, stable clade identifiers, explicit sampling coverage,
  GeneRax transfer metadata, and multi-family lineage clustering.
- Added `pgls` for regression on reconciled phylogenetic contrasts, with equal
  species-event weighting and species-event-clustered uncertainty so additional
  paralogs cannot inflate the effective sample size.
- Added opt-in preservation of custom NHX properties during pruning, dropping,
  and sanitization, including lineage-boundary markers for collapsed
  duplication and transfer events.
- Added biological/technical replicate handling, batch adjustment, known
  standard errors, and exact propagation of tip-mean uncertainty through PIC
  transforms and conventional PGLS.
- Added REML/ML reconciled-contrast models with identifiable species-event
  random effects, partially pooled lineage-specific slopes, conditional modes,
  boundary diagnostics, and variance-component-refitted bootstrap inference.
- Added an end-to-end raw-input PGLS mode with optional separate
  annotation-bearing and dated gene trees, transactional inspectable output
  bundles, and in-memory stage reuse.
- Added conventional tip-level PGLS with an intercept, ML/REML fitting, Wald or
  parameter-refitted bootstrap inference, sampling covariance, and per-tip
  estimation audits.
- Added one shared evolutionary-model layer for Brownian, Pagel lambda,
  fixed-root OU, Pagel kappa and delta, early-burst/ACDC, independent, and
  named custom covariance models.
- Added fixed or estimated generic shape parameters to conventional PGLS,
  including parameter-refitted bootstrap inference and generic model metadata.
- Added conventional ML evolutionary-model comparison with log likelihood,
  AIC, AICc, BIC, both AIC and AICc weights, parameter counts, convergence,
  and boundary diagnostics.
- Added model-aware transformed-tree contrasts and independently selectable
  gene-expression and species-trait models in end-to-end reconciled PGLS.
- Added automatic reconciled-PGLS shape-parameter estimation: response-specific
  gene parameters maximize the reconciled likelihood, predictor-specific
  parameters use species-trait marginal ML, and parametric bootstrap refits
  automatically estimated gene parameters from simulated tip values.
- Added a mathematical guide to reconciled speciation contrasts, including the
  reconciliation criterion, PIC recursion, covariance propagation, repeated-
  paralog weighting, and a hand-calculated minimal example.
- Added biological/technical replicates, batch adjustment, and known standard
  errors for PGLS predictors as well as responses. Conventional and reconciled
  PGLS now condition on a phylogenetic latent predictor and propagate its
  posterior covariance through the regression instead of treating noisy
  species means as exact.
- Added typed categorical and ordered predictors and responses, including
  replicate-aware factor uncertainty and shared species effects that prevent
  paralog pseudoreplication in reconciled tip-level PGLMMs.
- Added Poisson, negative-binomial, zero-inflated, hurdle, Gamma, lognormal,
  beta, beta-binomial, and censored-Gaussian phylogenetic likelihoods, with
  offsets/trials/censor bounds, likelihood-level biological replicates,
  coefficient regularization, likelihood/profile inference, and
  family-specific parametric bootstrap.
- Added equally weighted gene-tree/reconciliation ensembles with Rubin
  within/between-tree coefficient uncertainty and explicit support metadata.
- Added ML/REML multivariate Gaussian PGLS for conventional and reconciled
  tip-level models, full response covariance components, and observed-data
  likelihoods for partially missing response vectors.
- Added lineage-slope intervals and reliability, likelihood-ratio/bootstrap
  tests for heterogeneous or jointly nonzero lineage effects, lineage
  leave-one-out refits, and Mk stochastic-map trait-origin sensitivity
  diagnostics for categorical predictors.

### Changed

- Made complete daughter-clade sampling the safe default for reconciled
  speciation contrasts while retaining an explicit partial-coverage sensitivity
  mode, and use child-order-independent clade IDs for cross-file joins.
- Made the hierarchical Gaussian REML model the PGLS default, with the earlier
  cluster-HC1 estimator retained as an explicit sensitivity model.
- Require non-empty gene-family IDs and complete replicate covariance inputs,
  and record replicate, covariance, random-effect, planned-path, and raw-tree
  provenance in the audit trail.
- Made PGLS a strict three-mode command: conventional tip-level data,
  end-to-end reconciled raw input, or precomputed reconciled contrasts.
- Retained `reconcile` and `contrast` as inspectable low-level commands while
  allowing the raw-input PGLS command to run the complete workflow.
- Replaced model-specific conventional PGLS correlation options with
  `--evolution-model` and `--evolution-parameter` without compatibility aliases.
- Record the exact evolutionary model, parameter, and branch-length mode in
  contrast tables and both model choices in all reconciled PGLS results;
  precomputed mode now requires and validates this metadata and one predictor
  tree ID instead of silently accepting mixed transforms.

### Fixed

- Parse and validate GeneRax `S`, `D`, and `H=Y@source@destination`
  annotations, preserving transfer placement instead of silently replacing it
  with descendant-species LCA.
- Reject non-finite contrasts, invalid reconciliation joins, incomplete or
  non-positive-semidefinite sampling covariance, confounded replicate designs,
  and non-identifiable requested random effects.
- Keep technical replicates out of biological sample-size counts and reject
  technical observations spanning batches.
- Stage and commit complete output bundles under a per-prefix lock, restoring
  pre-existing outputs after a failed commit instead of leaving mixed results.
- Retain unexpected numerical warnings while suppressing only the known SciPy
  finite-difference warning from non-finite variance-component trial points.
- Validate custom covariance names, dimensions, numeric values, symmetry, and
  positive definiteness before fitting, and prevent any PGLS output from
  replacing that input.
- Reject non-ultrametric trees for delta and contrast-based OU transforms,
  invalid fixed parameter domains, and
  information-criterion calculations with insufficient sample size.
- Search multiple deterministic parameter basins before local refinement when
  estimating conventional PGLS evolutionary parameters, and reject raw-only
  options in conventional mode even when their explicitly supplied value equals
  the reconciled default.
- Reject ambiguous replicate-column roles, colliding or incomplete gene-tip
  species mappings, mixed precomputed transform metadata, and output/input path
  aliasing before analysis begins.

## [0.35.2] - 2026-08-10

### Added

- Added one local/CI validation entry point with quick, full, distribution,
  and release modes, plus an exact development-tool constraints file.
- Added Hypothesis checks for FASTA preservation, chunked Newick parsing, and
  portable filenames, and an 80% changed-line coverage gate for pull requests.
- Added grouped monthly Dependabot updates for Python and GitHub Actions.

### Changed

- Enabled Ruff import and bugbear rules and type-checked function bodies across
  the package, with full annotation enforcement starting in the FASTA and CLI
  convention modules.
- Removed every grade-F cyclomatic-complexity block by splitting MAD rooting,
  rendering, annotation, validation, and property transfer into focused helpers;
  the maintainability gate now prevents grade-F regressions.
- Split pure image metadata, license, search, and media-type logic from the image
  orchestration module while preserving its public imports.
- Deduplicated CI work, added cancellation and job timeouts, and made local,
  test, build, and release validation use the same constrained commands.

### Fixed

- Explicitly dispatch the release workflow after an automated tag is created,
  because tags pushed with the GitHub Actions token do not emit another
  workflow-triggering push event.
- Removed process-global input-format state from tree serialization so one read
  cannot change the inferred output format of another tree.
- Expanded ignored generated artifacts and made distribution checks reject
  stale modules while verifying reproducible wheel contents.

## [0.35.0] - 2026-08-09

### Added

- Added branch-coverage, whole-package type, dependency-vulnerability,
  static-security, and maintainability-baseline checks to CI.
- Added current-Python test coverage on macOS and Windows alongside the full
  Python 3.10-3.14 Linux matrix.

### Changed

- Hardened SVG parsing with `defusedxml` and documented the native Cairo setup
  required by optional CairoSVG processing on common platforms.
- Made release wheels reproducible by deriving archive timestamps from the
  release commit and comparing direct and source-distribution-built wheels.

### Fixed

- Replaced recursive ETE deep copies with a property-preserving iterative tree
  copy, allowing rooting, root transfer, and shuffling to handle deeply
  unbalanced valid trees beyond Python's recursion limit.
- Converted missing native Cairo-library failures into actionable NWKIT errors
  instead of exposing an import-time `OSError`.

## [0.34.4] - 2026-08-09

### Changed

- Reorganized the largest root, image, and utility test modules by concern and
  centralized shared test factories and fakes.
- Reduced the full test-suite runtime by replacing unnecessary taxonomy-cache
  validation, subprocess startup, file-lock polling, and process-pool startup
  with focused deterministic test doubles.
- Added strict pytest marker configuration and slow-test duration reporting,
  while limiting clean-source-distribution reruns to artifact-focused CLI and
  documented-example smoke tests.

## [0.34.3] - 2026-08-09

### Changed

- Reduced large-tree runtime and memory use in annotation aggregation, ASR,
  property transfer and composition, tree-collection processing, path
  distances, taxonomy constraint construction, automatic parsing, and MAD
  rooting.
- Deferred optional table and HTTP imports, streamed consensus and clade
  frequency inputs in one pass, and avoided process-pool startup for small
  collections.

### Fixed

- Preserved stable path distances and exact MAD root positions when float
  acceleration would lose significance, while retaining fast paths for
  well-conditioned inputs.
- Preserved large-integer annotation sums, skipped unused numeric validation
  on single-tip trees, and retained the former nonredundant taxonomy-helper
  topology.

## [0.34.2] - 2026-08-06

### Changed

- Restricted automated release tags, GitHub Releases, and downstream Bioconda
  updates to major and minor versions whose patch component is zero.
- Made release tagging wait for the full test workflow and use its exact tested
  commit.

## [0.34.1] - 2026-07-31

### Added

- `consensus --comparison rooted|unrooted` makes clade-versus-split semantics
  explicit and supports root-position-invariant unrooted consensus trees.
- Release validation now tests the source distribution and installed wheel,
  including CLI round trips and embedded tip-image rendering.

### Changed

- MAD rooting now uses an independently implemented tree-DP algorithm that
  preserves the established result while reducing large-tree runtime from
  cubic behavior to approximately quadratic scaling.
- Ranked and maximum-PD sampling use exact internal arithmetic so very small
  gains remain distinguishable beneath extremely long shared branches.
- Pillow is a core dependency for safe raster validation; CairoSVG remains an
  optional dependency for SVG rasterization.
- Source distributions include the test suite, while generated caches and the
  removed legacy MAD implementation are excluded from release artifacts.

### Fixed

- Consensus and clade-frequency calculations now handle extreme finite weights
  and branch lengths without overflowing, preserve arbitrary root positions,
  and reject unrooted input where rooted clade frequencies are required.
- Midpoint, minimum-variance, MAD, outgroup, and transferred rooting preserve
  root stems, annotations, missing lengths, and finite scale across extreme
  values; duplicate tip labels are rejected before split-keyed restoration.
- Tree comparison treats the two halves of a bifurcating root as one physical
  edge and reports length, annotation, rooting, and exit-status differences
  consistently; branch, path, and delta metrics remain stable at the finite
  floating-point limits.
- ASR preserves custom ambiguous-state separators, emits collision-free state
  identifiers, and rejects failed or non-finite optimizer results.
- Unrooted monophyly reports use ETE's actual foreign leaves; validation,
  rescaling, table conversion, sanitization, and composition now preserve
  finite, parseable, and format-compatible output at boundary values.
- Newick collection parsing recognizes single- and double-quoted labels,
  escaped quotes, nested comments, and semicolons inside labels or comments;
  failed serialization restores the caller's tree unchanged.
- Root-edge property transfer preserves tiny target ratios, distributes huge
  representable half-edges without overflowing their physical total, and
  rejects only derived values that cannot be represented finitely.
- Phylogenetic-diversity sampling rejects negative lengths and stops before
  writing either output when a gain, total, or pruned edge would overflow.
- Intersection writes are transactional and descriptor-backed, reject special
  output files and aliases, retain output modes where supported, and roll back
  partial multi-file commits.
- Image candidate normalization, license classification, attribution, filename
  generation, cache refreshes, media-type detection, SVG/CSS sanitization, and
  raster processing now handle malformed, adversarial, and concurrent inputs
  deterministically.
- TimeTree and taxonomy downloads stream bounded responses, validate encodings
  and content lengths, and close resources on every success and failure path.
- Draw rejects impractical tip-image sizes and always releases Matplotlib
  figures, including when rendering or output fails.

### Security

- Provider media requests enforce HTTPS host allowlists, DNS/IP checks,
  redirect limits, cross-origin header stripping, response-size limits, and
  media-appropriate `Accept` headers to reduce SSRF and content-confusion risk.
- Provenance and cache locking now resist symlink, inode-replacement, FIFO,
  path-collision, oversized-input, and stale-owner races; Windows process
  liveness checks no longer use the terminating `os.kill(pid, 0)` behavior.
- ETE taxonomy redirects remain on the expected NCBI HTTPS host, traversal
  caches use a restricted unpickler, and taxonomy archives are bounded and
  checksum-verified before atomic installation.
- Direct wheel builds remove stale deleted modules from prior `build/` caches,
  and CI inspects wheel and source archives to prevent legacy code or notices
  from re-entering release artifacts.
- Requests and urllib3 minimum versions exclude known-vulnerable legacy
  releases.

## [0.34.0] - 2026-07-23

### Added

- `draw --tip-image-manifest` renders images and silhouettes from an `image`
  manifest in an aligned tip column, with configurable size and padding,
  offline path resolution, unmatched-tip policy, and image-asset provenance.
- `draw` supports configurable figure geometry, typography, branch colors,
  aligned or branch-end tip labels, root markers, categorical tip badges,
  filtered node-probability pies, property labels, legends, and transparent
  output.

### Changed

- PhyloPic selection prefers the exact taxon's curated `primaryImage`, then
  ranks same-rank fallbacks by license openness, vector availability, drawable
  aspect ratio, and resolution before considering genus or family fallbacks.
- Image manifests record `is_primary`, `is_vector`, and `selection_reason` so
  representative-image choices are auditable.

## [0.33.0] - 2026-07-22

### Added

- Taxonomy caches now support configurable freshness checks through
  `--taxonomy-cache-max-age-days` and explicit refreshes through
  `--refresh-taxonomy-cache`.

### Changed

- `image` now validates downloaded media, avoids filename collisions, bounds
  and refreshes query caches, indexes NCBI image metadata in SQLite, and
  records complete attribution for reused local files.
- Consensus and clade-frequency collection stream tree files, ASR stochastic
  maps aggregate simulations incrementally, and descendant-taxon caches use
  compact representations for better behavior on large or unbalanced trees.
- Provenance records include composition-manifest dependencies and every CLI
  role associated with a physical input or output file.

### Fixed

- ETE4 taxonomy downloads and database builds are checksum-verified, bounded,
  atomic, integrity-checked, and isolated from the caller's working directory.
- Multi-output commands reject paths that resolve to the same file instead of
  silently overwriting an earlier output.
- MCMCtree calibration values and TimeTree responses reject non-numeric,
  non-finite, inverted, or out-of-range values.
- OpenTree and TimeTree requests validate response shapes and sizes, retry
  transient failures, and preserve configured taxonomy-source fallbacks.
- Cache and audit locks now tolerate incomplete lock metadata, verify ownership
  before release, and serialize concurrent JSONL audit appends.
- Audit stderr capture is bounded while retaining warning records.

## [0.32.0] - 2026-07-21

### Added

- `dist` now calculates RF, normalized RF, weighted RF, branch-score,
  topological path, and branch-length path distances. `--metric all` is the
  default, and `--comparison rooted|unrooted` controls clade- or split-based
  metrics.

### Changed

- `dist` uses repeatable or comma-separated `--metric` values and writes one
  metric per row in a stable long-form TSV. The former `-d/--dist` spelling
  remains accepted with a deprecation warning; `-d/--dist RF` retains its
  historical two-column output for pipeline compatibility.

## [0.31.0] - 2026-07-21

### Added

- A documented shared contract for CLI spelling, standard input, tip-keyed TSV
  validation, missing values, unmatched rows, branch IDs, node classes, taxon
  sets, and empty-result headers.

### Changed

- Canonical multiword long options now use kebab-case throughout. Historical
  snake_case and other replaced spellings remain compatibility aliases and
  emit a warning naming the canonical replacement when used.
- Tip-keyed tables used by annotation, ASR, drawing, monophyly checks, and
  sampling now share `leaf_name`, duplicate, missing-value, and unmatched-row
  handling through `--missing-values` and `--unmatched`.
- Node reports now use 0-based level-order `branch_id` values, `node_class`, and
  the `*_taxa` / `num_*_taxa` vocabulary. ASR uses `leaf` rather than `tip`,
  including for canonical `--target` values.
- Image-specific mappings are named `--species-name-tsv`; image output paths
  are `--manifest-out` and `--attribution-out`; sample tables use `--report`;
  and skim group tables use `--group-table-prefix`.
- Auxiliary outputs require file paths, and at most one input may read from
  standard input in a command.

### Fixed

- `image` now honors `--species-parser` and `--species-map-tsv`.
- `info` and `printlabel` now honor `--outfile`; non-Newick commands no longer
  advertise an unused `--outformat`.
- `table2nwk` preserves node names such as `NA`, `NaN`, and `null`.
- Empty TSV results retain stable headers.

## [0.30.0] - 2026-07-17

### Added

- `transfer` and `compose` now accept repeatable
  `--root-edge-policy TARGET_PROPERTY=POLICY` options for deterministic
  bifurcating-root ambiguity handling. Available policies are `auto`, `skip`,
  `equal-only`, `matching-side`, `mean`, `min`, `max`, and `edge-total`.
  Composition manifests support both top-level policy mappings and per-property
  overrides.
- Transfer reports now include the selected root-edge policy, resolution,
  target/source candidate counts, and a deterministic JSON record of every
  source candidate value.

### Changed

- Conflicting support, names, and NHX values on the two halves of a source root
  edge now follow the half with matching projected descendant taxa by default.
  Unique and equal values retain their edge-wide behavior. Numeric reducers and
  conservative rejection remain explicitly selectable.
- Ambiguous root-edge branch lengths now use the source edge total while
  retaining the target root-position ratio. If the target edge total is zero,
  the length is divided equally. An explicit `matching-side` policy can instead
  retain source-side lengths.

### Fixed

- Root transfer and the root alignment used by `compose` and `transfer` now
  preserve internal-node support, names, and NHX properties on their canonical
  unrooted branch splits instead of leaving them attached to nodes whose
  descendant taxa change during rerooting.
- `compose` annotation and value sources no longer change the target rooting
  when `--root-source` is absent.
- Failed root transfers no longer leave the target tree partially rerooted.
- All `root` methods now preserve internal support, names, and NHX properties
  on canonical branch splits, preserve root and tip metadata, and leave their
  input tree unchanged. `root` output also retains custom NHX properties.
- Collapsing a singleton root no longer loses names or custom properties.
- `validate --require-same-rooting yes` now compares the actual root
  bipartition for trees with identical leaf sets, rather than only comparing
  rooted/unrooted status.
- When branch lengths are transferred from a differently rooted tree, the
  source now supplies the total length of the aligned root edge while the
  target/root source retains its root-position ratio. This avoids replacing an
  intentional root position with the rerooting library's temporary 1:1 split.
- Split-based length transfer now recognizes the leaf and internal children of
  a root placed on a pendant edge as two halves of one physical edge. This
  prevents half-edge lengths from being lost when target and source rootings
  differ.
- `diff --comparison unrooted` now counts each canonical root edge once and
  selects terminal/internal splits independently of the displayed root, so a
  pure reroot no longer appears as an unrooted topology difference.
- Split-based transfer now treats equal support, names, and NHX values on the
  two children of a bifurcating root as one root-edge value.

## [0.29.0] - 2026-07-17

### Added

- Rooted-clade or root-independent canonical-split matching for `transfer` and
  `compose`, selected with `--match-basis` and recorded in TSV reports.

### Changed

- Partial-taxon correspondences are now reported as projected rather than
  exact matches. Projected support and branch-length transfer is blocked by
  default and requires `--allow-projected-values yes`; strict policy rejects
  all projected matches.
- `intersection` now uses a built-in FASTA reader and writer that preserves
  retained records verbatim; non-FASTA sequence formats are no longer accepted,
  and Biopython is no longer a runtime dependency.

## [0.28.0] - 2026-07-17

### Added

- `compose` for assembling a topology, root, node names, support values, branch
  lengths, and arbitrary NHX properties from compatible source trees, with an
  optional per-clade provenance report and JSON manifest.
- `diff` for rooted-clade or unrooted-split comparisons that report leaf-set,
  root, topology, value, and arbitrary-property differences as TSV.
- `annotate` for joining tip metadata to trees and aggregating categorical or
  numeric values onto internal nodes.
- A shared `--audit` option that appends command arguments, input and output
  hashes, detected input semantics, random seeds, warnings, and runtime status
  as JSON Lines.
- Auditable clade mapping across partially overlapping tip sets through
  `--taxon-mode intersection` for `transfer`, `compose`, `diff`, and transferred
  roots.
- Arbitrary NHX-property transfer and renaming with `--property` and
  `--property-map`, plus strict or compatible-only transfer policies and TSV
  reports.

### Changed

- Root alignment used internally for annotation and branch-value mapping now
  preserves source branch lengths instead of redistributing an already matching
  root edge.
- Named-tree parsing preserves support values explicitly stored as NHX
  properties, allowing names and support to coexist in composed output.

## [0.27.0] - 2026-07-15

### Added

- A reproducible `--seed` option for the `shuffle` and `skim` commands.
- Wheel-content, installed-wheel smoke, lint, and current-Python checks in CI.
- A tag-driven GitHub Release workflow that validates the tag against the package version.
- Standard `nwkit` and `python -m nwkit` entry points with `--version` support.

### Changed

- The minimum supported Python version is now 3.10; CI covers Python 3.10 through 3.14.
- Packaging metadata and command entry points are declared in `pyproject.toml`.
- Runtime modules use explicit imports instead of wildcard imports from `nwkit.util`.
- TimeTree requests and ETE documentation links use HTTPS.

### Fixed

- Test and legacy script packages are no longer included in wheels.
- Tests no longer silently skip when untracked legacy fixture data is absent.
- `mark` output format selection no longer depends on process-wide `sys.argv` state.
- The image-provider User-Agent now follows the package version.

[Unreleased]: https://github.com/kfuku52/nwkit/compare/v0.35.0...HEAD
[0.35.0]: https://github.com/kfuku52/nwkit/compare/8d1250764cc5dfc6620655bf2fa3082d6acb59d9...v0.35.0
[0.34.4]: https://github.com/kfuku52/nwkit/compare/557c461e0062631b13b97f9cc4ad66396e6363c1...8d1250764cc5dfc6620655bf2fa3082d6acb59d9
[0.34.3]: https://github.com/kfuku52/nwkit/compare/d44ba92b697039ad83759c62070e45bfd5de1367...557c461e0062631b13b97f9cc4ad66396e6363c1
[0.34.2]: https://github.com/kfuku52/nwkit/compare/c737e58c10cf67933b1ad0d8c0e231bbdc4b5ed9...d44ba92b697039ad83759c62070e45bfd5de1367
[0.34.1]: https://github.com/kfuku52/nwkit/compare/5f7e41f1342216726cb3595f80861cec9020ac18...c737e58c10cf67933b1ad0d8c0e231bbdc4b5ed9
[0.34.0]: https://github.com/kfuku52/nwkit/compare/846a53825e6536c61aee80547ad0d4befa0501a5...5f7e41f1342216726cb3595f80861cec9020ac18
[0.33.0]: https://github.com/kfuku52/nwkit/compare/9b43aef933bda115fbb844e8f824d819f0408c2c...846a53825e6536c61aee80547ad0d4befa0501a5
[0.32.0]: https://github.com/kfuku52/nwkit/compare/bb0af9f322948f608dd566a12cf97be5dfc150dc...9b43aef933bda115fbb844e8f824d819f0408c2c
[0.31.0]: https://github.com/kfuku52/nwkit/compare/ffa752a904f1f2ca2c0310fff45aa8943bea6fa2...bb0af9f322948f608dd566a12cf97be5dfc150dc
[0.30.0]: https://github.com/kfuku52/nwkit/compare/1bcd1ca7be22f8f9a54bd60031bc8f47b0f35743...ffa752a904f1f2ca2c0310fff45aa8943bea6fa2
[0.29.0]: https://github.com/kfuku52/nwkit/compare/9d7353df9c4328c68c51a896c1ffa60b41339338...1bcd1ca7be22f8f9a54bd60031bc8f47b0f35743
[0.28.0]: https://github.com/kfuku52/nwkit/compare/v0.27.0...9d7353df9c4328c68c51a896c1ffa60b41339338
[0.27.0]: https://github.com/kfuku52/nwkit/compare/v0.21.1...v0.27.0

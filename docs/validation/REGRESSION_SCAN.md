# Ten-clade regression scan validation

This study compares a two-sided common-effect Brownian PGLS test with the
two global tests in [`regress-scan`](../guides/REGRESSION_SCAN.md).
It asks how often each rejects when none, some or all of ten foreground
clades receive fixed increments. It also measures signed localization and
the effect of finite Monte Carlo resolution. Results concern the synthetic
settings below. They give no general guarantee of calibration or power.

**Historical protocol.** Every result on this page used both signs and
all sizes from 1 through 10. The historical scan defaults were a minimum
of 1 and 999 draws. The current scan defaults are 2 and 9,999 draws.
Even the 9,999-draw runs here included size 1. The study did not evaluate
the optional analytic partial-conjunction test.

## Design

[`tools/validate_regression_scan.py`](../../tools/validate_regression_scan.py)
constructs a 40-tip bifurcating tree. It recursively splits ten quartets as
evenly as possible, with 0.5-unit joining edges. Each quartet consists of a
pair of cherries with unit stems and terminal lengths of 0.5. There are
20 positive tips in ten maximal pure subtrees.

- For `parametric-bootstrap`, the first cherry of each quartet is positive
  throughout. The foreground clades are disjoint pairs with matched sisters.
- For `conditional-ctmc`, the outer labels come from `ConditionalBinaryNull`
  conditional on 20 positive tips and ten clades. The same two counts are
  used for independent inner draws. Realized clade sizes, branch lengths
  and locations can differ from the fixed design. Comparisons of methods
  **within** a run are paired. Comparing the two runs also changes the
  foreground geometry.

Each outer trial has one independent standard normal covariate $x$ at the
tips. Each of nine responses has mean $3+0.6x$ plus its specified changes
and an independent Brownian residual. The generator draws a separate
normal increment of variance equal to length on each non-root edge, then
sums increments along tip paths. The simulation uses no fitted covariance
for generation. Every response in a trial shares its foreground and $x$.

In the mixed catalog one response is null. For each of 1, 3, 5, 6, 8 and
10 same-direction changes, draw that many foreground clades uniformly
without replacement and draw the common sign uniformly. In two opposing
cases choose six or ten foreground clades and assign half of each sign.
Add the signed shift of magnitude 4 in response units to every descendant
tip of each chosen clade. The reported truth is the imposed shift, separate
from the realized Brownian noise. The all-null catalog has nine independent
noise responses with the same nuisance mean.

All three methods see identical data in each trial. The conventional test
uses direct dense GLS with an intercept, $x$ and the binary indicator, with
37 residual degrees of freedom. The tool checks that both API calls match
the independently computed pooled P-values. Both modes scan all ten support
sizes in both directions, reusing the same random seed within a trial.
It cross-checks BY step-up decisions and selected clades against the
component tables. A failed trial aborts the run and leaves no completed
summary. No trial is discarded.

## Reproduce

Use the project interpreter from the repository root and a fresh temporary
directory. The tool runs serially. The commands below fix the seeds, data
generating effect, sample counts and draw budgets. The defaults for
`--effect` and `--alpha` are 4 and 0.05. The tool retains its own
defaults of `--min-support 1` and `--replicates 1999`. For a new comparison
use a fresh output directory and change only `--min-support` to 2 or 5.
The minimum is recorded in `protocol.json` and applies to both scans.

```sh
work=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python tools/validate_regression_scan.py --min-support 1 --output "$work/study_fixed" \
  --trials 5000 --replicates 1999 --null-model parametric-bootstrap --seed 20261227
python tools/validate_regression_scan.py --min-support 1 --output "$work/study_ctmc" \
  --trials 5000 --replicates 1999 --null-model conditional-ctmc --seed 20261228
python tools/validate_regression_scan.py --min-support 1 --output "$work/all_null_fixed" \
  --trials 1000 --replicates 1999 --null-model parametric-bootstrap --seed 20261327 --catalog all-null
python tools/validate_regression_scan.py --min-support 1 --output "$work/all_null_ctmc" \
  --trials 1000 --replicates 1999 --null-model conditional-ctmc --seed 20261328 --catalog all-null
python tools/validate_regression_scan.py --min-support 1 --output "$work/coarse_fixed" \
  --trials 1000 --replicates 199 --null-model parametric-bootstrap --seed 20261227
python tools/validate_regression_scan.py --min-support 1 --output "$work/default_fixed" \
  --trials 1000 --replicates 999 --null-model parametric-bootstrap --seed 20261227
python tools/validate_regression_scan.py --min-support 1 --output "$work/default_ctmc" \
  --trials 5000 --replicates 999 --null-model conditional-ctmc --seed 20261228
python tools/validate_regression_scan.py --min-support 1 --output "$work/fine_fixed" \
  --trials 1000 --replicates 9999 --null-model parametric-bootstrap --seed 20261227
```

Each new directory contains `protocol.json` with the Newick tree, settings,
versions and source hashes, `trials.jsonl` with one record per complete
trial, and `summary.json` with aggregate counts and rates. A stream seed
is derived from the master seed, trial number and stream index using
NumPy `SeedSequence`. The generator uses separate streams for outer labels,
covariates, each response and scan draws. For fixed labels the first 1,000
catalogs have identical generated data at all four draw budgets. The two
conditional mixed runs both use 5,000 outer trials because changing the
outer sample count can change that label stream. The 999-draw runs check
the CLI's historical default draw budget.

An additional sensitivity run halves the effect on the first 1,000
fixed-label trial designs, keeping the same noise and true clade subsets.

```sh
python tools/validate_regression_scan.py --min-support 1 --output "$work/weak_fixed" \
  --trials 1000 --replicates 1999 --null-model parametric-bootstrap --seed 20261227 --effect 2
```

After examining the 1,000 matched catalogs at the largest draw budget,
we added an independent all-null check with a fresh seed. This measures
both marginal false positives and the probability of any catalog discovery
with finer resolution.

```sh
python tools/validate_regression_scan.py --min-support 1 --output "$work/all_null_fine" \
  --trials 5000 --replicates 9999 --null-model parametric-bootstrap --seed 20261427 --catalog all-null
```

## Reading the measurements

- A single-response rejection uses `p_global` or the conventional two-sided
  P-value at 0.05. For each case the denominator is the number of outer
  trials. Wilson 95% intervals measure simulation uncertainty for a rate.
  Methods share data, so individual intervals are not intervals on paired
  differences. For a paired power difference take the scan rejection
  indicator minus the pooled rejection indicator in each trial. The
  approximate 95% interval uses their mean plus or minus 1.96 times their
  sample standard deviation divided by the square root of the trial count.
- The tool separately applies BH and BY over all nine responses for each
  method. It reports the mean fraction of false discoveries among discoveries
  per trial, using zero when there are no discoveries. For an all-null
  catalog this is the probability of at least one rejection. The standard
  error of the marginal all-null rejection rate uses the sample standard
  deviation of the **catalog-level** fractions rejected, divided by the
  square root of the number of catalogs. This keeps the nine responses
  sharing labels, covariates and draws together.
- For comparisons at the single-response level the tool uses the broadest
  support passing 0.05. For catalog decisions it uses the API's BY cutoff.
  Every tied clade is retained. Signed precision is the number of selected
  clades with the correct imposed shift **and sign**, divided by all selected
  clades. Signed recall uses all imposed changes, including those in trials
  without a rejection. Both ratios pool counts across trials. Mean selected
  $k$ and exact signed-set recovery are conditional on rejection. An empty
  denominator is reported as `null`. These are descriptive recovery rates.
- Resolution $1/(B+1)$ gives the spacing of ranks. The lowest attainable
  global P-value can be larger after jointly calibrating 20 components.
  With nine responses the first BH cutoff is 0.005556 and the first BY
  cutoff is about 0.001964. Later steps can have larger thresholds.

## Measured results

The runs used NWKIT 0.50.18 from this checkout with Python 3.14.7,
NumPy 2.5.3, SciPy 1.17.1, pandas 3.0.5 and ETE 4.4.0 on macOS arm64.
In the two primary mixed-catalog tables each row represents 5,000 trials at
effect magnitude 4 with 1,999 draws. The first three numeric columns give **single-response
rejection percentages**. The last three apply BY across the nine responses.
A lone count denotes shifts sharing a randomly chosen direction. The zero row
measures marginal false positives. Each method uses its own catalog.

### Fixed foreground with Gaussian bootstrap

| Imposed shifts | Pooled | Clade effect | Branch change | Pooled BY | Clade BY | Branch BY |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 5.06 | 4.96 | 4.94 | 0.98 | 1.26 | 1.00 |
| 1 | 8.46 | 30.34 | 31.06 | 1.88 | 13.18 | 11.04 |
| 3 | 47.90 | 81.70 | 74.92 | 18.32 | 54.84 | 37.38 |
| 5 | 91.86 | 98.34 | 95.12 | 65.98 | 88.06 | 61.16 |
| 6 | 98.28 | 99.52 | 98.16 | 87.08 | 94.76 | 66.90 |
| 8 | 100.00 | 99.98 | 99.98 | 99.76 | 99.02 | 73.52 |
| 10 | 100.00 | 100.00 | 100.00 | 100.00 | 99.38 | 74.54 |
| 3 up, 3 down | 0.16 | 93.30 | 75.22 | 0.00 | 70.74 | 29.96 |
| 5 up, 5 down | 0.06 | 99.86 | 96.72 | 0.00 | 96.58 | 58.48 |

The 95% Wilson intervals for null rejection were 4.49–5.70% for pooled
PGLS (253/5,000), 4.39–5.60% for clade effects (248/5,000) and
4.37–5.58% for branch changes (247/5,000). The scans detected sparse
shifts more often here. For eight or ten strong concordant changes all
three tests were close to 100% before catalog adjustment. With balanced
opposing changes the pooled slope largely canceled. A two-direction scan
could still reject by finding strong support within one direction.

With three same-direction shifts, clade effects detected 1,837 catalogs
that pooled PGLS missed. The reverse happened in 147. The paired difference
was 33.80 percentage points (approximate 95% interval 32.33–35.27).
The corresponding branch-change counts were 1,685 and 334, a difference
of 27.02 points (25.43–28.61). These comparisons use single-response tests.

### Conditional CTMC foreground

| Imposed shifts | Pooled | Clade effect | Branch change | Pooled BY | Clade BY | Branch BY |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 4.90 | 4.78 | 4.92 | 1.02 | 1.16 | 0.94 |
| 1 | 12.06 | 10.64 | 6.18 | 3.20 | 2.56 | 1.04 |
| 3 | 57.64 | 75.60 | 47.06 | 30.76 | 35.20 | 12.26 |
| 5 | 94.06 | 99.24 | 91.38 | 78.40 | 91.30 | 57.24 |
| 6 | 98.66 | 99.90 | 97.56 | 93.02 | 98.22 | 76.04 |
| 8 | 100.00 | 100.00 | 99.96 | 99.92 | 99.92 | 94.28 |
| 10 | 100.00 | 100.00 | 100.00 | 100.00 | 99.98 | 96.28 |
| 3 up, 3 down | 3.70 | 98.24 | 51.08 | 0.64 | 87.44 | 9.58 |
| 5 up, 5 down | 3.46 | 99.98 | 96.94 | 0.74 | 99.88 | 53.26 |

The 95% Wilson intervals for null rejection were 4.34–5.53% (245/5,000) for pooled
PGLS, 4.22–5.41% (239/5,000) for clade effects and 4.35–5.55% (246/5,000)
for branch changes. These trials averaged 4.18 singleton clades. The largest
foreground clade contained 4.40 tips on average, with a maximum of eight.

For three concordant shifts the clade-effect scan gained 17.96 percentage
points over pooled PGLS (paired 95% interval 16.52–19.40). The branch-change
scan lost 10.58 points (9.05–12.11). Pooled PGLS had higher power than
either scan with a single imposed shift. The high detection rate for clade
effects with opposing signs shows how the global scan can find a subset
even when a common slope is small.

### Signed localization

At the single-response threshold, each scan's mean $k$ is conditional on
rejection. Precision and recall are percentages. Recall counts missed
trials. A clade selected in the wrong direction is a false selection.
For opposing signs a broadest size can retain one or both directions.

| Foreground | Shifts | Clade mean k | Precision | Recall | Branch mean k | Precision | Recall |
|---|---|---:|---:|---:|---:|---:|---:|
| Fixed | 1 | 2.06 | 46.64 | 29.18 | 1.58 | 60.92 | 29.96 |
| Fixed | 3 | 3.71 | 72.47 | 73.38 | 2.90 | 86.08 | 62.37 |
| Fixed | 5 | 6.04 | 79.13 | 94.06 | 4.82 | 90.37 | 82.85 |
| Fixed | 6 | 7.15 | 81.93 | 97.21 | 5.91 | 91.71 | 88.71 |
| Fixed | 8 | 8.85 | 89.89 | 99.40 | 8.13 | 94.92 | 96.43 |
| Fixed | 10 | 9.98 | 100.00 | 99.83 | 9.83 | 100.00 | 98.34 |
| Fixed | 3 up, 3 down | 3.31 | 86.99 | 53.21 | 2.79 | 93.79 | 35.28 |
| Fixed | 5 up, 5 down | 4.92 | 99.99 | 77.32 | 4.59 | 100.00 | 55.55 |
| CTMC | 1 | 4.77 | 17.56 | 8.94 | 5.58 | 14.57 | 5.02 |
| CTMC | 3 | 4.46 | 64.01 | 72.13 | 4.10 | 71.57 | 45.98 |
| CTMC | 5 | 6.57 | 74.75 | 97.47 | 5.49 | 84.75 | 85.05 |
| CTMC | 6 | 7.45 | 79.68 | 98.89 | 6.40 | 88.26 | 91.83 |
| CTMC | 8 | 8.92 | 89.47 | 99.78 | 8.22 | 94.51 | 97.01 |
| CTMC | 10 | 9.99 | 100.00 | 99.89 | 9.69 | 100.00 | 96.91 |
| CTMC | 3 up, 3 down | 3.53 | 84.17 | 59.46 | 3.50 | 84.43 | 25.63 |
| CTMC | 5 up, 5 down | 4.98 | 100.00 | 84.90 | 4.69 | 99.99 | 54.28 |

**A selected $k$ is not a count of independent events.** With just one
fixed-label shift, $k$ exceeded one in 446/1,517 clade-effect rejections
and 298/1,553 branch-change rejections. For conditional labels these counts
were 464/532 and 309/309. Even in null trials that rejected, mean $k$ was
5.45 and 4.85 with fixed labels, and 6.21 and 6.28 with conditional labels.

One reason for poor single-stem localization under conditional sampling is
recurrence. The label draw can include the same high-scoring stem, which
guarantees at least as large a maximum in that direction. In 4,941/5,000
one-shift trials the shifted clade was a maximal foreground clade in more
than 5% of the other outer trials. To reproduce this diagnostic, count each
clade key in `truth.same_10` across `trials.jsonl`. For the key in each
trial's `truth.same_1` subtract that trial's occurrence and divide by 4,999.
This measures recurrence in the outer sample, separate from each trial's
inner null draws.

With three fixed-label shifts, BY selection gave signed precision and
recall of 80.36% and 47.41% for clade effects and 92.83% and 30.81% for
branch changes. The higher precision in this example does not give BY a
clade-level guarantee. The adjusted tests concern responses.

### Mixed-catalog false discoveries

The estimated false discovery rates below average the false discovery
fraction over all 5,000 catalogs, including trials without discoveries.
The mixed catalog has one true null among nine responses. Each cell gives
**BH / BY** percentages.

| Foreground | Pooled | Clade effect | Branch change |
|---|---:|---:|---:|
| Fixed | 0.58 / 0.21 | 0.54 / 0.16 | 0.55 / 0.15 |
| CTMC | 0.53 / 0.19 | 0.53 / 0.16 | 0.52 / 0.18 |

### All-null catalogs

Each trial contains nine null responses. The marginal rate pools the
individual decisions. SE is its standard error in percentage points,
accounting for clustering by trial. The last two columns report the
percentage of catalogs with any false discovery. The draw count applies
to the scans. Pooled PGLS uses its analytic reference in each trial.

| Null | Draws | Catalogs | Method | Marginal (%) | SE (points) | Any BH (%) | Any BY (%) |
|---|---:|---:|---|---:|---:|---:|---:|
| Fixed | 1,999 | 1,000 | Pooled | 4.63 | 0.22 | 3.90 | 1.40 |
| Fixed | 1,999 | 1,000 | Clade | 4.51 | 0.21 | 0.50 | 0.00 |
| Fixed | 1,999 | 1,000 | Branch | 4.59 | 0.23 | 0.10 | 0.00 |
| CTMC | 1,999 | 1,000 | Pooled | 4.70 | 0.22 | 4.80 | 1.40 |
| CTMC | 1,999 | 1,000 | Clade | 4.44 | 0.22 | 1.60 | 0.00 |
| CTMC | 1,999 | 1,000 | Branch | 4.47 | 0.23 | 3.10 | 0.00 |
| Fixed | 9,999 | 5,000 | Pooled | 5.02 | 0.10 | 4.58 | 1.74 |
| Fixed | 9,999 | 5,000 | Clade | 4.99 | 0.10 | 4.26 | 1.42 |
| Fixed | 9,999 | 5,000 | Branch | 4.94 | 0.10 | 4.62 | 1.52 |

With 1,999 draws neither scan rejected under BY in either all-null run.
For each 0/1,000 estimate the upper end of a Wilson 95% interval is 0.38%.
Such low rejection rates are consistent with limited resolution at small
catalog thresholds. At 9,999 draws with fixed labels the estimated
marginal rates were close to 5%. The approximate 95% intervals based on
catalog variation were 4.81–5.22% for pooled PGLS, 4.79–5.19% for clade
effects and 4.75–5.14% for branch changes. These are separate experiments
with fresh outer trials.

## Sensitivity to effect size and draw budget

### Smaller fixed-label shifts

Each cell gives the single-response rejection percentages at **magnitude 2 /
magnitude 4**. These are paired runs of 1,000 catalogs at 1,999 draws
with the same covariates, noise, shifted clades and signs.

| Shifts | Pooled | Clade effect | Branch change |
|---|---:|---:|---:|
| 0 | 5.3 / 5.3 | 5.9 / 5.9 | 5.9 / 5.9 |
| 1 | 6.1 / 9.1 | 8.6 / 30.0 | 8.1 / 31.2 |
| 3 | 18.1 / 46.3 | 21.7 / 83.2 | 20.3 / 75.5 |
| 5 | 43.0 / 92.6 | 46.4 / 98.0 | 40.4 / 95.1 |
| 6 | 59.6 / 98.5 | 58.1 / 99.5 | 46.5 / 98.0 |
| 8 | 85.1 / 100.0 | 78.0 / 100.0 | 69.8 / 100.0 |
| 10 | 97.3 / 100.0 | 92.3 / 100.0 | 86.2 / 100.0 |
| 3 up, 3 down | 3.3 / 0.3 | 25.9 / 93.7 | 22.1 / 76.9 |
| 5 up, 5 down | 1.5 / 0.1 | 49.8 / 99.7 | 39.1 / 96.9 |

For one weaker shift, all three procedures had low power. For eight or
ten concordant shifts of magnitude 2 the common slope had the most power.
For balanced opposing shifts, the two scans retained more power than the
pooled slope at each magnitude. No method dominated across these settings.

### Resolution with fixed labels

The table uses the same 1,000 mixed catalogs at magnitude 4 for every
draw count. We verified matching input hashes, imposed shifts, foregrounds
and pooled results. The median minimum is the median `minimum_attainable_p`
for the null response. First BY feasible is the percentage of those pools
whose minimum could reach the first BY cutoff of 0.001964. The four
rightmost columns give rejection percentages for **single-response / BY**
tests by shift count.

| Draws | Scan | Grid | Median minimum | First BY feasible (%) | 0 | 3 | 10 | 3 up, 3 down |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 199 | Clade | 0.005 | 0.055 | 0.0 | 2.3 / 0.0 | 34.2 / 0.0 | 99.1 / 0.0 | 54.2 / 0.0 |
| 199 | Branch | 0.005 | 0.065 | 0.0 | 0.4 / 0.0 | 4.7 / 0.0 | 60.2 / 0.0 | 4.6 / 0.0 |
| 999 | Clade | 0.001 | 0.013 | 0.0 | 5.3 / 0.7 | 81.6 / 23.2 | 100.0 / 30.3 | 92.3 / 27.9 |
| 999 | Branch | 0.001 | 0.016 | 0.0 | 5.6 / 0.2 | 72.2 / 1.7 | 100.0 / 1.9 | 72.6 / 1.7 |
| 1,999 | Clade | 0.0005 | 0.007 | 0.0 | 5.9 / 1.7 | 83.2 / 56.0 | 100.0 / 99.8 | 93.7 / 71.9 |
| 1,999 | Branch | 0.0005 | 0.0085 | 0.0 | 5.9 / 1.3 | 75.5 / 39.1 | 100.0 / 75.7 | 76.9 / 32.2 |
| 9,999 | Clade | 0.0001 | 0.0015 | 99.8 | 6.5 / 1.7 | 83.6 / 62.5 | 100.0 / 100.0 | 93.9 / 79.4 |
| 9,999 | Branch | 0.0001 | 0.0018 | 84.9 | 6.5 / 1.7 | 76.8 / 50.4 | 100.0 / 99.9 | 79.1 / 43.2 |

With 199 draws, neither scan made any BY discoveries. Even at 1,999 draws,
the null response could never reach the first BY cutoff in these trials.
Multiple strong signals can move the step-up cutoff above that threshold.
With 999 draws and ten concordant shifts, both scans had 100% power for a
single response. BY power in the mixed catalog was 30.3% for clade effects
and 1.9% for branch changes. With 9,999 draws it reached 100.0% and 99.9%.

Across the same 9,000 response tests, changing from 1,999 to 9,999 draws
changed 79 clade-effect and 196 branch-change single-response decisions.
For BY the corresponding counts were 365 and 1,502. Shared draws and the
step-up rule can change decisions together. The largest budget here is
another Monte Carlo estimate, with its own sampling error.

The two scans each rejected the null response in 65/1,000 mixed catalogs
at 9,999 draws (Wilson 95% interval 5.13–8.20%). This prompted the
independent high-resolution all-null check. It yielded 2,247/45,000
clade-effect and 2,224/45,000 branch-change marginal rejections.
The elevation in the smaller sample did not persist. The scans use
the same observed data and innovations, so the two rates are dependent.

### Resolution with conditional labels

The conditional comparison matches all 5,000 outer catalogs by input
hash, foreground, truth and pooled results. Each run samples a fresh
pool with the specified draw count and the same seed. This comparison
does not assume that the smaller CTMC sample is a prefix of the larger
one. Column definitions follow the preceding table.

| Draws | Scan | Grid | Median minimum | First BY feasible (%) | 0 | 3 | 10 | 3 up, 3 down |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 999 | Clade | 0.001 | 0.011 | 0.00 | 4.58 / 0.70 | 74.32 / 25.22 | 100.00 / 58.56 | 98.14 / 50.62 |
| 999 | Branch | 0.001 | 0.007 | 0.00 | 4.88 / 0.60 | 46.36 / 8.64 | 100.00 / 43.64 | 49.40 / 6.72 |
| 1,999 | Clade | 0.0005 | 0.006 | 0.02 | 4.78 / 1.16 | 75.60 / 35.20 | 100.00 / 99.98 | 98.24 / 87.44 |
| 1,999 | Branch | 0.0005 | 0.0035 | 0.48 | 4.92 / 0.94 | 47.06 / 12.26 | 100.00 / 96.28 | 51.08 / 9.58 |

Across 45,000 response tests, 725 clade-effect decisions and 1,613
branch-change decisions differed at the single-response level between
999 and 1,999 draws. The BY counts were 13,459 and 11,801. In these
catalogs, a coarse budget limited power even for large concordant
effects. A raw rank grid finer than the first BY threshold was
insufficient to ensure a well-resolved adjusted test.

### Limits of the comparison

The experiments cover one topology with a known Brownian covariance,
one independent numeric covariate and an imposed shift constant within
each affected clade. The CTMC generator and null use the same conditional
law. These results cannot establish robustness to foreground-model
misspecification, biased sampling, phylogenetic uncertainty, evolution
outside the Brownian model or measurement error. The true signed set
records imposed offsets, even when noise makes the realized increment
point in a different direction. The experiment assesses global detection
and descriptive recovery. It cannot validate a count of historical events.

## Run verification

All ten protocols completed using the same scan and simulation source
files. The trial logs contain 26,000 catalog evaluations, 234,000 response
evaluations and 702,000 method-by-response results. These counts include
repeated inputs in the sensitivity comparisons. Each scan mode used
92,174,000 null draws in total across the catalogs. There were no failed
or skipped trials.

A separate pass over the trial logs checked labels against maximal pure
subtrees, true signs and counts, P-value grids, BH and BY decisions,
rejection denominators, Wilson intervals, signed selection totals and
false discovery fractions. The table records the first 16 hexadecimal
characters of SHA-256 for each `summary.json`. These identify the measured
outputs on the validation build. Other numerical libraries can produce
small differences.

| Run | Catalogs | Draws | Summary SHA-256 prefix |
|---|---:|---:|---|
| `study_ctmc` | 5,000 | 1,999 | `729c478d7ead7625` |
| `study_fixed` | 5,000 | 1,999 | `201c8c6ff7a19607` |
| `all_null_ctmc` | 1,000 | 1,999 | `fc9c32c4b5e02be0` |
| `all_null_fixed` | 1,000 | 1,999 | `b71eb474eb1c7c50` |
| `coarse_fixed` | 1,000 | 199 | `2e3a54b6d832ab9e` |
| `fine_fixed` | 1,000 | 9,999 | `40f10d1dfa53b10d` |
| `weak_fixed` | 1,000 | 1,999 | `420ffffd462f2275` |
| `all_null_fine` | 5,000 | 9,999 | `9ddd2674a09bc7ab` |
| `default_fixed` | 1,000 | 999 | `b21ab8c4811eebfd` |
| `default_ctmc` | 5,000 | 999 | `e9e5532608cfe8ff` |

## Independent implementation checks

The scan tests in [`tests/test_regression_scan.py`](../../tests/test_regression_scan.py)
construct shared-path covariance directly. They check pooled coefficients,
standard errors, degrees of freedom and P-values against dense GLS and the
existing ordinary Brownian REML implementation. They check joint indicators
against an explicit full design. A separate conditional reconstruction
solves for all internal states and covariate slopes together from the edge
differences. This tests the increment means and the uncertainty arising
from both endpoint states and fitted nuisance coefficients.
An additional check perturbs each independent edge innovation in turn.
For a root child and a singleton, the sum of squared changes in prediction
error matches the conditional variance factor with two fitted covariates.
The errors are orthogonal to residual tip contrasts.

The tests use literal null refits on a 48-row pool for both modes, including
direct binary stratification and the fitted Gaussian null in original units.
Pairwise counts over every row check raw and calibrated ranks, minima,
duplicate patterns, sign ties and zero thresholds. Further checks cover
every nonconstant binary labeling of a balanced and a ladder-like six-tip
example, affine covariate and response transformations, changes of time
units, sister permutations, clade ID stability, opposing signs, forced
numerical failures and a 4,113-draw block boundary. The CLI tests exercise
the module entry point, stdin, audit records and rollback at serialization,
installation, incomplete writes and stream flush failures. Catalog tests
exercise ties exactly on a BH or BY cutoff and one floating-point step
below the corresponding adjusted P-value.
The [simulation tests](../../tests/test_regression_scan_simulation.py)
check exact imposed shifts, signed recovery with boundary ties and missed
trials, step-up thresholds, replay and failure before a complete summary.

### Batched calculations

A development comparison used the fixed 40-tip tree, seed 1717 for an
independent standard normal tip-by-response matrix followed by the covariate,
and seed 6325 for `regress_scan`. The first implementation fitted one
distinct conditional design at a time. The revised implementation stacks
small groups of SVDs. For each version, a warm-up preceded three serial
timed API calls and a separate `tracemalloc` run, each with the three thread
limits above. All three serialized tables matched byte for byte for each
workload. The timing range varied widely on this host. The comparison
checks equivalence and the memory tradeoff of batching. It cannot predict
runtime on another system.

| Null and mode | Responses | Draws | Median seconds before / after | Peak tracked MiB before / after |
|---|---:|---:|---:|---:|
| CTMC clade effect | 16 | 999 | 2.319 / 0.796 | 2.820 / 3.246 |
| CTMC clade effect | 96 | 999 | 5.382 / 3.550 | 15.176 / 15.527 |
| CTMC branch change | 16 | 999 | 0.783 / 0.813 | 1.340 / 1.341 |
| Bootstrap clade effect | 96 | 4,999 | 0.436 / 0.453 | 9.410 / 9.409 |

The number of design calls in the 16-response CTMC clade-effect profile
fell from 1,001 to 35, including the observed and pooled fits.
Tracked memory excludes untracked native allocations. The times for the
two unchanged control workloads illustrate measurement variation.

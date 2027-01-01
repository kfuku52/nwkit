# Directional association across foreground clades

Use `nwkit regress-scan` when one prespecified binary foreground defines
several clades and a continuous response might change in only some of them.
For each response the command tests **one global association hypothesis**.
It searches both signs and a prespecified set of support sizes. The two
tip modes include a conventional pooled Brownian PGLS slope and its
two-sided Student test for comparison. The
[reconciled mode](#reconciled-sister-contrasts) instead uses direct gene
contrasts and tests each family and trait separately. Existing
[`regress` workflows](PHYLOGENETIC_REGRESSION.md) are unchanged.

A rejection can be driven by one unusual clade. The selected size and clades
describe where the observed scores are large. **A selected size of three
does not prove three nonzero effects, independent origins or causal events.**
Even a large size can reflect shared history, one origin followed by losses,
or an omitted covariate. This scan gives no error guarantee for individual
clades, signs or subsets. With `clade-effect`, a separate optional
[fixed-design partial-conjunction test](#fixed-design-partial-conjunction)
addresses how many **true joint coefficients** share a direction.

## Run a small example

From a checkout with NWKIT's dependencies and compiled extensions available,
run the following in a POSIX shell. The table is synthetic. It has two
responses, one foreground and one adjustment variable.

```sh
work=$(mktemp -d)
printf '%s\n' '(((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1);' > "$work/tree.nwk"
printf '%s\n' 'leaf_name fg x y z' 'A 1 0.3 5 1' 'B 1 1 6 -2' \
  'C 0 3 1 0' 'D 0 4 2 3' 'E 1 6 7 4' 'F 0 7 2 4' \
  'G 1 8 5 -1' 'H 0 9 1 2' | tr ' ' '\t' > "$work/tips.tsv"
python -m nwkit regress-scan \
  --tree "$work/tree.nwk" --data "$work/tips.tsv" \
  --responses y,z --foreground fg --covariates x \
  --mode clade-effect --evolution-model brownian \
  --null-model parametric-bootstrap --support-sizes auto --min-support 1 \
  --partial-conjunction 2 --replicates 199 --seed 5 --outfile "$work/scan.tsv" \
  --components-out "$work/components.tsv" --clades-out "$work/clades.tsv" \
  --audit "$work/audit.jsonl"
```

There are three foreground clades, `A,B`, `E` and `G`. This example explicitly
includes the single-clade diagnostic with `--min-support 1`. The two responses
give 12 component rows and six clade rows. The small draw count is for
illustration. It gives a grid spacing of 0.005. On the validation build the
primary output included the following values.

| Response | Pooled P | Minimum raw P | Global P | BH | BY | Selected support |
|---|---:|---:|---:|---:|---:|---|
| y | 0.000842 | 0.005 | 0.015 | 0.030 | 0.045 | 3 positive |
| z | 0.432009 | 0.240 | 0.660 | 0.660 | 0.990 | none |

The minimum raw P for `y` ignores the search. Use the global P and its
catalog adjustment. Even here, 199 draws give little precision near 0.05.
The scan selects three positive clades for `y`. The separate test for
at least two coefficients with the same sign gives `pc_p` = 0.041020
and `pc_by` = 0.123060. It does **not** reject at 0.05. Both simultaneous
count bounds are zero. This example illustrates why a selected size
cannot be interpreted as a guaranteed number of effects.

For a study that prespecifies the hybrid test, the same input files work
with the following command. Choose one method and count before looking at
the data. Selecting the smaller result after running both tests would
introduce another uncorrected search.

```sh
python -m nwkit regress-scan \
  --tree "$work/tree.nwk" --data "$work/tips.tsv" \
  --responses y,z --foreground fg --covariates x --mode clade-effect \
  --partial-conjunction 2 --partial-method hybrid \
  --null-model parametric-bootstrap --min-support 1 --replicates 199 \
  --seed 5 --outfile "$work/hybrid.tsv"
```

For `y`, check that `pc_method=hybrid`, `pc_p` is about 0.038818 and
`pc_by` is about 0.116455. The global scan P-value stays at 0.015 and
the two Holm lower bounds remain zero.

## Python API

The API accepts a rooted ETE tree and a pandas DataFrame. Run the following
in the same shell to use the inputs above.

```sh
python - "$work" <<'PY'
import sys
from pathlib import Path

import pandas as pd
from nwkit.regression_scan import regress_scan
from nwkit.util import read_tree

folder = Path(sys.argv[1])
tree = read_tree(str(folder / "tree.nwk"), "auto", True)
data = pd.read_csv(folder / "tips.tsv", sep="\t", dtype=str, keep_default_na=False)
result = regress_scan(
    tree, data, responses=["y", "z"], foreground="fg", covariates=["x"],
    mode="branch-change", null_model="conditional-ctmc",
    support_sizes=[1, 2, 3], min_support=1, replicates=199, seed=5,
)
print(result.summary[["response", "pooled_p_value", "p_global", "p_by", "selected_k"]])
print(result.clades[["response", "descendant_taxa", "estimate", "scale", "score"]])
PY
```

`RegressionScanResult` contains `summary`, `components` and `clades`
DataFrames with the TSV schemas below. Python keyword names follow the
long CLI options with underscores. `responses` and `covariates` accept
sequences or comma-separated names. `support_sizes` takes `"auto"`,
a comma-separated string or a sequence of integers. The API neither
reorders the input tree nor edits the input table. For a clade-effect
test, pass `partial_conjunction=2, partial_method="hybrid"` to request
the hybrid method. Omitting the method with a count uses Bonferroni.

## Plan the analysis

- Use a rooted, strictly bifurcating species tree with at least three tips,
  unique, nonempty labels and positive finite lengths on every non-root edge.
  Non-ultrametric trees are allowed. The root stem is ignored. The shared
  [input conventions](CLI_TSV_CONVENTIONS.md#rootedness-and-root-polytomies)
  apply, including `--input-rooted`, `--format` and `--quoted-node-names`.
  Check root placement biologically before fitting.
- Supply exactly one `leaf_name` row per tip. Keys are literal strings
  including `001`, `NA` and `null`. All selected values must be complete
  and finite. Use one 0/1 `--foreground` with both states represented.
  In tip modes include at least one continuous `--responses` column and
  optional numeric `--covariates`. The intercept is automatic. Column roles
  cannot overlap within a table. In reconciled mode the response traits
  come from `--response-contrasts`.
  Foreground and stratum values must equal zero or one exactly. For example,
  `1.00` is valid, while `1e-400` and `0.9999999999999999999` fail even
  if a conversion to double precision would round them to 0 or 1. Use
  string columns as in the example to retain the input digits in Python.
  Precision lost before calling the API cannot be recovered.
  Unselected columns do not define the cohort. There is no implicit pruning,
  imputation, replicate aggregation or observation-error model.
- A foreground clade contains only tips labeled `1` and its parent has at
  least one descendant labeled `0`. This yields disjoint maximal subtrees
  including singletons. No internal state or gain location is inferred from the
  labels. IDs use NWKIT's `branch_clade_id` digest of the sorted tip names.
  Canonical tip and clade orders make sister and TSV row ordering immaterial.
- Choose `--mode clade-effect` (default), `branch-change` or `reconciled`,
  a compatible null model and a set of sizes before looking at the results.
  `--support-sizes auto` includes every integer from `--min-support`
  (default **2**) through the number of foreground clades. With ten clades,
  `--min-support 5` scans 5 through 10. A list such as
  `--support-sizes 2,3,5` uses exactly those distinct permitted sizes.
  Supplying a size below the minimum or above the clade count fails.
  Use `--min-support 1` (`min_support=1`) to include a single-clade
  diagnostic or to analyze a foreground with only one maximal clade.
  The minimum constrains the search, without certifying a count of effects.
- Set `--replicates` (default **9,999**) and a nonnegative integer `--seed`
  (default 1). Request at least one replicate. Budget for the catalog,
  especially with many planned responses. A small budget can make a
  discovery impossible even with very large effects.
- `--alpha` defaults to 0.05. `--adjustment by` is the default for
  descriptive selection. `--adjustment bh` is available under appropriate
  dependence assumptions. Both adjustments are always reported. The
  default planned family is all tested responses, counting every tested
  `(tree_id, trait)` pair in reconciled mode. Use `--planned-responses`
  for a larger prespecified family, counting omitted tests as P=1. The
  size must be an integer between the number of tested hypotheses and
  $2^{53}-1$, so both the size and its successor are exactly representable.
  Repeating scans over trees, foregrounds, covariates, modes or null models
  and selecting favorable analyses creates additional multiplicity.
  In reconciled mode also prespecify the [copy aggregation](#choosing-a-copy-aggregation)
  and any [coverage conditioning](#conditioning-on-coverage).
- To test a coefficient count, prespecify one `--partial-conjunction K`
  (`partial_conjunction=K` in Python) with `--mode clade-effect`. This
  option is off by default. Prespecify `--partial-method bonferroni`
  (default) or `--partial-method hybrid`. Either explicit choice requires
  `K`. The test adds only summary columns. The results of
  the scan, choice of broadest size and pooled comparison stay unchanged.

## What the scores measure

Let $n$ be the number of tips, $g$ the number of foreground clades,
$X$ the $n \times p$ nuisance design including the intercept, and
$D=[d_1,\ldots,d_g]$ the descendant indicators. Let $f=D\mathbf 1$
be the foreground. Brownian covariance $C_{ij}$ is the path length
from the root to the common ancestor of tips $i,j$. Write $C=LL^\top$.
The working model has error covariance $\sigma^2 C$. The only available
`--evolution-model` is `brownian`.

### Pooled comparison and clade effects

For a full-rank design $A$, fit
$$
 \widehat b=(A^\top C^{-1}A)^{-1}A^\top C^{-1}y,\qquad
 s_A^2=\frac{(y-A\widehat b)^\top C^{-1}(y-A\widehat b)}
                   {n-\operatorname{cols}(A)} .
$$
The scale for coefficient $j$ is
$s_A\sqrt{[(A^\top C^{-1}A)^{-1}]_{jj}}$.
The pooled design $[X,f]$ estimates one shift shared by all positive
tips. `pooled_p_value` uses the two-sided Student reference with
$n-p-1$ degrees of freedom under the common-effect Gaussian model.

`clade-effect` fits $[X,D]$ **jointly**. Each of the last $g$
coefficients estimates a difference from the background at equal covariates,
holding the other clade indicators in the design. Its signed score is
the estimate divided by its scale with $n-p-g$ residual degrees of
freedom. The variance is re-estimated for each joint design. The subset
search ranks these joint scores without refitting a chosen subset.

### Fixed-design partial conjunction

This optional test assumes a fixed, full-rank Gaussian Brownian regression
with mean $X\beta+D\gamma$, the specified covariance shape and a common
residual variance parameter within each response. Let $m=g$ be the number
of observed clades. Prespecify $2\le K\le m$. The null allows up to $K-1$
positive **and** up to $K-1$ negative coefficients in $\gamma$. The
alternative is at least $K$ positives or at least $K$ negatives. For example,
two strong increases and two strong decreases satisfy the null for $K=3$.
$K$ need not occur in the scan's support list.

For sign $s\in\{+1,-1\}$ and joint statistic
$T_j=\widehat\gamma_j/\mathrm{SE}(\widehat\gamma_j)$, use the one-sided upper tail
$q_{sj}=\Pr(t_{n-p-m}\ge sT_j)$ for $s\gamma_j\le0$. After whitening,
each coefficient estimate is normal and independent of the residual sum
of squares. The signed statistic has the central Student distribution at
the null boundary and shifts left for $s\gamma_j<0$. The one-sided test
therefore remains valid when other coefficients are nonzero. Evaluate
each tail directly to retain small probabilities. Sort within each sign
and compute the default Bonferroni test

$$
 p_s=\min\{1,(m-K+1)q_{s(K)}\},\qquad
 p_{\mathrm{PC}}=\min\{1,2\min(p_+,p_-)\}.
$$

Under a directional null, fix any $m-K+1$ true component nulls. If the
$K$th smallest P-value is at most $u/(m-K+1)$, at least one member of
this set must cross that threshold, since only $K-1$ are outside it.
The union bound gives probability at most $u$, even with dependent
coefficient estimates and a shared residual variance estimate. The factor
of two protects the search over directions. See
[Benjamini & Heller (2008)](https://doi.org/10.1111/j.1541-0420.2007.00984.x)
for partial-conjunction testing.

#### Hybrid option

This test also uses the joint estimate correlations. Let $r=m-K+1$.
Take the coefficient weights on the **observed** whitened residual
coordinates and normalize each row to unit length. For the resulting
matrix $W$, $R=WW^\top$ is the correlation matrix of the joint estimates.
In each row of $\max(R,0)$ sum the $r$ largest entries, including the
diagonal among the candidates. Sum the $r$ largest row sums and take at
least $r$ to obtain $U$. For any $r$-subset $S$,
$\mathbf 1^\top R_{SS}\mathbf 1\le U$. Removing negative entries and
optimizing each row separately can only increase its contribution.
This calculation needs no subset enumeration.

Let $T_s$ be the sum of the $r$ **smallest** values of $sT_j$. Set
$a_s=1$ when $T_s\le0$. Otherwise set
$a_s=\Pr(t_{n-p-m}\ge T_s/\sqrt U)$. Under the directional null, some
fixed $r$-subset has all signed coefficients nonpositive. Its signed sum
is at least $T_s$. Before division by the shared residual scale, its
standardized numerator is Gaussian with nonpositive mean and variance
at most $U$ in true scale units. For a positive threshold, increasing
that mean to zero and the variance to $U$ bounds the upper tail.
The common residual scale is independent and has the usual scaled
chi distribution. Integrating over it gives the stated Student bound.

Use $\min(1,2\min(p_s,a_s))$ in each direction, where $p_s$ above is
the Bonferroni result. This factor of two covers both statistics without
assuming independence. When $r=1$ the aggregate cannot improve the
single weakest component, so use the original $p_s$ without a penalty.
For either method, double the smaller directional result again for the
two signs and cap at one. The Holm bounds always use the original
component tails. The hybrid can lose sensitivity when the variance bound
is loose or the extra adjustment dominates.

#### Catalog and simultaneous counts

Apply BH and BY to `pc_p` over the full $M$ planned responses as a
**separate family**, with omitted entries equal to one. `pc_reject` uses
the requested adjustment at `--alpha`. The two directional P-values
precede both sign and catalog adjustment. BY allows arbitrary dependence
across responses with valid marginal tests. BH requires independence or
suitable positive dependence. These guarantees apply separately to each
family. Reporting whichever analysis rejects does not control their
combined error. Fix $K$, the method and the scan null before seeing
the scores. The formula need not be monotone across $K$. Choosing $K$
from the scan would introduce an unaccounted search.

For simultaneous lower bounds, use Holm step-down separately in each
sign and response. Starting at $i=1$, continue while
$q_{s(i)}\le\alpha/[2M(m-i+1)]$. Count only the consecutive rejections
before the first failure. Holm controls the chance of any false rejection
within a sign at $\alpha/(2M)$. A union bound across the two signs and
$M$ responses gives simultaneous coverage of at least $1-\alpha$ for
both counts throughout the catalog. This holds under arbitrary dependence.
Changing the prespecified $K$, partial method or FDR rule leaves these
bounds unchanged.

The analytic results depend only on the observed design, responses and
testing plan. They do not use Monte Carlo ranks, the draw budget, seed,
support list or randomization law. For identical nuisance designs, the
results agree across both scan nulls. A CTMC stratum is a fitted covariate
and must be included as such to reproduce that design with fixed labels.
Changing the label model cannot justify Gaussian inference if the regression
assumptions fail. Reconstructed stem scores in `branch-change` have no
corresponding joint coefficient test. Neither the counts nor rejection
identifies historical origins or validates the scan's chosen clades.

**Covariance sensitivity.** Strong foreground-specific stem volatility
can mimic mean shifts. Incorrect Brownian variances can severely distort
both the fixed-label scan and either partial-conjunction test. Fixed-label
inference requires externally justified variance lengths. A conditional
label test also fails if volatility depends on the labels in a way that
violates their assumed conditional law.

### Conditional stem change

`branch-change` uses the nuisance-only design $X$. Let
$$
 P=C^{-1}-C^{-1}X(X^\top C^{-1}X)^{-1}X^\top C^{-1}.
$$
Under Brownian motion the residual increment $u_j$ from the parent to the
foreground crown (to the tip for a singleton) has variance $\sigma^2 l_j$
for stem length $l_j$, and covariance $\sigma^2 l_j d_j$ with the tip
vector. Gaussian conditioning with unknown nuisance coefficients gives
$$
 \widehat u_j=l_j d_j^\top P y,\qquad
 v_j=l_j-l_j^2d_j^\top P d_j,\qquad
 s_X^2=y^\top P y/(n-p),\qquad
 S_j=\widehat u_j/(s_X\sqrt{v_j}).
$$
For known coefficients the variance factor would subtract
$l_j^2d_j^\top C^{-1}d_j$. Estimating them adds
$l_j^2d_j^\top C^{-1}X(X^\top C^{-1}X)^{-1}X^\top C^{-1}d_j$.
This accounts for both the unknown root mean and slopes. Conditioning the
increment directly also retains parent-child covariance. Adding separate
node variances would lose it.

Equivalently, with a flat prior on coefficients and a scale prior proportional
to $1/\sigma^2$ on the variance, the conditional increment has Student
location $\widehat u_j$, scale $s_X\sqrt{v_j}$ and $n-p$ degrees of
freedom. This scale measures uncertainty in the latent increment. It differs
from the across-dataset standard deviation of its predicted mean. The score
describes directional support for **net residual change** along the stem.
It cannot identify a jump, its timing, or the number of transitions.
The scan uses the resampling distribution below for inference.

Both calculations use whitened coordinates orthogonal to $L^{-1}X$.
Covariance normalization and internal centering and scaling leave estimates
and scales in the original response units. All required designs must have
positive residual degrees of freedom and numerically identifiable effects.
A failed rank check, a fully explained response, a vanishing residual scale
or an unresolved conditional variance aborts the analysis. This applies to
the observed fits and required null fits. No failed draw is dropped, replaced
or counted as a negative result.

### Reconciled sister contrasts

Use `--mode reconciled` to test whether unusually large oriented
gene-trait contrasts occur at the parents of the labeled species clades.
Use a rooted species tree for `--tree`, a species table for `--data`
and the direct output of [reconcile followed by contrast](PHYLOGENETIC_REGRESSION.md#inspecting-or-reusing-individual-stages)
for `--response-contrasts`. The default `conditional-ctmc` workflow below
resamples species labels, optionally with binary `--strata`. The opt-in
[post-speciation duplication scan](#post-speciation-duplication-scan)
uses a different contrast export and randomizes PIC signs at fixed labels.
For a fixed external ranking of daughter copies, see
[independently targeted copies](#independently-targeted-copies).
Reconciled workflows exclude covariates, parametric bootstrap and partial conjunction.

#### Run the complete workflow

Here an ancient duplication left two copies crossing the A/B split.
The second copy is absent from the other four species. The gene trait
has one exact quantitative observation per tip.

```sh
tmp=$(mktemp -d)
printf '%s\n' '(((A:1,B:1):1,(C:1,D:1):1):1,(E:1,F:1):2);' > "$tmp/species.nwk"
printf '%s\n' '((((A_1:1,B_1:1):1,(C_1:1,D_1:1):1):1,(E_1:1,F_1:1):2):1,(A_2:1,B_2:1):3);' > "$tmp/genes.nwk"
printf '%s\n' 'leaf_name fg' 'A 1' 'B 0' 'C 1' 'D 0' 'E 1' 'F 0' | tr ' ' '\t' > "$tmp/labels.tsv"
printf '%s\n' 'leaf_name y' 'A_1 1' 'B_1 2' 'C_1 4' 'D_1 1' \
  'E_1 6' 'F_1 1' 'A_2 8' 'B_2 1' | tr ' ' '\t' > "$tmp/traits.tsv"
python -m nwkit reconcile -i "$tmp/genes.nwk" --species-tree "$tmp/species.nwk" \
  --species-parser legacy --species-regex '^[A-F]' --event-source lca \
  --tree-id family1 -o "$tmp/map.tsv"
python -m nwkit contrast -i "$tmp/genes.nwk" --trait "$tmp/traits.tsv" \
  --columns y --reconciliation "$tmp/map.tsv" --event-type speciation \
  --speciation-coverage complete --branch-length original --evolution-model brownian \
  -o "$tmp/pics.tsv"
python -m nwkit regress-scan --mode reconciled --tree "$tmp/species.nwk" \
  --data "$tmp/labels.tsv" --foreground fg --response-contrasts "$tmp/pics.tsv" \
  --responses y --null-model conditional-ctmc --replicates 199 --seed 7 \
  --outfile "$tmp/summary.tsv" --components-out "$tmp/components.tsv" \
  --clades-out "$tmp/clades.tsv" --audit "$tmp/audit.jsonl"
```

Six gene rows give **three** foreground scores. At A, both
$-1/\sqrt{2}$ and $7/\sqrt{2}$ are candidates. The latter wins.
The summary for `family1` and `y` reports three covered clades, and
there are four components (two signs at sizes 2 and 3). With this seed,
both `p_global` and `minimum_attainable_p` are 0.105. The grid spacing
is 0.005, yet the repeated patterns and ties prevent any row in this
pool from reaching 0.05.

The equivalent Python call takes a DataFrame. Read all fields as text to
preserve literal IDs and numeric precision.

```sh
python - "$tmp" <<'PY'
import sys
from pathlib import Path
import pandas as pd
from nwkit.regression_scan import regress_scan
from nwkit.util import read_tree

folder = Path(sys.argv[1])
def table(name):
    return pd.read_csv(folder / name, sep="\t", dtype=str, keep_default_na=False)

result = regress_scan(
    read_tree(str(folder / "species.nwk"), "auto", True), table("labels.tsv"),
    mode="reconciled", foreground="fg", responses=["y"],
    response_contrasts=table("pics.tsv"), replicates=199, seed=7,
)
print(result.summary[["tree_id", "response", "num_covered_clades", "p_global"]])
PY
```

#### Input and interpretation

Use the full direct TSV schema with one header. Concatenate families
under distinct nonempty `tree_id` values. `--responses` selects trait
names. Every requested trait must occur. Each observed `(tree_id, trait)`
pair contributes one global P-value to **one joint catalog**. Families can
have different trait lists. Count wholly omitted pairs, including families
with no retained splits, in `--planned-responses`. A header alone supplies
no family identity. Neither file order nor local branch numbers identify
families or species events.

For a Brownian `regress --out-prefix <id>` bundle with original lengths
and exact unreplicated traits, you can pass `<id>.gene-contrasts.tsv`
directly if all selected rows meet the requirements below. After copy
loss, the bundle can retain partial rows even for a complete-coverage
fit. In that case, rerun `nwkit contrast` on the original gene tree and
trait inputs with `--reconciliation <id>.reconciliation.tsv`, the same
`--tree-id` and `--event-type speciation --speciation-coverage complete`.
Use the resulting TSV without hand filtering.

For `conditional-ctmc`, use strictly positive original gene lengths with
Brownian PICs, complete eligible mapped speciations and exact unreplicated
measurements. The scan
rejects other transforms and measurement-error columns. Selected traits
within one family must have matching sets of gene splits, mappings and
variances. A duplicate gene split for a pair is an error. The reader
checks gene clade hashes and partitions, species parent and daughter IDs
and taxa against the supplied topology, coverage counts, canonical
orientation and the standardized values. The reader checks lineage
containment when the lineage root's gene taxa are present. The TSV
cannot independently verify an unexported lineage root, the original
gene tree, tip-to-species assignments or rows removed from every trait.
Retain the original inputs and producer audits. Do not filter contrasts
by sign, effect size or foreground.

For every species split, the lexicographically first daughter in the
producer's ordering is the numerator. For a daughter $d$ and mapped
gene split $i$, take the standardized phylogenetic independent contrast
$z_i=\mathrm{raw}_i/\sqrt{\mathrm{contrast\_variance}_i}$ with sign
chosen for **daughter minus sister**. A mixed sister still contributes
in full. Each eligible complete speciation PIC at that species event is
one copy contrast for this family and trait. An earlier duplication can
leave several such contrasts. A duplication downstream of the split
can affect the ancestral estimate inside a PIC. Its individual copy
effects cannot be separated from that PIC alone.

#### Choosing a copy aggregation

Only `--mode reconciled` accepts `--copy-aggregation` (Python
`copy_aggregation`). With `conditional-ctmc`, omitting the option and
explicitly specifying `extreme` give the same results and columns. For each edge let
$s=+1$ or $-1$. The score for direction $s$ is a nonnegative magnitude.

| Aggregation | Support on this edge in direction $s$ |
|---|---|
| `extreme` (default) | Use the signed contrast $S$ with greatest absolute value. Equal extremes of opposite signs give zero and an explicit flag. Same-sign ties retain their direction. Support is $\max(0,sS)$. |
| `mean` | $S$ is the signed arithmetic mean of **all** copies, including zeros and opposing copies. Support is $\max(0,sS)$. |
| `directional` | Use the largest strictly positive $s z_i$, or zero when there is none. |
| `adaptive` | Sort the strictly positive $s z_i$ as $x_1\ge\cdots\ge x_q$. Use $\max_{1\le m\le q} (\sum_{i=1}^m x_i)/\sqrt{m}$, or zero for $q=0$. Each edge and direction has its own maximizing $m$. |

In the last two rules, equal copy scores are ordered by ascending
`gene_clade_id`. Directional chooses one copy. Adaptive checks **every**
prefix, even after a decrease, and keeps the smallest $m$ on an exact
score tie. It compares squared prefix scores exactly for the supplied
double-precision PICs and checks the winning score against the finite
range before rounding. Two prefixes can have the same displayed score
and still differ in this comparison. The numerical tolerance used for
null ranks and clade membership does not apply to choosing $m$.
The square-root divisor weights support from several copies.
It supplies no independence assumption or normal reference distribution.
Changing the focal daughter reverses the signs and exchanges the two
support records. Zeros never enter a positive prefix.

For example, rerun the [workflow above](#run-the-complete-workflow) with
`--copy-aggregation adaptive` after `--mode reconciled`, or pass
`copy_aggregation="adaptive"` to `regress_scan`. A then supplies positive
support $7/\sqrt{2}$ and negative support $1/\sqrt{2}$ simultaneously.
With oriented values $10,9,1,-12$, adaptive support is $19/\sqrt{2}$
from two positive copies and $12$ from one negative copy. Each clade
enters the foreground order statistic **once per direction**.

The CTMC test asks whether a subset of the labeled foreground clades shows
unusual same-direction support under the conditional label law, allowing
that support to come from different subsets of copies. The search uses
the same fixed panel and aggregation on the observed and sampled labels.
An uncovered edge gives zero in both directions. Coverage can vary with
the labels. By default even a draw with no covered foreground clades stays
in the pool.
The test fits no gene coefficient or hierarchical model. A rejection
does not identify particular paralogs, establish a number of affected
copies or clades, or imply independent gains. Reported contributors and
maximizing sizes are descriptive and subject to selection bias.

More copies give more chances for an extreme or a large adaptive sum.
Gene loss, lineage-specific rates, dependence among copies and uneven
sampling can all affect the scores. Holding the panel fixed preserves
these differences during randomization. Validity still requires that
the observed labels follow the [conditional CTMC law](#conditional-ctmc)
given the panel and conditioning counts under the null. Label-dependent
ascertainment and misspecification can invalidate that assumption.
Prespecify families, traits, coverage and the aggregation independently
of the association. The calibration does not cover choosing among the
four rules after viewing their results.

#### Conditioning on coverage

With reconciled `conditional-ctmc` you can compare labels with the same number of
observable foreground clades. This option works with all four aggregations.
Omitting `--copy-conditioning` (Python `copy_conditioning=None`) keeps every
draw and the original columns.

- `--copy-conditioning covered` retains a draw if exactly as many maximal
  foreground clades as observed have at least one candidate PIC.
- `--copy-conditioning copies` also requires the same **total** number of
  candidate PIC rows across those clades. Count every eligible row before
  aggregation, including zeros, opposing signs and copies that never win.
  The identities of the clades and the distribution of copies among them
  can change.

NWKIT generates the same shared [conditional CTMC](#conditional-ctmc)
draws for a fixed input, `--replicates` and `--seed`, including any stratum
constraints. It filters them separately for each `(tree_id, trait)` and
does not replace discarded draws. Each pool includes the observed row
once and every matching random draw, including duplicates of the
observation. The scan keeps the prespecified support sizes and assigns
zero support to uncovered edges.

For example, in the [workflow above](#run-the-complete-workflow) label
only A and C positive by changing E to 0. Keep `--replicates 199 --seed 7`.
Both clades are covered, with two candidate PICs at A and one at C.
`--copy-conditioning covered` retains all 199 draws. Adding the candidate
count requirement with `--copy-conditioning copies` (Python
`copy_conditioning="copies"`) retains 127 draws. The latter pool has 128
rows, so its P-value spacing is 1/128.

Small pools give coarse, unstable P-values. If no draw matches, the pool
contains only the observation. All P-values and the resolution equal one,
and nothing is selected. Plan the budget in advance and report the seed and
retained counts. Matching coverage still assumes the conditional label
law is appropriate given the panel and matched counts. Sign-symmetric
volatility on foreground branches can still look associated. Larger
contrasts in either direction can drive the search even with zero mean
change.

### Post-speciation duplication scan

Use **`--mode reconciled --null-model pic-sign`** to search for signed
changes along retained gene copies in a **fixed** foreground. Choose
`--copy-aggregation directional` (the default for this null) or `adaptive`.
The API uses `null_model="pic-sign"` with `mode="reconciled"` and the same
`response_contrasts` DataFrame argument. Neither `--copy-conditioning`
nor `--strata` applies. Labels, maximal foreground clades, coverage and
candidate paths stay fixed.

#### Produce all internal contrasts

Here the A lineage duplicated after the A/B split. The two A genes
have opposite deviations from their mean, which equals the B value.

```sh
work=$(mktemp -d)
printf '%s\n' '(((A:1,B:1):1,(C:1,D:1):1):1,(E:1,F:1):1);' > "$work/species.nwk"
printf '%s\n' '((((A1:1,A2:1):1,B1:1):1,(C1:1,D1:1):1):1,(E1:1,F1:1):1);' > "$work/genes.nwk"
printf '%s\n' 'leaf_name fg' 'A 1' 'B 0' 'C 1' 'D 0' 'E 1' 'F 0' | tr ' ' '\t' > "$work/labels.tsv"
printf '%s\n' 'leaf_name y' 'A1 10' 'A2 -8' 'B1 1' 'C1 5' 'D1 1' \
  'E1 4' 'F1 0' | tr ' ' '\t' > "$work/traits.tsv"
python -m nwkit reconcile -i "$work/genes.nwk" --species-tree "$work/species.nwk" \
  --species-parser legacy --species-regex '^[A-F]' --event-source lca \
  --tree-id family1 -o "$work/map.tsv"
python -m nwkit contrast -i "$work/genes.nwk" --trait "$work/traits.tsv" \
  --columns y --reconciliation "$work/map.tsv" --event-type all --eligible-only no \
  --branch-length original --evolution-model brownian -o "$work/all.tsv"
python -m nwkit regress-scan --tree "$work/species.nwk" --data "$work/labels.tsv" \
  --foreground fg --mode reconciled --response-contrasts "$work/all.tsv" \
  --responses y --null-model pic-sign --copy-aggregation directional \
  --seed 7 --replicates 9999 --outfile "$work/summary.tsv" \
  --components-out "$work/components.tsv" --clades-out "$work/clades.tsv" \
  --audit "$work/audit.jsonl"
```

Supply the **unfiltered** direct reconciled Brownian table with original
positive lengths and exact, unreplicated observations. Keep all internal
nodes, including excluded speciations, duplications, unresolved and
unmapped events. Each selected family and trait must contain one complete
rooted binary gene hierarchy and **at least one eligible complete
speciation** somewhere in it. A missing internal child, duplicate PIC,
inconsistent clade hash, partition, lineage, mapping or contrast fails the
scan. Contrast and reconciliation gene branch IDs must each follow
level order from root 0. Sister order can differ between the two runs.
Species branch IDs must be in range for the supplied tree, with 0
reserved for its root. Clade hashes identify nodes across runs.
The reader checks automatic LCA and species-overlap event calls against
the descendant mappings. An eligible speciation requires mapped tips
throughout its subtree. An internal NHX annotation can still be unmapped.
Only NHX annotations can specify transfers. Exclusion reasons must match
the mapping and event status. For example, a mapped, resolved duplication
has `reason=event_not_speciation`. An unmapped duplication keeps the
mapping failure reason and stops the path. For mapped NHX speciations,
the scan checks exclusions against the exported daughter species sets.
For example, two eligible daughters establish that every tip below their
parent is mapped. If their species sets fall on opposite sides of the
parent species split, the speciation must be eligible, even with partial
coverage. Species counts alone cannot establish this because a conflicting
tip annotation can invalidate a mapping while leaving the counts intact.

For `pic-sign`, each `standardized_contrast` must equal
`raw_contrast / sqrt(contrast_variance)` in double precision. Where both
daughters have rows, subtracting their ancestral estimates in numerator
minus denominator order must reproduce the parent raw contrast exactly.
Rounding these fields can break ties and change the global P-value.
Pass the producer DataFrame directly or read the TSV as text with
`dtype=str, keep_default_na=False` as in the Python example above.

With just one internal daughter, a finite tip value
must reproduce the signed raw contrast within floating-point rounding.
With two tips, the reader rejects differences incompatible with the
floating-point spacing near the ancestral estimate, allowing for rounding
and changes in spacing. The parent estimate must lie between the two
daughter values up to rounding. Selected traits in a family must agree
on splits, event metadata and variances. Where ancestral weights can be
inferred, their intervals must overlap across traits. The reader rounds
these bounds outward to allow for very small weights. Each contrast
variance must be at least twice the smallest positive double, since both
daughter edges have positive lengths. The scan also checks inherited
Brownian variance bounds up to rounding. With adjusted daughter variances
$a,b$, a split contributes $ab/(a+b)$ to its edge above, in addition to
the positive original length. The reader rounds the inherited lower bound
down at each split to allow for accumulated rounding along long duplication
paths. These checks detect contradictions in the exported fields.
The table alone cannot establish whether a whole family
or trait was omitted, recover unexported tip values or mappings, or verify
the original branch lengths and NHX annotations independently.
Use the same catalog planning rules as above.

#### Trace a retained path

For each maximal foreground clade, take **every** eligible complete
speciation PIC at its parent species split as an anchor. Orient its
standardized value $Z$ toward the foreground gene daughter. Starting there,
expand both children of each consecutive resolved duplication mapped to
the foreground clade and spanning that same species set. Stop at a
collapsed event boundary, a speciation, a leaf or any other nonqualifying
node. Both children must
retain the full foreground set, as recorded in their
`descendant_species_taxa`. A single gene leaf can cover only a singleton
species. Loss on one side ends the path at the unsplit subclade.
The terminal candidate can therefore be a tip or an internal clade.

For $d$ traversed duplications let $z_j$ be each standardized PIC and
$u_j$ be $+1$ on its numerator branch and $-1$ on its denominator branch.
The signed path score in trait units is

$$
L=\frac{Z+\sum_{j=1}^d u_j z_j}{\sqrt{1+d}}.
$$

The scan normalizes before rounding an otherwise overflowing sum. A final
score outside floating-point range fails the scan. The score combines
standardized changes. Its sign can differ from the sign of
a raw tip versus sister expression difference. At $d=0$ the score is $Z$.
In the example the A anchor has
$Z=0$ and the duplication PIC is $18/\sqrt{2}$. A1 supplies positive
support 9 and A2 supplies negative support 9.

For each sign $s$ keep only the largest strictly positive $sL$ per
anchor, breaking exact ties by smallest terminal `gene_clade_id`. Apply
the [directional or adaptive rule](#choosing-a-copy-aggregation) to those
anchor maxima, separately per clade and sign. Adaptive scoring uses the
same compensated prefix sums for the observation and every draw. The
exact prefix comparison determines the reported contributors, even when
prefix scores round alike. Descendants of one anchor can contribute at
most once per sign. An uncovered clade contributes zero
in both directions. Even if no foreground clade is covered, the pair stays
in the catalog with global P-value one.

## Choose a null model

The three nulls condition on different data and test different hypotheses.

### PIC sign randomization

Under `pic-sign`, conditional on all PIC magnitudes and the fixed design,
the joint distribution must be invariant to flipping any subset of used
PICs. Equivalently, distinct nonzero PICs have independent fair signs.
This tests directional alignment conditional on the observed magnitudes.
The CTMC label-association question instead concerns where the labels
occur given the trait panel. A large magnitude by itself can be common
under sign randomization. Gene-tree error, noisy reconciliation, incorrect
branch lengths or rate variation can induce dependence between PICs.
Correlated PIC signs or common group effects can inflate false positives.
Selection of the design or panel using observed signs can also invalidate
the test.

For each family and trait, order the $m$ distinct used anchor and duplication
PICs by ascending `gene_clade_id`, including zero PICs. Each pattern assigns
one multiplier per PIC, shared by **every** path through it. Terminal scores
are dependent and never flipped separately. Repeat the path and copy search
over clades, signs and sizes. Globally negating a pattern exchanges the two
directional results exactly, so only one search per pair is needed.

Let $R$ be `--replicates`. The budget of $R+1$ includes the unchanged
observation (all multipliers $+1$). NWKIT chooses the panel automatically.

- **Exact** when $2^m \le R+1$. Use all $N=2^m$ patterns once each,
  independent of seed. Without foreground coverage, $m=0$, $N=1$ and
  the global P-value is one. The workflow above has four coordinates,
  including the zero anchor, and uses 16 patterns.
- **Paired** otherwise. Use $N=2\lfloor(R+1)/2\rfloor$ patterns. Keep
  the observation and its global negative. Restart `rng = numpy.random.default_rng(seed)`
  for each family and trait. Draw `rng.integers(0, 2, size=(N//2 - 1, m)) * 2 - 1`
  in bounded row blocks and include each vector and its global negative.
  These additional antipodal pairs are sampled independently with replacement.
  Keep duplicates, including repeats of the observed pair. With $R=1$ or
  $2$ only the observed pair fits. At fixed seed and design, increasing
  the paired budget preserves earlier draws. On reaching the exact budget,
  enumeration replaces sampling entirely.

Under sign invariance, the observed antipodal pair and the sampled pairs
are exchangeable. Rank **all** $N$ rows together. Opposite patterns have
identical minimum ranks across the two signs. This preserves tail ties and
makes the global P-value a multiple of $2/N$ for $m>0$, even though raw
component ranks have spacing $1/N$. Zero PICs, repeated patterns and tied
scores can make the attainable grid much coarser. Increasing the budget
cannot refine an exact panel.

The [joint minP calibration](#from-scores-to-a-catalog-decision) covers the
search over both directions and all prespecified sizes. BH and BY apply to
the joint catalog of global family and trait tests. They give no per-copy,
terminal or clade inference. Testing additional nulls, aggregations,
foregrounds or unrelated methods and reporting the most favorable result
requires separate multiplicity planning.

### Independently targeted copies

Use `--mode reconciled --null-model copy-match` when separate data can
specify **which clades and which copies** to compare before examining
the test contrasts. This is a fixed test of relative deviations between
sisters after duplication. It can be used with as few as two maximal
foreground clades. For a search using the response itself, see
[the PIC sign scan](#post-speciation-duplication-scan).

Supply the same full, unrounded PIC table as for `pic-sign`. Add a
`--copy-targets` TSV with exactly these columns, optionally including
`priority`. In Python pass the same table as the `copy_targets` DataFrame,
with string identifiers. Keep leading zeros and literal labels.

| Column | Meaning |
|---|---|
| `tree_id`, `trait` | Match each family and response in the selected contrast table. |
| `branch_clade_id` | Stable clade ID of a maximal foreground species clade. Use at least two distinct clades per pair. |
| `terminal_gene_clade_id` | Stable gene clade ID reached through one or more retained duplications after the speciation anchor. |
| `priority` (optional) | Finite external score. Largest wins within a clade, with ties broken by smallest terminal ID. Without this column provide exactly one terminal per targeted clade. |

For instance, use a separate experiment to rank daughters by log expression
in digestive tissue minus log expression in photosynthetic tissue. Fix the
ranking rule, inclusion criteria and clades before testing. Derive the
species IDs from the species tree and map candidate genes to the terminal
`numerator_clade_id` or `denominator_clade_id` at a retained duplication
in the gene table. The [retention rules](#trace-a-retained-path) apply.
A terminal may represent several genes. Supply its priority once.
Every listed candidate must be valid, including candidates that lose.
Omitting a clade excludes it from this test. Testing multiple rankings
or target sets and keeping the lowest P-value needs additional correction.

```sh
python -m nwkit regress-scan --mode reconciled --null-model copy-match \
  --tree species.nwk --data labels.tsv --foreground fg --responses y \
  --response-contrasts all.tsv --copy-targets targets.tsv \
  --outfile summary.tsv --components-out components.tsv --clades-out clades.tsv
```

Use the default support settings. Omit copy aggregation, copy conditioning,
strata, covariates and partial conjunction options. This analytic method
ignores the simulation seed and replicate count.

#### Statistic and null hypothesis

For each chosen terminal take the raw PIC at its **immediate parent
duplication**, oriented toward the terminal. Divide by the square root
of the speciation anchor's contrast variance to get $X_i$. The anchor
provides a common reference within a lineage. Its observed contrast does
not enter the score. A high score may reflect a decrease in the other
daughter. Read the magnitudes as well as the test result. Even very small
deviations can match, whereas unequal large deviations can fail.

The null allows **at most one arbitrary clade**. Conditional on the
design and external selection, the other scores must be independent
centered normals of arbitrary scales and independent of the arbitrary
clade. Independent mixtures of centered normals also satisfy the bound.
Independence of the selector under this null is a scientific assumption
that NWKIT cannot verify. Even disjoint samples may share gene-specific
bias, correlated biology or batch effects. Reusing the response to choose
copies, rounding, shared errors or an incorrect reconciliation can invalidate
the test.

All $k$ scores must have the same strict sign. Otherwise the ratio is
reported as zero and $P=1$. For matching signs set
$r=\min_i |X_i|/\max_i |X_i|$. Condition on the arbitrary clade's score
$x$ (choose any fixed clade if all are null). To attain a ratio of at
least $r$, every other score must have the sign of $x$ and magnitude in
$[r|x|, |x|/r]$. Thus no extra choice of direction remains. For a null
score of standard deviation $\sigma$, the probability of this interval
is $\Phi(h)-\Phi(qh)$ with $q=r^2$ and $h=|x|/(r\sigma)$.
Maximizing over the unknown scale by setting the derivative to zero gives
$h_* = \sqrt{-2\log(q)/(1-q^2)}$. Independence bounds the tail by

$$
P = [\Phi(h_*)-\Phi(qh_*)]^{k-1}.
$$

The bound is nonincreasing in $r$ because the intervals shrink.
For numeric safety the reported P-value has a floor of $10^{-12}$.
Ratios within $10^{-12}$ of one return $P=1$ as a conservative tie guard.
This does not correct for generally discretized inputs. A rejection gives
evidence against the stated null. It cannot establish a shared function,
identify the changing daughter, or count independent gains.

#### Fixed-test outputs

The summary gives `num_targets`, `direction` (positive, negative or none),
`match_ratio` and the analytic bound `p_global`. The standard planned
catalog and BH/BY columns apply across family and trait pairs.
There is one component per pair with `k`, `direction`, `statistic` (the
ratio) and `calibrated_p` (the bound). The clade table has one row per
targeted clade with species, anchor, duplication and chosen terminal IDs,
a JSON array of terminal gene names, `num_candidates`, winning `priority`
(empty when omitted), `oriented_raw_contrast`, `scale` and `score`.
These rows carry no individual error control.

### Conditional CTMC

The default `--null-model conditional-ctmc` holds the tree, continuous
traits and nuisance variables fixed. It uses
[`ConditionalBinaryNull`](PHYLOGENETIC_REGRESSION.md#conditional-randomization-of-binary-traits)
to sample binary tip labels with exactly the observed numbers of positive
tips and maximal positive clades. It uses that sampler's default stationary
two-state mixture, with total rates 0.25, 1, 4 and 16 per mean root-to-tip
length crossed with stationary positive probabilities 0.2, 0.5 and 0.8.
The 12 equal prior masses are reweighted by the probability of the
conditioning event. A draw uses one model for the entire tree.

An optional complete binary `--strata` column directly conditions the sampler
on the positive count in each group. It also enters every tip regression and
reconstruction as a nuisance column. There is no such fit in reconciled mode.
Do not list it again in `--covariates`.
Continuous covariates adjust the scores only. The validity assumption is that,
conditional on the fixed data and counts under the null, the observed labels
follow this same law. Residualizing against covariates alone cannot ensure
exchangeability under biased sampling or an incorrect foreground model.

Every draw gets its own maximal clades, the corresponding joint fit,
conditional stem scores or oriented PICs, and a complete sign-and-size scan.
Duplicate label patterns retain full multiplicity. For stem scores the nuisance fit depends
only on the fixed continuous data, so a given stem reconstruction can be
reused wherever that stem recurs.

This reuse has a statistical consequence. Suppose the strongest positive
stem score is on a particular edge. For the positive $k=1$ component,
every label draw containing that same maximal clade reaches at least the
observed score. Frequent recurrence of the clade can therefore limit
evidence for a single strong increment even with many draws. Joint clade
effects can change when the other foreground indicators change.

### Parametric bootstrap

`--null-model parametric-bootstrap` holds the observed labels, clades and
covariates fixed. Under the null $y=X\beta+\sigma Lz$ with independent
standard normal entries in $z$, the fitted null generates
$y^*=X\widehat\beta_X+s_X Lz^*$. If $Q_\perp$ spans the orthogonal
complement of $L^{-1}X$, then
$Q_\perp^\top L^{-1}y^*=s_X Q_\perp^\top z^*$.
The nuisance mean vanishes and the same positive scale multiplies the
estimate and its refitted scale. NWKIT therefore simulates standard Gaussian
innovations once and uses the resulting studentized null statistics for
all responses. The nuisance and fitted variance are specific to the score
being computed. Only the draws are shared, and each response enters its own
pool. Use an ordinary numeric covariate for group adjustment with fixed
labels.

Positive rescaling of a response leaves the studentized scan unchanged.
Negating it exchanges the observed directions. A finite sample of Gaussian
innovations need not be symmetric, so a sign reversal can change the
bootstrap P-value at a fixed seed. In a conditional scan it reverses the
scores for every label draw together.

This pivotal argument requires the correct Brownian covariance up to a
common rate per response and a correctly specified Gaussian mean model.
Trait-dependent choice of foreground, measurement error, heteroscedasticity,
non-Brownian evolution or uncertain topology can invalidate the interpretation.

## From scores to a catalog decision

The following rank calibration applies to resampling methods. For
`copy-match`, use the [analytic bound](#statistic-and-null-hypothesis)
directly in the catalog adjustment.

1. Let $N$ be the actual pool size including the observation $b=0$.
   For `pic-sign` use the exact or paired panel above. Otherwise $N=B+1$
   for $B$ retained draws. Use each pair's own pool for every rank and
   minimum below.
   For each sign $s\in\{+1,-1\}$ and requested size $k$, set
   $T_{b,s,k}=\max(0,\operatorname{kth\ largest}_j\,sS_{b,j})$
   for a single signed score. With `directional` or `adaptive` take
   the $k$th largest clade support in the **separate array for each sign**.
   Both signs may have positive support on the same edge. The CTMC copy
   search can cache results for fixed PICs. The PIC sign scan repeats the
   copy search in each draw. All rules use the same joint ranks below.
   A zero statistic has upper-tail probability one. A largest-score scan
   at $k=1$ and broad directional support at larger $k$ can favor
   different responses.
2. For every row and component $a=(s,k)$, calculate the inclusive rank
   $r_{ba}=\#\{i:T_{ia}\ge T_{ba}\}$. Each comparison includes the focal
   row and the observation, also when ranking simulated values. For numerical
   ties a threshold $t$ admits values down to
   $t-64n\epsilon\max(1,|t|)$, where $\epsilon$ is double precision
   machine epsilon. For reconciled PICs use $t-64n\epsilon|t|$ instead,
   including for absolute extremes and membership boundaries, so that
   changing trait units preserves ties. Duplicates and ties thus contribute to the tail.
3. Form one minimum $m_b=\min_a r_{ba}$ per row across **both** signs
   and **all** sizes. Write $F(r)=N^{-1}\#\{b:m_b\le r\}$.
   Component `raw_p` is $r_{0a}/N$, `calibrated_p` is $F(r_{0a})$
   and `p_global` is $F(m_0)$. The latter is the smallest calibrated
   component P-value. This is the inclusive rank of the observed minimum
   within the pool. No extra pseudocount is added.
   The component calibration uses the global null. It does not test
   whether $k$ true effects exist.
4. For $M$ planned responses apply BH and BY to `p_global`. Keep each
   pair's own denominator in this joint catalog even when pool sizes differ.
   For the selected rule let $h=1$ for BH or $h=\sum_{i=1}^{M}1/i$ for BY.
   With the global P-values sorted in ascending order, take the largest
   $r$ for which $p_{(r)}\le\alpha r/(Mh)$. The catalog cutoff is
   $\alpha r/(Mh)$, or zero if there is no such rank. BH needs independent
   or suitably positively dependent null P-values. BY allows arbitrary
   dependence given valid marginal null P-values. Shared draws and
   correlated traits can induce dependence. In mixed catalogs the stated null
   law must still hold for each true null.
   The calculation uses integer rank counts until the final division and
   exact harmonic sums for up to 64 planned responses. Larger families use
   the digamma identity $h=\psi(M+1)+\gamma$ without allocating rows for
   omitted tests. An adjusted P-value equal to the requested level passes.
   When converting back to the unadjusted scale the cutoff includes the
   last accepted rank even if floating-point rounding would exclude it.
5. For each rejected response choose the **largest** tested $k$ with
   at least one `calibrated_p` at or below that same catalog cutoff. Keep
   every passing direction at that size and every clade reaching its
   observed threshold, including boundary ties. Reported membership can
   exceed $k$, especially with opposing signs. No passing component means
   no selected size or clades. This rule also applies to explicit size lists.

The grid spacing `p_resolution` is $1/N$. The smallest global P-value
attained by any row in this particular pool is
`minimum_attainable_p` $=F(\min_b m_b)$. It can be much larger because
several directions, sizes or duplicate rows share the smallest rank.
Compare both with $\alpha/(Mh)$ when planning whether a single response
can pass. More discoveries can raise the step-up cutoff. For example, with
an unfiltered CTMC or bootstrap pool and
100 planned responses, BH at 0.05 has first cutoff 0.0005. Even the raw
grid needs at least 1,999 draws to reach it. The BY first cutoff is about
0.00009639. **The default 9,999 draws give spacing 0.0001, so one
discovery alone cannot pass BY in that catalog.** Even 10,374 draws,
the first budget with sufficiently fine spacing, may fall short once
the search and ties are taken into account. Increase the budget for
precision and examine Monte Carlo stability near the cutoff using a
prespecified protocol. The analytic `pc_` results have no draw grid.

The historical defaults were 999 draws and support sizes starting at 1.
Those settings can be limiting even with nine responses. In a
[fixed-label simulation](../validation/REGRESSION_SCAN.md) with ten strong
concordant shifts, the branch-change scan rejected in all 1,000 trials at
the single-response 0.05 level. BY at 0.05 rejected that response in just
19 of the same trials. Plan the draw budget with the number of components
and the catalog adjustment in mind.

## Read the results

See [fixed-test outputs](#fixed-test-outputs) for the separate
`copy-match` schema. The tables below describe resampling methods.

| Destination | Columns and interpretation |
|---|---|
| `-o/--outfile`, default stdout | One row per `response` in input request order. `foreground`, `covariates`, `strata`, `mode`, `evolution_model`, `null_model`, `num_tips`, `num_positive_tips`, `num_clades` and `support_sizes` describe the design. |
| Same summary | `replicates` is the requested draw budget. `seed`, `pool_size`, `p_resolution`, `minimum_attainable_p`, `planned_responses`, `alpha` and `adjustment` describe calibration. `pooled_coefficient`, `pooled_standard_error`, `pooled_statistic`, `pooled_df` and `pooled_p_value` are the conventional comparison. |
| Same summary | `min_p` is the smallest raw component P-value before calibration. Use `p_global`, `p_bh` and `p_by` for inference. `catalog_cutoff` and `catalog_reject` use the selected rule. `selected_k`, `selected_directions`, `num_selected_clades` and the sorted `selected_positive_ids` and `selected_negative_ids` describe the selected support. Absent sizes and lists are empty. |
| Summary only with `--partial-conjunction K` | `pc_k` and `pc_method` are the prespecified count and method. `pc_p_positive` and `pc_p_negative` test each direction. `pc_p` combines directions. `pc_bh`, `pc_by` and `pc_reject` apply to this separate family. `pc_positive_lower_bound` and `pc_negative_lower_bound` are simultaneous Holm lower bounds on coefficient counts. |
| `--components-out` | One row per `response`, `direction` and `k`, with `statistic`, `raw_p`, `calibrated_p`, `is_min_p` (all raw minima), `passes_cutoff` and `selected` (broadest passing size). |
| `--clades-out` | One row per `response` and `branch_clade_id` with `descendant_taxa`, `num_descendant_taxa`, `stem_length`, `estimate`, `scale`, `df`, `score`, `selected` and `boundary`. For methods with one signed score its sign matches the selected summary list. |

In reconciled mode, all three tables add `tree_id` and use the trait as
`response`. Families sort by ID and traits follow request order.
`num_covered_clades` in the summary counts observed clades with at least
one candidate. The pooled fields and clade `estimate`, `scale` and `df`
are blank. Clade rows add the parent `species_event_id`, `covered`,
`num_candidates`, `opposite_sign_tie`, `winning_gene_clade_ids` and
`winning_lineage_clade_ids`. For `extreme` these two comma-separated lists pair by
position in sorted gene ID order and include all tied extremes, even
when their directions conflict. Zero coverage gives empty lists,
`num_candidates=0` and zero support.

With [coverage conditioning](#conditioning-on-coverage), all three tables
add `copy_conditioning`. The summary adds `num_candidates`, the sum of the
observed clade counts, and `retained_replicates`, the number of matching
random draws. For each pair, `pool_size` is `retained_replicates` plus one
and `p_resolution` is its reciprocal.

With `mean`, `directional` or `adaptive`, all three tables add
`copy_aggregation`. The following fields describe the observed search.

- Clade rows report `positive_score` and `negative_score` as nonnegative
  magnitudes. Read `selected_positive` with `positive_score` and
  `selected_negative` with `negative_score`. Both can be selected. For a
  signed negative value negate `negative_score`. The single `score` and
  `winning_*` fields are blank for `directional` and `adaptive`. For `mean`
  they give the signed mean and all inputs, even if they cancel.
  `opposite_sign_tie` applies only to `extreme` and is otherwise blank.
- `num_positive_candidates` and `num_negative_candidates` count strictly
  signed PICs before aggregation. `num_candidates` also includes zeros.
  `num_positive_copies`, `positive_gene_clade_ids` and
  `positive_lineage_clade_ids` describe the contributors to positive
  support. Replace `positive` with `negative` for the other direction.
  Each pair of comma-separated lists matches by position in ascending
  gene ID order. Zero support has count zero and empty lists. A nonzero
  mean uses all inputs for the direction of its sign.
- `positive_boundary` and `negative_boundary` mark membership at each
  selected threshold, including ties. `selected` and `boundary` are the
  respective unions over directions. Summary `num_selected_clades` counts
  distinct clades even when an ID appears in both summary lists.
- Selected component rows give the direction and its $k$th score in
  `statistic`. `selected_clade_ids` lists all member branch clade IDs in
  sorted order. `selected_copy_counts` gives one count per ID in that
  order. Split the paired, comma-separated `selected_gene_clade_ids` and
  `selected_lineage_clade_ids` into consecutive groups of those lengths
  to recover each clade's contributors. All four lists are empty on
  unselected components.

Only `pic-sign` adds summary fields `pic_sign_method` (`exact` or `paired`)
and `num_signs` ($m$). `replicates` stays at the requested $R$. For each
pair `pool_size` reports the actual $N$ and `p_resolution` is $1/N$.
Clade `num_candidates` counts matching speciation anchors.
`num_positive_candidates` and `num_negative_candidates` count anchors with
strictly positive support for that direction before aggregation. The
`*_gene_clade_ids` and `*_lineage_clade_ids` above still describe contributing
**anchors**. Only this null adds the following clade fields.

- `num_path_candidates` counts all terminals across anchors, including one
  for each unexpanded anchor. `num_expanded_anchors` counts anchors with at
  least one traversed duplication.
- `positive_terminal_gene_clade_ids` lists the actual chosen terminal gene
  clade IDs, comma-separated in the same order as `positive_gene_clade_ids`.
  `positive_terminal_gene_taxa` is a JSON array of arrays of sorted gene
  labels, one array per terminal in that order. Replace `positive` with
  `negative` for the other direction. No support gives an empty ID field
  and `[]` for grouped taxa.

Tables use UTF-8 TSV with headers. Other reported taxa are sorted and CSV-quoted
within their cell. Only one of `--tree`, `--data`, `--copy-targets` and
`--response-contrasts` can own stdin (`-`).
Both auxiliary outputs require file paths. Files, inputs and the optional
`--audit` JSONL log must resolve to distinct destinations. The three result
tables are staged together. A handled serialization, installation or stdout
error rolls the files back. The audit distinguishes planned and committed
outputs. This cannot retract emitted stream bytes or guarantee multi-file
recovery after a system crash.

## Practical limits

All modes use one species tree with a 2,000-tip limit. The CTMC pruning
tables, particularly with binary strata or a highly unbalanced tree, can be
the practical limit well below that. A CTMC root table above 512 MiB or an
estimated single-response scan workspace above 512 MiB fails before the
corresponding allocation. These checks are separate from total memory use.

The sampler streams label blocks. The scan stores integer clade patterns
and batches distinct joint fits over designs and responses. With $J$
tested sizes, the bootstrap shares a $B\times2J$ statistic matrix.
Conditional memory for the draw pool scales with $B(g+J)$ for a single
response plus bounded batches. Reconciled mode processes the draw pool
one family and trait at a time. The CTMC scan caches edge scores and
contributing IDs. The PIC sign scan stores the sign-by-size statistics
across draws and limits path and adaptive copy calculations to bounded
blocks. Its workspace check includes temporary arrays for ranking tied
scores and conservatively uses the requested budget even when the panel
is smaller. An unrepresentable aggregate fails the scan. The hybrid
test uses one $m\times m$ correlation matrix shared across responses.

For conditional clade effects, each distinct draw pattern needs
$\min(g,2J)$ doubles per response in the batch. When the two directions
share enough order statistics, the scan stores the sorted signed scores
and expands both tails one response at a time. The batch buffer uses up
to 32 MiB or the space for one response, whichever is larger.

Across batches the scan caches up to 64 MiB of joint design arrays.
If the expanded weights and bases would exceed this budget, it keeps
the thin SVD bases and smaller right factors and rebuilds the weights
as needed. Designs beyond the cache are factored again in each batch.
Every fit still gets its own residual variance check. Duplicate draws
retain their full multiplicity in the ranks. If several fits fail, the
scan rechecks the affected batches in the original order using the same
draws so that it reports the same first error.

Additional memory is needed for the tree
covariance, conditioning tables, inputs and result rows. No scan allocates
a full draw-by-tip-by-response cube. Fix the seed, draw budget, tree, inputs
and software versions for reproduction.

## Reproduce the focused checks

From an environment that passes the [development preflight](../../DEVELOPMENT.md),
run the scan tests, including slow cases, with the CLI contracts and static
checks.

```console
python tools/check.py quick -- -rs -m "slow or not slow" tests/test_regression_scan*.py tests/test_cli.py tests/test_cli_contracts.py tests/test_interface_conventions.py
```

The small reference cases compare hybrid tails with dense GLS, enumerate
subset variance bounds and check that Holm counts and scan results stay
fixed. Reconciled cases use real producers and compare ranks against
direct counts over the observation and retained draws. They also exercise
unequal pool sizes in a joint catalog, observation-only pools,
exhaustive copy subsets, opposing support on one edge, mixed sisters,
paralog ties, missing coverage, multiple families,
corrupted tables and staged output rollback. The PIC sign cases trace
nested paths from both daughters, compare exact and antipodally paired
panels with explicit path formulas and exhaustive anchor subsets, and
check terminal provenance and catalogs with different denominators.
They also check that cancellation preserves small contributions and that
constant support across thousands of anchors yields a global P-value of one.

See the [ten-clade simulation study](../validation/REGRESSION_SCAN.md)
for null rejection, power, localization and resolution under specific
generating assumptions. Validate designs and effect sizes representative
of the intended study before using the scan for inference.

### Time a synthetic conditional scan

The comparison below used the same 101-tip tree, six foreground pairs
and four foreground singletons in both builds. It timed the whole
`regress_scan` call with no covariates and the default conditional CTMC
clade-effect scan. Input generation, imports and TSV serialization were
outside the timer. The baseline was the initial scan implementation
before the optimization (SHA-256 prefixes `d084926d0b32` for
`regression_scan_null.py` and `20f7a8ee2c35` for `regression_scan_model.py`).

| Responses | Draws | Before (s) | After (s) | Peak RSS before / after (MiB) | Matching TSV SHA-256 prefix |
|---:|---:|---:|---:|---:|---|
| 4 | 199 | 0.0755 | 0.0756 | 215 / 210 | `e9f01e3d04fe986a` |
| 128 | 9,999 | 3.0065 | 1.9955 | 326 / 325 | `71bb7f03dad817f0` |

These are medians on macOS arm64 with Python 3.14.7, NumPy 2.5.5,
SciPy 1.17.1 and pandas 3.1.2. Large-scan throughput increased from
43 to 64 responses per second. The small-case times and process peak
memory varied within overlapping ranges. In a separate profile of the
large case, cumulative time in SVD fell from 1.40 to 0.54 seconds.

Run this block from each source root using the same environment. Discard
the first time for each size and compare the next three. Each line gives
responses, draws, seconds, process peak RSS (bytes on macOS, KiB on Linux)
and the SHA-256 of the three concatenated TSVs. Check the full digest
across all runs for each size. Software or BLAS changes can affect the
last digits of floating-point output.

```sh
bench=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
cat > "$bench/scan_bench.py" <<'PY'
import hashlib, resource, sys, time
import numpy as np
import pandas as pd
from ete4 import Tree
from nwkit.regression_scan import regress_scan

width, draws = map(int, sys.argv[1:])
names = [f"t{i:03}" for i in range(101)]
nodes = names
while len(nodes) > 1:
    pairs = zip(nodes[::2], nodes[1::2])
    odd = nodes[-1:] if len(nodes) % 2 else []
    nodes = [f"({a}:1,{b}:1)" for a, b in pairs] + odd
tree = Tree(nodes[0] + ";")
columns = [f"y{i}" for i in range(width)]
values = np.random.default_rng(41).normal(size=(101, width))
data = pd.DataFrame(values, columns=columns)
data["leaf_name"] = names
data["fg"] = 0
data.loc[0:36:4, "fg"] = 1
data.loc[1:21:4, "fg"] = 1

start = time.perf_counter()
result = regress_scan(tree, data, responses=columns, foreground="fg",
                      replicates=draws, seed=7)
elapsed = time.perf_counter() - start
peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
assert (result.summary.num_positive_tips == 16).all()
assert (result.summary.num_clades == 10).all()
digest = hashlib.sha256()
for table in (result.summary, result.components, result.clades):
    digest.update(table.to_csv(sep="\t", index=False).encode())
print(width, draws, round(elapsed, 4), peak, digest.hexdigest())
PY
for run in 0 1 2 3; do
  PYTHONPATH="$bench" python -B -m scan_bench 4 199
  PYTHONPATH="$bench" python -B -m scan_bench 128 9999
done
```

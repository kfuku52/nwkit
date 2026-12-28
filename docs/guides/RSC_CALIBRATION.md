# Cross-fitted covariance calibration for RSC slopes

Use `nwkit.rsc_calibration.crossfit_rsc` when a panel of families can
inform two shared variance ratios more reliably than a single family.
Each family keeps its own slope and residual scale. Each fold gets its
ratios from all families **outside** that fold. Both reported t tests
are approximate. This opt-in Python analysis leaves `regress` unchanged.

## Try a synthetic matched panel

This example uses one reconciled design with missing species in different
copies. It draws independent contrast responses on that design, with
different slopes and scales. For an analysis, construct each family's
own [validated design rows](RSC_EVENT_SUPPORT.md) from its original inputs.

```python
import numpy as np
import pandas as pd
from ete4 import Tree
from nwkit.contrast import build_contrast_table
from nwkit.reconcile import build_reconciliation_table
from nwkit.rsc_calibration import crossfit_rsc
from nwkit.rsc_matched import MatchedPredictor
from nwkit.speciation_support import rsc_design_rows

tree = Tree("(((A:1,B:2):3,C:2):2,(D:1,E:3):4);", parser=1)
gene = Tree(
    "(((A1:1,C1:1):1,(D1:1,E1:1):1):1,((B2:1,C2:1):1,(D2:1,E2:1):1):1);",
    parser=1,
)
values = dict(A=12, B=-7, C=0, D=3, E=-1)
species = build_contrast_table(tree, {"x": values}, tree_id="species")
mapping = {tip: tip[0] for tip in gene.leaf_names()}
rec = build_reconciliation_table(gene, tree, mapping, tree_id="template")
genes = build_contrast_table(
    gene,
    {"y": dict(zip(mapping, range(len(mapping))))},
    tree_id="template",
    event_type="speciation",
    speciation_coverage="any",
    reconciliation_by_id={r["gene_clade_id"]: r for r in rec.to_dict("records")},
)
rows = rsc_design_rows(
    genes,
    species,
    "y",
    "x",
    coverage_policy="matched",
    matched_predictor=MatchedPredictor(tree, values),
)
x = rows.x.to_numpy()
E = pd.get_dummies(rows.species_event_id, dtype=float).to_numpy()
Z = x[:, None] * pd.get_dummies(rows.lineage_clade_id, dtype=float).to_numpy()
C = np.diag(rows.q / rows.q.median()) + 0.8 * E @ E.T + 0.04 * Z @ Z.T
rng = np.random.default_rng(314)
families, folds, groups = {}, {}, {}
for i in range(60):
    name = f"family{i}"
    groups[name] = i // 2
    folds[name] = groups[name] % 3
    noise = np.linalg.cholesky(C) @ rng.normal(size=len(rows))
    y = (i % 2) * x + (1 + i / 60) * noise
    families[name] = rows.assign(tree_id=name, y=y)

result = crossfit_rsc(families, folds, groups=groups)
assert (result.n_training_families == 40).all()
print(result[["fold", "event_ratio", "lineage_ratio", "coefficient", "p_value"]].head())
gls = crossfit_rsc(families, folds, groups=groups, estimand="common")
assert (gls.degrees_of_freedom == len(rows) - 1).all()
```

## Inputs and results

`crossfit_rsc(families, folds, *, estimand="event-average", null=0.0,
confidence_level=0.95, groups=None)` returns a DataFrame indexed by
`family` in input order. The null is a finite slope in original units.
The confidence level must lie strictly between zero and one.

- Map nonempty family names to separate single-family frames. Supply one
  response per family and the same fixed, exact numerical predictor,
  species tree, daughter orientation, predictor units and coverage policy
  throughout. Use `matched` for row-specific observed species sets.
  `complete` and `any` also work. Keep all eligible rows, including
  singletons and zero predictor contrasts.
- Each frame needs at least three rows with finite raw `x` and `y`,
  positive evolutionary variance `q`, `species_event_id` and
  `lineage_clade_id`. Keep the original `rsc_design_rows` metadata.
  When supplied, `tree_id` must be unique across families, `gene_clade_id`
  unique within family, and `predictor_tree_id`, `predictor` and
  `coverage_policy` consistent across frames. Labels alone cannot verify
  the original tree or trait values.
- Use only the design columns and no DataFrame attributes. Sampling
  covariance, replicate uncertainty and errors in variables are unsupported.
  Check this **before** making rows. The producer leaves response sampling
  covariance separate, so its absence from a frame cannot establish that
  measurement error is negligible. Never fold a sidecar into `q`.
- Set `folds` in advance, mapping every family to one of at least two
  nonempty folds. Use integers or nonempty strings. Assign related
  families to the same fold. Optional `groups` maps every family to a
  group label of either type and rejects any group split across folds.
  Give unrelated singletons their own group labels. Include families
  independently of significance, estimated effects and residuals.

Read `coefficient`, `standard_error`, `statistic`, `degrees_of_freedom`,
two-sided `p_value`, `ci_lower` and `ci_upper` with `estimand`, `null` and
`confidence_level`. Check `fold`, `n_training_families`, `event_ratio`
and `lineage_ratio`. The flags `event_boundary` and `lineage_boundary`
mark fitted zeros. `few_training_families` marks fewer than 20 training
families, a descriptive threshold only. The [support warnings](RSC_INFERENCE.md),
counts and `max_design_share` describe the raw event design even for GLS.
They do not measure independent replication or determine degrees of freedom.

## What the training folds estimate

Condition on each family's design and assume
$y_f \sim N(\beta_f x_f,\sigma_f^2 C_f)$ through the origin, with
unrestricted $\beta_f$, positive $\sigma_f^2$ and shared $a,b\geq 0$.
Suppressing the family subscript, the shape is

$$
C = \operatorname{diag}(q/\operatorname{median}(q)) + a EE^T + b ZZ^T.
$$

$E$ indicates species events. $Z$ indicates lineages multiplied row by
row by **raw signed** $x$. Thus $a$ is the event intercept variance ratio
and $b$ the lineage slope variance ratio. Both include contributions to
the diagonal, even for groups of size one. The median is within family.
Multiplying every predictor by $c\ne0$ divides slopes by $c$ and $b$ by
$c^2$. Multiplying all of a family's `q` values by a positive constant
leaves its shape unchanged.

Take an orthonormal basis $H$ for the complement of $x$ and put
$d=n-1$, $r=H^Ty$, $M=H^T C H$. Projecting removes $\beta_f$.
The direction $r/\|r\|$ is independent of the scale parameter.
Integrating the Gaussian density over radius gives a directional density
proportional to $|M|^{-1/2}(r^TM^{-1}r)^{-d/2}$ up to data-only factors.
For each fold minimize the sum over training families of

$$
\log |M| + d\log\!\left(\frac{r^TM^{-1}r}{d}\right).
$$

No fitted family effect enters another test. The implementation whitens
the diagonal first, projects off the whitened predictor and normalizes the
residual. This changes the objective only by constants independent of the
ratios. A singular value decomposition diagonalizes the event term once.
The determinant lemma and Woodbury identity then reduce trial solves to
the number of lineages with nonzero predictor support. Within each training
fold, families of similar residual length and active lineage count share a
batch. Padding is local to each batch. All training families still enter
one objective with their own residual degrees of freedom and a single pair
of ratios. Projection and held-out covariance checks still use dense
matrices within each family.

## Held-out slopes

- `event-average` calls [`gaussian_slope_test`](RSC_INFERENCE.md#conditional-gaussian-t-test)
  with the predicted $C$. With $w_i=1/m_{e(i)}$ for event multiplicity
  $m_e$, the coefficient remains $\sum w_i x_i y_i/\sum w_i x_i^2$.
  The covariance affects uncertainty. The test removes the whitened
  predictor and slope direction, using $n-2$ residual degrees of freedom
  or $n-1$ when the two directions are collinear.
- `common` fits the common slope **within** the target family by GLS.
  For $C=LL^T$, put $u=L^{-1}x$, $v=L^{-1}y$. The coefficient is
  $\hat\beta=u^Tv/(u^Tu)$ and the SE is
  $\|v-u\hat\beta\|/(\sqrt{n-1}\|u\|)$. Use $n-1$ degrees of freedom.
  GLS weights can change the association being reported under mean
  heterogeneity. Both t references assume the stated single-slope mean.

## Identification and limits

Each training set must distinguish both covariance components after
removing the slope and a separate scale per family. The numerical rank
check removes each projected shape direction from its two component
matrices and stacks the remaining directions across families. It runs at
zero and at the fit. For example, with equal `q` and only singleton
events throughout, the event component is indistinguishable from scale.
If every training family has all nonzero `x` on one lineage, projection
removes every lineage term. Such a family can still be tested when the
other folds identify the ratios. Its predicted $C$ retains that term.

The function raises on invalid designs, zero predictor support,
degenerate residuals, numerical rank or conditioning problems and
unreliable optimization. It uses two bounded L-BFGS-B starts in
`log1p` coordinates scaled by training designs. Zero is admissible.
The upper search guard is $1/\sqrt{\epsilon}$ in scaled ratios for
floating-point precision $\epsilon$. A solution at the guard, competitive
upper corners or a failed gradient check raise an error. These checks
cannot prove a unique global minimum. Use units that allow the ratios,
covariance and inference results to be represented.

Cross-fitting prevents direct reuse of the target response in calibration.
It does **not** account for ratio uncertainty in the t distribution.
Boundary estimates, few independent training families or weak identification
can make the approximation poor. The likelihood assumes independent
families. Keeping relatives together reduces leakage but cannot remove
dependence within training data. Shared shocks across folds, heterogeneous
ratios, arbitrary covariance, informative gene loss or a misspecified mean
can invalidate calibration. There is no general error-rate guarantee or
multiple-testing adjustment. Tests share training data and can be dependent.

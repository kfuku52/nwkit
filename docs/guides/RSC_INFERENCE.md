# Optional inference for a single RSC slope

Use [validated event rows](RSC_EVENT_SUPPORT.md) for one response, one fixed
exact predictor and one family at a time. Run the Python snippets in order.
The methods work with `complete`, `any` and `matched` rows and leave the
default regression and its inference unchanged. Choose the coverage policy,
family set, groups, covariance assumptions and blocks before seeing results.
Include families regardless of significance.

For unknown event and lineage variance ratios shared across families, see
[cross-fitted RSC calibration](RSC_CALIBRATION.md). Its held-out t tests
use estimated covariance shapes and are approximate.

## Make a small design

Here the species predictor is a binary state coded numerically. The second
gene family lacks B and F. The species table covers the original tree.

```python
import numpy as np
import pandas as pd
from ete4 import Tree
from nwkit.contrast import build_contrast_table
from nwkit.reconcile import build_reconciliation_table
from nwkit.rsc_matched import MatchedPredictor
from nwkit.speciation_support import rsc_design_rows

tree = Tree("(((A:1,B:1):1,C:1):1,((D:1,E:1):1,F:1):1);", parser=1)
states = dict(A=1, B=0, C=0, D=0, E=1, F=0)
species = build_contrast_table(tree, {"x": states}, tree_id="species")
matched = MatchedPredictor(tree, states)


def family_rows(name, gene, y):
    mapping = {tip: tip for tip in gene.leaf_names()}
    rec = build_reconciliation_table(gene, tree, mapping, tree_id=name)
    genes = build_contrast_table(
        gene,
        {"y": y},
        tree_id=name,
        event_type="speciation",
        speciation_coverage="any",
        reconciliation_by_id={r["gene_clade_id"]: r for r in rec.to_dict("records")},
    )
    return rsc_design_rows(
        genes, species, "y", "x", coverage_policy="matched", matched_predictor=matched
    )


rows = family_rows("first", tree, dict(A=5, B=2, C=1, D=1, E=3, F=4))
partial = Tree("((A:2,C:1):1,(D:1,E:1):2);", parser=1)
other = family_rows("second", partial, dict(A=7, C=1, D=2, E=4))
assert (len(rows), len(other)) == (5, 3)
```

For event $e$ with $m_e$ included gene rows, use
$S=\sum_i x_i^2/m_{e(i)}$, $L_i=(x_i/m_{e(i)})/S$ and
$\hat\beta=L^T y$. These are signed raw contrasts through the origin.
Copies can have different $x_i$ even within one event. Keep whole events
together. An effective design count never supplies degrees of freedom.

## Which groups support the slope?

```python
from nwkit.rsc_groups import group_slopes, positive_clades

print(positive_clades(tree, states))
by_clade = group_slopes(other, tree, states)
print(by_clade[["tips", "mode", "coefficient", "status", "design_share_lost"]])
proposed = group_slopes(other, tree, states, gains={"shared history": {"A", "E"}})
assert proposed.iloc[1].status == "no-events"
```

Supply a rooted binary species tree and a complete 0/1 tip mapping.
Maximal all-positive extant clades include singleton tips. Their labels
are stable clade IDs. Alternatively, label each hypothesized gain and
partition all positive tips exactly once. The grouping records the user's
hypothesis. Extant clades alone cannot establish gains or independence.

A group-only fit retains events whose **full descendant set** contains
positive tips from that group alone. An omit-group fit removes every event
touching that group, including mixed ancestors and copies missing those tips.
In the example the root touches both A and E. An event touching neither
group survives both deletions. Each row reports included event IDs, counts,
sign, the fraction of full $S$ lost, and support warnings. Empty subsets
give `no-events`. Retained rows with zero $S$ give `no-variation`. Both
leave the slope and sign missing. These are descriptive refits.

## Plan new independent pairs

```python
from nwkit.rsc_groups import sampling_plan

plan = sampling_plan(
    [(4, 1, 0.5), (4, 8, 0.5), (12, 1, 0.5)],
    signal=1.2,
    pair_variance=0.8,
    tip_variance=1.0,
)
print(plan[["pairs", "r", "standard_error", "power"]])
```

Each scenario supplies $(G,r,d)$ for $G\ge2$ independent gain/control
pairs, $r$ sampled tips per side and terminal distance $d$. Assume normal
pair differences with a common raw response shift and variance
$V=\sigma_{pair}^2+2d\sigma_{tip}^2/r$. The two inputs are variances.
The first applies once per pair and the second per unit terminal distance.
The SE is $\sqrt{V/G}$. Power uses both tails of the noncentral t with
$G-1$ degrees of freedom and noncentrality $|\mathrm{signal}|/\mathrm{SE}$
at the two-sided critical value (default $\alpha=0.05$). More tips reduce
only terminal noise. These are prospective scenarios. Observed clade
counts cannot determine $G$.

## Conditional Gaussian t test

```python
from nwkit.rsc_inference import gaussian_slope_test

diagonal = gaussian_slope_test(rows, rows.q.to_numpy())
event = pd.get_dummies(rows.species_event_id, dtype=float).to_numpy()
lineage = pd.get_dummies(rows.lineage_clade_id, dtype=float).to_numpy()
slope = rows.x.to_numpy()[:, None] * lineage
measurement = 0.05 * np.eye(len(rows))
C = np.diag(rows.q) + 0.2 * event @ event.T + 0.1 * slope @ slope.T + measurement
test = gaussian_slope_test(rows, C, null=0, confidence_level=0.95)
print(test["coefficient"], test["standard_error"], test["p_value"])
print(test["ci_lower"], test["ci_upper"], test["support_warnings"])
assert test["degrees_of_freedom"] == 3
```

Exactness requires $y\mid x\sim N(\beta x,\sigma^2 C)$ with a common slope,
fixed $x$, positive global scale and **pre-specified** positive definite
relative covariance. Supply relative variances or a symmetric matrix in
the exact row order. The example assumes illustrative variance ratios.
Include any event, lineage and measurement dependence in $C$. All terms
must scale together. Plugging in fitted ratios or adding known absolute
sampling error to an unknown biological scale generally loses exactness.

For $C=HH^T$, whiten $x,y$ with $H^{-1}$. Normalize $H^{-1}x$ and $H^T L$
to unit length and use QR to project whitened $y$ off their span. The
rank check uses the angle between the directions at floating-point
precision. It leaves every nonzero $x_i$ in the design. Collinear
directions remove just one dimension, so permuting the rows and the
corresponding covariance entries preserves the interval.

For $n\ge3$ rows the two-sided test and interval use $\nu=n-1$ degrees
of freedom at rank one and $\nu=n-2$ at rank two. With residual sum of
squares $R$, the SE is $\|H^T L\|\sqrt{R/\nu}$. Zero support or
degenerate scale raises an error. Inspect `support_warnings`
for concentration, single-lineage support and fewer than 20 contributing
events. The last is a descriptive flag.

## Exact block sign test

```python
from nwkit.rsc_inference import block_sign_test

# Here one lineage connects all events. Treat it as one block.
blocks = dict.fromkeys(rows.species_event_id, "shared lineage")
signs = block_sign_test(rows, blocks=blocks)
assert signs["n_blocks"] == 1
print(signs["block_ratios"], signs["p_value"], signs["support_warnings"])
print(signs["ci_lower"], signs["ci_upper"])
```

For each block use $\sum xy/m_e$ divided by $\sum x^2/m_e$ over its rows.
Zero-denominator blocks are counted separately. The sign test targets a
common center of independent symmetric block ratios. The returned
`coefficient` is the full raw slope. A heterogeneous weighted average
need not equal the common center required by the test.

Omitting `blocks` uses one block per event. Justify independence first.
Shared lineages can connect events transitively. Combine dependent events
in advance using one label per event. A `lineage-spans-blocks` flag calls
attention to possible dependence. Its absence cannot establish independence.

With $B$ informative blocks, compare the larger strict sign count to the
upper tail of a fair binomial with $B$ trials, double it and cap at one.
Ties count against rejection in both directions. Inverting gives the
interval between ordered ratios $k$ and $B+1-k$ for the largest $k\ge1$
with $2P(\mathrm{Bin}(B,1/2)<k)\le\alpha$. The smallest possible p-value
is $2^{1-B}$. At 95% confidence fewer than six blocks yield an infinite
interval and `insufficient-sign-resolution`.

## Exploratory family pooling

```python
from nwkit.rsc_pooling import family_event_loadings, pool_families

families = {"first": rows, "second": other}
raw, A = family_event_loadings(families)
print(raw, A)
for shock in (0.0, 0.5, 2.0):
    pooled = pool_families(
        families,
        family_variances={"first": 0.4, "second": 0.7},
        tau_squared=0.6,
        shock_variance=shock,
    )
    print(shock, pooled["grand_mean"], pooled["grand_sd"], pooled["grand_event_sd"])
    print(pooled["n_shared_events"], pooled["grand_mean_in_event_span"])
    print(pooled["families"])
```

Use commensurate slopes and the same species tree, predictor and daughter
orientations. Retain original IDs. Each loading $A_{fe}=\sum_{i\in(f,e)}L_i$
is signed and can cancel even for a high-share event. Absent events have
zero loading. Inconsistent daughter orientations are rejected.

For raw slope $b_f$, assume
$b_f=\mu+u_f+\sum_e A_{fe}d_e+\epsilon_f$ with independent centered
Gaussian terms of known variances $\tau^2$, $s^2$ and $V_f>0$ respectively.
Supply residual slope variances **excluding** shared shocks and family
heterogeneity. The covariance of $b$ is
$\operatorname{diag}(V_f+\tau^2)+s^2 AA^T$.
A flat prior on $\mu$ gives the GLS grand mean. The family table gives
posterior means, conditional SDs and marginal normal intervals for
$\mu+u_f$, including grand-mean uncertainty. Shared shocks induce dependence.
These intervals do not provide simultaneous coverage.

All estimates and intervals condition on the pre-specified variance
components. Dense QR makes this implementation suitable for modest family
sets. Memory and computation grow with the numbers of families and events.

Inspect the number of shared nonzero events, distinct loading profiles
and whether the constant vector lies in the event column space. In that
case a combination of event shifts can mimic the grand mean. With identical
loading rows $a$, even many families leave a shared contribution
$s\|a\|$ to grand-mean SD (`grand_event_sd`). Copying a family supplies
no new independent residual information. Vary all three variance inputs
over plausible ranges. The procedure estimates none of them, and pooling
cannot repair selection on significance or unmodeled family dependence.

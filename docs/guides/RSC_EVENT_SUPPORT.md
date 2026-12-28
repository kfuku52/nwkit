# Which species splits support the slope?

A fit with 57 species splits can have `small_sample_warning=no` even if only
one split has a nonzero predictor contrast. Check `n_contributing_events` and
`max_design_share` alongside the [reconciled Gaussian regression](PHYLOGENETIC_REGRESSION.md#reconciled-gene-tree-regression).

Use these diagnostics for **one fixed, exact predictor and one
response**, through the origin, with `--regression-estimand event-average`.
The tool and Python API reject predictor replicate metadata. Errors-in-variables (EIV)
models, common-coefficient fits, cluster-HC1 and multiple-predictor
adjustment are outside its scope.
Running it separately on several predictors gives unadjusted slopes.
For whole-group deletions, sampling plans, conditional small-sample tests
and exploratory family pooling, see [RSC inference](RSC_INFERENCE.md).

## Try it offline

From the checkout, create four tips and use the two contrast tables written
by `regress`. For existing tables, only the last command is needed.

```sh
d=$(mktemp -d)
printf 'leaf_name\ty\nG_a_g1\t7\nG_b_g1\t3\nG_c_g1\t6\nG_d_g1\t8\n' > "$d/y.tsv"
printf 'leaf_name\tx\nG_a\t3\nG_b\t1\nG_c\t2\nG_d\t2\n' > "$d/x.tsv"
python -m nwkit regress \
  --gene-tree '((G_a_g1:1,G_b_g1:1):1,(G_c_g1:1,G_d_g1:1):1);' \
  --species-tree '((G_a:1,G_b:1):1,(G_c:1,G_d:1):1);' \
  --expression "$d/y.tsv" --species-traits "$d/x.tsv" \
  --tree-id demo --responses y --predictors x --out-prefix "$d/demo"
python tools/diagnose_rsc_support.py \
  --response-contrasts "$d/demo.gene-contrasts.tsv" \
  --predictor-contrasts "$d/demo.species-contrasts.tsv" \
  --responses y --predictors x
```

Only the `G_a`/`G_b` split contributes. Expect three species events,
`single-contributing-event`, a maximum share of 1 and a coefficient of 2.
The small example also triggers the usual `regress` small-sample warning.

## Reading the TSV

The tool writes one row per gene `tree_id` to stdout. It uses the same
eligibility, taxa and signed child-order checks as `regress`. Complete
coverage is the default. Use `--speciation-coverage any` to include partial
coverage. Match the reported `coverage_policy` to the fit.

For each `species_event_id` $e$, take the **raw** species contrast $x_e$ and
the mean $\bar y_e$ of its included raw gene contrasts. Paralog copies can
change that mean but never increase the split's design share.
Let $S=\sum_e x_e^2$.

- `n_gene_contrasts` counts included rows and `n_species_events` counts
  distinct splits. `n_contributing_events` counts splits with $x_e \ne 0$,
  without a cutoff. `contributing_event_ids` lists them as a JSON array.
- `max_design_share` is the largest $h_e=x_e^2/S$. `max_share_event_id`
  gives its split, taking the first ID in lexical order on ties.
  `effective_design_events` is $1/\sum_e h_e^2$.
- `coefficient` is $\sum_e x_e\bar y_e/S$. `coefficient_without_max`
  removes **all** rows of the named split. `coefficient_change` is this
  reduced slope minus the full slope. No covariance model is refitted.

With `no-variation` (all $x_e=0$), shares, effective count and slopes are
undefined and left blank. A single contributing split leaves both deletion
fields blank. A share can round to 1 even with several contributors, so
check the count. These are design summaries. They do not measure independent
evolutionary origins, determine degrees of freedom or quantify uncertainty.

## Matched coverage in raw regression

With `complete`, both daughters must have all their species. With `any`, a
partially sampled gene contrast still uses the predictor from **all** species
in the two daughters. With `matched`, each eligible gene row uses the predictor
from its **observed species on each side**.

Use `nwkit regress --speciation-coverage matched` with raw `--gene-tree`,
`--species-tree`, `--expression` and `--species-traits` inputs. Select one
exact numeric predictor and univariate Gaussian responses. Use original
species lengths and Brownian species contrasts. The gene model must be
fixed, including any shape parameter. The fit restrictions below apply.
For example, add `--speciation-coverage matched` to the offline `regress`
example above. With complete sampling its slope stays 2.

The gene table retains partial rows as in `any`. The species table remains
the full-tree table. Keep the original species tree, exact tip values,
gene-to-species mapping, model settings and any response covariance sidecar.
The two contrast TSVs alone cannot reproduce row-specific predictors.
Rerun the raw command or supply a `MatchedPredictor` in Python as below.
Precomputed CLI regression, `contrast` and the standalone TSV tool do
not accept matched analysis.

## Match the predictor to each gene contrast in Python

Run this example from the checkout. An ancestral duplication left one lineage
missing B and another missing A. Keep partial rows when making the gene
table. A table already filtered to complete coverage cannot recover them.

```python
from ete4 import Tree
from nwkit.contrast import build_contrast_table
from nwkit.reconcile import build_reconciliation_table
from nwkit.regress import fit_reconciled_pgls
from nwkit.rsc_matched import MatchedPredictor
from nwkit.speciation_support import diagnose_rsc_support, rsc_design_rows

tree = Tree("(((A:1,B:2):3,C:2):2,(D:1,E:3):4);", parser=1)
gene = Tree(
    "(((A1:1,C1:1):1,(D1:1,E1:1):1):1,((B2:1,C2:1):1,(D2:1,E2:1):1):1);", parser=1
)
x = dict(A=12, B=-7, C=0, D=3, E=-1)
y = dict(A1=8, C1=2, D1=1, E1=3, B2=-2, C2=6, D2=7, E2=1)
mapping = {name: name[0] for name in gene.leaf_names()}
rec = build_reconciliation_table(gene, tree, mapping, tree_id="family")
genes = build_contrast_table(
    gene,
    {"y": y},
    tree_id="family",
    event_type="speciation",
    speciation_coverage="any",
    reconciliation_by_id={r["gene_clade_id"]: r for r in rec.to_dict("records")},
)
species = build_contrast_table(tree, {"x": x}, tree_id="species")
design = MatchedPredictor(tree, x)
options = dict(coverage_policy="matched", matched_predictor=design)
fit, support = fit_reconciled_pgls(
    genes, species, ["y"], ["x"], return_support=True, **options
)
rows = rsc_design_rows(genes, species, "y", "x", **options)
print(fit[["coefficient", "n_gene_contrasts", "n_species_events"]])
print(support.iloc[0].n_contributing_lineages, support.iloc[0].support_warnings)
print(support.iloc[0].leave_one_event_out)
print(design.contrast({"A", "C"}, {"D", "E"}))
```

Expect six gene rows, three original events and a slope of $79/122.5$
(about 0.645). At the root, the path from A through the unobserved B split
has length $1+3=4$. The Brownian estimate combining A and C is
$(2\times12+4\times0)/(4+2)=4$. The D,E estimate is 2, so the signed
predictor is $4-2=2$. The other paralog has B,C instead, giving $-4$ at
the **same** root event. Swapping the arguments to `contrast` reverses
the sign. For a reconciled table the two orientations must agree.

With partial coverage, two nearly equal Brownian estimates can round to
the same number or even reverse order. When the difference is small on
the scale of the observed tip values, matching recomputes both estimates
as exact fractions of the supplied floating-point values and branch
lengths, including every edge on unary paths. It rounds only the signed
difference. This check triggers recalculation without discarding small
contrasts. If each daughter has constant observed values, matching simply
subtracts them. Complete events keep the full-tree contrast.

### Evidence and model assumptions

- Supply a rooted, binary ETE species tree with positive finite non-root
  lengths and one finite value for every exact species tip label. The design
  snapshots these inputs. Reuse it for repeated queries on the same predictor.
  Each set contains distinct species, even if multiple gene copies occur
  below one daughter. Brownian PIC uses inverse-variance weighting within
  each retained daughter, carrying branch lengths through unary paths.
- Keep the full Brownian species contrast table with original branch lengths.
  The join checks stable event and daughter IDs, taxa, signed raw contrasts
  and contrast variances, plus ancestral estimates and standardized contrasts
  when supplied. These checks can detect branch-length mismatches. Different
  trees or tip values that yield the same recorded summaries cannot be
  distinguished from those summaries alone. Retain the actual source tree
  and tip mapping. For TSV input use `pd.read_csv(path, sep="\t", dtype=str,
  keep_default_na=False)` to preserve literal labels and tiny decimals.
- Eligible gene rows need the observed and full daughter species CSV fields,
  counts, coverage fractions and status emitted by reconciliation. Matching
  leaves the signed gene contrast, its variance, event and lineage unchanged.
  `rsc_design_rows` returns the included rows with `x`, `y`, `q` (gene
  evolutionary contrast variance), original IDs and the two
  `*_observed_species_taxa` fields as frozen sets. It requires coverage
  details under all policies. Response sampling covariance is separate from
  `q`. Supply its full sidecar as `response_sampling_covariance` for
  replicate-aware fits.
- Matched fits support one exact continuous predictor, the event-average
  estimand and `hierarchical` or `replicate-reml`. The hierarchical model
  uses the existing selection rules for shared event effects and lineage slopes. The
  matched policy does not support predictor uncertainty, cluster-HC1,
  common-coefficient fits or sensitivity refits. Use the deletion summaries
  below to inspect event influence.
- At extreme predictor scales, the fit uses a power-of-two change of units
  internally. A slope can be representable even when its lineage variance
  exceeds floating-point range. In that case use more moderate predictor
  units for inference. The support calculation needs no fitted variance.
- The slope describes an association of **signed changes across species
  splits** in raw contrast units. A one-unit difference between individual
  tips need not have this effect. The design conditions on observed coverage.
  Matching cannot correct informative gene loss, recover missing tips, or
  establish causal effects. The model-based errors remain conditional on the
  supplied trees and design. No calibration for a missingness process is implied.

## Inspect every event

For any supported policy, `return_support=True` appends a detailed DataFrame
after the fit and any other requested outputs. To inspect support without a
covariance fit, including an all-zero design, use the same tables and options.

```python
summary = diagnose_rsc_support(genes, species, "y", "x", **options)
details = diagnose_rsc_support(
    genes, species, "y", "x", include_details=True, **options
)
```

The default summary retains the TSV columns with contributing IDs as a list.
For event $e$ with $k_e$ rows, compute $s_e=\sum_i x_{ei}^2/k_e$ and
$t_e=\sum_i x_{ei}y_{ei}/k_e$. The slope is $\sum_e t_e/\sum_e s_e$.
Every event gets total loss weight one. Averaging x and y separately before
multiplying would discard within-event variation. With a common x per split
these formulas reduce to the TSV calculation above.

The detailed output adds four fields.

- `n_contributing_lineages` counts distinct `lineage_clade_id` values with
  at least one nonzero raw x after filtering. Even tiny nonzero values count.
- `design_shares` maps every original event ID to $s_e/\sum_j s_j$.
- `leave_one_event_out` maps each ID to the slope after removing **all**
  its rows, including deletions of zero-share events. Undefined values are
  `None`. Sums and deletions use exact rational arithmetic on the supplied
  floats before conversion to output units.
- `support_warnings` reports `no-variation` or `single-contributing-event`
  for zero or one contributing event. With several contributors,
  `majority-design-share` flags a split holding strictly more than half
  the design. This describes concentration and has no significance threshold.
  The list also includes `single-contributing-lineage` whenever exactly
  one lineage contributes, regardless of the number of events.

When all nonzero x values belong to one lineage, its random slope column
is proportional to the fixed predictor. All other slope columns are zero.
REML projects out the fixed predictor, leaving the lineage slope variance
unidentified. A matched hierarchical REML fit with the lineage slope enabled
emits a `RuntimeWarning` even if you did not request support diagnostics.
The fit keeps the selected model. Do not interpret that variance estimate
as evidence for or against lineage heterogeneity.

# Branch dN/dS with `nwkit mapdnds`

Estimate a shared codon model on a fixed topology and map expected
nonsynonymous (N) and synonymous (S) substitutions to its branches.
The command runs locally without IQ-TREE, MapNH or Bio++.

```sh
nwkit mapdnds -i rooted.nwk --alignment cds.fa --threads 4 \
  --model-out fit.json --dn-tree-out dn.nwk --ds-tree-out ds.nwk -o branches.tsv
```

The TSV has one row per non-root branch. Join by NWKIT `branch_id` on the
same rooted topology, including when internal nodes are unnamed. Without
`-o`, the TSV goes to stdout. All requested files are staged together.

| Columns | Meaning |
| --- | --- |
| `branch_id`, `node_name` | Clade rank used by `nwk2table` and the child node's name |
| `branch_length` | Fitted or fixed expected substitutions per codon |
| `count_n`, `count_s` | Conditional expected numbers of events across retained sites |
| `neutral_n`, `neutral_s` | Conditional integrated neutral N and S rates |
| `dn`, `ds` | Opportunity-normalized distances per nucleotide |
| `omega` | Branch ratio `dn / ds` where defined |
| `status` | `ok`, `zero_length`, `zero_ds` or `no_opportunity` |

A zero-length edge has zero distances. A missing opportunity on a positive
edge makes that distance undefined. Undefined values, including ratios
with zero dS, are `NA`. Newick requires finite distances. If an auxiliary
tree cannot be written, omit the tree outputs and inspect the TSV.

The fitted global omega in the JSON is shared across branches. The
branch ratios summarize conditional substitution histories. They can be
unstable on short branches or with few synonymous events. A ratio above
one alone does not establish positive selection. No selection test,
confidence interval or nonstationary model is fitted.

## Inputs and estimation

- Supply a rooted, strictly bifurcating tree with unique named leaves and
  finite, nonnegative branch lengths. Branch lengths should be in expected
  substitutions per codon when fixed. A reversible model identifies the
  total length across the root. The fit preserves the starting proportion
  on its two sides. Free lengths starting at zero are initialized to 0.0001.
  Newick/NHX trees may have internal names, support or reconciliation
  annotations. There is no need to strip them. Use `--remove-singleton yes`
  to collapse single-child nodes before fitting. Lengths along a collapsed
  path are added. Branch IDs refer to the resulting tree. Multifurcations
  still fail validation.
- Provide an aligned, in-frame nucleotide FASTA with exactly the tip IDs.
  Plain FASTA and gzip files ending in `.gz` are supported for fitting and
  replay. Partial codon gaps are errors. The default `--sites all` integrates IUPAC
  ambiguity over compatible sense codons, treats `---` as missing, removes
  wholly missing columns and rejects codons encoding only stops.
  `--sites complete` drops columns with stops or observations that do not
  resolve to a single sense codon. A sequence with no information is rejected.
- Use a single [NCBI translation table](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi)
  throughout the tree. `--genetic-code` supports 1 (default), 2, 3, 4, 5, 6,
  9, 10, 11, 12, 13, 14, 15, 16, 21, 22, 23, 24, 25, 26, 29, 30, 32 and 33.
  Context-dependent stop/readthrough tables are excluded.
- `--model GY+F3X4+G4` uses positional nucleotide frequencies, adding
  0.5 per base and position as in NWKIT's GY94 model. Products are
  renormalized over sense codons. `YN98+F+G4` uses unsmoothed empirical
  codon frequencies. Sparse alignments can yield disconnected states or
  undefined distances with this option. Omit `+G4` for a single rate.
- By default NWKIT optimizes unclocked branch lengths, kappa, omega and
  the gamma shape for four equal-probability rate classes. The shared
  parameter bounds are 0.05–100, 0.001–100 and 0.02–50 respectively.
  Inspect `fit` in the model JSON for convergence and boundary diagnostics.
  Supply `--kappa`, `--omega` or `--gamma-shape` to fix individual values.
  `--fixed-branches yes` requires all applicable values.

### Per-species genetic codes

Pass `--genetic-code-tsv codes.tsv` when the dataset has per-species
overrides. This UTF-8 table requires `species` and `genetic_code` columns.
Names use underscores in place of spaces. Blank lines, lines starting
with `#` and extra columns are ignored. Duplicate species are errors.

NWKIT resolves the tips with `--species-parser`, `--species-regex` and
optionally `--species-map-tsv`. Species absent from the table use
`--genetic-code` (default 1). Unresolved tip labels and multiple codes on
the same tree are errors. Only the resolved code and fitted tree are
needed for replay. Omit the overrides and singleton option with `--model-in`.

## CPU usage

`--threads auto` (default) chooses up to eight available CPUs based on
tree size, distinct site patterns and rate categories. Small jobs can
run serially. Set `--threads 1` to run serially or supply a positive
integer to cap workers per alignment. GeneGalleon passes its task CPU
budget explicitly. When running several jobs, budget CPUs for all jobs
and set `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1` to avoid nested
parallelism in threaded numerical libraries.

Workers share the budget between rate categories and subtrees. A single
reverse traversal per category and site block supplies all four mapping
expectations or the likelihood derivatives for fitting. The optimizer
uses square-root branch lengths and differentiates the shared parameters
through the generator and category rates. Refitting can reach a different
local optimum from earlier versions. Replay a saved fit to hold the model
and branch lengths constant.

### Large trees

At 1,024 branches or more, NWKIT processes subtrees in parallel on blocks
of up to 512 distinct site patterns. It retains messages at subtree
boundaries and rebuilds local partials during the reverse pass. Each
worker needs transition matrices only for its active subtree. The fit
also scales the optimizer coordinates by twice the square root of the
retained codon count to limit the first trial step. Physical bounds,
sites, model and output units stay the same.

For a large alignment, use the two commands below to keep a reusable fit.
For measurements at 10,000 tips, see the
[large-tree validation](../validation/MAPDNDS.md#ten-thousand-tips).

## Save and replay

```sh
nwkit mapdnds -i rooted.nwk --alignment cds.fa --fit-only yes --model-out fit.json
nwkit mapdnds --model-in fit.json --alignment cds.fa -o branches.tsv \
  --dn-tree-out dn.nwk --ds-tree-out ds.nwk
```

The `nwkit.mapdnds.v1` JSON embeds the fitted tree, model, frequencies,
site policy, genetic code and normalization. Replay uses the saved tree
and checks site counts, the SHA-256 of the encoded retained observations
in tree order, and codon frequencies. Supply the original alignment.
The mapping step also reports the log likelihood in `--model-out`.

## Normalization and historical comparisons

For rate class r and length t, the transition matrix is exp(Qrt).
NWKIT integrates exp(Qu) D exp(Q(rt−u)) from 0 to rt. For a count, D
contains the fitted off-diagonal rates of that event class. For an
opportunity, D is diagonal with the corresponding exit rates under the
same model with omega set to one and generator rescaled to unit mean rate.
Both integrals use the fitted conditional history. Pruning combines all
possible endpoints, posterior rate weights and pattern multiplicities.
For X in N, S the reported distance is t × count_X / (3 × neutral_X).
See [Guéguen and Duret (2018)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5850866/)
and the [MapNH implementation](https://github.com/BioPP/testnh/blob/v2.3.2/TestNH/MapNH.cpp#L374-L429).

Historical GeneGalleon MapNH runs without `nullModelParams` wrote raw
event counts to trees named dN and dS. Dividing those counts gives a
different statistic. To compare against a historical mapping, use its
rooted lengths and fitted parameters. For example, for kappa 2, omega
0.2 and gamma shape 0.5, run

```sh
nwkit mapdnds -i rooted.nwk --alignment cds.fa -m YN98+F+G4 --sites complete \
  --fixed-branches yes --kappa 2 --omega 0.2 --gamma-shape 0.5 \
  --tree-values counts --dn-tree-out count-n.nwk --ds-tree-out count-s.nwk \
  -o branches.tsv
```

`--tree-values counts` changes only the auxiliary Newicks. The TSV always
distinguishes counts from normalized distances. Remove this option for
a comparison to MapNH with `nullModelParams=YN98.omega*=1`. Independent
estimation and different site or frequency policies can change results.
See the [reference comparisons and simulations](../validation/MAPDNDS.md).

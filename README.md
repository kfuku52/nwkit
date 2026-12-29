![](https://raw.githubusercontent.com/kfuku52/nwkit/master/logo/logo_nwkit_large_02.png)

[![Run Tests](https://github.com/kfuku52/nwkit/actions/workflows/tests.yml/badge.svg)](https://github.com/kfuku52/nwkit/actions/workflows/tests.yml)
[![GitHub release](https://img.shields.io/github/v/tag/kfuku52/nwkit?label=release)](https://github.com/kfuku52/nwkit/releases)
[![Bioconda](https://img.shields.io/conda/vn/bioconda/nwkit.svg)](https://anaconda.org/bioconda/nwkit)
[![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12%20%7C%203.13%20%7C%203.14-blue)](https://github.com/kfuku52/nwkit)
[![Platforms](https://img.shields.io/conda/pn/bioconda/nwkit.svg)](https://anaconda.org/bioconda/nwkit)
[![Downloads](https://img.shields.io/conda/dn/bioconda/nwkit.svg)](https://anaconda.org/bioconda/nwkit)
[![License](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)

## Overview
**NWKIT** ([/njuːkit/](https://ipa-reader.com/?text=nju%CB%90kit&voice=Joanna)) is a command-line toolkit for processing and visualizing phylogenetic trees and for phylogeny-aware comparative analysis.

## Installation

Packaged releases of NWKIT are available from [Bioconda](https://anaconda.org/bioconda/nwkit). The repository can be ahead of the current Bioconda package; compare the release and Bioconda badges above when selecting a version. For users requiring a `conda` installation, please refer to [Miniforge](https://github.com/conda-forge/miniforge) for a lightweight conda environment.

#### Install from Bioconda

```
conda install bioconda::nwkit
```

The `nwkit` package includes drawing support. Once Bioconda publishes the
split recipe, use `conda install bioconda::nwkit-core` in a fresh environment
for analysis without graphics. Both packages provide the same `nwkit` command.

#### Verify the installation by displaying the available options

```
nwkit -h
```

<img src="img/commands/small/help.png" width="28" height="28" alt="" align="absmiddle"> Help output checks the entry point, but does not load every numerical backend.
Run [the first analysis](docs/guides/QUICK_START.md) to check actual tree and
trait processing in your environment.

#### (For advanced users) Install the development version from GitHub

Use a fresh environment with Python 3.10 or newer, Git, a C compiler and a C++17 compiler.
Starting with 0.48.0, pip installs Cython in the isolated build environment.
Prebuilt wheels and conda packages include the compiled extension.

```sh
python -m venv nwkit-env
. nwkit-env/bin/activate
python -m pip install git+https://github.com/kfuku52/nwkit
nwkit --version
```

This installs the current default branch, which can differ from a tagged or
Bioconda release. To install the checkout whose documentation you are reading,
run `python -m pip install -e .` from its repository root.

Large Brownian covariance matrices use up to four threads by default.
Set `NWKIT_COVARIANCE_THREADS=1` to use one thread for this step. See the
[measurements and workload limits](docs/validation/CYTHON_KERNELS.md).

On Windows, activate with `nwkit-env\Scripts\Activate.ps1` in PowerShell.
If pip builds ETE4 4.4.0 from source on Windows, it needs the
[source-path workaround used by CI](DEVELOPMENT.md#ci-coverage).

#### Optional graphics

The base pip install supports analysis and TSV/Newick output without graphics.
Install the `plot` extra for `draw`, `rootcompare`, `radte-compare`,
`--figure-out`, or `--map-figure-out`. It includes Matplotlib and Pillow.
Raster validation and processing in `nwkit image` need only Pillow.

```sh
python -m pip install "nwkit[plot] @ git+https://github.com/kfuku52/nwkit.git"
# From a checkout
python -m pip install -e ".[plot]"
```

#### Optional SVG rasterization support

The `image` extra includes `plot` and CairoSVG. Install native Cairo first
(for example, `brew install cairo libffi` on macOS or
`sudo apt-get install libcairo2 libffi-dev` on Debian/Ubuntu).

```sh
python -m pip install "nwkit[image] @ git+https://github.com/kfuku52/nwkit.git"
```

From an existing source checkout, use `pip install -e ".[image]"`. For the
Bioconda `nwkit` package, add `conda install -c conda-forge cairosvg`.
These steps enable SVG
normalization, trimming, and resizing with [`nwkit image`](docs/guides/IMAGE.md),
as well as rendering SVG tip images with `nwkit draw`.

## First run

After installation, [the quick start](docs/guides/QUICK_START.md) creates a
small tree and trait table, checks the input, and runs continuous ancestral
reconstruction. It explains the generated columns, units, missing values and
rerun behavior without requiring downloaded example data or external programs.

The shared Newick and NHX readers (including tree collections) and tree
writer use gzip when the supplied filename ends in `.gz` (case-insensitive).
For example, `nwkit convert -i tree.nwk.gz -o tree.nhx.gz` reads and writes
gzip. The supplied name also controls compression through a symlink. Use
separate files to change compression. Avoid output paths that cross a
symlink and then use `..` because staging can resolve them differently.
Inline trees and standard streams (`-`) use plain text. In Python, a
caller-provided text stream keeps its own encoding and compression.
Use `read_input_text(path, tree=True)` to decode a tree file and
`parse_tree_text(text, "auto", True)` to parse edited text without a
filename lookup. Tables, FASTA and command-specific exporters keep their
own rules.

## Subcommands
See [Wiki](https://github.com/kfuku52/nwkit/wiki) for usage.

Detailed repository documentation is grouped by purpose in the
[`docs/`](docs/) index: user-facing guides live in [`docs/guides/`](docs/guides/),
and validation and research notes live in [`docs/validation/`](docs/validation/).

Shared option naming, standard-input rules, TSV schemas, missing-value policy,
and output-column vocabulary are defined in
[CLI and TSV conventions](docs/guides/CLI_TSV_CONVENTIONS.md).
The reconciled speciation-contrast calculation is derived step by step, with a
minimal worked example, in
[the mathematical guide](docs/guides/RECONCILED_SPECIATION_CONTRAST_MATH.md).

- <img src="img/commands/small/annotate.png" width="28" height="28" alt="" align="absmiddle"> [`annotate`](https://github.com/kfuku52/nwkit/wiki/nwkit-annotate): Attaching tip-table values and aggregating them as Newick properties
- <img src="img/commands/small/asr.png" width="28" height="28" alt="" align="absmiddle"> [`asr`](docs/guides/ASR.md): Inferring Mk/covarion/mixture/threshold or scalar/multivariate Gaussian ancestral traits, with regimes, joint evolutionary/individual covariance, model comparison, simulation diagnostics, and automatic trait-type detection; supports [branch-specific BM/OU and fixed Gaussian jumps](docs/guides/BRANCH_GAUSSIAN.md)
- <img src="img/commands/small/asrcompare.png" width="28" height="28" alt="" align="absmiddle"> [`asrcompare`](docs/guides/ASR.md#model-comparison-and-simulation-diagnostics): Batch-fitting applicable ASR models and comparing compatible likelihood/root groups with AIC, AICc, BIC, and an optional PDF
- <img src="img/commands/small/check-constraint.png" width="28" height="28" alt="" align="absmiddle"> [`check-constraint`](docs/guides/PARTIAL_CONSTRAINTS.md): Verifying alignment tips and required splits in an inferred tree
- <img src="img/commands/small/cladefreq.png" width="28" height="28" alt="" align="absmiddle"> [`cladefreq`](https://github.com/kfuku52/nwkit/wiki/nwkit-cladefreq): Summarizing clade frequencies across a tree collection
- <img src="img/commands/small/collapse.png" width="28" height="28" alt="" align="absmiddle"> [`collapse`](https://github.com/kfuku52/nwkit/wiki/nwkit-collapse): Collapsing internal branches by support and/or branch length
- <img src="img/commands/small/compose.png" width="28" height="28" alt="" align="absmiddle"> [`compose`](https://github.com/kfuku52/nwkit/wiki/nwkit-compose): Assembling compatible roots, values, and annotations from multiple trees
- <img src="img/commands/small/consensus.png" width="28" height="28" alt="" align="absmiddle"> [`consensus`](https://github.com/kfuku52/nwkit/wiki/nwkit-consensus): Generating a consensus tree or transferring consensus support to a reference tree
- <img src="img/commands/small/constrain.png" width="28" height="28" alt="" align="absmiddle"> [`constrain`](https://github.com/kfuku52/nwkit/wiki/nwkit-constrain): Generating a species-tree-like Newick file for topological constraint
- <img src="img/commands/small/contrast.png" width="28" height="28" alt="" align="absmiddle"> [`contrast`](https://github.com/kfuku52/nwkit/wiki/nwkit-contrast): Calculating continuous-trait phylogenetic independent contrasts, with biological/technical replicates, batch adjustment, propagated sampling covariance, and reconciled gene-tree event mappings
- <img src="img/commands/small/convert.png" width="28" height="28" alt="" align="absmiddle"> [`convert`](https://github.com/kfuku52/nwkit/wiki/nwkit-convert): Converting Newick, NHX, FigTree and MCMCtree output with explicit time scaling and interval retention
- <img src="img/commands/small/diff.png" width="28" height="28" alt="" align="absmiddle"> [`diff`](https://github.com/kfuku52/nwkit/wiki/nwkit-diff): Reporting interpretable clade, root, value, and annotation differences between trees
- <img src="img/commands/small/dist.png" width="28" height="28" alt="" align="absmiddle"> [`dist`](https://github.com/kfuku52/nwkit/wiki/nwkit-dist): Comparing tree topology and branch lengths with multiple distance metrics
- <img src="img/commands/small/draw.png" width="28" height="28" alt="" align="absmiddle"> [`draw`](https://github.com/kfuku52/nwkit/wiki/nwkit-draw): Drawing phylogenetic trees with Cartesian, polar, unrooted, spiral, or fractal geometry, [numeric node markers](docs/guides/CLI_TSV_CONVENTIONS.md#numeric-node-markers), [selective tip labels and clade arcs](docs/guides/CIRCULAR_ANNOTATIONS.md), annotation-aware spacing, and auditable layout reports
- <img src="img/commands/small/drop.png" width="28" height="28" alt="" align="absmiddle"> [`drop`](https://github.com/kfuku52/nwkit/wiki/nwkit-drop): Removing node and branch information
- <img src="img/commands/small/dtt.png" width="28" height="28" alt="" align="absmiddle"> [`dtt`](docs/guides/DTT.md): Continuous-trait disparity through time with a Brownian null envelope, MDI and figures
- <img src="img/commands/small/gene-tree-search.png" width="28" height="28" alt="" align="absmiddle"> [`gene-tree-search`](https://github.com/kfuku52/nwkit/wiki/nwkit-gene-tree-search): Automatically proposing coupled gene-tip moves and comparing complete-tip topologies with independent GeneRax joint fits; see the [guide](docs/guides/GENE_TREE_SEARCH.md) and [BMI1 validation](docs/validation/GENE_TREE_SEARCH_BMI1.md)
- <img src="img/commands/small/image.png" width="28" height="28" alt="" align="absmiddle"> [`image`](https://github.com/kfuku52/nwkit/wiki/nwkit-image): Retrieving representative species images with license-aware filtering
- <img src="img/commands/small/info.png" width="28" height="28" alt="" align="absmiddle"> [`info`](https://github.com/kfuku52/nwkit/wiki/nwkit-info): Printing tree information
- <img src="img/commands/small/intersection.png" width="28" height="28" alt="" align="absmiddle"> [`intersection`](https://github.com/kfuku52/nwkit/wiki/nwkit-intersection): Dropping non-overlapping leaves/sequences between two trees or between a tree and an alignment
- [`ksd`](docs/guides/KSD.md) estimates pairwise Ks and Ka from codon alignments and weights duplication nodes.
- <img src="img/commands/small/ksrate.png" width="28" height="28" alt="" align="absmiddle"> [`ksrate`](https://github.com/kfuku52/nwkit/wiki/nwkit-ksrate): Focal-lineage Ks correction with multiple outgroups, shared-family bootstrap and inconsistency diagnostics
- <img src="img/commands/small/label.png" width="28" height="28" alt="" align="absmiddle"> [`label`](https://github.com/kfuku52/nwkit/wiki/nwkit-label): Adding unique node labels
- [`mapdnds`](docs/guides/MAPDNDS.md) maps synonymous and nonsynonymous substitutions and estimates branch dN/dS from a codon alignment
- <img src="img/commands/small/mark.png" width="28" height="28" alt="" align="absmiddle"> [`mark`](https://github.com/kfuku52/nwkit/wiki/nwkit-mark): Adding texts to node labels by identifying the targets with a leaf name regex
- <img src="img/commands/small/mcmctree-tree.png" width="28" height="28" alt="" align="absmiddle"> [`mcmctree-tree`](https://github.com/kfuku52/nwkit/wiki/nwkit-mcmctree-tree): Preparing PAML calibrations, importing [AngioCal fossil minima](docs/guides/ANGIOCAL.md), and converting posterior node ages into pipeable dated NHX trees
- <img src="img/commands/small/mcmctree-run.png" width="28" height="28" alt="" align="absmiddle"> [`mcmctree-run`](docs/guides/MCMCTREE_RUN.md): Four-chain MCMCtree dating with diagnostic-guided sampling and restartable checkpoints
- <img src="img/commands/small/monophyly.png" width="28" height="28" alt="" align="absmiddle"> [`monophyly`](https://github.com/kfuku52/nwkit/wiki/nwkit-monophyly): Assessing whether species or trait-defined groups are monophyletic
- <img src="img/commands/small/mul-reconcile.png" width="28" height="28" alt="" align="absmiddle"> [`mul-reconcile`](https://github.com/kfuku52/nwkit/wiki/nwkit-mul-reconcile): Exact GRAMPA-style MUL-tree D+L parsimony with repeated-subtree reuse and auditable node mappings, [conditional MSC fitting](docs/guides/MUL_MSC.md) and [experimental locus DL + ILS comparison](docs/guides/MUL_LOCUS_MC.md)
- [`nj`](docs/guides/NJ.md): Inferring unrooted BioNJ and neighbor-joining trees from pairwise distances
- <img src="img/commands/small/nwk2table.png" width="28" height="28" alt="" align="absmiddle"> [`nwk2table`](https://github.com/kfuku52/nwkit/wiki/nwkit-nwk2table): Converting a Newick tree into a parent-child table
- <img src="img/commands/small/pca.png" width="28" height="28" alt="" align="absmiddle"> [`pca`](docs/guides/PCA.md): Phylogenetic PCA with BM or shared lambda, evolutionary loadings, ancestral PC intervals and phylomorphospace figures
- <img src="img/commands/small/printlabel.png" width="28" height="28" alt="" align="absmiddle"> [`printlabel`](https://github.com/kfuku52/nwkit/wiki/nwkit-printlabel): Searching and printing node labels
- <img src="img/commands/small/prune.png" width="28" height="28" alt="" align="absmiddle"> [`prune`](https://github.com/kfuku52/nwkit/wiki/nwkit-prune): Pruning leaves
- <img src="img/commands/small/radte.png" width="28" height="28" alt="" align="absmiddle"> [`radte`](https://github.com/kfuku52/nwkit/wiki/nwkit-radte): Experimental reconciled gene-tree dating with shared speciation ages, native relaxed clocks, and an optional MCMCTree reference backend
- <img src="img/commands/small/radte-compare.png" width="28" height="28" alt="" align="absmiddle"> [`radte-compare`](docs/guides/RADTE_SPECIES_UNCERTAINTY.md): Comparing fixed, bounded, and sampled species-age analyses for one gene family
- <img src="img/commands/small/reconcile.png" width="28" height="28" alt="" align="absmiddle"> [`reconcile`](https://github.com/kfuku52/nwkit/wiki/nwkit-reconcile): Mapping rooted gene-tree nodes and events onto a rooted species tree, with [LCA loss counts](docs/guides/RECONCILIATION_EXPORTS.md)
- <img src="img/commands/small/regress.png" width="28" height="28" alt="" align="absmiddle"> [`regress`](https://github.com/kfuku52/nwkit/wiki/nwkit-regress): Fitting conventional or reconciled Gaussian/multivariate PGLS and categorical, count, zero-inflated, positive, proportion, or censored phylogenetic GLMMs, with partial responses, biological replicates, gene-tree ensembles, latent-predictor measurement error, and automatic shape-parameter estimation
- [`regress-scan`](docs/guides/REGRESSION_SCAN.md) tests directional association in unknown subsets of foreground clades. Brownian tip models include a pooled comparison and optional fixed-design coefficient count tests for joint clade effects. [Reconciled scans](docs/guides/REGRESSION_SCAN.md#reconciled-sister-contrasts) use species labels and oriented gene contrasts.
- <img src="img/commands/small/regress-select.png" width="28" height="28" alt="" align="absmiddle"> [`regress-select`](docs/guides/REGRESSION_SELECTION.md): Exploratory phylogenetic lasso/elastic net with nested group cross-validation and selection frequencies, without post-selection P-values
- <img src="img/commands/small/rename.png" width="28" height="28" alt="" align="absmiddle"> [`rename`](https://github.com/kfuku52/nwkit/wiki/nwkit-rename): Renaming nodes using a TSV mapping or regular expression
- <img src="img/commands/small/rescale.png" width="28" height="28" alt="" align="absmiddle"> [`rescale`](https://github.com/kfuku52/nwkit/wiki/nwkit-rescale): Rescale branch length with a given factor
- <img src="img/commands/small/root.png" width="28" height="28" alt="" align="absmiddle"> [`root`](https://github.com/kfuku52/nwkit/wiki/nwkit-root): Placing, transferring, or reconciliation-rooting the tree root, with [all optimal roots export](docs/guides/RECONCILIATION_EXPORTS.md)
- <img src="img/commands/small/rootcompare.png" width="28" height="28" alt="" align="absmiddle"> [`rootcompare`](https://github.com/kfuku52/nwkit/wiki/nwkit-rootcompare): Comparing rooting methods in a TSV summary and a branch-marked PDF
- <img src="img/commands/small/sample.png" width="28" height="28" alt="" align="absmiddle"> [`sample`](https://github.com/kfuku52/nwkit/wiki/nwkit-sample): Selecting a representative leaf subset by filters, ranks, and sampling method
- <img src="img/commands/small/sanitize.png" width="28" height="28" alt="" align="absmiddle"> [`sanitize`](https://github.com/kfuku52/nwkit/wiki/nwkit-sanitize): Eliminating non-standard Newick flavors
- <img src="img/commands/small/shift.png" width="28" height="28" alt="" align="absmiddle"> [`shift`](docs/guides/SHIFT.md): Experimental OU shift selection, [native multivariate inference](docs/guides/NATIVE_SHIFT.md), [evolutionary covariance and simulation](docs/guides/SHIFT_COVARIANCE.md), and an optional legacy kfl1ou backend
- <img src="img/commands/small/shift-simulate.png" width="28" height="28" alt="" align="absmiddle"> [`shift-simulate`](docs/guides/SHIFT_COVARIANCE.md#simulation): Generating correlated OU shift datasets and known truth from explicit parameters or native model fits
- <img src="img/commands/small/shuffle.png" width="28" height="28" alt="" align="absmiddle"> [`shuffle`](https://github.com/kfuku52/nwkit/wiki/nwkit-shuffle): Shuffling branches and/or labels
- <img src="img/commands/small/signal.png" width="28" height="28" alt="" align="absmiddle"> [`signal`](docs/guides/SIGNAL.md): Estimating and testing continuous-trait phylogenetic signal with K, lambda, known sampling errors, profile intervals, and per-method BH correction
- <img src="img/commands/small/skim.png" width="28" height="28" alt="" align="absmiddle"> [`skim`](https://github.com/kfuku52/nwkit/wiki/nwkit-skim): Sampling leaves from clades with shared traits
- <img src="img/commands/small/subtree.png" width="28" height="28" alt="" align="absmiddle"> [`subtree`](https://github.com/kfuku52/nwkit/wiki/nwkit-subtree): Generating a subtree Newick file
- <img src="img/commands/small/table2nwk.png" width="28" height="28" alt="" align="absmiddle"> [`table2nwk`](https://github.com/kfuku52/nwkit/wiki/nwkit-table2nwk): Converting a parent-child table into a Newick tree
- <img src="img/commands/small/transfer.png" width="28" height="28" alt="" align="absmiddle"> [`transfer`](https://github.com/kfuku52/nwkit/wiki/nwkit-transfer): Transferring information between trees
- <img src="img/commands/small/validate.png" width="28" height="28" alt="" align="absmiddle"> [`validate`](https://github.com/kfuku52/nwkit/wiki/nwkit-validate): Validating one or more Newick trees and reporting structural issues
- <img src="img/commands/small/wgd-detection.png" width="28" height="28" alt="" align="absmiddle"> [`wgd-detection`](docs/guides/WGD_COUNT.md#relative-detection-from-conserved-orthogroups) estimates relative per-copy detection from held-out orthogroups.
- <img src="img/commands/small/wgd-count.png" width="28" height="28" alt="" align="absmiddle"> [`wgd-count`](https://github.com/kfuku52/nwkit/wiki/nwkit-wgd-count): Experimental native DL/WGM gene-count candidates, model adequacy and branch-burst diagnostics, fixed-event sensitivity, and resumable search-wide bootstrap
- <img src="img/commands/small/wgd-tree.png" width="28" height="28" alt="" align="absmiddle"> [`wgd-tree`](https://github.com/kfuku52/nwkit/wiki/nwkit-wgd-tree): Fixed-topology DL/WGD likelihood and conditional node assignments, with optional fixed background doublings

See [reconciliation and dating figures](docs/guides/RECONCILIATION_PLOTS.md) for result reports and redrawing saved outputs.

For generic recPhyloXML/JSON input and two-level embedded PDF/SVG output, see
[reconciliation documents](docs/guides/RECONCILIATION_DOCUMENT.md).


## Citation
There is no published paper on NWKIT itself, but we used and cited NWKIT in several papers including [Fukushima & Pollock (2023, Nat Ecol Evol 7: 155-170)](https://www.nature.com/articles/s41559-022-01932-7).

## Development

Start with [DEVELOPMENT.md](DEVELOPMENT.md) for environment setup, import
checks, a small offline CLI check, and test selection by changed code.
Local work and CI share `python tools/check.py`: `quick` adds lint/format/types
to selected tests, `full` runs all source gates, `dist` verifies reproducible
packages, and `release` runs both. Agent-specific entry points and scientific
compatibility notes are in
[AGENTS.md](https://github.com/kfuku52/nwkit/blob/master/AGENTS.md).

Formatting is required. Function-complexity increases are review warnings; a
common hard limit and documented exceptions guard against excessive branching.
See [development and validation](https://github.com/kfuku52/nwkit/wiki/Development-and-validation)
for the check workflow.

See [CHANGELOG.md](https://github.com/kfuku52/nwkit/blob/master/CHANGELOG.md) for changes and
[RELEASING.md](https://github.com/kfuku52/nwkit/blob/master/RELEASING.md) for the release checklist.

# Licensing
This program is MIT-licensed. See
[LICENSE](https://github.com/kfuku52/nwkit/blob/master/LICENSE) for details.

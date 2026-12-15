# Branch mapping validation

The [command guide](../guides/MAPDNDS.md) describes the units and model.
These checks evaluate the stationary, homogeneous implementation. They do
not assess lineage-specific mutation biases or test for positive selection.

## Fixed conditions

`tests/test_mapdnds_mapping.py` compares the analytical transition, event
and reward integrals to SciPy matrix exponentials and Fréchet derivatives.
It also constructs a four-tip alignment from all 61 standard sense codons.
Two MapNH 1.1.1 runs in the GeneGalleon Linux arm64 container provided
six-significant-digit reference trees for every branch, using
`((a:0.09,b:0.12):0.04,(c:0.06,d:0.14):0.05);` and the following settings.

```text
alphabet=Codon(letter=DNA)
genetic_code=1
input.sequence.file=$(SEQ)
input.sequence.format=Fasta
input.sequence.remove_stop_codons=yes
input.tree.file=$(TREE)
input.tree.format=Newick
model=YN98(kappa=2.0,omega=0.2,initFreqs=observed)
rate_distribution=Gamma(n=4,alpha=0.5)
map.type=DnDs
output.counts=PerBranch(prefix=$(OUT).)
output.tree_with_id.file=$(OUT).with_id.nwk
```

Add `nullModelParams=YN98.omega*=1` for the normalized reference.
The comparison uses the same observed codon frequencies and complete sites.
Duplicating every site doubles expected counts and leaves the normalized
distances unchanged with this fixed model. The unit tests also compare
cached and recomputed integrals, worker counts and multiple genetic codes.

A separate check used the GeneGalleon AHA family from
`readme-plot-refresh-20260928`. Its 60-tip rooted tree was reconstructed
from the child IDs, tip names and `bl_rooted` in `AHA_stat.branch.tsv`.
The SHA-256 of `AHA_trimmed.fa` was
`1955dce63e77ce2e3521aca367e6d27328ebe7994086a8e2179d61c464be9126`.
The original research inputs are external to this repository. With
299 complete columns of 1,006 and the settings above, NWKIT returned
log likelihood −27,271.991405. Matching all 118 non-root branches by
descendant tip set gave these maximum relative differences from MapNH.

| N count | S count | dN | dS |
| ---: | ---: | ---: | ---: |
| 4.28e-6 | 4.38e-6 | 3.88e-6 | 3.98e-6 |

These differences are within the precision of the reference trees.
A separate default NWKIT fit on all 1,006 columns estimated kappa 1.6150,
omega 0.04816 and gamma shape 0.5864. Independent IQ-TREE 3.1.4 estimation
on the same topology (`-te`, `-m GY+F3X4+G4`, `--seqtype CODON1`, seed
12345) reported 1.585, 0.058 and 1.575. The fixed mapping agreement does
not imply identical fitted parameters or equivalent outputs after refitting.

## Known omega simulations

Run from a built checkout with

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=. \
  python tools/validate_mapdnds.py > recovery.tsv
```

Seed 20261215 generated 20 independent alignments of 512 codons for each
omega. The simulator uses an independently constructed single-base
generator, uniform sense frequencies, kappa 2, gamma shape 0.8, four
equal-mass rate categories, and SciPy matrix exponentials. Each site draws
one category across the four-tip tree. Fits use the generating topology
and starting lengths, re-estimate all identifiable lengths and shared
parameters, and derive F3X4 from each sampled alignment. The ML columns
summarize 20 estimates per row. Branch columns weight all 120 branches
equally, including the two root children. RMSE is relative to the
generating omega in absolute units.

| True omega | ML mean | ML RMSE | Branch mean | Branch RMSE |
| ---: | ---: | ---: | ---: | ---: |
| 0.2 | 0.2010 | 0.0216 | 0.2025 | 0.0392 |
| 1.0 | 1.0530 | 0.1914 | 1.0776 | 0.3055 |
| 2.0 | 2.0692 | 0.2667 | 2.1495 | 0.5856 |

The branch ratios were more variable than the shared omega. This small
experiment uses one topology and no missing data. It gives no general
error bound or interval coverage guarantee.

## Fixed mapping cost

On the AHA case above, the same Linux arm64 GeneGalleon Docker image ran
MapNH 1.1.1 and a locally built NWKIT wheel (58b0575, Python 3.12).
Both wrote normalized trees. NWKIT also wrote a branch TSV. The external
MapNH invocation was `mapnh SEQ=aha.fa TREE=aha.nwk OUT=res param=param`
with the normalized settings above. NWKIT used

```sh
nwkit mapdnds -i aha.nwk --alignment aha.fa --threads 1 \
  -m YN98+F+G4 --sites complete --fixed-branches yes \
  --kappa 2 --omega 0.2 --gamma-shape 0.5 -o bench-output.tsv \
  --dn-tree-out a.dN --ds-tree-out a.dS
```

Set `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1`. Each row gives
three wall times after one warm-up and the median peak resident set size
of the same three child processes (Linux `wait4`, KiB divided by 1,024).
Timing used a monotonic clock around process launch through exit.

| Program | Elapsed seconds | Median seconds | Peak MiB |
| --- | --- | ---: | ---: |
| MapNH | 34.5375, 34.7433, 34.1539 | 34.5375 | 239.7 |
| NWKIT, 1 worker | 0.8387, 0.8913, 0.8513 | 0.8513 | 206.4 |
| NWKIT, 4 workers | 0.7277, 0.7466, 0.7084 | 0.7277 | 330.7 |

Both NWKIT worker counts produced byte-identical TSVs. Four workers
increased peak memory. These timings exclude parameter estimation and
cover a single alignment and runtime.

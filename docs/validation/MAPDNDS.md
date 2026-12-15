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

## Multicore codon fitting and mapping

The AHA case above was rerun with all 1,006 columns, 1,003 distinct
patterns, 118 edges and GY+F3X4+G4. The comparison used NWKIT b8c8914
and b34a6fc on the same Apple M2 Max with 12 CPUs available to the
Linux arm64 GeneGalleon runtime (Python 3.12.15, NumPy 1.26.4, SciPy
1.17.1). OpenBLAS and OpenMP each used one thread per worker.

For each cell, a fresh process prepared the likelihood and discarded
one warm-up. The table gives median wall times in milliseconds, excluding
imports, initial alignment processing and file I/O.

| Workers | Joint evaluation, old | Joint evaluation, new | Saved mapping, old | Saved mapping, new | New free fit |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 462.03 | 129.89 | 591.13 | 151.44 | 5826 |
| 4 | 124.03 | 33.53 | 192.48 | 49.32 | 1543 |
| 8 | 99.34 | 24.31 | 152.32 | 37.34 | 1115 |
| 12 | 90.05 | 22.17 | 144.70 | 29.91 | 1062 |

- Joint evaluation times include the objective and all gradients. At
  the original lengths, update log kappa, log omega and log shape from
  the default start by i × (0.0003, 0.0001, −0.0002) for i from 1 to 9.
  Express length scores in log coordinates for comparison. Across these
  points and the warm-up, the maximum absolute objective difference
  was 3.21e−10 or less. Relative score differences were below 5.8e−8
  against the earlier finite differences.
- Mapping used seven calls to `map_branches` at the same b8c8914 fit.
  The log likelihood and statuses agreed. The maximum relative
  difference across dN, dS and omega was below 1.2e−14. At eight
  workers, mapping peak RSS fell from 455 to 375 MiB. Reusing forward
  partials raised peak RSS for the joint evaluation from 321 to 360 MiB
  and for serial mapping from 200 to 319 MiB.
- Free fits used three runs from the original lengths and defaults.
  Each returned the same results across worker counts. The new search
  converged after 40 iterations with kappa 1.59809, omega 0.046323,
  shape 1.28078 and log likelihood −86,191.100. The earlier fit above
  reached −86,328.374 after 227 iterations. The changed gradients and
  coordinates can lead to a different local optimum. Use `--model-in`
  to reproduce the earlier model. The two free fits are unsuitable
  for a like-for-like speed comparison.

Parallel efficiency is the one-worker time divided by the product of
worker count and elapsed time. At eight workers it rose from 58.1% to
66.8% for the joint evaluation and from 48.5% to 50.7% for mapping.
These ratios depend on the runtime. On native macOS 27.0.1 (Python
3.14.7, NumPy 2.5.3, SciPy 1.17.1) the corresponding eight-worker times
fell from 67.73 to 15.68 ms and from 135.28 to 23.66 ms. Efficiencies
changed from 41.2% to 40.0% and 34.3% to 33.9%. Native macOS produced
byte-identical new TSVs and model JSON with 1, 4, 8, 12 and auto workers.

For a process-level check, the same Linux runtime ran the two commands
under [Save and replay](../guides/MAPDNDS.md#save-and-replay) with
`--threads 1` or `--threads 8` on both commands. Median elapsed time
over three pairs after one warm-up was 7.118 s or 2.292 s respectively.
This includes two process launches and all input and output. It excludes
container startup, GeneGalleon orchestration and archiving. Both runs
produced byte-identical JSON, TSV and Newicks. The eight-worker replay
command alone on the b8c8914 model took 0.727 s before and 0.613 s after
the change. Startup and file processing account for much of its cost.

## Ten thousand tips

The 10,000-tip check used two simulated alignments on balanced rooted
trees with 19,998 edges. For each alignment, NumPy's default generator
started at seed 73. Each internal node split its tip interval at the
midpoint. Branch lengths were drawn uniformly from 0.015 to 0.14 in
preorder. Sites started at uniform sense codons and evolved by exponential
waiting times under GY94 with uniform equilibrium frequencies, kappa 2,
omega 0.3 and four equal-probability gamma rates with shape 0.8. Each
site retained its sampled rate throughout the tree.

On an Apple M2 Max with macOS 27.0.1, Python 3.14.7, NumPy 2.5.3 and
SciPy 1.17.1, OpenBLAS, OpenMP and Accelerate each had a one-thread
limit. For 256 codons the following timings used separate processes
and three calls after one warm-up. They exclude input, pattern setup
and writing. RSS is the peak over the entire process in MiB.
Both revisions used the same input lengths, generating parameters
and alignment-derived F3X4 frequencies. Joint evaluation includes all
length and shared parameter derivatives.

| Revision | Workers | Joint seconds | Joint RSS | Mapping seconds | Mapping RSS |
| --- | ---: | ---: | ---: | ---: | ---: |
| 410c381 | 8 | 8.577 | 2352 | 11.144 | 1983 |
| 5d987c7 | 1 | 4.413 | 444 | 3.366 | 466 |
| 5d987c7 | 4 | 1.853 | 506 | 1.452 | 546 |
| 5d987c7 | 8 | 1.061 | 570 | 0.896 | 608 |

The new results agreed exactly across these worker counts. Against
410c381 the maximum absolute difference in the joint negative log
likelihood was 2.33e−10, and in any gradient component 1.06e−10 or
less. For both 256 and 1,000 codons, the fixed-model mapping likelihood
and statuses matched, with maximum relative differences below 4e−15 in
dN, dS and omega. Mapping 1,000 codons took 2.320 s with eight workers
on the new code (median of three after warm-up).

The following separate runs used the two commands in
[Save and replay](../guides/MAPDNDS.md#save-and-replay) with
`--threads 8`, default free estimation and both Newick outputs.
These are individual elapsed times including startup and file I/O.
They illustrate feasibility on these inputs. Tree shape, alignment
diversity and optimizer iterations affect cost.

| Codons | Fit seconds | Replay seconds | Larger peak RSS (MiB) | Iterations | Kappa | Omega | Shape |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 256 | 34.49 | 2.56 | 639 | 28 | 2.06069 | 0.30900 | 0.79512 |
| 1,000 | 50.60 | 4.73 | 1074 | 16 | 2.04585 | 0.30443 | 0.79519 |

With unscaled optimizer steps on the 256-codon case the first trial
hit all three shared parameter bounds. The search returned to the
starting point and reported convergence at log likelihood −1,764,623.76.
Scaling the coordinates and the gradient stopping tolerance in matching
units gave −1,742,928.98. Of 19,997 identifiable lengths, 82 were at
a bound for 256 codons and none for 1,000. Use the saved fit diagnostics
when interpreting estimates on short branches.

The final Linux arm64 GeneGalleon image (NWKIT 07692d0) also ran
the two workflow stages on 256 codons, including parameter ZIP restart,
cache reuse and integration into the branch statistics. The workflow
fixture supplied names for all internal nodes including the root.
All 19,998 mapped rows had status `ok`. Across the two independent fits
the largest relative difference in branch omega was 2.82e−7 or less.
For 1,000 codons, replaying the same saved model on Linux and macOS
gave maximum relative differences below 1.8e−15 in dN, dS and omega.

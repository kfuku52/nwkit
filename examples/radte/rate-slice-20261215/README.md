# RADTE conditional rate slices

**Use rate slices for sensitivity analysis.** In all four paired comparisons,
nominal 95% slices missed the true duplication age more often than the
profile intervals. Profile also missed nominal coverage in some settings.
See the [command guide](../../../docs/guides/RADTE.md#uncertainty-and-diagnostics)
for the node types, supported estimators and interpretation of fixed ages.

## Independent families

The [protocol](protocol.md) fixed these runs before generation. The two
branch-only rows reuse the same 1,000 families. The two sequence rows have
disjoint seeds. Each pair of methods started from exactly the same point fit.
All methods returned intervals on every requested family. Each cell gives
coverage, its 95% Wilson interval in percent, and the median interval width in
the original time units.

| Input and log-rate SD | Rate slice | Profile | Exact log duration |
|---|---|---|---|
| Root, known SD | 903/1,000 (88.3–92.0), 8.60 | 958/1,000 (94.4–96.9), 10.68 | 958/1,000 (94.4–96.9), 10.68 |
| Root, estimated SD | 744/1,000 (71.6–77.0), 6.33 | 858/1,000 (83.5–87.8), 9.34 | 945/1,000 (92.9–95.8), 14.26 |
| Nested, GTR+R4, 126 sites | 195/250 (72.5–82.7), 2.59 | 247/250 (96.5–99.6), 4.41 | Ineligible |
| Nested, GTR+R4, 2,000 sites | 196/250 (72.9–83.1), 1.40 | 232/250 (88.9–95.4), 2.21 | Ineligible |

The four-tip root case has two copies of a two-species tree with a shared
speciation age of 10 and a true duplication age of 20. Its substitution
lengths are observed directly. With known log-rate SD σ and inactive bounds,
the fitted log duration above age 10 depends on the difference of two sample
means, over two stem and four descendant branches. Its variance is
σ²(1/2 + 1/4). The slice freezes the fitted rate mean and uses σ²/2 instead.
Consequently its idealized 95% coverage is
`2 Φ(1.96 √(4/6)) − 1 ≈ 89.05%`. Undercoverage is possible even with exact
lengths, a correct clock and no uncertainty in the species ages.

The six-tip sequences have a duplication at 7.5 between species ages 5 and 10.
The independent simulator uses matrix exponentials, equal equilibrium
frequencies, GTR exchangeabilities (1, 3, 0.75, 1.25, 2, 1) and four equally
likely site rates (0.15, 0.5, 1.05, 2.3). Each site keeps its rate across the
tree. Both methods condition on the unclocked GTR+R4 prefit and estimated SD.
The profile refits other free parameters. The slice holds all other ages,
substitution lengths and clock parameters fixed. The comparisons do not
measure robustness to topology or reconciliation errors.

### Reproduce the comparisons

Run from the repository root after building the Cython extensions. Each run
writes family-level rows, input hashes, source metadata and a summary.

```bash
export PYTHONPATH="$PWD" OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
study=examples/radte/rate-slice-20261215
work=$(mktemp -d)
compare_intervals() {
    local label=$1
    shift
    python tools/validate_radte_intervals.py --study-role validation \
        --protocol "$study/protocol.md" --output "$work/$label" \
        --generator independent --methods rate-slice profile "$@"
}
compare_intervals known exact-log-duration --branch-only --sites 50 \
    --families 1000 --seed 26610000 --fit-rate-sd 0.3
compare_intervals estimated exact-log-duration --branch-only --sites 50 \
    --families 1000 --seed 26610000
compare_intervals short --scenario nested --species 4 --families 250 \
    --generate-model gtr+r4 --fit-model gtr+r4 --inference joint-map \
    --likelihood exact --sites 126 --seed 26620000
compare_intervals long --scenario nested --species 4 --families 250 \
    --generate-model gtr+r4 --fit-model gtr+r4 --inference joint-map \
    --likelihood exact --sites 2000 --seed 26630000
```

## Separate 10,000-tip stress test

One simulated tree has 5,000 terminal duplications and 4,999 fixed
speciations. Duplication ages are uniform between 15% and 85% of each
parent age. Log rates have SD 0.3 and median substitution rate 0.06.
These are descriptive fractions within a single tree. All nodes share
the fitted clock, so independent-family binomial intervals would be misleading.

| Input | Fitted or supplied SD | True ages in the slice |
|---|---:|---:|
| Branch lengths, supplied SD | 0.300 | 4,739/5,000 (94.78%) |
| Branch lengths, fitted SD | 0.258 | 4,531/5,000 (90.62%) |
| 126 GTR+R4 sites, fitted SD | 2.232 | 4,465/5,000 (89.30%) |

The high fitted sequence SD illustrates the effect of noisy length estimates
on a short alignment. The timing comparison below replays **the same fitted
sequence point** from the output tables. It times the entire interval function,
including chronology constraints and sparse data preparation. It excludes
the likelihood fit, input parsing and output. The 10,000-tip profile was
not run.

| NWKIT | Median ms (10th–90th percentile) | Peak traced allocation |
|---|---:|---:|
| c2421db | 26.39 (25.64–27.32) | 1,538,321 bytes |
| deec8b6 | 3.09 (3.06–3.12) | 817,564 bytes |

Apple M2 Max, macOS arm64, Python 3.14.7, NumPy 2.5.5, SciPy 1.17.1.
Three warmups, 31 timed calls and a separate tracemalloc call per build.
Both builds matched the saved endpoints to within 1.5e-15 time units and
returned the same domain-limit status. Traced allocation excludes the
resident input and point fit. The 8.5-fold speedup applies only to the slice.
One full sequence run took 88.8 s, dominated by the unclocked prefit and
dating optimization. The adaptive search can intentionally give a different
endpoint if the old grid skipped an earlier crossing.

### Reproduce the stress test

Use the same shell settings as above. The starting model uses the generating
parameters. The prefit is free to change them.

```bash
paired="$work/paired"
python "$study/paired.py" generate "$paired"
fit_paired_tree() {
    local label=$1
    shift
    python -m nwkit radte --gene-tree "$paired/gene.nwk" \
        --species-tree "$paired/species.nwk" --species-map-tsv "$paired/mapping.tsv" \
        --reconcile lca --max-age 100 --uncertainty rate-slice \
        --out-prefix "$paired/$label" "$@"
}
fit_paired_tree known --rate-sd 0.3
fit_paired_tree estimated
fit_paired_tree seq --alignment "$paired/dna.fa" -m GTR+R4 --sequence-threads 8 \
    --inference auto --likelihood auto \
    --initial-model 'GTR{1,3,0.75,1.25,2}+F+R4{0.25,0.15,0.25,0.5,0.25,1.05,0.25,2.3}'
python "$study/paired.py" measure "$paired"
```

To compare builds, repeat only `measure` with `PYTHONPATH` set to the other
built checkout. Keep the input and output tables unchanged.

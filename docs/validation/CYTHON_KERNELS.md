# Cython kernels in NWKIT 0.48.0

The largest effect of threading in this comparison was on Brownian covariance.
On a 2,048-tip balanced tree, compiling the calculation cut the median from
99.33 to 51.35 ms with one worker. Allowing four workers reduced it to 15.41 ms.
The 512-tip κ regression took 2.23 s including optimization, down from 3.09 s.
Its remaining work includes tree transformations and linear algebra.

## Measurements on 2026-12-12

Median wall time in milliseconds after one warmup and seven timed runs per
case. The ratio divides the 0.47.24 median by the default 0.48.0 median.
The one-worker limit applies only to covariance. All runs used one BLAS thread.

| Operation and synthetic input | 0.47.24 | 0.48.0, one worker | 0.48.0, default | Ratio |
| --- | ---: | ---: | ---: | ---: |
| Brownian covariance, balanced, 2,048 tips | 99.326 | 51.352 | 15.410 | 6.45× |
| Brownian covariance, ladder, 1,024 tips | 53.885 | 53.346 | 15.313 | 3.52× |
| Decode and join clade names, ladder, 1,024 tips | 21.655 | 9.506 | 9.551 | 2.27× |
| Multivariate ASR geometry, 512 tips, partial observations | 31.996 | 15.332 | 15.453 | 2.07× |
| DTT, 512 tips, 64 simulations, one trait | 10.266 | 1.502 | 1.496 | 6.86× |
| DTT, 512 tips, 64 simulations, three traits | 30.562 | 27.343 | 26.981 | 1.13× |
| Tree whitening, balanced, 1,024 tips × 128 columns | 1.539 | 0.449 | 0.528 | 2.92× |
| Tree whitening, ladder, 1,024 tips × 128 columns | 4.210 | 1.443 | 1.471 | 2.86× |
| Topological path difference, balanced and ladder, 2,048 tips | 56.099 | 39.031 | 38.907 | 1.44× |
| WGD birth–death transition, upper count 256 | 1.193 | 0.139 | 0.138 | 8.67× |
| WGD birth–death transition, upper count 512 | 3.121 | 0.664 | 0.684 | 4.56× |
| Gaussian PGLS fit, estimated κ, REML, ladder, 512 tips | 3094.909 | 2682.513 | 2229.999 | 1.39× |

The runner checks SHA-256 digests of the shape, dtype and bytes of every
returned value outside the timed region. All twelve comparisons matched the
baseline on this host in both configurations. The κ fit checks coefficients,
their covariance, objective, fitted κ, evolutionary rate and convergence flag.
The seven default fit times spanned 1.93–2.53 s against 2.93–3.20 s on 0.47.24.
The other rows time individual operations. File I/O, imports and fixture setup
are excluded. Different tree shapes, hardware and numerical libraries can
change both timings and floating-point rounding.

Numeric loops release the GIL. Only the unit-loading covariance path starts
threads, with disjoint row ranges and a minimum of 512 requested nodes.
[Thread limits](../guides/CLI_TSV_CONVENTIONS.md#configuration-and-external-resources)
allow serial use. Python label handling retains the GIL. DTT keeps the seeded
NumPy draws and multivariate dot products, so a multi-trait run benefits less
from the compiled propagation step. WGD uses the geometric recurrence for
ancestral count bounds of at least 256.

For the 2,048-tip covariance case, median peak allocation observed with
`tracemalloc` was 33.89 MiB before and 32.75 MiB after. Each of three separate
measurements started tracing immediately before the warmed call and read
`get_traced_memory()[1]` while retaining the result. This excludes untracked
native memory and thread stacks. The dense float64 output alone uses 32 MiB
and still grows quadratically.

## Reproduction

Apple M2 Max, macOS 27.0.1 arm64, CPython 3.14.7, Cython 3.3.2, NumPy 2.5.5,
SciPy 1.17.1 and ETE4 4.4.0. Use an [editable build](../../DEVELOPMENT.md)
of 0.48.0 and run these commands from the repository root. The same
[benchmark script](../../tools/benchmark_kernels.py) constructs both sets
of fixtures. The baseline predates the native extension.

```sh
work=$(mktemp -d)
mkdir "$work/old"
git archive 04f5e53f72d4324242cb2369afca1a6b81bf83b7 | tar -xf - -C "$work/old"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
unset NWKIT_COVARIANCE_THREADS
python tools/benchmark_kernels.py --checkout "$work/old" --output "$work/before.json"
NWKIT_COVARIANCE_THREADS=1 python tools/benchmark_kernels.py \
  --baseline "$work/before.json" --output "$work/serial.json"
python tools/benchmark_kernels.py --baseline "$work/before.json" --output "$work/default.json"
```

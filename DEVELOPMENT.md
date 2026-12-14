# Developing NWKIT

Run commands below from the repository root. Use Python 3.10 or newer and an
isolated environment with the same development-tool constraints as CI:

```sh
python --version
python -m venv .venv
. .venv/bin/activate
python -m pip install -U pip
python -m pip install -c constraints-dev.txt -e '.[dev,image]'
```

Install C and C++17 compilers and Python development headers before the editable
build. Pip installs Cython >=3.1 and SciPy (for the Cython BLAS interface) in
its isolated build environment. Rerun `python -m pip install --no-deps -e .`
after editing a `.pyx` file, `nwkit/site_pruning.hpp` or `nwkit/sequence_workers.hpp`, changing compiler
options or switching Python versions. Both extensions must
match the interpreter running the checkout. A regular wheel installation can
be tested from outside the checkout to avoid importing the source directory.

The `test` and `dev` extras include Matplotlib and Pillow. The `image` extra
adds CairoSVG and needs native Cairo. See the [installation notes](README.md#optional-graphics).
To check the base install, install the wheel in a fresh environment and run
the [quick start](docs/guides/QUICK_START.md) outside the checkout before
installing any extras. Runtime dependency ranges are intentionally separate
from `constraints-dev.txt`; do not add upper bounds without a demonstrated
incompatibility.

Before reusing an environment, run its Python and check imports, not just
`pip check` (which checks metadata):

```sh
python -c 'import sys; assert sys.version_info >= (3, 10); print(sys.version)'
python -m pip check
python -c 'import nwkit._kernels, nwkit._sequence; print(nwkit._kernels.__file__, nwkit._sequence.__file__)'
python -c 'from ete4 import Tree; import numpy, scipy.linalg, scipy.sparse.linalg, pandas, matplotlib, PIL; assert len(list(Tree("(A:1,B:1);", parser=1).leaves())) == 2'
python -m nwkit --version
```

Success means all commands exit zero and the last prints the checkout version.
The SciPy submodule imports exercise compiled libraries that a top-level
`import scipy` can leave unloaded. Passing preflight is still not a substitute
for the affected command tests below.
Activate the environment first; a system `python3` may be older than supported.
If `.venv` belongs to another host/architecture or cannot start, preserve it and
create a separate environment with a working supported interpreter. On POSIX:

```sh
NWKIT_DEV_DIR=$(mktemp -d)
python -m venv "$NWKIT_DEV_DIR/venv"
. "$NWKIT_DEV_DIR/venv/bin/activate"
python -m pip install -c constraints-dev.txt -e '.[dev,image]'
```

If imports fail despite consistent package metadata, retain the traceback and
identify the failing binary/package before repairing only the isolated environment.
For an ETE wheel import failure, a same-version source rebuild is an option when
a compiler is available; do not change dependency versions to hide the problem.

### SciPy 1.18.0 / 1.18.1 matrix-exponential nontermination

These two versions are excluded from runtime metadata because a finite matrix
encountered by the full OU optimizer causes `scipy.linalg.expm` to stop making
progress inside `matrix_exponential_d` / `scipy_cblas_idamax`. This reproduces
outside NWKIT on Linux ARM64, Python 3.12.14, NumPy 2.5.3:

```python
import numpy as np
from scipy.linalg import expm

matrix = np.array([
    [-6.08572431674702e16, -1.1080979213680645e17],
    [-1.1080979240863336e17, -2.0176415639168192e17],
])
expm(matrix)
```

Run this reproducer in a disposable process with an external timeout: both
versions exceeded an eight-second timeout for this 2-by-2 input, and the full
suite remained in the same native call for over 35 minutes. SciPy 1.17.1
returns in under one millisecond on the same input and platform (its NaN
result is rejected by the existing OU objective). The incompatibility is in
the dependency; NWKIT does not replace its exponential or narrow the scientific
search. Remove an exclusion when that version's corrected upstream distribution
completes this reproducer and passes the full OU optimizer and release checks.
Future versions remain eligible; this is not a blanket upper bound.

### SciPy 1.15.3 wheel on macOS 27 ARM64 / Python 3.10

On macOS 27.0 (26A428), the PyPI `macosx_14_0_arm64` wheel for SciPy 1.15.3
fails to load `_spropack` with `__thread_bss` / `offset field is not zero`.
This also reproduces with `import scipy.sparse.linalg` outside NWKIT. A fresh
download matches the published wheel, so clearing pip's cache does not fix it.

For this specific failure, use the same SciPy version's compatible
`macosx_12_0_arm64` wheel in an isolated Python 3.10 environment. The platform
tag selects a different binary build; it does not change your macOS version.
After installing NWKIT in that environment, run:

```sh
python -c 'import platform, sys, scipy; assert sys.version_info[:2] == (3, 10) and platform.system() == "Darwin" and platform.machine() == "arm64" and scipy.__version__ == "1.15.3"'
NWKIT_SCIPY_WHEELS=$(mktemp -d)
python -m pip download --only-binary=:all: --no-deps \
  --platform macosx_12_0_arm64 --python-version 3.10 --implementation cp --abi cp310 \
  'scipy==1.15.3' --dest "$NWKIT_SCIPY_WHEELS"
python -m pip install --no-deps --force-reinstall \
  "$NWKIT_SCIPY_WHEELS/scipy-1.15.3-cp310-cp310-macosx_12_0_arm64.whl"
python -m pip check
python -c 'import scipy.linalg, scipy.sparse.linalg'
```

Then run [the quick start](docs/guides/QUICK_START.md) and the affected tests.
This recovery was verified with Python 3.10.21, including a PROPACK SVD and
the tree/ASR example. An unconstrained reinstall may select the failing wheel
again. This is a binary-build workaround, not a global SciPy version pin or a
claim that all macOS/Python 3.10 builds are broken. Retire it when the normally
selected upstream wheel passes the compiled imports and command tests on the
affected platform; do not patch installed binaries or suppress import errors.

### CPython 3.12.14 timed traceback hang on macOS ARM64

With the bundled CPython 3.12.14 runtime on Darwin 27 ARM64, an opt-in timed
traceback stalled inside CPython's `dump_frame` during the long heterogeneous
WGD bootstrap test under coverage. All four scientific replicates completed
and pytest reported the test as passed, but teardown then waited indefinitely
in `faulthandler.cancel_dump_traceback_later()`. Native process samples showed
the diagnostic thread spinning while the main thread waited for it.

For this observed runtime failure, use the standard local diagnostics setting:

```sh
NWKIT_CI_DIAGNOSTICS=0 python tools/check.py release
```

The release command still runs all regression tests, including slow cases,
branch coverage, security checks and distribution checks. Replicated studies
require `--run-studies` as described below; their scientific settings are preserved.
Re-enable optional timed traceback dumps when the Python runtime completes the
same long coverage test with `NWKIT_CI_DIAGNOSTICS=1`. Preserve the failed log
and native samples when diagnosing this condition; it is separate from a failed
scientific assertion.

### Official PAML for calibration integration checks

The real PAML prior tests reproduce samples below the specified fossil minimum
with the `4.10.8.iq2mc` executable supplied by IQ2MC. The same three fixtures pass
with a build of the default branch of [official PAML](https://github.com/abacus-gene/paml).
Use that executable first on `PATH` for the release checks. Keep the ages, priors,
tail probabilities and seed unchanged. Validate an IQ2MC executable against
`test_real_paml_consumes_angiocal_minimum_prior` before substituting it for these
calibration checks.

### GeneRax in a single-host container without SSH

Open MPI can attempt an SSH launch during GeneRax's singleton initialization.
If the container has no SSH client, select the local process manager for the
validation command:

```sh
OMPI_MCA_ras=^gridengine OMPI_MCA_plm=isolated \
OMPI_MCA_plm_rsh_agent=/bin/false OMPI_MCA_btl=^openib \
python tools/check.py release
```

This runs the real GeneRax fits with the same models and inputs. These settings
are for a single host; do not apply them to a multi-node MPI job.

CI regression jobs use four pytest processes on Linux/Windows and three on
macOS, with one BLAS/OpenMP thread per process. Every platform still runs its
complete selected regression suite; weekly/manual scientific studies retain
their serial execution. Quality CI combines branch coverage from all workers
through pytest-cov and retains the 80% floor. Local checks default to serial;
set `NWKIT_TEST_WORKERS=4` to reproduce parallel CI through `tools/check.py`.

## Choose the smallest useful check

| Command | Checks |
| --- | --- |
| `python tools/check.py quick` | Ruff lint/format, incremental mypy, regression tests except `slow` |
| `python tools/check.py quick -- tests/test_asr.py -k time_units` | The same static checks, with a focused pytest selection |
| `python tools/check.py test -- tests/test_numerical_invariance.py` | Only the requested regression tests, including `slow` |
| `python tools/check.py quick -- -m slow tests/test_regress.py` | Explicitly selected slow tests, plus static checks |
| `python tools/check.py full` | Uncached mypy, lint/format, dependency/security checks, **all regression tests** with branch coverage, complexity checks |
| `python tools/check.py test -- --run-studies -m study -s -rs` | Replicated scientific studies with their original protocols, without coverage |
| `python tools/check.py dist` | Independent wheel/sdist builds, archive contents, metadata and byte reproducibility |
| `python tools/check.py release` | `full` followed by `dist` |

Coverage collects both line and branch opportunities; the configured 80% gate
applies to coverage.py's combined percentage, not to branch-only coverage.

Pass pytest paths and options after `--` for `quick` and `test`. `full`, `dist`,
and `release` reject test-selection arguments to avoid accidentally reporting a
partial regression run as complete. `dist` clears the derived `build/`, `dist/`, and
`direct-dist/` directories; use a separate source copy if those contain
artifacts you need to keep.

The `slow` marker identifies expensive numerical/bootstrap or concurrency
regressions, not unreliable tests. Full source CI runs execute all of them,
except tests also marked `study`. The latter are repeated WGD count inference,
the 59-draw WGD null experiment and the 5,000-dataset Ks coverage experiment.
They are skipped by default, including direct pytest runs; `--run-studies`
enables them, and `-m study` selects only those experiments. Their datasets,
seeds, draws, thresholds and failure checks are unchanged. Small real bootstrap
and independent-reference regressions remain in routine tests; these do not
claim population error-rate or coverage validation.

The existing weekly/manual `Tests` workflow runs studies once on Linux/Python
3.14 without coverage. Push/PR matrices and quality checks run regressions.
Both lanes retain a two-hour execution budget. Rerun the affected study when
changing its scientific model or uncertainty method, following its local guide.
Weekly/manual runs have a separate concurrency group so ordinary pushes do not
cancel their studies. Their count-study JSON protocols, bootstrap statistics and
failure records remain available as CI artifacts for 14 days.
Keep small invariance tests and `tests/test_cli_contracts.py` in the quick
suite. The latter invokes the real parser and handler for every subcommand;
only external service boundaries are replaced with offline fixtures.

CI sets `NWKIT_CI_DIAGNOSTICS=1` for the existing test and quality jobs. The
same check entrypoint then prints bounded, escaped, line-terminated test-start
markers and individual test progress, and requests a
diagnostic stack after 600 seconds in a test; it does not terminate or retry
that test. `tools/ci_diagnostics.py` prints an allowlist of runtime,
package and BLAS metadata without a hostname or environment dump. An archived
replay mismatch reports its exact cell, replicate, lane and bootstrap seed.

### Select checks by change

Use the rows as starting points, then follow callers of changed shared helpers.
Pass selected paths to `python tools/check.py quick -- ...`; use `test` instead
when static checks already passed on the same code. Add a regression case for a
new behavior or verified bug rather than duplicating existing assertions.

| Changed surface | Minimum focused coverage |
| --- | --- |
| CLI options, command examples, shared TSV policy | `tests/test_cli.py tests/test_cli_contracts.py tests/test_interface_conventions.py`, plus the affected command's tests |
| Tree reading/writing or rootedness | `tests/test_util_tree_io.py tests/test_tree_outputs.py tests/test_rooting_state.py`, plus affected commands; staged writes also need `tests/test_output_transaction.py` |
| Numerical/model code | The affected model tests and its CLI consumer; shared Gaussian/regression changes also need `tests/test_numerical_invariance.py`. Preserve independent reference comparisons and include relevant `slow` cases explicitly |
| Drawing/media | Affected `tests/test_draw*.py` or `tests/test_image*.py`; inspect representative rendered outputs as described below |
| Check/build tooling | `tests/test_check_tools.py tests/test_distribution_reproducibility.py`, then the changed runner mode; package changes also need `dist` |
| Prose/agent instructions only | Verify linked paths and try changed commands; `dist` matches documentation CI. A plain patch-version bump does not require numerical tests by itself |

A small offline starting check exercises real command handlers, output schemas,
and CLI compatibility using pytest temporary directories:

```sh
python tools/check.py quick -- tests/test_cli.py tests/test_cli_contracts.py tests/test_interface_conventions.py
```

Expect a nonempty pytest selection, no failures, and successful lint/format/type
checks. Exit status 5 (no tests collected) is not success. Add `-rs` after `--`
to explain skipped tests. `quick` without targets still runs thousands of tests;
it is not a tiny smoke test. Explicit `-m` replaces its `not slow` selection.

### Cost and environment boundaries

- The focused CLI check above uses small local fixtures; image services and the
  legacy SHIFT backend are replaced at external boundaries. It does not validate
  those live services or the R backend itself.
- `slow` is a cost marker, not an offline/network marker. Optional IQ-TREE,
  IQ-TREE library worker, PAML/MCMCTree and R backend tests may skip when their
  runtimes are absent. Inspect the selected tests and report those skips; do not
  install/download external runtimes merely to make the summary green.
- `full`/`release` include `pip-audit`, which needs package/advisory service
  access. `dist`/`release` use isolated builds that may fetch build dependencies.
  A failed audit or unavailable network is an incomplete gate, not a pass.
- Calibration and benchmark programs under `tools/` and study scripts under
  `examples/` are separate from routine checks. Read the relevant guide and
  runtime/data requirements before running them; use small inputs and a fresh
  temporary output directory for exploratory work.

Before a requested push/release, use the complete delivery checks in
[RELEASING.md](RELEASING.md). Focused successes do not replace that gate.

## CI coverage

For core tree/Gaussian performance regressions, run the identical harness on
each source checkout (warmup plus three timed repetitions):

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  python tools/benchmark_core.py --checkout /path/to/checkout --output /tmp/core.json
```

It covers deep consensus construction, RF, star-tree sister IDs, interval
iteration, and a Gaussian profile fit. Compare numerical fields as well as
timings. Memory is peak Python allocation, not total process RSS. Run without
competing CPU workloads when making release performance claims.

`tools/ci_matrix.py` classifies both sides of renamed paths. All source changes
run full quality/security/coverage checks on Linux with the newest supported
Python, plus the complete regression suite on the minimum supported Python.

- Documentation-only changes build and inspect reproducible distributions
  without installing the numerical runtime dependencies. A plain patch-version
  change in `nwkit/__init__.py` does not turn this into a source run.
- Numerical changes retain the minimum/newest Python pair. Filesystem, drawing,
  CLI, and otherwise unclassified source changes also run macOS/Windows tests
  and a clean macOS image installation.
- Dependency/build/workflow changes, weekly runs, manual runs, and major/minor
  release version changes exercise all supported Python versions and platforms.
- Pushes are limited to the default integration branches, avoiding a duplicate
  branch-push run for ordinary pull requests. Superseded runs are cancelled.

Windows currently needs a source-path fix when building ETE4 4.4.0.
`tools/build_ete_windows.py` verifies the upstream source checksum and checks
that the exact patch site still exists. Its wheel is cached by OS, architecture,
Python and the build script hash (including the source checksum and patch).
Remove the workaround and cache when upstream fixes extension-module paths or
provides a compatible Windows wheel; revalidate Windows before removing it.
This CI workaround is not a runtime ETE upper bound.

## Keep complexity from growing

`tools/check_maintainability.py` measures individual functions, methods and nested
functions. Both existing and new functions have a hard ceiling of 40. Increases
relative to `tools/complexity_baseline.json` produce review warnings rather than
failing the check. Average complexity is informational, so deleting small
functions cannot make a cleanup fail. Complexity is a branching heuristic, not
a correctness or readability score; split functions only along useful responsibilities.

After reviewing changes and running the relevant tests, update the comparison
baseline when appropriate:

```sh
python tools/check_maintainability.py --update-baseline
```

The updater checks hard limits first, then records current values (including
reviewed increases) and removes deleted entries. It never changes a hard limit.
Exceptions belong in `tools/complexity_exceptions.json` and require an explicit
limit above 40, a rationale, and existing test-file paths documenting the
relevant coverage. Those tests must be run; listing them is not proof of success.
The legacy `draw_main` limit of 50 is preserved as a documented exception.
Review exception changes explicitly; never raise a limit merely to pass a check.
For an unchanged function moved to another module, move its baseline and any
exception keys with it and review that move. Remove exceptions for deleted functions.

Ruff formatting remains mandatory. Apply `python -m ruff format` to edited files
before committing; CI continues to use `ruff format --check`.

Drawing stages exchange the typed records in `draw_types.py`. Input readers and
primitives live in `draw_helpers.py`, validation/measurement/layout in
`draw_setup.py`, ordered rendering and quality evaluation in `draw_render.py`,
and image/report serialization in `draw_output.py`. `draw.py` keeps the command
entrypoint and orchestration. Preserve artist order, coordinates, and existing
option meanings when changing these boundaries.

## Measure actual behavior before and after

For the Cython paths, follow the [kernel and PGLS comparison](docs/validation/CYTHON_KERNELS.md).
It includes serial and threaded runs and checks the returned arrays byte for
byte. For any benchmark that imports a checkout at 0.48.0 or later, build its
extension in place first using the editable installation above.

Use the model suite for patristic distances, Gaussian processes, Mk fitting,
native SHIFT, WGD count transitions and RADTE. Build both extensions with the
same Python and compiler, and use one BLAS thread as in the kernel comparison.
The suite checks output digests after a warmup and each of seven timed runs.
The optional `--peak` reports the median of three separate `tracemalloc` peaks
in MiB. These exclude untracked native allocations and thread stacks.

```sh
work=$(mktemp -d)
python tools/benchmark_kernels.py --models --peak --checkout /path/to/old/source \
    --output "$work/before.json"
python tools/benchmark_kernels.py --models --peak --baseline "$work/before.json" \
    --output "$work/after.json"
```

### RADTE sequence likelihood and gradients

Run `tools/benchmark_radte_sites.py` on macOS or Linux with each checkout's
compiled extensions. The reference is NWKIT `86dcd50`. Its G4 case uses the
original public implementation. For R4/R8 the benchmark combines the old
per-category evaluator with explicit mixture weights, since that version
lacks a native FreeRate fit. These are **fixed** parameters. The benchmark
excludes input parsing, initialization, model optimization and dating.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
work=$(mktemp -d)
old=/path/to/compiled/86dcd50
for model in gtr lg gy94; do
  for size in 64:384 256:256 2048:64; do
    for mix in G4 R4 R8; do
      python tools/benchmark_radte_sites.py "$model" "$mix" "${size%:*}" "${size#*:}" \
        --checkout "$old" --write-reference "$work"
      python tools/benchmark_radte_sites.py "$model" "$mix" "${size%:*}" "${size#*:}" \
        --compare "$work"
    done
  done
done
```

Each process builds a balanced tree with a synthetic alignment (seed 347),
warms up once and reports the median of five evaluations and peak process
RSS. The comparison checks negative log likelihood and every branch gradient
(`atol=1e-7`, `rtol=1e-9`), then requires identical repeats. Add `--threads 4`
to the comparison command to measure category parallelism. Peak RSS includes
the interpreter, native memory pools and the warmup. Repeat whole processes
when comparing peak memory.

For the native multicore comparison, use a compiled `c7a1103` checkout as
the baseline. Both checkouts support FreeRate. In the same single-threaded
BLAS environment, compare one, four and eight threads in separate processes.
`G1` is a single homogeneous rate. Replace it with `R4` or `R8` to exercise
the combined category and subtree scheduler.

```sh
old=/path/to/compiled/c7a1103
work=$(mktemp -d)
python tools/benchmark_radte_sites.py gy94 G1 256 256 --checkout "$old" --write-reference "$work"
for n in 1 4 8; do
  python tools/benchmark_radte_sites.py gy94 G1 256 256 --checkout "$old" --threads "$n" --compare "$work"
  python tools/benchmark_radte_sites.py gy94 G1 256 256 --threads "$n" --compare "$work"
done
```

The same script accepts 10,000 tips. To compare large-tree kernels, use
a compiled `a497539` checkout or later. The original per-category reference
can require several GiB for the branch-by-pattern gradient array.

```sh
old=/path/to/compiled/a497539
work=$(mktemp -d)
python tools/benchmark_radte_sites.py gtr R4 10000 128 --threads 8 --checkout "$old" --write-reference "$work"
python tools/benchmark_radte_sites.py gtr R4 10000 128 --threads 8 --compare "$work"
```

### Command benchmarks

The benchmark runner imports the selected checkout in a fresh process for each
repetition and uses one BLAS/OpenMP thread. `--baseline` can point at an archived
source tree; it does not need an installed baseline package or a Git checkout.

```sh
python tools/benchmark.py --case version --baseline /path/to/old/source
python tools/benchmark.py --case help --baseline /path/to/old/source
python tools/benchmark.py --case regress-help --baseline /path/to/old/source
python tools/benchmark.py --case root-mad --tips 1024 --repeat 6 --baseline /path/to/old/source
python tools/benchmark.py --case root-mad-short --tips 1024 --repeat 6 --baseline /path/to/old/source
python tools/benchmark.py --case subtree --tips 128 --repeat 6 --baseline /path/to/old/source
python tools/benchmark.py --case reconcile --tips 1024 --repeat 6 --baseline /path/to/old/source
python tools/benchmark.py --case gaussian --tips 512 --repeat 3 --baseline /path/to/old/source
python tools/benchmark.py --case asr-mixture --tips 128 --repeat 3 --baseline /path/to/old/source
python tools/benchmark.py --case asr-threshold --tips 64 --repeat 3 --baseline /path/to/old/source
python tools/benchmark.py --case glmm-poisson --tips 512 --repeat 3 --baseline /path/to/old/source
```

The gene-tree cases use a shuffled, balanced family with up to 128 species.
`root-mad-short` sets one terminal length to 1e-8 to exercise exact arithmetic.
Compare the median after discarding the first run per checkout. The runner checks
the full tree or TSV output digest on every run.

JSON output includes wall time, process peak RSS, and comparable outputs. CLI
time includes command-module imports and parsing; Gaussian time covers fitting
after imports and fixture construction. RSS includes the entire child process;
it is reported as `null` on Windows, where `resource` is unavailable. The Gaussian
case uses a seeded balanced tree, one response/predictor, REML, and automatic
lambda estimation. It is not a benchmark of every family or tree shape.
The Mk mixture case uses a fixed ER base rate and fits four gamma rate
categories to 16 seeded three-state characters. It compares the likelihood,
shape, category rates, category and node posterior probabilities, and
convergence. The threshold case fits a four-state character with two seeded
chains. It compares thresholds, node probabilities, and liability moments.
A change in random-number consumption can change individual MCMC runs.
Compare results across multiple seeds and inspect convergence before
interpreting differences between samplers.
The Poisson GLMM case uses one predictor and a simulated phylogenetic random
effect. It compares coefficients, coefficient covariance, variance components,
random modes, likelihood, and convergence and boundary flags. Random modes
use an absolute tolerance of `5e-6` on the log-count scale.

CLI output hashes ignore only the package version. Gaussian coefficients,
coefficient covariance, likelihood, evolutionary parameter, variance components
and convergence status are compared (`rtol=1e-4`, `atol=1e-6` for numbers); a
mismatch fails the command. Inspect actual numerical differences as well as
the pass/fail result. Do not run other numerical jobs during timing, and report
the environment, repetitions and output-equivalence check with any speed claim.

Scalar likelihood searches retain all objective values but at most two complete
fits, releasing cached arrays after selecting the winner. Ordinary automatic
lambda fits also reuse one validated Brownian covariance: tip variances stay
fixed while shared covariances scale with lambda. Preserve resource-limit
exceptions instead of turning them into invalid likelihood candidates. Regression
tests explicitly cover that contract and the lifetime of evicted arrays.

For drawing changes, compare deterministic SVGs/reports and inspect representative
rendered layouts, including time annotations and tip images, in addition to running
the drawing tests. For release checks, see [RELEASING.md](RELEASING.md).

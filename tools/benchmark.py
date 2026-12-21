"""Compare CLI and statistical workloads in isolated, single-threaded processes."""

import argparse
import contextlib
import hashlib
import io
import json
import math
import os
import runpy
import subprocess
import sys
import time
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
CLI_ARGUMENTS = {
    "version": ["--version"],
    "help": ["--help"],
    "regress-help": ["regress", "--help"],
}


TREE_CLI_CASES = ("root-mad", "root-mad-short", "subtree", "reconcile")


def gene_tree_arguments(case, tips):
    """Build a reproducible gene family before timing CLI imports and execution."""
    import random

    rng = random.Random(32)
    species = [f"Genus_species{i}" for i in range(min(tips, 128))]
    genes = [f"{species[i % len(species)]}_g{i}" for i in range(tips)]
    random.Random(43).shuffle(genes)

    def newick(names):
        def subtree(group, root=False):
            if len(group) == 1:
                label = group[0]
                if case == "root-mad-short" and label.endswith("_g0"):
                    return label + ":1e-8"
            else:
                mid = len(group) // 2
                label = f"({subtree(group[:mid])},{subtree(group[mid:])})"
            return label + (";" if root else f":{rng.uniform(0.01, 0.5):.8f}")

        return subtree(names, root=True)

    source = ["--infile", newick(genes)]
    if case in {"root-mad", "root-mad-short"}:
        return ["root", "--method", "mad", *source]
    if case == "subtree":
        return [
            "subtree",
            *source,
            "--leaves",
            genes[0],
            "--orthogroup",
            "yes",
            "--dup-conf-score-threshold",
            "0",
        ]
    return ["reconcile", *source, "--species-tree", newick(species), "--tree-id", "OG1"]


def gaussian_workload(tips):
    import numpy as np
    from ete4 import Tree

    from nwkit.ordinary_regression import _fit_ordinary_gaussian

    nodes = []
    for index in range(tips):
        leaf = Tree()
        leaf.name, leaf.dist = f"T{index}", 1.0
        nodes.append(leaf)
    while len(nodes) > 1:
        parents = []
        for index in range(0, len(nodes), 2):
            if index + 1 == len(nodes):
                parents.append(nodes[index])
                continue
            parent = Tree()
            parent.dist = 1.0
            parent.add_child(nodes[index])
            parent.add_child(nodes[index + 1])
            parents.append(parent)
        nodes = parents
    tree = nodes[0]
    tree.dist = 0.0
    names = list(tree.leaf_names())
    rng = np.random.default_rng(1234)
    predictor = rng.normal(size=tips)
    design = np.column_stack([np.ones(tips), predictor])
    response = 0.7 + 1.3 * predictor + rng.normal(size=tips)
    start = time.perf_counter()
    fit = _fit_ordinary_gaussian(
        response,
        design,
        np.zeros(tips),
        tree,
        names,
        evolution_model="lambda",
        evolution_parameter=None,
        branch_length="original",
        custom_covariance=None,
        reml=True,
    )
    elapsed = time.perf_counter() - start
    return elapsed, {
        "beta": fit["beta"].tolist(),
        "beta_covariance": fit["beta_covariance"].tolist(),
        "evolution_parameter": fit["evolution_parameter"],
        "objective": fit["objective"],
        "component_variances": fit["component_variances"],
        "optimizer_converged": bool(fit["optimizer_converged"]),
    }


def asr_mixture_workload(tips):
    import numpy as np
    from benchmark_asr_models import _inputs

    from nwkit.asr import compute_mk_mixture_marginals

    tree, _, _ = _inputs(tips)
    names = list(tree.leaf_names())
    states = ["0", "1", "2"]
    rng = np.random.default_rng(725)
    indicators = np.eye(len(states))
    observed = {}
    likelihoods = {}
    for character in range(16):
        values = rng.integers(0, len(states), size=tips)
        observed[character] = {
            name: states[index] for name, index in zip(names, values, strict=True)
        }
        likelihoods[character] = {
            name: indicators[index] for name, index in zip(names, values, strict=True)
        }
    start = time.perf_counter()
    posterior, fit = compute_mk_mixture_marginals(
        tree, states, observed, likelihoods, rate=0.6, categories=4
    )
    return time.perf_counter() - start, {
        "log_likelihood": fit["log_likelihood"],
        "gamma_shape": fit["gamma_shape"],
        "rates": fit["mixture_category_rates"].tolist(),
        "category_probabilities": [
            values.tolist()
            for values in fit["category_posterior_by_character"].values()
        ],
        "node_probabilities": [
            [values.tolist() for values in character.values()]
            for character in posterior.values()
        ],
        "optimizer_converged": bool(fit["optimizer_success"]),
    }


def asr_threshold_workload(tips):
    import numpy as np
    from benchmark_asr_models import _inputs

    from nwkit.threshold_asr import compute_threshold_marginals

    tree, _, _ = _inputs(tips)
    states = ("0", "1", "2", "3")
    indicators = np.eye(len(states))
    names = list(tree.leaf_names())
    observed = {name: states[index % len(states)] for index, name in enumerate(names)}
    likelihoods = {
        name: indicators[index % len(states)] for index, name in enumerate(names)
    }
    start = time.perf_counter()
    posterior, fit = compute_threshold_marginals(
        tree,
        states,
        observed,
        likelihoods,
        burnin=40,
        num_samples=120,
        chains=2,
        seed=14758,
        _tree_validated=True,
    )
    return time.perf_counter() - start, {
        "thresholds": fit.thresholds,
        "node_probabilities": [values.tolist() for values in posterior.values()],
        "liability_moments": [
            [marginal.mean, marginal.variance]
            for marginal in fit.liability_marginals.values()
        ],
    }


def glmm_poisson_workload(tips):
    import numpy as np
    from benchmark_asr_models import _inputs

    from nwkit.evolution import evolutionary_covariance_factory
    from nwkit.phylogenetic_glmm import fit_phylogenetic_glmm

    tree, _, _ = _inputs(tips)
    factory = evolutionary_covariance_factory(tree, list(tree.leaf_names()))
    covariance = factory(None)
    rng = np.random.default_rng(149)
    predictor = rng.normal(size=tips)
    latent = np.linalg.cholesky(covariance) @ rng.normal(size=tips)
    latent /= np.sqrt(np.diag(covariance).mean())
    design = np.column_stack([np.ones(tips), predictor])
    response = rng.poisson(np.exp(0.65 + 0.25 * predictor + 0.9 * latent))
    start = time.perf_counter()
    fit = fit_phylogenetic_glmm(response, design, factory, family="poisson")
    return time.perf_counter() - start, {
        "coefficients": fit.coefficients.tolist(),
        "coefficient_covariance": fit.coefficient_covariance.tolist(),
        "component_variances": dict(fit.component_variances),
        "random_modes": fit.random_modes.tolist(),
        "log_likelihood": fit.log_likelihood,
        "boundary_warning": fit.boundary_warning,
        "optimizer_converged": fit.optimizer_converged,
    }


STATISTICAL_WORKLOADS = {
    "gaussian": gaussian_workload,
    "asr-mixture": asr_mixture_workload,
    "asr-threshold": asr_threshold_workload,
    "glmm-poisson": glmm_poisson_workload,
}


def peak_rss_bytes():
    try:
        import resource
    except ImportError:
        return None  # resource is unavailable on Windows
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak if sys.platform == "darwin" else peak * 1024


def worker(args):
    sys.path.insert(0, str(args.checkout))
    if args.case in STATISTICAL_WORKLOADS:
        elapsed, result = STATISTICAL_WORKLOADS[args.case](args.tips)
    else:
        stream = io.StringIO()
        arguments = (
            gene_tree_arguments(args.case, args.tips)
            if args.case in TREE_CLI_CASES
            else CLI_ARGUMENTS[args.case]
        )
        sys.argv = ["nwkit", *arguments]
        start = time.perf_counter()
        with contextlib.redirect_stdout(stream):
            try:
                runpy.run_module("nwkit.cli", run_name="__main__")
            except SystemExit as exc:
                if exc.code not in (None, 0):
                    raise
        elapsed = time.perf_counter() - start
        from nwkit import __version__

        output = stream.getvalue()
        # A required patch-version bump is not a change to command behavior.
        if args.case in CLI_ARGUMENTS:
            output = output.replace(__version__, "<version>")
        result = {"stdout_sha256": hashlib.sha256(output.encode()).hexdigest()}
    print(
        json.dumps(
            {
                "wall_seconds": elapsed,
                "peak_rss_bytes": peak_rss_bytes(),
                "result": result,
            }
        )
    )


def equivalent(first, second, *, absolute_tolerances=None, absolute_tolerance=1e-6):
    if isinstance(first, dict) and isinstance(second, dict):
        tolerances = {} if absolute_tolerances is None else absolute_tolerances
        return first.keys() == second.keys() and all(
            equivalent(
                first[key],
                second[key],
                absolute_tolerance=tolerances.get(key, absolute_tolerance),
            )
            for key in first
        )
    if isinstance(first, list) and isinstance(second, list):
        return len(first) == len(second) and all(
            equivalent(a, b, absolute_tolerance=absolute_tolerance)
            for a, b in zip(first, second, strict=True)
        )
    if isinstance(first, (int, float)) and not isinstance(first, bool):
        return math.isclose(first, second, rel_tol=1e-4, abs_tol=absolute_tolerance)
    return first == second


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case",
        choices=[*CLI_ARGUMENTS, *TREE_CLI_CASES, *STATISTICAL_WORKLOADS],
        default="version",
    )
    parser.add_argument("--checkout", type=Path, default=PROJECT_ROOT)
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--tips", type=int, default=256)
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    args.checkout = args.checkout.resolve()
    if args.tips < 3 or args.repeat < 1:
        parser.error("--tips must be at least 3 and --repeat must be positive")
    if args.case == "asr-threshold" and args.tips < 4:
        parser.error("--case asr-threshold requires at least four tips")
    if args.worker:
        worker(args)
        return
    environment = os.environ.copy()
    environment.update(
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        MKL_NUM_THREADS="1",
    )
    sources = [("current", args.checkout)]
    if args.baseline is not None:
        sources.insert(0, ("baseline", args.baseline.resolve()))
    records = []
    for repetition in range(args.repeat):
        for label, checkout in sources:
            if not (checkout / "nwkit" / "__init__.py").is_file():
                parser.error(f"Checkout does not contain NWKIT: {checkout}")
            completed = subprocess.run(
                [
                    sys.executable,
                    str(Path(__file__).resolve()),
                    "--worker",
                    "--case",
                    args.case,
                    "--tips",
                    str(args.tips),
                    "--checkout",
                    str(checkout),
                ],
                cwd=checkout,
                env=environment,
                capture_output=True,
                text=True,
            )
            if completed.returncode:
                raise RuntimeError(
                    f"Benchmark failed for {checkout}:\n{completed.stderr}"
                )
            record = json.loads(completed.stdout)
            record.update(label=label, checkout=str(checkout), repetition=repetition)
            records.append(record)
    tolerances = {"random_modes": 5e-6} if args.case == "glmm-poisson" else None
    matched = all(
        equivalent(
            records[0]["result"], record["result"], absolute_tolerances=tolerances
        )
        for record in records
    )
    print(
        json.dumps(
            {
                "case": args.case,
                "tips": None if args.case in CLI_ARGUMENTS else args.tips,
                "equivalent": matched,
                "records": records,
            },
            indent=2,
        )
    )
    if not matched:
        raise RuntimeError("Outputs differ beyond the declared numerical tolerances.")


if __name__ == "__main__":
    main()

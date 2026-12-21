"""Compare shared numerical kernels against an archived checkout on the same host."""

import argparse
import hashlib
import json
import pickle
import statistics
import sys
import time
from pathlib import Path

import numpy as np
from benchmark_core import ladder, peak_allocation
from ete4 import Tree


def balanced(size):
    nodes = [Tree() for _ in range(size)]
    for i, node in enumerate(nodes):
        node.name = f"T{i}"
    while len(nodes) > 1:
        parents = []
        for i in range(0, len(nodes), 2):
            parent = Tree()
            for node in nodes[i : i + 2]:
                parent.add_child(node, dist=1.0)
            parents.append(parent)
        nodes = parents
    return nodes[0]


def kappa_fit(tips):
    from nwkit.ordinary_regression import _fit_ordinary_gaussian

    tree = ladder(tips)
    rng = np.random.default_rng(1234)
    for node in tree.traverse("preorder"):
        node.dist = 0.0 if node.is_root else rng.uniform(0.1, 2.0)
    names = list(tree.leaf_names())
    predictor = rng.normal(size=tips)
    design = np.column_stack([np.ones(tips), predictor])
    response = 0.7 + 1.3 * predictor + rng.normal(size=tips)

    def fit():
        result = _fit_ordinary_gaussian(
            response,
            design,
            np.zeros(tips),
            tree,
            names,
            evolution_model="kappa",
            evolution_parameter=None,
            branch_length="original",
            custom_covariance=None,
            reml=True,
        )
        return (
            result["beta"],
            result["beta_covariance"],
            result["objective"],
            result["evolution_parameter"],
            result["component_variances"]["evolutionary_rate"],
            result["optimizer_converged"],
        )

    return fit


def workloads():
    from nwkit import disparity, gaussian_tree
    from nwkit import multivariate_gaussian_asr as mv
    from nwkit.clade_index import CladeIndex
    from nwkit.compiled_tree import CompiledTree
    from nwkit.dist import _topological_path_distance
    from nwkit.gaussian_whitening import TreeWhitening
    from nwkit.wgd_count_model import birth_death_transition

    rng = np.random.default_rng(482)
    for size, tree in [(2048, balanced(2048)), (1024, ladder(1024))]:
        tips = list(tree.leaves())
        transitions = {
            node: gaussian_tree.brownian_transition(1.0)
            for node in tree.traverse()
            if not node.is_root
        }
        process = gaussian_tree.GaussianTreeProcess(
            tree, transitions, gaussian_tree.GaussianRootPrior("fixed", 0.0, 0.0), "BM"
        )
        yield (
            f"covariance_{size}",
            lambda process=process, tips=tips: process.covariance(tips),
        )
    clades = CladeIndex(ladder(1024))

    def masks():
        return "\n".join(
            " ".join(clades.names_for_node(node)) for node in clades.mask_by_node
        ).encode()

    yield "clade_names_1024", masks
    tree = balanced(512)
    names = list(tree.leaf_names())
    values = {
        name: (rng.normal(), rng.normal() if i % 2 else None)
        for i, name in enumerate(names)
    }
    data = mv._prepare_observations(tree, values, ("x", "y"))

    def geometry():
        result = mv._geometry(data)
        return (
            result.observed_distance,
            result.observed_shared_depth,
            result.observed_left,
            result.observed_right,
        )

    yield "asr_geometry_512", geometry
    compiled = CompiledTree.from_tree(tree)
    depths = {tree: 0.0}
    for node in compiled.nodes[1:]:
        depths[node] = depths[node.up] + 1 / 9
    design = disparity.make_design(tree, names, depths)
    seeds = np.random.SeedSequence(88).spawn(64)
    for traits in (1, 3):
        payload = (design, np.eye(traits), seeds)
        yield (
            f"dtt_512x64x{traits}",
            lambda payload=payload: disparity._simulate_chunk(payload),
        )
    for label, source in (("balanced", balanced(1024)), ("ladder", ladder(1024))):
        topology = CompiledTree.from_tree(source)
        n = len(topology.nodes)
        whitening = TreeWhitening.build(
            topology,
            topology.leaf_indices,
            rng.uniform(0.8, 1, n),
            rng.uniform(0.05, 2, n),
        )
        matrix = rng.normal(size=(1024, 128))
        yield f"whiten_{label}", lambda w=whitening, x=matrix: w.apply(x)
    first, second = balanced(2048), ladder(2048)
    order = list(first.leaf_names())
    rng.shuffle(order)
    yield "dist_2048", lambda: _topological_path_distance(first, second, order)
    yield "wgd_256", lambda: birth_death_transition(0.34, 0.26, 0.48, 256)
    yield "wgd_512", lambda: birth_death_transition(0.34, 0.26, 0.48, 512)
    yield "pgls_kappa_512", kappa_fit(512)


def _continuous_asr_workloads():
    from benchmark_asr_models import _inputs

    from nwkit.continuous_asr import compute_bm_marginals
    from nwkit.ou_asr import compute_ou_marginals

    bm_tree, bm_values, _ = _inputs(256)
    rng = np.random.default_rng(6495)
    errors = {key: rng.uniform(0.05, 0.6) for key in bm_values}
    ou_tree, ou_values, _ = _inputs(64)

    def fit(function, tree, values, **kwargs):
        posterior, model = function(tree, values, **kwargs)
        # Keep all fitted parameters and marginals, excluding tree object IDs.
        return {"fit": model, "marginals": [posterior[n] for n in tree.traverse()]}

    yield (
        "asr_bm_errors_256",
        lambda: fit(compute_bm_marginals, bm_tree, bm_values, standard_errors=errors),
    )
    yield "asr_ou_fit_64", lambda: fit(compute_ou_marginals, ou_tree, ou_values)


def model_workloads():
    """Exercise pruning, covariance, simulation, model setup and screening."""
    from benchmark_native_shift import pectinate_tree

    from nwkit import asr
    from nwkit import gaussian_tree as gt
    from nwkit.compiled_tree import CompiledTree
    from nwkit.gaussian_whitening import TreeWhitening
    from nwkit.radte_codon import CODONS, codon_matrix, encode_codons
    from nwkit.radte_sequence import DNA_CODES, DNA_STATES, substitution_matrix
    from nwkit.shift_joint_dense import design_derivative
    from nwkit.shift_native_bootstrap import simulate_native_data
    from nwkit.shift_native_fit import fit_native_layout
    from nwkit.shift_native_model import ShiftData, ShiftLayout, ShiftTree
    from nwkit.shift_native_screen import _effect_design, descendant_design
    from nwkit.sparse_laplace import _propagate_sparse_tree_draw
    from nwkit.tree_features import patristic_distances
    from nwkit.util import read_tree
    from nwkit.wgd_count_model import _birth_death_log_transition, _censored_transition

    rng = np.random.default_rng(537)
    tree = ladder(1024)
    topology = CompiledTree.from_tree(tree)
    slopes = rng.uniform(0.98, 1, len(topology.nodes))
    innovations = rng.uniform(0.01, 0.15, len(topology.nodes))
    transitions = {
        node: gt.GaussianTransition(slopes[i], 0.0, innovations[i])
        for i, node in enumerate(topology.nodes)
        if i
    }
    process = gt.GaussianTreeProcess(
        tree, transitions, gt.GaussianRootPrior("fixed", 0.0, 0.0), "OU"
    )
    tips = list(tree.leaves())
    yield "ou_ladder_1024", lambda: process.covariance(tips)
    observed = tuple(i for i in topology.leaf_indices if i % 11)
    matrix = rng.normal(size=(len(observed), 5))

    def whiten():
        factor = TreeWhitening.build(
            topology, observed, slopes, innovations, root_variance=0.04
        )
        return factor.log_determinant, factor.apply(matrix)

    yield "factor_apply_1024", whiten
    parents = np.arange(-1, 99999, dtype=np.intp) // 2
    coefficients = rng.uniform(0.9, 1, len(parents))
    noise = rng.normal(size=len(parents))
    yield (
        "propagate_100000",
        lambda: _propagate_sparse_tree_draw(parents, coefficients, noise),
    )
    yield "wgd_log_512", lambda: _birth_death_log_transition(0.21, 0.32, 1.7, 512)
    yield (
        "wgd_censored_128",
        lambda: _censored_transition(0.21, 0.32, 1.7, 128, 125, 0.51, log=False),
    )

    source = balanced(512)
    for node in source.traverse():
        node.dist = float(rng.random())
    yield "distances_512", lambda: patristic_distances(source)
    states = list("ACGT")
    mk_tree = balanced(512)
    observations = {name: rng.choice(states) for name in mk_tree.leaf_names()}
    evidence = {name: np.eye(4)[states.index(x)] for name, x in observations.items()}
    nodes = list(mk_tree.traverse())

    def fit_mk():
        post, fit = asr.compute_mk_marginals(mk_tree, states, observations, evidence)
        return (
            fit["log_likelihood"],
            fit["rates"],
            np.stack([post[node] for node in nodes]),
        )

    yield "mk_fit_512", fit_mk
    yield from _continuous_asr_workloads()
    newick = pectinate_tree(512).replace("t0:1", "t0:1.000000002")
    rounded = ShiftTree.build(read_tree(newick, "auto", True, quiet=True))
    layout = ShiftLayout.build(rounded, [13, 45, 259])
    design, branches = descendant_design(rounded)
    yield "shift_layout_512", lambda: layout.design(rounded, 0.75)
    yield "shift_screen_512", lambda: _effect_design(rounded, design, 0.75, branches)
    values = np.random.default_rng(173).normal(size=(512, 3))
    values[::9, 0] = np.nan
    data = ShiftData.build(rounded, values, ("x", "y", "z"))
    fit = fit_native_layout(
        data, ShiftLayout.build(rounded), alpha_height=0.75, process_variance=1
    )

    def simulate():
        stream = np.random.default_rng(645)
        draw = simulate_native_data(data, fit, stream)
        return draw.values, draw.centers, draw.scales, stream.normal(size=3)

    yield "shift_simulate_512", simulate
    small = pectinate_tree(128).replace("t0:1", "t0:1.000000002")
    joint = ShiftTree.build(read_tree(small, "auto", True, quiet=True))
    regimes = ShiftLayout.build(joint, [13, 45, 129])
    yield "shift_gradient_128", lambda: design_derivative(joint, regimes, 0.75)

    alphabet = (*CODONS, "---", "NNN", "TGY", "AAN")
    seqs = {str(i): "".join(rng.choice(alphabet, 1024)) for i in range(128)}
    names = list(seqs)
    yield "encode_128x1024", lambda: encode_codons(seqs, names, DNA_CODES)[0]
    patterns = encode_codons(seqs, names, DNA_CODES)[0]
    counts = rng.integers(1, 4, size=patterns.shape[1], dtype=np.intp)
    for freq in ("f", "f3x4", "fq"):
        yield (
            f"gy94_{freq}",
            lambda freq=freq: codon_matrix("gy94", patterns, counts, 2.5, 0.67, freq),
        )
    dna = (1 << rng.integers(0, 4, (128, 2048), dtype=np.uint32)).copy(order="F")
    weights = rng.integers(1, 5, 2048, dtype=np.intp)
    yield "hky_128x2048", lambda: substitution_matrix("hky", dna, weights, DNA_STATES)


def digest(value):
    result = hashlib.sha256()
    if isinstance(value, dict):
        # Preserve insertion order and every distance bit in nested mappings.
        return hashlib.sha256(pickle.dumps(value, protocol=5)).hexdigest()
    for item in value if isinstance(value, tuple) else (value,):
        array = np.asarray(item)
        result.update(str((array.shape, array.dtype)).encode())
        result.update(array.tobytes())
    return result.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--checkout", type=Path, default=Path(__file__).resolve().parents[1]
    )
    parser.add_argument("--baseline", type=Path)
    parser.add_argument(
        "--models", action="store_true", help="Run the model and tree traversal suite"
    )
    parser.add_argument(
        "--peak",
        action="store_true",
        help="Measure tracemalloc peaks outside timed runs",
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    sys.path.insert(0, str(args.checkout.resolve()))
    import nwkit

    if Path(nwkit.__file__).resolve().parents[1] != args.checkout.resolve():
        raise RuntimeError("Imported a different NWKIT checkout.")
    reference = json.loads(args.baseline.read_text()) if args.baseline else None
    results = {}
    for name, run in model_workloads() if args.models else workloads():
        expected = digest(run())
        if reference and reference[name]["sha256"] != expected:
            raise ValueError(f"{name} differs from baseline")
        times = []
        for _ in range(7):
            start = time.perf_counter_ns()
            actual = run()
            times.append((time.perf_counter_ns() - start) / 1e6)
            if digest(actual) != expected:
                raise ValueError(f"{name} changed across repetitions")
            del actual
        median = statistics.median(times)
        results[name] = {"sha256": expected, "ms": times, "median_ms": median}
        ratio = reference[name]["median_ms"] / median if reference else 1.0
        memory = ""
        if args.peak:
            peak = statistics.median(peak_allocation(run) for _ in range(3))
            results[name]["peak_mib"] = peak
            memory = f"  {peak:8.3f} MiB"
        print(f"{name:24s} {median:9.3f} ms  {ratio:5.2f}x{memory}", flush=True)
    args.output.write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()

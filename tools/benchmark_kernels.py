"""Compare shared numerical kernels against an archived checkout on the same host."""

import argparse
import hashlib
import json
import statistics
import sys
import time
from pathlib import Path

import numpy as np
from benchmark_core import ladder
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


def digest(value):
    result = hashlib.sha256()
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
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    sys.path.insert(0, str(args.checkout.resolve()))
    import nwkit

    if Path(nwkit.__file__).resolve().parents[1] != args.checkout.resolve():
        raise RuntimeError("Imported a different NWKIT checkout.")
    reference = json.loads(args.baseline.read_text()) if args.baseline else None
    results = {}
    for name, run in workloads():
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
        print(f"{name:24s} {median:9.3f} ms  {ratio:5.2f}x", flush=True)
    args.output.write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()

"""Compare one RADTE likelihood and branch gradient against an archived checkout.

Run each workload in a fresh process for a comparable peak RSS. See DEVELOPMENT.md.
"""

import argparse
import resource
import statistics
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from ete4 import Tree
from scipy.special import logsumexp


def dataset(tips, sites, states):
    rng = np.random.default_rng(347)
    nodes = [Tree() for _ in range(tips)]
    for i, node in enumerate(nodes):
        node.name = f"T{i}"
    while len(nodes) > 1:
        parents = []
        for i in range(0, len(nodes), 2):
            if i + 1 == len(nodes):
                # Carry an odd subtree forward without introducing a unary node.
                parents.append(nodes[i])
                continue
            parent = Tree()
            for child in nodes[i : i + 2]:
                parent.add_child(child, dist=rng.uniform(0.035, 0.16))
            parents.append(parent)
        nodes = parents
    root = nodes[0]
    edges = list(root.traverse("preorder"))[1:]
    data = {root: rng.integers(states, size=sites)}
    for node in edges:
        row = data[node.up].copy()
        mask = rng.random(sites) < node.dist
        row[mask] = rng.integers(states, size=mask.sum())
        data[node] = row
    matrix = np.left_shift(
        np.uint64(1), np.array([data[leaf] for leaf in root.leaves()], np.uint64)
    ).astype(np.uint64 if states == 61 else np.uint32)
    return SimpleNamespace(gene=root, edges=edges), matrix


def reference_mixture(likelihood, lengths, rates, weights):
    # Pre-FreeRate RADTE has a per-category evaluator but no weighted wrapper.
    gradients = np.empty((len(rates), len(lengths), len(likelihood.counts)))
    logs = np.array(
        [likelihood._category(lengths, r, gradients[i]) for i, r in enumerate(rates)]
    ) + np.log(weights[:, None])
    total = logsumexp(logs, axis=0)
    return -total @ likelihood.counts, -np.einsum(
        "kp,kep,p->e", np.exp(logs - total), gradients, likelihood.counts
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=["gtr", "lg", "gy94"])
    parser.add_argument("mixture", choices=["G1", "G4", "R4", "R8"])
    parser.add_argument("tips", type=int, choices=[64, 256, 2048, 10000])
    parser.add_argument("sites", type=int)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument(
        "--checkout", type=Path, default=Path(__file__).resolve().parents[1]
    )
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write-reference", type=Path)
    mode.add_argument("--compare", type=Path)
    args = parser.parse_args()
    if min(args.sites, args.repeats, args.threads) < 1:
        parser.error("Sites, repeats and threads must be positive.")
    sys.path.insert(0, str(args.checkout.resolve()))
    from nwkit.radte_sequence import SequenceLikelihood

    states = {"gtr": 4, "lg": 20, "gy94": 61}[args.model]
    chronology, matrix = dataset(args.tips, args.sites, states)
    lengths = np.array([n.dist for n in chronology.edges])
    k = int(args.mixture[1:])
    rates = np.linspace(0.2, 2, k)
    weights = np.arange(1.0, k + 1)
    weights /= weights.sum()
    rates /= rates @ weights
    free = args.mixture.startswith("R")
    options = dict(model=args.model, matrix=matrix, gamma_categories=k)
    # The archived reference before native mixtures needs a separate
    # weighted reduction. Newer checkouts can serve as baselines directly.
    legacy = args.write_reference and not hasattr(SequenceLikelihood, "site_parameters")
    if not legacy:
        options.update(sequence_threads=args.threads)
        if free:
            options.update(rate_mixture="free", free_rates=rates, free_weights=weights)
    likelihood = SequenceLikelihood(chronology, None, **options)

    def evaluate():
        if legacy and free:
            return reference_mixture(likelihood, lengths, rates, weights)
        return likelihood.value_gradient(lengths)

    key = f"{args.model}-{args.mixture}-{args.tips}-{args.sites}"
    result = np.concatenate([np.atleast_1d(v) for v in evaluate()])
    if args.write_reference:
        np.save(args.write_reference / key, result)
    else:
        expected = np.load(args.compare / (key + ".npy"))
        np.testing.assert_allclose(result, expected, atol=1e-7, rtol=1e-9)
    timings = []
    for _ in range(args.repeats):
        start = time.perf_counter()
        value, gradient = evaluate()
        timings.append((time.perf_counter() - start) * 1000)
        np.testing.assert_array_equal(np.r_[value, gradient], result)
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    mib = rss / (2**20 if sys.platform == "darwin" else 1024)
    print(f"{key} {statistics.median(timings):.3f} ms {mib:.1f} MiB")


if __name__ == "__main__":
    main()

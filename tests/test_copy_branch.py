"""Exact enumeration on small trees and paired module diagnostics."""

import itertools

import numpy as np
import pytest
from ete4 import Tree

from nwkit.conditional_binary import DEFAULT_FREQUENCIES, DEFAULT_RATES
from nwkit.copy_branch import (
    clade_histograms,
    module_branch_tests,
    sample_clade_sizes,
    trait_changes,
)
from nwkit.copy_evidence import module_evidence
from nwkit.copy_modules import discover_modules


def small():
    return Tree("(((a:1,b:1):1,c:2):1,((d:1,e:1):1,f:2):1);", parser=1)


def exact():
    # Enumerate every assignment including the root and all five internal states.
    tree = small()
    nodes = list(tree.traverse("preorder"))
    states = np.array(list(itertools.product([0, 1], repeat=len(nodes))))
    pos = {n: i for i, n in enumerate(nodes)}
    parent = states[:, [pos[n.up] for n in nodes[1:]]]
    child = states[:, 1:]
    lengths = np.array([n.dist for n in nodes[1:]])
    mass = np.zeros(len(states))
    for rate, freq in itertools.product(DEFAULT_RATES, DEFAULT_FREQUENCIES):
        same = np.exp(-rate * lengths / 3)
        p = (parent == child) * same + (1 - same) * np.where(child, freq, 1 - freq)
        mass += np.prod(p, axis=1) * np.where(states[:, 0], freq, 1 - freq)
    tips = states[:, [n.is_leaf for n in nodes]]
    patterns, idx = np.unique(tips, axis=0, return_inverse=True)
    weights = np.bincount(idx.ravel(), weights=mass)
    directions = []
    for indicator in [child > parent, child < parent]:
        by_tip = np.zeros((len(patterns), len(nodes) - 1))
        np.add.at(by_tip, idx.ravel(), indicator * mass[:, None])
        directions.append(by_tip / weights[:, None])
    return patterns, weights, directions


def test_joint_posteriors_enumerated():
    y, _, (up, down) = exact()
    _, gain, loss = trait_changes(small(), list("abcdef"), y)
    np.testing.assert_allclose(gain, up, atol=1e-13)
    np.testing.assert_allclose(loss, down, atol=1e-13)


def test_clade_sizes_exact_law_and_rotation():
    tree = small()
    names = list("abcdef")
    y, p, _ = exact()
    observed = np.array([1, 1, 0, 0, 0, 1])
    strata = np.array([0, 1, 1, 0, 1, 1])
    bins = clade_histograms(tree, names, y)
    ok = (bins == [1, 1, 0, 0]).all(axis=1) & (y @ strata == 2)
    assert ok.sum() > 1
    opts = dict(strata=strata, replicates=30000, seed=8)
    draws = sample_clade_sizes(tree, names, observed, **opts)
    tree.reverse_children()
    np.testing.assert_array_equal(
        draws, sample_clade_sizes(tree, names, observed, **opts)
    )
    rows, count = np.unique(draws, axis=0, return_counts=True)
    np.testing.assert_array_equal(rows, y[ok])
    np.testing.assert_allclose(count / len(draws), p[ok] / p[ok].sum(), atol=0.012)
    # Full children in forbidden bins must survive until the parent merges.
    observed = np.array([1, 1, 1, 0, 0, 0])
    draws = sample_clade_sizes(tree, names, observed, replicates=100, seed=8)
    assert np.all(clade_histograms(tree, names, draws) == [0, 0, 1, 0])


@pytest.mark.parametrize("strict", [False, True])
def test_branch_joint_family_and_scaling(strict):
    names = list("abcdef")
    tree = small()
    rng = np.random.default_rng(23)
    profiles = rng.normal(size=(3, 10))
    profiles[2] = 0
    tips = rng.normal(size=(6, 3))
    tips[:, 2] = 0

    def run():
        return module_branch_tests(
            tree,
            names,
            [1, 1, 0, 0, 0, 1],
            profiles,
            tips,
            replicates=149,
            seed=8,
            match_sizes=strict,
        )

    results, parts, info = run()
    if strict:
        assert info["size_matches"] == 149
    np.testing.assert_allclose(
        parts["gain"] + parts["loss"], results["simultaneous"]["statistic"], atol=1e-12
    )
    for v in tree.traverse():
        if not v.is_root:
            v.dist *= 100
    again, _, _ = run()
    for key, row in results.items():
        assert np.all(row["maxT"] >= row["p"])
        assert row["p"][2] == 1
        np.testing.assert_allclose(again[key]["maxT"], row["maxT"])
    with pytest.raises(ValueError, match="module-by-edge"):
        module_branch_tests(
            tree,
            names,
            [1, 1, 0, 0, 0, 1],
            profiles[:, :-1],
            tips,
            replicates=10,
            seed=8,
        )


def test_evidence_reproducible_and_blind():
    tree = small()
    names = list("abcdef")
    x = np.array(
        [[1, 0, 4, 1, 0, 5]] * 5
        + [[3, 1, 1, 0, 0, 0]] * 5
        + [[0, 0, 0, 1, 1, 1], [1] * 6]
    )
    ids = np.array([str(i) for i in range(len(x))])
    settings = dict(minimum=3, cut=0.45, min_support=0)

    def run(rows):
        fit = discover_modules(tree, names, ids[rows], x[rows], **settings)
        return fit, module_evidence(
            tree,
            names,
            ids[rows],
            x[rows],
            fit,
            matched=9,
            recluster=4,
            seed=7,
            **settings,
        )

    fit, a = run(slice(None))
    _, b = run(slice(None, None, -1))
    assert len(a.cutoff) >= 2
    assert np.all(fit.labels[a.proposed] == 0)
    assert not a.proposed[-1]
    np.testing.assert_allclose(a.score, b.score[::-1])
    np.testing.assert_array_equal(a.matched_tail, b.matched_tail)
    np.testing.assert_array_equal(a.null_max, b.null_max)
    assigned = fit.labels > 0
    np.testing.assert_allclose(a.support[assigned], fit.support[assigned])

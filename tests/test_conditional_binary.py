"""Independent enumeration checks for conditioned phylogenetic randomization."""

from itertools import product

import numpy as np
import pytest
from ete4 import Tree
from scipy.linalg import expm

from nwkit.conditional_binary import ConditionalBinaryNull

TREE = "(((a:0.2,b:0.2):0.6,c:0.8):0.2,(d:0.5,e:0.5):0.5);"
NAMES = list("abcde")


def enumerate_patterns(rate, freq):
    """Enumerate all internal assignments using full matrix exponentials."""
    tree = Tree(TREE, parser=1)
    nodes = list(tree.traverse())
    q = rate * np.array([[-freq, freq], [1 - freq, freq - 1]])
    transitions = {n: expm(n.dist * q) for n in nodes[1:]}
    by_tips = {}
    for bits in product((0, 1), repeat=len(nodes)):
        states = dict(zip(nodes, bits, strict=True))
        weight = freq if bits[0] else 1 - freq
        for node in nodes[1:]:
            weight *= transitions[node][states[node.up], states[node]]
        pattern = tuple(states[tree[name]] for name in NAMES)
        by_tips[pattern] = by_tips.get(pattern, 0.0) + weight
    return by_tips


def summary(pattern):
    tree = Tree(TREE, parser=1)
    ones = {k for k, y in zip(NAMES, pattern, strict=True) if y}
    full = {node for node in tree.traverse() if set(node.leaf_names()) <= ones}
    return len(ones), sum(node.up not in full for node in full)


def test_conditional_law_and_model_weights_match_exhaustive_enumeration():
    null = ConditionalBinaryNull(
        Tree(TREE, parser=1), NAMES, rates=[0.2, 2.0], frequencies=[0.25, 0.7]
    )
    models = [enumerate_patterns(r, p) for r, p in null.models]
    np.testing.assert_allclose(null._root.mass.sum(axis=-1), 1, atol=1e-13)
    for y in models[0]:
        if len(set(y)) < 2:
            continue
        assert null.summary(y) == summary(y)
        event = [z for z in models[0] if summary(z) == summary(y)]
        masses = np.array([sum(m[z] for z in event) for m in models])
        np.testing.assert_allclose(
            null.model_weights(y), masses / masses.sum(), rtol=1e-12
        )
        np.testing.assert_allclose(
            null._root.mass[:, 0, null._condition(y)[0]], masses, rtol=1e-12
        )
    y = [1, 0, 0, 1, 0]
    draws = null.sample(y, replicates=50000, seed=29)
    patterns, counts = np.unique(draws, axis=0, return_counts=True)
    event = [z for z in models[0] if summary(z) == summary(y)]
    assert set(map(tuple, patterns)) == set(event)
    probs = np.array([sum(m[tuple(z)] for m in models) for z in patterns])
    probs /= probs.sum()
    assert np.all(
        abs(counts / len(draws) - probs) < 6 * np.sqrt(probs * (1 - probs) / len(draws))
    )


def test_branch_scaling_child_rotation_and_tip_permutation():
    y = np.array([1, 1, 0, 0, 1])
    order = np.array([4, 3, 2, 0, 1])
    base = ConditionalBinaryNull(Tree(TREE, parser=1), NAMES)
    draws = base.sample(y, replicates=123, seed=91)
    assert {base.summary(z) for z in draws} == {(3, 2)}
    for scale in (0.01, 100, 1e4):
        t = Tree(TREE, parser=1)
        for n in t.traverse():
            if not n.is_root:
                n.dist *= scale
            n.children.reverse()
        other = ConditionalBinaryNull(t, [NAMES[i] for i in order])
        np.testing.assert_array_equal(
            other.sample(y[order], replicates=123, seed=91), draws[:, order]
        )


def test_reject_invalid_models_and_tips():
    t = Tree(TREE, parser=1)
    for kwargs in (
        dict(rates=[]),
        dict(rates=[np.inf]),
        dict(frequencies=[1]),
        dict(frequencies=[-0.2]),
    ):
        with pytest.raises(ValueError):
            ConditionalBinaryNull(t, NAMES, **kwargs)
    with pytest.raises(ValueError, match="Names"):
        ConditionalBinaryNull(t, NAMES[::-1] + ["x"])
    with pytest.raises(ValueError, match="bifurcating"):
        ConditionalBinaryNull(Tree("((a:1,b:1,c:1):1,(d:1,e:1):1);", parser=1), NAMES)
    null = ConditionalBinaryNull(t, NAMES)
    for y in ([0] * 5, [0, 0, 1, 1, np.nan], [1, 0, 1]):
        with pytest.raises(ValueError, match="binary"):
            null.sample(y, replicates=8, seed=76)
    y = [0, 0, 1, 1, 0]
    with pytest.raises(ValueError, match="replicates"):
        null.sample(y, replicates=0, seed=1)

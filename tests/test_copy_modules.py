"""Independent checks for inferred copy changes and trait-blind clustering."""

import itertools

import numpy as np
import pytest
from ete4 import Tree
from scipy.linalg import expm
from scipy.spatial.distance import pdist

from nwkit.copy_modules import _cosine_distances, discover_modules


def three():
    return Tree("((a:0.3,b:0.3):0.7,c:1);", parser=1)


@pytest.mark.parametrize(
    "channel,states,tip", [("presence", 2, [0, 1, 1]), ("dosage", 6, [0, 2, 5])]
)
def test_against_explicit_ancestral_enumeration(channel, states, tip):
    f = discover_modules(three(), list("abc"), ["one"], [[0, 3, 24]], channel=channel)
    assert f.scores.shape == (0, 3)
    assert f.edges == (("a", "b"), ("a",), ("b",), ("c",))
    lengths = [0.7, 0.3, 0.3, 1.0]
    q = np.zeros((states, states))
    for i in range(states - 1):
        q[i, i + 1] = q[i + 1, i] = 0.5
        q[i, i] -= 0.5
        q[i + 1, i + 1] -= 0.5
    total = 0.0
    changes = np.zeros((2, 4))
    for rate in (0.25, 1.0, 4.0):
        p = [expm(q * t * rate) for t in lengths]
        for r, a in itertools.product(range(states), repeat=2):
            before = np.array([r, a, a, r])
            after = np.array([a, *tip])
            mass = (
                np.prod([t[x, y] for t, x, y in zip(p, before, after, strict=True)])
                / states
            )
            total += mass
            changes += mass * np.array([after > before, after < before])
    np.testing.assert_allclose(f.increase[0], changes[0] / total, atol=1e-13)
    np.testing.assert_allclose(f.decrease[0], changes[1] / total, atol=1e-13)


def test_planted_modules_invariance_and_scores():
    tr = Tree("(((a:1,b:1):1,(c:1,d:1):1):1,((e:1,f:1):1,(g:1,h:1):1):1);", parser=1)
    names = np.array(list("abcdefgh"))
    d = np.repeat(
        [
            [0, 1, 0, 1, 1, 0, 1, 0],
            [1, 1, 0, 0, 0, 0, 1, 1],
            [3, 5, 3, 5, 5, 3, 5, 3],
            [4] * 8,
        ],
        5,
        axis=0,
    )
    ids = np.array([f"og{i:02}" for i in range(len(d))])
    f = discover_modules(tr, names, ids, d)
    assert len(f.scores) == 3
    assert not f.variable[-5:].any() and not f.labels[-5:].any()
    for j in range(3):
        assert np.all(f.labels[j * 5 : (j + 1) * 5] == j + 1)
        v = np.log1p(d[j * 5])
        np.testing.assert_allclose(f.scores[j], (v - v.mean()) / v.std())
    assert np.all((f.concentration > 0) & (f.concentration <= 1))
    for v in tr.traverse():
        v.children.reverse()
        if not v.is_root:
            v.dist *= 100
    order = np.random.default_rng(456).permutation(len(ids))
    other = discover_modules(tr, names[::-1], ids[order], d[order, ::-1])
    np.testing.assert_array_equal(other.labels, f.labels[order])
    np.testing.assert_allclose(other.scores, f.scores[:, ::-1], atol=1e-13)
    np.testing.assert_allclose(other.increase, f.increase[order], atol=1e-13)
    assert other.edges == f.edges
    binary = discover_modules(tr, names, ids, d, channel="presence")
    assert binary.variable.sum() == 10 and not binary.labels[10:].any()


def test_distance_block_order_and_short_final_block():
    z = np.random.default_rng(42).normal(size=(534, 67))
    unit = z / np.linalg.norm(z, axis=1, keepdims=True)
    np.testing.assert_allclose(
        _cosine_distances(unit), pdist(z, "cosine"), atol=1e-14, rtol=0
    )


@pytest.mark.parametrize("bad", [-1, 1.5, np.inf, np.nan])
def test_invalid_counts(bad):
    with pytest.raises(ValueError, match="integer"):
        discover_modules(three(), list("abc"), ["a"], [[0, 1, bad]])


def test_validation_and_no_variation():
    with pytest.raises(ValueError, match="match"):
        discover_modules(three(), list("abd"), ["a"], [[1, 2, 3]])
    with pytest.raises(ValueError, match="unique"):
        discover_modules(three(), list("abc"), ["a", "a"], np.ones((2, 3)))
    for kw in [dict(cut=0), dict(minimum=1), dict(channel="wrong")]:
        with pytest.raises(ValueError):
            discover_modules(three(), list("abc"), ["a"], [[1, 2, 3]], **kw)
    f = discover_modules(
        three(), list("abc"), ["a", "b"], [[19, 20, 21], [0, 0, 0]], minimum=2
    )
    assert not f.variable.any() and not f.labels.any()
    assert f.scores.shape == (0, 3)

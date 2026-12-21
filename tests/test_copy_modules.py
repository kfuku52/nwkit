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
    "channel,top,states,tip",
    [
        ("presence", 2048, 2, [0, 1, 1]),
        ("dosage", 16, 6, [0, 2, 5]),
        ("dosage", 2048, 13, [0, 2, 10]),
    ],
)
def test_against_explicit_ancestral_enumeration(channel, top, states, tip):
    f = discover_modules(
        three(), list("abc"), ["one"], [[0, 3, 1000]], channel=channel, dosage_top=top
    )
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


def test_member_support_excludes_self_and_dominant_edge():
    from nwkit.copy_modules import _member_support

    v = np.array([[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 1.0, 1.0], [0.0, -1.0, 0.0]])
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    expected = []
    for i, row in enumerate(v):
        other = np.delete(v, i, axis=0).mean(axis=0)
        dot = row * other / np.linalg.norm(other)
        expected.append(dot.sum() - max(0.0, dot.max()))
    np.testing.assert_allclose(_member_support(v), expected, atol=1e-15)
    np.testing.assert_array_equal(_member_support(np.ones((5, 1))), np.zeros(5))
    assert _member_support(np.array([[1.0, 0.0], [0.0, 1.0], [0.0, -1.0]]))[0] == 0


def test_prune_and_recompute_support_without_changing_original_cut():
    from nwkit.copy_modules import _cluster

    # Mirroring every row keeps the background projection neutral.
    a = np.array([[1, 1, 1, 1]] * 5 + [[1, 0, 0, 0]])
    rows = np.vstack([a, -a]).astype(float)
    ids = np.array([f"og{i:02d}" for i in range(len(rows))])
    raw, _ = _cluster(rows, ids, 5, 0.72, 0.0)
    assert np.bincount(raw).tolist() == [0, 6, 6]
    filtered, support = _cluster(rows, ids, 5, 0.72, 0.35)
    assert filtered.tolist() == [1] * 5 + [0] + [2] * 5 + [0]
    assert np.isnan(support[filtered == 0]).all()
    np.testing.assert_allclose(support[filtered > 0], 0.75)
    small, missing = _cluster(rows, ids, 6, 0.72, 0.35)
    assert not small.any() and np.isnan(missing).all()


@pytest.mark.parametrize("value", [-0.01, 1.01, np.nan])
def test_invalid_member_support(value):
    with pytest.raises(ValueError, match="min_support"):
        discover_modules(three(), list("abc"), ["one"], [[0, 1, 1]], min_support=value)


def test_support_matches_og_order_and_is_scale_invariant():
    tr = Tree("(((a:1,b:1):1,(c:1,d:1):1):1,((e:1,f:1):1,(g:1,h:1):1):1);", parser=1)
    x = np.repeat(
        [[0, 1, 1, 0, 1, 0, 0, 1], [1, 0, 0, 1, 0, 1, 1, 0], [1] * 8], 5, axis=0
    )
    names = list("abcdefgh")
    ids = np.array([f"og{i:03d}" for i in range(len(x))])
    f = discover_modules(tr, names, ids, x, cut=0.72, min_support=0.35)
    assert len(f.scores) == 2 and (f.support[:10] >= 0.35).all()
    assert np.isnan(f.support[10:]).all()
    for node in tr.traverse():
        if not node.is_root:
            node.dist *= 100
    g = discover_modules(tr, names, ids[::-1], x[::-1], cut=0.72, min_support=0.35)
    np.testing.assert_allclose(g.support[::-1], f.support, atol=1e-12)
    np.testing.assert_array_equal(g.labels[::-1], f.labels)


def test_extended_dosage_boundaries_and_high_copy_gains():
    names = list("abc")
    data = [
        [16, 31, 32],
        [32, 33, 63],
        [16, 16, 1000],
        [1024, 2047, 2048],
        [2048, 3000, 4096],
    ]
    ids = [str(i) for i in range(len(data))]
    fit = discover_modules(three(), names, ids, data)
    assert fit.variable.tolist() == [True, False, True, True, False]
    assert fit.increase[2, -1] > fit.decrease[2, -1]
    assert not discover_modules(three(), names, ids, data, dosage_top=16).variable.any()
    assert not discover_modules(
        three(), names, ids, data, channel="presence"
    ).variable.any()
    assert np.isfinite(fit.increase).all() and np.isfinite(fit.decrease).all()
    assert (fit.increase + fit.decrease <= 1 + 1e-12).all()


@pytest.mark.parametrize("top", [0, 8, 31, 32.0, 2**53])
def test_invalid_dosage_top(top):
    with pytest.raises(ValueError, match="dosage_top"):
        discover_modules(three(), list("abc"), ["a"], [[0, 1, 42]], dosage_top=top)


def test_brownian_edge_signs_against_joint_ancestral_regression():
    # Direct weighted regression on the two unknown internal states (root, ab).
    # With three tips, integrating the variance gives the closed-form t(2) CDF.
    x = np.array([[0, 3, 29], [16, 31, 16], [32, 33, 40], [999, 0, 500]])
    fit = discover_modules(
        three(), list("abc"), list("wxyz"), x, dosage_model="brownian"
    )
    incidence = np.array([[-1, 1], [0, -1], [0, -1], [-1, 0]])
    weights = np.diag(1.0 / np.array([0.7, 0.3, 0.3, 1.0]))
    cov = np.linalg.inv(incidence.T @ weights @ incidence)
    offsets = np.column_stack([np.zeros(len(x)), np.log1p(x)])
    states = -offsets @ weights @ incidence @ cov
    increments = offsets + states @ incidence.T
    scale = np.diag(increments @ weights @ increments.T) / 2
    variance = np.diag(incidence @ cov @ incidence.T)
    z = increments / np.sqrt(np.outer(scale, variance))
    p = 0.5 + z / (2 * np.sqrt(2 + z**2))
    np.testing.assert_allclose(fit.increase, p, rtol=0, atol=2e-14)
    np.testing.assert_allclose(fit.decrease, 1 - p, rtol=0, atol=2e-14)
    assert fit.variable.all()
    assert fit.increase[1, 2] > 0.5
    assert (
        not discover_modules(three(), list("abc"), list("wxyz"), x).variable[1:3].any()
    )


def test_brownian_unary_stem_and_invariants():
    tree = Tree("((((a:0.3,b:0.3):0.3):0.4,c:1):5);", parser=1)
    tree.add_prop("nwkit_rooted", "yes")
    args = (list("abc"), list("abc"), [[0, 32, 15], [0, 0, 0], [99, 99, 99]])
    fit = discover_modules(tree, *args, dosage_model="brownian")
    simple = discover_modules(three(), *args, dosage_model="brownian")
    assert fit.increase[0, 0] == fit.decrease[0, 0] == 0.5
    np.testing.assert_allclose(
        fit.increase[:, -3:], simple.increase[:, -3:], atol=1e-14
    )
    assert fit.variable.tolist() == [True, False, False]
    assert not fit.increase[1:].any() and not fit.decrease[1:].any()
    assert not fit.labels.any() and np.isnan(fit.support).all()


def test_brownian_recovers_within_bin_changes_and_preserves_presence():
    tree = Tree("(((a:1,b:2):1,(c:1,d:1):1):1,((e:1,f:1):1,(g:1,h:1):1):1);", parser=1)
    names = list("abcdefgh")
    data = np.repeat(
        [[16, 31, 16, 31, 31, 16, 31, 16], [31, 16, 31, 16, 16, 31, 16, 31], [0] * 8],
        5,
        axis=0,
    )
    ids = np.array([f"og{i:02}" for i in range(len(data))])
    assert not discover_modules(tree, names, ids, data).variable.any()
    fit = discover_modules(
        tree, names, ids, data, dosage_model="brownian", min_support=0.35
    )
    assert fit.labels.tolist() == [1] * 5 + [2] * 5 + [0] * 5
    assert np.all(fit.support[:10] >= 0.35)
    np.testing.assert_allclose(fit.increase[:5], fit.decrease[5:10], atol=1e-13)
    binary = discover_modules(tree, names, ids, data, channel="presence")
    other = discover_modules(
        tree, names, ids, data, channel="presence", dosage_model="brownian"
    )
    np.testing.assert_array_equal(binary.increase, other.increase)
    for node in tree.traverse():
        node.children.reverse()
        if not node.is_root:
            node.dist *= 100
    order = np.random.default_rng(37).permutation(len(ids))
    refit = discover_modules(
        tree,
        names[::-1],
        ids[order],
        data[order, ::-1],
        dosage_model="brownian",
        min_support=0.35,
    )
    assert fit.edges == refit.edges
    np.testing.assert_allclose(refit.increase, fit.increase[order], atol=1e-13)
    np.testing.assert_allclose(refit.scores, fit.scores[:, ::-1], atol=1e-13)
    np.testing.assert_array_equal(refit.labels, fit.labels[order])


def test_brownian_rejects_ambiguous_models():
    args = (three(), list("abc"), ["og"], [[0, 1, 2]])
    with pytest.raises(ValueError, match="dosage_model"):
        discover_modules(*args, dosage_model="unknown")
    with pytest.raises(ValueError, match="dosage_top"):
        discover_modules(*args, dosage_model="brownian", dosage_top=16)


def test_hurdle_survival_and_occupancy():
    from nwkit.copy_modules import _hurdle_kernel

    grid = np.linspace(0, 12, 17)
    p, kept = _hurdle_kernel(2, 0.7, grid)
    np.testing.assert_allclose(p.sum(axis=1), 1)
    np.testing.assert_allclose(p[1:, 0], (1 - np.exp(-1.4)) / 2)
    np.testing.assert_allclose(kept[1:].sum(axis=1), np.exp(-0.7))
    assert np.all(kept[1:, 1:] < p[1:, 1:])
    assert not kept[0].any() and not kept[:, 0].any()
    a, b = _hurdle_kernel(2, 0.35, grid)
    np.testing.assert_allclose(a @ a, p, atol=1e-14)
    np.testing.assert_allclose(b @ b, kept, atol=1e-14)


def test_hurdle_observation_and_dosage():
    args = (
        three(),
        list("abc"),
        list("xyz"),
        np.array([[0, 1, 8], [0, 1, 8], [0, 3, 3]]),
    )
    cfg = dict(minimum=2, dosage_model="hurdle")
    fit = discover_modules(*args, channel="presence", **cfg)
    j = fit.edges.index(("a",))
    assert np.all(fit.increase[:, j] == 0)
    miss = dict(a=0.5, b=0, c=0)
    latent = discover_modules(*args, channel="presence", false_negative=miss, **cfg)
    assert np.all(latent.increase[:, j] > 0)
    assert np.all(latent.decrease[:, j] < fit.decrease[:, j])
    pos = discover_modules(*args, channel="dosage", **cfg)
    assert np.all(pos.increase[:, j] + pos.decrease[:, j] == 0)
    assert pos.variable.tolist() == [True, True, False]
    from nwkit.copy_modules import _positive_scores

    np.testing.assert_allclose(_positive_scores(args[-1])[:2], [[0, -1, 1]] * 2)
    for value in [dict(a=0.1), dict(miss, b=1), dict(miss, b=np.nan)]:
        with pytest.raises(ValueError, match="false_negative"):
            discover_modules(*args, false_negative=value, **cfg)
    with pytest.raises(ValueError, match="false_negative"):
        discover_modules(*args, false_negative=miss)

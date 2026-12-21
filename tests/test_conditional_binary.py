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


def test_test_matches_direct_gls_correlations_and_inclusive_ranks():
    y = np.array([1, 0, 0, 1, 0])
    x = np.array([2.0, 1.0, 0.0, 3.0, 0.0])
    tree = Tree(TREE, parser=1)
    model = ConditionalBinaryNull(tree, NAMES)
    samples = model.sample(y, replicates=199, seed=283)
    matrix = np.column_stack((x, 2 * x + 8, -x, np.ones(5)))
    result = model.test(y, matrix, replicates=199, seed=283)
    assert (result.positive_tips, result.positive_clades) == (2, 2)
    assert np.isnan(result.p_value[-1])
    np.testing.assert_allclose(
        result.statistic[:3], result.statistic[0] * np.array([1, 1, -1])
    )
    np.testing.assert_allclose(result.p_value[:3], result.p_value[0])
    # Independent direct GLS via weighted centering in the original coordinates.
    k = np.array(
        [
            [1, 0.8, 0.2, 0, 0],
            [0.8, 1, 0.2, 0, 0],
            [0.2, 0.2, 1, 0, 0],
            [0, 0, 0, 1, 0.5],
            [0, 0, 0, 0.5, 1],
        ]
    )
    for i, noise in enumerate([0.1, 1.0]):
        precision = np.linalg.solve(k + noise * np.eye(5), np.eye(5))
        w = precision.sum(axis=0)
        d = np.vstack((y, samples))
        d = d - (d @ w)[:, None] / w.sum()
        centered = x - x @ w / w.sum()
        r = (d @ precision @ centered) / np.sqrt(
            (centered @ precision @ centered) * np.sum(d * (d @ precision), axis=1)
        )
        assert result.correlations[i, 0] == pytest.approx(r[0])
        expected = (1 + np.sum(abs(r[1:]) >= abs(r[0]) - 1e-12)) / 200
        assert result.component_p_values[i, 0] == expected
    assert result.p_value[0] == max(result.component_p_values[:, 0])
    # Multiple predictors, including empty variance, do not change draws.
    single = model.test(y, x[:, None], replicates=199, seed=283)
    np.testing.assert_equal(single.p_value, result.p_value[:1])


def test_discordance_and_irreducible_ties():
    tree = Tree(TREE, parser=1)
    model = ConditionalBinaryNull(tree, NAMES)
    y = np.array([1, 0, 0, 1, 0])
    # Construct a predictor with opposite projected signs.
    x = np.linalg.lstsq(
        np.stack([p @ y for p in model._projections]), [1.0, -1.0], rcond=None
    )[0]
    result = model.test(y, x[:, None], replicates=137, seed=31)
    assert result.correlations[0, 0] > 0 > result.correlations[1, 0]
    assert result.p_value[0] == 1 and result.statistic[0] == 0
    # There is just one three-tip clade on this tree. Every draw ties.
    fixed = model.test(
        [1, 1, 1, 0, 0], np.arange(5.0)[:, None], replicates=4217, seed=12
    )
    np.testing.assert_array_equal(fixed.component_p_values, np.ones((2, 1)))
    with pytest.raises(ValueError, match="replicates"):
        model.test(y, x[:, None], replicates=1, seed=1)
    with pytest.raises(ValueError, match="predictor"):
        model.test(y, np.full((5, 1), np.nan), replicates=9, seed=1)


def test_missing_tip_paths_preserve_history_without_altering_the_tree():
    base = Tree(TREE, parser=1)
    unaries = Tree(TREE.replace("c:0.8", "((c:0.3):0.1):0.4"), parser=1)
    y = [1, 1, 0, 0, 1]
    x = np.array([1, 3, 6, 4, 2])[:, None]
    before = unaries.write()
    ref = ConditionalBinaryNull(base, NAMES)
    other = ConditionalBinaryNull(unaries, NAMES)
    np.testing.assert_allclose(ref.model_weights(y), other.model_weights(y))
    np.testing.assert_array_equal(
        ref.sample(y, replicates=100, seed=5), other.sample(y, replicates=100, seed=5)
    )
    np.testing.assert_allclose(
        ref.test(y, x, replicates=100, seed=5).correlations,
        other.test(y, x, replicates=100, seed=5).correlations,
    )
    assert unaries.write() == before
    stem = Tree("(" + TREE[:-1] + ":0.8);", parser=1)
    retained = ConditionalBinaryNull(stem, NAMES)
    assert retained.summary(y) == (3, 2)
    # A stationary root stays stationary, but the shared stem contributes to
    # mean tree height, scaling transition rates below it by 1 / 1.8.
    equivalent = ConditionalBinaryNull(
        base, NAMES, rates=np.array([0.25, 1.0, 4.0, 16.0]) / 1.8
    )
    np.testing.assert_allclose(retained.model_weights(y), equivalent.model_weights(y))


def test_bridge_gains_match_block_matrix_exponential():
    from nwkit.conditional_binary import _bridge_gains

    # Augment each state with a counter of 0, 1 or >=2 jumps from 0 to 1.
    p = 0.34
    q = np.zeros((6, 6))
    for i in range(3):
        q[2 * i, 2 * min(i + 1, 2) + 1] = p
        q[2 * i + 1, 2 * i] = 1 - p
    q -= np.diag(q.sum(axis=1))
    duration = 3.1
    probs = expm(q * duration)
    rng = np.random.default_rng(776)
    n = 60000
    for a, b in product((0, 1), repeat=2):
        exact = probs[a, b::2].copy()
        exact /= exact.sum()
        draws = _bridge_gains(
            np.full(n, a), np.full(n, b), np.full(n, duration), np.full(n, p), rng
        )
        measured = np.bincount(np.minimum(draws, 2), minlength=3) / n
        assert np.all(
            abs(measured - exact) <= 6 * np.sqrt(exact * (1 - exact) / n) + 1e-12
        )


def test_optional_gains_condition_preserves_tips_and_uses_actual_denominator():
    model = ConditionalBinaryNull(Tree(TREE, parser=1), NAMES)
    y = np.array([1, 0, 0, 1, 0])
    x = np.array([2.0, 1.0, 0.0, 3.0, 0.0])[:, None]
    args = dict(replicates=4567, seed=789)
    h = model.sample_histories(y, **args)
    np.testing.assert_array_equal(h.tips, model.sample(y, **args))
    assert np.all(h.gains[h.root == 0] > 0)
    assert np.any(h.gains > len(y)) and np.any(h.gains == 0)
    test = model.test(y, x, gain_count=2, **args)
    d = h.tips[h.gains == 2]
    assert 2 < test.effective_replicates == len(d) < args["replicates"]
    for i, m in enumerate(model._projections):
        null = (d @ m @ x).ravel() / np.sqrt(
            np.sum(d * (d @ m), axis=1) * (x.T @ m @ x)[0, 0]
        )
        expected = (
            1 + np.sum(np.abs(null) >= abs(test.correlations[i, 0]) - 1e-12)
        ) / (1 + len(d))
        assert test.component_p_values[i, 0] == expected
    with pytest.raises(ValueError, match="matched"):
        model.test(y, x, gain_count=100000, replicates=10, seed=98)
    with pytest.raises(ValueError, match="gain count"):
        model.test(y, x, gain_count=-1, **args)


def test_stratified_adjustment_matches_independent_gls_and_exact_counts():
    null = ConditionalBinaryNull(Tree(TREE, parser=1), NAMES)
    y = np.array([1, 0, 0, 1, 0])
    source = np.array([1, 0, 0, 0, 1])
    z = np.array([91.5, 89.0, 96.0, 90.2, 84.0])
    x = np.array([0.0, 1.0, 5.0, 1.0, 3.0])
    args = dict(replicates=4173, seed=92)
    draws = null.sample(y, **args)
    draws = draws[draws @ source == y @ source]
    r = null.test(
        y,
        np.column_stack([x, source, z, np.ones(5)]),
        covariates=z[:, None],
        strata=source,
        **args,
    )
    assert len(draws) == r.effective_replicates < args["replicates"]
    assert np.isnan(r.p_value[1:]).all()
    assert np.isfinite(r.p_value[0])
    k = np.array(
        [
            [1, 0.8, 0.2, 0, 0],
            [0.8, 1, 0.2, 0, 0],
            [0.2, 0.2, 1, 0, 0],
            [0, 0, 0, 1, 0.5],
            [0, 0, 0, 0.5, 1],
        ]
    )
    for i, noise in enumerate([0.1, 1.0]):
        # Compute weighted residuals in whitened coordinates, using a
        # separate least-squares solve instead of the precision update.
        root = np.linalg.cholesky(k + np.eye(5) * noise)
        design = np.linalg.solve(root, np.column_stack([np.ones(5), z, source]))
        v = np.linalg.solve(root, np.column_stack([x, y, draws.T]))
        residual = v - design @ np.linalg.lstsq(design, v, rcond=None)[0]
        unit = residual / np.linalg.norm(residual, axis=0)
        correlations = unit[:, 0] @ unit[:, 1:]
        assert r.correlations[i, 0] == pytest.approx(correlations[0])
        expected = (
            1 + np.sum(abs(correlations[1:]) >= abs(correlations[0]) - 1e-10)
        ) / (1 + len(draws))
        assert r.component_p_values[i, 0] == expected
    recoded = null.test(
        y, x[:, None], covariates=((z - 89.0) / 5.0)[:, None], strata=1 - source, **args
    )
    np.testing.assert_equal(r.p_value[:1], recoded.p_value)
    assert r.effective_replicates == recoded.effective_replicates


def test_adjustment_design_errors_and_unavailable_inference():
    from nwkit.conditional_binary import ConditionalTestUnavailable

    null = ConditionalBinaryNull(Tree(TREE, parser=1), NAMES)
    y = np.array([1, 0, 0, 1, 0])
    x = np.array([2.0, 1.0, 0.0, 3.0, 0.0])[:, None]
    args = dict(replicates=100, seed=971)
    for bad in (np.ones(4), np.zeros(5), [1, 0, 0, np.nan, 1], [1, 0, 0, 0, 2]):
        with pytest.raises(ValueError, match="strata"):
            null.test(y, x, strata=bad, **args)
    for bad in (np.ones(5), np.ones((3, 2)), np.full((5, 1), np.inf)):
        with pytest.raises(ValueError, match="covariate"):
            null.test(y, x, covariates=bad, **args)
    with pytest.raises(ConditionalTestUnavailable, match="Rank-deficient"):
        null.test(y, x, covariates=np.column_stack((x, x + 1)), **args)
    with pytest.raises(ConditionalTestUnavailable, match="Response"):
        null.test(y, x, strata=y, **args)
    with pytest.raises(ConditionalTestUnavailable, match="degrees of freedom"):
        null.test(y, x, covariates=np.eye(5)[:, :3], **args)
    with pytest.raises(ConditionalTestUnavailable, match="matched"):
        null.test(y, x, strata=[1, 0, 1, 0, 0], gain_count=1000, **args)


def test_explained_null_draws_are_kept_and_collinear_predictors_are_missing():
    null = ConditionalBinaryNull(Tree(TREE, parser=1), NAMES)
    y = np.array([1, 0, 0, 1, 0])
    z = np.array([0, 1, 0, 0, 1])[:, None]
    args = dict(replicates=199, seed=77)
    draws = null.sample(y, **args)
    assert np.any((draws == z.T).all(axis=1))
    test = null.test(y, np.column_stack([z, y]), covariates=z, **args)
    assert test.effective_replicates == args["replicates"]
    assert np.isnan(test.p_value[0]) and np.isfinite(test.p_value[1])
    missing = null.test(y, z, covariates=z, **args)
    assert np.isnan(missing.p_value).all()


def test_direct_stratification_matches_exhaustive_law():
    source = np.array([0, 1, 1, 0, 1])
    null = ConditionalBinaryNull(
        Tree(TREE, parser=1),
        NAMES,
        conditioning_strata=source,
        rates=[0.2, 2.0],
        frequencies=[0.25, 0.7],
    )
    models = [enumerate_patterns(r, p) for r, p in null.models]
    events = {z: (summary(z), source @ z) for z in models[0] if len(set(z)) == 2}
    for y, event in events.items():
        assert null.summary(y) == event[0]
        masses = np.array(
            [sum(m[z] for z in events if events[z] == event) for m in models]
        )
        np.testing.assert_allclose(
            null._root.mass[:, 0, null._condition(y)[0]], masses, rtol=1e-12
        )
        np.testing.assert_allclose(
            null.model_weights(y), masses / masses.sum(), rtol=1e-12
        )
    y = (1, 0, 1, 0, 0)
    draws = null.sample(y, replicates=20000, seed=28)
    np.testing.assert_array_equal(
        draws, null.sample_histories(y, replicates=20000, seed=28).tips
    )
    patterns, counts = np.unique(draws, axis=0, return_counts=True)
    assert set(map(tuple, patterns)) == {z for z in events if events[z] == events[y]}
    probs = np.array([sum(m[tuple(z)] for m in models) for z in patterns])
    probs /= probs.sum()
    assert np.all(
        abs(counts / len(draws) - probs) < 6 * np.sqrt(probs * (1 - probs) / len(draws))
    )
    with pytest.raises(ValueError, match="differ"):
        null.test(y, draws[:2].T, strata=1 - source, replicates=10, seed=8)
    with pytest.raises(ValueError, match="binary strata"):
        ConditionalBinaryNull(Tree(TREE, parser=1), NAMES, conditioning_strata=[0] * 5)

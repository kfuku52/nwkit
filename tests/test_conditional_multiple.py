"""Check conditional multiplicity against literal all-pairs tail counts."""

import numpy as np
import pytest
from ete4 import Tree
from scipy.stats import false_discovery_control

from nwkit.conditional_binary import ConditionalBinaryNull
from nwkit.conditional_multiple import _ranks
from nwkit.conditional_multiple import test_family as scan

TREE = "(((a:1,b:1):1,(c:1,d:1):1):1,((e:1,f:1):1,(g:1,h:1):1):1);"
Y = np.array([1, 0, 0, 1, 0, 1, 0, 0])
SOURCE = np.repeat([0, 1], 4)


@pytest.mark.parametrize("strata", [SOURCE, None])
def test_family_against_all_pairs(strata):
    null = ConditionalBinaryNull(
        Tree(TREE, parser=1), list("abcdefgh"), conditioning_strata=strata
    )
    z = np.arange(8.0)[:, None]
    x = np.random.default_rng(12).normal(size=(8, 5))
    x[:, 1] = x[:, 0]
    x[:, 2] = 1
    x[:, 3] = z[:, 0]
    opts = dict(seed=44, replicates=155)
    f = scan(null, Y, x, **opts, covariates=z, planned=7, alpha=0.4)
    original = null.test(Y, x, **opts, covariates=z)
    for field in ("p_value", "component_p_values", "statistic", "correlations"):
        np.testing.assert_allclose(
            getattr(f.raw, field), getattr(original, field), atol=1e-13
        )
    assert np.isnan(f.discrete_by[[2, 3]]).all()
    pool = np.vstack([Y, null.sample(Y, **opts)]).astype(float)
    n = len(pool)
    keep = np.array([0, 1, 4])
    # Independent GLS residualization including the intercept.
    design = np.column_stack(
        [np.ones(8), z] if strata is None else [np.ones(8), z, strata]
    )
    k = (
        np.array(
            [
                [
                    3
                    if i == j
                    else 2
                    if i // 2 == j // 2
                    else 1
                    if i // 4 == j // 4
                    else 0
                    for j in range(8)
                ]
                for i in range(8)
            ]
        )
        / 3
    )
    scores = []
    for t in [0.1, 1.0]:
        transform = np.linalg.inv(np.linalg.cholesky(k + t * np.eye(8)))
        u = transform @ design

        def unit(values, u=u, transform=transform):
            w = transform @ values
            a = w - u @ np.linalg.lstsq(u, w, rcond=None)[0]
            return a / np.linalg.norm(a, axis=0)

        scores.append(unit(pool.T).T @ unit(x[:, keep]))
    ranks = [
        (abs(v[:, None, :]) >= abs(v[None, :, :]) - 64 * 8 * np.finfo(float).eps).sum(
            axis=0
        )
        for v in scores
    ]
    raw = np.where(scores[0] * scores[1] > 0, np.maximum(*ranks), n)
    idx = raw[0]
    cal = (raw <= idx).mean(axis=0)
    np.testing.assert_array_equal(f.raw.p_value[keep], idx / n)
    np.testing.assert_array_equal(f.calibrated_p[keep], cal)
    np.testing.assert_array_equal(f.minimum_p[keep], raw.min(axis=0) / n)
    np.testing.assert_array_equal(
        f.minp[keep], (raw.min(axis=1)[:, None] <= idx).mean(axis=0)
    )
    mass = np.array([(raw <= r).sum() / n + 4 * (r == n) for r in idx])
    np.testing.assert_allclose(f.discrete_bonferroni[keep], np.minimum(mass, 1))
    for result, values, method in [
        (f.raw_bh, idx / n, "bh"),
        (f.raw_by, idx / n, "by"),
        (f.calibrated_bh, cal, "bh"),
        (f.discrete_by, mass / 7, "by"),
    ]:
        np.testing.assert_allclose(
            result[keep],
            false_discovery_control(np.r_[values, np.ones(4)], method=method)[:3],
        )
    for k in range(1, 8):
        count = (raw.min(axis=0) / n <= 0.4 / k).sum()
        if count <= k:
            assert (f.tarone_k, f.tarone_testable) == (k, count)
            np.testing.assert_array_equal(f.tarone_reject[keep], idx / n <= 0.4 / k)
            break


def test_parallel_reordering_scale_and_batch_invariance():
    x = np.random.default_rng(12).normal(size=(8, 518))

    def run(scale, workers):
        tr = Tree(TREE, parser=1)
        for node in tr.traverse():
            if not node.is_root:
                node.dist *= scale
        model = ConditionalBinaryNull(tr, list("abcdefgh"), conditioning_strata=SOURCE)
        return scan(
            model,
            Y,
            x if workers == 1 else x[:, ::-1],
            replicates=299,
            seed=12,
            workers=workers,
        )

    a, b = run(1, 1), run(100, 3)
    for field, v in vars(a).items():
        if isinstance(v, np.ndarray):
            np.testing.assert_array_equal(v, getattr(b, field)[::-1])
    assert np.all(a.discrete_by <= a.raw_by + 1e-12)
    assert np.all(a.calibrated_p <= a.raw.p_value)


def test_near_tie_chain_and_missing():
    eps = 2.0**-40
    np.testing.assert_array_equal(
        _ranks(np.array([1.0, 1 + eps, -1 - 2 * eps]), eps), [3, 3, 2]
    )
    null = ConditionalBinaryNull(Tree(TREE, parser=1), list("abcdefgh"))
    f = scan(null, Y, np.ones((8, 2)), seed=88, replicates=6)
    assert np.isnan(f.minp).all() and not f.tarone_reject.any()
    assert (f.tarone_k, f.tarone_testable) == (1, 0)
    for kw in [dict(planned=1), dict(alpha=1), dict(workers=0), dict(replicates=1)]:
        with pytest.raises(ValueError):
            scan(null, Y, np.ones((8, 2)), seed=88, **{"replicates": 6, **kw})


def test_complete_null_error_over_every_possible_observed_row():
    # A shared, discrete pool with two identical columns, a reversed ordering
    # and a low-information column. All 200 positions are equally likely.
    from nwkit.conditional_binary import _conditional_result
    from nwkit.conditional_multiple import _adjust

    i = np.arange(200)
    n = len(i)
    ranks = np.column_stack([i + 1, i + 1, n - i, 50 * (i // 50 + 1)])
    m = ranks.shape[1]
    hist = np.bincount(ranks.ravel(), minlength=n + 1)
    outcomes = []
    for row in ranks:
        raw = _conditional_result(
            3, 2, np.ones((2, m)), np.tile(row / n, (2, 1)), n - 1
        )
        f = _adjust(
            raw,
            m,
            0.1,
            ranks.min(axis=0),
            (ranks <= row).sum(axis=0),
            hist.copy(),
            ranks.min(axis=1),
        )
        outcomes.append(
            [
                f.tarone_reject.any(),
                f.discrete_by.min() <= 0.1,
                f.minp.min() <= 0.1,
                f.discrete_bonferroni.min() <= 0.1,
            ]
        )
    rates = np.mean(outcomes, axis=0)
    assert np.all((rates > 0) & (rates <= 0.1))
    assert rates[2] == 0.1

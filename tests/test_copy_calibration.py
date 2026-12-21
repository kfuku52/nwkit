"""Independent conditioning, nested splits and nuisance-parameter checks."""

import numpy as np
import pytest
from ete4 import Tree
from scipy.special import ndtr

from nwkit.copy_calibration import _ZeroPredictor, calibrate_detection
from nwkit.copy_modules import _hurdle_kernel


def tree():
    return Tree("((a:0.3,b:0.3):0.7,c:1);", parser=1)


def emission(count, miss):
    if count is None:
        return np.ones(18)
    if not count:
        return np.r_[1, np.repeat(miss, 17)]
    grid = np.linspace(0, 12, 17)
    count = min(count, 4096)
    lo = np.log2(count - 0.5) if count > 1 else -np.inf
    hi = np.log2(count + 0.5) if count < 4096 else np.inf
    return np.r_[
        0, (1 - miss) * (ndtr((hi - grid) / 0.375) - ndtr((lo - grid) / 0.375))
    ]


def test_conditional_zero_against_direct_likelihood():
    miss = dict(a=0, b=0.25, c=0.1)
    x = np.array([[0, 2, 0], [1, 2, 0], [300, 2, 0], [8000, 1, 3], [4, 0, 2]])
    model = _ZeroPredictor(tree(), list("abc"))
    actual = model.predict(x, miss)
    # Marginalize the two internal nodes for each model, then divide
    # summed likelihoods. The held observation is never supplied.
    p = [
        [_hurdle_kernel(rate, t, np.linspace(0, 12, 17))[0] for t in (0.3, 0.7, 1)]
        for rate in (0.25, 1, 4)
    ]

    def likelihood(row):
        a, b, c = [emission(v, m) for v, m in zip(row, miss.values(), strict=True)]
        prior = np.r_[0.5, np.full(17, 0.5 / 17)]
        return sum(
            prior @ ((stem @ ((pair @ a) * (pair @ b))) * (single @ c))
            for pair, stem, single in p
        )

    for j in range(3):
        for i, row in enumerate(x.tolist()):
            row[j] = None
            other = likelihood(row)
            row[j] = 0
            assert actual[i, j] == pytest.approx(
                likelihood(row) / other, abs=1e-12, rel=1e-10
            )
    np.testing.assert_allclose(actual[:3, 0], actual[0, 0], atol=1e-13, rtol=0)


def sample():
    x = np.random.default_rng(19).integers(0, 5, (19, 3))
    return [f"OG{i}" for i in range(len(x))], x, dict(a=0.1, b=0.3, c=0.5)


def test_folds_omit_test_response_and_preserve_order():
    ids, x, miss = sample()
    opts = dict(busco_missing=miss, alphas=[1, 0.5, 0, 1.5], folds=4, seed=3)
    fit = calibrate_detection(tree(), list("abc"), ids, x, **opts)
    assert fit.fold_sizes.tolist() == [5, 5, 5, 4]
    expected = fit.candidates[fit.mean_loss().argmin()]
    assert fit.alpha == expected
    np.testing.assert_allclose(
        list(fit.false_negative.values()), expected * np.array(list(miss.values()))
    )
    # Flipping the entire test fold cannot change alpha selected for it.
    change = x.copy()
    change[fit.fold == 1] = 0
    other = calibrate_detection(tree(), list("abc"), ids, change, **opts)
    assert fit.fold_alpha[0] == other.fold_alpha[0]
    # Independent refits on training families verify each held-out choice.
    score = fit.cross_fitted(fit.log_loss)
    for j in range(4):
        train = fit.fold != j + 1
        sub = calibrate_detection(
            tree(), list("abc"), np.array(ids)[train], x[train], **opts
        )
        assert sub.alpha == fit.fold_alpha[j]
        pred = _ZeroPredictor(tree(), list("abc")).predict(
            x[~train], sub.false_negative
        )
        np.testing.assert_allclose(
            score[j], -np.log(np.where(x[~train] == 0, pred, 1 - pred)).mean(axis=0)
        )
    t = tree()
    for v in t.traverse():
        if not v.is_root:
            v.dist *= 100
    reverse = calibrate_detection(t, list("cba"), ids[::-1], x[::-1, ::-1], **opts)
    np.testing.assert_array_equal(reverse.fold[::-1], fit.fold)
    np.testing.assert_allclose(reverse.log_loss[:, :, ::-1], fit.log_loss)
    np.testing.assert_array_equal(reverse.fold_alpha, fit.fold_alpha)


def test_grid_and_zero_boundary():
    ids, x, miss = sample()
    fit = calibrate_detection(tree(), list("abc"), ids, x + 1, miss)
    assert {0, 0.5, 1} <= set(fit.candidates)
    assert 1 < fit.candidates[-1] < 2
    assert fit.alpha == 0
    miss["c"] = 1
    fit = calibrate_detection(tree(), list("abc"), ids, x, miss)
    assert fit.candidates[-1] < 1


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(folds=1),
        dict(folds=20),
        dict(alphas=[0.1, 0.1]),
        dict(alphas=[0, 2]),
        dict(alphas=[0, float("nan")]),
        dict(seed=-1),
        dict(busco_missing=dict(a=0.1, b=0.1)),
        dict(busco_missing=dict(a=0, b=0, c=0)),
        dict(busco_missing=dict(a=0.1, b=0.1, c=1.1)),
    ],
)
def test_invalid_input(kwargs):
    ids, x, miss = sample()
    with pytest.raises(ValueError):
        calibrate_detection(
            tree(), list("abc"), ids, x, **{"busco_missing": miss, **kwargs}
        )

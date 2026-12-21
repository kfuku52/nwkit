"""Independent checks of the dense binary Laplace approximation."""

import numpy as np
import pytest
from scipy.special import expit

from nwkit.binary_laplace import binary_covariance, binary_state
from nwkit.phylogenetic_glmm import (
    _binary_separation,
    _random_mode,
    fit_phylogenetic_glmm,
    summarize_glmm_coefficient,
)


def test_derivatives_include_the_mode_and_the_determinant():
    rng = np.random.default_rng(20)
    root = np.tril(rng.normal(size=(11, 11))) + 4 * np.eye(11)
    design = rng.normal(size=(11, 3))
    counts = rng.integers(1, 6, (11, 2))
    point = np.array([0.3, -0.7, 1.2, -0.25])

    def at(x):
        return binary_state(counts, design @ x[:-1], np.exp(x[-1] / 2) * root)

    state = at(point)
    gradient, information = state.derivatives(design, information=True)
    covariance = np.exp(point[-1]) * root @ root.T
    precision = np.linalg.inv(covariance)
    mode, objective, weights = _random_mode(
        counts,
        design @ point[:-1, None],
        precision,
        family="binomial",
        thresholds=np.empty(0),
    )
    np.testing.assert_allclose(state.mode, mode, atol=1e-6)
    reference = (
        objective
        + 0.5
        * np.linalg.slogdet(np.eye(len(mode)) + covariance @ np.diag(weights[:, 0, 0]))[
            1
        ]
    )
    assert state.value == pytest.approx(reference, abs=1e-6)
    step = 2e-5
    for i, delta in enumerate(np.eye(len(point)) * step):
        left, right = at(point - delta), at(point + delta)
        assert gradient[i] == pytest.approx(
            (right.value - left.value) / (2 * step), abs=2e-7
        )
        np.testing.assert_allclose(
            information[:, i],
            (right.derivatives(design)[0] - left.derivatives(design)[0]) / (2 * step),
            atol=2e-7,
        )


def example(strength):
    rng = np.random.default_rng(59)
    tree = np.kron(np.eye(8), np.ones((5, 5))) + 0.2 * np.eye(40)
    x = np.column_stack((np.ones(40), rng.normal(size=40)))
    y = rng.binomial(
        1, expit(x[:, 1] * 0.6 + strength * np.repeat(rng.normal(size=8), 5))
    )
    return tree, x, y


@pytest.mark.parametrize(
    ("strength", "status"),
    [(0.25, "variance-lower-bound"), (1, "ok"), (5, "variance-upper-bound")],
)
def test_units_and_permutation_preserve_wald_decision(strength, status):
    tree, x, y = example(strength)
    for scale in [1.0, 0.01, 100.0, 1e4]:
        order = np.arange(len(x)) if scale == 1 else np.arange(len(x))[::-1]
        matrix = scale * tree[np.ix_(order, order)]
        fit = fit_phylogenetic_glmm(
            y[order],
            x[order],
            lambda t, k=matrix: k,
            family="binomial",
            reference="0",
            coefficient_penalty="none",
        )
        assert fit.coefficient_covariance_status == status
        assert fit.boundary_warning == (status != "ok")
        assert not fit.separation_warning
        se, _, p, lower, upper, label = summarize_glmm_coefficient(
            fit, 1, fit.coefficients[1, 0], 1.96
        )
        assert label == status
        if status == "ok":
            assert se > 0 and 0 < p < 1 and lower < upper
        else:
            assert (se, p, lower, upper) == ("", "", "", "")
        if scale == 1:
            baseline = fit
        else:
            assert fit.log_likelihood == pytest.approx(
                baseline.log_likelihood, abs=1e-7
            )
            np.testing.assert_allclose(
                fit.coefficients, baseline.coefficients, rtol=1e-5, atol=1e-6
            )
            np.testing.assert_allclose(
                fit.coefficient_covariance,
                baseline.coefficient_covariance,
                rtol=1e-5,
                atol=1e-6,
            )


def test_singular_and_indefinite_variance_information_is_not_inverted():
    for d in (0, -1, 1e-14):
        cov, status = binary_covariance(np.array([[2.0, 1.0], [1.0, d]]))
        assert np.isnan(cov).all() and status == "variance-information-singular"
    assert (
        binary_covariance(np.array([[1.0, 2.0], [2.0, 1.0]]))[1]
        == "nuisance-information-singular"
    )


@pytest.mark.parametrize(
    ("values", "expected"),
    [([0, 1, 2, 3], "complete"), ([0, 1, 1, 2], "quasi"), ([0, 1, 0, 1], "")],
)
def test_separation_requires_a_separating_direction(values, expected):
    counts = np.array([[1, 0], [1, 0], [0, 1], [0, 1]])
    x = np.column_stack([np.ones(4), values])
    assert _binary_separation(counts, x) == expected
    assert _binary_separation(counts, np.column_stack([x, x[:, 1]])) == expected

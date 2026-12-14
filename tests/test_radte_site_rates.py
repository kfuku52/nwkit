"""Oracles for normalized, unequal-rate sequence mixtures."""

import numpy as np
import pytest
from scipy.special import logsumexp

from nwkit.radte_sequence import SequenceLikelihood
from nwkit.radte_sequence_fit import fit_sequence_model
from nwkit.site_rates import MixtureFit
from tests.test_radte import small_chronology
from tests.test_radte_sequence import simulated_alignment, write_alignment


def example(tmp_path, model="jc69", **kwargs):
    c = small_chronology()
    path = write_alignment(tmp_path, simulated_alignment(c, sites=240))
    return SequenceLikelihood(c, path, model=model, **kwargs)


@pytest.mark.parametrize("model", ["jc69", "lg", "gy94"])
@pytest.mark.parametrize("free,invariant", [(True, True), (True, False), (False, True)])
def test_site_rate_derivatives_account_for_normalization(
    tmp_path, model, free, invariant
):
    c = small_chronology()
    rng = np.random.default_rng(343)
    states = {"jc69": 4, "lg": 20, "gy94": 61}[model]
    data = rng.integers(0, states, (4, 30))
    data[:, :8] = 1
    matrix = np.left_shift(np.uint64(1), data.astype(np.uint64))
    likelihood = SequenceLikelihood(
        c,
        None,
        model=model,
        matrix=matrix,
        rate_mixture="free" if free else "gamma",
        gamma_categories=3,
        invariant_fraction=0.14 if invariant else None,
    )
    lengths = np.linspace(0.1, 0.5, len(c.edges))
    axes = MixtureFit(likelihood, free, invariant)
    x = np.asarray(axes.initial) + rng.normal(size=len(axes.initial)) * 0.5

    def score(y):
        axes.assign(y)
        likelihood.update_parameters()
        return likelihood.negative_log_likelihood(lengths)

    expected = score(x)
    value, grad, mass, scores = likelihood._evaluate(lengths, True)
    assert value == pytest.approx(expected, abs=1e-10)
    assert likelihood.weights @ likelihood.rates == pytest.approx(1.0)
    assert mass.sum() == pytest.approx(30)
    np.testing.assert_allclose(grad @ lengths, -scores.sum(), atol=1e-10)
    analytic = -axes.gradient(mass, scores)
    numeric = [(score(x + d) - score(x - d)) / 2e-5 for d in np.eye(len(x)) * 1e-5]
    np.testing.assert_allclose(analytic, numeric, atol=2e-6, rtol=2e-6)


def test_fixed_rates_allow_zero_rate_and_preserve_ambiguity(tmp_path):
    c = small_chronology()
    path = write_alignment(
        tmp_path,
        dict(
            zip(("A_1", "A_2", "B_1", "B_2"), ["AGN", "AAN", "RAN", "AAN"], strict=True)
        ),
    )
    common = dict(model="jc69", gamma_categories=2, rate_mixture="free")
    likelihood = SequenceLikelihood(
        c, path, **common, free_rates=[0, 7], free_weights=[1, 3]
    )
    lengths = np.full(len(c.edges), 0.2)
    variable = SequenceLikelihood(c, path, model="jc69", gamma_categories=1)
    logs = variable._category(lengths, 4 / 3, None)
    shared = np.bitwise_and.reduce(likelihood.patterns, axis=0)
    with np.errstate(divide="ignore"):
        fixed = np.log([int(i).bit_count() / 4 for i in shared])
    expected = (
        -logsumexp([fixed + np.log(0.25), logs + np.log(0.75)], axis=0)
        @ likelihood.counts
    )
    assert likelihood.value_gradient(lengths)[0] == pytest.approx(expected, abs=1e-11)
    for rates, weights in [
        ([0, 0], [1, 2]),
        ([-1, 2], [1, 2]),
        ([1, 2], [1, 0]),
        ([1], [2]),
        ([np.nan, 2], [1, 2]),
    ]:
        with pytest.raises(ValueError, match="FreeRate"):
            SequenceLikelihood(
                c, path, **common, free_rates=rates, free_weights=weights
            )


def test_freerate_optimization_and_resampling(tmp_path):
    likelihood = example(
        tmp_path, rate_mixture="free", gamma_categories=2, invariant_fraction=0.1
    )
    lengths = np.full(len(likelihood.edges), 0.1)
    before = likelihood.negative_log_likelihood(lengths)
    result = fit_sequence_model(likelihood, lengths, fit_free=True, fit_invariant=True)
    assert result["objective"] < before
    assert result["starts"] == 2
    assert result["objective"] == pytest.approx(
        likelihood.negative_log_likelihood(likelihood.initial_lengths)
    )
    sample = likelihood.bootstrap(np.random.default_rng(31))
    np.testing.assert_allclose(sample.weights, likelihood.weights)
    np.testing.assert_allclose(sample.rates, likelihood.rates)
    assert sample.fit_settings["fit_free"] and sample.fit_settings["fit_invariant"]

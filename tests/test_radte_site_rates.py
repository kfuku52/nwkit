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


def test_native_model_cli_roundtrip(tmp_path):
    import json

    from nwkit.cli import main
    from tests.test_radte import cli_inputs

    inputs = cli_inputs(tmp_path)
    alignment = write_alignment(
        tmp_path, simulated_alignment(small_chronology(), sites=5000)
    )
    common = ["radte", *inputs, "--reconcile", "lca", "--rate-sd", "0.4"]
    args = [
        *common,
        "--alignment",
        str(alignment),
        "--substitution-model",
        "JC69+I+R2",
        "--invariant-fraction",
        "0.1",
        "--free-rate-rates",
        "3,1",
        "--free-rate-weights",
        "2,1",
        "--out-prefix",
        str(tmp_path / "first"),
    ]
    main(args)
    manifest = json.loads((tmp_path / "first.manifest.json").read_text())
    model = manifest["sequence_model"]
    assert model["rate_mixture"] == "free" and not model["free_rate_estimated"]
    np.testing.assert_allclose(model["category_weights"], [0.1, 0.3, 0.6])
    assert np.dot(model["category_weights"], model["category_rates"]) == pytest.approx(
        1
    )
    summary = tmp_path / "first.likelihood.json"
    assert json.loads(summary.read_text())["metadata"] == model
    main(
        [
            *common,
            "--likelihood-summary",
            str(summary),
            "--out-prefix",
            str(tmp_path / "second"),
        ]
    )
    replay = json.loads((tmp_path / "second.manifest.json").read_text())
    assert replay["objective"] == pytest.approx(manifest["objective"], abs=1e-7)
    saved = summary.read_bytes()
    with pytest.raises(ValueError, match="--gamma-categories"):
        main([*args, "--gamma-categories", "4"])
    assert summary.read_bytes() == saved


@pytest.mark.parametrize(
    "model,base,k,frequency",
    [
        ("GTR+R4", "gtr", 4, None),
        ("LG+I+R6", "lg", 6, None),
        ("GY94+F3X4+R", "gy94", 4, "f3x4"),
        ("ECMK07+R10", "ecmk07", 10, None),
        ("LG+F+G2+I", "lg-f", 2, None),
        ("JC69+I", "jc69", 1, None),
    ],
)
def test_native_model_syntax(model, base, k, frequency):
    from argparse import Namespace

    from nwkit.radte_site_model import native_model_options

    args = Namespace(
        kappa=None, gamma_shape=None, gamma_categories=None, codon_frequencies=None
    )
    options = native_model_options(args, model)
    assert (
        options["model"],
        options["gamma_categories"],
        options["codon_frequencies"],
    ) == (base, k, frequency)
    assert (options["invariant_fraction"] is not None) == ("+I" in model)


def test_iqtree_accepts_multidigit_categories():
    from nwkit.radte_iqtree import model_tokens

    for tag in ["R10", "G12", "R100"]:
        assert model_tokens("GTR+" + tag)[-1][0] == tag
    for tag in ["R1", "G0", "R01", "R2+G3"]:
        with pytest.raises(ValueError):
            model_tokens("GTR+" + tag)

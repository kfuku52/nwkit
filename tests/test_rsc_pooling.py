"""Gaussian RSC family pooling against explicit marginal GLS formulas."""

import math

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm

from nwkit.rsc_pooling import family_event_loadings, pool_families
from nwkit.speciation_support import rsc_design_rows
from tests.test_rsc_matched import _tables


def _rows(events, x, y):
    return pd.DataFrame(
        dict(
            species_event_id=list(events),
            lineage_clade_id="L",
            species_numerator_event_id=[e + "+" for e in events],
            species_denominator_event_id=[e + "-" for e in events],
            x=x,
            y=y,
        )
    )


@pytest.mark.parametrize("policy", ["complete", "any", "matched"])
def test_signed_loadings_from_validated_rows(policy):
    genes, species, options = _tables()
    if policy != "matched":
        options = dict(coverage_policy=policy)
    rows = rsc_design_rows(genes, species, "y", "x", **options)
    b, a = family_event_loadings({"f": rows})
    w = 1 / rows.species_event_id.map(rows.species_event_id.value_counts())
    operator = w * rows.x / (w * rows.x**2).sum()
    assert b.f == pytest.approx(operator @ rows.y)
    assert a.loc["f"].to_dict() == pytest.approx(
        operator.groupby(rows.species_event_id).sum().to_dict()
    )
    if policy == "matched":
        assert b.f == pytest.approx(79 / 122.5)
        assert sorted(a.loc["f"]) == pytest.approx([-1 / 122.5, 2.5 / 122.5, 4 / 122.5])


def _families():
    return {
        "one": _rows("aab", [2, -4, 1], [3, -2, 1]),
        "two": _rows("bc", [-1, 3], [2, 6]),
        "three": _rows("cca", [2, -2, 2], [1, -1, 7]),
    }


@pytest.mark.parametrize("tau2,s2", [(0, 0), (0, 0.8), (2.3, 0), (2.3, 0.8)])
def test_pooled_means_and_marginal_intervals_against_gls(tau2, s2):
    families = _families()
    b = np.array([8 / 11, 16 / 10, 16 / 8])
    a = np.array([[-1 / 11, 1 / 11, 0], [0, -1 / 10, 3 / 10], [2 / 8, 0, 0]])
    v = np.array([0.01, 0.3, 1.2])
    result = pool_families(
        families,
        family_variances={"three": 1.2, "one": 0.01, "two": 0.3},
        tau_squared=tau2,
        shock_variance=s2,
        confidence_level=0.9,
    )
    table = result["families"]
    assert result["n_shared_events"] == 2
    assert result["n_distinct_loading_profiles"] == 3
    np.testing.assert_allclose(table.coefficient, b)
    np.testing.assert_allclose(result["loadings"][["a", "b", "c"]], a)
    covariance = np.diag(tau2 + v) + s2 * a @ a.T
    precision = np.linalg.inv(covariance)
    mu_var = 1 / precision.sum()
    weights = mu_var * precision.sum(axis=0)
    mu = weights @ b
    response = tau2 * precision
    pooled = mu + response @ (b - mu)
    posterior_var = (
        tau2 * (1 - np.diag(response)) + mu_var * (1 - response.sum(axis=1)) ** 2
    )
    margin = norm.ppf(0.95) * np.sqrt(posterior_var)
    assert result["grand_mean"] == pytest.approx(mu)
    assert result["grand_sd"] ** 2 == pytest.approx(mu_var)
    assert result["grand_event_sd"] ** 2 == pytest.approx(
        s2 * np.linalg.norm(weights @ a) ** 2
    )
    np.testing.assert_allclose(table.pooled_mean, pooled)
    np.testing.assert_allclose(table.conditional_sd**2, posterior_var)
    np.testing.assert_allclose(table.ci_lower, pooled - margin)
    np.testing.assert_allclose(table.ci_upper, pooled + margin)
    if tau2 == 0:
        np.testing.assert_allclose(table.conditional_sd, result["grand_sd"])


@pytest.mark.parametrize("n", [1, 2, 50])
def test_duplicate_event_floor_and_variance_sensitivity(n):
    rows = _rows("a", [-2], [6])
    families = {str(i): rows for i in range(n)}
    args = dict(family_variances=dict.fromkeys(families, 0.1), tau_squared=0.3)
    independent = pool_families(families, shock_variance=0, **args)
    result = pool_families(families, shock_variance=8, **args)
    assert independent["grand_sd"] ** 2 == pytest.approx(0.4 / n)
    assert result["grand_sd"] ** 2 == pytest.approx(2 + 0.4 / n)
    assert result["grand_event_sd"] ** 2 == pytest.approx(2)
    assert result["grand_mean_in_event_span"]
    assert result["n_distinct_loading_profiles"] == 1
    assert result["n_shared_events"] == int(n > 1)
    np.testing.assert_allclose(result["families"].pooled_mean, -3)
    np.testing.assert_allclose(
        result["families"].conditional_sd ** 2, 2 + 0.075 + 0.025 / n
    )


def test_signed_shocks_cancel_and_small_residual_sd_survives():
    families = {"a": _rows("z", [1], [2]), "b": _rows("z", [-1], [-4])}
    v = dict.fromkeys(families, 1e-20)
    result = pool_families(
        families, family_variances=v, tau_squared=1, shock_variance=0
    )
    np.testing.assert_allclose(result["families"].conditional_sd, 1e-10, atol=0)
    result = pool_families(
        families, family_variances=v, tau_squared=1, shock_variance=100
    )
    assert not result["grand_mean_in_event_span"]
    assert result["grand_event_sd"] == pytest.approx(0)
    assert result["grand_sd"] ** 2 == pytest.approx(0.5)
    assert result["grand_mean"] == pytest.approx(3)


def test_check_orientations_and_family_design_integrity():
    rows = _rows("ab", [1, 2], [1, 3])
    reversed_rows = rows.assign(
        species_numerator_event_id=rows.species_denominator_event_id,
        species_denominator_event_id=rows.species_numerator_event_id,
        x=-rows.x,
        y=-rows.y,
    )
    for bad in (
        {},
        {"": rows},
        {"a": rows.assign(x=0)},
        {"a": rows, "b": reversed_rows},
        {"a": rows, "b": rows.assign(species_event_id=["other", "b"])},
        {"a": pd.concat([rows, reversed_rows])},
        {"a": rows.assign(predictor="x"), "b": rows.assign(predictor="z")},
        {
            "a": rows.assign(predictor_tree_id="s"),
            "b": rows.assign(predictor_tree_id="t"),
        },
        {
            "a": rows.assign(
                species_numerator_event_id=rows.species_denominator_event_id
            )
        },
        {"a": rows.drop(columns="species_numerator_event_id")},
    ):
        with pytest.raises(ValueError):
            family_event_loadings(bad)


@pytest.mark.parametrize(
    "bad",
    [
        dict(tau_squared=-0.1),
        dict(tau_squared=math.inf),
        dict(shock_variance=math.nan),
        dict(shock_variance=-1),
        dict(family_variances={}),
        dict(family_variances={"a": 1, "b": 1}),
        dict(family_variances={"a": 0}),
        dict(family_variances={"a": math.inf}),
        dict(family_variances={"a": -1}),
        dict(confidence_level=0),
    ],
)
def test_variance_components_must_be_explicit_and_valid(bad):
    family = {"a": _rows("aa", [2, -2], [3, 4])}
    args = dict(tau_squared=1, shock_variance=1, family_variances={"a": 1})
    with pytest.raises(ValueError):
        pool_families(family, **(args | bad))
    with pytest.raises(TypeError):
        pool_families(family)


@pytest.mark.parametrize("order", ["abc", "bac", "bca"])
def test_noisy_family_shrinks_to_precise_siblings_in_any_order(order):
    b = dict(a=4, b=6, c=10)
    families = {key: _rows("e", [1], [b[key]]) for key in order}
    fit = pool_families(
        families,
        family_variances=dict(a=1e40, b=1, c=1),
        tau_squared=1,
        shock_variance=1,
    )
    assert fit["grand_mean"] == pytest.approx(8)
    assert fit["grand_sd"] ** 2 == pytest.approx(2)
    table = fit["families"].loc[list("abc")]
    np.testing.assert_allclose(table.pooled_mean, [8, 7, 9])
    np.testing.assert_allclose(table.conditional_sd**2, [3, 1.75, 1.75])


@pytest.mark.parametrize("scale", [1e-100, 1e100])
def test_event_confounding_diagnostic_preserves_predictor_units(scale):
    families = {"a": _rows("e", [scale], [2]), "b": _rows("e", [-scale], [4])}
    fit = pool_families(
        families,
        family_variances={"a": 1, "b": 1},
        tau_squared=0.5,
        shock_variance=scale**2,
    )
    assert not fit["grand_mean_in_event_span"]
    assert fit["grand_sd"] ** 2 == pytest.approx(0.75)

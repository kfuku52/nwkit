"""Independent numerical checks of conditional single-predictor RSC inference."""

import math
from itertools import permutations

import numpy as np
import pandas as pd
import pytest
from scipy.stats import t

from nwkit.rsc_inference import block_sign_test, gaussian_slope_test
from nwkit.speciation_support import rsc_design_rows
from tests.test_rsc_matched import _tables


def _rows(x, y):
    names = [f"e{i}" for i in range(len(y))]
    return pd.DataFrame(dict(species_event_id=names, lineage_clade_id=names, x=x, y=y))


def test_gaussian_full_relative_covariance_unequal_paralogs():
    genes, species, options = _tables()
    genes = genes[genes.descendant_taxa != "D2,E2"]
    rows = rsc_design_rows(genes, species, "y", "x", **options)
    x, y = rows.x.to_numpy(), rows.y.to_numpy()
    events = pd.get_dummies(rows.species_event_id, dtype=float).to_numpy()
    lineages = (
        pd.get_dummies(rows.lineage_clade_id, dtype=float).to_numpy() * x[:, None]
    )
    measurement = 0.1 * np.eye(5) + 0.05
    c = (
        np.diag(rows.q)
        + 0.6 * events @ events.T
        + 0.2 * lineages @ lineages.T
        + measurement
    )
    weighted = (
        x / rows.species_event_id.map(rows.species_event_id.value_counts()).to_numpy()
    )
    operator = weighted / (weighted @ x)
    # Independently minimize the residual quadratic in original coordinates.
    space = np.column_stack([x, c @ operator])
    precision = np.linalg.inv(c)
    fit = np.linalg.solve(space.T @ precision @ space, space.T @ precision @ y)
    residual = y - space @ fit
    se = math.sqrt((operator @ c @ operator) * (residual @ precision @ residual) / 3)
    beta = 63 / 122.5
    for scale, units in ((1, 1), (100, 1), (1, 1e-200), (1, 1e200)):
        result = gaussian_slope_test(
            rows.assign(x=x * units), scale * c, null=0.3 / units, confidence_level=0.9
        )
        assert result["coefficient"] * units == pytest.approx(beta)
        assert result["degrees_of_freedom"] == 3
        assert result["n_contributing_events"] == 3
        assert "majority-design-share" in result["support_warnings"]
        assert result["standard_error"] * units == pytest.approx(se)
        assert result["ci_lower"] * units == pytest.approx(beta - t.ppf(0.95, 3) * se)
        assert result["ci_upper"] * units == pytest.approx(beta + t.ppf(0.95, 3) * se)
        assert result["p_value"] == pytest.approx(2 * t.cdf(-abs((beta - 0.3) / se), 3))


@pytest.mark.parametrize("order", list(permutations(range(3))))
def test_single_contributor_uses_both_residual_rows_and_warns(order):
    rows = _rows([2, 0, 0], [3, 7, 4])
    variances = np.array([1, 1, 4])[list(order)]
    se = math.sqrt((7**2 + 4**2 / 4) / 2) / 2
    for c in (variances, np.diag(variances)):
        result = gaussian_slope_test(rows.iloc[list(order)], c)
        assert result["degrees_of_freedom"] == 2
        assert result["coefficient"] == 1.5
        assert result["standard_error"] == pytest.approx(se)
        assert result["statistic"] == pytest.approx(1.5 / se)
        assert result["p_value"] == pytest.approx(2 * t.sf(1.5 / se, 2))
        assert result["ci_lower"] == pytest.approx(1.5 - t.ppf(0.975, 2) * se)
        assert result["ci_upper"] == pytest.approx(1.5 + t.ppf(0.975, 2) * se)
        assert set(result["support_warnings"]) >= {
            "single-contributing-event",
            "single-contributing-lineage",
        }


@pytest.mark.parametrize("units", [1.0, 1e-200, 1e200, -3.0])
def test_dense_rank_one_span_is_invariant_to_order_and_predictor_units(units):
    x = np.array([1.0, -2.0, 3.0, 4.0])
    y = np.array([2.0, 0.0, 1.0, 5.0])
    rows = _rows(x * units, y)
    rows.loc[1, "species_event_id"] = "e0"
    # C L is proportional to x even with unequal event multiplicities.
    c = np.diag([2, 2, 1, 1]) + np.outer(x, x) / 4
    precision = np.linalg.inv(c)
    beta = (x @ precision @ y) / (x @ precision @ x)
    residual = y - x * beta
    se = math.sqrt((residual @ precision @ residual) / (3 * (x @ precision @ x)))
    for order in ([0, 1, 2, 3], [2, 0, 3, 1]):
        result = gaussian_slope_test(rows.iloc[order], c[np.ix_(order, order)])
        assert result["degrees_of_freedom"] == 3
        assert result["coefficient"] * units == pytest.approx(beta)
        assert result["standard_error"] * abs(units) == pytest.approx(se)
        assert result["p_value"] == pytest.approx(2 * t.sf(abs(beta / se), 3))
        margin = t.ppf(0.975, 3) * se
        bounds = sorted([result["ci_lower"] * units, result["ci_upper"] * units])
        assert bounds == pytest.approx([beta - margin, beta + margin])


@pytest.mark.parametrize(("small", "df"), [(1e-200, 2), (1e-10, 1)])
def test_numerical_rank_does_not_filter_nonzero_predictors(small, df):
    rows = _rows([1, small, 0], [0, 1, 2])
    result = gaussian_slope_test(rows, [1, 4, 1])
    assert result["degrees_of_freedom"] == df
    assert result["n_contributing_events"] == 2
    assert result["coefficient"] / small == pytest.approx(1)


@pytest.mark.parametrize("policy", ["complete", "any", "matched"])
def test_both_methods_use_same_event_average_under_all_policies(policy):
    genes, species, options = _tables(complete=policy == "complete")
    if policy != "matched":
        options = dict(coverage_policy=policy)
    rows = rsc_design_rows(genes, species, "y", "x", **options)
    summary = block_sign_test(rows)
    reference = gaussian_slope_test(rows, rows.q)
    dense = gaussian_slope_test(rows, np.diag(rows.q))
    assert reference["coefficient"] == summary["coefficient"]
    assert reference["standard_error"] == pytest.approx(dense["standard_error"])
    if policy == "matched":
        assert sorted(summary["block_ratios"].values()) == pytest.approx(
            sorted([7 / 10, 64 / 96.5, 8 / 16])
        )
        assert "lineage-spans-blocks" in summary["support_warnings"]


@pytest.mark.parametrize(
    "bad",
    [
        [0, 1, 1],
        [1, -1, 2],
        [1, math.nan, 1],
        [1, 2],
        np.ones((3, 3)),
        np.eye(4),
        np.ones((3, 1)),
        np.diag([1, 1, math.inf]),
        [[1, 0.01, 0], [0, 1, 0], [0, 0, 1]],
        np.diag([1, 1, -1]),
        [1, 2, 1j],
    ],
)
def test_bad_covariance_rejected(bad):
    with pytest.raises(ValueError, match="covariance"):
        gaussian_slope_test(_rows([1, 2, 1], [2, 9, -3]), bad)


def test_gaussian_degeneracy_rejected():
    with pytest.raises(ValueError, match="three"):
        gaussian_slope_test(_rows(1, [1, 2]), [1, 1])
    with pytest.raises(ValueError, match="residual"):
        gaussian_slope_test(_rows([1, 2, 3], [2, 4, 6]), [3, 2, 1])
    with pytest.raises(ValueError, match="residual"):
        gaussian_slope_test(_rows([1, 0, 0], [2, 0, 0]), [1, 1, 1])


def test_sign_inversion_conservative_ties_and_zero_support():
    rows = _rows([1] * 10 + [0], [10, 1, 7, 6, 8, 2, 9, 4, 5, 3, 99])
    result = block_sign_test(rows, null=2)
    assert result["n_blocks"] == 10 and result["n_zero_design_blocks"] == 1
    assert result["n_tied"] == 1
    assert result["n_above"] == 8 and result["n_below"] == 1
    assert result["p_value"] == pytest.approx(2 * (1 + 10 + 45) / 1024)
    assert (result["ci_lower"], result["ci_upper"]) == (2, 9)
    assert block_sign_test(rows, null=1.99)["p_value"] < 0.05
    assert block_sign_test(rows, null=9.01)["p_value"] < 0.05
    assert block_sign_test(rows, null=9)["p_value"] >= 0.05
    tied = block_sign_test(rows.assign(y=0))
    assert tied["p_value"] == 1 and tied["n_tied"] == 10


def test_sign_resolution_at_boundary_and_larger_blocks():
    rows = _rows(1, [1, 2, 3, 4, 5, 6])
    assert block_sign_test(rows)["ci_lower"] == 1
    assert block_sign_test(rows, confidence_level=1 - 2 / 64)["ci_upper"] == 6
    rows.loc[1, "species_event_id"] = "e0"
    rows.loc[1, "x"] = -2
    rows.loc[2, "lineage_clade_id"] = "e1"
    by_event = block_sign_test(rows)
    assert by_event["ci_lower"] == -math.inf and by_event["ci_upper"] == math.inf
    assert by_event["minimum_p_value"] == 1 / 16
    assert "insufficient-sign-resolution" in by_event["support_warnings"]
    assert "lineage-spans-blocks" in by_event["support_warnings"]
    assert by_event["block_ratios"]["e0"] == pytest.approx(-3 / 5)
    blocks = {"e0": 1, "e2": 1, "e3": 2, "e4": 3, "e5": 4}
    combined = block_sign_test(rows, blocks=blocks)
    assert "lineage-spans-blocks" not in combined["support_warnings"]
    assert combined["n_blocks"] == 4
    assert combined["block_ratios"][1] == pytest.approx((-3 / 2 + 3) / (5 / 2 + 1))
    assert combined["coefficient"] == by_event["coefficient"]
    for bad in (list(range(6)), {"e0": 1}, {**blocks, "e1": 1}, {**blocks, "e0": ""}):
        with pytest.raises(ValueError, match="block"):
            block_sign_test(rows, blocks=bad)


@pytest.mark.parametrize("method", [block_sign_test, gaussian_slope_test])
def test_methods_reject_invalid_design_and_arguments(method):
    rows = _rows(1, [1, 3, 2])
    args = () if method is block_sign_test else ([1, 1, 1],)
    for bad in (
        rows.iloc[:0],
        rows.drop(columns="x"),
        rows.assign(x=0),
        rows.assign(x=math.nan),
        rows.assign(y=math.inf),
        rows.assign(lineage_clade_id=""),
        rows.assign(species_event_id=None),
        rows.assign(tree_id=["a", "a", "b"]),
        rows.assign(gene_clade_id="duplicated"),
        rows.assign(predictor=["x", "z", "z"]),
    ):
        with pytest.raises(ValueError):
            method(bad, *args)
    for bad_args in (
        dict(confidence_level=1),
        dict(confidence_level=0),
        dict(null=math.nan),
    ):
        with pytest.raises(ValueError):
            method(rows, *args, **bad_args)


def test_unrepresentable_slope_and_loading_fail_explicitly():
    rows = _rows(1e-320, [1, 2, 3])
    with pytest.raises(ValueError, match="numerical range"):
        gaussian_slope_test(rows, [1, 2, 3])
    with pytest.raises(ValueError, match="numerical range"):
        block_sign_test(rows)

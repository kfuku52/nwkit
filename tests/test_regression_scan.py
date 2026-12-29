"""Independent dense GLS, node reconstruction and finite-pool references."""

from itertools import combinations

import numpy as np
import pandas as pd
import pytest
from ete4 import Tree
from scipy.special import betainc
from scipy.stats import t

from nwkit.conditional_binary import ConditionalBinaryNull
from nwkit.ordinary_regression import fit_ordinary_regression
from nwkit.regression_scan import (
    _catalog,
    _hybrid_variance_bound,
    _selection,
    regress_scan,
)
from nwkit.regression_scan_null import Calibration, calibrate, statistics

TREE = (
    "((((a:0.8,b:1.2):1.1,(c:1.5,d:1):0.4):0.6,(e:0.8,f:1.3):1.6):0.7,"
    "(((g:1.4,h:0.7):0.8,(i:1,j:1.1):0.6):1.3,(k:0.9,l:1.9):0.4):0.5);"
)
MODES = ("clade-effect", "branch-change")
NULLS = ("conditional-ctmc", "parametric-bootstrap")


def example():
    return Tree(TREE), pd.DataFrame(
        {
            "leaf_name": list("abcdefghijkl"),
            "fg": [1, 1, 1, 0, 1, 0, 1, 1, 0, 0, 0, 0],
            "stratum": [0, 1] * 6,
            "x": [0.3, 1.4, 4, 2, 1, 3.1, 0.4, 5, 2, 1.5, 3, 4],
            "y": [8, 7, 1.5, 2, 0, 4, 7, 8, 2, 2.5, 5.6, 1],
            "z": [-4, 1, -2.3, 3, 3.2, 4.5, 2.5, 1.4, -1, 0, 4, -0.8],
        }
    )


def test_default_scan_range_draw_budget_and_finite_catalog_resolution():
    tree, data = example()
    options = dict(responses="y", foreground="fg", planned_responses=100)
    actual = regress_scan(tree, data, **options)
    explicit = regress_scan(
        tree, data, **options, min_support=2, replicates=9999, adjustment="by"
    )
    for table in ("summary", "components", "clades"):
        pd.testing.assert_frame_equal(getattr(actual, table), getattr(explicit, table))
    row = actual.summary.iloc[0]
    assert row["mode"] == "clade-effect"
    assert row.null_model == "conditional-ctmc"
    assert row.support_sizes == "2,3,4"
    assert row.pool_size == 10000 and row.p_resolution == 0.0001
    assert row.p_by >= row.p_bh >= row.p_global >= row.minimum_attainable_p
    assert (
        row.minimum_attainable_p
        >= row.p_resolution
        > 0.05 / (100 * sum(1 / rank for rank in range(1, 101)))
    )
    assert not row.catalog_reject and row.catalog_cutoff == 0
    assert not any(name.startswith("pc_") for name in actual.summary)


def covariance(tree, names):
    # Sum independent edge variances over shared paths, ignoring root length.
    result = np.zeros((len(names), len(names)))
    for edge in tree.descendants():
        descendants = set(edge.leaf_names())
        indicator = [name in descendants for name in names]
        result += edge.dist * np.outer(indicator, indicator)
    return result


def foreground_nodes(tree, names, labels):
    positive = {name for name, label in zip(names, labels, strict=True) if label}
    return [
        node
        for node in tree.descendants()
        if set(node.leaf_names()) <= positive
        and not set(node.up.leaf_names()) <= positive
    ]


def gls(c, design, y):
    precision = np.linalg.inv(c)
    base = np.linalg.inv(design.T @ precision @ design)
    coefficients = base @ design.T @ precision @ y
    residuals = y - design @ coefficients
    df = len(y) - design.shape[1]
    rate = residuals @ precision @ residuals / df
    scales = np.sqrt(np.diag(base) * rate)
    return coefficients, scales, df, rate


def reconstruct(tree, names, covariates, y):
    """Solve jointly for all internal values (including root) and slopes.

    Each edge contributes its squared increment divided by branch length.
    At tip i the latent state equals y_i minus its covariate effects.
    This reference works entirely in node coordinates.
    """
    internal = [node for node in tree.traverse() if not node.is_leaf]
    edges = list(tree.descendants())
    differences = np.zeros((len(edges), len(internal) + covariates.shape[1]))
    offset = np.zeros(len(edges))
    precision = np.diag([1 / edge.dist for edge in edges])
    for i, edge in enumerate(edges):
        differences[i, internal.index(edge.up)] = -1
        if edge.is_leaf:
            tip = names.index(edge.name)
            offset[i] = y[tip]
            differences[i, len(internal) :] = -covariates[tip]
        else:
            differences[i, internal.index(edge)] = 1
    covariance = np.linalg.inv(differences.T @ precision @ differences)
    means = -covariance @ differences.T @ precision @ offset
    increments = offset + differences @ means
    df = len(y) - covariates.shape[1] - 1
    rate = increments @ precision @ increments / df
    variances = np.diag(differences @ covariance @ differences.T) * rate
    return {
        edge: (increments[i], np.sqrt(variances[i]), df) for i, edge in enumerate(edges)
    }


def reference_fit(tree, names, labels, c, x, y, mode):
    nodes = foreground_nodes(tree, names, labels)
    if mode == "branch-change":
        reconstructed = reconstruct(tree, names, x[:, 1:], y)
        return {node: reconstructed[node] for node in nodes}
    indicators = np.array(
        [[s in set(node.leaf_names()) for node in nodes] for s in names]
    )
    b, se, df, _ = gls(c, np.column_stack([x, indicators]), y)
    return {node: (b[i], se[i], df) for i, node in enumerate(nodes, start=x.shape[1])}


@pytest.mark.parametrize("mode", MODES)
def test_signed_estimates_and_scales_against_independent_models(mode):
    tree, data = example()
    result = regress_scan(
        tree,
        data,
        responses=["y", "z"],
        foreground="fg",
        covariates=["x"],
        mode=mode,
        replicates=59,
        seed=837,
    )
    names = data.leaf_name.tolist()
    c = covariance(tree, names)
    x = np.column_stack([np.ones(len(data)), data.x])
    assert set(result.clades.descendant_taxa) == {"a,b", "c", "e", "g,h"}
    assert result.clades.branch_clade_id.str.fullmatch(
        "clade-sha256:[0-9a-f]{64}"
    ).all()
    assert result.clades.branch_clade_id.nunique() == 4
    assert result.summary.response.tolist() == ["y", "z"]
    for row in result.summary.itertuples():
        assert (row.num_positive_tips, row.num_clades) == (6, 4)
        y = data[row.response].to_numpy()
        b, se, df, _ = gls(c, np.column_stack((x, data.fg)), y)
        expected_t = b[-1] / se[-1]
        assert row.pooled_coefficient == pytest.approx(b[-1], rel=1e-12)
        assert row.pooled_standard_error == pytest.approx(se[-1], rel=1e-12)
        assert row.pooled_statistic == pytest.approx(expected_t, rel=1e-12)
        assert row.pooled_p_value == pytest.approx(
            2 * t.sf(abs(expected_t), df), rel=1e-12
        )
        assert row.pooled_df == df
        expected = reference_fit(tree, names, data.fg, c, x, y, mode)
        actual = result.clades.query("response == @row.response").set_index(
            "descendant_taxa"
        )
        for node, (estimate, scale, df) in expected.items():
            tips = sorted(node.leaf_names())
            fitted = actual.loc[",".join(tips)]
            assert fitted.stem_length == node.dist
            assert fitted.num_descendant_taxa == len(tips)
            assert fitted.df == df
            np.testing.assert_allclose(
                [fitted.estimate, fitted.scale, fitted.score],
                [estimate, scale, estimate / scale],
                rtol=1e-12,
                atol=1e-13,
            )


def test_pooled_comparison_matches_nwkit_ordinary_brownian_reml():
    tree, data = example()
    scan = regress_scan(
        tree, data, responses="y", foreground="fg", covariates="x", replicates=19
    )
    values = data.set_index("leaf_name").to_dict()
    conventional = (
        fit_ordinary_regression(
            tree,
            {"y": values["y"]},
            {"x": values["x"], "fg": values["fg"]},
            ["y"],
            ["x", "fg"],
            reml=True,
        )
        .set_index("term")
        .loc["fg"]
    )
    for key in ("coefficient", "standard_error", "statistic", "p_value"):
        assert scan.summary.at[0, "pooled_" + key] == pytest.approx(
            conventional[key], rel=1e-11
        )


def test_conditional_stem_scale_matches_prediction_error_over_edge_innovations():
    """Recover the full prediction error by perturbing one innovation at a time."""
    tree, data = example()
    names = data.leaf_name.tolist()
    edges = list(tree.descendants())
    loadings = np.array(
        [[name in set(edge.leaf_names()) for edge in edges] for name in names]
    ) * np.sqrt([edge.dist for edge in edges])
    # A root child, a singleton, and two nuisance slopes, one strongly
    # correlated with the root child. The fitted mean is linear in y.
    data["fg"] = data.leaf_name.isin(list("abcdefk")).astype(int)
    data["proxy"] = data.leaf_name.isin(list("abcdef")).astype(int) + 0.02 * data.x
    responses = [f"edge_{i}" for i in range(len(edges))]
    for name, delta in zip(responses, loadings.T, strict=True):
        data[name] = data.y + delta
    result = regress_scan(
        tree,
        data,
        foreground="fg",
        covariates=["proxy", "z"],
        responses=["y", *responses],
        mode="branch-change",
        null_model="parametric-bootstrap",
        replicates=49,
    )
    x = np.column_stack([np.ones(len(names)), data.proxy, data.z])
    c = loadings @ loadings.T
    _, _, df, rate = gls(c, x, data.y.to_numpy())
    for node in foreground_nodes(tree, names, data.fg):
        group = ",".join(sorted(node.leaf_names()))
        rows = result.clades[result.clades.descendant_taxa == group].set_index(
            "response"
        )
        assert rows.loc["y", "df"] == df
        error = rows.loc[responses, "estimate"].to_numpy() - rows.loc["y", "estimate"]
        idx = edges.index(node)
        error[idx] -= np.sqrt(node.dist)
        variance = rows.loc["y", "scale"] ** 2 / rate
        assert variance == pytest.approx(error @ error, rel=1e-12)
        # The error is orthogonal to every estimable residual contrast.
        contrasts = np.linalg.qr(x, mode="complete")[0][:, x.shape[1] :]
        np.testing.assert_allclose(contrasts.T @ loadings @ error, 0, atol=1e-12)
        cross = np.sqrt(node.dist) * loadings[:, idx]
        known = node.dist - cross @ np.linalg.solve(c, cross)
        assert variance > known


def brute_force(scores, ks):
    # Direct O(N^2) enumeration, including the focal row in every comparison.
    values = np.array(
        [
            [
                max(0.0, sorted(sign * row, reverse=True)[k - 1])
                for sign in (1, -1)
                for k in ks
            ]
            for row in scores
        ]
    )
    ranks = np.array([(values >= row - 1e-12).sum(axis=0) for row in values])
    minima = ranks.min(axis=1)
    calibrated = np.array([(minima <= rank).mean() for rank in ranks[0]])
    return (
        values[0],
        ranks[0] / len(scores),
        calibrated,
        (minima == minima.min()).mean(),
    )


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize(
    "null, stratified", [(NULLS[0], False), (NULLS[0], True), (NULLS[1], False)]
)
def test_every_component_against_refitted_full_pool(mode, null, stratified):
    tree, data = example()
    names = data.leaf_name.tolist()
    c = covariance(tree, names)
    labels = data.fg.to_numpy()
    x = np.column_stack([np.ones(len(data)), data.x])
    strata = data.stratum.to_numpy() if stratified else None
    if stratified:
        x = np.column_stack([x, strata])
    b, seed = 47, 284
    result = regress_scan(
        tree,
        data,
        responses="y,z",
        foreground="fg",
        covariates="x",
        strata="stratum" if stratified else None,
        mode=mode,
        null_model=null,
        support_sizes="4,1,2",
        min_support=1,
        replicates=b,
        seed=seed,
        planned_responses=5,
    )
    if null == "conditional-ctmc":
        sampler = ConditionalBinaryNull(tree, names, conditioning_strata=strata)
        patterns = sampler.sample(labels, replicates=b, seed=seed)
        assert all(sampler.summary(pattern) == (6, 4) for pattern in patterns)
        if stratified:
            assert (patterns @ strata == labels @ strata).all()
    else:
        patterns = np.tile(labels, (b, 1))
    for row in result.summary.itertuples():
        y = data[row.response].to_numpy()
        if null == "parametric-bootstrap":
            beta, _, _, variance = gls(c, x, y)
            z = np.random.default_rng(seed).standard_normal((b, len(names)))
            simulated = x @ beta + np.sqrt(variance) * (z @ np.linalg.cholesky(c).T)
        else:
            simulated = np.tile(y, (b, 1))
        scores = []
        for pattern, response in zip(
            np.vstack([labels, patterns]), np.vstack([y, simulated]), strict=True
        ):
            fits = reference_fit(tree, names, pattern, c, x, response, mode)
            scores.append([estimate / scale for estimate, scale, _ in fits.values()])
        observed, raw, calibrated, minimum = brute_force(np.array(scores), [1, 2, 4])
        components = result.components.query("response == @row.response")
        assert components.k.tolist() == [1, 2, 4] * 2
        assert components.direction.tolist() == ["positive"] * 3 + ["negative"] * 3
        np.testing.assert_allclose(
            components.statistic, observed, rtol=1e-12, atol=1e-13
        )
        np.testing.assert_array_equal(components.raw_p, raw)
        np.testing.assert_array_equal(components.calibrated_p, calibrated)
        np.testing.assert_array_equal(components.is_min_p, raw == raw.min())
        assert row.min_p == raw.min()
        assert row.p_global == calibrated.min()
        assert row.minimum_attainable_p == minimum
        assert row.pool_size == b + 1
        assert row.p_resolution == 1 / (b + 1)
        assert row.support_sizes == "1,2,4"
        assert row.planned_responses == 5


def test_inclusive_ranks_for_ties_zeros_duplicates_and_every_observed_position():
    scores = np.array(
        [[4, 4, -2], [4, 4, -2], [0, 0, 0], [2, -3, -3], [-4, 1, 2], [4, 1, 1]]
    )
    sizes = np.arange(1, 4)
    for i in range(len(scores)):
        ordered = np.roll(scores, i, axis=0)
        values, raw, calibrated, minimum = brute_force(ordered, sizes)
        pool = statistics(ordered, sizes)
        np.testing.assert_array_equal(values, pool[0])
        (result,) = calibrate(pool[:1], pool[1:], 1e-13)
        np.testing.assert_array_equal(result.raw, raw)
        np.testing.assert_array_equal(result.calibrated, calibrated)
        assert result.minimum_attainable == minimum
        assert result.global_p == calibrated.min()
        assert (raw[values == 0] == 1).all()


@pytest.mark.parametrize("n", [27, 1025])
def test_tolerance_ties_use_each_threshold_even_in_overlapping_chains(n):
    tol = 64 * 80 * np.finfo(float).eps
    rng = np.random.default_rng(25)
    # The central value ties with both neighbors. The outer two do not tie
    # with one another. Near zero even strictly positive values can rank last.
    pool = np.zeros((n, 6))
    for j, base in enumerate([0.0, 0.75, 1.0, 4.0, 1e8]):
        scale = tol * max(1, base)
        pool[:, j] = base + scale * rng.choice([0, 0.5, 1, 1.5, 2.25, 3], size=n)
        pool[:5, j] = base + scale * np.array([0, 0.75, 1.5, 1, 2])
    bounds = pool - tol * np.maximum(1, np.abs(pool))
    ranks = np.column_stack(
        [
            np.count_nonzero(x[:, None] >= thresholds, axis=0)
            for x, thresholds in zip(pool.T, bounds.T, strict=True)
        ]
    )
    minimum = ranks.min(axis=1)
    for row in (0, 1, 2, 3):
        others = np.delete(pool, row, axis=0)
        expected = [(minimum <= rank).mean() for rank in ranks[row]]
        for observations in (pool[[row]], pool[[row, 0]]):
            result = list(calibrate(observations, others, tol))[0]
            np.testing.assert_array_equal(result.raw, ranks[row] / n)
            np.testing.assert_array_equal(result.calibrated, expected)
            assert result.minimum_attainable == (minimum == minimum.min()).mean()


@pytest.mark.parametrize("rule", ["bh", "by"])
def test_catalog_step_up_uses_all_planned_responses_including_ones(rule):
    p = np.array([0.006, 0.51, 0.002, 0.006, 0.04])
    padded = np.sort(np.r_[p, 1, 1, 1])
    harmonic = sum(1 / i for i in range(1, 9))
    bh, by, cutoff = _catalog(p, 8, 0.05, rule, 1000)
    for adjusted, factor in [(bh, 1), (by, harmonic)]:
        correct = [
            min(
                1,
                min(8 * factor * x / j for j, x in enumerate(padded, 1) if x >= value),
            )
            for value in p
        ]
        np.testing.assert_allclose(adjusted, correct, rtol=1e-14)
    assert cutoff == pytest.approx(0.05 * 3 / (8 * (harmonic if rule == "by" else 1)))
    assert _catalog(np.array([0.1, 0.9]), 2, 0.05, rule, 10)[2] == 0


def test_catalog_cutoff_includes_last_accepted_rank_after_round_trip():
    p = np.array([5 / 110])
    _, by, cutoff = _catalog(p, 2, 15 / 110, "by", 110)
    assert by[0] == 15 / 110
    assert cutoff == p[0]
    # A much larger implicit family must not require materializing P=1 rows.
    bh, by, cutoff = _catalog(np.array([1 / 10000]), 300, 0.05, "bh", 10000)
    assert bh[0] == 0.03
    assert by[0] == pytest.approx(0.03 * sum(1 / i for i in range(1, 301)))
    assert cutoff == 1 / 6000


@pytest.mark.parametrize(
    "rule, planned, tested, pool_size",
    [("bh", 3, 3, 40), ("bh", 43, 43, 40), ("by", 3, 2, 110)],
)
def test_equal_catalog_boundary_is_inclusive_and_matches_adjusted_p(
    rule, planned, tested, pool_size
):
    tree, data = example()
    data["fg"] = (data.leaf_name == "c").astype(int)
    names = [f"copy_{i}" for i in range(tested)]
    data = data.assign(**{name: data.y + 100 * data.fg for name in names})
    # One extreme in each direction gives global P = 2 / pool_size. For BY
    # the two tests and one planned P=1 give (2/110) * (3/2) * (11/6) = .05.
    for alpha, reject in [(0.05, True), (np.nextafter(0.05, 0), False)]:
        result = regress_scan(
            tree,
            data,
            responses=names,
            foreground="fg",
            null_model="parametric-bootstrap",
            min_support=1,
            replicates=pool_size - 1,
            seed=7,
            planned_responses=planned,
            adjustment=rule,
            alpha=alpha,
        )
        summary = result.summary
        assert (summary.p_global == 2 / pool_size).all()
        assert (summary[f"p_{rule}"] == 0.05).all()
        assert (summary.catalog_cutoff == (2 / pool_size if reject else 0)).all()
        assert (summary.catalog_reject == reject).all()
        assert (summary.selected_k.notna() == reject).all()
        assert (result.clades.selected == reject).all()


def test_broadest_passing_support_both_directions_and_all_boundary_ties():
    scores = np.array([7, 5, 5, 1, -6, -3, -3, -1])
    sizes = np.array([1, 2, 4])
    observed = statistics(scores, sizes)
    p = np.array([0.001, 0.025, 0.49, 0.011, 0.02, 0.44])
    calibration = Calibration(p / 2, p, 0.001)
    k, passed, selected, members, boundary = _selection(
        observed, calibration, sizes, 0.025, scores, 1e-13
    )
    assert k == 2
    np.testing.assert_array_equal(passed, [1, 1, 0, 1, 1, 0])
    np.testing.assert_array_equal(selected, [0, 1, 0, 0, 1, 0])
    np.testing.assert_array_equal(members[0], [1, 1, 1, 0, 0, 0, 0, 0])
    np.testing.assert_array_equal(members[1], [0, 0, 0, 0, 1, 1, 1, 0])
    np.testing.assert_array_equal(boundary, [0, 1, 1, 0, 0, 1, 1, 0])


def _closed_tests(p, k, level):
    """Enumerate Bonferroni intersection tests, independent of both sorts."""
    sets = [
        (group, min(1.0, size * min(p[i] for i in group)))
        for size in range(1, len(p) + 1)
        for group in combinations(range(len(p)), size)
    ]
    conjunction = max(q for group, q in sets if len(group) == len(p) - k + 1)
    lower = sum(
        all(q <= level for group, q in sets if j in group) for j in range(len(p))
    )
    return conjunction, lower


def _reference_pc(tree, data, response, k, level, *, strata=False):
    names = data.leaf_name.tolist()
    x = np.column_stack([np.ones(len(data)), data.x])
    if strata:
        x = np.column_stack([x, data.stratum])
    fits = reference_fit(
        tree,
        names,
        data.fg,
        covariance(tree, names),
        x,
        data[response].to_numpy(),
        "clade-effect",
    )
    tails = {1: [], -1: []}
    for b, se, df in fits.values():
        assert df == len(data) - x.shape[1] - len(fits)
        # Beta integral for the smaller Student tail, stable at either sign.
        tail = betainc(df / 2, 0.5, df / (df + (b / se) ** 2)) / 2
        for sign in tails:
            tails[sign].append(tail if sign * b >= 0 else 1 - tail)
    pos, lower_pos = _closed_tests(tails[1], k, level)
    neg, lower_neg = _closed_tests(tails[-1], k, level)
    return pos, neg, min(1, 2 * min(pos, neg)), lower_pos, lower_neg


@pytest.mark.parametrize("k", [2, 3, 4])
@pytest.mark.parametrize("rule", ["bh", "by"])
@pytest.mark.parametrize("strata", [False, True])
def test_partial_conjunction_against_gls_and_all_intersections(k, rule, strata):
    tree, data = example()
    data = data.assign(
        gain=data.y + 30 * data.fg,
        loss=data.z - 40 * data.fg,
        mixed=data.y + 60 * data.fg * np.where(data.leaf_name < "e", 1, -1),
    )
    responses = ["gain", "z", "loss", "mixed", "y"]
    planned, alpha = 9, 0.05
    result = regress_scan(
        tree,
        data,
        responses=responses,
        foreground="fg",
        covariates="x",
        strata="stratum" if strata else None,
        support_sizes=[4],
        replicates=13,
        partial_conjunction=np.int64(k),
        planned_responses=planned,
        adjustment=rule,
        alpha=alpha,
    )
    table = result.summary
    assert (table.pc_k == k).all()
    assert (table.support_sizes == "4").all()
    expected = np.array(
        [
            _reference_pc(tree, data, r, k, alpha / (2 * planned), strata=strata)
            for r in responses
        ]
    )
    np.testing.assert_allclose(
        table[["pc_p_positive", "pc_p_negative", "pc_p"]],
        expected[:, :3],
        rtol=2e-12,
        atol=0,
    )
    np.testing.assert_array_equal(
        table[["pc_positive_lower_bound", "pc_negative_lower_bound"]],
        expected[:, 3:],
    )
    padded = sorted([*expected[:, 2], *([1.0] * (planned - len(table)))])
    for name, factor in [("bh", 1), ("by", sum(1 / i for i in range(1, planned + 1)))]:
        adjusted = [
            min(
                1,
                min(
                    planned * factor * q / rank
                    for rank, q in enumerate(padded, 1)
                    if q >= p
                ),
            )
            for p in expected[:, 2]
        ]
        np.testing.assert_allclose(table[f"pc_{name}"], adjusted, rtol=2e-12, atol=0)
        if rule == name:
            np.testing.assert_array_equal(table.pc_reject, np.array(adjusted) <= alpha)
    assert (table.pc_p < table.p_resolution).any()
    assert not table.catalog_reject.any()
    assert table.pc_reject.any()


def test_analytic_test_is_separate_from_scan_and_invariant_to_null():
    tree, data = example()
    data = data.assign(strong=data.y + 20 * data.fg)
    options = dict(
        responses="y,z,strong", foreground="fg", planned_responses=17, alpha=0.1
    )
    common = None
    for settings in (
        dict(
            covariates="x",
            strata="stratum",
            support_sizes=[4],
            replicates=37,
            seed=19,
        ),
        dict(
            covariates="x,stratum",
            null_model="parametric-bootstrap",
            min_support=1,
            replicates=999,
            seed=991,
        ),
    ):
        baseline = regress_scan(tree, data, **options, **settings)
        enabled = regress_scan(tree, data, **options, **settings, partial_conjunction=2)
        extra = enabled.summary.filter(regex="^pc_")
        assert len(extra.columns) == 10
        assert (extra.pc_method == "bonferroni").all()
        pd.testing.assert_frame_equal(
            baseline.summary,
            enabled.summary.drop(columns=extra.columns),
            check_exact=True,
        )
        for table in ("components", "clades"):
            pd.testing.assert_frame_equal(
                getattr(baseline, table), getattr(enabled, table), check_exact=True
            )
        if common is not None:
            pd.testing.assert_frame_equal(common, extra, check_exact=True)
        common = extra


@pytest.mark.parametrize("k", [2, 3, 4])
def test_hybrid_against_dense_gls_and_exhaustive_variance_bound(k):
    tree, data = example()
    names = data.leaf_name.tolist()
    d = np.column_stack(
        [
            data.leaf_name.isin(node.leaf_names())
            for node in foreground_nodes(tree, names, data.fg)
        ]
    )
    m = d.shape[1]
    r = m - k + 1
    design = np.column_stack([np.ones(len(data)), data.x, d])
    c = covariance(tree, names)
    base = np.linalg.inv(design.T @ np.linalg.inv(c) @ design)[-m:, -m:]
    correlation = base / np.sqrt(np.outer(np.diag(base), np.diag(base)))
    assert correlation.min() < 0
    subsets = list(combinations(range(m), r))
    row_sums = [
        max(sum(max(0, row[j]) for j in subset) for subset in subsets)
        for row in correlation
    ]
    bound = max(sum(row_sums[i] for i in subset) for subset in subsets)
    for subset in subsets:
        assert correlation[np.ix_(subset, subset)].sum() <= bound + 1e-14
    assert _hybrid_variance_bound(np.linalg.cholesky(base), r) == pytest.approx(bound)

    data = data.assign(
        up=data.y + 1e6 * data.fg,
        down=-data.y - 1e6 * data.fg,
        opposing=data.z + d @ [25, 20, -18, -20],
        few=data.z + 100 * d[:, : k - 1].sum(axis=1),
    )
    responses = ["up", "down", "opposing", "few", "y"]
    options = dict(
        responses=responses,
        foreground="fg",
        covariates="x",
        partial_conjunction=k,
        planned_responses=7,
        replicates=23,
    )
    ordinary = regress_scan(tree, data, **options, partial_method="bonferroni")
    actual = regress_scan(tree, data, **options, partial_method="hybrid")
    for field in ("clades", "components"):
        pd.testing.assert_frame_equal(
            getattr(ordinary, field), getattr(actual, field), check_exact=True
        )
    unchanged = [
        col
        for col in actual.summary
        if not col.startswith("pc_") or col.endswith("lower_bound") or col == "pc_k"
    ]
    pd.testing.assert_frame_equal(
        ordinary.summary[unchanged], actual.summary[unchanged], check_exact=True
    )
    table = actual.summary
    assert (table.pc_method == "hybrid").all()
    if r == 1:
        pd.testing.assert_frame_equal(
            ordinary.summary.drop(columns="pc_method"),
            table.drop(columns="pc_method"),
            check_exact=True,
        )
    expected = []
    for name in responses:
        b, se, df, _ = gls(c, design, data[name].to_numpy())
        scores = (b / se)[-m:]
        directional = []
        for sign in [1, -1]:
            signed = sign * scores
            bonferroni = max(
                min(1, r * min(t.sf(signed[j], df) for j in subset))
                for subset in subsets
            )
            total = min(sum(signed[i] for i in subset) for subset in subsets)
            aggregate = (
                betainc(df / 2, 0.5, df / (df + total**2 / bound)) / 2
                if total > 0
                else 1
            )
            directional.append(
                bonferroni if r == 1 else min(1, 2 * min(bonferroni, aggregate))
            )
        expected.append([*directional, min(1, 2 * min(directional))])
    np.testing.assert_allclose(
        table[["pc_p_positive", "pc_p_negative", "pc_p"]], expected, rtol=2e-9, atol=0
    )
    np.testing.assert_allclose(
        table.loc[2:, ["pc_p_positive", "pc_p_negative", "pc_p"]],
        expected[2:],
        rtol=2e-12,
        atol=0,
    )
    # Independently adjust the analytic P-values, including two omitted tests.
    padded = sorted([*(row[2] for row in expected), 1.0, 1.0])
    for name, factor in [("pc_bh", 1), ("pc_by", sum(1 / i for i in range(1, 8)))]:
        adjusted = [
            min(
                1,
                min(
                    7 * factor * p / rank
                    for rank, p in enumerate(padded, 1)
                    if p >= row[2]
                ),
            )
            for row in expected
        ]
        np.testing.assert_allclose(table[name], adjusted, rtol=2e-9, atol=0)
    assert 0 < table.pc_p[0] < 1e-25 and table.pc_p[0] == table.pc_p[1]
    assert table.pc_p_positive[0] == table.pc_p_negative[1]
    assert table.pc_reject.equals((table.pc_by <= 0.05))
    if r > 1:
        assert table.pc_p[0] < ordinary.summary.pc_p[0]
        smallest = sorted(actual.clades.query("response == 'up'").score)[:r]
        extreme = 2 * betainc(df / 2, 0.5, df / (df + sum(smallest) ** 2 / bound))
        assert table.pc_p[0] == pytest.approx(extreme, rel=1e-13, abs=0)
    boot = regress_scan(
        tree,
        data,
        **options,
        partial_method="hybrid",
        null_model="parametric-bootstrap",
    )
    pd.testing.assert_frame_equal(
        boot.summary.filter(regex="^pc_"), table.filter(regex="^pc_"), check_exact=True
    )


def test_hybrid_variance_bound_protects_diagonal_under_negative_correlations():
    # The four centered indicators have correlation -1/3 off the diagonal.
    weights = np.eye(4) - 0.25
    for r in (1, 2, 3):
        assert _hybrid_variance_bound(weights, r) == r


def test_analytic_tails_keep_small_probabilities_and_exchange_under_sign_reversal():
    tree, data = example()
    strong = data.y + 1e6 * data.fg
    result = regress_scan(
        tree,
        data.assign(up=strong, down=-strong),
        responses="up,down",
        foreground="fg",
        covariates="x",
        partial_conjunction=4,
        planned_responses=100,
        replicates=1,
        null_model="parametric-bootstrap",
    )
    up, down = result.summary.itertuples()
    scores = result.clades.query("response == 'up'").score
    df = len(data) - 2 - 4
    expected = betainc(df / 2, 0.5, df / (df + min(scores) ** 2))
    assert 0 < expected < 1e-25
    assert up.pc_p_positive == down.pc_p_negative
    assert up.pc_p_negative == down.pc_p_positive == 1
    assert up.pc_p == down.pc_p == 2 * up.pc_p_positive
    assert up.pc_p == pytest.approx(expected, rel=1e-13, abs=0)
    assert up.pc_bh == pytest.approx(expected * 50, rel=1e-13, abs=0)
    assert up.pc_by == pytest.approx(
        expected * 50 * sum(1 / j for j in range(1, 101)), rel=1e-13, abs=0
    )
    assert up.pc_reject and down.pc_reject
    assert up.pc_positive_lower_bound == down.pc_negative_lower_bound == 4
    assert up.pc_negative_lower_bound == down.pc_positive_lower_bound == 0


def test_partial_conjunction_null_with_k_minus_one_true_shifts():
    tree, data = example()
    # Fix the design with two large effects. Entries of each four-score vector
    # share a GLS background estimate and a fitted residual variance.
    rng = np.random.default_rng(723)
    n, trials = len(data), 512
    labels = data.leaf_name.isin(["a", "b", "c"]).to_numpy()
    c = covariance(tree, data.leaf_name)
    noise = np.linalg.cholesky(c) @ rng.standard_normal((n, trials))
    y = noise + (60 * labels + 4 - data.x.to_numpy())[:, None]
    responses = [f"case_{j}" for j in range(trials)]
    frame = pd.concat([data, pd.DataFrame(y, columns=responses)], axis=1)
    table = regress_scan(
        tree,
        frame,
        responses=responses,
        foreground="fg",
        covariates="x",
        partial_conjunction=3,
        null_model="parametric-bootstrap",
        replicates=9,
    ).summary
    # Compute the third one-sided P from the two genuinely null coefficients
    # using the noise alone. Adding columns of the design preserves residuals.
    design = np.column_stack(
        [
            np.ones(n),
            data.x,
            *(
                data.leaf_name.isin(group)
                for group in (["a", "b"], ["c"], ["e"], ["g", "h"])
            ),
        ]
    )
    expected = []
    for errors in noise.T:
        beta, se, df, _ = gls(c, design, errors)
        null_t = beta[-2:] / se[-2:]
        expected.append(min(1, 4 * t.sf(max(null_t), df)))
    np.testing.assert_allclose(table.pc_p, expected, rtol=3e-12, atol=0)
    assert 0 < (table.pc_p <= 0.05).mean() < 0.05
    assert (table.pc_positive_lower_bound == 2).all()
    assert (table.pc_negative_lower_bound == 0).all()
    assert not table.pc_reject.any()


def test_fixed_k_monotonicity_holm_stopping_and_choice_of_adjustment():
    tree, data = example()
    nodes = foreground_nodes(tree, data.leaf_name, data.fg)
    indicators = np.column_stack(
        [data.leaf_name.isin(node.leaf_names()) for node in nodes]
    )
    design = np.column_stack((np.ones(len(data)), data.x, indicators))
    b, se, df, _ = gls(covariance(tree, data.leaf_name), design, data.y.to_numpy())
    # Add design columns to set the target t statistics without changing RSS.
    target = t.isf([0.0001, 0.0035, 0.007, 0.008], df)
    options = dict(
        responses="y",
        foreground="fg",
        covariates="x",
        null_model="parametric-bootstrap",
        replicates=7,
        partial_conjunction=2,
    )

    def test_row(offset=0, planned=2, **kwargs):
        shift = se[-4:] * (target + offset) - b[-4:]
        frame = data.assign(y=data.y + indicators @ shift)
        return regress_scan(
            tree, frame, **options, planned_responses=planned, **kwargs
        ).summary.iloc[0]

    by, bh = test_row(), test_row(adjustment="bh")
    assert by.pc_bh == pytest.approx(0.042)
    assert by.pc_by == pytest.approx(0.063)
    assert not by.pc_reject and bh.pc_reject
    assert test_row(alpha=by.pc_by).pc_reject
    assert not test_row(alpha=np.nextafter(by.pc_by, 0)).pc_reject
    # At .05 / (2 * 2), Holm stops at .007 > .0125/2. The last tail
    # .008 < .0125 cannot pass on its own after that first failure.
    assert by.pc_positive_lower_bound == bh.pc_positive_lower_bound == 2
    assert by.pc_negative_lower_bound == 0
    assert test_row(planned=4).pc_positive_lower_bound == 1
    stronger = [by, test_row(0.2), test_row(1), test_row(5)]
    for name in ("pc_p_positive", "pc_p", "pc_bh", "pc_by"):
        assert (np.diff([row[name] for row in stronger]) < 0).all()
    assert (np.diff([r.pc_positive_lower_bound for r in stronger]) >= 0).all()
    assert stronger[-1].pc_positive_lower_bound == 4

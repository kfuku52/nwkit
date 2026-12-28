"""Synthetic cross-fitting checks with independent dense residual likelihoods."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from scipy import linalg, optimize
from scipy.stats import t

from nwkit.rsc_calibration import _Family, _Training, crossfit_rsc
from nwkit.speciation_support import rsc_design_rows
from tests.test_rsc_matched import _tables


def _components(rows):
    event = rows.species_event_id.to_numpy()
    lineage = rows.lineage_clade_id.to_numpy()
    return (
        np.diag(rows.q / rows.q.median()),
        np.equal.outer(event, event).astype(float),
        np.equal.outer(lineage, lineage) * np.outer(rows.x, rows.x),
    )


def _mixed_rows(n, width, rng):
    x = rng.normal(size=n)
    lineage = np.arange(n) % width
    # An extra lineage with zero predictor support is inactive in training.
    x[-1], lineage[-1] = 0, width
    return pd.DataFrame(
        dict(
            x=x,
            y=rng.normal(size=n),
            q=rng.uniform(0.3, 2, n),
            species_event_id=(np.arange(n) % (n // 2 + 1)).astype(str),
            lineage_clade_id=lineage.astype(str),
        )
    )


def _dense_terms(rows, training, a, b):
    # Directly whiten and project the two full covariance components.
    # No event diagonalization, padding or Woodbury identity.
    d, e, z = _components(rows)
    weight = 1 / np.sqrt(d.diagonal())
    h = linalg.null_space((weight * rows.x.to_numpy())[None, :])
    project = h.T * weight
    r = project @ rows.y.to_numpy()
    r /= linalg.norm(r)
    e = project @ e @ project.T / training.event_scale
    z = project @ z @ project.T / training.slope_scale**2
    m = np.eye(len(r)) + a * e + b * z
    score = np.linalg.solve(m, r)
    quad = r @ score
    value = np.linalg.slogdet(m)[1] + len(r) * np.log(quad)

    def derivative(component):
        return (
            np.trace(np.linalg.solve(m, component))
            - len(r) * (score @ component @ score) / quad
        )

    return value, (1 + a) * derivative(e), (1 + b) * derivative(z)


def test_mixed_batches_match_dense_value_and_gradient():
    rng = np.random.default_rng(216)
    sizes = [(3, 1), (11, 3), (47, 13), (8, 2), (10, 3), (37, 1), (9, 2)]
    families = [_Family(_mixed_rows(n, width, rng)) for n, width in sizes]
    training = _Training(families)
    assert [f.z.shape[1] for f in families] == [width for _, width in sizes]
    # A single wide, long design must not set the storage for every family.
    assert sum(batch.z.size for batch in training.batches) < 4 * sum(
        f.z.size for f in families
    )
    for a, b in [(0, 0), (0, 3), (4, 0), (2.5, 1.3), (150, 90)]:
        expected = np.mean(
            [_dense_terms(f.rows, training, a, b) for f in families], axis=0
        )
        value, grad = training.objective(np.log1p([a, b]))
        np.testing.assert_allclose([value, *grad], expected, rtol=1e-12, atol=1e-12)


@pytest.fixture(scope="module")
def matched():
    genes, species, options = _tables()
    rows = rsc_design_rows(genes, species, "y", "x", **options)
    # Some families have a singleton and a duplicated event with opposite
    # predictor signs. Vary the unknown slopes and scales independently.
    rng = np.random.default_rng(614)
    families = {}
    for i in range(32):
        frame = rows.drop(index=5) if i % 2 else rows
        d, e, z = _components(frame)
        noise = np.linalg.cholesky(d + 1.3 * e + 0.14 * z) @ rng.normal(size=len(d))
        y = (i - 11) * frame.x + (i + 1) * noise
        families[str(i)] = frame.assign(tree_id=str(i), y=y)
    return families, {key: int(key) // 2 % 2 for key in families}


def _dense_fit(training):
    # Direct Euclidean orthogonal complements, with neither diagonal
    # prewhitening nor low-rank updates. Minimize without derivatives.
    projected = []
    for rows in training:
        h = linalg.null_space(rows.x.to_numpy()[None, :])
        projected.append(
            (h.T @ rows.y.to_numpy(), *(h.T @ m @ h for m in _components(rows)))
        )

    def loss(ratios):
        a, b = ratios
        total = 0
        for r, d, e, z in projected:
            m = d + a * e + b * z
            quad = r @ np.linalg.solve(m, r)
            total += np.linalg.slogdet(m)[1] + len(r) * np.log(quad / len(r))
        return total

    fit = optimize.minimize(
        loss,
        [1, 0.1],
        method="Nelder-Mead",
        bounds=[(0, None)] * 2,
        options=dict(xatol=1e-9, fatol=1e-10),
    )
    assert fit.success and min(fit.x) > 0
    return fit.x


def _dense_test(rows, ratios, estimand):
    a, b = ratios
    d, e, z = _components(rows)
    covariance = d + a * e + b * z
    precision = np.linalg.inv(covariance)
    x, y = rows.x.to_numpy(), rows.y.to_numpy()
    if estimand == "common":
        weighted = precision @ x
        space = x[:, None]
    else:
        counts = rows.groupby("species_event_id").x.transform("size").to_numpy()
        weighted = x / counts
        space = np.column_stack([x, covariance @ weighted])
    loading = weighted / (weighted @ x)
    df = len(x) - space.shape[1]
    fit = np.linalg.solve(space.T @ precision @ space, space.T @ precision @ y)
    residual = y - space @ fit
    scale = (residual @ precision @ residual) / df
    return loading @ y, np.sqrt(scale * (loading @ covariance @ loading)), df


@pytest.mark.parametrize("estimand", ["event-average", "common"])
def test_matched_against_dense_likelihood_and_held_out_pivots(matched, estimand):
    families, folds = matched
    out = crossfit_rsc(
        families, folds, estimand=estimand, null=-0.5, confidence_level=0.9
    )
    assert out.index.name == "family" and list(out.index) == list(families)
    assert (out.estimand == estimand).all()
    assert out.fold.to_dict() == folds
    assert (out.n_training_families == 16).all() and out.few_training_families.all()
    assert not out.event_boundary.any() and not out.lineage_boundary.any()
    for fold in [0, 1]:
        training = [r for k, r in families.items() if folds[k] != fold]
        ratios = _dense_fit(training)
        held = out.loc[out.fold == fold]
        assert held.event_ratio.nunique() == held.lineage_ratio.nunique() == 1
        for key, row in held.iterrows():
            assert [row.event_ratio, row.lineage_ratio] == pytest.approx(
                ratios, rel=2e-6
            )
            beta, se, df = _dense_test(families[key], ratios, estimand)
            assert row.degrees_of_freedom == df
            assert row.coefficient == pytest.approx(beta, abs=2e-6)
            assert row.standard_error == pytest.approx(se, rel=2e-6)
            statistic = (beta + 0.5) / se
            assert row.statistic == pytest.approx(statistic, rel=3e-6, abs=2e-6)
            assert row.p_value == pytest.approx(
                2 * t.cdf(-abs(statistic), df), abs=2e-6
            )
            margin = t.ppf(0.95, df) * se
            assert [row.ci_lower, row.ci_upper] == pytest.approx(
                [beta - margin, beta + margin], rel=2e-6, abs=2e-6
            )


def test_changing_a_relative_cannot_affect_its_fold(matched):
    families, folds = matched
    groups = {k: f"pair{int(k) // 2}" for k in families}
    original = crossfit_rsc(families, folds, groups=groups)
    changed = dict(families)
    changed["0"] = families["0"].assign(y=[-3, 7, 2, 10, 3, 0])
    refit = crossfit_rsc(changed, folds, groups=groups)
    ratios = ["event_ratio", "lineage_ratio"]
    assert refit.loc["0", "coefficient"] != original.loc["0", "coefficient"]
    held = original.fold == 0
    pd.testing.assert_frame_equal(
        original.loc[held, ratios], refit.loc[held, ratios], check_exact=True
    )
    peers = held & (original.index != "0")
    pd.testing.assert_frame_equal(
        original.loc[peers], refit.loc[peers], check_exact=True
    )
    assert not np.allclose(original.loc[~held, ratios], refit.loc[~held, ratios])
    with pytest.raises(ValueError, match="related"):
        crossfit_rsc(families, {**folds, "0": 1}, groups=groups)


def test_held_out_outlier_cannot_change_training_scales_or_batches(matched):
    families, folds = matched
    original = crossfit_rsc(families, folds, estimand="common")
    rows = families["0"]
    rng = np.random.default_rng(731)
    large = pd.concat(
        [
            rows.assign(
                gene_clade_id=rows.gene_clade_id + f"-{i}",
                lineage_clade_id=rows.lineage_clade_id + f"-{i}",
                y=rng.normal(size=len(rows)),
            )
            for i in range(12)
        ],
        ignore_index=True,
    )
    refit = crossfit_rsc({**families, "0": large}, folds, estimand="common")
    peers = (original.fold == folds["0"]) & (original.index != "0")
    pd.testing.assert_frame_equal(
        original.loc[peers], refit.loc[peers], check_exact=True
    )
    assert refit.loc["0", "degrees_of_freedom"] == len(large) - 1


@pytest.mark.parametrize("units", [1e-120, -1e120])
def test_units_row_order_family_scales_and_slopes(matched, units):
    families, folds = matched
    original = crossfit_rsc(families, folds)
    changed = {}
    for key, frame in reversed(families.items()):
        scale = 10.0 ** (int(key) - 16)
        changed[key] = frame.assign(
            x=units * frame.x, y=(frame.y + 7 * frame.x) * scale, q=frame.q / scale
        ).iloc[::-1]
    out = crossfit_rsc(changed, folds).loc[original.index]
    np.testing.assert_allclose(out.event_ratio, original.event_ratio, rtol=1e-6)
    np.testing.assert_allclose(
        out.lineage_ratio * units**2, original.lineage_ratio, rtol=1e-6
    )
    scales = 10.0 ** (np.arange(len(out)) - 16)
    np.testing.assert_allclose(
        out.coefficient * units / scales, original.coefficient + 7
    )
    np.testing.assert_allclose(
        out.standard_error * abs(units) / scales, original.standard_error, rtol=1e-6
    )


@pytest.mark.parametrize("units", [1e-200, 1e160, 1e200])
@pytest.mark.filterwarnings("error::RuntimeWarning")
def test_unrepresentable_raw_ratio_is_not_reported_as_zero_or_rounded(matched, units):
    families, folds = matched
    scaled = {k: r.assign(x=r.x * units) for k, r in families.items()}
    with pytest.raises(ValueError, match="Lineage ratio.*units"):
        crossfit_rsc(scaled, folds)


@pytest.mark.filterwarnings("error::RuntimeWarning")
def test_held_out_covariance_overflow_reports_family(matched):
    families, folds = matched
    target = families["0"].assign(x=lambda r: r.x * 1e200)
    with pytest.raises(ValueError, match="Held-out family '0'.*covariance.*units"):
        crossfit_rsc({**families, "0": target}, folds)


def _rows():
    return pd.DataFrame(
        dict(
            x=[1.0, 2, 3, 1, 2, 3],
            y=[1.0, -2, 1, -1, 2, -1],
            q=1.0,
            species_event_id=list("abcabc"),
            lineage_clade_id=list("LLLRRR"),
        )
    )


def test_exact_zero_boundaries_and_rank_one_pivot():
    # Residual orthogonal to both sets of random effects. Increasing either
    # variance only increases the determinant.
    families = {key: _rows() for key in "ab"}
    out = crossfit_rsc(families, dict(a=0, b=1))
    assert (out.event_ratio == 0).all() and (out.lineage_ratio == 0).all()
    assert out.event_boundary.all() and out.lineage_boundary.all()
    assert (out.degrees_of_freedom == 5).all()
    assert (out.n_training_families == 1).all()
    assert (out.estimand == "event-average").all()


def test_training_rank_can_come_from_complementary_families():
    # One family informs only the event term. In the other the event term
    # is a scale change at the origin, but the slope term is informative.
    families = {
        "e0": _rows().assign(lineage_clade_id="one"),
        "e1": _rows().assign(lineage_clade_id="one"),
        "z0": _rows().assign(species_event_id=list("abcdef")),
        "z1": _rows().assign(species_event_id=list("abcdef")),
    }
    out = crossfit_rsc(families, {k: k[-1] for k in families})
    assert out.event_boundary.all() and out.lineage_boundary.all()
    assert (out.n_training_families == 2).all()


def test_compressed_rank_near_the_scale_direction():
    # With singleton events only one unequal q separates event and scale.
    # The smaller singular value at zero is about 0.8444 * delta, with a
    # cutoff of sqrt(5 * eps). At a=1 it is approximately halved.
    def training(delta):
        rows = _rows().assign(
            species_event_id=list("abcdef"), q=[1 + delta, 1, 1, 1, 1, 1]
        )
        return _Training([_Family(rows)])

    with pytest.raises(ValueError, match="rank deficient"):
        training(3e-8)
    fit = training(5e-8)
    with pytest.raises(ValueError, match="rank deficient"):
        fit.check_rank(1.0, 0.0)


@pytest.mark.parametrize("estimand", ["event-average", "common"])
def test_single_lineage_target_retains_random_slope_and_tiny_support(matched, estimand):
    families, folds = matched
    target = families["0"].assign(x=[2.0, 0, 1e-50, 0, 0, 0], lineage_clade_id="only")
    out = crossfit_rsc({**families, "0": target}, folds, estimand=estimand)
    row = out.loc["0"]
    assert row.n_contributing_events == 2 and row.n_contributing_lineages == 1
    assert "single-contributing-lineage" in row.support_warnings
    assert row.lineage_ratio > 0
    beta, se, df = _dense_test(target, (row.event_ratio, row.lineage_ratio), estimand)
    assert row.coefficient == pytest.approx(beta)
    assert row.standard_error == pytest.approx(se)
    assert row.degrees_of_freedom == df


@pytest.mark.parametrize(
    ("bad", "error"),
    [
        (dict(q=0), "positive"),
        (dict(q=np.nan), "finite"),
        (dict(q=True), "finite"),
        (dict(q=[1e-200, 1, 1, 1, 1, 1]), "conditioned"),
        (dict(x=0), "nonzero"),
        (dict(x=np.inf), "finite"),
        (dict(y=lambda frame: frame.x * 3), "Degenerate"),
        (dict(y=0), "Degenerate"),
        (dict(response=["a", "b"] * 3), "one response"),
        (dict(coverage_policy="any"), "coverage_policy"),
        (dict(predictor_tree_id="other"), "predictor tree"),
        (dict(predictor="other"), "predictor"),
        (dict(tree_id="1"), "one family"),
        (dict(gene_clade_id="a"), "Repeated"),
        (dict(lineage_clade_id=""), "lineage"),
        (dict(species_numerator_event_id=list("abcdef")), "orientation"),
        (dict(sampling_variance=1.0), "measurement"),
        (dict(replicate_model="known-se"), "measurement"),
        (dict(predictor_sampling_covariance=0), "measurement"),
    ],
)
def test_reject_incompatible_design(matched, bad, error):
    families, folds = matched
    with pytest.raises(ValueError, match=error):
        crossfit_rsc({**families, "0": families["0"].assign(**bad)}, folds)


def test_missing_q_too_few_rows_sidecars_and_aliases():
    rows = _rows()
    folds = dict(a="A", b="B")
    with pytest.raises(ValueError, match="variances q"):
        crossfit_rsc(dict(a=rows, b=rows.drop(columns="q")), folds)
    with pytest.raises(ValueError, match="three rows"):
        crossfit_rsc(dict(a=rows.iloc[:2], b=rows), folds)
    with pytest.raises(ValueError, match="only once"):
        crossfit_rsc(dict(a=rows, b=rows), folds)
    other = rows.copy()
    other.attrs["response_sampling_covariance"] = np.eye(len(rows))
    with pytest.raises(ValueError, match="measurement"):
        crossfit_rsc(dict(a=rows, b=other), folds)


@pytest.mark.parametrize(
    "bad",
    [
        dict(folds=dict(a=0)),
        dict(folds=dict(a=0, b=0)),
        dict(folds=dict(a=0, b=True)),
        dict(folds=dict(a=" ", b=0)),
        dict(folds=dict(a=0, b=1, extra=2)),
        dict(groups=dict(b="A")),
        dict(estimand="weighted"),
        dict(null=False),
        dict(confidence_level=1),
    ],
)
def test_invalid_arguments(bad):
    args = dict(families=dict(a=_rows(), b=_rows()), folds=dict(a=0, b=1))
    with pytest.raises(ValueError):
        crossfit_rsc(**{**args, **bad})


@pytest.mark.parametrize(
    "updates",
    [
        dict(lineage_clade_id="only"),
        dict(x=[1, 2, 3, 0, 0, 0]),
        dict(species_event_id=list("abcdef")),  # Event and baseline coincide.
        dict(x=1, species_event_id=list("LLLRRR")),  # Event and slope coincide.
    ],
)
def test_rank_checked_outside_each_fold(updates):
    families = dict(a=_rows(), b=_rows().assign(**updates))
    with pytest.raises(ValueError, match="outside fold 0.*Unidentifiable"):
        crossfit_rsc(families, dict(a=0, b=1))


def test_unbounded_ratio_and_optimizer_failure(monkeypatch):
    families = dict(a=_rows(), b=_rows().assign(y=[1, 0, 0, 1, 0, 0]))
    folds = dict(a=0, b=1)
    with pytest.raises(ValueError, match="Unbounded"):
        crossfit_rsc(families, folds)
    monkeypatch.setattr(
        optimize,
        "minimize",
        lambda *a, **kw: SimpleNamespace(success=False, message="failed"),
    )
    with pytest.raises(ValueError, match="optimization failed"):
        crossfit_rsc(families, folds)


@pytest.mark.parametrize("estimand", ["common", "event-average"])
def test_small_gaussian_panel_calibration_and_power(estimand):
    rng = np.random.default_rng(1841)
    families = {}
    for i in range(120):
        x = rng.normal(size=24)
        q = rng.uniform(0.5, 2, size=len(x))
        e = np.arange(len(x)) % 8
        lineage = np.arange(len(x)) // 6
        noise = (
            rng.normal(size=len(x)) * np.sqrt(q / np.median(q))
            + rng.normal(size=8)[e]
            + 0.7 * x * rng.normal(size=4)[lineage]
        )
        families[str(i)] = pd.DataFrame(
            dict(
                x=x,
                y=noise,
                q=q,
                species_event_id=e.astype(str),
                lineage_clade_id=lineage.astype(str),
            )
        )
    folds = {key: int(key) % 4 for key in families}
    out = crossfit_rsc(families, folds, estimand=estimand)
    assert not out.few_training_families.any()
    assert out.event_ratio.between(0.5, 1.6).all()
    assert out.lineage_ratio.between(0.2, 0.9).all()
    assert 1 <= (out.p_value < 0.05).sum() <= 15
    shifted = {k: r.assign(y=r.y + 1.5 * r.x) for k, r in families.items()}
    signal = crossfit_rsc(shifted, folds, estimand=estimand)
    assert (signal.p_value < 0.05).mean() > 0.75
    np.testing.assert_allclose(signal.coefficient, out.coefficient + 1.5, atol=1e-6)

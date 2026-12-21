"""Compare shared binomial tests with separate fits and direct curvature."""

import numpy as np
import pytest
from ete4 import Tree
from scipy.stats import chi2

from nwkit.binary_laplace import binary_state
from nwkit.binary_scan import BinaryScan
from nwkit.evolution import evolutionary_covariance_factory
from nwkit.phylogenetic_glmm import fit_phylogenetic_glmm


def panel():
    names = [f"sp{i}" for i in range(40)]
    groups = [
        "(" + ",".join(f"{t}:0.2" for t in names[i : i + 5]) + "):1"
        for i in range(0, 40, 5)
    ]
    topology = (
        "((" + ",".join(groups[:4]) + "):0.02,(" + ",".join(groups[4:]) + "):0.02);"
    )
    tree = Tree(topology, parser=1)
    rng = np.random.default_rng(59)
    x = rng.normal(size=40)
    p = 1 / (1 + np.exp(-(0.6 * x + np.repeat(rng.normal(size=8), 5))))
    y = rng.binomial(1, p)
    return tree, names, y, x


def test_batch_matches_standalone_and_reuses_null():
    tree, names, y, x = panel()
    scan = BinaryScan(tree, names, y)
    null = scan.null
    wald = scan.test(x)
    full = fit_phylogenetic_glmm(
        y,
        np.column_stack([np.ones(len(x)), x]),
        evolutionary_covariance_factory(tree, names),
        family="binomial",
        reference="0",
        coefficient_penalty="none",
        inference="likelihood-ratio",
    )
    np.testing.assert_allclose(wald.fit.coefficients, full.coefficients, atol=1e-6)
    lr = scan.test(x, method="likelihood-ratio")
    assert lr.statistic == pytest.approx(full.coefficient_statistics[1], abs=1e-6)
    assert lr.p_value == pytest.approx(chi2.sf(lr.statistic, 1))
    assert scan.null is null


def test_projected_information_removes_covariate_and_log_variance():
    tree, names, y, x = panel()
    z = np.sin(np.arange(len(y)))[:, None]
    scan = BinaryScan(tree, names, y, z)
    assert scan.null.coefficient_covariance_status == "ok"
    score, h = scan.scores(np.column_stack((x, x * 2 + 3, z)))
    s = binary_state(
        scan._counts,
        scan._design @ scan.null.coefficients[:, 0],
        np.sqrt(scan.null.component_variances["phylogenetic"]) * scan._root,
    )
    g, j = s.derivatives(np.column_stack([x, scan._design]), information=True)
    assert score[0] == pytest.approx(-g[0], abs=1e-6)
    assert h[0] == pytest.approx(1 / np.linalg.inv(j)[0, 0], abs=1e-7)
    assert h[1] == pytest.approx(4 * h[0])
    assert np.isnan(h[2])
    assert scan.test(x, method="score").statistic == pytest.approx(score[0] ** 2 / h[0])


def test_bootstrap_is_paired_and_does_not_replace_failures(monkeypatch):
    tree, names, y, x = panel()
    scan = BinaryScan(tree, names, y)
    a, b = scan.bootstrap_scores(
        np.column_stack([x, 2 * x, np.ones(len(x))]), replicates=5, seed=89
    )
    assert a[1] == pytest.approx(2 * a[0])
    assert b[0] == b[1] and np.isnan(b[2])
    test = scan.test(x, method="null-bootstrap", replicates=3, seed=89)
    assert test.status == "null-bootstrap" and test.p_value in (0.25, 0.5, 0.75, 1)

    def fail(*args):
        raise RuntimeError("no refit")
        yield

    monkeypatch.setattr(scan, "_null_datasets", fail)
    with pytest.raises(RuntimeError, match="no refit"):
        scan.bootstrap_scores(x[:, None], replicates=3, seed=89)
    with pytest.raises(RuntimeError, match="dataset 1/3"):
        scan.test(x, method="null-bootstrap", replicates=3, seed=89)


def test_constant_null_draws_count_at_the_intercept_limit(monkeypatch):
    tree, names, y, x = panel()
    scan = BinaryScan(tree, names, y)
    rng = np.random.default_rng(31)

    class TwoConstants:
        def __init__(self):
            self.states = iter((0, 1))

        def standard_normal(self, n):
            return rng.standard_normal(n)

        def binomial(self, n, p):
            return np.full_like(p, next(self.states))

    monkeypatch.setattr(np.random, "default_rng", lambda seed: TwoConstants())
    result = scan.test(x, method="null-bootstrap", replicates=2)
    assert result.statistic > 0 and result.p_value == pytest.approx(1 / 3)
    _, p = scan.bootstrap_scores(x[:, None], replicates=2, seed=1)
    assert p[0] == pytest.approx(1 / 3)
    monkeypatch.setattr(scan, "_tip_score", lambda counts, fit: np.zeros_like(x))
    _, tied = scan.bootstrap_scores(x[:, None], replicates=2, seed=1)
    assert tied[0] == 1.0


def test_invalid_data_and_missing_tips_are_rejected():
    tree, names, y, x = panel()
    with pytest.raises(ValueError, match="tips"):
        BinaryScan(tree, names[:-1], y[:-1])
    with pytest.raises(ValueError, match="Response"):
        BinaryScan(tree, names, np.zeros_like(y))
    with pytest.raises(ValueError, match="Rank-deficient"):
        BinaryScan(tree, names, y).test(np.ones_like(x))

"""Large native dating fits must retain the same objectives and hard ages."""

from types import SimpleNamespace

import numpy as np
import pytest
from scipy import sparse
from scipy.optimize import approx_fprime

from nwkit import radte_sequence_fit
from nwkit.radte_large import AgeCoordinates
from nwkit.radte_model import (
    DatingOptimizationError,
    DatingProblem,
    fit_dates,
    solve_problem,
)
from nwkit.radte_sequence import SequenceLikelihood
from tests.test_radte import small_chronology
from tests.test_radte_sequence import simulated_alignment, write_alignment


@pytest.mark.parametrize("sd", [None, 0.0, 0.35])
def test_active_parent_and_shared_age_gradients(tmp_path, sd):
    bounds = tmp_path / "ages.tsv"
    bounds.write_text("node\tage_min\tage_max\nAB\t8\t12\n")
    leaves = [f"(A_{i}:0.1,B_{i}:0.12)S{i}:0.1" for i in range(4)]
    c = small_chronology(
        bounds,
        f"(({leaves[0]},{leaves[1]})P:0.1,({leaves[2]},{leaves[3]})Q:0.12)D;",
    )
    likelihood = None
    if sd is not None:
        states = np.random.default_rng(17).integers(4, size=(8, 32))
        likelihood = SequenceLikelihood(
            c,
            None,
            model="jc69",
            matrix=(1 << states).astype(np.uint32),
            gamma_categories=1,
        )
    problem = DatingProblem(c, likelihood=likelihood, rate_sd=sd, rho=0.2)
    axes = AgeCoordinates(problem, problem.bounds_and_constraint()[0])
    groups = {
        node.name: group for node, group in zip(c.nodes, c.group_by_node, strict=True)
    }
    assert groups["S0"] == groups["S3"]
    ages = c.initial.copy()
    for p, q in [(10.0, 14.0), (13.0, 11.0)]:
        ages[[groups[k] for k in ("D", "P", "Q", "S0")]] = (
            np.array([22, p, q, 9]) / c.scale
        )
        x = problem.initial_parameters(ages)
        z = axes.encode(x)
        np.testing.assert_allclose(axes.decode(z)[0], x, atol=1e-12)
        value, grad = axes.objective(z)
        assert value == pytest.approx(problem.value(x))
        numeric = approx_fprime(z, lambda t: axes.objective(t)[0], 1e-7)
        np.testing.assert_allclose(grad, numeric, atol=1e-5, rtol=1e-5)
        for edge in (axes.bounds.lb, axes.bounds.ub):
            z[: axes.count] = edge[: axes.count]
            assert problem.feasible(axes.decode(z)[0])


def large_chronology(max_age=150):
    # 511 independently dated duplications, each subtending one or more
    # copies of the same speciation. All true edge durations are one.
    nodes = [f"(A_{i}:0.1,B_{i}:0.1):0.1" for i in range(512)]
    while len(nodes) > 1:
        nodes = [
            f"({left},{right}):0.1"
            for left, right in zip(nodes[::2], nodes[1::2], strict=True)
        ]
    return small_chronology(gene_text=nodes[0] + ";", max_age=max_age)


def test_large_tree_uses_sparse_constraints_and_recovers_clock():
    c = large_chronology()
    problem = DatingProblem(c)
    assert len(problem.free) == 511
    _, constraint = problem.bounds_and_constraint()
    assert sparse.issparse(constraint.A)
    assert constraint.A.nnz <= 2 * len(c.constraint_parent)
    with pytest.raises(DatingOptimizationError) as error:
        solve_problem(problem, starts=1, maxiter=1)
    assert not error.value.attempts[0]["success"]
    x, attempts = solve_problem(problem, starts=2)
    assert all(a["solver"] == "L-BFGS-B" for a in attempts)
    assert problem.feasible(x)
    np.testing.assert_allclose(
        c.durations(problem.unpack_ages(x)) * c.scale, 10, atol=1e-5
    )


def test_large_unclocked_gradient_and_branch_bounds(monkeypatch):
    c = large_chronology()
    states = np.random.default_rng(37).integers(4, size=(1024, 12))
    matrix = (1 << states).astype(np.uint32)
    likelihood = SequenceLikelihood(
        c, None, model="hky", matrix=matrix, rate_mixture="free", gamma_categories=2
    )
    lengths = np.array([node.dist for node in c.edges])
    n = len(lengths) - 1

    def inspect(fun, start, *, bounds, **kwargs):
        value, gradient = fun(start)
        assert np.square(bounds[0]) == pytest.approx(np.exp([-18.0, 4.0]))
        for i in (0, n - 1, n, n + 1, n + 2):
            step = np.zeros_like(start)
            step[i] = 1e-5
            numeric = (fun(start + step)[0] - fun(start - step)[0]) / 2e-5
            assert gradient[i] == pytest.approx(numeric, rel=1e-5, abs=1e-5)
        return SimpleNamespace(success=True, fun=value, x=start, nit=0)

    monkeypatch.setattr(radte_sequence_fit, "minimize", inspect)
    result = radte_sequence_fit.fit_sequence_model(
        likelihood, lengths, fit_kappa=True, fit_free=True
    )
    assert result["starts"] == 2
    np.testing.assert_allclose(likelihood.initial_lengths, lengths)


def test_clock_search_does_not_saturate_at_root_ceiling():
    c = large_chronology(max_age=200)
    noise = np.random.default_rng(347).normal(0, 0.08, len(c.edges))
    for edge, jitter in zip(c.edges, noise, strict=True):
        edge.dist = 0.07 * np.exp(jitter)
    problem = DatingProblem(c)
    x, _ = solve_problem(problem, starts=1)
    # The known generating clock is a feasible candidate. A saturated
    # root logit can falsely converge near 20 with a worse objective.
    assert problem.value(x) <= 0.5 * len(noise) * np.var(noise)
    assert problem.unpack_ages(x)[c.group_by_node[0]] < 11


def test_large_native_sequence_fit_in_original_units(tmp_path):
    c = large_chronology()
    alignment = write_alignment(tmp_path, simulated_alignment(c, sites=80))
    likelihood = SequenceLikelihood(c, alignment, model="jc69", gamma_categories=1)
    lengths = np.array([edge.dist for edge in c.edges])
    prefit = radte_sequence_fit.fit_sequence_model(likelihood, lengths)
    assert prefit["objective"] <= likelihood.negative_log_likelihood(lengths)
    fit, problem = fit_dates(c, likelihood=likelihood, starts=1)
    assert all(a["solver"] == "L-BFGS-B" for a in fit.attempts)
    assert problem.feasible(fit.parameters)
    assert fit.objective == pytest.approx(problem.value(fit.parameters))
    np.testing.assert_allclose(
        problem.posterior_rates(fit.parameters) / c.scale, fit.rates
    )

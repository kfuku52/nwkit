"""Check RADTE profile acceleration against fresh constrained optimizations."""

from dataclasses import replace

import numpy as np
import pytest
from scipy.optimize import approx_fprime
from scipy.stats import chi2

from nwkit import radte_model
from nwkit import radte_uncertainty as uncertainty
from nwkit.radte_large import ProfileCoordinates
from nwkit.radte_model import (
    DatingOptimizationError,
    DatingProblem,
    fit_dates,
    solve_problem,
)
from nwkit.radte_sequence import SequenceLikelihood
from tests.test_radte import small_chronology
from tests.test_radte_sequence import simulated_alignment, write_alignment


def paired_chronology():
    return small_chronology(
        gene_text="((A_1:0.05,A_2:0.06)P:0.05,(B_1:0.04,B_2:0.03)Q:0.07)S;"
    )


@pytest.mark.parametrize("sd", [0.1, 0.9, 3.8])
def test_profile_coordinates_preserve_objective_gradient_and_bounds(tmp_path, sd):
    c = paired_chronology()
    fasta = write_alignment(tmp_path, simulated_alignment(c, sites=128))
    model = SequenceLikelihood(c, fasta, model="jc69", gamma_categories=1)
    problem = DatingProblem(c, likelihood=model, rate_sd=sd)
    bounds = problem.bounds_and_constraint()[0]
    x = problem.initial_parameters()
    axes = ProfileCoordinates(problem, bounds, x)
    n = len(problem.free)
    # Move both ages, the mean, and all deviations away from the reference.
    x[:n] = axes.lower + (axes.upper - axes.lower) * np.array([0.13, 0.92])
    x[n] += 0.4
    x[n + 1 :] += np.linspace(-0.3, 0.5, len(c.edges))
    z = axes.encode(x)
    np.testing.assert_allclose(axes.decode(z)[0], x, atol=1e-12)
    value, gradient = axes.objective(z)
    assert value == pytest.approx(problem.value(x))
    numeric = approx_fprime(z, lambda t: axes.objective(t)[0], 1e-7)
    np.testing.assert_allclose(gradient, numeric, atol=1e-5, rtol=1e-5)
    for age_limit, rate_limit in [(axes.lower, bounds.ub), (axes.upper, bounds.lb)]:
        x[:n] = age_limit
        x[n + 1 :] = rate_limit[n + 1 :]
        z = axes.encode(x)
        assert np.all((axes.bounds.lb <= z) & (z <= axes.bounds.ub))
        decoded = axes.decode(z)[0]
        np.testing.assert_allclose(decoded, x, atol=1e-12)
        np.testing.assert_array_equal(decoded[n + 1 :], x[n + 1 :])


def fixed_problem(problem, fit, group, age):
    c = problem.chronology
    lower, upper, initial = c.lower.copy(), c.upper.copy(), fit.ages.copy()
    lower[group] = upper[group] = initial[group] = age
    return DatingProblem(
        replace(c, lower=lower, upper=upper, initial=initial),
        rate_sd=problem.rate_sd,
        likelihood=problem.likelihood,
    )


@pytest.mark.parametrize("sequence", [False, True])
def test_profile_interior_bound_is_attainable(sequence, tmp_path):
    c = paired_chronology()
    likelihood = None
    if sequence:
        fasta = write_alignment(tmp_path, simulated_alignment(c, sites=1000))
        likelihood = SequenceLikelihood(c, fasta, model="jc69", gamma_categories=1)
    fit, problem = fit_dates(c, likelihood=likelihood, rate_sd=0.3)
    check = uncertainty._InteriorCheck(
        problem, fit, problem.value(fit.parameters), chi2.ppf(0.95, 1)
    )
    assert check.active
    assert uncertainty._isolated_ages(c)[problem.free].all()
    for i, group in enumerate(problem.free):
        for age in [0.001, fit.ages[group] * 0.99, 0.999]:
            trial = fixed_problem(problem, fit, group, age)
            bound, _, _ = check.witness(i, age)
            x = check.restart(trial, i, age) if sequence else fit.ages[trial.free]
            assert trial.feasible(x)
            assert trial.value(x) == pytest.approx(bound, abs=1e-10)
            if check.inside(i, age):
                assert 2 * (bound - fit.objective) / (
                    1 if sequence else 0.3**2
                ) < chi2.ppf(0.95, 1)
    # A movable speciation couples both copies of its age to the root.
    bounds = tmp_path / "ages.tsv"
    bounds.write_text("node\tage_min\tage_max\nAB\t9\t11\n")
    assert not uncertainty._isolated_ages(small_chronology(bounds)).any()


def test_proposed_brackets_verified_at_requested_starts(monkeypatch):
    c = paired_chronology()
    fit, problem = fit_dates(c, rate_sd=0.15)
    original = fit.parameters.copy()
    # Exercise the large-tree search on a small independently solvable case.
    monkeypatch.setattr(uncertainty, "use_limited_memory", lambda *_: True)
    calls = []
    vertex = radte_model._age_start_vertex

    def count(problem, bounds, direction):
        calls.append(direction)
        return vertex(problem, bounds, direction)

    monkeypatch.setattr(radte_model, "_age_start_vertex", count)
    uncertainty.profile_intervals(fit, problem, starts=3)
    assert len(calls) == 2 * len(problem.free)
    assert any(row["phase"] == "profile-proposal" for row in fit.attempts)
    np.testing.assert_array_equal(fit.parameters, original)
    for group in problem.free:
        for side in (fit.interval_lower, fit.interval_upper):
            age = side[group]
            rows = [
                row
                for row in fit.attempts
                if row["phase"] == "profile"
                and row["profile_group"] == c.groups[group]
                and row["profile_age"] == age * c.scale
            ]
            assert len(rows) == 3
            trial = fixed_problem(problem, fit, group, age)
            x, _ = solve_problem(trial, starts=4, seed=819)
            ratio = 2 * (trial.value(x) - fit.objective) / 0.15**2
            assert ratio == pytest.approx(chi2.ppf(0.95, 1), abs=5e-5)


@pytest.mark.parametrize("proposal", ["failure", "wrong-root", "no-crossing"])
def test_proposal_never_substitutes_for_full_profile(proposal):
    def evaluate(age, *, cache, pilot):
        assert pilot
        if proposal == "failure":
            raise DatingOptimizationError("failed proposal", [])
        value = age - (0.2 if proposal == "wrong-root" else 1.1)
        cache[age] = (None, None, value)
        return value

    cache = {0.0: (None, None, -1.0)}
    result = uncertainty._verified_endpoint(
        0.0, 1.0, lambda x: x - 0.8, lambda x: False, evaluate, cache
    )
    assert result == pytest.approx(0.8, abs=1e-6)
    assert list(cache) == [0.0]


@pytest.mark.parametrize("limited_memory", [False, True])
def test_near_calibration_sequence_endpoint_keeps_length_preserving_basin(
    tmp_path, monkeypatch, limited_memory
):
    """A very high rate SD allows a long substitution edge in little time."""
    from pathlib import Path

    from nwkit.cli import parser
    from nwkit.radte_inputs import read_inputs

    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "tools"))
    from radte_interval_simulation import simulate

    folder = tmp_path / "simulation"
    simulate(folder, 4, 126, 26620205, 0.3, scenario="nested", model="gtr+r4")
    args = parser.parse_args(
        [
            "radte",
            "--gene-tree",
            str(folder / "gene.nwk"),
            "--species-map-tsv",
            str(folder / "mapping.tsv"),
            "--species-tree",
            str(folder / "species.nwk"),
            "--reconcile",
            "lca",
            "--out-prefix",
            str(tmp_path / "out"),
        ]
    )
    c = read_inputs(args)
    exact = SequenceLikelihood(
        c,
        folder / "alignment.fasta",
        model="gtr",
        exchangeabilities=[1, 3, 0.75, 1.25, 2, 1],
        rate_mixture="free",
        gamma_categories=4,
        free_rates=[0.15, 0.5, 1.05, 2.3],
        free_weights=[0.25] * 4,
    )
    fit, problem = fit_dates(c, likelihood=exact, rate_sd=3.8)
    with monkeypatch.context() as patch:
        if limited_memory:
            patch.setattr(uncertainty, "use_limited_memory", lambda *_: True)
            patch.setattr(radte_model, "use_limited_memory", lambda *_: True)
        uncertainty.profile_intervals(fit, problem)
    (group,) = problem.free
    age = fit.interval_lower[group]
    assert 0 < age - c.lower[group] < 0.001
    trial = fixed_problem(problem, fit, group, age)
    # Independently refit both branches of the optimization, without using
    # the search cache or the automatic profile restart.
    shift = np.log(c.durations(fit.ages) / c.durations(trial.chronology.initial))
    scores = []
    for fraction in (0, 1):
        x0 = fit.parameters[1:].copy()
        x0[1:] += fraction * shift
        x, _ = solve_problem(trial, starts=5, seed=151, initial_parameters=x0)
        scores.append(trial.value(x))
    assert 2 * (min(scores) - fit.objective) == pytest.approx(
        chi2.ppf(0.95, 1), abs=1e-4
    )


def test_parallel_native_profiles_keep_order_and_limits(tmp_path, monkeypatch):
    from nwkit import radte_pruning

    monkeypatch.setattr(radte_pruning, "_available_cpus", lambda: 8)
    c = paired_chronology()
    fasta = write_alignment(tmp_path, simulated_alignment(c, sites=1000))
    model = SequenceLikelihood(c, fasta, model="jc69", gamma_categories=2)
    fit, problem = fit_dates(c, likelihood=model, rate_sd=0.3)
    direct = replace(fit, attempts=[], diagnostics=[])
    uncertainty.profile_intervals(direct, problem, starts=2)
    monkeypatch.setattr(uncertainty, "use_limited_memory", lambda *_: True)
    monkeypatch.setattr(radte_model, "use_limited_memory", lambda *_: True)
    reference = replace(fit, attempts=[], diagnostics=[])
    uncertainty.profile_intervals(reference, problem, starts=2)
    for side in ("interval_lower", "interval_upper"):
        np.testing.assert_allclose(
            getattr(reference, side), getattr(direct, side), atol=1e-6, rtol=0
        )
    model.sequence_threads = 4
    isolated = uncertainty._isolated_ages(c)
    assert uncertainty._profile_teams(problem, fit, isolated) == 2
    assert uncertainty._profile_teams(problem, fit, np.zeros_like(isolated)) == 1
    original = uncertainty.solve_problem
    calls = []

    def solve(profile, **kw):
        calls.append(profile.likelihood.sequence_threads)
        assert profile.likelihood.blocks is model.blocks
        assert isinstance(kw["profile_geometry"].coordinates, ProfileCoordinates)
        return original(profile, **kw)

    monkeypatch.setattr(uncertainty, "solve_problem", solve)
    actual = replace(fit, attempts=[], diagnostics=[])
    uncertainty.profile_intervals(actual, problem, starts=2)
    assert set(calls) == {2}
    assert model.sequence_threads == 4
    assert actual.attempts == reference.attempts
    assert actual.diagnostics == reference.diagnostics
    assert actual.interval_status == reference.interval_status
    monkeypatch.setattr(uncertainty, "_PROFILE_WORKSPACE_BYTES", 1)
    assert uncertainty._profile_teams(problem, fit, isolated) == 1
    np.testing.assert_array_equal(actual.interval_lower, reference.interval_lower)
    np.testing.assert_array_equal(actual.interval_upper, reference.interval_upper)


def test_parallel_profile_failure_keeps_only_ordered_diagnostics(tmp_path, monkeypatch):
    from nwkit import radte_pruning

    monkeypatch.setattr(radte_pruning, "_available_cpus", lambda: 2)
    c = paired_chronology()
    fasta = write_alignment(tmp_path, simulated_alignment(c, sites=1000))
    model = SequenceLikelihood(c, fasta, model="jc69", gamma_categories=1)
    fit, problem = fit_dates(c, likelihood=model, rate_sd=0.3)
    model.sequence_threads = 2
    original = list(fit.attempts)

    def search(index, problem, part):
        part.attempts.append({"index": index})
        part.diagnostics.append(f"group-{index}")
        if index == 0:
            raise ValueError("invalid profile")
        return False

    with pytest.raises(ValueError, match="invalid profile"):
        uncertainty._profile_searches(fit, problem, search, 2)
    assert fit.attempts == [*original, {"index": 0}]
    assert fit.diagnostics[-1:] == ["group-0"]
    assert fit.interval_lower is fit.interval_upper is None


@pytest.mark.parametrize(
    ("threads", "teams"), [(1, 1), (4, 2), (6, 3), (8, 4), (12, 6)]
)
def test_profile_teams_balance_categories_and_optimizers(monkeypatch, threads, teams):
    from types import SimpleNamespace

    from nwkit import radte_pruning

    monkeypatch.setattr(radte_pruning, "_available_cpus", lambda: 12)
    monkeypatch.setattr(uncertainty, "use_limited_memory", lambda *_: True)
    c = paired_chronology()
    model = SequenceLikelihood(
        c,
        None,
        model="jc69",
        matrix=np.ones((4, 10), dtype=np.uint64),
        gamma_categories=4,
        sequence_threads=threads,
    )
    problem = DatingProblem(c, likelihood=model, rate_sd=0.3)
    # Schedule a larger set of independent targets on this small workspace.
    problem.free = np.arange(8)
    fit = SimpleNamespace(parameters=np.zeros(258))
    isolated = np.ones(8, dtype=bool)
    assert uncertainty._profile_teams(problem, fit, isolated) == teams
    if threads == 12:
        # With room for only four simultaneous searches, three teams of
        # four avoid the second pass needed by four teams of three.
        block = model.blocks[0][1]
        work = radte_pruning.workspace_bytes(
            4, block.classes, block.live_rows, derivatives=True
        )
        cost = 4 * (2 * len(model.edges) * 16 * 8 + work)
        monkeypatch.setattr(uncertainty, "_PROFILE_WORKSPACE_BYTES", 4 * cost)
        assert uncertainty._profile_teams(problem, fit, isolated) == 3
    monkeypatch.setattr(uncertainty, "_PROFILE_WORKSPACE_BYTES", 1)
    assert uncertainty._profile_teams(problem, fit, isolated) == 1

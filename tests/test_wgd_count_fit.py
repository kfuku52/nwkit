from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest

from nwkit.wgd_count_fit import calibrate_scan, fit_counts, scan_counts
from nwkit.wgd_count_model import CountLikelihood, CountTree, MultiplicationEvent


def model(counts):
    tree = CountTree(
        (-1, 0, 1, 1, 0),
        (0.0, 0.5, 0.5, 0.5, 1.0),
        (2, 3, 4),
        ("A", "B", "C"),
        (0, 1, 2, 3, 4),
        ("ABC", "AB", "A", "B", "C"),
    )
    return CountLikelihood(tree, np.asarray(counts))


def test_coordinated_multiplication_beats_stochastic_branch_burst():
    result = scan_counts(
        model(np.tile([2, 2, 1], (40, 1))), nodes=(1,), fractions=(0.5,), max_states=64
    )
    candidate = result.candidates[0]
    assert candidate.event_fit.event.retention > 0.99
    assert candidate.event_fit.root_mean == pytest.approx(1, abs=1e-4)
    assert candidate.improvement > 100
    assert candidate.burst_aic_difference > 50
    assert candidate.p_value is None
    assert result.calibration == "not-run"
    assert candidate.event_fit.state_error < 1e-7
    assert candidate.burst_fit.log_likelihood >= result.background.log_likelihood - 1e-7


def test_known_rate_wgd_simulation_is_located_without_input_event():
    template = model(np.ones((120, 3)))
    counts = template.simulate(
        [[0.08, 0.1]], 1, np.random.default_rng(150), MultiplicationEvent(1, 0.9)
    )
    result = scan_counts(model(counts), fractions=(0.5,), max_states=64)
    assert result.candidates[0].node == 1
    assert result.candidates[0].event_fit.event.retention > 0.6
    assert result.candidates[0].improvement > 20


def test_background_fit_time_units_and_truncation_diagnostic():
    import json

    from nwkit.wgd_count import _fit_json

    counts = np.array([[1, 1, 1], [1, 2, 1], [1, 1, 0], [2, 2, 2]] * 8)
    original = model(counts)
    fit = fit_counts(original, max_states=64)
    tree = original.tree
    scaled_tree = CountTree(
        tree.parents,
        tuple(t * 1000 for t in tree.lengths),
        tree.tip_nodes,
        tree.tip_names,
        tree.branch_ids,
        tree.clade_ids,
    )
    scaled = fit_counts(CountLikelihood(scaled_tree, counts), max_states=64)
    assert scaled.log_likelihood == pytest.approx(fit.log_likelihood, abs=1e-7)
    np.testing.assert_allclose(scaled.rates * 1000, fit.rates, rtol=1e-5)
    assert fit.converged
    assert fit.state_error < 1e-7
    assert type(fit.boundary) is bool
    assert (
        json.loads(json.dumps(_fit_json(fit)))["nuisance_bound_reached"] == fit.boundary
    )


def test_parallel_background_starts_match_serial_fit():
    from nwkit.wgd_count import _fit_json

    data = model([[1, 1, 1], [1, 2, 1], [1, 1, 0], [2, 2, 2]] * 8)
    serial = fit_counts(data, max_states=64)
    with ThreadPoolExecutor(max_workers=2) as executor:
        parallel = fit_counts(data, max_states=64, _executor=executor)
    assert _fit_json(parallel) == _fit_json(serial)


def test_calibration_uses_maximum_and_repeats_null_fit(monkeypatch):
    # Algebraic calibration check; optimization/recovery has separate real tests.
    from dataclasses import replace

    import nwkit.wgd_count_fit as fitting

    data = model(np.tile([2, 2, 1], (10, 1)))
    observed = scan_counts(data, nodes=(1, 2), fractions=(0.5,), max_states=64)
    observed = replace(
        observed,
        candidates=tuple(
            replace(c, improvement=float(i + 1))
            for i, c in enumerate(observed.candidates)
        ),
    )
    calls = []

    def fake_scan(simulated, **kwargs):
        calls.append((simulated.counts.copy(), kwargs))
        return replace(
            observed,
            candidates=(
                replace(observed.candidates[0], improvement=0.5),
                replace(observed.candidates[1], improvement=1.5),
            ),
        )

    monkeypatch.setattr(fitting, "scan_counts", fake_scan)
    result = calibrate_scan(data, observed, 9, 123, fractions=(0.5,), max_states=64)
    assert len(calls) == 9
    assert all(call[1]["compare_bursts"] is False for call in calls)
    assert all(call[1]["nodes"] == (1, 2) for call in calls)
    assert result.bootstrap_statistics == (1.5,) * 9
    assert result.candidates[0].p_value == 1
    assert result.candidates[1].p_value == 0.1
    assert result.calibration == "plugin-parametric-bootstrap-search-maximum"


def test_parallel_bootstrap_preserves_simulation_stream_and_order():
    data = model(np.tile([2, 2, 1], (10, 1)))
    observed = scan_counts(data, nodes=(1,), fractions=(0.5,), max_states=64)
    progress = []
    serial = calibrate_scan(data, observed, 3, 919, max_states=64)
    parallel = calibrate_scan(
        data,
        observed,
        3,
        919,
        max_states=64,
        workers=2,
        progress=lambda done, total: progress.append((done, total)),
    )
    assert progress == [(1, 3), (2, 3), (3, 3)]
    assert parallel.bootstrap_statistics == serial.bootstrap_statistics
    assert [c.p_value for c in parallel.candidates] == [
        c.p_value for c in serial.candidates
    ]


def test_bootstrap_restarts_only_unfinished_position_fits(tmp_path, monkeypatch):
    from nwkit import wgd_count_fit as fitting
    from nwkit.wgd_count_checkpoint import open_checkpoint

    data = model(np.tile([2, 2, 1], (10, 1)))
    observed = scan_counts(data, nodes=(1,), fractions=(0.25, 0.75), max_states=64)
    expected = calibrate_scan(data, observed, 1, 919, max_states=64)
    identity = {"settings": {"bootstrap": 1, "seed": 919}}
    path = tmp_path / "bootstrap.json"
    fit = fitting._fit_scan_component
    attempted = []
    interrupt = True

    def component(model, node, index, *args):
        attempted.append(index)
        if interrupt and index == 0:
            raise fitting.CountConvergenceError("interrupted position")
        return fit(model, node, index, *args)

    monkeypatch.setattr(fitting, "_fit_scan_component", component)
    with open_checkpoint(path, identity, 1) as checkpoint:
        with pytest.raises(fitting.CountConvergenceError, match="interrupted position"):
            calibrate_scan(data, observed, 1, 919, max_states=64, checkpoint=checkpoint)
        assert checkpoint.statistics == [None]
        assert checkpoint.partial(0)[0] is not None
        assert checkpoint.partial(0)[1][1].keys() == {1}
    assert attempted == [0, 1]
    attempted.clear()
    interrupt = False
    with open_checkpoint(path, identity, 1) as checkpoint:
        result = calibrate_scan(
            data, observed, 1, 919, max_states=64, checkpoint=checkpoint
        )
    assert attempted == [0]
    assert result.bootstrap_statistics == expected.bootstrap_statistics
    assert not path.with_name(path.name + ".partial.sqlite3").exists()


@pytest.mark.parametrize("nodes,workers", [((3, 1, 2), 2), ((1,), 4)])
def test_parallel_scan_matches_serial_fit_results(nodes, workers):
    from nwkit.wgd_count import _fit_json

    data = model(np.tile([[2, 2, 1], [1, 1, 1], [2, np.nan, 1]], (12, 1)))
    options = dict(nodes=nodes, fractions=(0.25, 0.75), max_states=64)
    serial = scan_counts(data, **options)
    saved = []
    parallel = scan_counts(data, workers=workers, on_candidate=saved.append, **options)
    assert sorted(candidate.node for candidate in saved) == sorted(nodes)
    assert _fit_json(parallel.background) == _fit_json(serial.background)
    assert parallel.fractions == serial.fractions
    for first, second in zip(serial.candidates, parallel.candidates, strict=True):
        assert (second.node, second.improvement, second.burst_aic_difference) == (
            first.node,
            first.improvement,
            first.burst_aic_difference,
        )
        assert _fit_json(first.event_fit) == _fit_json(second.event_fit)
        assert _fit_json(first.burst_fit) == _fit_json(second.burst_fit)


def test_bootstrap_refills_while_earlier_draw_is_pending(monkeypatch):
    from concurrent.futures import Future

    import nwkit.wgd_count_fit as fitting

    submitted = []

    class Pool:
        def __init__(self, **_):
            pass

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def submit(self, fn, i):
            assert fn is fitting._bootstrap_scan_statistic
            future = Future()
            submitted.append(future)
            if i > 0:
                future.set_result(i + 0.25)
            if i == 3:
                submitted[0].set_result(0.25)
            return future

    draws = iter(range(4))
    progress = []
    monkeypatch.setattr(fitting, "ProcessPoolExecutor", Pool)
    assert fitting._parallel_bootstrap(
        lambda: (next(draws),), 4, 2, lambda n, _: progress.append(n)
    ) == [0.25, 1.25, 2.25, 3.25]
    assert progress == [1, 2, 3, 4]


def test_parallel_bootstrap_only_refits_missing_checkpoints(monkeypatch):
    from concurrent.futures import Future

    import nwkit.wgd_count_fit as fitting

    submitted, simulated, saved = [], [], []

    class Pool:
        def __init__(self, **_):
            pass

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def submit(self, fn, i):
            assert fn is fitting._bootstrap_scan_statistic
            submitted.append(i)
            future = Future()
            future.set_result(i + 0.5)
            return future

    def draw():
        i = len(simulated)
        simulated.append(i)
        return (i,)

    monkeypatch.setattr(fitting, "ProcessPoolExecutor", Pool)
    assert fitting._parallel_bootstrap(
        draw,
        6,
        2,
        None,
        statistics=[None, 1.5, 2.5, None, 4.5, 5.5],
        save=lambda x: saved.append(x.copy()),
    ) == [0.5, 1.5, 2.5, 3.5, 4.5, 5.5]
    assert submitted == [0, 3]
    assert simulated == [0, 1, 2, 3]
    assert [sum(v is not None for v in x) for x in saved] == [5, 6]


def test_invalid_scan_and_bound_fail_instead_of_returning_unverified_fit():
    data = model([[1, 1, 1]])
    with pytest.raises(ValueError, match="twice"):
        fit_counts(data, max_states=8)
    with pytest.raises(ValueError, match="fractions"):
        scan_counts(data, fractions=())
    with pytest.raises(ValueError, match="Candidate"):
        scan_counts(data, nodes=(0,))
    with pytest.raises(ValueError, match="scan workers"):
        scan_counts(data, workers=0)
    with pytest.raises(ValueError, match="State tolerance"):
        fit_counts(data, state_tolerance=0)


def test_optimizer_success_without_stationarity_is_rejected(monkeypatch):
    from scipy.optimize import OptimizeResult

    import nwkit.wgd_count_fit as fitting

    def false_success(objective, start, **kwargs):
        return OptimizeResult(
            x=start,
            fun=objective(start),
            jac=np.zeros_like(start),
            success=True,
            message="False relative-function convergence",
            nit=0,
        )

    monkeypatch.setattr(fitting, "minimize", false_success)
    data = model(np.tile([2, 2, 1], (20, 1)))
    with pytest.raises(ValueError, match="did not converge.*projected gradient"):
        fit_counts(data, max_states=64)


def test_nonfinite_likelihood_is_not_replaced_by_flat_objective(monkeypatch):
    data = model([[1, 1, 1]])
    monkeypatch.setattr(data, "log_likelihood", lambda *args: -np.inf)
    with pytest.raises(ValueError, match="nonfinite likelihood"):
        fit_counts(data, max_states=64)


def test_richardson_gradient_removes_verified_stiff_root_step_bias():
    from nwkit.wgd_count_fit import _objective_gradient

    root = 0.00146
    parameters, bounds = np.array([root]), [(0.0, 1.0)]

    def objective(point):
        return -np.log(point[0]) + point[0] / root

    step = np.cbrt(np.finfo(float).eps)
    legacy = (objective(parameters + step) - objective(parameters - step)) / (2 * step)
    assert abs(legacy) > 1e-3
    assert abs(_objective_gradient(objective, parameters, bounds)[0]) < 1e-5
    assert (
        abs(_objective_gradient(objective, parameters, bounds, step_factor=2.0)[0])
        < 1e-5
    )


def test_gradient_subtracts_per_family_values_before_summing():
    from nwkit.wgd_count_fit import _objective_gradient

    root = 0.00146
    parameters, bounds = np.array([root + 1e-6]), [(0.0, 1.0)]

    def family_objective(point):
        return np.array([1e16, -np.log(point[0]) + point[0] / root])

    expected = 1 / root - 1 / parameters[0]
    actual = _objective_gradient(family_objective, parameters, bounds)[0]
    assert actual == pytest.approx(expected, abs=1e-6)
    scalar = _objective_gradient(
        lambda p: family_objective(p).sum(), parameters, bounds
    )
    assert scalar[0] == 0.0


@pytest.mark.parametrize("point", [0.0, 1e-6, 0.4, 1 - 1e-6, 1.0])
def test_richardson_gradient_keeps_both_stencils_inside_bounds(point):
    from nwkit.wgd_count_fit import _objective_gradient

    def objective(parameters):
        x = parameters[0]
        assert 0 <= x <= 1
        return np.array([12.0, x + x**2 + x**3])

    actual = _objective_gradient(objective, np.array([point]), [(0.0, 1.0)])[0]
    assert actual == pytest.approx(1 + 2 * point + 3 * point**2, abs=1e-8)


@pytest.mark.parametrize("distance", [0.0, 1e-5, 3.9459268e-5])
@pytest.mark.parametrize("upper", [False, True])
@pytest.mark.parametrize("slope", [0.0, 2e-5])
def test_boundary_confirmation_preserves_quartic_score(distance, upper, slope):
    from nwkit.wgd_count_fit import _objective_gradient

    x = 1.0 - distance if upper else distance

    def objective(point):
        assert 0 <= point[0] <= 1
        dx = point[0] - x
        return np.array([1e14, 3 + slope * dx + 6e8 * dx**4])

    for scale in (2, 8):
        score = _objective_gradient(
            objective, np.array([x]), [(0, 1)], step_factor=scale
        )
        assert score[0] == pytest.approx(slope, abs=1e-8)


def test_stiff_root_profile_is_polished_without_relaxing_stationarity(monkeypatch):
    from scipy.optimize import OptimizeResult, minimize

    import nwkit.wgd_count_fit as fitting

    data = model(np.ones((500, 3)))
    optimum = 0.00146
    target = np.array([-0.5, -0.7, optimum + 2e-9])
    phases = []

    def family_likelihood(
        rates, root_mean, max_count, event=None, *, _split_zero_event=False
    ):
        parameters = np.log(np.asarray(rates).ravel() * 0.5)
        root_parameter = np.log(root_mean)
        values = np.full(500, -3.0)
        values[0] -= (
            np.sum((parameters - target[:2]) ** 2)
            - np.log(root_parameter)
            + root_parameter / optimum
        )
        return values

    def stalled_initial(objective, start, **kwargs):
        phases.append(kwargs["options"]["maxiter"])
        if kwargs["jac"] == "3-point":
            return OptimizeResult(
                x=target.copy(),
                fun=objective(target),
                success=True,
                nit=3,
                message="RELATIVE REDUCTION OF F <= FACTR*EPSMCH",
            )
        return minimize(objective, start, **kwargs)

    monkeypatch.setattr(data, "family_log_likelihoods", family_likelihood)
    monkeypatch.setattr(fitting, "minimize", stalled_initial)
    fit = fit_counts(data, max_states=32, max_iterations=40)
    root_parameter = np.log(fit.root_mean)
    assert abs(1 / optimum - 1 / root_parameter) <= 1e-5
    assert fit.converged and fit.state_error == 0.0
    assert phases == [40, 40, 37, 37]


def test_newton_corrects_stalled_fit_on_free_face(monkeypatch):
    from scipy.optimize import OptimizeResult

    import nwkit.wgd_count_fit as fitting

    data = model(np.ones((2, 3)))
    center = np.array([-0.5, -0.7])
    stalled = np.array([-0.5 + 2e-8, -0.7, 0.0])
    curvature = np.array([[2000.0, 300.0], [300.0, 1000.0]])

    def families(rates, root_mean, max_count, event=None, **kwargs):
        dx = np.log(rates.ravel() * 0.5) - center
        return -np.array(
            [260000.0, 3.0 + 0.5 * dx @ curvature @ dx + 100.0 * np.log(root_mean)]
        )

    def stop(objective, start, **kwargs):
        assert kwargs["jac"] == "3-point"
        return OptimizeResult(
            x=stalled.copy(),
            fun=objective(stalled),
            success=True,
            nit=4,
            message="stagnation",
        )

    monkeypatch.setattr(data, "family_log_likelihoods", families)
    monkeypatch.setattr(fitting, "minimize", stop)
    result = fit_counts(data, max_states=32)
    assert result.converged and result.state_error == 0 and result.root_mean == 1
    assert "Bounded Newton correction" in result.message
    np.testing.assert_allclose(
        np.log(result.rates.ravel() * 0.5), center, rtol=0, atol=2e-9
    )


def test_revalidation_rejects_nonfinite_state_error(monkeypatch):
    from nwkit.wgd_count_fit import revalidate_fit

    data = model(np.tile([2, 2, 1], (5, 1)))
    result = fit_counts(data, max_states=64)
    monkeypatch.setattr(data, "convergence", lambda *args: np.nan)
    with pytest.raises(ValueError, match="state error=nan"):
        revalidate_fit(data, result, max_states=64, state_tolerance=1e-7)


def test_newton_rejects_indefinite_face_and_inferior_start():
    from nwkit.wgd_count_fit import _local_newton

    point = np.array([1e-8])
    bounds = [(-1.0, 1.0)]

    def quadratic(p):
        return np.array([3.0, 1000.0 * p[0] ** 2])

    gradient = 2000.0 * point
    assert (
        _local_newton(lambda p: -quadratic(p), point, -gradient, bounds, -3.0) is None
    )
    assert _local_newton(quadratic, point, gradient, bounds, 2.0) is None


def test_bootstrap_inherits_exact_observed_search_and_rejects_changes(monkeypatch):
    import nwkit.wgd_count_fit as fitting

    data = model(np.tile([2, 2, 1], (10, 1)))
    observed = scan_counts(
        data, nodes=(1,), fractions=(0.1, 0.8), multiplicity=3, max_states=64
    )
    calls = []

    def fake_scan(simulated, **kwargs):
        calls.append(kwargs)
        return observed

    monkeypatch.setattr(fitting, "scan_counts", fake_scan)
    calibrate_scan(data, observed, 1, 91, max_states=64)
    assert calls[0]["fractions"] == (0.1, 0.8)
    assert calls[0]["multiplicity"] == 3
    assert calls[0]["nodes"] == (1,)
    for options in ({"fractions": (0.5,)}, {"multiplicity": 2}):
        with pytest.raises(ValueError, match="must match the observed search"):
            calibrate_scan(data, observed, 1, 91, **options)


def test_zero_retention_fit_refines_hidden_intermediate_count_bound(monkeypatch):
    import nwkit.wgd_count_fit as fitting

    design = CountTree(
        (-1, 0, 0), (0.0, 1.0, 1.0), (1, 2), ("A", "B"), (0, 1, 2), ("AB", "A", "B")
    )
    data = CountLikelihood(design, np.array([[1.0, 1.0]]))
    calls = []

    def fixed_reference_fit(model, max_count, **kwargs):
        calls.append(max_count)
        rates, event = np.array([[20.0, 20.0]]), MultiplicationEvent(1, 0.0)
        return fitting.CountFit(
            rates,
            1.0,
            model.log_likelihood(rates, 1.0, max_count, event),
            4,
            max_count,
            float("inf"),
            False,
            True,
            "Fixed reference parameters",
            event,
        )

    monkeypatch.setattr(fitting, "_fit_at_bound", fixed_reference_fit)
    fit = fit_counts(data, node=1, max_states=256)
    assert calls == [8, 16, 32, 64, 128]
    assert fit.max_count == 128
    assert fit.converged and fit.state_error <= 1e-7


@pytest.mark.parametrize("retention,gain", [(0.0, 2e-12), (0.1, -0.01)])
def test_scan_canonicalizes_zero_event_and_checks_split_bound(
    monkeypatch, retention, gain
):
    from dataclasses import replace

    import nwkit.wgd_count_fit as fitting

    data = model([[1, 1, 1]])
    background = fitting.CountFit(
        np.array([[0.1, 0.1]]), 1.1, -5.0, 3, 8, 0, True, False, "fit"
    )
    reported = replace(
        background,
        log_likelihood=background.log_likelihood + gain,
        num_parameters=4,
        event=MultiplicationEvent(1, retention, 0.25),
    )
    monkeypatch.setattr(fitting, "fit_counts", lambda *a, **kw: reported)
    checked = []

    def convergence(rates, mean, bound, event):
        assert event.retention == 0 and event.fraction == 0.25
        assert rates is background.rates and mean == background.root_mean
        checked.append(bound)
        return 1e-4 if bound < 16 else 1e-9

    monkeypatch.setattr(data, "convergence", convergence)
    observed = scan_counts(
        data,
        nodes=(1,),
        fractions=(0.25,),
        compare_bursts=False,
        max_states=32,
        background=background,
    )
    (candidate,) = observed.candidates
    assert checked == [8, 16]
    assert candidate.improvement == 0 and candidate.event_fit.event.retention == 0
    assert candidate.event_fit.log_likelihood == background.log_likelihood
    assert (
        candidate.event_fit.max_count == 16 and candidate.event_fit.state_error == 1e-9
    )
    with pytest.raises(ValueError, match="zero-retention event"):
        scan_counts(
            data,
            nodes=(1,),
            fractions=(0.25,),
            compare_bursts=False,
            max_states=16,
            background=background,
        )


def test_right_censored_bootstrap_and_branch_models_keep_observation_rule(monkeypatch):
    import nwkit.wgd_count_fit as fitting

    data = CountLikelihood(
        model([[1, 1, 1]]).tree,
        [[1, 1, 1], [2, 1, 1], [851, 3, 1], [1, 1, 2]] * 4,
        copy_number_cap=3,
        copy_number_cap_mode="censored",
    )
    observed = scan_counts(data, nodes=(1,), fractions=(0.5,), max_states=128)
    assert fitting._burst_model(data, 1).copy_number_cap_mode == "censored"

    def refit(simulated, **kwargs):
        assert simulated.copy_number_cap_mode == "censored"
        assert simulated.copy_number_cap == 3
        assert np.max(simulated.counts) <= 3
        return observed

    monkeypatch.setattr(fitting, "scan_counts", refit)
    assert len(calibrate_scan(data, observed, 2, 123).bootstrap_statistics) == 2

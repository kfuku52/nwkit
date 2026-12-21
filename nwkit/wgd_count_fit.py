"""Candidate scanning and plug-in, search-wide parametric bootstrap for counts."""

from concurrent.futures import FIRST_COMPLETED, Future, ProcessPoolExecutor, wait
from contextlib import ExitStack
from dataclasses import dataclass, replace
from functools import partial
from multiprocessing import get_context
from multiprocessing.managers import SyncManager
from queue import Empty
from typing import Any

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import OptimizeResult, minimize

from nwkit.wgd_count_model import CountLikelihood, MultiplicationEvent


class CountConvergenceError(ValueError):
    """A count fit exhausted its numerical convergence checks."""


@dataclass(frozen=True)
class CountFit:
    rates: np.ndarray
    root_mean: float
    log_likelihood: float
    num_parameters: int
    max_count: int
    state_error: float
    converged: bool
    boundary: bool
    message: str
    event: MultiplicationEvent | None = None
    relaxed: dict[str, Any] | None = None

    @property
    def aic(self):
        return 2 * self.num_parameters - 2 * self.log_likelihood


@dataclass(frozen=True)
class ScanCandidate:
    node: int
    event_fit: CountFit
    burst_fit: CountFit | None
    improvement: float
    burst_aic_difference: float | None
    p_value: float | None = None
    p_value_mc_se: float | None = None


@dataclass(frozen=True)
class CountScan:
    background: CountFit
    candidates: tuple[ScanCandidate, ...]
    bootstrap_statistics: tuple[float, ...] = ()
    calibration: str = "not-run"
    fractions: tuple[float, ...] = (0.25, 0.5, 0.75)
    multiplicity: int = 2


def _objective_gradient(objective, parameters, bounds, *, step_factor=1.0):
    """Fourth-order derivatives of per-family objectives inside a parameter box."""
    gradient = np.empty_like(parameters)
    value: np.ndarray | None = None
    for column, (low, high) in enumerate(bounds):
        x = parameters[column]
        step = step_factor * np.cbrt(np.finfo(float).eps) * max(1.0, abs(x))
        if low <= x - step and x + step <= high:
            estimates = []
            for increment in (step, step / 2):
                first, second = parameters.copy(), parameters.copy()
                first[column] += increment
                second[column] -= increment
                difference = np.asarray(objective(first)) - objective(second)
                estimates.append(np.sum(difference) / (2 * increment))
            gradient[column] = (4 * estimates[1] - estimates[0]) / 3
            continue

        # Retain fourth-order accuracy when the centered stencil crosses a
        # bound. Use one point behind x whenever the half-step fits. At the
        # bound itself all four neighbors must lie on the same side.
        direction = 1 if high - x >= x - low else -1
        increment = min(step / 2, max(high - x, x - low) / 4)
        if low <= x - direction * increment <= high:
            offsets, weights = (-1, 1, 2, 3), (-3, 18, -6, 1)
        else:
            offsets, weights = (1, 2, 3, 4), (48, -36, 16, -3)
        if value is None:
            value = np.asarray(objective(parameters))
        derivative = 0.0
        for offset, weight in zip(offsets, weights, strict=True):
            point = parameters.copy()
            point[column] = x + direction * offset * increment
            derivative += weight * np.sum(np.asarray(objective(point)) - value)
        gradient[column] = direction * derivative / (12 * increment)
    return gradient


def _projected_gradient_norm(parameters, gradient, bounds):
    lower, upper = np.asarray(bounds).T
    return float(
        np.max(np.abs(parameters - np.clip(parameters - gradient, lower, upper)))
    )


def _free_curvature(objective, x, reference, free, steps):
    """Differentiate family differences before summing, reusing axis evaluations."""
    offsets = np.zeros((len(free), len(x)))
    offsets[np.arange(len(free)), free] = steps
    forward = [objective(x + offset) - reference for offset in offsets]
    curvature = np.empty((len(free), len(free)))
    for j, offset in enumerate(offsets):
        backward = objective(x - offset) - reference
        curvature[j, j] = np.sum(forward[j] + backward) / steps[j] ** 2
        for k in range(j):
            pair = objective(x + offset + offsets[k]) - reference
            mixed = np.sum(pair - forward[j] - forward[k]) / (steps[j] * steps[k])
            curvature[j, k] = curvature[k, j] = mixed
    return curvature


def _local_newton(objective, x, gradient, bounds, best_value):
    """Propose one local correction on the free face of the parameter box."""
    low, high = np.asarray(bounds).T
    active = ((x == low) & (gradient > 0)) | ((x == high) & (gradient < 0))
    free = np.flatnonzero(~active)
    if not free.size:
        return None
    gap = np.minimum(x[free] - low[free], high[free] - x[free])
    steps = np.minimum(1e-4 * np.maximum(1, np.abs(x[free])), gap / 5)
    if np.any(steps <= np.spacing(np.maximum(1, np.abs(x[free])))):
        return None
    reference = objective(x)
    curvature = _free_curvature(objective, x, reference, free, steps)
    try:
        delta = cho_solve(cho_factor(curvature), -gradient[free])
    except (ValueError, np.linalg.LinAlgError):
        return None
    if not np.all(np.abs(delta) <= steps):
        return None
    point = x.copy()
    point[free] += delta
    values = objective(point)
    value = float(np.sum(values))
    roundoff = 4 * np.spacing(max(abs(best_value), 1.0))
    if value > best_value + roundoff or np.sum(values - reference) > roundoff:
        return None
    return OptimizeResult(
        x=point, fun=value, success=False, message="Bounded Newton correction", nit=1
    )


def _fit_coordinates(model, node, fraction, multiplicity):
    positive_lengths = [t for t in model.tree.lengths[1:] if t > 0]
    if not positive_lengths:
        raise ValueError("Count fitting needs at least one positive branch length.")
    time_unit = float(np.median(positive_lengths))
    groups = model.num_groups
    observed_max = float(np.nanmax(model.counts))
    root_upper = max(10.0, observed_max * 2)
    bounds = [(-16.0, np.log(20.0))] * (2 * groups) + [(0.0, np.log(root_upper))]
    if node is not None:
        bounds.append((0.0, 1.0))

    def unpack(parameters):
        rates = np.exp(parameters[: 2 * groups]).reshape(groups, 2) / time_unit
        root_mean = float(np.exp(parameters[2 * groups]))
        event = (
            None
            if node is None
            else MultiplicationEvent(
                node, float(parameters[-1]), fraction, multiplicity
            )
        )
        return rates, root_mean, event

    def pack(fit):
        if len(fit.rates) != groups:
            raise ValueError("Initial fit rate groups do not match the count model.")
        parameters = np.append(
            np.log(fit.rates.ravel() * time_unit), np.log(fit.root_mean)
        )
        if node is not None:
            parameters = np.append(
                parameters, fit.event.retention if fit.event else 0.0
            )
        return parameters

    return bounds, unpack, pack


def revalidate_fit(model, fit, *, max_states, state_tolerance):
    """Validate a fit against the current numerical model before checkpoint transfer."""
    event = fit.event
    node = event.node if event is not None else None
    bounds, unpack, pack = _fit_coordinates(
        model,
        node,
        event.fraction if event else 0.5,
        event.multiplicity if event else 2,
    )
    parameters = pack(fit)
    lower, upper = np.asarray(bounds).T
    if (
        not fit.converged
        or not np.all(np.isfinite(parameters))
        or len(parameters) != fit.num_parameters
        or np.any(parameters < lower - 1e-12)
        or np.any(parameters > upper + 1e-12)
        or fit.max_count < initial_count_bound(np.nanmax(model.counts))
        or 2 * fit.max_count > max_states
    ):
        raise ValueError(
            "Stored fit parameters do not match the count model or state constraints."
        )
    parameters = np.clip(parameters, lower, upper)

    def family_objective(point):
        rates, root_mean, event = unpack(point)
        return -model.family_log_likelihoods(rates, root_mean, fit.max_count, event)

    likelihood = model.log_likelihood(fit.rates, fit.root_mean, fit.max_count, event)
    if not np.isfinite(likelihood) or abs(likelihood - fit.log_likelihood) > 1e-8:
        raise ValueError("Stored fit log likelihood changed.")
    gradient = _objective_gradient(family_objective, parameters, bounds, step_factor=2)
    projected = _projected_gradient_norm(parameters, gradient, bounds)
    error = model.convergence(fit.rates, fit.root_mean, fit.max_count, event)
    if not (projected <= 1e-5 and error <= state_tolerance):
        raise CountConvergenceError(
            f"Stored fit did not revalidate: projected gradient={projected:.6g}; state error={error:.6g}"
        )


def _fit_at_bound(
    model,
    max_count,
    *,
    node=None,
    fraction=0.5,
    multiplicity=2,
    initial=None,
    max_iterations=200,
    executor=None,
):
    bounds, unpack, pack = _fit_coordinates(model, node, fraction, multiplicity)
    groups = model.num_groups

    def objective(parameters, worker=model):
        rates, root_mean, event = unpack(parameters)
        value = worker.log_likelihood(rates, root_mean, max_count, event)
        if not np.isfinite(value):
            raise ValueError("Count optimizer encountered a nonfinite likelihood.")
        return -value

    def family_objective(parameters):
        rates, root_mean, event = unpack(parameters)
        values = model.family_log_likelihoods(rates, root_mean, max_count, event)
        if not np.all(np.isfinite(values)):
            raise ValueError("Count optimizer encountered a nonfinite likelihood.")
        return -values

    starts = []
    for rate in (0.05, 0.5):
        parameters = np.full(2 * groups + 1, np.log(rate))
        parameters[-1] = np.log(1.1)
        if node is not None:
            parameters = np.append(parameters, 0.5)
        starts.append(parameters)
    if initial is not None:
        starts.insert(0, pack(initial))

    def search(start):
        evaluate = (
            objective
            if executor is None
            else partial(objective, worker=model._independent_transition_cache())
        )
        return minimize(
            evaluate,
            start,
            method="L-BFGS-B",
            jac="3-point",
            bounds=bounds,
            options={"maxiter": max_iterations, "ftol": 0.0, "gtol": 1e-5},
        )

    # Starts are independent. Keep their original order for ties, and
    # verify stationarity and state truncation on the main model.
    if executor is not None:
        model._observation_profiles()
    mapper = map if executor is None else executor.map
    results = list(mapper(search, starts))
    valid, messages = [], []
    closest = None

    best_value = min(result.fun for result in results)
    near_best = best_value + 4 * np.spacing(max(1.0, abs(best_value)))

    def verify(result, label="", *, confirm_stagnation=False):
        nonlocal closest
        # Validation uses twice the polishing step, an independently evaluated
        # derivative estimate rather than the optimizer's reported Jacobian.
        gradient = _objective_gradient(
            family_objective, result.x, bounds, step_factor=2.0
        )
        projected = _projected_gradient_norm(result.x, gradient, bounds)
        if closest is None or projected < closest[0]:
            closest = (projected, result.x.tolist(), gradient.tolist())
        messages.append(f"{label}{result.message}; projected gradient={projected:.6g}")
        if (
            not np.isfinite(result.fun)
            or not np.isfinite(projected)
            or projected > 1e-5
        ):
            return projected, gradient
        stationary = result.success
        if not stationary and confirm_stagnation:
            confirmation = _objective_gradient(
                family_objective, result.x, bounds, step_factor=8
            )
            confirmed_norm = _projected_gradient_norm(result.x, confirmation, bounds)
            messages[-1] += f"; confirmation projected gradient={confirmed_norm:.6g}"
            stationary = confirmed_norm <= 1e-5
        if stationary:
            result.message = messages[-1]
            valid.append(result)
        return projected, gradient

    def correct(result, checked, remaining):
        projected, gradient = checked
        # A tiny residual can survive a line search at the floating-point floor.
        # The wider trigger controls work only. Acceptance still uses 1e-5
        # independently at both derivative scales.
        if remaining > 0 and 1e-5 < projected <= 5e-4:
            correction = _local_newton(
                family_objective, result.x, gradient, bounds, best_value
            )
            if correction is not None:
                verify(correction, confirm_stagnation=True)
            return remaining - 1
        return remaining

    stalled_starts = []
    for result in sorted(results, key=lambda result: result.fun):
        checked = verify(result)
        if valid:
            break
        stalled_starts.append((result, checked))
    polish_starts = []
    if not valid or valid[0].fun > near_best:
        for result, checked in stalled_starts:
            remaining = correct(result, checked, max_iterations - int(result.nit))
            polish_starts.append((result, remaining))
            if valid and valid[-1].fun <= near_best:
                break
    if not valid:
        # Function stagnation can precede true stationarity when the initial
        # three-point Jacobian is biased. Retain that failed attempt and use
        # the remaining per-start iteration budget with higher-order gradients.
        stalled = []
        for result, remaining in polish_starts:
            if not np.isfinite(result.fun) or remaining <= 0:
                continue
            # A large absolute log-likelihood can round away genuine
            # line-search improvements near the optimum. Use the same gain
            # as the derivative check: difference per family before summing.
            reference = family_objective(result.x)

            def centered_objective(parameters, reference=reference):
                return float(np.sum(family_objective(parameters) - reference))

            polished = minimize(
                centered_objective,
                result.x,
                method="L-BFGS-B",
                jac=lambda parameters: _objective_gradient(
                    family_objective, parameters, bounds
                ),
                bounds=bounds,
                options={"maxiter": remaining, "ftol": 0.0, "gtol": 1e-6, "maxls": 40},
            )
            polished.fun = objective(polished.x)
            checked = verify(polished, "Higher-order polish: ", confirm_stagnation=True)
            remaining -= int(polished.nit)
            if not valid:
                remaining = correct(polished, checked, remaining)
            if remaining > 0:
                stalled.append((polished, remaining))
        if not valid and stalled:
            # A quasi-Newton line search can stall close to a constrained
            # optimum. Try a bounded truncated-Newton solve from the best
            # retained iterate and still require the original verification.
            polished, remaining = min(stalled, key=lambda item: item[0].fun)
            reference = family_objective(polished.x)

            def centered_with_gradient(parameters):
                return (
                    float(np.sum(family_objective(parameters) - reference)),
                    _objective_gradient(
                        family_objective, parameters, bounds, step_factor=4
                    ),
                )

            recovered = minimize(
                centered_with_gradient,
                polished.x,
                jac=True,
                method="TNC",
                bounds=bounds,
                options={
                    "maxfun": remaining,
                    "gtol": 1e-6,
                    "ftol": 0.0,
                    "xtol": 0.0,
                    "rescale": 100,
                },
            )
            recovered.fun = objective(recovered.x)
            verify(recovered, "Truncated-Newton recovery: ", confirm_stagnation=True)
    if not valid:
        raise CountConvergenceError(
            f"Count optimizer did not converge at state bound {max_count}: "
            f"{'; '.join(messages)}; closest (projected norm, parameters, gradient)={closest}"
        )
    best = min(valid, key=lambda result: result.fun)
    rates, root_mean, event = unpack(best.x)
    boundary = bool(
        any(
            min(abs(value - low), abs(value - high)) < 1e-4
            for value, (low, high) in zip(
                best.x[: 2 * groups], bounds[: 2 * groups], strict=True
            )
        )
        or abs(best.x[2 * groups] - bounds[2 * groups][1]) < 1e-4
    )
    return CountFit(
        rates,
        root_mean,
        -float(best.fun),
        len(best.x),
        max_count,
        float("inf"),
        False,
        boundary,
        str(best.message),
        event,
    )


def initial_count_bound(maximum, initial=None):
    minimum = max(8, int(maximum) + 2)
    return minimum if initial is None else max(minimum, initial.max_count)


def fit_counts(
    model: CountLikelihood,
    *,
    node: int | None = None,
    fraction: float = 0.5,
    multiplicity: int = 2,
    initial: CountFit | None = None,
    max_states: int = 256,
    state_tolerance: float = 1e-7,
    max_iterations: int = 200,
    _executor=None,
) -> CountFit:
    """Fit and independently check per-family truncation error at twice the bound."""
    if not np.isfinite(state_tolerance) or state_tolerance <= 0:
        raise ValueError("State tolerance must be finite and positive.")
    bound = initial_count_bound(np.nanmax(model.counts), initial)
    if bound * 2 > max_states:
        raise ValueError(
            f"--max-states={max_states} must allow at least twice the initial count bound "
            f"({bound}); this fit requires at least {2 * bound}."
        )
    while 2 * bound <= max_states:
        fit = _fit_at_bound(
            model,
            bound,
            node=node,
            fraction=fraction,
            multiplicity=multiplicity,
            initial=initial,
            max_iterations=max_iterations,
            executor=_executor,
        )
        error = model.convergence(fit.rates, fit.root_mean, bound, fit.event)
        if error <= state_tolerance:
            return replace(fit, state_error=error, converged=True)
        initial = fit
        bound *= 2
    raise CountConvergenceError(
        f"State truncation did not converge within --max-states={max_states}; "
        "increase the bound or inspect high-copy families and rate boundaries."
    )


def _burst_model(model, node):
    groups = list(model.branch_groups)
    groups[node] = model.num_groups
    # If the original group had one branch, compact the remaining group IDs.
    remap = {value: index for index, value in enumerate(sorted(set(groups[1:])))}
    assignments = tuple(remap.get(value, 0) for value in groups)
    return CountLikelihood(
        model.tree,
        model.counts,
        detection=model.detection,
        rate_scales=model.rate_scales,
        branch_groups=assignments,
        ascertainment=model.ascertainment,
        fixed_events=model.fixed_events,
        copy_number_cap=model.copy_number_cap,
        copy_number_cap_mode=model.copy_number_cap_mode,
    )


def _null_event_fit(model, background, node, fraction, multiplicity, options):
    event = MultiplicationEvent(node, 0, fraction, multiplicity)
    bound = background.max_count
    while 2 * bound <= options["max_states"]:
        error = model.convergence(background.rates, background.root_mean, bound, event)
        if error <= options["state_tolerance"]:
            return replace(
                background,
                event=event,
                num_parameters=background.num_parameters + 1,
                max_count=bound,
                state_error=error,
                message="Zero retention at the fitted background",
            )
        bound *= 2
    raise CountConvergenceError(
        "State truncation did not converge for the zero-retention event."
    )


def _select_event_fit(model, node, fits, multiplicity, background, options):
    fit = max(fits, key=lambda result: result.log_likelihood)
    # At q=0 the event is the fitted null, not an improvement obtained by
    # comparing independent fits or different state bounds for the same model.
    event = fit.event
    if event is None:
        raise ValueError("Count scan returned a candidate without an event.")
    if event.retention == 0 or fit.log_likelihood < background.log_likelihood:
        return _null_event_fit(
            model, background, node, event.fraction, multiplicity, options
        )
    return fit


def _fit_burst(model, node, background, options):
    burst_model = _burst_model(model, node)
    burst_rates = np.zeros((burst_model.num_groups, 2))
    for branch in range(1, len(model.tree.parents)):
        burst_rates[burst_model.branch_groups[branch]] = background.rates[
            model.branch_groups[branch]
        ]
    return fit_counts(
        burst_model, initial=replace(background, rates=burst_rates), **options
    )


def _scan_candidate_result(node, fit, burst, background):
    return ScanCandidate(
        node,
        fit,
        burst,
        max(0.0, 2 * (fit.log_likelihood - background.log_likelihood)),
        burst.aic - fit.aic,
    )


def _fit_scan_component(
    model, node, index, fractions, multiplicity, background, options
):
    try:
        if index == len(fractions):
            return _fit_burst(model, node, background, options)
        return fit_counts(
            model,
            node=node,
            fraction=fractions[index],
            multiplicity=multiplicity,
            initial=background,
            **options,
        )
    except CountConvergenceError as error:
        component = (
            "burst" if index == len(fractions) else f"fraction={fractions[index]:g}"
        )
        raise CountConvergenceError(
            f"Branch {model.tree.branch_ids[node]} {component}: {error}"
        ) from error


def _scan_candidate(
    model,
    node,
    fractions,
    multiplicity,
    background,
    compare_bursts,
    options,
    saved=None,
    on_component=None,
    failures=None,
):
    def component(index):
        if saved is not None and index in saved:
            return saved[index]
        fit = _fit_scan_component(
            model, node, index, fractions, multiplicity, background, options
        )
        if on_component is not None:
            on_component(node, index, fit)
        return fit

    fits = []
    for index in range(len(fractions) + int(compare_bursts)):
        try:
            fits.append(component(index))
        except CountConvergenceError as error:
            if failures is None:
                raise
            failures.append(str(error))
    if len(fits) != len(fractions) + int(compare_bursts):
        return None
    fit = _select_event_fit(
        model, node, fits[: len(fractions)], multiplicity, background, options
    )
    burst = fits[-1] if compare_bursts else background
    return _scan_candidate_result(node, fit, burst, background)


_scan_worker_arguments: (
    tuple[CountLikelihood, tuple[float, ...], int, CountFit, bool, dict[str, Any]]
    | None
) = None


def _init_scan_worker(
    data, fractions, multiplicity, background, compare_bursts, options
):
    global _scan_worker_arguments
    model = _model_from_data(*data)
    _scan_worker_arguments = (
        model,
        fractions,
        multiplicity,
        background,
        compare_bursts,
        options,
    )


def _scan_fit_worker(node, index):
    arguments = _scan_worker_arguments
    if arguments is None:
        raise RuntimeError("Count scan worker has no initialized model.")
    model, fractions, multiplicity, background, _, options = arguments
    return _fit_scan_component(
        model, node, index, fractions, multiplicity, background, options
    )


def _scan_finalize_worker(node, fits):
    arguments = _scan_worker_arguments
    if arguments is None:
        raise RuntimeError("Count scan worker has no initialized model.")
    model, fractions, multiplicity, background, compare_bursts, options = arguments
    fit = _select_event_fit(
        model, node, fits[: len(fractions)], multiplicity, background, options
    )
    burst = fits[-1] if compare_bursts else background
    return _scan_candidate_result(node, fit, burst, background)


def _parallel_scan(
    pool, nodes, fits_per_node, workers, partial, on_component, failures
):
    # Each branch's fits are independent. Prioritize finishing candidates so
    # their checkpoints can be written even while later branches are fitting.
    def tasks():
        for node in nodes:
            saved = partial.get(node, {})
            if len(saved) == fits_per_node:
                yield node, None
            else:
                # The dictionary changes as the submitted fits finish.
                missing = tuple(
                    index for index in range(fits_per_node) if index not in saved
                )
                yield from ((node, index) for index in missing)

    queue = tasks()
    pending: dict[Future[Any], tuple[int, int | None]] = {}

    def finalize(node):
        fits = partial.pop(node)
        ordered = tuple(fits[i] for i in range(fits_per_node))
        pending[pool.submit(_scan_finalize_worker, node, ordered)] = (node, None)

    try:
        while True:
            for _ in range(workers - len(pending)):
                task = next(queue, None)
                if task is None:
                    break
                node, index = task
                if index is None:
                    finalize(node)
                else:
                    pending[pool.submit(_scan_fit_worker, node, index)] = task
            if not pending:
                return
            finished, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in finished:
                node, index = pending.pop(future)
                try:
                    result = future.result()
                except CountConvergenceError as error:
                    if on_component is None:
                        raise
                    failures.append(str(error))
                    continue
                if index is None:
                    yield result
                    continue
                fit = result
                if on_component is not None:
                    on_component(node, index, fit)
                fits = partial.setdefault(node, {})
                fits[index] = fit
                if len(fits) == fits_per_node:
                    finalize(node)
    finally:
        for future in pending:
            future.cancel()


def _scan_nodes(model, nodes, fractions):
    if not fractions or any(not np.isfinite(f) or not 0 <= f <= 1 for f in fractions):
        raise ValueError("Event fractions need a nonempty finite grid in [0, 1].")
    if nodes is None:
        nodes = tuple(
            node
            for node, time in enumerate(model.tree.lengths[1:], 1)
            if time > 0 and node not in model._fixed_by_node
        )
    if (
        not nodes
        or len(set(nodes)) != len(nodes)
        or any(
            isinstance(node, bool)
            or not isinstance(node, int)
            or not 1 <= node < len(model.tree.parents)
            or model.tree.lengths[node] <= 0
            or node in model._fixed_by_node
            for node in nodes
        )
    ):
        raise ValueError(
            "Candidate nodes must uniquely identify positive-length non-root branches without fixed events."
        )
    return nodes


def scan_counts(
    model: CountLikelihood,
    *,
    nodes: tuple[int, ...] | None = None,
    fractions: tuple[float, ...] = (0.25, 0.5, 0.75),
    multiplicity: int = 2,
    max_states: int = 256,
    state_tolerance: float = 1e-7,
    max_iterations: int = 200,
    background: CountFit | None = None,
    compare_bursts: bool = True,
    workers: int = 1,
    completed: tuple[ScanCandidate, ...] = (),
    on_candidate=None,
    completed_components: dict[int, dict[int, CountFit]] | None = None,
    on_component=None,
) -> CountScan:
    """Scan one event at a time; multiple simultaneous events are not inferred."""
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise ValueError("Count scan workers must be a positive integer.")
    nodes = _scan_nodes(model, nodes, fractions)
    options: dict[str, Any] = dict(
        max_states=max_states,
        state_tolerance=state_tolerance,
        max_iterations=max_iterations,
    )
    background = background or fit_counts(model, **options)
    completed_nodes = {candidate.node for candidate in completed}
    if len(completed_nodes) != len(completed) or not completed_nodes <= set(nodes):
        raise ValueError("Saved WGD candidates do not match the selected branches.")
    remaining = tuple(node for node in nodes if node not in completed_nodes)
    candidates = list(completed)
    failures: list[str] = []

    def collect(results):
        for candidate in results:
            if on_candidate is not None:
                on_candidate(candidate)
            candidates.append(candidate)

    fits_per_node = len(fractions) + int(compare_bursts)
    partial = {node: fits.copy() for node, fits in (completed_components or {}).items()}
    if not partial.keys() <= set(remaining) or any(
        not fits.keys() <= set(range(fits_per_node)) for fits in partial.values()
    ):
        raise ValueError(
            "Saved WGD fit components do not match the unfinished branches."
        )
    work_items = sum(
        max(1, fits_per_node - len(partial.get(node, {}))) for node in remaining
    )
    workers = min(workers, work_items)
    if workers <= 1:
        for node in remaining:
            try:
                candidate = _scan_candidate(
                    model,
                    node,
                    fractions,
                    multiplicity,
                    background,
                    compare_bursts,
                    options,
                    partial.get(node),
                    on_component,
                    failures if on_component is not None else None,
                )
            except CountConvergenceError as error:
                if on_component is None:
                    raise
                failures.append(str(error))
            else:
                if candidate is None:
                    continue
                collect((candidate,))
    else:
        data = (
            model.tree,
            model.counts,
            model.detection,
            model.rate_scales,
            model.branch_groups,
            model.ascertainment,
            model.fixed_events,
            model.copy_number_cap,
            model.copy_number_cap_mode,
        )
        with ProcessPoolExecutor(
            max_workers=workers,
            mp_context=get_context("spawn"),
            initializer=_init_scan_worker,
            initargs=(
                data,
                fractions,
                multiplicity,
                background,
                compare_bursts,
                options,
            ),
        ) as pool:
            collect(
                _parallel_scan(
                    pool,
                    remaining,
                    fits_per_node,
                    workers,
                    partial,
                    on_component,
                    failures,
                )
            )
    if failures:
        raise CountConvergenceError(
            f"WGD scan has {len(failures)} unfinished fits:\n"
            + "\n".join(sorted(failures))
        )
    candidates.sort(
        key=lambda candidate: (
            -candidate.improvement,
            model.tree.clade_ids[candidate.node],
        )
    )
    return CountScan(
        background,
        tuple(candidates),
        fractions=tuple(fractions),
        multiplicity=multiplicity,
    )


def _model_from_data(
    tree,
    counts,
    detection,
    rate_scales,
    groups,
    ascertainment,
    fixed_events=(),
    copy_number_cap=0,
    copy_number_cap_mode="clip",
):
    return CountLikelihood(
        tree,
        counts,
        detection=detection,
        rate_scales=rate_scales,
        branch_groups=groups,
        ascertainment=ascertainment,
        fixed_events=fixed_events,
        copy_number_cap=copy_number_cap,
        copy_number_cap_mode=copy_number_cap_mode,
    )


def _bootstrap_scan_statistic(
    tree,
    counts,
    detection,
    rate_scales,
    groups,
    ascertainment,
    options,
    fixed_events=(),
    copy_number_cap=0,
    copy_number_cap_mode="clip",
    *,
    saved=None,
):
    simulated = _model_from_data(
        tree,
        counts,
        detection,
        rate_scales,
        groups,
        ascertainment,
        fixed_events,
        copy_number_cap,
        copy_number_cap_mode,
    )
    if saved is None:
        result = scan_counts(simulated, **options)
    else:
        background, components, record = saved
        if background is None:
            background = fit_counts(
                simulated,
                **{
                    key: options[key]
                    for key in ("max_states", "state_tolerance", "max_iterations")
                },
            )
            record(-1, -1, background)
        result = scan_counts(
            simulated,
            background=background,
            completed_components=components,
            on_component=record,
            **options,
        )
    return max(candidate.improvement for candidate in result.candidates)


_bootstrap_updates: Any = None


def _init_bootstrap_worker(updates):
    global _bootstrap_updates
    _bootstrap_updates = updates


def _bootstrap_resume_draw(draw, saved, args):
    def record(node, index, fit):
        _bootstrap_updates.put((draw, node, index, fit))

    return _bootstrap_scan_statistic(*args, saved=(*saved, record))


def _parallel_bootstrap(
    draw_args, draws, workers, progress, *, statistics=None, save=None, checkpoint=None
):
    # Simulate in draw order, but refill each completed worker immediately.
    # The output order is independent of which fit is the slowest.
    statistics = [None] * draws if statistics is None else statistics
    done = sum(value is not None for value in statistics)
    last_missing = max(
        (i for i, value in enumerate(statistics) if value is None), default=-1
    )
    remaining = ((i, draw_args()) for i in range(last_missing + 1))
    remaining = ((i, args) for i, args in remaining if statistics[i] is None)
    workers = min(workers, draws - done)
    if not workers:
        return statistics
    context = get_context("spawn")
    with ExitStack() as stack:
        # A loopback listener avoids the socket path limit for long workflow
        # TMPDIRs. Worker updates reach only the parent of this process pool.
        updates = (
            stack.enter_context(
                SyncManager(address=("127.0.0.1", 0), ctx=context)
            ).Queue()
            if checkpoint
            else None
        )
        pool = stack.enter_context(
            ProcessPoolExecutor(
                max_workers=workers,
                mp_context=context,
                initializer=_init_bootstrap_worker,
                initargs=(updates,),
            )
        )

        def submit(i, args):
            if checkpoint is None:
                return pool.submit(_bootstrap_scan_statistic, *args)
            return pool.submit(_bootstrap_resume_draw, i, checkpoint.partial(i), args)

        def record_updates():
            batch = []
            while updates is not None:
                try:
                    record = updates.get_nowait()
                except Empty:
                    break
                if statistics[record[0]] is None:
                    batch.append(record)
            if batch:
                checkpoint.record(batch)

        pending = {
            submit(i, args): i for i, args in (next(remaining) for _ in range(workers))
        }
        failures = []
        try:
            while pending:
                finished, _ = wait(
                    pending,
                    timeout=1 if updates is not None else None,
                    return_when=FIRST_COMPLETED,
                )
                record_updates()
                for future in finished:
                    draw = pending.pop(future)
                    try:
                        statistics[draw] = future.result()
                    except CountConvergenceError as error:
                        if checkpoint is None:
                            raise
                        failures.append(f"Bootstrap draw {draw + 1}: {error}")
                        continue
                    done += 1
                    if save is not None:
                        save(statistics)
                    if checkpoint is not None:
                        checkpoint.drop(draw)
                    if progress is not None:
                        progress(done, draws)
                for _ in finished:
                    item = next(remaining, None)
                    if item is not None:
                        pending[submit(*item)] = item[0]
        finally:
            for future in pending:
                future.cancel()
    if failures:
        raise CountConvergenceError(
            f"WGD bootstrap has {len(failures)} unfinished draws:\n"
            + "\n".join(sorted(failures))
        )
    return statistics


def bootstrap_exceedances(statistics, candidates):
    """Count simulated search maxima at or above each candidate's threshold."""
    ordered = np.sort(statistics)
    thresholds = [candidate.improvement - 1e-9 for candidate in candidates]
    return len(ordered) - ordered.searchsorted(thresholds, side="left")


def calibrate_scan(
    model: CountLikelihood,
    observed: CountScan,
    draws: int,
    seed: int,
    *,
    fractions: tuple[float, ...] | None = None,
    multiplicity: int | None = None,
    max_states: int = 256,
    state_tolerance: float = 1e-7,
    max_iterations: int = 200,
    progress=None,
    workers: int = 1,
    checkpoint=None,
) -> CountScan:
    """Plug-in null bootstrap of the maximum statistic across searched branches.

    This handles zero-retention and finite candidate-grid selection. It is not
    a supremum-nuisance test and does not guarantee control under misspecified
    rates, ascertainment, annotation errors, or simultaneous genome events.
    """
    if isinstance(draws, bool) or not isinstance(draws, int) or draws < 1:
        raise ValueError("Bootstrap draws must be a positive integer.")
    if not isinstance(seed, int) or seed < 0:
        raise ValueError("Seed must be a nonnegative integer.")
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise ValueError("Bootstrap workers must be a positive integer.")
    fractions = observed.fractions if fractions is None else tuple(fractions)
    multiplicity = observed.multiplicity if multiplicity is None else multiplicity
    if fractions != observed.fractions or multiplicity != observed.multiplicity:
        raise ValueError(
            "Bootstrap fractions and multiplicity must match the observed search."
        )
    if not observed.candidates:
        raise ValueError("Bootstrap needs a nonempty observed candidate search.")
    rng = np.random.default_rng(seed)
    options = dict(
        nodes=tuple(candidate.node for candidate in observed.candidates),
        fractions=fractions,
        multiplicity=multiplicity,
        max_states=max_states,
        state_tolerance=state_tolerance,
        max_iterations=max_iterations,
        compare_bursts=False,
    )

    def draw_args():
        counts = model.simulate(
            observed.background.rates, observed.background.root_mean, rng
        )
        return (
            model.tree,
            counts,
            model.detection,
            model.rate_scales,
            model.branch_groups,
            model.ascertainment,
            options,
            model.fixed_events,
            model.copy_number_cap,
            model.copy_number_cap_mode,
        )

    statistics = [None] * draws if checkpoint is None else checkpoint.statistics
    if len(statistics) != draws:
        raise ValueError("Bootstrap checkpoint has the wrong number of draws.")
    done = sum(value is not None for value in statistics)
    if done and progress is not None:
        progress(done, draws)

    workers = min(workers, draws)
    if workers == 1:
        failures = []
        if done < draws:
            last_missing = max(i for i, value in enumerate(statistics) if value is None)
            for i in range(last_missing + 1):
                args = draw_args()
                if statistics[i] is not None:
                    continue
                if checkpoint is None:
                    statistics[i] = _bootstrap_scan_statistic(*args)
                else:

                    def record(node, index, fit, draw=i):
                        checkpoint.record([(draw, node, index, fit)])

                    try:
                        statistics[i] = _bootstrap_scan_statistic(
                            *args, saved=(*checkpoint.partial(i), record)
                        )
                    except CountConvergenceError as error:
                        failures.append(f"Bootstrap draw {i + 1}: {error}")
                        continue
                    checkpoint.save(statistics)
                    checkpoint.drop(i)
                done += 1
                if progress is not None:
                    progress(done, draws)
        if failures:
            raise CountConvergenceError(
                f"WGD bootstrap has {len(failures)} unfinished draws:\n"
                + "\n".join(failures)
            )
    else:
        statistics = _parallel_bootstrap(
            draw_args,
            draws,
            workers,
            progress,
            statistics=statistics,
            save=None if checkpoint is None else checkpoint.save,
            checkpoint=checkpoint,
        )
    completed = tuple(value for value in statistics if value is not None)
    if len(completed) != draws:
        raise RuntimeError("Count bootstrap finished without every draw.")
    candidates = []
    exceedances = bootstrap_exceedances(completed, observed.candidates)
    for candidate, count in zip(observed.candidates, exceedances, strict=True):
        p_value = (1 + int(count)) / (1 + draws)
        mc_se = float(np.sqrt(p_value * (1 - p_value) / (draws + 1)))
        candidates.append(replace(candidate, p_value=p_value, p_value_mc_se=mc_se))
    return replace(
        observed,
        candidates=tuple(candidates),
        bootstrap_statistics=completed,
        calibration="plugin-parametric-bootstrap-search-maximum",
    )

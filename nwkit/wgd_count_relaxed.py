"""Empirical Bayes WGD scan with partially pooled log duplication/loss rates."""

import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from multiprocessing import get_context
from time import monotonic
from typing import Any

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

from nwkit.wgd_count_fit import (
    CountConvergenceError,
    CountFit,
    CountScan,
    ScanCandidate,
    _projected_gradient_norm,
    _scan_nodes,
    fit_counts,
    initial_count_bound,
)
from nwkit.wgd_count_model import CountLikelihood, MultiplicationEvent, rate_categories


def branch_model(shared):
    groups = [0] * len(shared.tree.parents)
    active = [node for node, length in enumerate(shared.tree.lengths) if length > 0]
    for group, node in enumerate(active):
        groups[node] = group
    return (
        CountLikelihood(
            shared.tree,
            shared.counts,
            detection=shared.detection,
            rate_scales=shared.rate_scales,
            branch_groups=tuple(groups),
            ascertainment=shared.ascertainment,
            fixed_events=shared.fixed_events,
            copy_number_cap=shared.copy_number_cap,
        ),
        np.array([shared.branch_groups[node] for node in active]),
    )


class RelaxedObjective:
    """Numerical scores of the native likelihood, with full Fisher curvature."""

    def __init__(self, model, groups, means, covariance, bound, estimate_shape, event):
        self.model = model
        self.groups = groups
        self.means = means
        self.precision = np.linalg.inv(covariance)
        self.bound = bound
        self.estimate_shape = estimate_shape
        self.event = event
        self.categories = len(model.rate_scales)
        self.width = 2 * len(groups)
        self.time_unit = np.median(
            [length for length in model.tree.lengths if length > 0]
        )
        self.bounds = [(-32, np.log(20))] * self.width
        self.bounds.append((0, np.log(max(10, 2 * np.nanmax(model.counts)))))
        if estimate_shape:
            self.bounds.append((np.log(0.05), np.log(20)))
        if event is not None:
            self.bounds.append((0, 1))
        self.point = None
        self.cached: tuple | None = None

    def unpack(self, point):
        rates = np.exp(point[: self.width]).reshape(-1, 2) / self.time_unit
        root_mean = float(np.exp(point[self.width]))
        if self.estimate_shape:
            self.model.rate_scales = rate_categories(
                float(np.exp(point[self.width + 1])), self.categories
            )
        event = (
            None
            if self.event is None
            else replace(self.event, retention=float(point[-1]))
        )
        return rates, root_mean, event

    def likelihood(self, point, cache=None, changed_branch=None):
        rates, root_mean, event = self.unpack(point)
        return self.model.family_log_likelihoods(
            rates,
            root_mean,
            self.bound,
            event,
            _cache=cache,
            _changed_branch=changed_branch,
        )

    def score(self, point):
        cache: list = []
        reference = self.likelihood(point, cache)
        active = [
            node for node, length in enumerate(self.model.tree.lengths) if length > 0
        ]
        scores = np.empty((len(reference), len(point)))
        for index, (lower, upper) in enumerate(self.bounds):
            changed = active[index // 2] if index < self.width else None
            if self.event is not None and index == len(point) - 1:
                changed = self.event.node
            workspace = cache if changed is not None else None
            step = 1e-5
            left, right = point.copy(), point.copy()
            if point[index] - step >= lower and point[index] + step <= upper:
                left[index] -= step
                right[index] += step
                difference = self.likelihood(
                    right, workspace, changed
                ) - self.likelihood(left, workspace, changed)
                scores[:, index] = difference / (2 * step)
            else:
                step = step if point[index] - lower < upper - point[index] else -step
                left[index] += step
                right[index] += 2 * step
                difference = 4 * (
                    self.likelihood(left, workspace, changed) - reference
                ) - (self.likelihood(right, workspace, changed) - reference)
                scores[:, index] = difference / (2 * step)
        return reference, scores

    def __call__(self, point):
        if self.point is None or not np.array_equal(self.point, point):
            reference, scores = self.score(point)
            deviations = point[: self.width].reshape(-1, 2) - self.means[self.groups]
            prior_score = deviations @ self.precision
            objective = -reference.sum() + 0.5 * np.sum(deviations * prior_score)
            gradient = -scores.sum(axis=0)
            gradient[: self.width] += prior_score.ravel()
            self.point = point.copy()
            self.cached = (objective, gradient, scores)
        assert self.cached is not None
        return self.cached[:2]

    def posterior(self, point, moments):
        value, _ = self(point)
        assert self.cached is not None
        scores = self.cached[2][:, : self.width]
        curvature = scores.T @ scores + np.kron(
            np.eye(len(self.groups)), self.precision
        )
        factor = cho_factor(curvature)
        covariance = cho_solve(factor, np.eye(self.width)) if moments else None
        normalization = len(self.groups) * np.linalg.slogdet(self.precision)[1] / 2
        log_marginal = -value + normalization - np.log(np.diag(factor[0])).sum()
        return float(log_marginal), covariance


def fit_relaxed(
    model, groups, means, covariance, start, options, *, event=None, shape=None
):
    bound = initial_count_bound(np.nanmax(model.counts), start)
    unit = np.median([length for length in model.tree.lengths if length > 0])
    point = np.append(np.log(start.rates.ravel() * unit), np.log(start.root_mean))
    estimate_shape = shape is not None
    if estimate_shape:
        point = np.append(point, np.log(shape))
    if event is not None:
        point = np.append(point, event.retention)
    while 2 * bound <= options["max_states"]:
        objective = RelaxedObjective(
            model, groups, means, covariance, bound, estimate_shape, event
        )
        # Optimize the average log likelihood to make the relative function
        # tolerance independent of the size of the gene-family catalog.
        size = len(model.counts)

        def averaged(params, objective=objective, size=size):
            value, gradient = objective(params)
            return value / size, gradient / size

        result = minimize(
            averaged,
            point,
            method="L-BFGS-B",
            jac=True,
            bounds=objective.bounds,
            options={"maxiter": options["max_iterations"], "ftol": 1e-13, "gtol": 1e-7},
        )
        _, gradient = averaged(result.x)
        projected = _projected_gradient_norm(result.x, gradient, objective.bounds)
        if not np.isfinite(projected) or projected > 5e-6:
            raise CountConvergenceError(
                f"Relaxed WGD mode did not converge ({result.message}; "
                f"projected score per family {projected:.3g})."
            )
        if any(
            min(value - lower, upper - value) < 1e-5
            for value, (lower, upper) in zip(
                result.x[: objective.width],
                objective.bounds[: objective.width],
                strict=True,
            )
        ):
            raise CountConvergenceError(
                "Relaxed WGD rate mode reached an integration bound."
            )
        rates, root_mean, fitted_event = objective.unpack(result.x)
        error = model.convergence(rates, root_mean, bound, fitted_event)
        if error <= options["state_tolerance"]:
            marginal, posterior_covariance = objective.posterior(
                result.x, event is None
            )
            # Conditional likelihood at the mode is retained for tree consumers.
            updated_shape = (
                float(np.exp(result.x[objective.width + 1])) if estimate_shape else None
            )
            conditional = model.log_likelihood(rates, root_mean, bound, fitted_event)
            fit = CountFit(
                rates,
                root_mean,
                conditional,
                len(means) * 2 + 3 + 1 + int(event is not None) + int(estimate_shape),
                bound,
                error,
                True,
                False,
                str(result.message),
                fitted_event,
                {
                    "marginal_log_likelihood": marginal,
                    "projected_score_per_family": float(projected),
                    "optimizer_iterations": int(result.nit),
                    "optimizer_evaluations": int(result.nfev),
                },
            )
            return fit, posterior_covariance, updated_shape
        bound *= 2
        point = result.x
    raise CountConvergenceError("Relaxed WGD state doubling did not converge.")


def fit_relaxed_background(
    shared, shape, options, *, hyper_iterations, resume=None, on_step=None
):
    model, groups = branch_model(shared)
    print("WGM count: fitted shared-rate starting model", file=sys.stderr, flush=True)
    unit = np.median([length for length in model.tree.lengths if length > 0])
    # One prior branch with SD 0.5 regularizes the covariance estimate.
    prior = np.eye(2) * 0.25
    if resume is None:
        shared_fit = fit_counts(shared, **options)
        print(
            "WGM count: fitted shared-rate starting model", file=sys.stderr, flush=True
        )
        means = np.log(shared_fit.rates * unit)
        covariance = prior.copy()
        start = replace(shared_fit, rates=shared_fit.rates[groups])
        first = 0
    else:
        assert resume.relaxed is not None
        means = np.array(resume.relaxed["next_group_log_means"])
        covariance = np.array(resume.relaxed["next_log_rate_covariance"])
        shape = resume.relaxed["family_gamma_shape"]
        start = resume
        first = resume.relaxed["hyper_iterations"]
    for step in range(first, hyper_iterations):
        started = monotonic()
        fit, posterior, shape = fit_relaxed(
            model, groups, means, covariance, start, options, shape=shape
        )
        assert posterior is not None
        logs = np.log(fit.rates * unit)
        new_means = np.stack(
            [
                logs[groups == group].mean(axis=0) if group in groups else mean
                for group, mean in enumerate(means)
            ]
        )
        delta = logs - new_means[groups]
        diagonal_blocks = sum(
            posterior[i : i + 2, i : i + 2] for i in range(0, len(posterior), 2)
        )
        new_covariance = (delta.T @ delta + diagonal_blocks + prior) / (len(logs) + 1)
        change = max(
            np.max(abs(means - new_means)), np.max(abs(covariance - new_covariance))
        )
        print(
            f"WGM count: relaxed background iteration {step + 1}/{hyper_iterations}, "
            f"max hyperparameter change {change:.4g}, elapsed {monotonic() - started:.0f}s",
            file=sys.stderr,
            flush=True,
        )
        converged = bool(change <= 0.005)
        done = converged or step + 1 == hyper_iterations
        assert fit.relaxed is not None
        fit = replace(
            fit,
            relaxed={
                **fit.relaxed,
                "group_log_means": means.tolist(),
                "log_rate_covariance": covariance.tolist(),
                "family_gamma_shape": shape,
                "rate_time_unit": float(unit),
                "hyper_iterations": step + 1,
                "hyperparameter_change": float(change),
                "hyper_converged": converged,
            },
        )
        if done:
            return fit
        if on_step is not None:
            on_step(
                replace(
                    fit,
                    relaxed={
                        **fit.relaxed,
                        "next_group_log_means": new_means.tolist(),
                        "next_log_rate_covariance": new_covariance.tolist(),
                    },
                )
            )
        means, covariance, start = new_means, new_covariance, fit
    raise CountConvergenceError(
        "Relaxed background has no remaining hyperparameter updates."
    )


def marginal(fit):
    assert fit.relaxed is not None
    return fit.relaxed["marginal_log_likelihood"]


_worker_state: tuple[Any, ...] | None = None


def _init_worker(shared, background, options, fractions, multiplicity):
    global _worker_state
    model, groups = branch_model(shared)
    assert background.relaxed is not None
    shape = background.relaxed["family_gamma_shape"]
    if shape is not None:
        model.rate_scales = rate_categories(shape, len(model.rate_scales))
    _worker_state = (
        model,
        groups,
        np.array(background.relaxed["group_log_means"]),
        np.array(background.relaxed["log_rate_covariance"]),
        background,
        options,
        fractions,
        multiplicity,
    )


def _fit_position(node, index):
    assert _worker_state is not None
    model, groups, means, covariance, background, options, fractions, multiplicity = (
        _worker_state
    )
    event = MultiplicationEvent(node, 0.05, fractions[index], multiplicity)
    fit, _, _ = fit_relaxed(
        model, groups, means, covariance, background, options, event=event
    )
    assert fit.event is not None
    if fit.event.retention == 0 or marginal(fit) <= marginal(background):
        return replace(
            background,
            event=replace(event, retention=0),
            num_parameters=background.num_parameters + 1,
        )
    return replace(fit, num_parameters=background.num_parameters + 1)


def scan_relaxed(
    shared, background, nodes, workers, observed, *, fractions, multiplicity, **options
):
    nodes = _scan_nodes(shared, nodes, fractions)
    fits = {} if observed is None else observed.components.copy()
    tasks = [
        (node, index)
        for node in nodes
        for index in range(len(fractions))
        if index not in fits.get(node, {})
    ]
    arguments = (shared, background, options, fractions, multiplicity)

    def record(node, index, fit):
        fits.setdefault(node, {})[index] = fit
        if observed is not None:
            observed.save_component(node, index, fit)
        print(
            f"WGM count: completed branch {shared.tree.branch_ids[node]}, "
            f"fraction {fractions[index]:g}, "
            f"{fit.relaxed['optimizer_evaluations'] if fit.event.retention else 0} gradient evaluations",
            file=sys.stderr,
            flush=True,
        )

    errors = []
    if workers == 1:
        _init_worker(*arguments)
        for node, index in tasks:
            record(node, index, _fit_position(node, index))
    elif tasks:
        with ProcessPoolExecutor(
            max_workers=min(workers, len(tasks)),
            mp_context=get_context("spawn"),
            initializer=_init_worker,
            initargs=arguments,
        ) as executor:
            pending = {executor.submit(_fit_position, *task): task for task in tasks}
            for future in as_completed(pending):
                node, index = pending[future]
                try:
                    record(node, index, future.result())
                except CountConvergenceError as error:
                    errors.append(
                        f"Branch {shared.tree.branch_ids[node]} fraction {fractions[index]:g}: {error}"
                    )
    if errors:
        raise CountConvergenceError("\n".join(errors))
    candidates = []
    for node in nodes:
        best = max((fits[node][i] for i in range(len(fractions))), key=marginal)
        gain = 2 * (marginal(best) - marginal(background))
        candidates.append(ScanCandidate(node, best, None, gain, None))
    candidates.sort(
        key=lambda candidate: (
            -candidate.improvement,
            shared.tree.clade_ids[candidate.node],
        )
    )
    return CountScan(
        background,
        tuple(candidates),
        fractions=tuple(fractions),
        multiplicity=multiplicity,
    )

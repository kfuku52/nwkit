"""Forward selection and backward elimination of genome pulses with relaxed rates."""

import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import nullcontext
from dataclasses import dataclass, replace
from itertools import product
from multiprocessing import get_context

import numpy as np

from nwkit.wgd_count_fit import CountConvergenceError, CountFit
from nwkit.wgd_count_model import MultiplicationEvent, rate_categories
from nwkit.wgd_count_relaxed import branch_model, fit_relaxed, marginal


@dataclass(frozen=True)
class JointSelection:
    fit: CountFit
    events: tuple[MultiplicationEvent, ...]
    removal_costs: dict[int, float]


def _events(fit):
    if fit.event is not None:
        return (fit.event,)
    return tuple(
        MultiplicationEvent(**event) for event in fit.relaxed.get("joint_events", ())
    )


def _key(events):
    return tuple(sorted((event.node, event.fraction) for event in events))


def _aic_difference(fit, reference):
    return 2 * (
        (fit.num_parameters - reference.num_parameters)
        - (marginal(fit) - marginal(reference))
    )


_worker = None


def _initialize(shared, background, options):
    global _worker
    model, groups = branch_model(shared)
    details = background.relaxed
    if details["family_gamma_shape"] is not None:
        model.rate_scales = rate_categories(
            details["family_gamma_shape"], len(model.rate_scales)
        )
    model._observation_profiles()
    _worker = (
        model,
        groups,
        np.array(details["group_log_means"]),
        np.array(details["log_rate_covariance"]),
        background.max_count,
        options,
    )


def _fit(task):
    events, start = task
    assert _worker is not None
    model, groups, means, covariance, initial_bound, options = _worker
    try:
        fit, _, _ = fit_relaxed(
            model,
            groups,
            means,
            covariance,
            replace(start, max_count=initial_bound),
            options,
            joint_events=events,
        )
    except CountConvergenceError as error:
        branches = ", ".join(
            f"{model.tree.branch_ids[event.node]}@{event.fraction:g}"
            for event in events
        )
        raise CountConvergenceError(f"Joint WGD set [{branches}]: {error}") from error
    return fit


def select_joint(
    shared, scan, workers, max_events, options, *, checkpoint=None, verify_inputs=None
):
    """Search sets of pulses, optimizing all their retentions in each fit.

    The accepted location of each pulse is retained during later rounds.
    The empty model and the best single-position fit per branch are already
    available. Reuse fits for sets with the same positions during swaps.
    """
    background = scan.background
    nodes = [candidate.node for candidate in scan.candidates]
    best_single = min(
        scan.candidates, key=lambda candidate: -candidate.improvement
    ).event_fit
    current = (
        best_single if _aic_difference(best_single, background) < 0 else background
    )
    fits = {(): background}
    for candidate in scan.candidates:
        fit = candidate.event_fit
        if fit.event is not None and fit.event.retention > 0:
            fits[_key(_events(fit))] = fit
    if current is background:
        return JointSelection(background, (), {})

    saved = (
        {_key(_events(fit)): fit for fit in checkpoint.joint_fits}
        if checkpoint is not None
        else {}
    )
    fits.update(saved)

    def save():
        if checkpoint is not None:
            verify_inputs()
            checkpoint.save(
                background,
                scan.candidates,
                complete=True,
                joint_fits=tuple(saved.values()),
            )

    def evaluate(sets, start, executor):
        keys = [_key(events) for events in sets]
        missing = [
            (events, start)
            for key, events in zip(keys, sets, strict=True)
            if key not in fits
        ]
        completed = 0
        if executor is None:
            results = (_fit(task) for task in missing)
        else:
            pending = [executor.submit(_fit, task) for task in missing]
            results = (future.result() for future in as_completed(pending))
        try:
            for fit in results:
                key = _key(_events(fit))
                fits[key] = saved[key] = fit
                completed += 1
                if completed % 16 == 0:
                    save()
        finally:
            if completed % 16:
                save()
        return [fits[key] for key in keys]

    arguments = (shared, background, options)
    # Use the same upper bound on worker processes as the singleton scan.
    if workers == 1:
        _initialize(*arguments)
    with (
        ProcessPoolExecutor(
            max_workers=workers,
            mp_context=get_context("spawn"),
            initializer=_initialize,
            initargs=arguments,
        )
        if workers > 1
        else nullcontext()
    ) as executor:
        while True:
            present = _events(current)
            occupied = {event.node for event in present}
            drops = evaluate(
                [present[:i] + present[i + 1 :] for i in range(len(present))],
                current,
                executor,
            )
            if drops:
                best = min(drops, key=lambda fit: _aic_difference(fit, current))
                if _aic_difference(best, current) <= 0:
                    current = best
                    continue
            if len(present) < max_events:
                remaining = [node for node in nodes if node not in occupied]
                additions = [
                    (
                        *present,
                        MultiplicationEvent(node, 0.05, fraction, scan.multiplicity),
                    )
                    for node, fraction in product(remaining, scan.fractions)
                ]
                print(
                    f"WGM count: {len(present)} joint pulses, checking {len(additions)} additions",
                    file=sys.stderr,
                    flush=True,
                )
                trials = evaluate(additions, current, executor)
                best = min(
                    (
                        fit
                        for fit in trials
                        if all(event.retention > 0 for event in _events(fit))
                    ),
                    key=lambda fit: _aic_difference(fit, current),
                    default=current,
                )
                if _aic_difference(best, current) < 0:
                    current = best
                    continue
            return JointSelection(
                current,
                present,
                {
                    event.node: _aic_difference(drop, current)
                    for event, drop in zip(present, drops, strict=True)
                },
            )

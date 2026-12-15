"""Forward selection and backward elimination of genome pulses with relaxed rates."""

import sys
from concurrent.futures import FIRST_COMPLETED, wait
from contextlib import AbstractContextManager, nullcontext
from dataclasses import dataclass, replace
from itertools import islice, product

import numpy as np

from nwkit.wgd_count_checkpoint import open_joint_trials
from nwkit.wgd_count_fit import CountConvergenceError, CountFit
from nwkit.wgd_count_model import MultiplicationEvent, rate_categories
from nwkit.wgd_count_relaxed import (
    branch_model,
    fit_relaxed,
    marginal,
    relaxed_objective,
)
from nwkit.wgd_count_workers import relaxed_pool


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
    if not 0 < options.get("family_batch_size", 0) < len(model.counts):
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


def best_addition(trials, current):
    return min(
        (
            fit
            for fit in trials
            if _aic_difference(fit, current) < 0
            and all(event.retention > 0 for event in _events(fit))
        ),
        key=lambda fit: _aic_difference(fit, current),
        default=current,
    )


def _local_trials(tree, present, nodes, fractions):
    """Retiming, local moves and merging two pulses at a shared split.

    All targets must be eligible, including when a fixed pulse is present.
    Only the proposed sets change. Every fit still profiles all free q's.
    """
    eligible = set(nodes)
    occupied = {event.node for event in present}
    seen = {_key(present)}
    for i, pulse in enumerate(present):
        parent = tree.parents[pulse.node]
        near = {parent, pulse.node}
        near.update(n for n in nodes if tree.parents[n] in (parent, pulse.node))
        # A sister pair can collapse to the stem, a stem and child to either.
        for j in (
            i,
            *[k for k in range(i + 1, len(present)) if present[k].node in near],
        ):
            other = present[j].node
            remaining = tuple(p for k, p in enumerate(present) if k not in (i, j))
            targets = (
                near
                if j == i
                else {
                    pulse.node,
                    other,
                    parent if parent == tree.parents[other] else pulse.node,
                }
            )
            for target in sorted(
                (targets & eligible) - (occupied - {pulse.node, other})
            ):
                for fraction in fractions:
                    trial = remaining + (
                        replace(pulse, node=target, fraction=fraction),
                    )
                    key = _key(trial)
                    if key not in seen:
                        seen.add(key)
                        yield trial


def _screen_additions(shared, scan, current, additions, limit, options):
    """Rank branches once per round using the one-sided q score at q=0."""
    branches = sorted({events[-1].node for events in additions})
    if len(branches) <= 2 * limit:
        return additions
    model, groups = branch_model(shared)
    detail = scan.background.relaxed
    if detail["family_gamma_shape"] is not None:
        model.rate_scales = rate_categories(
            detail["family_gamma_shape"], len(model.rate_scales)
        )
    positions: dict[float, list[MultiplicationEvent]] = {}
    for events in additions:
        positions.setdefault(events[-1].fraction, []).append(events[-1])
    present = _events(current)
    ranks = dict.fromkeys(branches, 0.0)
    for trials in positions.values():
        probes = tuple(replace(event, retention=0.0) for event in trials)
        objective = relaxed_objective(
            model,
            groups,
            np.asarray(detail["group_log_means"]),
            np.asarray(detail["log_rate_covariance"]),
            current.max_count,
            False,
            None,
            joint_events=present + probes,
            batch_size=options.get("family_batch_size", 0),
            kernel_cache_bytes=options.get("kernel_cache_bytes", 128 * 1024**2),
        )
        point = np.r_[
            np.log(current.rates.ravel() * objective.time_unit),
            np.log(current.root_mean),
            [pulse.retention for pulse in present],
            np.zeros(len(probes)),
        ]
        objective(point)
        summed = np.maximum(objective.score_sum()[-len(probes) :], 0)
        diagonal = objective.fisher_diagonal()[-len(probes) :]
        score = np.divide(
            summed, np.sqrt(diagonal), out=np.zeros_like(summed), where=diagonal > 0
        )
        for probe, gain in zip(probes, score, strict=True):
            ranks[probe.node] = max(ranks[probe.node], float(gain))
    selected = set(sorted(branches, key=lambda node: (-ranks[node], node))[:limit])
    # Preserve candidates with strong single-pulse support even when the
    # fixed-rate local score ranks an adjacent branch higher.
    eligible = set(branches)
    single = sorted(
        (candidate for candidate in scan.candidates if candidate.node in eligible),
        key=lambda candidate: (-candidate.improvement, candidate.node),
    )
    selected.update(candidate.node for candidate in single[:limit])
    return [events for events in additions if events[-1].node in selected]


def _parallel_fits(executor, tasks, workers):
    tasks = iter(tasks)
    pending = {executor.submit(_fit, task) for task in islice(tasks, workers)}
    while pending:
        done, pending = wait(pending, return_when=FIRST_COMPLETED)
        for future in done:
            yield future.result()
        pending.update(executor.submit(_fit, task) for task in islice(tasks, len(done)))


def select_joint(
    shared,
    scan,
    workers,
    max_events,
    options,
    *,
    checkpoint=None,
    verify_inputs=None,
    screen_branches=None,
    incremental=False,
    refine=False,
):
    """Search sets of pulses, optimizing all their retentions in each fit.

    Without refinement each accepted location is retained during later rounds.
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

    def evaluate(sets, start, executor, store):
        keys = [_key(events) for events in sets]
        missing = [
            (events, start)
            for key, events in zip(keys, sets, strict=True)
            if key not in fits and (store is None or not store.has(key))
        ]
        completed = 0
        if executor is None:
            results = (_fit(task) for task in missing)
        else:
            results = _parallel_fits(executor, missing, workers)

        def flush():
            if store is None:
                save()
            else:
                store.flush()

        try:
            for fit in results:
                key = _key(_events(fit))
                if store is None:
                    fits[key] = saved[key] = fit
                else:
                    store.put(key, fit)
                completed += 1
                if completed % 16 == 0:
                    flush()
        finally:
            if completed % 16:
                flush()
        return (fits[key] if key in fits else store.get(key) for key in keys)

    arguments = (shared, background, options)
    # Use the same upper bound on worker processes as the singleton scan.
    if workers == 1:
        _initialize(*arguments)
    disk: AbstractContextManager
    if incremental and checkpoint is not None:
        # Fits use the in-memory observations. Check their source before opening
        # the store; final publication also rechecks the original inputs.
        verify_inputs()
        disk = open_joint_trials(checkpoint)
    else:
        disk = nullcontext()
    with (
        disk as store,
        (
            relaxed_pool(workers, _initialize, *arguments)
            if workers > 1
            else nullcontext()
        ) as executor,
    ):
        while True:
            present = _events(current)
            occupied = {event.node for event in present}
            drops = list(
                evaluate(
                    [present[:i] + present[i + 1 :] for i in range(len(present))],
                    current,
                    executor,
                    store,
                )
            )
            if drops:
                best = min(drops, key=lambda fit: _aic_difference(fit, current))
                if _aic_difference(best, current) <= 0:
                    current = best
                    continue
            if refine and present:
                trials = list(
                    _local_trials(shared.tree, present, nodes, scan.fractions)
                )
                improved = best_addition(
                    evaluate(trials, current, executor, store), current
                )
                if improved is not current:
                    current = improved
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
                shortlist = (
                    _screen_additions(
                        shared, scan, current, additions, screen_branches, options
                    )
                    if screen_branches is not None
                    else additions
                )
                if len(shortlist) < len(additions):
                    print(
                        f"WGM count: screened {len(additions)} positions; fitting {len(shortlist)} first",
                        file=sys.stderr,
                        flush=True,
                    )
                best = best_addition(
                    evaluate(shortlist, current, executor, store), current
                )
                if best is current and len(shortlist) < len(additions):
                    tried = {_key(events) for events in shortlist}
                    remaining_sets = [
                        events for events in additions if _key(events) not in tried
                    ]
                    best = best_addition(
                        evaluate(remaining_sets, current, executor, store), current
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

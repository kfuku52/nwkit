"""Profile and bootstrap uncertainty for the explicitly conditional RADTE model."""

import threading
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from copy import copy
from dataclasses import replace
from functools import partial
from itertools import islice

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2

from nwkit.bootstrap_workers import bootstrap_map, validate_bootstrap_workers
from nwkit.radte_large import ProfileCoordinates, use_limited_memory
from nwkit.radte_model import (
    DatingOptimizationError,
    DatingProblem,
    SolverGeometry,
    fit_dates,
    solve_problem,
)
from nwkit.radte_pruning import workspace_bytes
from nwkit.radte_sequence import SequenceLikelihood
from nwkit.radte_studentized import chronology_domain


class ProfileApproximationError(ValueError):
    """A profile evaluation is outside the validated quadratic region."""


def validate_profile_approximation(problem, parameters):
    likelihood = problem.likelihood
    if not hasattr(likelihood, "mapping"):
        return
    if likelihood.exact is None:
        lengths = problem.posterior_rates(parameters) * problem.chronology.durations(
            problem.unpack_ages(parameters)
        )
        combined = np.bincount(likelihood.mapping, weights=lengths)
        valid = np.max(abs(np.log(combined) - likelihood.center)) <= 0.5
    elif getattr(problem, "marginal", False):
        valid = all(check[0] for check in problem.approximation_checks(parameters))
    else:
        lengths = problem.posterior_rates(parameters) * problem.chronology.durations(
            problem.unpack_ages(parameters)
        )
        valid = likelihood.check(lengths)[0]
    if not valid:
        raise ProfileApproximationError(
            "Profile interval left the validated quadratic likelihood region; use exact likelihood or bootstrap."
        )


def _record_profile_attempts(fit, attempts, group, age, *, phase="profile"):
    successful = [
        a["objective"]
        for a in attempts
        if a["success"] and not a.get("nonunique_age_solution")
    ]
    spread = max(successful) - min(successful) if successful else None
    for attempt in attempts:
        fit.attempts.append(
            dict(
                attempt,
                phase=phase,
                profile_group=group,
                profile_age=age,
                successful_starts=len(successful),
                objective_spread=spread,
            )
        )
    flags = []
    if spread is not None and spread > 1e-4 * max(1, abs(min(successful))):
        flags.append("multiple_local_optima")
    if any(a.get("nonunique_age_solution") for a in attempts):
        flags.append("nonunique_age_optimum")
    for flag in flags:
        message = f"profile_{flag}:{group}"
        if message not in fit.diagnostics:
            fit.diagnostics.append(message)


def _profile_delta(problem, value, baseline, group, age):
    # A constrained fit cannot improve the unconstrained optimum. Stop rather
    # than build an interval around a demonstrably inferior reference fit.
    objective_scale = max(1.0, abs(baseline))
    if problem.likelihood is None:
        # This objective is a sum of squared log-rate residuals, not a log
        # likelihood. A unit-sized absolute tolerance can hide many likelihood
        # ratio units when the residuals and specified rate variance are small.
        objective_scale = max(abs(baseline), (problem.rate_sd or 0.0) ** 2)
    tolerance = 1e-7 * objective_scale
    if value < baseline - tolerance:
        raise ValueError(
            f"Profile found a better optimum for {group} at age {age:g} "
            f"(objective {value:.12g} < baseline {baseline:.12g}). "
            "Refit the point estimate with more --starts before requesting intervals."
        )
    value = max(value, baseline)  # Only roundoff-sized negative differences remain.
    if problem.likelihood is not None:
        return 2 * (value - baseline)
    if problem.rate_sd is not None:
        return 2 * (value - baseline) / problem.rate_sd**2
    if baseline <= 0:
        raise ValueError("Profile likelihood is undefined at zero rate variance.")
    return len(problem.chronology.edges) * np.log(value / baseline)


def _continue_profile(evaluate, target, cache, group, scale):
    """Retry numerical failures through closer feasible fits, with a hard budget."""
    candidate = target
    failures = 0
    while True:
        try:
            result = evaluate(candidate)
        except DatingOptimizationError as exc:
            failures += 1
            nearest = min(cache, key=lambda value: abs(value - candidate))
            halfway = nearest + (candidate - nearest) / 2
            if failures >= 32 or halfway in (nearest, candidate):
                raise DatingOptimizationError(
                    f"Profile continuation failed for {group} at age "
                    f"{target * scale:g} after {failures} step reductions: {exc}",
                    exc.attempts,
                ) from exc
            candidate = halfway
            continue
        if candidate == target:
            return result
        candidate = target


def _isolated_ages(c):
    """An age can move independently when every adjacent constraint is fixed."""
    free = c.upper > c.lower
    p, q = c.constraint_parent, c.constraint_child
    coupled = free[p] & free[q]
    isolated = free.copy()
    isolated[p[coupled]] = False
    isolated[q[coupled]] = False
    return isolated


class _InteriorCheck:
    """Certify grid points inside a profile using feasible nuisance values.

    A constrained minimum is at most the objective at any feasible point.
    Never use the bound as a profile value in the root finder.
    """

    def __init__(self, problem, fit, baseline, threshold):
        self.problem = problem
        self.fit = fit
        self.baseline = baseline
        self.threshold = threshold
        self.active = (
            type(problem) is DatingProblem
            and not problem.rho
            and not problem._omit_root
            and (
                (problem.likelihood is None and len(problem.free) > 1)
                or (
                    type(problem.likelihood) is SequenceLikelihood
                    and problem.rate_sd > 0
                )
            )
        )
        if not self.active:
            return
        c = problem.chronology
        self.incident = problem.age_gradient_design.tocsr()
        self.duration = c.durations(fit.ages)
        edges = self.incident.indices
        self.neighbors = fit.ages[
            np.where(self.incident.data > 0, c.child[edges], c.parent[edges])
        ]
        if problem.likelihood is None:
            self.residual = problem.branch_statistics(fit.ages)[2]
        else:
            self.residual = fit.parameters[len(problem.free) + 1 :]

    def witness(self, index, age):
        problem = self.problem
        row = self.incident
        slots = slice(row.indptr[index], row.indptr[index + 1])
        edges = row.indices[slots]
        old = self.duration[edges]
        new = (age - self.neighbors[slots]) * row.data[slots]
        if np.any(new < problem.chronology.min_duration * 0.5):
            return None
        change = np.log(old / new)
        r = self.residual[edges]
        cost = change @ (2 * r + change)
        if problem.likelihood is None:
            # Re-center the profiled log mean.
            cost -= change.sum() ** 2 / len(self.duration)
            value = self.baseline + 0.5 * cost
        else:
            # The log-rate adjustment cancels the change in duration on
            # every incident edge. All sequence likelihood terms are constant.
            if np.any(np.abs(r + change) > 30):
                return None
            value = self.baseline + 0.5 * cost / problem.rate_sd**2
        return value, edges, change

    def restart(self, profile, index, age):
        # A shrinking branch may require a large change of log rate.
        # Seed a separate basin from the point fit at unchanged lengths.
        witness = self.witness(index, age)
        if witness is None:
            return None
        _, edges, change = witness
        preserved = np.concatenate(
            [self.fit.ages[profile.free], self.fit.parameters[len(self.problem.free) :]]
        )
        preserved[len(profile.free) + 1 + edges] += change
        return preserved

    def inside(self, index, age):
        witness = self.witness(index, age)
        if witness is None:
            return False
        problem = self.problem
        value = witness[0]
        # Leave potential improvements and near-threshold values to the
        # optimizer. A witness can only save work during the outward scan.
        if value < self.baseline:
            return False
        delta = _profile_delta(problem, value, self.baseline, "", age)
        return delta < self.threshold * (1 - 1e-8)


_PROFILE_WORKSPACE_BYTES = 512 * 1024**2
_PROFILE_XTOL = 1e-6
_PROFILE_GRID = (
    1 / 32,
    1 / 16,
    1 / 8,
    1 / 4,
    1 / 2,
    3 / 4,
    7 / 8,
    15 / 16,
    31 / 32,
    1 - 1e-7,
)


def _scan_endpoint(center, endpoint, difference, inside):
    """Continue outward on the original grid, returning None at a calibration."""
    previous = center
    for fraction in _PROFILE_GRID:
        candidate = center + fraction * (endpoint - center)
        if (inside is None or not inside(candidate)) and difference(candidate) > 0:
            # In the final grid cells a tiny duration can change by a
            # large fraction within a 1e-6 step. Resolve the crossing on
            # the remaining duration scale, down to floating precision.
            tolerance = _PROFILE_XTOL
            if inside is not None and fraction >= 31 / 32:
                tolerance = min(
                    tolerance,
                    max(np.spacing(endpoint), abs(endpoint - candidate) * 1e-6),
                )
            return brentq(difference, *sorted([previous, candidate]), xtol=tolerance)
        previous = candidate
    return None


def _verified_endpoint(center, endpoint, difference, inside, evaluate, cache):
    """Propose a narrow bracket, then check it with all requested starts.

    A successful single-start fit below the threshold proves inclusion. A
    positive score alone proves nothing. Both sides of a proposed crossing
    must survive independent multi-start fits at the original root tolerance.
    """
    probes = cache.copy()
    probe = partial(evaluate, cache=probes, pilot=True)
    try:
        root = _scan_endpoint(center, endpoint, probe, inside)
    except DatingOptimizationError:
        # The regular search retains multi-start recovery and half steps.
        return _scan_endpoint(center, endpoint, difference, inside)
    if root is None:
        last = center + _PROFILE_GRID[-1] * (endpoint - center)
        if difference(last) <= 0:
            return None
    else:
        # Brent returns one of the evaluated ages. The full fits are
        # separate from the proposals and never read the pilot scores.
        direction = np.sign(endpoint - center)
        if probes[root][2] > 0:
            inner = root - direction * (0.75 * _PROFILE_XTOL)
            outer = root
        else:
            inner = root
            outer = root + direction * (0.75 * _PROFILE_XTOL)
        if direction * (inner - center) >= 0 and direction * (endpoint - outer) > 0:
            left = difference(inner)
            right = difference(outer)
            if left <= 0 <= right:
                return inner if abs(left) <= right else outer
    # A different optimum, a domain edge or roundoff invalidated the
    # proposal. Rescan at full settings, keeping only fully fitted points.
    return _scan_endpoint(center, endpoint, difference, inside)


def _profile_initial(cache, age, group, feasible_ends, reusable):
    nearest = min(cache, key=lambda value: abs(value - age))
    previous, nuisance, _ = cache[nearest]
    if reusable:
        across = [v for v in cache if (v - age) * (nearest - age) < 0]
        if across:
            other = min(across, key=lambda v: abs(v - age))
            weight = (age - nearest) / (other - nearest)
            far, extra_rates, _ = cache[other]
            initial = previous + weight * (far - previous)
            nuisance = nuisance + weight * (extra_rates - nuisance)
        else:
            initial = previous.copy()
    else:
        # Convex interpolation preserves coupled age constraints.
        extreme = feasible_ends[0 if age < nearest else 1]
        weight = (age - nearest) / (extreme[group] - nearest)
        initial = (1 - weight) * previous + weight * extreme
    initial[group] = age
    return initial, nuisance


def _profile_teams(problem, fit, isolated):
    """Split a large native fit only when the refits need no joint age LP."""
    likelihood = problem.likelihood
    if (
        type(problem) is not DatingProblem
        or type(likelihood) is not SequenceLikelihood
        or len(problem.free) < 2
        or not isolated[problem.free].all()
        or not use_limited_memory(problem, len(fit.parameters) - 1)
    ):
        return 1
    workers = likelihood.workers
    positive = int(np.count_nonzero(likelihood.rates))
    # Keep at least two categories per multi-rate search. More searches
    # overlap serial optimizer work but require their own full workspaces.
    limit = min(len(problem.free), workers.limit // min(2, positive))
    if limit < 2:
        return 1
    states = len(likelihood.pi)
    rows = max(block.classes for _, block in likelihood.blocks)
    live = max(block.live_rows for _, block in likelihood.blocks)
    per_fit = positive * (
        2 * len(likelihood.edges) * states**2 * 8
        + workspace_bytes(states, rows, live, derivatives=True)
    )
    limit = min(limit, max(1, _PROFILE_WORKSPACE_BYTES // per_fit))

    def throughput(teams):
        # A team needs one or more waves to traverse all categories. Count
        # only lanes that can contribute, including a partial last wave.
        threads = workers.limit // teams
        categories = min(threads, workers.categories)
        lanes = min(threads // categories, len(likelihood.names))
        waves = (positive + categories - 1) // categories
        return teams * lanes / waves, teams

    return max(range(1, limit + 1), key=throughput)


def _profile_searches(fit, problem, search, teams):
    indices = range(len(problem.free))
    limited = False
    if teams == 1:
        for index in indices:
            limited |= search(index, problem, fit)
        return limited

    problem.likelihood.workers.release_buffers()
    local = threading.local()

    def run(index, part):
        if not hasattr(local, "problem"):
            # Share immutable pattern classes, never optimizer or worker state.
            local.problem = copy(problem)
            model = local.problem.likelihood = copy(problem.likelihood)
            workers = problem.likelihood.workers
            model.sequence_threads = workers.limit // teams
            model.blocks = problem.likelihood.blocks
        return search(index, local.problem, part)

    with ThreadPoolExecutor(max_workers=teams) as pool:

        def jobs():
            for index in indices:
                part = replace(fit, attempts=[], diagnostics=[])
                yield part, pool.submit(run, index, part)

        # Bound outstanding work and publish diagnostics in tree order.
        source = jobs()
        pending = deque(islice(source, 2 * teams))
        try:
            while pending:
                part, job = pending.popleft()
                try:
                    limited |= job.result()
                finally:
                    fit.attempts.extend(part.attempts)
                    for message in part.diagnostics:
                        if message not in fit.diagnostics:
                            fit.diagnostics.append(message)
                pending.extend(islice(source, 1))
        finally:
            for _, job in pending:
                job.cancel()
    return limited


def profile_intervals(fit, problem, *, level=0.95, starts=3, maxiter=2000, seed=1):
    if not 0 < level < 1:
        raise ValueError("Interval level must be between zero and one.")
    if starts < 1:
        raise ValueError("Profile optimizer starts must be positive.")
    c = problem.chronology
    # An estimated zero variance is a nuisance boundary: the ordinary
    # chi-square profile reference is not justified there. With a *supplied*
    # strict clock and sequence observations, however, the rate variance is
    # fixed by the model and sequence sampling still identifies free ages.
    # Branch-only strict clocks have no sampling likelihood to profile.
    if fit.log_rate_sd == 0 and (
        problem.likelihood is None or problem.rate_variance_estimated
    ):
        fit.interval_status = "unavailable-strict-clock-limit"
        return
    lower, upper = fit.ages.copy(), fit.ages.copy()
    threshold = float(chi2.ppf(level, 1))
    baseline = problem.value_gradient(fit.parameters)[0]
    # One-sided bounds are reported as the feasible endpoint; they are not
    # falsely extrapolated beyond the hard calibration domain.
    # Propagating the chronology gives simultaneous feasible extrema. HiGHS'
    # feasibility tolerance can erase a gap of min_duration at these endpoints.
    feasible_ends = chronology_domain(c)
    if np.any(feasible_ends[0] > feasible_ends[1]):
        raise ValueError("Could not resolve the profile's feasible age domain.")
    isolated = _isolated_ages(c)
    check = _InteriorCheck(problem, fit, baseline, threshold)

    precondition = (
        check.active
        and problem.likelihood is not None
        and isolated[problem.free].all()
        and use_limited_memory(problem, len(fit.parameters) - 1)
    )

    def search(index, problem, fit):
        group = problem.free[index]
        boundary_limited = False
        reusable = bool(isolated[group]) and (
            check.active or (problem.likelihood is None and len(problem.free) == 1)
        )
        # A path owns its optimizer setup and cached feasible solutions.
        cache = {
            float(fit.ages[group]): (
                fit.ages.copy(),
                fit.parameters[len(problem.free) :].copy(),
                -threshold,
            )
        }

        fixed_profile = None
        geometry = None

        def evaluate(
            age,
            group=group,
            index=index,
            cache=cache,
            feasible_ends=feasible_ends,
            reusable=reusable,
            pilot=False,
        ):
            nonlocal fixed_profile, geometry
            if age in cache:
                return cache[age][2]
            initial, nuisance = _profile_initial(
                cache, age, group, feasible_ends, reusable
            )
            lo, hi = c.lower.copy(), c.upper.copy()
            lo[group] = hi[group] = age
            constrained = replace(c, lower=lo, upper=hi, initial=initial)
            if fixed_profile is not None:
                # Only fixed ages change. All remaining free constraints,
                # optimizer coordinates and seeded LP vertices stay the same.
                profile = copy(fixed_profile)
                profile.chronology = constrained
                profile.fixed = lo
            else:
                extra = {}
                if getattr(problem, "marginal", False):
                    extra["quadrature_points"] = problem.quadrature_points
                    extra["shared_structure"] = problem.shared_structure
                profile = type(problem)(
                    constrained,
                    rho=problem.rho,
                    likelihood=problem.likelihood,
                    rate_sd=problem.rate_sd,
                    **extra,
                )
                if reusable:
                    fixed_profile = profile
            start = np.concatenate([initial[profile.free], nuisance])
            if (
                reusable
                and geometry is None
                and (len(profile.free) or profile.likelihood is not None)
            ):
                geometry = SolverGeometry(profile)
                if precondition:
                    geometry.coordinates = ProfileCoordinates(
                        profile, geometry.bounds, start
                    )
            restart = None
            if (
                reusable
                and check.active
                and profile.likelihood is not None
                and not pilot
                and starts > 1
            ):
                restart = check.restart(profile, index, age)
            phase = "profile-proposal" if pilot else "profile"
            try:
                x, attempts = solve_problem(
                    profile,
                    starts=1 if pilot else starts,
                    maxiter=maxiter,
                    seed=seed,
                    initial_parameters=start,
                    profile_geometry=geometry,
                    profile_restart=restart,
                )
                _record_profile_attempts(
                    fit, attempts, c.groups[group], age * c.scale, phase=phase
                )
                if getattr(profile, "marginal", False):
                    from nwkit.radte_marginal import refine_quadrature

                    phase = "profile-quadrature"
                    profile, x, attempts = refine_quadrature(
                        profile, x, starts=starts, maxiter=maxiter, seed=seed
                    )
                    _record_profile_attempts(
                        fit, attempts, c.groups[group], age * c.scale, phase=phase
                    )
            except DatingOptimizationError as exc:
                _record_profile_attempts(
                    fit, exc.attempts, c.groups[group], age * c.scale, phase=phase
                )
                raise
            validate_profile_approximation(profile, x)
            if (
                type(profile) is DatingProblem
                and type(profile.likelihood) is SequenceLikelihood
            ):
                # In an exact native sequence fit solve_problem returns the
                # successful minimum, including its already evaluated score.
                value = min(a["objective"] for a in attempts if a["success"])
            else:
                value = profile.value_gradient(x)[0]
            delta = _profile_delta(
                problem, value, baseline, c.groups[group], age * c.scale
            )
            result = float(delta - threshold)
            cache[age] = (
                profile.unpack_ages(x).copy(),
                x[len(profile.free) :].copy(),
                result,
            )
            return result

        def difference(age, evaluate=evaluate, cache=cache, group=group):
            return _continue_profile(evaluate, age, cache, c.groups[group], c.scale)

        inside = partial(check.inside, index) if reusable and check.active else None
        pilot_enabled = (
            starts > 1
            and inside is not None
            and use_limited_memory(problem, len(fit.parameters) - 1)
        )
        center = float(fit.ages[group])
        for destination, extreme in zip((lower, upper), feasible_ends, strict=True):
            endpoint = float(extreme[group])
            if abs(endpoint - center) < 1e-9:
                root = None
            elif pilot_enabled:
                root = _verified_endpoint(
                    center, endpoint, difference, inside, evaluate, cache
                )
            else:
                root = _scan_endpoint(center, endpoint, difference, inside)
            if root is None:
                boundary_limited = True
                root = endpoint
            destination[group] = root
        return boundary_limited

    teams = _profile_teams(problem, fit, isolated)
    boundary_limited = _profile_searches(fit, problem, search, teams)
    fit.interval_lower, fit.interval_upper = lower, upper
    fit.interval_status = "conditional-profile"
    if boundary_limited:
        fit.interval_status += "-calibration-limited"


def _branch_bootstrap_lengths(chronology, rng, durations, fit, rho):
    values = {chronology.gene: rng.normal(0, fit.log_rate_sd)}
    lengths = []
    for index, node in enumerate(chronology.edges):
        values[node] = rho * values[node.up] + rng.normal(
            0, fit.log_rate_sd * np.sqrt(1 - rho**2)
        )
        lengths.append(
            durations[index]
            * chronology.scale
            * np.exp(fit.log_rate_mean + values[node])
        )
    return lengths


def _fit_bootstrap_ages(
    likelihood, chronology, original, *, marginal, maxiter, **options
):
    # A replicate may own a temporary IQ-TREE directory and a live worker.
    try:
        initial_lengths = getattr(likelihood, "initial_lengths", original)
        if likelihood is not None and getattr(likelihood, "fit_settings", {}):
            from nwkit.radte_sequence_fit import fit_sequence_model

            fit_sequence_model(
                likelihood, original, maxiter=maxiter, **likelihood.fit_settings
            )
            initial_lengths = getattr(likelihood, "initial_lengths", original)
        dated_likelihood = likelihood
        if marginal:
            from nwkit.radte_sequence import build_quadratic

            dated_likelihood = build_quadratic(likelihood, initial_lengths, maxiter)
        sample, sample_problem = fit_dates(
            chronology,
            likelihood=dated_likelihood,
            maxiter=maxiter,
            inference="marginal" if marginal else "joint-map",
            **options,
        )
        if marginal and not all(
            check[0] for check in sample_problem.approximation_checks(sample.parameters)
        ):
            raise ValueError(
                "Bootstrap quadratic approximation failed exact validation."
            )
        return sample.ages, None
    except (ValueError, FloatingPointError) as exc:
        return None, str(exc)
    finally:
        if hasattr(likelihood, "close"):
            likelihood.close()


def _dating_bootstrap_draw(task, *, chronology, fit_ages, fit_sites, seed):
    replicate, data = task
    if fit_sites is None:
        for node, length in zip(chronology.edges, data, strict=True):
            node.dist = length
        likelihood = None
    else:
        likelihood = fit_sites(data)
    return fit_ages(likelihood, seed=seed + replicate + 1)


def bootstrap_intervals(
    fit,
    problem,
    *,
    replicates=100,
    level=0.95,
    rho=0,
    starts=1,
    maxiter=2000,
    seed=1,
    rate_sd=None,
    workers=1,
):
    validate_bootstrap_workers(workers)
    if replicates < 20:
        raise ValueError("Bootstrap intervals require at least 20 replicates.")
    if not 0 < level < 1:
        raise ValueError("Interval level must be between zero and one.")
    c = problem.chronology
    exact = getattr(problem.likelihood, "exact", problem.likelihood)
    if problem.likelihood is None and fit.log_rate_sd == 0:
        fit.interval_status = "unavailable-strict-clock-limit"
        return
    if problem.likelihood is not None and exact is None:
        raise ValueError(
            "Sequence bootstrap requires the original alignment, not only its likelihood summary."
        )
    rng = np.random.default_rng(seed)
    original = np.array([n.dist for n in c.edges])
    fit_ages = partial(
        _fit_bootstrap_ages,
        chronology=c,
        original=original,
        marginal=getattr(problem, "marginal", False),
        maxiter=maxiter,
        rho=rho,
        rate_sd=rate_sd,
        starts=starts,
    )
    try:
        if exact is not None and workers == 1:
            results = [
                fit_ages(exact.bootstrap(rng), seed=seed + draw + 1)
                for draw in range(replicates)
            ]
        else:
            if exact is None:
                durations = c.durations(fit.ages)
                draws = (
                    _branch_bootstrap_lengths(c, rng, durations, fit, rho)
                    for _ in range(replicates)
                )
                fit_sites = None
            else:
                count, fit_sites = exact.bootstrap_sampler()
                draws = (rng.integers(0, count, count) for _ in range(replicates))
            results = list(
                bootstrap_map(
                    partial(
                        _dating_bootstrap_draw,
                        chronology=c,
                        fit_ages=fit_ages,
                        fit_sites=fit_sites,
                        seed=seed,
                    ),
                    enumerate(draws),
                    workers=workers,
                    replicates=replicates,
                )
            )
    finally:
        for node, length in zip(c.edges, original, strict=True):
            node.dist = length
    samples = [ages for ages, error in results if error is None]
    failures = [error for _, error in results if error is not None]
    fit.diagnostics.append(f"bootstrap_successes={len(samples)}/{replicates}")
    if failures:
        fit.diagnostics.append("bootstrap_first_failure=" + failures[0])
    if len(samples) < max(20, int(np.ceil(0.9 * replicates))):
        fit.interval_status = "unavailable-too-many-bootstrap-failures"
        return
    fit.samples = np.asarray(samples)
    tail = (1 - level) / 2
    fit.interval_lower, fit.interval_upper = np.quantile(
        fit.samples, [tail, 1 - tail], axis=0
    )
    fit.interval_status = (
        "site-bootstrap" if exact else "conditional-parametric-rate-bootstrap"
    )

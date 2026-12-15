"""Native shared-age relaxed clocks, with explicit conditional inference.

Tree-only mode integrates Gaussian log rates analytically and profiles their
mean/variance. Sequence mode fits a penalized likelihood conditional on the
tree-only estimate of rate variance (an empirical-Bayes MAP, not MCMC).
"""

from copy import copy
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, linprog, minimize
from scipy.stats import norm

from nwkit.radte_large import AgeCoordinates, use_limited_memory


@dataclass
class DatingFit:
    ages: np.ndarray
    rates: np.ndarray
    log_rate_mean: float
    log_rate_sd: float
    objective: float
    parameters: np.ndarray
    converged: bool
    attempts: list[dict]
    diagnostics: list[str] = field(default_factory=list)
    interval_lower: np.ndarray | None = None
    interval_upper: np.ndarray | None = None
    interval_status: str = "not-requested"
    samples: np.ndarray | None = None
    sample_ids: list[int] | None = None
    sample_presence: np.ndarray | None = None
    sample_clade_presence: np.ndarray | None = None
    ensemble_metadata: dict | None = None
    conditional_intervals: list[dict] = field(default_factory=list)
    calibration_profile: list[dict] = field(default_factory=list)


def rate_precision(chronology, rho=0.0):
    """Stationary Gaussian AR(1) on log rates; integrate the root's rate.

    rho=0 gives independent lognormal branch rates. For rho>0, correlation
    decays per gene-tree edge (not per unit time). No rates are shared by species.
    """
    count = len(chronology.edges)
    if not 0 <= rho < 1:
        raise ValueError("Rate correlation must satisfy 0 <= rho < 1.")
    if rho == 0:
        return sparse.eye(count, format="csr"), 0.0
    positions = {n: i + 1 for i, n in enumerate(chronology.edges)}
    positions[chronology.gene] = 0
    diagonal = np.zeros(count + 1)
    diagonal[0] = 1
    rows, cols, values = [], [], []
    innovation = 1 - rho**2
    for node in chronology.edges:
        i, p = positions[node], positions[node.up]
        diagonal[i] += 1 / innovation
        diagonal[p] += rho**2 / innovation
        rows.extend([i, p])
        cols.extend([p, i])
        values.extend([-rho / innovation] * 2)
    rows.extend(range(count + 1))
    cols.extend(range(count + 1))
    values.extend(diagonal)
    full = sparse.csr_matrix((values, (rows, cols)), shape=(count + 1, count + 1))
    qroot = full[1:, :1]
    precision = full[1:, 1:] - qroot @ qroot.T / diagonal[0]
    logdet = count * np.log(innovation) + np.log(diagonal[0])
    return precision.tocsr(), float(logdet)


def _marginal_rate_precision(precision, logdet, observed, missing):
    """Eliminate the unobserved rates using their small precision block."""
    retained = precision[observed][:, observed]
    eliminated = precision[missing][:, missing].toarray()
    cross = precision[observed][:, missing].tocoo()
    # Only direct precision neighbors can fill in during elimination.
    neighbors, rows = np.unique(cross.row, return_inverse=True)
    if len(neighbors):
        coupling = np.zeros((len(neighbors), len(missing)))
        coupling[rows, cross.col] = cross.data
        update = coupling @ np.linalg.solve(eliminated, coupling.T)
        retained -= sparse.csr_matrix(
            (
                update.ravel(),
                (
                    np.repeat(neighbors, len(neighbors)),
                    np.tile(neighbors, len(neighbors)),
                ),
            ),
            shape=retained.shape,
        )
    # det(Q) = det(Q_missing) * det(Q_marginal).
    return retained, logdet + float(np.linalg.slogdet(eliminated)[1])


class DatingProblem:
    def __init__(
        self,
        chronology,
        *,
        rho=0.0,
        likelihood=None,
        rate_sd=None,
        omit_root_observations=False,
    ):
        self.chronology = chronology
        self.rho = rho
        is_free = chronology.upper > chronology.lower
        self.free = np.flatnonzero(is_free)
        self.fixed = chronology.lower.copy()
        self.precision, self.logdet = rate_precision(chronology, rho)
        self.observation_indices = np.arange(len(chronology.edges))
        self._omit_root = omit_root_observations
        if omit_root_observations:
            missing = np.array(
                [
                    i
                    for i, node in enumerate(chronology.edges)
                    if node.up is chronology.gene
                ],
                dtype=int,
            )
            observed = np.ones(len(chronology.edges), dtype=bool)
            observed[missing] = False
            self.observation_indices = np.flatnonzero(observed)
            self.precision, self.logdet = _marginal_rate_precision(
                self.precision, self.logdet, self.observation_indices, missing
            )
        self.ones = np.ones(len(self.observation_indices))
        self.qones = self.precision @ self.ones
        self.mean_precision = self.ones @ self.qones
        self.observed = np.array([n.dist for n in chronology.edges], dtype=float)
        self.log_observed = np.log(self.observed)
        self.likelihood = likelihood
        self.rate_sd = rate_sd
        self.rate_variance_estimated = rate_sd is None
        self.age_design = sparse.coo_matrix(
            (
                np.tile([1.0, -1.0], len(chronology.edges)),
                (
                    np.repeat(np.arange(len(chronology.edges)), 2),
                    np.column_stack([chronology.parent, chronology.child]).ravel(),
                ),
            ),
            shape=(len(chronology.edges), len(chronology.groups)),
        ).tocsr()
        self.constraints = sparse.coo_matrix(
            (
                np.tile([1.0, -1.0], len(chronology.constraint_parent)),
                (
                    np.repeat(np.arange(len(chronology.constraint_parent)), 2),
                    np.column_stack(
                        [chronology.constraint_parent, chronology.constraint_child]
                    ).ravel(),
                ),
            ),
            shape=(len(chronology.constraint_parent), len(chronology.groups)),
        ).tocsr()
        self.free_design = self.age_design[:, self.free]
        self.age_gradient_design = self.free_design.T
        self.observation_gradient_design = (
            self.free_design[self.observation_indices].T
            if omit_root_observations
            else self.age_gradient_design
        )

        # The joint sequence likelihood can have its optimum at zero duration.
        # A fixed endpoint lets us enforce the gap as a box bound, even when
        # SLSQP's linear constraint tolerance is as large as the gap itself.
        parent, child = chronology.constraint_parent, chronology.constraint_child
        parent_free, child_free = is_free[parent], is_free[child]
        tighten_lower = parent_free & ~child_free
        tighten_upper = child_free & ~parent_free
        if likelihood is None or getattr(self, "marginal", False):
            # Keep the original gene-edge constraints for log-duration fits.
            # Only calibration gaps lack a corresponding likelihood term.
            gene_edges = set(zip(chronology.parent, chronology.child, strict=True))
            calibration_only = np.array(
                [pair not in gene_edges for pair in zip(parent, child, strict=True)],
                dtype=bool,
            )
            tighten_lower &= calibration_only
            tighten_upper &= calibration_only
        lower, upper = chronology.lower.copy(), chronology.upper.copy()
        np.maximum.at(
            lower,
            parent[tighten_lower],
            self.fixed[child[tighten_lower]] + chronology.min_duration,
        )
        np.minimum.at(
            upper,
            child[tighten_upper],
            self.fixed[parent[tighten_upper]] - chronology.min_duration,
        )
        self.age_lower, self.age_upper = lower[self.free], upper[self.free]
        active = (parent_free | child_free) & ~(tighten_lower | tighten_upper)
        # Redundant rows can stall SLSQP near a calibration boundary. Keep
        # the full graph in self.constraints for independent final checks.
        active &= lower[parent] - upper[child] < chronology.min_duration
        fixed_ages = self.fixed.copy()
        fixed_ages[self.free] = 0
        self.free_constraints = self.constraints[active][:, self.free]
        self.constraint_lower = (
            chronology.min_duration - self.constraints[active] @ fixed_ages
        )

    def unpack_ages(self, x):
        ages = self.fixed.copy()
        ages[self.free] = x[: len(self.free)]
        return ages

    def branch_statistics(self, ages):
        duration = self.chronology.durations(ages)
        return (duration, *self._log_rate_statistics(duration))

    def _log_rate_statistics(self, duration):
        log_rates = self.log_observed - np.log(duration)
        if self._omit_root:
            log_rates = log_rates[self.observation_indices]
        mean = float(self.qones @ log_rates / self.mean_precision)
        residual = log_rates - mean
        qres = self.precision @ residual if self.rho else residual
        sse = float(residual @ qres)
        return mean, residual, qres, max(0.0, sse)

    def value(self, x):
        return self._value_gradient(x, derivatives=False)[0]

    def value_gradient(self, x):
        return self._value_gradient(x, derivatives=True)

    def _value_gradient(self, x, *, derivatives):
        ages = self.unpack_ages(x)
        duration = self.chronology.durations(ages)
        if np.any(duration <= 0):
            # SLSQP can evaluate outside its linear feasible region. A smooth
            # exterior penalty guides it back; it can never pass final QA.
            violation = np.minimum(duration - self.chronology.min_duration, 0)
            grad = np.zeros_like(x)
            grad[: len(self.free)] = self.age_gradient_design @ (2e12 * violation)
            return float(1e12 * (1 + violation @ violation)), grad
        if self.likelihood is None:
            _, _, qres, sse = self._log_rate_statistics(duration)
            if not derivatives:
                return 0.5 * sse, None
            if self._omit_root:
                duration = duration[self.observation_indices]
            gradient = self.observation_gradient_design @ (-qres / duration)
            # Profiling the normal mean and variance makes minimizing SSE
            # equivalent to maximizing the marginal log-rate likelihood.
            return 0.5 * sse, np.asarray(gradient)
        offset = len(self.free)
        mu = x[offset]
        deviations = x[offset + 1 :] if self.rate_sd > 0 else np.zeros_like(duration)
        lengths = np.exp(mu + deviations) * duration
        if not derivatives and hasattr(self.likelihood, "value"):
            nll = self.likelihood.value(lengths)
            if self.rate_sd > 0:
                prior_gradient = self.precision @ deviations / self.rate_sd**2
                nll += 0.5 * deviations @ prior_gradient
            return float(nll), None
        nll, branch_gradient = self.likelihood.value_gradient(lengths)
        log_length_gradient = branch_gradient * lengths
        age_gradient = self.age_gradient_design @ (log_length_gradient / duration)
        if self.rate_sd > 0:
            prior_gradient = self.precision @ deviations / self.rate_sd**2
            nll += 0.5 * deviations @ prior_gradient
            gradient = np.concatenate(
                [
                    age_gradient,
                    [log_length_gradient.sum()],
                    log_length_gradient + prior_gradient,
                ]
            )
        else:
            gradient = np.concatenate([age_gradient, [log_length_gradient.sum()]])
        return float(nll), gradient

    def bounds_and_constraint(self):
        lower = self.age_lower.tolist()
        upper = self.age_upper.tolist()
        extras = 0
        if self.likelihood is not None:
            # Bounds protect exponentials, not time calibration semantics.
            lower.append(-30.0)
            upper.append(30.0)
            extras = 1
            if self.rate_sd > 0:
                lower.extend([-30.0] * len(self.observed))
                upper.extend([30.0] * len(self.observed))
                extras += len(self.observed)
        matrix = self.free_constraints
        if extras:
            matrix = sparse.hstack(
                [matrix, sparse.csr_matrix((len(self.constraint_lower), extras))],
                format="csr",
            )
        if not use_limited_memory(self, len(lower)):
            matrix = matrix.toarray()
        constraint = LinearConstraint(matrix, self.constraint_lower, np.inf)
        return Bounds(lower, upper), constraint

    def initial_parameters(self, initial_ages=None):
        ages = self.chronology.initial if initial_ages is None else initial_ages
        x = ages[self.free]
        if self.likelihood is not None:
            duration, mu, residual, _, _ = self.branch_statistics(ages)
            x = np.concatenate([x, [mu], residual if self.rate_sd > 0 else []])
        return x

    def feasible(self, x):
        ages = self.unpack_ages(x)
        c = self.chronology
        return (
            np.isfinite(x).all()
            and np.all(ages >= c.lower - 1e-10)
            and np.all(ages <= c.upper + 1e-10)
            and np.all(self.constraints @ ages >= c.min_duration * 0.5)
        )

    def posterior_rates(self, x):
        offset = len(self.free)
        deviations = (
            x[offset + 1 :] if self.rate_sd > 0 else np.zeros(len(self.observed))
        )
        return np.exp(x[offset] + deviations)


class DatingOptimizationError(ValueError):
    """Numerical solver failure with the complete attempted fits attached."""

    def __init__(self, message, attempts):
        super().__init__(message)
        self.attempts = attempts


@lru_cache(maxsize=32)
def _single_age_vertex(direction, lower, upper, coefficients, limits):
    """Reuse scalar LP endpoints for identical chronology constraints across refits.

    A positive rescaling of the objective cannot change which endpoint is
    selected. Keep HiGHS for the endpoint itself, including its treatment of
    minimum-duration gaps close to feasibility tolerance.
    """
    result = linprog(
        [direction],
        A_ub=-np.asarray(coefficients)[:, None],
        b_ub=-np.asarray(limits),
        bounds=[(lower, upper)],
        method="highs",
    )
    return float(result.x[0]) if result.success else None


def _age_start_vertex(problem, bounds, direction):
    lower, upper = bounds.lb[: len(direction)], bounds.ub[: len(direction)]
    if not len(problem.constraint_lower):
        # Independent box bounds need no LP, including in worker threads.
        return np.where(direction < 0, upper, lower)
    if len(direction) == 1 and direction[0] != 0:
        return _single_age_vertex(
            float(np.sign(direction[0])),
            lower[0],
            upper[0],
            tuple(problem.free_constraints.toarray().ravel()),
            tuple(problem.constraint_lower),
        )
    result = linprog(
        direction,
        A_ub=-problem.free_constraints,
        b_ub=-problem.constraint_lower,
        bounds=list(zip(lower, upper, strict=True)),
        method="highs",
    )
    return result.x if result.success else None


class SolverGeometry:
    """Reusable solver inputs while the free variables and constraints stay fixed."""

    def __init__(self, problem, *, reuse=True):
        self.bounds, self.constraint = problem.bounds_and_constraint()
        self.coordinates = None
        self.vertices: dict[bytes, np.ndarray | float | None] | None = (
            {} if reuse else None
        )

    def axes(self, problem):
        if not use_limited_memory(problem, len(self.bounds.lb)):
            return None
        if self.coordinates is None:
            self.coordinates = AgeCoordinates(problem, self.bounds)
        # The constraint graph and scaling are constant, the objective isn't.
        result = copy(self.coordinates)
        result.problem = problem
        return result

    def vertex(self, problem, direction):
        if self.vertices is None:
            return _age_start_vertex(problem, self.bounds, direction)
        key = direction.tobytes()
        if key not in self.vertices:
            self.vertices[key] = _age_start_vertex(problem, self.bounds, direction)
        return self.vertices[key]

    def start(self, problem, x0, attempt, rng, profile_restart):
        # Preserve the requested start count and seeded perturbations. In
        # a sequence profile the second start can follow the fitted lengths.
        start = (
            profile_restart if attempt == 1 and profile_restart is not None else x0
        ).copy()
        if attempt and len(problem.free):
            direction = rng.normal(size=len(problem.free))
            vertex = self.vertex(problem, direction)
            if vertex is not None:
                start[: len(problem.free)] = (
                    0.7 * start[: len(problem.free)] + 0.3 * vertex
                )
        if (
            attempt
            and problem.likelihood is not None
            and not getattr(problem, "marginal", False)
            and problem.rate_sd > 0
        ):
            start[len(problem.free) + 1 :] += rng.normal(0, 0.1, len(problem.observed))
        return start


def solve_problem(
    problem,
    *,
    starts=3,
    maxiter=2000,
    seed=1,
    initial=None,
    initial_parameters=None,
    profile_geometry=None,
    profile_restart=None,
):
    if starts < 1 or maxiter < 1:
        raise ValueError("Optimizer starts and max iterations must be positive.")
    x0 = (
        problem.initial_parameters(initial)
        if initial_parameters is None
        else initial_parameters.copy()
    )
    if len(x0) == 0:
        if not problem.feasible(x0):
            raise DatingOptimizationError(
                "Dating optimization failed; fixed ages violate chronology constraints.",
                [],
            )
        objective = problem.value_gradient(x0)[0]
        if not np.isfinite(objective):
            raise DatingOptimizationError(
                "Dating optimization failed; fixed ages give a non-finite objective.",
                [],
            )
        return x0, [dict(success=True, objective=objective, iterations=0)]
    geometry = (
        profile_geometry
        if profile_geometry is not None
        else SolverGeometry(problem, reuse=False)
    )
    bounds, constraint = geometry.bounds, geometry.constraint
    if np.any(bounds.lb > bounds.ub):
        raise DatingOptimizationError(
            "Dating optimization failed; fixed ages leave conflicting bounds.", []
        )
    coordinates = geometry.axes(problem)
    if (
        coordinates is not None
        and initial_parameters is None
        and problem.likelihood is not None
        and len(problem.free)
    ):
        x0 = coordinates.interior_start(x0)
    rng = np.random.default_rng(seed)
    attempts, solutions = [], []
    for attempt in range(starts):
        start = geometry.start(problem, x0, attempt, rng, profile_restart)
        if coordinates is not None:
            result = coordinates.minimize(start, maxiter)
        else:
            # SLSQP requests a score first and derivatives only after accepting
            # a line-search trial. Do not demand unused IQ2MC derivatives at
            # rejected trial points, where they may be numerically undefined.
            separate_score = hasattr(problem.likelihood, "value") and not getattr(
                problem, "marginal", False
            )
            result = minimize(
                problem.value if separate_score else problem.value_gradient,
                start,
                jac=(lambda x: problem.value_gradient(x)[1])
                if separate_score
                else True,
                method="SLSQP",
                bounds=bounds,
                constraints=[constraint] if constraint.A.shape[0] else [],
                options={"maxiter": maxiter, "ftol": 1e-10},
            )
        message = str(result.message)
        success = bool(result.success)
        if success and not np.isfinite(result.fun):
            success = False
            message += " (rejected by RADTE: non-finite objective)"
        elif success and not problem.feasible(result.x):
            success = False
            message += " (rejected by RADTE: chronology constraints violated)"
        attempts.append(
            dict(
                success=success,
                objective=float(result.fun),
                iterations=int(getattr(result, "nit", 0)),
                message=message,
            )
        )
        if coordinates is not None:
            attempts[-1]["solver"] = "L-BFGS-B"
        if success:
            solutions.append(result)
    if not solutions:
        raise DatingOptimizationError(
            "Dating optimization failed; no constraints were dropped. "
            + "; ".join(str(a.get("message", "")) for a in attempts),
            attempts,
        )
    best = min(solutions, key=lambda res: res.fun)
    best = _checked_zero_variance_boundary(
        problem, best, bounds, constraint, maxiter, attempts
    )
    close = [
        res
        for res in solutions
        if abs(res.fun - best.fun) < 1e-7 * max(1, abs(best.fun))
    ]
    if any(
        np.max(abs(res.x[: len(problem.free)] - best.x[: len(problem.free)]), initial=0)
        > 1e-3
        for res in close
    ):
        attempts.append(
            dict(
                success=True,
                objective=float(best.fun),
                iterations=0,
                nonunique_age_solution=True,
            )
        )
    return best.x, attempts


def _checked_zero_variance_boundary(
    problem, best, bounds, constraint, maxiter, attempts
):
    """Resolve a numerically tied marginal variance using its exact boundary."""
    if (
        not getattr(problem, "marginal", False)
        or problem.fixed_sd is not None
        or best.x[-1] == 0
    ):
        return best
    point = best.x.copy()
    point[-1] = 0.0
    tolerance = 16 * np.finfo(float).eps * max(1.0, abs(best.fun))
    if problem.value_gradient(point)[0] > best.fun + tolerance:
        return best
    upper = bounds.ub.copy()
    upper[-1] = 0.0
    boundary = minimize(
        problem.value_gradient,
        point,
        jac=True,
        method="SLSQP",
        bounds=Bounds(bounds.lb.copy(), upper),
        constraints=[constraint] if constraint.A.shape[0] else [],
        options={"maxiter": maxiter, "ftol": 1e-10},
    )
    accepted = bool(
        boundary.success
        and problem.feasible(boundary.x)
        and np.isfinite(boundary.fun)
        and boundary.fun <= best.fun + tolerance
        and problem.value_gradient(boundary.x)[1][-1] >= 0
    )
    attempts.append(
        dict(
            success=accepted,
            objective=float(boundary.fun),
            iterations=int(boundary.nit),
            message="Checked zero-variance boundary: " + str(boundary.message),
        )
    )
    return boundary if accepted else best


def solution_diagnostics(problem, x, ages, attempts, starts):
    chronology = problem.chronology
    diagnostics = []
    values = [a["objective"] for a in attempts[-starts:] if a["success"]]
    if len(values) > 1 and max(values) - min(values) > 1e-4 * max(1, abs(min(values))):
        diagnostics.append("multiple_local_optima")
    if any(a.get("nonunique_age_solution", False) for a in attempts):
        diagnostics.append("nonunique_age_optimum")
    positive = ages > 0
    scale_lower = max(
        float(np.max(chronology.lower[positive] / ages[positive])),
        float(np.max(chronology.min_duration / (problem.constraints @ ages))),
    )
    scale_upper = float(np.min(chronology.upper[positive] / ages[positive]))
    if (
        scale_lower <= 1 + 1e-7
        and scale_upper >= 1 - 1e-7
        and scale_upper - scale_lower > 1e-6
    ):
        diagnostics.append("absolute_age_scale_unidentified_within_hard_bounds")
    offset = len(problem.free)
    if len(x) > offset:
        numerical_bounds, _ = problem.bounds_and_constraint()
        lower_active = x[offset:] - numerical_bounds.lb[offset:] < 1e-5
        if getattr(problem, "marginal", False) and problem.rate_sd is None:
            lower_active[-1] = False  # Zero variance is a scientific boundary.
        if np.any(lower_active) or np.any(
            numerical_bounds.ub[offset:] - x[offset:] < 1e-5
        ):
            diagnostics.append("nuisance_parameter_at_numerical_bound")
    return diagnostics


def _sequence_initial_ages(chronology, ages, *, marginal, has_free_ages):
    if (
        not marginal
        and has_free_ages
        and np.any(chronology.durations(ages) <= 2 * chronology.min_duration)
        and not np.array_equal(ages, chronology.initial)
    ):
        # A branch-only warm start can collapse an edge against its time
        # constraint. Initializing log rates there gives enormous age
        # gradients and can make SLSQP report incompatible constraints even
        # though the chronology is feasible. Start the exact sequence fit
        # from the existing feasible interior instead. The objective,
        # fitted rate SD, allowed ages and final minimum duration are unchanged.
        return chronology.initial
    return ages


def fit_dates(
    chronology,
    *,
    rho=0.0,
    likelihood=None,
    rate_sd=None,
    starts=3,
    maxiter=2000,
    seed=1,
    inference="auto",
):
    from nwkit.radte_sequence import QuadraticLikelihood

    if inference not in {"auto", "marginal", "joint-map"}:
        raise ValueError("Inference must be auto, marginal, or joint-map.")
    if (
        likelihood is not None
        and inference == "marginal"
        and not isinstance(likelihood, QuadraticLikelihood)
    ):
        raise ValueError(
            "Marginal sequence inference requires a validated quadratic likelihood."
        )
    omit_root = likelihood is not None and len(chronology.edges) > 2
    if likelihood is not None and len(chronology.edges) == 2 and rate_sd is None:
        raise ValueError(
            "Two-tip sequence dating cannot estimate rate variance; supply --rate-sd."
        )
    branch_problem = DatingProblem(
        chronology, rho=rho, rate_sd=rate_sd, omit_root_observations=omit_root
    )
    reference_likelihood = getattr(likelihood, "exact", likelihood)
    if isinstance(likelihood, QuadraticLikelihood):
        # Use the same identifiable ML lengths before and after serialization.
        # The root split is unobserved and omitted from variance estimation.
        multiplicity = np.bincount(likelihood.mapping)
        branch_problem.observed = (
            np.exp(likelihood.center[likelihood.mapping])
            / multiplicity[likelihood.mapping]
        )
        branch_problem.log_observed = np.log(branch_problem.observed)
    elif hasattr(reference_likelihood, "initial_lengths"):
        branch_problem.observed = reference_likelihood.initial_lengths.copy()
        branch_problem.log_observed = np.log(branch_problem.observed)
    x, attempts = solve_problem(
        branch_problem, starts=starts, maxiter=maxiter, seed=seed
    )
    final_attempts = attempts
    for attempt in attempts:
        attempt["phase"] = "branch-initialization" if likelihood else "inference"
    ages = branch_problem.unpack_ages(x)
    duration, mu, _, _, sse = branch_problem.branch_statistics(ages)
    inferred_sd = float(np.sqrt(sse / len(branch_problem.observation_indices)))
    sd = inferred_sd if rate_sd is None else float(rate_sd)
    if not np.isfinite(sd) or sd < 0:
        raise ValueError("--rate-sd must be finite and nonnegative.")
    if likelihood is None and rate_sd == 0 and inferred_sd >= 1e-7:
        raise ValueError(
            "--rate-sd 0 is incompatible with the input branch lengths: "
            "no strict-clock fit satisfies the chronology constraints."
        )
    problem = branch_problem
    diagnostics = []
    if likelihood is None and rate_sd is not None:
        diagnostics.append("rate_sd_changes_uncertainty_only_in_tree_mode")
    if sd < 1e-7:
        sd = 0.0
        diagnostics.append("strict_clock_limit")
    objective = 0.5 * sse
    rates = branch_problem.observed / duration
    if likelihood is not None:
        marginal = (
            isinstance(likelihood, QuadraticLikelihood) and inference != "joint-map"
        )
        if marginal:
            from nwkit.radte_marginal import MarginalDatingProblem

            problem = MarginalDatingProblem(
                chronology, rho=rho, likelihood=likelihood, rate_sd=rate_sd
            )
        else:
            problem = DatingProblem(
                chronology, rho=rho, likelihood=likelihood, rate_sd=sd
            )
        sequence_initial = _sequence_initial_ages(
            chronology, ages, marginal=marginal, has_free_ages=bool(len(problem.free))
        )
        if sequence_initial is not ages:
            diagnostics.append("sequence_initial_ages_reset_from_duration_boundary")
        x, sequence_attempts = solve_problem(
            problem, starts=starts, maxiter=maxiter, seed=seed, initial=sequence_initial
        )
        final_attempts = sequence_attempts
        for attempt in sequence_attempts:
            attempt["phase"] = "inference"
        attempts.extend(sequence_attempts)
        if marginal:
            from nwkit.radte_marginal import refine_quadrature

            problem, x, quadrature_attempts = refine_quadrature(
                problem, x, starts=starts, maxiter=maxiter, seed=seed
            )
            for attempt in quadrature_attempts:
                attempt["phase"] = "quadrature-refinement"
            if quadrature_attempts:
                final_attempts = quadrature_attempts
            attempts.extend(quadrature_attempts)
        ages = problem.unpack_ages(x)
        mu = float(x[len(problem.free)])
        if marginal:
            sd = float(np.sqrt(x[-1])) if rate_sd is None else float(rate_sd)
        rates = problem.posterior_rates(x)
        objective = problem.value_gradient(x)[0]
        diagnostics.append(
            "sequence_rates_marginalized"
            if marginal
            else "sequence_map_conditional_on_rate_variance_and_substitution_model"
        )
    else:
        diagnostics.append("conditional_on_input_branch_lengths_and_root_split")
    diagnostics.extend(solution_diagnostics(problem, x, ages, final_attempts, starts))
    if getattr(problem, "marginal", False) and rate_sd is None:
        diagnostics.append("marginal_variance_coordinate=variance")
        if sd == 0:
            diagnostics.append("estimated_rate_variance_at_zero_boundary")
    if sd > 1e-7 and "strict_clock_limit" in diagnostics:
        diagnostics.remove("strict_clock_limit")
    fit = DatingFit(
        ages,
        rates / chronology.scale,
        mu - np.log(chronology.scale),
        sd,
        objective,
        x,
        True,
        attempts,
        diagnostics,
    )
    # The exact sequence problem receives the fitted SD as a numerical input;
    # retain whether that input was estimated or supplied by the caller.
    problem.rate_variance_estimated = rate_sd is None
    return fit, problem


def curvature_covariance(fit, problem, level=0.95):
    """Return the free-age covariance, retaining all nuisance directions.

    Unavailable curvature and fixed ages set the interval status and return None.
    """
    if not 0 < level < 1:
        raise ValueError("Interval level must be between zero and one.")
    fit.interval_lower = fit.interval_upper = None
    c = problem.chronology
    lower, upper = fit.ages.copy(), fit.ages.copy()
    if len(problem.free) == 0:
        fit.interval_lower, fit.interval_upper = lower, upper
        fit.interval_status = "fixed-ages"
        return
    x = fit.parameters
    age = fit.ages[problem.free]
    if (
        getattr(problem, "marginal", False)
        and problem.rate_variance_estimated
        and fit.log_rate_sd == 0
    ):
        fit.interval_status = "unavailable-estimated-zero-rate-variance"
        return
    numerical_bounds, _ = problem.bounds_and_constraint()
    lower_distance = x - numerical_bounds.lb
    variance_coordinate = (
        getattr(problem, "marginal", False) and problem.rate_variance_estimated
    )
    if variance_coordinate:
        # A fixed absolute tolerance in variance units would classify every
        # small positive SD as an active constraint after reparameterization.
        lower_distance[-1] = np.inf
    if (
        np.any(age - c.lower[problem.free] < 1e-5)
        or np.any(c.upper[problem.free] - age < 1e-5)
        or np.any(problem.constraints @ fit.ages < 1e-5)
        or np.any(lower_distance < 1e-5)
        or np.any(numerical_bounds.ub - x < 1e-5)
    ):
        fit.interval_status = "unavailable-active-bound-use-profile-or-bootstrap"
        return
    if fit.log_rate_sd == 0:
        fit.interval_status = "unavailable-strict-clock-limit"
        return
    if len(x) > 600:
        fit.interval_status = "unavailable-dense-hessian-limit-use-bootstrap"
        return
    hessian = np.empty((len(x), len(x)))
    for j in range(len(x)):
        step = 1e-5 * max(1.0, abs(x[j]))
        if variance_coordinate and j == len(x) - 1:
            step = min(step, x[j] / 4)
        plus, minus = x.copy(), x.copy()
        plus[j] += step
        minus[j] -= step
        if (
            not problem.feasible(plus)
            or not problem.feasible(minus)
            or np.any(minus < numerical_bounds.lb)
            or np.any(plus > numerical_bounds.ub)
        ):
            fit.interval_status = "unavailable-near-constraint"
            return
        hessian[:, j] = (
            problem.value_gradient(plus)[1] - problem.value_gradient(minus)[1]
        ) / (2 * step)
    hessian = (hessian + hessian.T) / 2
    if problem.likelihood is None:
        hessian /= fit.log_rate_sd**2
    eigen = np.linalg.eigvalsh(hessian)
    if eigen[0] <= max(1e-10, eigen[-1] * 1e-10):
        fit.interval_status = "unavailable-unidentified-or-nonpositive-curvature"
        return
    return np.linalg.inv(hessian)[: len(problem.free), : len(problem.free)]


def laplace_intervals(fit, problem, level=0.95):
    """Unadjusted Gaussian curvature intervals, conditional on the fitted model."""
    covariance = curvature_covariance(fit, problem, level)
    if covariance is None:
        return
    c = problem.chronology
    lower, upper = fit.ages.copy(), fit.ages.copy()
    widths = norm.ppf((1 + level) / 2) * np.sqrt(np.diag(covariance))
    lower[problem.free] -= widths
    upper[problem.free] += widths
    if np.any(lower < c.lower) or np.any(upper > c.upper):
        fit.interval_status = "unavailable-gaussian-interval-crosses-bound"
        return
    fit.interval_lower, fit.interval_upper = lower, upper
    fit.interval_status = (
        "conditional-laplace" if problem.likelihood else "conditional-profile-curvature"
    )
    if problem.rate_variance_estimated:
        fit.diagnostics.append("unadjusted_curvature_with_estimated_rate_variance")

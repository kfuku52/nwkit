"""Linear-storage coordinates for large native dating optimizations."""

from graphlib import TopologicalSorter

import numpy as np
from scipy.optimize import Bounds, minimize
from scipy.special import expit, logit

from nwkit._kernels import radte_age_forward, radte_age_reverse


def use_limited_memory(problem, size):
    # Keep the existing marginal variance-boundary search. External IQ2MC
    # needs score-only evaluations at rejected line-search points, which
    # L-BFGS-B does not provide.
    return (
        size > 256
        and not getattr(problem, "marginal", False)
        and not hasattr(problem.likelihood, "value")
    )


class AgeCoordinates:
    """Represent each free age as a fraction of its currently feasible interval.

    Descendant lower bounds are propagated first. Visiting parents before
    children then gives a feasible upper bound even when several parents
    constrain one shared speciation. Every feasible chronology has such a
    representation. The reverse pass follows the limiting parent.
    """

    def __init__(self, problem, bounds):
        self.problem = problem
        c = problem.chronology
        self.gap = c.min_duration
        self.count = len(problem.free)
        index = np.full(len(c.groups), -1, dtype=np.intp)
        index[problem.free] = np.arange(self.count)
        self.lower = bounds.lb[: self.count].copy()
        self.upper = bounds.ub[: self.count].copy()
        parents: list[list[int]] = [[] for _ in range(self.count)]
        for p, q in zip(c.constraint_parent, c.constraint_child, strict=True):
            i, j = index[p], index[q]
            if i >= 0 and j >= 0:
                parents[j].append(int(i))
            elif i >= 0:
                self.lower[i] = max(self.lower[i], c.lower[q] + self.gap)
            elif j >= 0:
                self.upper[j] = min(self.upper[j], c.lower[p] - self.gap)
        graph = dict(enumerate(parents))
        order = list(TopologicalSorter(graph).static_order())
        for j in reversed(order):
            for i in parents[j]:
                self.lower[i] = max(self.lower[i], self.lower[j] + self.gap)
        for j in order:
            for i in parents[j]:
                self.upper[j] = min(self.upper[j], self.upper[i] - self.gap)
        if np.any(self.upper < self.lower):
            raise ValueError("Infeasible large-tree chronology bounds.")
        self.order = np.asarray(order, dtype=np.intp)
        self.offsets = np.cumsum([0, *(len(row) for row in parents)], dtype=np.intp)
        self.parents = np.asarray([i for row in parents for i in row], dtype=np.intp)
        # Rescale a *closed* logistic interval to [0, 1]. Log-duration
        # objectives need fine resolution near zero. The sequence objective
        # has finite endpoint slopes, so avoid saturating those coordinates.
        self.scale = np.ones(len(bounds.lb))
        self.limit = (
            np.clip(np.ptp(problem.log_observed), 4.0, 30.0)
            if problem.likelihood is None
            else 4.0
        )
        self.left, self.right = expit([-self.limit, self.limit])
        if problem.likelihood is not None:
            # An age affects its children in proportion to their fractions.
            # Estimate leverage at the midpoint, sharing the weight across
            # candidate parents. The common log rate affects every edge.
            for j in reversed(order):
                for i in parents[j]:
                    self.scale[i] += 0.5 * self.scale[j] / len(parents[j])
            self.scale[: self.count] = np.sqrt(self.scale[: self.count])
            self.scale[self.count] = np.sqrt(len(c.edges))
        lo, hi = bounds.lb.copy(), bounds.ub.copy()
        lo[: self.count], hi[: self.count] = -self.limit, self.limit
        self.bounds = Bounds(lo * self.scale, hi * self.scale)

    def encode(self, native):
        coordinates = native.copy()
        upper = self.upper.copy()
        np.minimum.at(
            upper,
            np.repeat(np.arange(self.count), np.diff(self.offsets)),
            native[self.parents] - self.gap,
        )
        width = upper - self.lower
        fractions = np.divide(
            native[: self.count] - self.lower,
            width,
            where=width > 0,
            out=np.zeros(self.count),
        )
        fractions = np.clip(fractions, 0, 1)
        coordinates[: self.count] = logit(
            self.left + (self.right - self.left) * fractions
        )
        return coordinates * self.scale

    def decode(self, coordinates):
        native = coordinates / self.scale
        z = native[: self.count]
        probabilities = expit(z)
        fractions = (probabilities - self.left) / (self.right - self.left)
        slope = probabilities * expit(-z) / (self.right - self.left)
        np.clip(fractions, 0, 1, out=fractions)
        parent, width = radte_age_forward(
            self.order,
            self.offsets,
            self.parents,
            self.lower,
            self.upper,
            self.gap,
            fractions,
            native,
        )
        return native, parent, width, fractions, slope

    def objective(self, coordinates):
        native, parent, width, fractions, slope = self.decode(coordinates)
        value, gradient = self.problem.value_gradient(native)
        radte_age_reverse(self.order, parent, width, fractions, gradient)
        gradient[: self.count] *= slope
        return value, gradient / self.scale

    def interior_start(self, start):
        # The unclocked fit can put thousands of edges at near-zero duration.
        # Start the sequence fit away from these endpoints and recompute its
        # initial log rates at the same ages. This does not bound later trials.
        initial = self.encode(start)
        cap = 3.0 * self.scale[: self.count]
        initial[: self.count] = np.clip(initial[: self.count], -cap, cap)
        ages = self.problem.unpack_ages(self.decode(initial)[0])
        return self.problem.initial_parameters(ages)

    def minimize(self, start, maxiter):
        initial = self.encode(start)
        result = minimize(
            self.objective,
            initial,
            jac=True,
            method="L-BFGS-B",
            bounds=self.bounds,
            options={"maxiter": maxiter, "ftol": 1e-14, "gtol": 1e-7, "maxls": 50},
        )
        result.x = self.decode(result.x)[0]
        return result

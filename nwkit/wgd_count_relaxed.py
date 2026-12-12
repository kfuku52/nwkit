"""Empirical Bayes WGD scan with partially pooled log duplication/loss rates."""

import sys
from concurrent.futures import as_completed
from dataclasses import asdict, replace
from functools import partial
from itertools import islice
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
    _objective_gradient,
    _projected_gradient_norm,
    _scan_nodes,
    fit_counts,
    initial_count_bound,
)
from nwkit.wgd_count_model import (
    _WIDE_PRUNING_MIN_STATES,
    CountLikelihood,
    MultiplicationEvent,
    _logsum_probabilities,
    _root_support,
    rate_categories,
    root_probabilities,
)
from nwkit.wgd_count_score import edge_contexts, outside_scores
from nwkit.wgd_count_selection_score import selection_scores
from nwkit.wgd_count_workers import relaxed_pool


def branch_model(shared):
    groups = [0] * len(shared.tree.parents)
    active = [node for node, length in enumerate(shared.tree.lengths) if length > 0]
    for group, node in enumerate(active):
        groups[node] = group
    model = shared._independent_transition_cache()
    model.branch_groups = tuple(groups)
    model.num_groups = len(active)
    return model, np.array([shared.branch_groups[node] for node in active])


def relaxed_resources(model, max_states, workers, memory_gb, batch_size):
    """Plan concurrency from kernel, observation and pruning workspace sizes."""
    nodes = len(model.tree.parents)
    families = len(model.counts)
    initial = initial_count_bound(int(np.nanmax(model.counts)))
    # A typical joint fit doubles once in optimization and once for the check.
    # The bound can grow further during fitting, so this remains an estimate.
    states = min(max_states, 4 * initial) + 1
    categories = len(model.rate_scales)
    rows_bytes = 8 * nodes * (states * max(4, 3 * categories) + 4 * categories)
    kernel_bytes = 8 * nodes * states**2 * categories
    fixed_bytes = (
        128 * 1024**2 + model.counts.nbytes * 5 + kernel_bytes + 32 * (3 * nodes) ** 2
    )
    requested = min(batch_size or families, families)
    if memory_gb == 0:
        target = 96 * 1024**2
        # Keep the fast whole-matrix path on compact trees unless requested.
        if not batch_size and nodes > 128:
            requested = min(requested, max(1, target // rows_bytes))
        return workers, requested, 128 * 1024**2
    total = int(memory_gb * 1024**3)
    available = total - fixed_bytes
    minimum_batch = min(64, requested)
    workers = min(
        workers, max(1, available // (fixed_bytes + minimum_batch * rows_bytes))
    )
    batch = max(1, (available // workers - fixed_bytes) // rows_bytes)
    kernel_cache = min(kernel_bytes, max(0, available // workers // 2))
    return workers, min(requested, batch), kernel_cache


class RelaxedObjective:
    """Conditional family scores and Fisher curvature for the branch-rate mode."""

    def __init__(
        self,
        model,
        groups,
        means,
        covariance,
        bound,
        estimate_shape,
        event,
        executor=None,
        *,
        joint_events=(),
        prepare_profiles=True,
    ):
        self.model = model._independent_transition_cache() if joint_events else model
        self.joint_events = joint_events
        self.fixed = model._fixed_by_node
        self.variable_nodes = tuple(pulse.node for pulse in joint_events)
        self.retention_nodes = self.variable_nodes if event is None else (event.node,)
        self.groups = groups
        self.means = means
        self.precision = np.linalg.inv(covariance)
        self.bound = bound
        self.estimate_shape = estimate_shape
        self.event = event
        self.categories = len(model.rate_scales)
        self.executor = executor
        self.active = [
            node for node, length in enumerate(model.tree.lengths) if length > 0
        ]
        # Each category owns its transition cache. Observation profiles and
        # observed counts are immutable throughout a fit and can be shared.
        if prepare_profiles:
            self.model._observation_profiles()
        self.category_models = [
            self.model._independent_transition_cache() for _ in range(self.categories)
        ]
        self.width = 2 * len(groups)
        self.time_unit = np.median(
            [length for length in model.tree.lengths if length > 0]
        )
        self.bounds = [(-32, np.log(20))] * self.width
        self.bounds.append((0, np.log(max(10, 2 * np.nanmax(model.counts)))))
        if estimate_shape:
            self.bounds.append((np.log(0.05), np.log(20)))
        self.retention_start = len(self.bounds)
        self.bounds.extend([(0, 1)] * len(self.retention_nodes))
        self.transition_sets = None
        self.point = None
        self.cached: tuple | None = None

    def _coordinate_branch(self, axis):
        if axis < self.width:
            return self.active[axis // 2]
        if axis >= self.retention_start:
            return self.retention_nodes[axis - self.retention_start]
        return None

    def unpack(self, point):
        rates = np.exp(point[: self.width]).reshape(-1, 2) / self.time_unit
        root_mean = float(np.exp(point[self.width]))
        if self.estimate_shape:
            self.model.rate_scales = rate_categories(
                float(np.exp(point[self.width + 1])), self.categories
            )
        if self.joint_events:
            events = self.fixed | {
                pulse.node: replace(pulse, retention=float(q))
                for pulse, q in zip(
                    self.joint_events, point[self.retention_start :], strict=True
                )
            }
            self.model._fixed_by_node = events
            for category in self.category_models:
                category._fixed_by_node = events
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

    def _root_likelihood(self, point, messages):
        rates, root, event = self.unpack(point)
        return self.model.family_log_likelihoods(
            rates, root, self.bound, event, _root_messages=messages
        )

    def numerical_score(self, point, step=1e-5):
        cache: list = []
        reference = self.likelihood(point, cache)
        scores = np.empty((len(reference), len(point)))
        for index, (lower, upper) in enumerate(self.bounds):
            changed = self._coordinate_branch(index)
            workspace = cache if changed is not None else None
            increment = step
            left, right = point.copy(), point.copy()
            if point[index] - step >= lower and point[index] + step <= upper:
                left[index] -= step
                right[index] += step
                difference = self.likelihood(
                    right, workspace, changed
                ) - self.likelihood(left, workspace, changed)
                scores[:, index] = difference / (2 * step)
            else:
                increment = (
                    step if point[index] - lower < upper - point[index] else -step
                )
                left[index] += increment
                right[index] += 2 * increment
                difference = 4 * (
                    self.likelihood(left, workspace, changed) - reference
                ) - (self.likelihood(right, workspace, changed) - reference)
                scores[:, index] = difference / (2 * increment)
        self.unpack(point)
        return reference, scores

    def _category_score(self, task):
        category, scale, rates, root, event, matrices = task
        category.rate_scales = np.array([scale])
        cache: list = []
        category_logs: list = []
        category.family_log_likelihoods(
            rates,
            root,
            self.bound,
            event,
            _cache=cache,
            _category_logs=category_logs,
            _transition_sets=matrices,
        )
        observed, selection, rare = category_logs[0]
        scores = outside_scores(
            category,
            rates,
            scale,
            self.bound,
            root_probabilities(root, self.bound),
            cache[0],
            event,
            self.variable_nodes,
        )
        inside, scales, _ = cache[0][1]
        root_message = (
            (inside[0], scales[0])
            if self.bound + 1 >= _WIDE_PRUNING_MIN_STATES
            else None
        )
        return observed, selection, scores, rare, root_message

    def _numerical_for_rows(self, point, rows, step):
        source = self.model
        submodel = CountLikelihood(
            source.tree,
            source.counts[rows],
            detection=source.detection,
            rate_scales=source.rate_scales,
            branch_groups=source.branch_groups,
            ascertainment=source.ascertainment,
            fixed_events=source.fixed_events,
            copy_number_cap=source.copy_number_cap,
            copy_number_cap_mode=source.copy_number_cap_mode,
        )
        # Subsets without a tail observation still need the full fit's
        # terminal thinning kernel for an identical numerical stencil.
        submodel._censored_tips = source._censored_tips
        objective = RelaxedObjective(
            submodel,
            self.groups,
            self.means,
            np.linalg.inv(self.precision),
            self.bound,
            self.estimate_shape,
            self.event,
            joint_events=self.joint_events,
        )
        # Keep the root bound of the full dataset in one-sided stencils.
        objective.bounds = self.bounds
        return objective.numerical_score(point, step=step)

    def _edge_confirmation(self, point, step):
        """Evaluate actual finite differences with one outside pass per category.

        Only a single edge changes for a log rate or a retention. The ratio of
        its two contractions cancels every normalization above and below it.
        Only the root prior changes for the root-mean coordinate.
        """
        axes: dict[int, list[int]] = {}
        offsets = []
        for axis, (lower, upper) in enumerate(self.bounds):
            node = self._coordinate_branch(axis)
            if node is not None:
                axes.setdefault(node, []).append(axis)
            if lower <= point[axis] - step and point[axis] + step <= upper:
                offsets.append((-step, step))
            else:
                signed = step if point[axis] - lower < upper - point[axis] else -step
                offsets.append((signed, 2 * signed))

        # Mix category probabilities only after the edge replacement. Accumulate
        # in log space so that only one category's pruning cache is live.
        count = len(self.model.counts)
        observed = np.full((len(point), 2, count), -np.inf)
        reference = np.full(count, -np.inf)
        root_messages = []
        unstable = np.zeros(count, dtype=bool)
        minimum = np.sqrt(np.finfo(float).tiny)
        for category, scale in zip(
            self.category_models, self.model.rate_scales, strict=True
        ):
            rates, root, event = self.unpack(point)
            category.rate_scales = np.array([scale])
            cache: list = []
            logs: list = []
            category.family_log_likelihoods(
                rates, root, self.bound, event, _cache=cache, _category_logs=logs
            )
            center = logs[0][0]
            reference = np.logaddexp(reference, center)
            matrices = cache[0][0]
            prior = root_probabilities(root, self.bound)
            inside, scales, _ = cache[0][1]
            root_messages.append((inside[0], scales[0]))
            del inside, scales
            for edge in edge_contexts(category, prior, cache[0]):
                node, missing, denominator = edge.node, edge.missing, edge.denominator
                if node not in axes:
                    continue
                width = matrices[node].shape[1]
                tips = {node: width - 1} if width <= self.bound else {}
                for axis in axes[node]:
                    for side, offset in enumerate(offsets[axis]):
                        trial = point.copy()
                        trial[axis] += offset
                        changed, _, pulse = self.unpack(trial)
                        kernel = category.transitions(
                            changed,
                            scale,
                            self.bound,
                            pulse,
                            _tip_bounds=tips,
                            _reuse_matrices=matrices,
                            _changed_branch=node,
                        )[node]
                        numerator = edge.contract(kernel)
                        with np.errstate(divide="ignore", invalid="ignore"):
                            ratio = numerator / denominator
                        unsafe = (denominator < minimum) | (numerator < minimum)
                        if missing is not None:
                            ratio[missing] = 1.0
                            unsafe[missing] = False
                        unstable |= unsafe
                        with np.errstate(divide="ignore", invalid="ignore"):
                            values = center + np.log(ratio)
                            np.logaddexp(
                                observed[axis, side], values, out=observed[axis, side]
                            )
            del cache

        scores = np.empty((count, len(point)))
        pattern = self.model.pattern_index
        log_categories = np.log(self.categories)
        full = reference - log_categories - self._selection(point)[pattern]
        for axis, (first, second) in enumerate(offsets):
            for side, offset in enumerate((first, second)):
                trial = point.copy()
                trial[axis] += offset
                if self._coordinate_branch(axis) is None:
                    observed[axis, side] = self._root_likelihood(
                        trial, (_root_support(prior), root_messages)
                    )
                else:
                    observed[axis, side] -= (
                        log_categories + self._selection(trial)[pattern]
                    )
            left_log, right_log = observed[axis]
            if first == -second:
                scores[:, axis] = (right_log - left_log) / (2 * step)
            else:
                scores[:, axis] = (4 * (left_log - full) - (right_log - full)) / (
                    2 * first
                )
        self.unpack(point)
        # If even the mixture has very small mass, numerical underflow
        # on either side of an edge could affect the ratio. Recompute those
        # families with the independent, log-aware path to the root.
        unstable |= (reference < np.log(minimum)) | ~np.all(np.isfinite(scores), axis=1)
        if np.any(unstable):
            scores[unstable] = self._numerical_for_rows(point, unstable, step)[1]
        return scores

    def confirm_score(self, point, step):
        if self.joint_events and not self.estimate_shape and len(self.active) >= 8:
            return self._edge_confirmation(point, step)
        if self.executor is None or len(self.model.counts) <= self.categories:
            return self.numerical_score(point, step)[1]
        chunks = np.array_split(np.arange(len(self.model.counts)), self.categories)
        return np.concatenate(
            [
                result[1]
                for result in self.executor.map(
                    lambda rows: self._numerical_for_rows(point, rows, step), chunks
                )
            ]
        )

    def confirm_coordinates(self, point, coordinates):
        """Independent fourth-order derivatives for a disputed projected score."""
        cache: list = []
        self.likelihood(point, cache)
        estimates = np.empty((2, len(coordinates)))
        for column, axis in enumerate(coordinates):
            branch = self._coordinate_branch(axis)

            def family_log_at(value, axis=axis, branch=branch):
                trial = point.copy()
                trial[axis] = value[0]
                return self.likelihood(
                    trial, cache if branch is not None else None, branch
                )

            for row, step_factor in enumerate((1.0, 0.5)):
                estimates[row, column] = _objective_gradient(
                    family_log_at,
                    point[[axis]],
                    [self.bounds[axis]],
                    step_factor=step_factor,
                )[0]
        self.unpack(point)
        return estimates

    def _selection(self, point):
        rates, root, event = self.unpack(point)
        logs = np.stack(
            [
                self.model._selection_logs(rates, scale, root, event)
                for scale in self.model.rate_scales
            ]
        )
        return _logsum_probabilities(logs, axis=0) - np.log(self.categories)

    def _analytic_selection(self, rates, root, event, rows, total):
        selected = [
            selection_scores(category, rates, scale, root, event, self.retention_nodes)
            for category, scale in zip(
                self.category_models, self.model.rate_scales, strict=True
            )
        ]
        if any(score is None for score in selected):
            return None
        weights = np.exp(np.stack([row[1] for row in rows]) - total)
        return [
            np.einsum("i,ij->ij", weight, score)
            for weight, score in zip(weights, selected, strict=True)
        ]

    def score(self, point):
        rates, root, event = self.unpack(point)
        tasks = [
            (
                category,
                scale,
                rates,
                root,
                event,
                self.transition_sets[i] if self.transition_sets is not None else None,
            )
            for i, (category, scale) in enumerate(
                zip(self.category_models, self.model.rate_scales, strict=True)
            )
        ]
        mapper = map if self.executor is None else self.executor.map
        rows = list(mapper(self._category_score, tasks))
        observed = np.stack([row[0] for row in rows])
        mixed = _logsum_probabilities(observed, axis=0)
        weights = np.exp(observed - mixed)
        # A category can need log-space pruning yet have virtually no mass
        # in the mixture. Keep its weighted score when finite and smaller
        # than roundoff even after the outside pass's worst allowed division.
        # Nonfinite contractions still trigger full numerical differentiation.
        for weight, (_, _, category_score, rare, _) in zip(weights, rows, strict=True):
            uncertain = rare[
                weight[rare] >= np.sqrt(np.finfo(float).tiny) * np.finfo(float).eps
            ]
            category_score[uncertain] = np.nan
        selection = _logsum_probabilities(np.stack([row[1] for row in rows]), axis=0)
        pattern = self.model.pattern_index
        reference = mixed - selection[pattern]
        observed_scores = sum(
            row[2] * weight[:, None] for row, weight in zip(rows, weights, strict=True)
        )
        scores = np.empty((len(reference), len(point)))
        reference_selection = selection - np.log(self.categories)
        low_shape, high_shape = np.log(0.05), np.log(20)
        if self.estimate_shape:
            # A category multiplier rescales both rates on every edge.
            log_shape = point[self.width + 1]
            lo, hi = max(low_shape, log_shape - 1e-5), min(high_shape, log_shape + 1e-5)
            shape_slopes = (
                np.log(rate_categories(np.exp(hi), self.categories))
                - np.log(rate_categories(np.exp(lo), self.categories))
            ) / (hi - lo)
            shape_score = sum(
                row[2][:, : self.width].sum(axis=1) * slope * weight
                for row, slope, weight in zip(rows, shape_slopes, weights, strict=True)
            )
        selection_pieces = self._analytic_selection(rates, root, event, rows, selection)
        selection_gradient = (
            sum(selection_pieces) if selection_pieces is not None else None
        )
        if selection_gradient is not None and self.estimate_shape:
            selection_shape = sum(
                piece[:, : self.width].sum(axis=1) * slope
                for piece, slope in zip(selection_pieces, shape_slopes, strict=True)
            )
        for index, (lower, upper) in enumerate(self.bounds):
            numerical_root = (
                index == self.width and self.bound + 1 >= _WIDE_PRUNING_MIN_STATES
            )
            if selection_gradient is not None and not numerical_root:
                if self.estimate_shape and index == self.width + 1:
                    scores[:, index] = shape_score - selection_shape[pattern]
                else:
                    axis = index - int(self.estimate_shape and index > self.width)
                    scores[:, index] = (
                        observed_scores[:, axis] - selection_gradient[pattern, axis]
                    )
                continue
            evaluate = self._selection
            if numerical_root:
                support = _root_support(root_probabilities(root, self.bound))
                messages = (support, [row[4] for row in rows])
                evaluate = partial(self._root_likelihood, messages=messages)
            center = reference if numerical_root else reference_selection
            step = 1e-5
            left, right = point.copy(), point.copy()
            if lower <= point[index] - step and point[index] + step <= upper:
                left[index] -= step
                right[index] += step
                derivative = (evaluate(right) - evaluate(left)) / (2 * step)
            else:
                step = step if point[index] - lower < upper - point[index] else -step
                left[index] += step
                right[index] += 2 * step
                derivative = (
                    4 * (evaluate(left) - center) - (evaluate(right) - center)
                ) / (2 * step)
            if numerical_root:
                scores[:, index] = derivative
            elif self.estimate_shape and index == self.width + 1:
                scores[:, index] = shape_score - derivative[pattern]
            else:
                axis = index - int(self.estimate_shape and index > self.width)
                scores[:, index] = observed_scores[:, axis] - derivative[pattern]
        # Restrict the independent log-semiring finite differences to families
        # for which an individual category could not be differentiated safely.
        unstable = ~np.isfinite(reference) | ~np.all(np.isfinite(scores), axis=1)
        if np.any(unstable):
            reference[unstable], scores[unstable] = self._numerical_for_rows(
                point, unstable, 1e-5
            )
        return reference, scores

    def score_sum(self):
        assert self.cached is not None
        return self.cached[2].sum(axis=0)

    def fisher_diagonal(self):
        assert self.cached is not None
        scores = self.cached[2]
        return np.einsum("ij,ij->j", scores, scores)

    def fisher_matrix(self, point, width):
        assert self.cached is not None
        scores = self.cached[2][:, :width]
        return scores.T @ scores

    def confirmation_sum(self, point, step):
        return self.confirm_score(point, step).sum(axis=0)

    def conditional_and_error(self, point, split_zero):
        rates, root, event = self.unpack(point)
        lower = self.model.family_log_likelihoods(rates, root, self.bound, event)
        error = self.model.convergence(
            rates, root, self.bound, event, split_zero_events=split_zero, _lower=lower
        )
        return float(lower.sum()), error

    def _penalty(self, point):
        deviations = point[: self.width].reshape(-1, 2) - self.means[self.groups]
        return 0.5 * np.sum(deviations * (deviations @ self.precision))

    def value(self, point):
        return -self.likelihood(point).sum() + self._penalty(point)

    def parameter_label(self, axis):
        if axis < self.width:
            node = self.active[axis // 2]
            return f"branch {self.model.tree.branch_ids[node]} " + (
                ("log loss") if axis % 2 else "log duplication"
            )
        if axis == self.width:
            return "log root mean"
        if axis < self.retention_start:
            return "log gamma shape"
        if self.joint_events:
            return f"branch {self.model.tree.branch_ids[self._coordinate_branch(axis)]} retention"
        return "retention"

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
        curvature = self.fisher_matrix(point, self.width).copy()
        _add_rate_prior(curvature, self.precision, len(self.groups))
        factor = cho_factor(curvature)
        covariance = cho_solve(factor, np.eye(self.width)) if moments else None
        normalization = len(self.groups) * np.linalg.slogdet(self.precision)[1] / 2
        log_marginal = -value + normalization - np.log(np.diag(factor[0])).sum()
        return float(log_marginal), covariance


def relaxed_objective(
    model, *args, batch_size=0, kernel_cache_bytes=128 * 1024**2, **kwargs
):
    if 0 < batch_size < len(model.counts):
        return BatchedRelaxedObjective(
            model,
            *args,
            batch_size=batch_size,
            kernel_cache_bytes=kernel_cache_bytes,
            **kwargs,
        )
    return RelaxedObjective(model, *args, **kwargs)


def _add_rate_prior(curvature, precision, groups):
    start = 2 * np.arange(groups)
    for row, column in np.ndindex((2, 2)):
        curvature[start + row, start + column] += precision[row, column]


_MODE_TOLERANCE = 5e-6


class BatchedRelaxedObjective(RelaxedObjective):
    """Accumulate likelihood, scores and Fisher information over family blocks."""

    def __init__(self, *args, batch_size, kernel_cache_bytes=128 * 1024**2, **kwargs):
        self.batch_size = batch_size
        self.kernel_cache_bytes = kernel_cache_bytes
        super().__init__(*args, **kwargs, prepare_profiles=False)
        self._diagonal = None
        self._fisher = None
        self.tip_maxima = dict(
            zip(
                self.model.tree.tip_nodes,
                np.max(
                    self.model.counts,
                    axis=0,
                    where=np.isfinite(self.model.counts),
                    initial=0,
                ).astype(int),
                strict=True,
            )
        )

    def _blocks(self, transition_sets=None):
        for start in range(0, len(self.model.counts), self.batch_size):
            model = self.model._subset_rows(slice(start, start + self.batch_size))
            model._full_tip_maxima = self.tip_maxima
            block = RelaxedObjective(
                model,
                self.groups,
                self.means,
                np.linalg.inv(self.precision),
                self.bound,
                self.estimate_shape,
                self.event,
                joint_events=self.joint_events,
            )
            block.bounds = self.bounds
            block.transition_sets = transition_sets
            yield block

    def _map_blocks(self, function, *, transition_sets=None):
        blocks = iter(self._blocks(transition_sets))
        if self.executor is None:
            yield from map(function, blocks)
            return
        if transition_sets is not None:
            # Populate shared, read-only edge matrices before dispatching blocks.
            yield function(next(blocks))
        while pending := list(islice(blocks, max(2, self.categories))):
            yield from self.executor.map(function, pending)

    def _summarize(self, point, *, fisher_width=0):
        total = 0.0
        summed = np.zeros(len(point))
        diagonal = np.zeros(len(point))
        curvature = np.zeros((fisher_width, fisher_width)) if fisher_width else None
        matrix_bytes = (
            len(self.model.children) * (self.bound + 1) ** 2 * 8 * self.categories
        )
        transition_sets: list[dict] | None = (
            [{} for _ in range(self.categories)]
            if matrix_bytes <= self.kernel_cache_bytes
            else None
        )
        for reference, scores in self._map_blocks(
            lambda block: block.score(point), transition_sets=transition_sets
        ):
            total += float(reference.sum())
            summed += scores.sum(axis=0)
            diagonal += np.einsum("ij,ij->j", scores, scores)
            if curvature is not None:
                view = scores[:, :fisher_width]
                curvature += view.T @ view
        return total, summed, diagonal, curvature

    def __call__(self, point):
        if self.point is None or not np.array_equal(self.point, point):
            # On compact trees, accumulating Fisher information costs less than
            # reevaluating the gradient when the optimizer reaches the mode.
            width = len(point) if len(point) <= 128 else 0
            total, summed, self._diagonal, self._fisher = self._summarize(
                point, fisher_width=width
            )
            deviations = point[: self.width].reshape(-1, 2) - self.means[self.groups]
            prior_score = deviations @ self.precision
            objective = -total + 0.5 * np.sum(deviations * prior_score)
            gradient = -summed
            gradient[: self.width] += prior_score.ravel()
            self.point = point.copy()
            self.cached = (objective, gradient, summed)
        assert self.cached is not None
        return self.cached[:2]

    def score_sum(self):
        assert self.cached is not None
        return self.cached[2]

    def fisher_diagonal(self):
        return self._diagonal

    def fisher_matrix(self, point, width):
        if self._fisher is not None and np.array_equal(self.point, point):
            return self._fisher[:width, :width]
        return self._summarize(point, fisher_width=width)[3]

    def confirmation_sum(self, point, step):
        result = np.zeros(len(point))
        for score in self._map_blocks(
            lambda block: block.confirmation_sum(point, step)
        ):
            result += score
        return result

    def confirm_coordinates(self, point, coordinates):
        result = np.zeros((2, len(coordinates)))
        for score in self._map_blocks(
            lambda block: block.confirm_coordinates(point, coordinates)
        ):
            result += score
        return result

    def value(self, point):
        return -sum(
            block.likelihood(point).sum() for block in self._blocks()
        ) + self._penalty(point)

    def conditional_and_error(self, point, split_zero):
        total = 0.0
        error = 0.0
        for block in self._blocks():
            value, difference = block.conditional_and_error(point, split_zero)
            total += value
            error = max(error, difference)
        return total, error


def _confirm_mode(objective, point, gradient, size):
    # The inexpensive confirmation suffices away from sharp likelihood
    # curvature. Resolve any disagreements with bounded fourth-order stencils
    # at two scales, keeping the original projected score threshold.
    numerical = objective.confirmation_sum(point, step=2e-5)
    prior_gradient = gradient + objective.score_sum() / size
    confirmed = prior_gradient - numerical / size
    lower, upper = np.asarray(objective.bounds).T
    projected = point - np.clip(point - confirmed, lower, upper)
    disputed = np.flatnonzero(
        ~np.isfinite(projected) | (np.abs(projected) > _MODE_TOLERANCE)
    )
    if not len(disputed):
        trial = _projected_gradient_norm(point, confirmed, objective.bounds)
        return confirmed, trial
    gradients = np.tile(confirmed, (2, 1))
    gradients[:, disputed] = (
        prior_gradient[disputed] - objective.confirm_coordinates(point, disputed) / size
    )
    check = np.abs(point - np.clip(point - gradients, lower, upper))
    norms = np.where(np.all(np.isfinite(check), axis=1), check.max(axis=1), np.inf)
    worst = int(np.argmax(norms))
    return gradients[worst], float(norms[worst])


def _fit_mode(objective, point, limit, progress, report):
    """Use diagonal Fisher scaling and bounded scoring if the fit stalls."""
    size = len(objective.model.counts)
    lower, upper = np.asarray(objective.bounds).T
    iterations = progress
    evaluations = 0

    def averaged(params):
        nonlocal evaluations
        if objective.point is None or not np.array_equal(objective.point, params):
            evaluations += 1
        value, gradient = objective(params)
        return value / size, gradient / size

    def diagnostics(x):
        value, gradient = averaged(x)
        projected = x - np.clip(x - gradient, lower, upper)
        axis = int(np.argmax(abs(projected)))
        return value, gradient, axis, float(abs(projected[axis]))

    def callback(x):
        nonlocal iterations
        iterations += 1
        current = diagnostics(x)
        if iterations % 10 == 0:
            report(iterations, x, current, None)
        if current[-1] <= _MODE_TOLERANCE / 2:
            raise StopIteration

    message = "iteration budget reached"
    while True:
        value, gradient, axis, residual = diagnostics(point)
        if residual <= _MODE_TOLERANCE:
            message = "Projected score converged"
            if iterations == progress:
                message += " at the initial point for this state bound"
            return point, residual, iterations, evaluations, message
        if iterations >= limit:
            report(iterations, point, (value, gradient, axis, residual), message)
            raise CountConvergenceError(
                f"Relaxed WGD mode did not converge after {iterations} iterations "
                f"(projected score per family {residual:.3g}, {objective.parameter_label(axis)})."
            )
        assert objective.cached is not None
        diagonal = objective.fisher_diagonal() / size
        diagonal[: objective.width] += (
            np.tile(np.diag(objective.precision), len(objective.groups)) / size
        )
        scale = 1 / np.sqrt(np.maximum(diagonal, 1e-3))
        origin = point.copy()

        def scaled(z, origin=origin, scale=scale):
            value, gradient = averaged(np.clip(origin + z * scale, lower, upper))
            return value, gradient * scale

        before = iterations
        result = minimize(
            scaled,
            np.zeros(len(point)),
            method="L-BFGS-B",
            jac=True,
            bounds=list(
                zip((lower - origin) / scale, (upper - origin) / scale, strict=True)
            ),
            callback=lambda z, origin=origin, scale=scale: callback(
                np.clip(origin + z * scale, lower, upper)
            ),
            options={
                "maxiter": min(100, limit - iterations),
                "ftol": 1e-14,
                "gtol": 1e-9,
                "maxcor": 20,
            },
        )
        point = np.clip(origin + result.x * scale, lower, upper)
        message = str(result.message)
        value, gradient, axis, residual = diagnostics(point)
        if residual <= _MODE_TOLERANCE or iterations >= limit:
            continue

        # A full Fisher step retains the duplication/loss and between-branch
        # correlations that a diagonal preconditioner discards.
        assert objective.cached is not None
        curvature = objective.fisher_matrix(point, len(point)) / size
        _add_rate_prior(curvature, objective.precision / size, len(objective.groups))
        free = ~(
            ((point <= lower) & (gradient > 0)) | ((point >= upper) & (gradient < 0))
        )
        submatrix = curvature[np.ix_(free, free)]
        submatrix.flat[:: len(submatrix) + 1] += 1e-5
        direction = np.zeros(len(point))
        direction[free] = cho_solve(cho_factor(submatrix), -gradient[free])
        for damping in (1, 0.5, 0.25, 0.125, 0.0625, 0.03125):
            candidate = np.clip(point + damping * direction, lower, upper)
            predicted = gradient @ (candidate - point)
            if (
                predicted < 0
                and objective.value(candidate) / size <= value + 1e-4 * predicted
            ):
                point = candidate
                iterations += 1
                if iterations % 10 == 0:
                    report(iterations, point, diagnostics(point), "Fisher step")
                break
        else:
            if iterations == before:
                report(iterations, point, (value, gradient, axis, residual), message)
                raise CountConvergenceError(
                    f"Relaxed WGD line search stalled (projected score per family {residual:.3g}, "
                    f"{objective.parameter_label(axis)})."
                )


def _validate_mode(objective, point, projected, iterations, report):
    """Independently confirm the score before accepting a state-converged fit."""
    size = len(objective.model.counts)
    value, gradient = objective(point)
    numerical, residual = _confirm_mode(objective, point, gradient / size, size)
    lower, upper = np.asarray(objective.bounds).T
    axis = int(np.argmax(abs(point - np.clip(point - numerical, lower, upper))))
    if not np.isfinite(residual) or residual > _MODE_TOLERANCE:
        raise CountConvergenceError(
            f"Relaxed WGD score validation failed at iteration {iterations} "
            f"(max projected score per family {residual:.3g}, {objective.parameter_label(axis)})."
        )
    projected = max(projected, residual)
    report(iterations, point, (value / size, numerical, axis, projected), "converged")
    return projected


def fit_relaxed(
    model,
    groups,
    means,
    covariance,
    start,
    options,
    *,
    event=None,
    joint_events=(),
    shape=None,
    executor=None,
    progress=None,
    on_progress=None,
):
    bound = initial_count_bound(np.nanmax(model.counts), start)
    unit = np.median([length for length in model.tree.lengths if length > 0])
    point = np.append(np.log(start.rates.ravel() * unit), np.log(start.root_mean))
    estimate_shape = shape is not None
    if estimate_shape:
        point = np.append(point, np.log(shape))
    if event is not None:
        point = np.append(point, event.retention)
    if joint_events:
        point = np.append(point, [pulse.retention for pulse in joint_events])
    iteration = 0
    if progress is not None:
        bound, point, iteration = (
            progress["bound"],
            np.asarray(progress["point"]),
            progress["iterations"],
        )
    while 2 * bound <= options["max_states"]:
        objective = relaxed_objective(
            model,
            groups,
            means,
            covariance,
            bound,
            estimate_shape,
            event,
            executor,
            joint_events=joint_events,
            batch_size=options.get("family_batch_size", 0),
            kernel_cache_bytes=options.get("kernel_cache_bytes", 128 * 1024**2),
        )
        started = monotonic()

        def report(
            number,
            params,
            diagnostics,
            message,
            bound=bound,
            objective=objective,
            started=started,
        ):
            if (event is not None or joint_events) and message in (
                None,
                "converged",
                "Fisher step",
            ):
                return
            value, gradient, axis, residual = diagnostics
            print(
                f"WGM count: {'background' if event is None and not joint_events else 'candidate'} mode states 0..{bound}, "
                f"iteration {number}, negative log posterior per family {value:.10g}, "
                f"projected score {residual:.3g} ({objective.parameter_label(axis)}), "
                f"elapsed {monotonic() - started:.0f}s"
                + (f", {message}" if message else ""),
                file=sys.stderr,
                flush=True,
            )
            if on_progress is not None:
                on_progress(
                    {"bound": bound, "point": params.tolist(), "iterations": number}
                )

        point, projected, iterations, evaluations, message = _fit_mode(
            objective, point, options["max_iterations"], iteration, report
        )
        if any(
            min(value - lower, upper - value) < 1e-5
            for value, (lower, upper) in zip(
                point[: objective.width],
                objective.bounds[: objective.width],
                strict=True,
            )
        ):
            raise CountConvergenceError(
                "Relaxed WGD rate mode reached an integration bound."
            )
        rates, root_mean, fitted_event = objective.unpack(point)
        fitted_pulses = tuple(
            objective.model._fixed_by_node[pulse.node] for pulse in joint_events
        )
        conditional, error = objective.conditional_and_error(
            point, any(pulse.retention == 0 for pulse in fitted_pulses)
        )
        # A fit that already fails state doubling can only seed a wider
        # state space. Reserve the independent stencils for a usable mode.
        if error <= options["state_tolerance"]:
            projected = _validate_mode(objective, point, projected, iterations, report)
            marginal, posterior_covariance = objective.posterior(
                point, event is None and not joint_events
            )
            # Conditional likelihood at the mode is retained for tree consumers.
            updated_shape = (
                float(np.exp(point[objective.width + 1])) if estimate_shape else None
            )
            fit = CountFit(
                rates,
                root_mean,
                conditional,
                len(means) * 2
                + 3
                + 1
                + len(objective.retention_nodes)
                + int(estimate_shape),
                bound,
                error,
                True,
                False,
                message,
                fitted_event,
                {
                    "marginal_log_likelihood": marginal,
                    "projected_score_per_family": float(projected),
                    "optimizer_iterations": iterations,
                    "optimizer_evaluations": evaluations,
                    **(
                        {"joint_events": [asdict(pulse) for pulse in fitted_pulses]}
                        if joint_events
                        else {}
                    ),
                },
            )
            return fit, posterior_covariance, updated_shape
        bound *= 2
        iteration = 0
    raise CountConvergenceError("Relaxed WGD state doubling did not converge.")


def _shared_start(shared, options, executor):
    options = options.copy()
    model = shared._independent_transition_cache()
    model._family_batch_size = options.pop("family_batch_size", 0)
    options.pop("kernel_cache_bytes", None)
    return fit_counts(model, **options, _executor=executor)


def fit_relaxed_background(
    shared,
    shape,
    options,
    *,
    hyper_iterations,
    resume=None,
    on_step=None,
    progress=None,
    on_progress=None,
    executor=None,
):
    model, groups = branch_model(shared)
    unit = np.median([length for length in model.tree.lengths if length > 0])
    # One prior branch with SD 0.5 regularizes the covariance estimate.
    prior = np.eye(2) * 0.25
    if resume is None:
        from nwkit.wgd_count_checkpoint import _fit_payload, _restore_fit

        started = monotonic()
        saved_start = progress.get("shared_start") if progress is not None else None
        shared_fit = (
            _restore_fit(saved_start)
            if saved_start is not None
            else _shared_start(shared, options, executor)
        )
        shared_start = _fit_payload(shared_fit)
        print(
            f"WGM count: {'reused' if saved_start is not None else 'fitted'} "
            f"shared-rate starting model, elapsed {monotonic() - started:.0f}s",
            file=sys.stderr,
            flush=True,
        )
        means = np.log(shared_fit.rates * unit)
        covariance = prior.copy()
        start = replace(shared_fit, rates=shared_fit.rates[groups])
        first = 0
    else:
        shared_start = None
        assert resume.relaxed is not None
        means = np.array(resume.relaxed["next_group_log_means"])
        covariance = np.array(resume.relaxed["next_log_rate_covariance"])
        shape = resume.relaxed["family_gamma_shape"]
        start = resume
        first = resume.relaxed["hyper_iterations"]
    for step in range(first, hyper_iterations):
        started = monotonic()

        def checkpoint(mode, step=step):
            if on_progress is not None:
                on_progress({"step": step, "shared_start": shared_start, **mode})

        mode = progress if progress is not None and progress["step"] == step else None
        fit, posterior, shape = fit_relaxed(
            model,
            groups,
            means,
            covariance,
            start,
            options,
            shape=shape,
            executor=executor,
            progress=mode,
            on_progress=checkpoint,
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
        if converged:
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
    reused = sum(len(fits.get(node, {})) for node in nodes)
    if reused:
        print(
            f"WGM count: reusing {reused} completed positions; {len(tasks)} remaining",
            file=sys.stderr,
            flush=True,
        )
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

    def collect(node, index, get_fit):
        try:
            record(node, index, get_fit())
        except CountConvergenceError as error:
            errors.append(
                f"Branch {shared.tree.branch_ids[node]} fraction {fractions[index]:g}: {error}"
            )

    if workers == 1:
        _init_worker(*arguments)
        for node, index in tasks:
            collect(
                node, index, lambda node=node, index=index: _fit_position(node, index)
            )
    elif tasks:
        with relaxed_pool(
            min(workers, len(tasks)), _init_worker, *arguments
        ) as executor:
            pending = {executor.submit(_fit_position, *task): task for task in tasks}
            for future in as_completed(pending):
                node, index = pending[future]
                collect(node, index, future.result)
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

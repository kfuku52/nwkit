"""Edge scores from inside and outside probabilities for the count model."""

from typing import NamedTuple

import numpy as np
from scipy.signal import lfilter

from nwkit.wgd_count_model import (
    _PRUNING_DOWNSCALE,
    _PRUNING_UPSCALE,
    _WIDE_PRUNING_MIN_STATES,
    _birth_death_probabilities,
    _root_support,
    multiplication_transition,
)


def _edge_scores(rates, time, transition, censor_detection=None):
    """Differentiate the edge kernel with respect to the two log rates."""
    duplication, loss = rates
    if not time:
        return np.zeros((2, *transition.shape))
    high = int(loss > duplication)
    low = 1 - high
    x = abs(duplication - loss) * time
    if x < 1e-3:
        integral = time * (1 + x * (-0.5 + x * (1 / 6 + x * (-1 / 24 + x / 120))))
        slope = time**2 * (-0.5 + x * (1 / 3 + x * (-1 / 8 + x * (1 / 30 - x / 144))))
    else:
        exp = np.exp(-x)
        integral = -np.expm1(-x) * time / x
        slope = ((1 + x) * exp - 1) * (time / x) ** 2
    _, b, survival, success = _birth_death_probabilities(duplication, loss, time)
    denominator = 1 + rates[low] * integral
    # Differentiate I/(1 + min(lambda, mu) I) on either side of equality.
    quotient = integral / denominator
    derivative = np.empty(2)
    derivative[high] = slope
    derivative[low] = -slope - integral**2
    derivative /= denominator**2
    da = loss * derivative
    db = duplication * derivative
    da[1] += quotient
    db[0] += quotient

    # The one-copy probability generating function is a+(1-a)(1-b)z/(1-bz).
    # Differentiate its n-th power using the coefficients for n-1 copies.
    if censor_detection is not None:
        # Differentiate the binomially thinned geometric parameters.
        p = censor_detection
        denom = p + (1 - p) * success
        db = db * (p / denom) / denom
        da = da * (p / denom) - survival * (1 - p) * db
        b *= p / denom
        survival *= p / denom
    previous = transition[:-1]
    # Without (1-z), the coefficients are derivatives of P(Y <= j).
    # The final column uses -dP(Y <= C-1), including all counts beyond C.
    numerator = (1.0, -1.0) if censor_detection is None else (1.0,)
    first = lfilter(numerator, (1.0, -b), previous, axis=1)
    second = np.zeros_like(first)
    second[:, 1:] = -survival * lfilter((1.0,), (1.0, -b), first[:, :-1], axis=1)
    result = np.zeros((2, *transition.shape))
    result[:, 1:] = (
        (da * rates)[:, None, None] * first + (db * rates)[:, None, None] * second
    ) * np.arange(1, len(transition))[None, :, None]
    if censor_detection is not None:
        result[:, :, -1] = 0
        result[:, :, 1:] -= result[:, :, :-1]
    return result


def _pulse_score(event, bound, pulse):
    # d/dq Bin(n,q)[k] = n * (Bin(n-1,q)[k-1] - Bin(n-1,q)[k]).
    from scipy.stats import binom

    if event.retention == 0:
        previous = np.eye(bound + 1)
    else:
        states = np.arange(bound + 1)
        trials = np.maximum(0, states * (event.multiplicity - 1) - 1)
        previous = binom.pmf(
            states[None, :] - states[:, None], trials[:, None], event.retention
        )
    result = -previous
    result[:, 1:] += previous[:, :-1]
    result *= (np.arange(len(pulse)) * (event.multiplicity - 1))[:, None]
    return result


def _edge_derivatives(model, rates, scale, bound, node, matrix, event, variable):
    rates = rates[model.branch_groups[node]] * scale
    time = model.tree.lengths[node]
    detection = model._tip_detection(node)
    pulse_event = (
        event
        if event is not None and event.node == node
        else model._fixed_by_node.get(node)
    )
    if pulse_event is None or (pulse_event.retention == 0 and not variable):
        return _edge_scores(rates, time, matrix, detection)
    before_time = time * pulse_event.fraction
    after_time = time * (1 - pulse_event.fraction)
    before = model._cached_transition(*rates, before_time, bound)
    after = model._cached_transition(
        *rates,
        after_time,
        bound,
        max_tip_count=matrix.shape[1] - 1 if matrix.shape[1] <= bound else None,
        censor_detection=detection,
    )
    pulse = multiplication_transition(
        pulse_event.retention, pulse_event.multiplicity, bound
    )
    if pulse_event.retention == 0:
        # The null uses the full edge. Its q score is the right derivative of
        # the split edge, verified by the doubled-state convergence check.
        branch = _edge_scores(rates, time, matrix, detection)
    else:
        branch = _edge_scores(rates, before_time, before) @ (pulse @ after) + (
            before @ pulse
        ) @ _edge_scores(rates, after_time, after, detection)
    if variable:
        q = before @ _pulse_score(pulse_event, bound, pulse) @ after
        return np.concatenate((branch, q[None]))
    return branch


def _normalize(rows):
    scale = rows.max(axis=1, keepdims=True)
    return np.divide(rows, scale, out=rows, where=scale > 0)


def _message_product(messages, matrix, *, disposable=False):
    """Use the same binary scaling as pruning for long probability tails."""
    if max(matrix.shape) < _WIDE_PRUNING_MIN_STATES:
        return messages @ matrix
    scaled = np.multiply(
        messages, _PRUNING_UPSCALE, out=messages if disposable else None
    )
    result = scaled @ (matrix * _PRUNING_UPSCALE)
    result *= _PRUNING_DOWNSCALE
    return result


class _EdgeContext(NamedTuple):
    """Messages and scratch space valid until the next edge is requested."""

    node: int
    support: slice
    cavity: np.ndarray
    descendants: np.ndarray
    rows: np.ndarray
    missing: np.ndarray | None
    denominator: np.ndarray
    scratch: np.ndarray
    families: np.ndarray
    reverse: bool

    def contract(self, kernel):
        """Replace this edge, reusing products on the chosen side of the split."""
        kernel = kernel[self.support]
        if self.reverse:
            kernel = kernel.T
        if self.descendants.ndim == 1:
            values, rows = kernel.T, self.descendants[self.rows]
        else:
            values, rows = _message_product(self.descendants, kernel.T), self.rows
        np.take(values, rows, axis=0, out=self.scratch, mode="clip")
        return np.einsum("ij,ij->i", self.cavity, self.scratch)[self.families]


def _outside_partition(model, node, parent_labels, rows, profiles, inside):
    """Identify repeated observations outside a large subtree at a binary split."""
    siblings = model.children[model.tree.parents[node]]
    if (
        parent_labels is None
        or len(siblings) != 2
        or not model.children[node]
        or len(rows) < 64
        or len(inside[node]) * 4 < len(rows)
    ):
        return None
    sibling = siblings[0] if siblings[1] == node else siblings[1]
    # A parent context and a sibling profile together determine the entire
    # outside message. Descendants can only refine this partition.
    keys = parent_labels * len(inside[sibling]) + profiles[sibling][rows]
    _, first, labels = np.unique(keys, return_index=True, return_inverse=True)
    if 2 * len(first) >= len(inside[node]):
        return None
    return first, labels.ravel()


def edge_contexts(model, prior, cache):
    """Yield the two sides of each edge without differentiating its kernel."""
    matrices, (inside, _, edge_parts) = cache[:2]
    representatives, profiles, families = model._observation_profiles()
    roots = representatives[0]
    size = len(roots)
    root_states = _root_support(prior)
    outside = {
        0: (
            np.broadcast_to(prior[root_states], (size, len(prior[root_states]))),
            np.arange(size),
            np.zeros(size, dtype=np.intp),
        )
    }
    # Contract each distinct full observation once and expand the scalar
    # results to input order. Both buffers are private to this traversal.
    storage = np.empty((2, size * len(prior)))
    for parent, siblings in enumerate(model.children):
        if not siblings:
            continue
        parent_outside, rows, labels = outside.pop(parent)
        for node in siblings:
            child_rows = profiles[node][rows]
            missing = (
                model.subtree_missing[node]
                if model._subtree_has_missing[node]
                else None
            )
            cavity, scratch = storage[:, : parent_outside.size].reshape(
                2, *parent_outside.shape
            )
            product = parent_outside
            for sibling in siblings:
                if sibling == node:
                    continue
                target = cavity if product is parent_outside else scratch
                np.take(edge_parts[sibling], rows, axis=0, out=target, mode="clip")
                if model._subtree_has_missing[sibling]:
                    target[model.subtree_missing[sibling][roots]] = 1.0
                np.multiply(product, target, out=cavity)
                product = _normalize(cavity)
            if len(siblings) == 1:
                np.copyto(cavity, parent_outside)
            descendants = inside[node]
            support = slice(None) if parent else root_states
            np.take(edge_parts[node], rows, axis=0, out=scratch, mode="clip")
            denominator = np.einsum("ij,ij->i", cavity, scratch)[families]
            partition = _outside_partition(model, node, labels, rows, profiles, inside)
            if partition is None:
                messages = cavity
                child_labels = None
                values, index = descendants, child_rows
            else:
                # For c K d with few distinct c, multiply c K once per
                # outside profile rather than K d once per inside profile.
                first, child_labels = partition
                messages = cavity[first]
                cavity, scratch = storage.reshape(2, size, len(prior))
                np.take(descendants, child_rows, axis=0, out=cavity, mode="clip")
                values, index = messages, child_labels
            yield _EdgeContext(
                node,
                support,
                cavity,
                values,
                index,
                missing,
                denominator,
                scratch,
                families,
                partition is not None,
            )
            if model.children[node]:
                child = _normalize(
                    _message_product(messages, matrices[node][support], disposable=True)
                )
                if child_labels is not None:
                    child = child[child_labels]
                outside[node] = child, child_rows, child_labels


def outside_scores(model, rates, scale, bound, prior, cache, event, variable_nodes=()):
    """Return per-family derivatives of the unconditioned category log likelihood."""
    matrices, (inside, _, _) = cache[:2]
    _, _, root_profiles = model._observation_profiles()
    retention_start = 2 * model.num_groups + 1
    if event is not None:
        variable_nodes = (event.node,)
    retention_axes = {
        node: retention_start + i for i, node in enumerate(variable_nodes)
    }
    scores = np.zeros((len(root_profiles), retention_start + len(retention_axes)))
    # d p_n / d log(root mean) = -p_n + (n-1) p_(n-1) / root mean.
    # At mean 1, state 2 has zero probability but a nonzero derivative.
    # Wide probability pruning omits zero-mass root states, so the caller
    # uses a numerical root score when the root support has been trimmed.
    if len(prior) < _WIDE_PRUNING_MIN_STATES:
        root_derivative = -prior.copy()
        root_derivative[1:] += np.arange(len(prior) - 1) * prior[:-1] * prior[1]
        with np.errstate(divide="ignore", invalid="ignore"):
            scores[:, 2 * model.num_groups] = (
                (inside[0] @ root_derivative) / (inside[0] @ prior)
            )[root_profiles]
    minimum = np.sqrt(np.finfo(float).tiny)
    unstable = np.zeros(len(root_profiles), dtype=bool)
    for edge in edge_contexts(model, prior, cache):
        node, missing, denominator = edge.node, edge.missing, edge.denominator
        if not model.tree.lengths[node] and node not in retention_axes:
            continue
        derivative = _edge_derivatives(
            model,
            rates,
            scale,
            bound,
            node,
            matrices[node],
            event,
            node in retention_axes,
        )
        present = (
            np.ones(len(root_profiles), dtype=bool) if missing is None else ~missing
        )
        unstable |= present & (denominator < minimum)
        present &= denominator >= minimum
        columns = [2 * model.branch_groups[node], 2 * model.branch_groups[node] + 1]
        if node in retention_axes:
            columns.append(retention_axes[node])
        for axis, kernel in zip(columns, derivative, strict=True):
            numerator = edge.contract(kernel)
            scores[present, axis] += numerator[present] / denominator[present]
    scores[unstable] = np.nan
    return scores

"""Edge scores from inside and outside probabilities for the count model."""

import numpy as np
from scipy.signal import lfilter

from nwkit.wgd_count_model import (
    _WIDE_PRUNING_MIN_STATES,
    _birth_death_probabilities,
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


def outside_scores(model, rates, scale, bound, prior, cache, event, variable_nodes=()):
    """Return per-family derivatives of the unconditioned category log likelihood."""
    matrices, (inside, _, edge_parts) = cache[:2]
    _, profiles, root_profiles = model._observation_profiles()
    retention_start = 2 * model.num_groups + 1
    if event is not None:
        variable_nodes = (event.node,)
    retention_axes = {
        node: retention_start + i for i, node in enumerate(variable_nodes)
    }
    scores = np.zeros((len(root_profiles), retention_start + len(retention_axes)))
    # Use the same root support as probability pruning. Very small or
    # nonfinite contractions require the independent numerical score path.
    if len(prior) >= _WIDE_PRUNING_MIN_STATES:
        support = np.flatnonzero(prior)
        root_states = slice(support[0], support[-1] + 1)
    else:
        root_states = slice(None)
    outside = {
        0: np.broadcast_to(
            prior[root_states], (len(root_profiles), len(prior[root_states]))
        )
    }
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
    family_profiles = {0: root_profiles}
    minimum = np.sqrt(np.finfo(float).tiny)
    unstable = np.zeros(len(root_profiles), dtype=bool)
    for parent, siblings in enumerate(model.children):
        if not siblings:
            continue
        parent_outside = outside.pop(parent)
        rows = family_profiles.pop(parent)
        for node in siblings:
            child_rows = profiles[node][rows]
            missing = (
                model.subtree_missing[node]
                if model._subtree_has_missing[node]
                else None
            )
            cavity = parent_outside.copy()
            for sibling in siblings:
                if sibling != node:
                    contribution = edge_parts[sibling][rows]
                    if model._subtree_has_missing[sibling]:
                        contribution[model.subtree_missing[sibling]] = 1.0
                    cavity *= contribution
                    _normalize(cavity)
            descendants = inside[node]
            matrix = matrices[node]
            if model.tree.lengths[node] or node in retention_axes:
                derivative = _edge_derivatives(
                    model,
                    rates,
                    scale,
                    bound,
                    node,
                    matrix,
                    event,
                    node in retention_axes,
                )
                if not parent:
                    derivative = derivative[:, root_states, :]
                denominator = np.einsum("ij,ij->i", cavity, edge_parts[node][rows])
                present = (
                    np.ones(len(rows), dtype=bool) if missing is None else ~missing
                )
                unstable |= present & (denominator < minimum)
                present &= denominator >= minimum
                columns = [
                    2 * model.branch_groups[node],
                    2 * model.branch_groups[node] + 1,
                ]
                if node in retention_axes:
                    columns.append(retention_axes[node])
                for axis, kernel in zip(columns, derivative, strict=True):
                    if descendants.ndim == 1:
                        products = kernel.T[descendants[child_rows]]
                    else:
                        products = (descendants @ kernel.T)[child_rows]
                    numerator = np.einsum("ij,ij->i", cavity, products)
                    scores[present, axis] += numerator[present] / denominator[present]
            if model.children[node]:
                outside[node] = _normalize(
                    cavity @ (matrix if parent else matrix[root_states])
                )
                family_profiles[node] = child_rows
    scores[unstable] = np.nan
    return scores

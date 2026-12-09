"""Reverse-mode scores for the analytically integrated ascertainment probability."""

import numpy as np

from nwkit.wgd_count_model import (
    _SELECTION_PROBABILITY_FLOOR,
    _birth_death_probabilities,
    _union_survival,
)


def _union_score(children):
    absent = 1 - children
    left = np.cumprod(absent, axis=0)
    right = np.cumprod(absent[::-1], axis=0)[::-1]
    slopes = np.ones_like(children)
    slopes[1:] *= left[:-1]
    slopes[:-1] *= right[1:]
    return slopes


def _root_score(children, mean, mode):
    """Differentiate log ascertainment w.r.t. child survivals and log mean."""
    p = 1 / mean
    t = 1 - p
    union = _union_survival(children.T)
    slopes = _union_score(children)
    den_union = p + t * union
    if mode == "observed" or len(children) == 1:
        return slopes * (p / (union * den_union)), p * (1 - union) / den_union
    den_child = p + t * children
    factor = p * (1 + t) + t * t * union
    child_score = p / (children * den_child)
    child_score += slopes * (t * t / factor - t / den_union)
    mean_score = (
        -2 * p * t * (1 - union) / factor
        + p * (1 - union) / den_union
        + (p * (1 - children) / den_child).sum(axis=0)
    )
    return child_score, mean_score


def _edge_score(s, rates, time):
    duplication, loss = rates
    _, _, a, c = _birth_death_probabilities(duplication, loss, time)
    x = abs(duplication - loss) * time
    if x < 1e-3:
        integral = time * (1 + x * (-0.5 + x * (1 / 6 + x * (-1 / 24 + x / 120))))
        slope = time**2 * (-0.5 + x * (1 / 3 + x * (-1 / 8 + x / 30)))
    else:
        exp = np.exp(-x)
        integral = -np.expm1(-x) * time / x
        slope = ((1 + x) * exp - 1) * (time / x) ** 2
    low, high = (0, 1) if loss > duplication else (1, 0)
    attenuation = time * rates.copy()
    attenuation[low] *= -1
    common = -slope * rates / (1 + rates[low] * integral) * rates[low]
    common[low] = (
        (slope * rates[low] - integral) * rates[low] / (1 + rates[low] * integral)
    )
    da = common - attenuation if loss > duplication else common
    dc = common if loss > duplication else common - attenuation
    denominator = c * (1 - s) + s
    out = a * s / denominator
    incoming = (a / denominator) * (c / denominator)
    rate_score = out * (da[:, None] - dc[:, None] * (c * (1 - s) / denominator))
    return (
        out,
        incoming,
        rate_score,
        np.all((s == 0) | (a * s >= _SELECTION_PROBABILITY_FLOOR)),
    )


def _pulse_score(s, pulse):
    n = pulse.multiplicity - 1
    q = pulse.retention
    complement = 1 - q * s
    with np.errstate(divide="ignore"):
        extra = -np.expm1(n * np.log1p(-q * s))
    derivative = n * complement ** (n - 1)
    return (
        s + (1 - s) * extra,
        1 - extra + (1 - s) * derivative * q,
        (1 - s) * derivative * s,
    )


def selection_scores(model, rates, scale, mean, event, variable_nodes):
    """Return per-pattern scores, or defer extreme probabilities to log arithmetic."""
    if model.ascertainment == "root-clades" and len(model.children[0]) > 2:
        return None
    size = len(model.children)
    survivals = [None] * size
    derivatives: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray | None]] = {}
    observations = dict(zip(model.tree.tip_nodes, model.detection, strict=True))
    columns = {node: i for i, node in enumerate(model.tree.tip_nodes)}
    q_columns = {
        node: 2 * model.num_groups + 1 + i for i, node in enumerate(variable_nodes)
    }
    scaled = rates * scale
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        for node in range(size - 1, 0, -1):
            children = model.children[node]
            s = (
                _union_survival(np.stack([survivals[c] for c in children], axis=1))
                if children
                else np.where(model.patterns[:, columns[node]], 0.0, observations[node])
            )
            pulse = (
                event
                if event is not None and event.node == node
                else model._fixed_by_node.get(node)
            )
            time = model.tree.lengths[node]
            rate = scaled[model.branch_groups[node]]
            if pulse is None or (pulse.retention == 0 and node not in q_columns):
                out, incoming, rate_score, safe = _edge_score(s, rate, time)
                q_score = None
            else:
                after, a_in, a_rate, safe_after = _edge_score(
                    s, rate, time * (1 - pulse.fraction)
                )
                middle, p_in, p_q = _pulse_score(after, pulse)
                out, b_in, b_rate, safe_before = _edge_score(
                    middle, rate, time * pulse.fraction
                )
                incoming = b_in * p_in * a_in
                rate_score = b_rate + b_in * p_in * a_rate
                q_score = b_in * p_q
                safe = safe_after and safe_before
            if not safe:
                return None
            survivals[node] = out
            derivatives[node] = incoming, rate_score, q_score
        root = model.children[0]
        root_score, mean_score = _root_score(
            np.stack([survivals[c] for c in root]), mean, model.ascertainment
        )
        adjoints = dict(zip(root, root_score, strict=True))
        scores = np.zeros(
            (len(model.patterns), 2 * model.num_groups + 1 + len(q_columns))
        )
        scores[:, 2 * model.num_groups] = mean_score
        for node in range(1, size):
            adjoint = adjoints.pop(node)
            incoming, rate_score, q_score = derivatives[node]
            start = 2 * model.branch_groups[node]
            scores[:, start : start + 2] += (rate_score * adjoint).T
            if node in q_columns:
                scores[:, q_columns[node]] = adjoint * q_score
            children = model.children[node]
            if children:
                slopes = _union_score(np.stack([survivals[c] for c in children]))
                adjoints.update(
                    zip(children, slopes * (adjoint * incoming), strict=True)
                )
    return scores if np.all(np.isfinite(scores)) else None

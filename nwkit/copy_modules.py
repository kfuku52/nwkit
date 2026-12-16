"""Unsupervised clustering of posterior changes in ordered copy-number states."""

from dataclasses import dataclass

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.linalg import expm
from scipy.special import softmax

from nwkit.ordinary_regression import _validate_ordinary_tree


@dataclass(frozen=True)
class CopyModules:
    """Family rows follow the input. Zero denotes an unassigned family.

    Each edge is identified by the tuple of descendant tip names. The
    probabilities concern the two endpoints, not a count of hidden jumps.
    Scores have one row per module, indexed by the positive label minus one.
    """

    edges: tuple[tuple[str, ...], ...]
    increase: np.ndarray
    decrease: np.ndarray
    variable: np.ndarray
    labels: np.ndarray
    scores: np.ndarray
    concentration: np.ndarray
    support: np.ndarray | None = None


def _topology(tree, names):
    _validate_ordinary_tree(tree, "original", allow_unary_root=True)
    tips = {}
    children = {}
    for node in tree.traverse("postorder"):
        if node.is_leaf:
            tips[node] = (node.name,)
        else:
            if len(node.children) > 2:
                raise ValueError("Expected a bifurcating tree.")
            children[node] = tuple(sorted(node.children, key=tips.__getitem__))
            tips[node] = tuple(sorted(sum((tips[c] for c in children[node]), ())))
    if tuple(sorted(names)) != tips[tree]:
        raise ValueError("Names must match all tree tips exactly once.")
    # Canonical ordering also fixes floating point summation order and
    # the identity of edges in profiles irrespective of input rotation.
    nodes = sorted(tips, key=lambda v: (-len(tips[v]), tips[v]))
    # Unary paths can repeat the same clade. Use a canonical preorder.
    preorder = []
    stack = [tree]
    depth = {tree: 0.0}
    while stack:
        node = stack.pop()
        preorder.append(node)
        for child in reversed(children.get(node, ())):
            depth[child] = depth[node] + child.dist
            stack.append(child)
    height = np.mean([depth[v] for v in nodes if v.is_leaf])
    if not np.isfinite(height) or height <= 0:
        raise ValueError("Invalid mean height.")
    return preorder, children, tuple(tips[v] for v in preorder[1:]), height


def _kernel(n_states, rate, length):
    # Symmetric walk with reflecting endpoints and uniform stationary root.
    q = np.eye(n_states, k=1) + np.eye(n_states, k=-1)
    q -= np.diag(q.sum(axis=1))
    return expm(q * (rate * length / 2))


def _posterior(states, nodes, children, positions, transitions, n_states):
    """Scaled pruning followed by an outside pass for joint edge marginals."""
    root = nodes[0]
    m = len(states)
    inside = {}
    message: dict[object, np.ndarray] = {}
    log_likelihood = np.zeros(m)
    eye = np.eye(n_states)
    for node in reversed(nodes):
        if node.is_leaf:
            values = eye[states[:, positions[node.name]]]
        else:
            first, *rest = children[node]
            values = message[first]
            if rest:
                values = values * message[rest[0]]
            scale = values.sum(axis=1)
            if np.any(scale <= 0):
                raise ArithmeticError("Zero probability for a copy profile.")
            log_likelihood += np.log(scale)
            values = values / scale[:, None]
        inside[node] = values
        if node is not root:
            message[node] = values @ transitions[node].T
    log_likelihood -= np.log(n_states)
    outside = {root: np.full((m, n_states), 1.0 / n_states)}
    result = np.empty((2, m, len(nodes) - 1))
    for edge, child in enumerate(nodes[1:]):
        parent = child.up
        context = outside[parent]
        for sib in children[parent]:
            if sib is not child:
                context = context * message[sib]
        p = transitions[child]
        down = context @ p
        outside[child] = down / down.sum(axis=1, keepdims=True)
        denom = (down * inside[child]).sum(axis=1)
        for direction, part in enumerate((np.triu(p, 1), np.tril(p, -1))):
            result[direction, :, edge] = ((context @ part) * inside[child]).sum(
                axis=1
            ) / denom
    return log_likelihood, result


def _edge_probabilities(tree, names, states, n_states):
    nodes, children, edges, height = _topology(tree, names)
    positions = {name: i for i, name in enumerate(names)}
    grids = [
        {v: _kernel(n_states, rate, v.dist / height) for v in nodes[1:]}
        for rate in (0.25, 1.0, 4.0)
    ]
    result = np.empty((2, len(states), len(edges)))
    # One shared rate per family. Integrate it out using that family's
    # likelihood for the entire tree, once per block.
    width = max(1, 2**20 // (len(nodes) * n_states))
    for begin in range(0, len(states), width):
        sl = slice(begin, begin + width)
        terms = [
            _posterior(states[sl], nodes, children, positions, grid, n_states)
            for grid in grids
        ]
        weights = softmax(np.stack([ll for ll, _ in terms]), axis=0)
        result[:, sl] = sum(
            w[None, :, None] * pair[1] for w, pair in zip(weights, terms, strict=True)
        )
    return edges, result


def _cosine_distances(unit):
    """Condensed upper triangle with bounded temporary matrix storage."""
    n = len(unit)
    distances = np.empty(n * (n - 1) // 2)
    pos = 0
    for start in range(0, n, 256):
        block = unit[start : start + 256] @ unit[start:].T
        for j, row in enumerate(block):
            part = row[j + 1 :]
            np.subtract(1.0, part, out=distances[pos : pos + len(part)])
            pos += len(part)
    return np.clip(distances, 0.0, 2.0, out=distances)


def _member_support(unit):
    """Leave each row out and discount its strongest shared edge."""
    other = unit.sum(axis=0) - unit
    length = np.linalg.norm(other, axis=1, keepdims=True)
    # A cancelling centroid conveys no evidence of common direction.
    valid = length > 64 * np.finfo(float).eps * len(unit)
    products = np.divide(unit * other, length, out=np.zeros_like(unit), where=valid)
    return products.sum(axis=1) - products.max(axis=1, initial=0.0)


def _cluster(profiles, family_ids, minimum, cut, min_support):
    support = np.full(len(profiles), np.nan)
    labels = np.zeros(len(profiles), dtype=int)
    if len(labels) < minimum:
        return labels, support
    # Remove the mean branch pattern (for example, a genome-wide change).
    mean = profiles.mean(axis=0)
    if mean @ mean > 0:
        profiles = profiles - np.outer((profiles @ mean) / (mean @ mean), mean)
    length = np.linalg.norm(profiles, axis=1)
    keep = np.flatnonzero(length > 64 * np.finfo(float).eps * profiles.shape[1])
    if len(keep) < minimum:
        return labels, support
    unit = profiles[keep] / length[keep, None]
    groups = fcluster(
        linkage(_cosine_distances(unit), method="average"), cut, criterion="distance"
    )
    counts = np.bincount(groups)
    clusters: dict[int, list[int]] = {}
    for row, group in enumerate(groups):
        if counts[group] >= minimum:
            clusters.setdefault(group, []).append(row)
    retained = []
    for rows in clusters.values():
        while len(rows) >= minimum:
            values = _member_support(unit[rows])
            worst = int(values.argmin())
            if min_support == 0 or values[worst] >= min_support:
                indices = keep[rows].tolist()
                support[indices] = values
                retained.append(indices)
                break
            # Sorted family IDs provide deterministic tie breaking.
            rows.pop(worst)
    for label, indices in enumerate(
        sorted(retained, key=lambda v: (-len(v), family_ids[v[0]])), 1
    ):
        labels[indices] = label
    return labels, support


def discover_modules(
    tree,
    names,
    family_ids,
    counts,
    *,
    channel="dosage",
    minimum=5,
    cut=0.35,
    min_support=0.0,
    dosage_top=2048,
):
    """Cluster family-by-tip counts without using traits, annotations or seeds.

    dosage separates zero and successive powers of two through dosage_top.
    Set dosage_top=16 for the original six-state model.
    presence uses two states. A positive label only indicates similarity.
    concentration is the largest single edge's share of squared signed
    changes averaged across module members, before background removal.
    Positive min_support iteratively prunes members with weak agreement
    after discounting their strongest matching edge. Zero disables pruning.
    """
    if channel not in ("dosage", "presence"):
        raise ValueError("Unknown copy-number channel.")
    if not isinstance(minimum, (int, np.integer)) or minimum < 2 or not 0 < cut < 2:
        raise ValueError("Expected minimum >= 2 and 0 < cut < 2.")
    if not 0 <= min_support <= 1:
        raise ValueError("Expected 0 <= min_support <= 1.")
    if (
        not len(family_ids)
        or len(set(family_ids)) != len(family_ids)
        or not all(isinstance(v, str) and v.strip() for v in family_ids)
    ):
        raise ValueError("Expected nonempty unique family IDs.")
    counts = np.asarray(counts, dtype=float)
    if (
        counts.shape != (len(family_ids), len(names))
        or not np.isfinite(counts).all()
        or np.any(counts < 0)
        or np.any(counts != np.floor(counts))
    ):
        raise ValueError("Expected finite nonnegative integer family-by-tip counts.")
    if (
        not isinstance(dosage_top, (int, np.integer))
        or not 16 <= dosage_top <= 2**52
        or int(dosage_top) & (int(dosage_top) - 1)
    ):
        raise ValueError("dosage_top must be a power of two from 16 to 2**52.")
    order = np.argsort(np.asarray(family_ids))
    ids = np.asarray(family_ids)[order]
    data = counts[order]
    binary = channel == "presence"
    # Keep the same state space across species subsets, independent of their maxima.
    thresholds = [1] if binary else [2**i for i in range(int(dosage_top).bit_length())]
    states = np.digitize(data, thresholds)
    variable = np.ptp(states, axis=1) > 0
    unique, inv = np.unique(states, axis=0, return_inverse=True)
    edges, prob = _edge_probabilities(tree, names, unique, len(thresholds) + 1)
    increase, decrease = prob[:, inv.ravel()]
    change = increase - decrease
    labels = np.zeros(len(ids), dtype=int)
    support = np.full(len(ids), np.nan)
    labels[variable], support[variable] = _cluster(
        change[variable], ids[variable], minimum, cut, min_support
    )
    scores = np.empty((labels.max(), len(names)))
    concentration = np.empty(len(scores))
    values = states.astype(float) if binary else np.log1p(data)
    for idx in range(len(scores)):
        members = labels == idx + 1
        z = values[members]
        scores[idx] = (
            (z - z.mean(axis=1, keepdims=True)) / z.std(axis=1, keepdims=True)
        ).mean(axis=0)
        energy = np.square(change[members]).mean(axis=0)
        concentration[idx] = energy.max() / energy.sum()
    restore = np.argsort(order)
    return CopyModules(
        edges,
        increase[restore],
        decrease[restore],
        variable[restore],
        labels[restore],
        scores,
        concentration,
        support[restore],
    )

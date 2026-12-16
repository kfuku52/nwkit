"""Unsupervised clustering of posterior changes in copy number."""

from dataclasses import dataclass

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.linalg import expm
from scipy.special import ndtr, softmax, stdtr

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


def _inside(
    states, nodes, children, positions, transitions, n_states, prior, emissions
):
    """Scaled conditional likelihoods shared by inference and held-tip prediction."""
    root = nodes[0]
    m = len(states)
    inside = {}
    message: dict[object, np.ndarray] = {}
    log_likelihood = np.zeros(m)
    eye = np.eye(n_states)
    for node in reversed(nodes):
        if node.is_leaf:
            observed = states[:, positions[node.name]]
            values = (
                eye[observed] if emissions is None else emissions(node.name, observed)
            )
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
    if prior is None:
        prior = np.full(n_states, 1.0 / n_states)
        log_likelihood -= np.log(n_states)
    else:
        log_likelihood += np.log(inside[root] @ prior)
    return log_likelihood, inside, message, prior


def _outside(nodes, children, transitions, message, prior, m):
    """Send evidence excluding the child's subtree down each edge."""
    outside = {nodes[0]: np.broadcast_to(prior, (m, len(prior)))}
    for child in nodes[1:]:
        parent = child.up
        context = outside[parent]
        for sib in children[parent]:
            if sib is not child:
                context = context * message[sib]
        down = context @ transitions[child]
        marginal = down / down.sum(axis=1, keepdims=True)
        if not child.is_leaf:
            outside[child] = marginal
        yield child, context, down, marginal


def _posterior(
    states,
    nodes,
    children,
    positions,
    transitions,
    n_states,
    *,
    prior=None,
    emissions=None,
    events=None,
):
    """Scaled pruning followed by an outside pass for joint edge marginals."""
    m = len(states)
    log_likelihood, inside, message, prior = _inside(
        states, nodes, children, positions, transitions, n_states, prior, emissions
    )
    result = np.empty((2, m, len(nodes) - 1))
    for edge, (child, context, down, _) in enumerate(
        _outside(nodes, children, transitions, message, prior, m)
    ):
        p = transitions[child]
        denom = (down * inside[child]).sum(axis=1)
        parts = (np.triu(p, 1), np.tril(p, -1)) if events is None else events[child]
        for direction, part in enumerate(parts):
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


def _hurdle_kernel(rate, length, grid):
    """Joint occupancy and reflected diffusion on a positive log2 grid."""
    n = len(grid)
    step = grid[1] - grid[0]
    jump = rate / (2 * step**2)
    walk = jump * (np.eye(n, k=1) + np.eye(n, k=-1))
    walk -= np.diag(walk.sum(axis=1))
    # A gain starts at one copy, independent of any pre-loss dosage.
    generator = np.zeros((n + 1, n + 1))
    generator[0, 0] = -rate / 2
    generator[0, 1] = rate / 2
    generator[1:, 0] = rate / 2
    generator[1:, 1:] = walk - rate / 2 * np.eye(n)
    p = expm(length * generator)
    # Kill the walk on loss. A positive endpoint alone does not imply survival.
    retained = np.zeros_like(p)
    retained[1:, 1:] = expm(length * generator[1:, 1:])
    return p, retained


def _hurdle_grid():
    # Smooth observations on the log axis. Fix the support across tip refits.
    grid = np.linspace(0, 12, 17)
    n = len(grid) + 1
    prior = np.r_[0.5, np.full(n - 1, 0.5 / (n - 1))]

    return grid, prior


def _hurdle_table(observed, grid):
    """Observation likelihood before false negatives, indexed by count and state."""
    ll = np.empty((len(observed), len(grid) + 1))
    absent = observed == 0
    ll[:, 0] = absent
    ll[absent, 1:] = 0
    # Discretized Gaussian observation in log2 units. Fold the two tails
    # into counts 1 and 4096+ to keep the emission distribution proper.
    y = np.minimum(observed[~absent, None], 4096)
    left = np.where(y == 1, -np.inf, np.log2(y - 0.5))
    right = np.where(y == 4096, np.inf, np.log2(y + 0.5))
    low, high = (left - grid) / 0.375, (right - grid) / 0.375
    ll[~absent, 1:] = np.where(
        low >= 0, ndtr(-low) - ndtr(-high), ndtr(high) - ndtr(low)
    )
    return ll


def _hurdle_emissions(counts, grid, missing):
    observed, codes = np.unique(np.minimum(counts, 4096), return_inverse=True)
    table = _hurdle_table(observed, grid)

    def emissions(name, index):
        ll = table[index]
        miss = missing[name]
        ll[:, 1:] *= 1 - miss
        ll[ll[:, 0] == 1, 1:] = miss
        return ll

    return codes.reshape(counts.shape), emissions


_HURDLE_RATES = (0.25, 1.0, 4.0)


def _hurdle_probabilities(tree, names, counts, binary, missing):
    nodes, children, edges, height = _topology(tree, names)
    positions = {name: i for i, name in enumerate(names)}
    grid, prior = _hurdle_grid()
    n = len(prior)
    codes, emissions = _hurdle_emissions(counts, grid, missing)
    models = []
    for rate in _HURDLE_RATES:
        transitions = {}
        events = {}
        for node in nodes[1:]:
            p, retained = _hurdle_kernel(rate, node.dist / height, grid)
            transitions[node] = p
            if binary:
                up = np.zeros_like(p)
                down = np.zeros_like(p)
                up[0, 1:] = p[0, 1:]
                down[1:, 0] = p[1:, 0]
                events[node] = (up, down)
            else:
                events[node] = (np.triu(retained, 1), np.tril(retained, -1))
        models.append((transitions, events))
    result = np.empty((2, len(counts), len(edges)))
    width = max(1, 2**20 // (len(nodes) * n))
    for begin in range(0, len(counts), width):
        sl = slice(begin, begin + width)
        terms = [
            _posterior(
                codes[sl],
                nodes,
                children,
                positions,
                p,
                n,
                prior=prior,
                emissions=emissions,
                events=events,
            )
            for p, events in models
        ]
        weights = softmax(np.stack([v[0] for v in terms]), axis=0)
        result[:, sl] = sum(
            w[None, :, None] * pair[1] for w, pair in zip(weights, terms, strict=True)
        )
    return edges, result[0], result[1]


def _positive_scores(data):
    """Standardize among detections only. No dosage contribution for absences."""
    keep = data > 0
    values = np.log(np.maximum(data, 1))
    count = keep.sum(axis=1, keepdims=True).clip(min=1)
    centered = (values - values.sum(axis=1, keepdims=True) / count) * keep
    sd = np.sqrt(np.square(centered).sum(axis=1, keepdims=True) / count)
    return np.divide(centered, sd, out=np.zeros_like(centered), where=sd > 0)


def _combine_gaussians(left, right):
    """Combine independent estimates of one node, in units of diffusion rate."""
    x, u = left
    y, v = right
    return x + (y - x) * (u / (u + v)), u * (v / (u + v))


def _brownian_probabilities(tree, names, values):
    """Marginal signs of log1p increments with flat root and scale prior 1/rate."""
    nodes, children, edges, height = _topology(tree, names)
    positions = {name: i for i, name in enumerate(names)}
    lengths = {v: v.dist / height for v in nodes[1:]}
    # Each bifurcation contributes one independent contrast. Center first
    # so constant families stay exactly zero even along long unary paths.
    reference = positions[min(names)]
    y = values - values[:, reference : reference + 1]
    ss = np.zeros(len(values))
    below: dict[object, tuple[np.ndarray, float]] = {}
    upward: dict[object, tuple[np.ndarray, float]] = {}
    for node in reversed(nodes):
        if node.is_leaf:
            below[node] = y[:, positions[node.name]], 0.0
        else:
            first, *rest = children[node]
            estimate = upward[first]
            if rest:
                other = upward[rest[0]]
                ss += (estimate[0] - other[0]) ** 2 / (estimate[1] + other[1])
                estimate = _combine_gaussians(estimate, other)
            below[node] = estimate
        if node is not tree:
            x, u = below[node]
            upward[node] = x, u + lengths[node]

    df = len(names) - 1
    scale = np.sqrt(ss / df)
    variable = scale > 0
    # Removing an edge leaves two independent endpoint estimates x and y
    # with error variances u and v per unit rate. Given their difference,
    # the increment has mean (x-y)*l/(l+u+v), variance rate*l*(u+v)/(l+u+v).
    # Integrating the rate yields a Student t with n-1 degrees of freedom.
    above: dict[object, tuple[np.ndarray, float]] = {}
    increase = np.zeros((len(values), len(edges)))
    decrease = np.zeros_like(increase)
    for edge, child in enumerate(nodes[1:]):
        parent = child.up
        context = above.get(parent)
        for sibling in children[parent]:
            if sibling is not child:
                other = upward[sibling]
                context = (
                    other if context is None else _combine_gaussians(context, other)
                )
        if context is None:
            # A stem above every tip is uninformative under a flat root.
            increase[variable, edge] = decrease[variable, edge] = 0.5
            continue
        outside, v = context
        length = lengths[child]
        above[child] = outside, v + length
        inside, u = below[child]
        noise = u + v
        z = (inside - outside) * np.sqrt(length / (noise + length) / noise)
        t = z[variable] / scale[variable]
        increase[variable, edge] = stdtr(df, t)
        decrease[variable, edge] = stdtr(df, -t)
    # Constants have no estimable diffusion rate. Report no change.
    return edges, increase, decrease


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


def _validated_counts(names, family_ids, counts):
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
    return counts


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
    dosage_top=None,
    dosage_model="ctmc",
    false_negative=None,
):
    """Cluster family-by-tip counts without using traits, annotations or seeds.

    dosage separates zero and successive powers of two through dosage_top.
    Set dosage_top=16 for the original six-state model.
    dosage_model="brownian" uses continuous log1p counts with no bins.
    dosage_model="hurdle" separates occupancy from positive log dosage.
    false_negative maps every tip to its assumed detection failure probability.
    Presence uses two states for ctmc and brownian. A positive label only indicates similarity.
    concentration is the largest single edge's share of squared signed
    changes averaged across module members, before background removal.
    Positive min_support iteratively prunes members with weak agreement
    after discounting their strongest matching edge. Zero disables pruning.
    """
    if channel not in ("dosage", "presence"):
        raise ValueError("Unknown copy-number channel.")
    if dosage_model not in ("ctmc", "brownian", "hurdle"):
        raise ValueError("Expected dosage_model to be ctmc, brownian or hurdle.")
    if not isinstance(minimum, (int, np.integer)) or minimum < 2 or not 0 < cut < 2:
        raise ValueError("Expected minimum >= 2 and 0 < cut < 2.")
    if not 0 <= min_support <= 1:
        raise ValueError("Expected 0 <= min_support <= 1.")
    counts = _validated_counts(names, family_ids, counts)
    if dosage_top is None:
        dosage_top = 2048
    elif dosage_model != "ctmc":
        raise ValueError("dosage_top only applies to the CTMC dosage model.")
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
    values = (data > 0).astype(float) if binary else np.log1p(data)
    if false_negative is not None and dosage_model != "hurdle":
        raise ValueError("false_negative requires the hurdle model.")
    if dosage_model == "hurdle":
        missing = (
            dict.fromkeys(names, 0.0) if false_negative is None else false_negative
        )
        if set(missing) != set(names) or not all(0 <= v < 1 for v in missing.values()):
            raise ValueError("Expected a false_negative probability in [0,1) per tip.")
        if binary:
            variable = np.ptp(values, axis=1) > 0
        else:
            variable = data.max(axis=1) > np.where(data > 0, data, np.inf).min(axis=1)
            values = _positive_scores(data)
        edges, increase, decrease = _hurdle_probabilities(
            tree, names, data, binary, missing
        )
    elif dosage_model == "brownian" and not binary:
        variable = np.ptp(values, axis=1) > 0
        edges, increase, decrease = _brownian_probabilities(tree, names, values)
    else:
        # Keep the same state space across species subsets, independent of their maxima.
        thresholds = (
            [1] if binary else [2**i for i in range(int(dosage_top).bit_length())]
        )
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
    for idx in range(len(scores)):
        members = labels == idx + 1
        z = values[members]
        if dosage_model == "hurdle" and not binary:
            scores[idx] = z.mean(axis=0)
        else:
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

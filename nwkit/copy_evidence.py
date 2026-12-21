"""Exploratory support diagnostics and leave-one-out expansion of copy modules."""

from dataclasses import dataclass

import numpy as np

from nwkit.copy_modules import _cluster, _member_support, _topology


@dataclass(frozen=True)
class ModuleEvidence:
    """Module arrays follow label minus one, family arrays follow input order."""

    common: np.ndarray
    strength: np.ndarray
    matched_tail: np.ndarray
    null_count: np.ndarray
    null_max: np.ndarray
    target: np.ndarray
    score: np.ndarray
    support: np.ndarray
    cutoff: np.ndarray
    proposed: np.ndarray


def _unit(change):
    mean = change.mean(axis=0)
    if mean @ mean > 0:
        change = change - np.outer((change @ mean) / (mean @ mean), mean)
    length = np.linalg.norm(change, axis=1, keepdims=True)
    return np.divide(
        change,
        length,
        out=np.zeros_like(change),
        where=length > 64 * np.finfo(float).eps * change.shape[1],
    )


def _predict(prob, unit, labels):
    # Expected log predictive ratio of ternary edge outcomes, against
    # the catalog. These marginal edge scores are not a tree likelihood.
    background = (prob.sum(axis=0) + 1) / (len(prob) + 3)
    n = labels.max(initial=0)
    target = labels.copy()
    scores = np.full(len(labels), np.nan)
    support = np.full(len(labels), np.nan)
    cutoff = np.empty(n)
    proposed = np.zeros(len(labels), dtype=bool)
    if not n:
        return target, scores, support, cutoff, proposed
    weights = np.empty((n, prob.shape[1]))
    centroids = np.empty((n, unit.shape[1]))
    prior = 5 * background
    for i in range(n):
        rows = np.flatnonzero(labels == i + 1)
        total = prob[rows].sum(axis=0) + prior
        weights[i] = np.log(total / ((len(rows) + 5) * background))
        centroids[i] = unit[rows].sum(axis=0)
        held = np.log((total - prob[rows]) / ((len(rows) + 4) * background))
        scores[rows] = (prob[rows] * held).sum(axis=1)
        support[rows] = _member_support(unit[rows])
        cutoff[i] = max(0, np.quantile(scores[rows], 0.1))
    centroids /= np.maximum(np.linalg.norm(centroids, axis=1, keepdims=True), 1e-14)
    candidates = np.flatnonzero(labels == 0)
    for start in range(0, len(candidates), 256):
        part = candidates[start : start + 256]
        values = prob[part] @ weights.T
        best = values.argmax(axis=1)
        target[part] = best + 1
        scores[part] = values.max(axis=1)
        product = unit[part] * centroids[best]
        support[part] = product.sum(axis=1) - product.max(axis=1, initial=0)
        proposed[part] = scores[part] > cutoff[best]
    return target, scores, support, cutoff, proposed


def _bins(x, k):
    return np.searchsorted(np.quantile(x, np.arange(1, k) / k), x)


def _matched(unit, labels, turnover, occupied, source, reps, rng):
    # Draw sets without replacement with the same bin multiplicities.
    bins = (_bins(turnover, 5) * 5 + _bins(occupied.mean(axis=1), 5)) * 3
    if np.unique(source).size > 1:
        diff = occupied[:, source].mean(axis=1) - occupied[:, ~source].mean(axis=1)
        bins += _bins(diff, 3)
    pools = {b: np.flatnonzero(bins == b) for b in np.unique(bins)}
    result = []
    for label in range(1, labels.max(initial=0) + 1):
        members = labels == label
        observed = _member_support(unit[members]).sum()
        choices = []
        for b, n in zip(*np.unique(bins[members], return_counts=True), strict=True):
            pool = pools[b]
            choices.append(
                np.stack([rng.choice(pool, n, replace=False) for _ in range(reps)])
            )
        sets = np.column_stack(choices)
        exceed = sum(
            _member_support(unit[idx]).sum() >= observed - 1e-12 for idx in sets
        )
        result.append((1 + exceed) / (1 + reps))
    return np.array(result)


def _edge_strata(tree, names, source):
    nodes, _, edges, height = _topology(tree, names)
    fractions = dict(zip(names, source, strict=True))
    length = _bins([v.dist / height for v in nodes[1:]], 3)
    size = np.array([min(2, (len(e) - 1).bit_length()) for e in edges])
    fraction = [np.mean([fractions[k] for k in e]) for e in edges]
    group = (size * 3 + length) * 3 + np.digitize(fraction, [0.25, 0.75])
    return [np.flatnonzero(group == k) for k in np.unique(group)]


def _strength(labels, support):
    selected = labels > 0
    return np.bincount(labels[selected], weights=support[selected])[1:]


def module_evidence(
    tree,
    names,
    family_ids,
    counts,
    fit,
    *,
    strata=None,
    minimum,
    cut,
    min_support,
    matched=99,
    recluster=19,
    seed=0,
):
    """Assess fixed groups and rerun selection on stratified edge shuffles.

    Supply the original discovery settings. Neither the matched-set tail nor
    the maxima under edge shuffles are phylogenetic significance guarantees.
    """
    for count in (matched, recluster):
        if not isinstance(count, (int, np.integer)) or count < 1:
            raise ValueError("Expected positive resampling counts.")
    source = np.zeros(len(names)) if strata is None else np.asarray(strata)
    if source.shape != (len(names),) or not np.isin(source, [0, 1]).all():
        raise ValueError("Expected a binary source vector.")
    if _topology(tree, names)[2] != fit.edges:
        raise ValueError("Incompatible tree edges.")
    x = np.asarray(counts)
    ids = np.asarray(family_ids)
    if (
        x.shape != (len(fit.labels), len(names))
        or ids.shape != fit.labels.shape
        or len(set(ids)) != len(ids)
    ):
        raise ValueError("Incompatible family catalog.")
    order = np.argsort(ids)
    idx = order[fit.variable[order]]
    up, down = fit.increase[idx], fit.decrease[idx]
    change = up - down
    labels = fit.labels[idx]
    score = np.full(len(ids), np.nan)
    support = score.copy()
    proposed = np.zeros(len(ids), dtype=bool)
    target = np.zeros(len(ids), dtype=int)
    strength = _strength(labels, fit.support[idx])
    counts_null = np.zeros(recluster, dtype=int)
    maxima = np.zeros(recluster)
    if not len(idx):
        return ModuleEvidence(
            np.zeros(len(fit.edges)),
            strength,
            np.empty(0),
            counts_null,
            maxima,
            target,
            score,
            support,
            np.empty(0),
            proposed,
        )
    unit = _unit(change)
    prob = np.hstack((up, down, np.maximum(0, 1 - up - down)))
    target[idx], score[idx], support[idx], cutoff, proposed[idx] = _predict(
        prob, unit, labels
    )
    proposed &= support >= min_support
    a, b = np.random.SeedSequence(seed).spawn(2)
    tail = _matched(
        unit,
        labels,
        np.linalg.norm(change, axis=1),
        x[idx] > 0,
        source.astype(bool),
        matched,
        np.random.default_rng(a),
    )
    groups = _edge_strata(tree, names, source)
    rng = np.random.default_rng(b)
    shuffled = np.empty_like(change)
    for rep in range(recluster):
        for edges in groups:
            shuffled[:, edges] = rng.permuted(change[:, edges], axis=1)
        clusters, values = _cluster(shuffled, ids[idx], minimum, cut, min_support)
        counts_null[rep] = clusters.max(initial=0)
        maxima[rep] = _strength(clusters, values).max(initial=0)
    return ModuleEvidence(
        change.mean(axis=0),
        strength,
        tail,
        counts_null,
        maxima,
        target,
        score,
        support,
        cutoff,
        proposed,
    )

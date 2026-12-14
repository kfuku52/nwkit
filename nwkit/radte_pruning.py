"""Category-wise scaled pruning on immutable subtree pattern classes."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext

import numpy as np
from scipy.special import logsumexp

from nwkit._sequence import PatternBlock

# Bound the lifetime of transition tables and the per-worker reverse workspace.
_TRANSITION_CACHE_BYTES = 64 * 1024**2
_FORWARD_CACHE_BYTES = 96 * 1024**2
_WORKSPACE_BYTES = 128 * 1024**2


def pattern_blocks(likelihood):
    tips = {n: i for i, n in enumerate(likelihood.chronology.gene.leaves())}
    order = np.asarray(
        [
            (
                likelihood.edge_id.get(n, len(likelihood.edges)),
                *(
                    (-1, tips[n])
                    if n.is_leaf
                    else tuple(likelihood.edge_id[child] for child in n.children)
                ),
            )
            for n in likelihood.postorder
        ],
        dtype=np.intp,
    )
    states = len(likelihood.pi)
    per_pattern = len(order) * (3 * states + 2) * 8
    width = max(1, min(1024, _WORKSPACE_BYTES // per_pattern))
    blocks = []
    for start in range(0, len(likelihood.counts), width):
        columns = slice(start, start + width)
        masks = np.ascontiguousarray(likelihood.patterns[:, columns], dtype=np.uint64)
        blocks.append((columns, PatternBlock(order, masks, states)))
    return blocks


def _invariant_logp(likelihood):
    common = np.bitwise_and.reduce(likelihood.patterns, axis=0)
    allowed = (common[:, None] >> np.arange(len(likelihood.pi), dtype=common.dtype)) & 1
    with np.errstate(divide="ignore"):
        return np.log(allowed @ likelihood.pi)


def _edge_slots(lengths):
    # Shared branch lengths need only one transition and derivative per category.
    unique, inverse = np.unique(lengths, return_inverse=True)
    return unique, np.ascontiguousarray(inverse, dtype=np.intp)


def evaluate(likelihood, lengths, derivatives):
    """Reduce pattern counts into class adjoints before differentiating edges.

    A likelihood-only forward pass gives the class probabilities. The reverse
    pass reuses cached partials or rebuilds bounded blocks, avoiding a dense
    categories x branches x patterns score tensor.
    """
    lengths = np.asarray(lengths, dtype=float)
    edges = len(likelihood.edges)
    if (
        lengths.shape != (edges,)
        or not np.isfinite(lengths).all()
        or np.any(lengths <= 0)
    ):
        raise ValueError("Sequence likelihood requires finite positive branch lengths.")
    unique, slots = _edge_slots(lengths)
    rates, counts, pi = likelihood.rates, likelihood.counts, likelihood.pi
    positive = np.flatnonzero(rates > 0)
    values = np.empty((len(rates), len(counts)))
    if len(positive) != len(rates):
        values[rates == 0] = _invariant_logp(likelihood)
    cache = [None] * len(rates)
    table_bytes = len(unique) * len(pi) ** 2 * 8
    retain = derivatives and table_bytes * len(positive) <= _TRANSITION_CACHE_BYTES
    workers = min(likelihood.sequence_threads, len(positive))
    blocks = likelihood.blocks
    work_bytes = sum(b.classes for _, b in blocks) * (2 * len(pi) + 2) * 8
    keep = derivatives and work_bytes * len(positive) <= _FORWARD_CACHE_BYTES
    saved = [[None] * len(blocks) for _ in rates] if keep else None

    def forward(i):
        matrices = likelihood._transition_tables(unique, rates[i], False)
        if retain:
            cache[i] = matrices
        for j, (columns, block) in enumerate(blocks):
            if saved is None:
                block.evaluate(matrices, slots, pi, values[i, columns])
            else:
                saved[i][j] = block.evaluate(matrices, slots, pi, values[i, columns])

    def backward(i):
        matrices = cache[i]
        if matrices is None:
            matrices = likelihood._transition_tables(unique, rates[i], False)
        slopes = likelihood._transition_tables(unique, rates[i], True)
        for j, (columns, block) in enumerate(blocks):
            block.evaluate(
                matrices,
                slots,
                pi,
                values[i, columns],
                slopes,
                mass[i, columns],
                scores[i],
                None if saved is None else saved[i][j],
            )

    pool = ThreadPoolExecutor(max_workers=workers) if workers > 1 else nullcontext()
    with pool as executor:
        dispatch = executor.map if executor else map
        list(dispatch(forward, positive))
        values += np.log(likelihood.weights)[:, None]
        total = logsumexp(values, axis=0)
        nll = -float(total @ counts)
        if not derivatives:
            return nll, None, None, None
        mass = np.exp(values - total) * counts
        scores = np.zeros((len(rates), edges))
        list(dispatch(backward, positive))
    return nll, -scores.sum(axis=0), mass.sum(axis=1), scores @ lengths

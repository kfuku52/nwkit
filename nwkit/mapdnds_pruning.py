"""One codon pruning adjoint for both ML scores and mapped substitutions."""

from functools import partial

import numpy as np

from nwkit._sequence import codon_scores, codon_sweep
from nwkit.radte_pruning import (
    _FORWARD_CACHE_BYTES,
    _TRANSITION_CACHE_BYTES,
    Workers,
    _category_logsumexp,
    pattern_blocks,
    workspace_bytes,
)
from nwkit.radte_sequence import gamma_rates

# Below 1,024 edges the full transition and adjoint need at most about
# 62 MiB per rate. Above it, cap each lane by compressed row count.
_TILE_ROWS = 6144
_TILE_EDGES = 1024


def use_tiles(model):
    return len(model.edges) >= _TILE_EDGES


def tile_plan(model):
    workers = model.workers
    if not hasattr(workers, "tiles"):
        # Keep the ordinary traversal's independent memory limits intact
        # for callers using SequenceLikelihood.value_gradient directly.
        workers.tiles = (
            pattern_blocks(model, tile_rows=_TILE_ROWS),
            Workers(model, tiled=True),
        )
    return workers.tiles


def _posterior(logp, log_weights, counts):
    joint = logp + log_weights
    total = _category_logsumexp(joint)
    if not np.isfinite(total).all():
        raise ValueError(
            "Impossible codon pattern under the specified model and branch lengths."
        )
    return total, np.exp(joint - total) * counts


def tiled_scores(model, parameters, columns):
    """Stream a block through all categories, retaining only cut-edge messages."""
    blocks, workers = tile_plan(model)
    rates = model.rates
    categories = range(len(rates))
    scores = np.zeros((len(rates), len(model.edges), columns))
    logp = np.empty((len(rates), len(model.counts)))
    total = np.empty(len(model.counts))
    log_weights = np.log(model.weights)[:, None]
    size = max(1, max(block.checkpoint_size for _, block in blocks))
    if not hasattr(workers.local, "boundaries"):
        workers.local.boundaries = np.empty((len(rates), size))
    boundaries = workers.local.boundaries

    def traverse(section, block, mass, i):
        codon_sweep(
            block,
            model.pi,
            logp[i, section],
            boundaries[i],
            workers.scratch(),
            workers.team(),
            mass=None if mass is None else mass[i],
            result=scores[i],
            **parameters[i],
        )

    for section, block in blocks:
        workers.apply(partial(traverse, section, block, None), categories)
        total[section], mass = _posterior(
            logp[:, section], log_weights, model.counts[section]
        )
        workers.apply(partial(traverse, section, block, mass), categories)
    return float(total @ model.counts), scores


def edge_scores(model, lengths, make_tables, reduce_scores):
    """Consume each category's matrix adjoints after reducing site blocks."""
    rates, counts, pi = model.rates, model.counts, model.pi
    workers, blocks = model.workers, model.blocks
    unique, slots = np.unique(lengths, return_inverse=True)
    slots = np.ascontiguousarray(slots.reshape(-1), dtype=np.intp)
    categories = range(len(rates))
    cache = [None] * len(rates)
    results = [None] * len(rates)
    logp = np.empty((len(rates), len(counts)))
    log_weights = np.log(model.weights)[:, None]
    total = np.empty(len(counts))
    n = len(pi)
    bounded = len(rates) * len(lengths) * n * n * 8 <= _TRANSITION_CACHE_BYTES
    retain = len(rates) * len(unique) * n * n * 8 <= _TRANSITION_CACHE_BYTES
    save = (
        bounded
        and max(
            workspace_bytes(n, block.classes, block.live_rows, derivatives=False)
            for _, block in blocks
        )
        * len(rates)
        <= 2 * _FORWARD_CACHE_BYTES
    )
    buffers = workers.buffers(len(rates)) if save else None
    saved = [None] * len(rates)

    # Reuse bounded edge buffers for successive optimizer evaluations.
    # Category ownership is stable even when worker thread IDs change.
    shape = (len(rates), len(lengths), n, n)
    if bounded:
        if (
            not hasattr(workers.local, "adjoints")
            or workers.local.adjoints.shape != shape
        ):
            workers.local.adjoints = np.empty(shape)
        scores = list(workers.local.adjoints)
    else:
        scores = [None] * len(rates)

    def forward(i):
        tables = cache[i]
        if tables is None:
            tables = make_tables(unique, i)
            if retain:
                cache[i] = tables
        for columns, block in batch:
            saved[i] = block.evaluate(
                tables,
                slots,
                pi,
                logp[i, columns],
                workers=workers.team(),
                scratch=buffers[i] if buffers is not None else workers.scratch(),
                save=save,
            )

    def backward(i):
        tables = cache[i]
        if tables is None:
            tables = make_tables(unique, i)
        if scores[i] is None:
            scores[i] = np.empty((len(lengths), n, n))
        if first:
            scores[i].fill(0.0)
        for columns, block in batch:
            block.evaluate(
                tables,
                slots,
                pi,
                logp[i, columns],
                mass=mass[i, columns],
                matrix_gradient=scores[i],
                saved=saved[i],
                workers=workers.team(),
                scratch=buffers[i] if buffers is not None else workers.scratch(),
            )
        if last:
            results[i] = reduce_scores(i, scores[i], unique, slots)
            scores[i] = cache[i] = None

    mass = np.empty_like(logp)
    batches = [[b] for b in blocks] if save else [blocks]
    for j, batch in enumerate(batches):
        first = j == 0
        last = j + 1 == len(batches)
        workers.apply(forward, categories)
        section = slice(batch[0][0].start, batch[-1][0].stop)
        total[section], mass[:, section] = _posterior(
            logp[:, section], log_weights, counts[section]
        )
        workers.apply(backward, categories)
    return float(total @ counts), np.asarray(results)


def generator_scores(model):
    """Directions of the mean-rate-normalized generator in its eigenbasis."""
    src, dst, transition, nonsynonymous = model.codon_profile.edges
    result = np.zeros((2, len(model.pi), len(model.pi)))
    for dq, which in zip(result, (transition, nonsynonymous), strict=True):
        dq[src, dst] = model.q[src, dst] * which
        row = dq.sum(axis=1)
        np.fill_diagonal(dq, -row)
        dq -= (model.pi @ row) * model.q
        dq[:] = model.right @ dq @ model.left
    return result


def fit_scores(model, lengths, names):
    directions = generator_scores(model)
    left = np.ascontiguousarray(model.left)

    def tables(unique, i):
        return model._transition_tables(
            unique, model.rates[i], False, model.workers.team()
        )

    def reduce(i, adjoint, unique, slots):
        return codon_scores(
            adjoint,
            lengths,
            model.rates[i],
            left,
            model.right,
            model.eigenvalues,
            directions,
            model.workers.team(),
        )

    if use_tiles(model):
        parameters = [
            dict(
                factors=np.expm1(model.eigenvalues * lengths[:, None] * rate),
                directions=directions.reshape(2, -1),
                lengths=np.ascontiguousarray(lengths),
                left=left,
                right=model.right,
                eigen=model.eigenvalues,
                rate=rate,
            )
            for rate in model.rates
        ]
        ll, scores = tiled_scores(model, parameters, 3)
    else:
        ll, scores = edge_scores(model, lengths, tables, reduce)
    shared = dict(
        zip(("kappa", "omega"), scores[:, :, 1:].sum(axis=(0, 1)), strict=True)
    )
    if "gamma_shape" in names:
        # Only differentiate the four scalar rate multipliers numerically.
        # The remaining chain rule uses the existing length derivatives.
        shape, k = model.gamma_shape, model.gamma_categories
        h = 1e-5
        delta = gamma_rates(shape * np.exp(h), k) - gamma_rates(shape * np.exp(-h), k)
        shared["gamma_shape"] = (scores[:, :, 0] @ lengths) @ (
            delta / (2 * h * model.rates)
        )
    return (
        -ll,
        -scores[:, :, 0].sum(axis=0),
        -np.array([shared[name] for name in names]),
    )

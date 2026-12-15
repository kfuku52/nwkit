"""One codon pruning adjoint for both ML scores and mapped substitutions."""

import numpy as np

from nwkit._sequence import codon_scores
from nwkit.radte_pruning import (
    _FORWARD_CACHE_BYTES,
    _TRANSITION_CACHE_BYTES,
    _category_logsumexp,
    workspace_bytes,
)
from nwkit.radte_sequence import gamma_rates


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
        joint = logp[:, section] + log_weights
        total[section] = _category_logsumexp(joint)
        if not np.isfinite(total[section]).all():
            raise ValueError(
                "Impossible codon pattern under the specified model and branch lengths."
            )
        mass[:, section] = np.exp(joint - total[section]) * counts[section]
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

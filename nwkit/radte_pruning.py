"""Category-wise scaled pruning on immutable subtree pattern classes."""

import multiprocessing
import os
import threading
from concurrent.futures import ThreadPoolExecutor, wait

import numpy as np
from scipy.special import logsumexp

from nwkit._sequence import PatternBlock, PruningScratch, SubtreeWorkers

# Bound the lifetime of transition tables and the per-worker reverse workspace.
_TRANSITION_CACHE_BYTES = 64 * 1024**2
_FORWARD_CACHE_BYTES = 96 * 1024**2
_WORKSPACE_BYTES = 128 * 1024**2
_PARALLEL_TABLE_BYTES = 1024**3


def _available_cpus():
    if hasattr(os, "process_cpu_count"):
        return os.process_cpu_count() or 1
    if hasattr(os, "sched_getaffinity"):
        return len(os.sched_getaffinity(0)) or 1
    return os.cpu_count() or 1


def _thread_limit(likelihood, categories):
    requested = likelihood.sequence_threads
    if requested == 1:
        return 1
    available = _available_cpus()
    if requested != "auto":
        return min(available, requested)
    if multiprocessing.parent_process() is not None:
        # Concurrent bootstrap refits already use separate cores.
        return 1
    # Estimate work before subtree compression. For small jobs, thread
    # wakeups can cost more than the contractions they parallelize.
    entries = len(likelihood.edges) * len(likelihood.counts) * len(likelihood.pi)
    return max(1, min(available, 8, categories * entries // 262144))


class Workers:
    """Reuse category workers and their native subtree teams across optimizer calls."""

    def __init__(self, likelihood):
        positive = int(np.count_nonzero(likelihood.rates))
        limit = _thread_limit(likelihood, positive)
        # Both P and dP can be live for each category. At 10k tips a
        # single codon pair of tables can already exceed 1 GiB. Assign
        # additional cores to subtrees instead of duplicating those tables.
        pair_bytes = 2 * len(likelihood.edges) * len(likelihood.pi) ** 2 * 8
        concurrent = max(1, _PARALLEL_TABLE_BYTES // max(1, pair_bytes))
        categories = min(limit, positive, concurrent)
        self.lanes = min(limit // categories, len(likelihood.names))
        self.categories = categories
        self.local = threading.local()
        self.pool = (
            ThreadPoolExecutor(max_workers=categories) if categories > 1 else None
        )

    def scratch(self):
        # One bounded block per active category worker. No likelihood data
        # from a previous evaluation is used as an input.
        if not hasattr(self.local, "scratch"):
            self.local.scratch = PruningScratch()
        return self.local.scratch

    def team(self):
        if self.lanes == 1:
            return None
        if not hasattr(self.local, "team"):
            self.local.team = SubtreeWorkers(self.lanes)
        return self.local.team

    def apply(self, function, categories):
        if self.pool is None:
            for category in categories:
                function(category)
            return
        jobs = [self.pool.submit(function, category) for category in categories]
        try:
            for job in jobs:
                job.result()
        except BaseException:
            # Drain tasks before the optimizer can change any model arrays.
            for job in jobs:
                job.cancel()
            wait(jobs)
            raise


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
        blocks.append(
            (columns, PatternBlock(order, masks, states, likelihood.workers.lanes))
        )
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


def _homogeneous(likelihood, lengths, unique, slots, derivatives):
    # No posterior mixture weights to wait for. Complete both traversals
    # in one block, even for alignments too large for the forward cache.
    team = likelihood.workers.team()
    rate, counts = likelihood.rates[0], likelihood.counts
    matrices = likelihood._transition_tables(unique, rate, False, team)
    logp = np.empty(len(counts))
    gradient = np.zeros(len(lengths)) if derivatives else None
    slopes = (
        likelihood._transition_tables(unique, rate, True, team) if derivatives else None
    )
    for columns, block in likelihood.blocks:
        block.evaluate(
            matrices,
            slots,
            likelihood.pi,
            logp[columns],
            slopes,
            counts[columns].astype(float) if derivatives else None,
            gradient,
            workers=team,
            scratch=likelihood.workers.scratch(),
        )
    nll = -float(logp @ counts)
    if gradient is None:
        return nll, None, None, None
    return (
        nll,
        -gradient,
        np.array([float(counts.sum())]),
        np.array([gradient @ lengths]),
    )


def _category_logsumexp(values):
    """Reduce real category log probabilities while keeping small tails."""
    peak = values.max(axis=0)
    if not np.isfinite(peak).all():
        return logsumexp(values, axis=0)
    # Separate tied maxima, so a tiny additional category is retained even
    # when adding its mass to one would have rounded it away.
    maxima = values == peak
    multiplicity = maxima.sum(axis=0, dtype=float)
    mass = np.exp(values - peak)
    mass[maxima] = 0
    return np.log1p(mass.sum(axis=0) / multiplicity) + np.log(multiplicity) + peak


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
    if len(rates) == 1:
        return _homogeneous(likelihood, lengths, unique, slots, derivatives)
    positive = np.flatnonzero(rates > 0)
    values = np.empty((len(rates), len(counts)))
    if len(positive) != len(rates):
        values[rates == 0] = _invariant_logp(likelihood)
    cache = [None] * len(rates)
    table_bytes = len(unique) * len(pi) ** 2 * 8
    retain = derivatives and table_bytes * len(positive) <= _TRANSITION_CACHE_BYTES
    workers = likelihood.workers
    blocks = likelihood.blocks
    work_bytes = sum(b.classes for _, b in blocks) * (2 * len(pi) + 2) * 8
    keep = derivatives and work_bytes * len(positive) <= _FORWARD_CACHE_BYTES
    saved = [[None] * len(blocks) for _ in rates] if keep else None

    def forward(i):
        team = workers.team()
        matrices = likelihood._transition_tables(unique, rates[i], False, team)
        if retain:
            cache[i] = matrices
        for j, (columns, block) in enumerate(blocks):
            if saved is None:
                block.evaluate(
                    matrices,
                    slots,
                    pi,
                    values[i, columns],
                    workers=team,
                    scratch=workers.scratch(),
                )
            else:
                saved[i][j] = block.evaluate(
                    matrices, slots, pi, values[i, columns], workers=team
                )

    def backward(i):
        team = workers.team()
        matrices = cache[i]
        if matrices is None:
            matrices = likelihood._transition_tables(unique, rates[i], False, team)
        slopes = likelihood._transition_tables(unique, rates[i], True, team)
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
                team,
                scratch=workers.scratch() if saved is None else None,
            )

    workers.apply(forward, positive)
    values += np.log(likelihood.weights)[:, None]
    total = _category_logsumexp(values)
    nll = -float(total @ counts)
    if not derivatives:
        return nll, None, None, None
    mass = np.exp(values - total) * counts
    scores = np.zeros((len(rates), edges))
    workers.apply(backward, positive)
    return nll, -scores.sum(axis=0), mass.sum(axis=1), scores @ lengths

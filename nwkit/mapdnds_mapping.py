"""Conditional substitution counts and neutral opportunities on fixed edges.

The existing pruning adjoint contracts an arbitrary edge matrix with the
outside and inside partials. Supplying integrated event matrices in place
of dP/dt gives expectations, with no endpoint reconstruction or sampling.
"""

import numpy as np
from scipy.special import logsumexp

from nwkit.radte_pruning import _TRANSITION_CACHE_BYTES


def event_matrices(profile, q):
    source, target, _, nonsynonymous = profile.edges
    events = np.zeros((2, len(q), len(q)))
    events[(~nonsynonymous).astype(int), source, target] = q[source, target]
    return events


class Integrals:
    """Compute P(t) and integral P(u) D P(t-u) du for each nonnegative D.

    Uniformize on a short interval, then double to the requested time.
    All terms are nonnegative, including for rare multi-hit endpoints on
    very short edges. Powers are shared by all branches and rate classes.
    """

    def __init__(self, q, directions):
        self.scale = float(-np.min(np.diag(q)))
        jump = np.eye(len(q)) + q / self.scale
        # At Poisson mean <= 1/2, terms beyond 18 have mass < 1e-22.
        self.terms = np.zeros((19, 1 + len(directions), len(q), len(q)))
        self.terms[0, 0] = np.eye(len(q))
        for prev, current in zip(self.terms[:-1], self.terms[1:], strict=True):
            current[:] = prev @ jump
            current[1:] += prev[0] @ directions / self.scale

    def evaluate(self, times, *, transitions_only=False):
        z = times * self.scale
        if not np.isfinite(z).all() or np.any(z > 2**40):
            raise ValueError("Branch time exceeds the stable mapping range.")
        steps = np.ceil(np.log2(np.maximum(1.0, 2 * z))).astype(int)
        small = np.ldexp(z, -steps)
        weights = np.empty((len(z), len(self.terms)))
        weights[:, 0] = np.exp(-small)
        for k in range(1, len(self.terms)):
            weights[:, k] = weights[:, k - 1] * small / k
        terms = self.terms[:, :1] if transitions_only else self.terms
        result = (weights @ terms.reshape(len(terms), -1)).reshape(
            len(z), *terms.shape[1:]
        )
        for level in range(steps.max()):
            ix = steps > level
            chunk = result[ix]
            p = chunk[:, :1]
            chunk[:, 1:] = chunk[:, 1:] @ p + p @ chunk[:, 1:]
            chunk[:, 0] = chunk[:, 0] @ chunk[:, 0]
            result[ix] = chunk
        return result

    def tables(self, times, *, transitions_only=False):
        # The native projection kernel consumes transposed transition tables.
        _, num, n, _ = self.terms.shape
        tables = np.empty((1 if transitions_only else num, len(times), n, n))
        for start in range(0, len(times), 64):
            block = slice(start, start + 64)
            tables[:, block] = self.evaluate(
                times[block], transitions_only=transitions_only
            ).transpose(1, 0, 3, 2)
        return tables


def map_branches(model, lengths):
    lengths = np.asarray(lengths, dtype=float)
    if (
        lengths.shape != (len(model.edges),)
        or not np.isfinite(lengths).all()
        or np.any(lengths < 0)
    ):
        raise ValueError("Mapping requires finite nonnegative branch lengths.")
    profile = model.codon_profile
    # Guéguen & Duret (2018): integrate neutral rates on the paths
    # conditional on the data under the *fitted* substitution process.
    q0 = profile.generator(model.kappa, 1.0)
    hazards = event_matrices(profile, q0).sum(axis=2)
    directions = np.array([*event_matrices(profile, model.q), *map(np.diag, hazards)])
    kernel = Integrals(model.q, directions)
    unique, slots = np.unique(lengths, return_inverse=True)
    slots = np.ascontiguousarray(slots.reshape(-1), dtype=np.intp)
    logp = np.empty((len(model.rates), len(model.counts)))
    sums = np.zeros((len(model.rates), 4, len(lengths)))
    workers, blocks = model.workers, model.blocks
    # Keep category tables only when the complete set fits the cache.
    retain = (
        5 * len(unique) * len(model.pi) ** 2 * 8 * len(model.rates)
        <= _TRANSITION_CACHE_BYTES
    )
    cache: dict[int, np.ndarray] = {}

    def forward(i):
        tables = kernel.tables(unique * model.rates[i], transitions_only=not retain)
        if retain:
            cache[i] = tables
        for columns, block in blocks:
            block.evaluate(
                tables[0],
                slots,
                model.pi,
                logp[i, columns],
                workers=workers.team(),
                scratch=workers.scratch(),
            )

    def backward(i):
        tables = cache.pop(i) if retain else kernel.tables(unique * model.rates[i])
        for columns, block in blocks:
            for table, score in zip(tables[1:], sums[i], strict=True):
                block.evaluate(
                    tables[0],
                    slots,
                    model.pi,
                    logp[i, columns],
                    table,
                    mass[i, columns],
                    score,
                    workers=workers.team(),
                    scratch=workers.scratch(),
                )

    categories = range(len(model.rates))
    workers.apply(forward, categories)
    joint = logp + np.log(model.weights)[:, None]
    total = logsumexp(joint, axis=0)
    if not np.isfinite(total).all():
        raise ValueError(
            "Impossible codon pattern under the specified model and branch lengths."
        )
    mass = np.exp(joint - total) * model.counts
    workers.apply(backward, categories)
    counts_n, counts_s, reward_n, reward_s = sums.sum(axis=0)
    if not np.isfinite(sums).all():
        raise ValueError("Nonfinite substitution mapping expectation.")

    def normalize(counts, rewards):
        result = np.full_like(lengths, np.nan)
        np.divide(counts * lengths, 3 * rewards, out=result, where=rewards > 0)
        result[lengths == 0] = 0.0
        return result

    dn, ds = normalize(counts_n, reward_n), normalize(counts_s, reward_s)
    omega = np.divide(dn, ds, out=np.full_like(ds, np.nan), where=ds > 0)
    status = np.select(
        [lengths == 0, (reward_n == 0) | (reward_s == 0), ds == 0],
        ["zero_length", "no_opportunity", "zero_ds"],
        default="ok",
    )
    return dict(
        count_n=counts_n,
        count_s=counts_s,
        neutral_n=reward_n,
        neutral_s=reward_s,
        dn=dn,
        ds=ds,
        omega=omega,
        status=status,
    ), float(total @ model.counts)

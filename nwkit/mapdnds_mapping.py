"""Conditional substitution counts and neutral opportunities on fixed edges.

The existing pruning adjoint contracts an arbitrary edge matrix with the
outside and inside partials. Supplying integrated event matrices in place
of dP/dt gives expectations, with no endpoint reconstruction or sampling.
"""

import numpy as np

from nwkit._sequence import double_transitions
from nwkit.mapdnds_pruning import edge_scores, tiled_scores, use_tiles
from nwkit.radte_pruning import _TRANSITION_CACHE_BYTES

# Keep each batch of 61-by-61 matrices near 1 MiB per rate category.
_EDGE_BATCH = 32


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

        # Keep the same transposed layout as the native pruning matrices.
        transposed = self.terms.swapaxes(-1, -2)
        self.powers = np.ascontiguousarray(transposed[:, 0]).reshape(
            len(self.terms), -1
        )
        self.directions = transposed[:, 1:].reshape(-1, len(q) ** 2).T

    def weights(self, times):
        z = times * self.scale
        if not np.isfinite(z).all() or np.any(z > 2**40):
            raise ValueError("Branch time exceeds the stable mapping range.")
        steps = np.ceil(np.log2(np.maximum(1.0, 2 * z))).astype(int)
        small = np.ldexp(z, -steps)
        weights = np.empty((len(z), len(self.terms)))
        weights[:, 0] = np.exp(-small)
        for k in range(1, len(self.terms)):
            weights[:, k] = weights[:, k - 1] * small / k
        return steps, weights

    def evaluate(self, times, *, transitions_only=False):
        steps, weights = self.weights(times)
        terms = self.terms[:, :1] if transitions_only else self.terms
        result = (weights @ terms.reshape(len(terms), -1)).reshape(
            len(times), *terms.shape[1:]
        )
        for level in range(steps.max()):
            ix = steps > level
            chunk = result[ix]
            p = chunk[:, :1]
            chunk[:, 1:] = chunk[:, 1:] @ p + p @ chunk[:, 1:]
            chunk[:, 0] = chunk[:, 0] @ chunk[:, 0]
            result[ix] = chunk
        return result

    def _double(self, steps, weights, adjoints, workers):
        if adjoints is not None and not steps.any():
            return adjoints
        n = self.terms.shape[-1]
        base = (weights @ self.powers).reshape(-1, n, n)
        return double_transitions(base, steps, adjoints, workers)

    def contract(self, times, adjoints, workers=None):
        # One adjoint per edge suffices for all four event classes.
        steps, weights = self.weights(times)
        g = self._double(steps, weights, adjoints, workers)
        projections = g.reshape(len(g), -1) @ self.directions
        return np.einsum(
            "ek,ekd->de",
            weights,
            projections.reshape(len(weights), len(self.terms), -1),
        )

    def tables(self, times, *, transitions_only=False, workers=None):
        _, num, n, _ = self.terms.shape
        tables = np.empty((1 if transitions_only else num, len(times), n, n))
        width = _EDGE_BATCH if transitions_only else 16
        for start in range(0, len(times), width):
            block = slice(start, start + width)
            if transitions_only:
                steps, weights = self.weights(times[block])
                tables[0, block] = self._double(steps, weights, None, workers)
            else:
                tables[:, block] = self.evaluate(times[block]).transpose(1, 0, 3, 2)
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
    cache = {}

    def tables(unique, i):
        retain = (
            5 * len(unique) * len(model.pi) ** 2 * 8 * len(model.rates)
            <= _TRANSITION_CACHE_BYTES
        )
        array = kernel.tables(
            unique * model.rates[i],
            transitions_only=not retain,
            workers=model.workers.team(),
        )
        if retain:
            cache[i] = array
        return array[0]

    def reduce(i, adjoint, unique, slots):
        array = cache.pop(i, None)
        # Bound transient integral storage even if the alignment contains
        # thousands of branches with distinct lengths. Each edge has its
        # own adjoint, including edges that share a transition matrix.
        out = np.empty((4, len(slots)))
        for start in range(0, len(slots), _EDGE_BATCH):
            part = slice(start, start + _EDGE_BATCH)
            if array is None:
                out[:, part] = kernel.contract(
                    lengths[part] * model.rates[i], adjoint[part], model.workers.team()
                )
            else:
                out[:, part] = np.einsum(
                    "eij,keij->ke", adjoint[part], array[1:, slots[part]]
                )
        return out

    if use_tiles(model):
        parameters = []
        for rate in model.rates:
            steps, weights = kernel.weights(lengths * rate)
            parameters.append(
                dict(
                    factors=weights,
                    directions=kernel.directions.T,
                    steps=steps,
                    powers=kernel.powers,
                )
            )
        ll, scores = tiled_scores(model, parameters, 4)
        sums = scores.swapaxes(1, 2)
    else:
        ll, sums = edge_scores(model, lengths, tables, reduce)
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
    ), ll

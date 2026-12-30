"""Fixed-label randomization of distinct PIC signs on retained gene paths."""

import json
import math
from dataclasses import dataclass, replace
from fractions import Fraction
from sys import float_info
from typing import NamedTuple

import numpy as np

from nwkit.regression_scan_copies import Peak, _adaptive_score, _best_prefix, _direction
from nwkit.regression_scan_null import _BATCH_ELEMENTS, _WORKSPACE_LIMIT, calibrate
from nwkit.regression_scan_paths import Anchor, path_designs
from nwkit.regression_scan_reconciled import ReconciledResponse

_DIRECTIONS = ("positive", "negative")


class _Prefix(NamedTuple):
    total: np.ndarray | None
    correction: np.ndarray | float
    term: np.ndarray
    scale: float


def _extend(prefix, term, length, terminal):
    # Only signs vary. Decide on the same arithmetic for every pattern,
    # including the observation, before an intermediate sum can overflow.
    scale = max(prefix.scale, abs(float(term[0])))
    previous = prefix.total
    if previous is None or scale > float_info.max / (2 * length):
        return _Prefix(None, 0.0, term, scale)
    total = previous + term
    if length == 2 and terminal:
        # One addition already rounds the exact sum once.
        return _Prefix(total, 0.0, term, scale)
    error = np.where(
        np.abs(previous) >= np.abs(term),
        (previous - total) + term,
        (term - total) + previous,
    )
    return _Prefix(total, prefix.correction + error, term, scale)


def _wide_scores(path):
    """Normalize extreme sums exactly before rounding, even after cancellation."""
    scores = np.empty_like(path[0].term)
    for i in range(len(scores)):
        total = sum((Fraction(float(p.term[i])) for p in path), Fraction())
        try:
            magnitude = _adaptive_score(
                total.numerator**2, len(path) * total.denominator**2
            )
        except ValueError as exc:
            raise OverflowError("Unrepresentable normalized path score.") from exc
        if total and not magnitude:
            raise ValueError("Underflow in reconciled path score.")
        scores[i] = -magnitude if total < 0 else magnitude
    return scores


def _path_score(path):
    """Recover the small terms even when both running sums cancel."""
    total, correction, _, scale = path[-1]
    if total is None:
        return _wide_scores(path)
    result = total if len(path) == 2 else total + correction
    # Neumaier compensation leaves an error of order n² eps² max|z|
    # before final rounding. Re-sum ill-conditioned paths from their terms.
    if len(path) > 3 and scale:
        threshold = len(path) ** 2 * np.finfo(float).eps * scale
        for i in np.flatnonzero(np.abs(result) <= threshold):
            result[i] = math.fsum(float(step.term[i]) for step in path)
    score = result / math.sqrt(len(path))
    if np.any((score == 0) & (result != 0)):
        raise ValueError("Underflow in reconciled path score.")
    return score


def _candidates(anchor, signed):
    """Walk once per block. Each shared prefix uses exactly the same PICs."""
    first = anchor.orientation * signed[anchor.gene]
    if not anchor.splits:
        yield anchor.daughter, first
        return
    stack = [(anchor.daughter, first, 0)]
    path: list[_Prefix] = []
    while stack:
        node, term, depth = stack.pop()
        del path[depth:]
        split = anchor.splits.get(node.gene)
        path.append(
            _extend(path[-1], term, depth + 1, split is None)
            if depth
            else _Prefix(first, 0.0, first, abs(float(first[0])))
        )
        if split is None:
            yield node, _path_score(path)
        else:
            numerator, denominator = split
            z = signed[node.gene]
            stack.append((denominator, -z, depth + 1))
            stack.append((numerator, z, depth + 1))


def _observed_edge(anchors, signed, adaptive):
    # Retain the actual terminal for each anchor before reducing across
    # anchors. A single anchor may support both signs via different paths.
    winners: list[dict] = [{}, {}]
    count = 0
    for anchor in anchors:
        for terminal, score in _candidates(anchor, signed):
            count += 1
            value = float(score[0])
            if not value:
                continue
            best = winners[int(value < 0)]
            current = best.get(anchor.gene)
            if current is None or (-abs(value), terminal.gene) < (
                -current[0],
                current[1].gene,
            ):
                best[anchor.gene] = (abs(value), terminal, anchor.lineage)

    detail: dict[str, object] = dict(
        num_path_candidates=count,
        num_expanded_anchors=sum(bool(a.splits) for a in anchors),
    )
    # Use the same floating-point reduction for *all* exchangeable scores.
    # The exact prefix comparison in _direction still chooses the observed
    # contributors, including when two prefixes round to the same score.
    scores = None
    if adaptive and len(anchors) > 1:
        magnitudes = np.zeros((2, 1, len(anchors)))
        for i, best in enumerate(winners):
            magnitudes[i, 0, : len(best)] = [v[0] for v in best.values()]
        scores = np.empty((2, 1))
        _adaptive_scores(magnitudes, scores)
    supports = []
    for i, name in enumerate(_DIRECTIONS):
        best = winners[i]
        copies = [
            (magnitude, gene, lineage) for gene, (magnitude, _, lineage) in best.items()
        ]
        support = _direction(copies, 1, adaptive)
        if scores is not None:
            support = replace(support, score=float(scores[i, 0]))
        supports.append(support)
        chosen = [best[g][1] for g in support.gene_clade_ids.split(",") if g]
        detail[name + "_terminal_gene_clade_ids"] = ",".join(t.gene for t in chosen)
        detail[name + "_terminal_gene_taxa"] = json.dumps(
            [t.taxa for t in chosen], ensure_ascii=False, separators=(",", ":")
        )
    peak = Peak(None, len(anchors), support=tuple(supports))
    return peak, detail


@dataclass(frozen=True, kw_only=True)
class SignResponse(ReconciledResponse):
    groups: dict[int, list[Anchor]]
    values: dict[str, float]
    terminals: dict[int, dict]

    def detail(self, edge, members=(False, False), boundary=(False, False)):
        return super().detail(edge, members, boundary) | self.terminals[edge]

    def panel(self, replicates: int) -> tuple[str, int]:
        budget = replicates + 1
        # Test the exponent before shifting, even for an enormous gene tree.
        if len(self.values) < budget.bit_length():
            return "exact", 1 << len(self.values)
        return "paired", 2 * (budget // 2)


def prepare_sign(forest, edges, frame, responses, aggregation):
    pairs = []
    for tree_id, trait, groups, values in path_designs(forest, edges, frame, responses):
        signed = {g: np.array([z]) for g, z in values.items()}
        peaks, terminals = {}, {}
        with np.errstate(over="raise", invalid="raise"):
            try:
                for edge in edges:
                    peak, terminals[edge] = _observed_edge(
                        groups.get(edge, ()), signed, aggregation == "adaptive"
                    )
                    if peak.num_candidates:
                        peaks[edge] = peak
            except (FloatingPointError, OverflowError) as exc:
                raise ValueError("Unrepresentable reconciled path score.") from exc
        pairs.append(
            SignResponse(
                tree_id,
                trait,
                peaks,
                aggregation,
                groups=groups,
                values=values,
                terminals=terminals,
            )
        )
    return pairs


def _adaptive_scores(copies, out):
    copies.sort(axis=-1)
    descending = copies[:, :, ::-1]
    count = copies.shape[-1]
    # Avoid overflowing an unnormalized sum or losing relative precision
    # on subnormals. Only exceptional rows need the exact scalar reducer.
    largest = descending[:, :, 0]
    limits = np.finfo(float)
    exceptional = (largest >= limits.max / (2 * count)) | (
        (largest > 0) & (largest < limits.tiny)
    )
    exact = []
    for direction, draw in zip(*np.nonzero(exceptional), strict=True):
        row = descending[direction, draw]
        score, _ = _best_prefix([(float(x), "", "") for x in row if x > 0])
        exact.append(score)
        row.fill(0)
    # Recover each rounding error before reducing the prefixes. Since the
    # inputs are nonnegative and descending, every previous sum is at least
    # the next term. FastTwoSum gives its exact residual by subtraction.
    totals = np.cumsum(descending, axis=-1)
    residuals = descending[:, :, 1:]
    residuals -= np.diff(totals, axis=-1)
    np.cumsum(residuals, axis=-1, out=residuals)
    totals[:, :, 1:] += residuals
    # Zero padding cannot improve a prefix of strictly positive terms.
    totals /= np.sqrt(np.arange(1, count + 1))
    np.max(totals, axis=-1, out=out)
    out[exceptional] = exact


def _edge_scores(anchors, signed, adaptive, out):
    """Reduce terminals to one magnitude per anchor and sign, then to an edge."""
    # Directional maxima commute, so only adaptive needs all anchor maxima.
    if adaptive and len(anchors) > 1:
        copies = np.zeros((*out.shape, len(anchors)))
    else:
        copies = None
    for i, anchor in enumerate(anchors):
        best = out if copies is None else copies[:, :, i]
        for _, score in _candidates(anchor, signed):
            np.maximum(best[0], score, out=best[0])
            np.maximum(best[1], -score, out=best[1])
    if copies is not None:
        _adaptive_scores(copies, out)


def _simulate(pair, row, edges, sizes, replicates, seed):
    # The persistent output has only the two sign-by-k vectors per draw.
    # Reserve space for RNG, signed values, DFS stack, adaptive copies,
    # foreground scores and order statistics, even for a single huge tree.
    width = len(pair.values)
    per_draw = 10 * width + 2 * len(edges) + 2 * len(sizes) + 24
    available = _WORKSPACE_LIMIT // 8 - replicates * 2 * len(sizes)
    # Ranking follows simulation. On tied columns _single_ranks can hold
    # eight vectors plus up to three temporaries while replacing bounds
    # or indexing ranks. Reserve twelve vectors alongside the panel.
    if max(per_draw, 12 * (replicates + 1)) > available:
        raise ValueError("Estimated pic-sign scan workspace exceeds 512 MiB.")
    block = min(2048, max(1, min(_BATCH_ELEMENTS, available) // per_draw))
    method, n = pair.panel(replicates)
    # calibrate() prepends the observation. Its negative and every other
    # antipode swap the two directional searches, including adaptive maxima.
    simulated = np.empty((n - 1, len(row)))
    if not width:
        return simulated
    simulated[0] = row.reshape(2, -1)[::-1].ravel()
    if n == 2:
        return simulated
    # Remaining axes are orbit, member (+ or -), direction and support size.
    orbits = simulated[1:].reshape(n // 2 - 1, 2, 2, len(sizes))

    # Enumerate with the highest bit fixed at zero (+1), or restart the
    # row-major NumPy stream for this hypothesis. Keep repeated orbits.
    rng = np.random.default_rng(seed) if method == "paired" else None
    values = np.fromiter(pair.values.values(), dtype=float)
    for start in range(0, len(orbits), block):
        result = orbits[start : start + block]
        if rng is None:
            codes = np.arange(start + 1, start + 1 + len(result))
            signs = 1 - 2 * ((codes[:, None] >> np.arange(width)) & 1)
        else:
            signs = rng.integers(0, 2, size=(len(result), width))
            signs *= 2
            signs -= 1
        signed = dict(zip(pair.values, (signs * values).T, strict=True))
        scores = np.zeros((2, len(result), len(edges)))
        for j, edge in enumerate(edges):
            if edge in pair.groups:
                _edge_scores(
                    pair.groups[edge],
                    signed,
                    pair.aggregation == "adaptive",
                    scores[:, :, j],
                )
        scores.sort(axis=-1)
        for d in range(2):
            result[:, 0, d] = result[:, 1, 1 - d] = scores[d][:, -sizes]
        del signs, signed, scores
    return simulated


def sign_calibrations(forest, pairs, edges, observed, sizes, replicates, seed):
    for pair, row in zip(pairs, observed, strict=True):
        try:
            with np.errstate(over="raise", invalid="raise"):
                simulated = _simulate(pair, row, edges, sizes, replicates, seed)
        except (FloatingPointError, OverflowError) as exc:
            raise ValueError("Unrepresentable randomized path or copy score.") from exc
        yield from calibrate(row[None, :], simulated, forest.tolerance, relative=True)
        del simulated

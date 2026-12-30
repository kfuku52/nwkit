"""Reduce reconciled PICs once per species split, retaining copy provenance."""

import math
from dataclasses import dataclass, replace
from fractions import Fraction
from sys import float_info


@dataclass(frozen=True, slots=True)
class CopySupport:
    """One nonnegative support magnitude and its contributing contrasts."""

    score: float = 0.0
    num_candidates: int = 0
    num_copies: int = 0
    gene_clade_ids: str = ""
    lineage_clade_ids: str = ""


@dataclass(frozen=True, slots=True)
class Peak:
    """A signed score when defined, plus the opt-in per-direction records."""

    score: float | None
    num_candidates: int
    opposite_sign_tie: bool | None = None
    winning_gene_clade_ids: str = ""
    winning_lineage_clade_ids: str = ""
    support: tuple[CopySupport, CopySupport] | None = None

    def reverse(self):
        """Changing the focal daughter exchanges the entire directional records."""
        return replace(
            self,
            score=-self.score if self.score else self.score,
            support=self.support[::-1] if self.support else None,
        )


def _mean(values):
    # Allow both cancellation and a representable mean of an overflowing sum.
    total: float | Fraction
    try:
        total = math.fsum(values)
    except OverflowError:
        total = sum(map(Fraction, values), Fraction())
    result = float(total / len(values))
    if not math.isfinite(result) or (total and not result):
        raise ValueError("Unrepresentable mean reconciled copy score.")
    return result


def _adaptive_score(numerator, denominator):
    """Check the exact squared score, then round its square root once."""
    if numerator > int(float_info.max) ** 2 * denominator:
        raise ValueError("Unrepresentable adaptive reconciled copy score.")

    # Measure the root in units of the smallest subnormal. Keep the leading
    # mantissa bits and compare against the exact midpoint for rounding to even.
    unit = float_info.min_exp - float_info.mant_dig
    scaled = numerator << (-2 * unit)
    root = math.isqrt(scaled // denominator)
    shift = max(0, root.bit_length() - float_info.mant_dig)
    lower = root >> shift
    midpoint_squared = ((2 * lower + 1) << shift) ** 2 * denominator
    if 4 * scaled > midpoint_squared or (4 * scaled == midpoint_squared and lower % 2):
        lower += 1
    return math.ldexp(lower, unit + shift)


def _best_prefix(ordered):
    """Evaluate every m in linear time after sorting. Exact ties keep smaller m."""
    if len(ordered) == 1:
        return ordered[0][0], 1
    # Float denominators are powers of two. In common integer units we can
    # compare sum**2 / m exactly, even when two different scores round alike.
    scale = max(value.as_integer_ratio()[1] for value, _, _ in ordered)
    total = best_squared = 0
    count = 1
    for m, (value, _, _) in enumerate(ordered, 1):
        numerator, denominator = value.as_integer_ratio()
        total += numerator * (scale // denominator)
        squared = total * total
        if squared * count > best_squared * m:
            best_squared, count = squared, m
    return _adaptive_score(best_squared, count * scale**2), count


def _ids(copies):
    # Lists pair by position, including when the score ordering has ties.
    return ",".join(gene for _, gene, _ in copies), ",".join(
        lineage for _, _, lineage in copies
    )


def _direction(copies, sign, adaptive):
    candidates = [
        (sign * z, gene, lineage) for z, gene, lineage in copies if sign * z > 0
    ]
    if not candidates:
        return CopySupport()
    candidates.sort(key=lambda row: (-row[0], row[1]))
    score, m = _best_prefix(candidates) if adaptive else (candidates[0][0], 1)
    chosen = sorted(candidates[:m], key=lambda row: row[1])
    return CopySupport(score, len(candidates), m, *_ids(chosen))


def _mean_peak(copies):
    copies.sort(key=lambda row: row[1])
    score = _mean([z for z, _, _ in copies])
    genes, lineages = _ids(copies)

    def direction(sign):
        count = sum(sign * z > 0 for z, _, _ in copies)
        if sign * score > 0:
            return CopySupport(abs(score), count, len(copies), genes, lineages)
        return CopySupport(num_candidates=count)

    return Peak(
        score,
        len(copies),
        winning_gene_clade_ids=genes,
        winning_lineage_clade_ids=lineages,
        support=(direction(1), direction(-1)),
    )


def family_copies(family, aggregation):
    """Use the validated standardized contrasts in canonical daughter order."""
    scores = family.standardized_contrast.to_numpy()
    genes = family.gene_clade_id.to_numpy()
    lineages = family.lineage_clade_id.to_numpy()
    groups = family.groupby(["trait", "species_event_id"], sort=False).indices
    for (trait, event), indices in groups.items():
        copies = [(float(scores[i]), genes[i], lineages[i]) for i in indices]
        if aggregation == "mean":
            peak = _mean_peak(copies)
        else:
            adaptive = aggregation == "adaptive"
            support = _direction(copies, 1, adaptive), _direction(copies, -1, adaptive)
            peak = Peak(None, len(copies), support=support)
        yield trait, event, peak

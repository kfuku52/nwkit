"""Brownian species contrasts restricted to the tips observed on each gene side."""

import math
from collections.abc import Mapping
from fractions import Fraction
from functools import lru_cache

from nwkit.clade_index import CladeIndex
from nwkit.contrast import (
    COVERAGE_SIDES,
    _csv_items,
    _orient_children,
    _validate_contrast_tree,
    _validated_leaf_values,
    _weighted_ancestral_value,
)

_Number = float | Fraction


def _taxa(value):
    if not isinstance(value, str) or not value:
        raise ValueError("Matched coverage requires nonempty species taxa CSV.")
    names = _csv_items(value)
    if not names or not all(names) or len(set(names)) != len(names):
        raise ValueError("Species taxa must be nonempty and unique.")
    return frozenset(names)


def _check_number(row, column, expected):
    try:
        actual = float(row[column])
    except (KeyError, TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"Matched coverage requires numeric {column}.") from exc
    tolerance = 0.0 if column.startswith("num_") else 1e-12
    if not math.isfinite(actual) or not math.isclose(
        actual, expected, rel_tol=tolerance
    ):
        raise ValueError(f"Matched predictor or coverage disagrees with {column}.")


def _coverage_sets(row, event):
    """Check the side-specific evidence once for both fitting and row export."""
    observed = []
    full = []
    for side in COVERAGE_SIDES:
        observed_col = f"{side}_observed_species_taxa"
        full_col = f"{side}_species_clade_taxa"
        if observed_col not in row or full_col not in row:
            raise ValueError(f"Missing {side} coverage evidence.")
        tips = _taxa(row[observed_col])
        daughter = _taxa(row[full_col])
        if not tips <= daughter:
            raise ValueError(f"Observed {side} taxa fall outside the daughter clade.")
        if event.get(f"{side}_taxa") is not None and daughter != _taxa(
            event[f"{side}_taxa"]
        ):
            raise ValueError(f"Coverage disagrees with predictor {side} daughter.")
        _check_number(row, f"num_{observed_col}", len(tips))
        _check_number(row, f"num_{full_col}", len(daughter))
        _check_number(row, f"{side}_species_coverage", len(tips) / len(daughter))
        observed.append(tips)
        full.append(daughter)

    if (row["coverage_status"] == "complete") != (observed == full):
        raise ValueError("coverage_status disagrees with observed species.")
    union = observed[0] | observed[1]
    if (
        full[0] & full[1]
        or full[0] | full[1] != _taxa(row["species_event_taxa"])
        or (
            "descendant_species_taxa" in row
            and union != _taxa(row["descendant_species_taxa"])
        )
    ):
        raise ValueError(
            "Observed or daughter taxa disagree with species event coverage."
        )
    if "num_descendant_species_taxa" in row:
        _check_number(row, "num_descendant_species_taxa", len(union))
    if "num_species_event_taxa" in row:
        _check_number(row, "num_species_event_taxa", len(full[0]) + len(full[1]))
    return tuple(observed), tuple(full)


def _combine(first, second, length, *, exact=False):
    """PIC ancestor and adjusted variance, using the scaling in contrast_parameters."""
    a, va, scale_a = first
    b, vb, scale_b = second
    total = va + vb
    # Track the input magnitude even when signed values cancel within a
    # daughter. A zero scale marks a subtree with exactly constant tips.
    scale = max(scale_a, scale_b)
    if a != b:
        scale = max(scale, abs(a), abs(b))
    if exact:
        return (a * vb + b * va) / total, length + va * vb / total, scale
    if not math.isfinite(total):
        raise ValueError("Non-finite matched contrast variance.")
    small, large = sorted((va, vb))
    variance = length + small / (1 + small / large)
    if a == b:
        return a, variance, scale
    x, y = va / large, vb / large
    mean = _weighted_ancestral_value(a, y / (x + y), vb, total)
    mean += _weighted_ancestral_value(b, x / (x + y), va, total)
    if not math.isfinite(mean):
        raise ValueError("Non-finite matched ancestral estimate.")
    return mean, variance, scale


class MatchedPredictor:
    """Snapshot a rooted binary species tree and one exact tip-value mapping.

    The original clades define events, even when only subsets of the daughters
    are observed. Full subtrees and repeated partial estimates are reusable.
    """

    def __init__(self, tree, values):
        if not getattr(tree, "is_root", False):
            raise ValueError("Matched coverage requires a rooted ETE species tree.")
        _validate_contrast_tree(tree, "original", "--species-tree")
        clades = CladeIndex(tree)
        if not isinstance(values, Mapping) or set(values) != set(clades.names):
            raise ValueError(
                "Matched predictor values must exactly cover species tree tips."
            )
        tips = _validated_leaf_values(clades.names, values)
        self._bits = {name: 1 << i for i, name in enumerate(clades.names)}
        self._root = clades.mask_by_node[tree]
        self._ids = {}
        self._children = {}
        self._lengths = {}
        self._full = {}
        oriented = _orient_children(tree, clades, None)
        for node in tree.traverse("postorder"):
            mask = clades.mask_by_node[node]
            self._ids[mask] = clades.clade_id_for_node(node)
            length = 0.0 if node is tree else float(node.dist)
            self._lengths[mask] = length
            if node.is_leaf:
                self._full[mask] = (float(tips[mask.bit_length() - 1]), length, 0.0)
            else:
                a, b = (clades.mask_by_node[child] for child in oriented[node])
                self._children[mask] = (a, b)
                self._full[mask] = _combine(self._full[a], self._full[b], length)
        self._events = {self._ids[m]: m for m in self._children}
        self._estimate = lru_cache(maxsize=4096)(self._restricted_mean)

    def _mask(self, names):
        if not isinstance(names, (set, frozenset)) or not names:
            raise ValueError("Expected a nonempty set of observed species.")
        mask = 0
        for name in names:
            bit = self._bits.get(name)
            if bit is None:
                raise ValueError(f"Unknown observed species: {name!r}.")
            mask |= bit
        return mask

    def _restricted_mean(self, root, observed, *, exact=False):
        # Exact replay must descend even into intact subtrees to avoid
        # reusing rounded means or adjusted variances.
        stack = [(root, False)]
        states: dict[int, tuple[_Number, _Number, _Number]] = {}
        while stack:
            node, visited = stack.pop()
            if not exact and node & observed == node:
                states[node] = self._full[node]
                continue
            if node not in self._children:
                value, edge, _ = self._full[node]
                states[node] = Fraction(value), Fraction(edge), 0
                continue
            children = [c for c in self._children[node] if c & observed]
            if not visited:
                stack.append((node, True))
                stack.extend((child, False) for child in children)
                continue
            edge = self._lengths[node]
            length = Fraction(edge) if exact else edge
            if len(children) == 1:
                # Retain every edge before combining with the next sibling.
                mean, variance, scale = states.pop(children[0])
                states[node] = mean, variance + length, scale
            else:
                a, b = children
                states[node] = _combine(
                    states.pop(a), states.pop(b), length, exact=exact
                )
        mean, _, scale = states[root]
        return mean, scale

    def contrast(self, numerator_taxa, denominator_taxa) -> float:
        """Return signed raw x for disjoint sets on opposite sides of their LCA."""
        left, right = self._mask(numerator_taxa), self._mask(denominator_taxa)
        if left & right:
            raise ValueError("Observed species sets must be disjoint.")
        node = self._root
        while True:
            a, b = self._children[node]
            if not (left | right) & a:
                node = b
            elif not (left | right) & b:
                node = a
            else:
                break
        if left & b:
            a, b = b, a
        if left & b or right & a:
            raise ValueError("Observed species must lie in opposite daughter clades.")
        return self._difference(a, b, left, right)

    def _difference(self, a, b, left, right):
        first, scale_a = self._estimate(a, left)
        second, scale_b = self._estimate(b, right)
        value = first - second
        if not math.isfinite(value):
            raise ValueError("Non-finite matched raw contrast.")
        scale = max(scale_a, scale_b)
        if scale and (left != a or right != b):
            # Allow several rounding operations per branch. This only
            # triggers recomputation, never a cutoff on nonzero contrasts.
            if abs(value) <= 8 * (a | b).bit_count() * math.ulp(scale):
                first, _ = self._estimate(a, left, exact=True)
                second, _ = self._estimate(b, right, exact=True)
                return float(first - second)
        return value

    def _validate_predictors(self, species):
        """Check full species contrasts, including branch-sensitive PIC evidence."""
        if set(species["branch_clade_id"]) != self._events.keys():
            raise ValueError(
                "Matched coverage requires all events of the supplied species tree."
            )
        for row in species.to_dict("records"):
            if (
                row["evolution_model"] != "brownian"
                or row["branch_length_mode"] != "original"
            ):
                raise ValueError(
                    "Matched predictors require Brownian contrasts with original branch lengths."
                )
            mask = self._events[row["branch_clade_id"]]
            a, b = self._children[mask]
            if row["numerator_clade_id"] == self._ids[b]:
                a, b = b, a
            if (row["numerator_clade_id"], row["denominator_clade_id"]) != (
                self._ids[a],
                self._ids[b],
            ):
                raise ValueError(
                    "Predictor orientation disagrees with species tree daughters."
                )
            for column, expected in (
                ("descendant_taxa", mask),
                ("numerator_taxa", a),
                ("denominator_taxa", b),
            ):
                if column in row and self._mask(_taxa(row[column])) != expected:
                    raise ValueError(f"Predictor {column} disagrees with species tree.")
            if "num_taxa" in row:
                _check_number(row, "num_taxa", mask.bit_count())
            raw = self._difference(a, b, a, b)
            variance = self._full[a][1] + self._full[b][1]
            _check_number(row, "raw_contrast", raw)
            _check_number(row, "contrast_variance", variance)
            if "ancestral_estimate" in row:
                _check_number(row, "ancestral_estimate", self._full[mask][0])
            if "standardized_contrast" in row:
                _check_number(row, "standardized_contrast", raw / math.sqrt(variance))

    def _row_contrast(self, row, observed, full):
        """Use the original oriented event verified by the regression join."""
        a, b = self._children[self._events[row["species_event_id"]]]
        if row["species_numerator_event_id"] == self._ids[b]:
            a, b = b, a
        if (self._mask(full[0]), self._mask(full[1])) != (a, b):
            raise ValueError("Coverage disagrees with oriented daughter clades.")
        return self._difference(a, b, self._mask(observed[0]), self._mask(observed[1]))

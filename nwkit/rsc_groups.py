"""Descriptive whole-event RSC group analyses and prospective pair sampling."""

import math
from collections.abc import Mapping
from numbers import Integral, Real

import pandas as pd
from scipy.stats import nct, t

from nwkit.clade_index import CladeIndex
from nwkit.contrast import _validate_contrast_tree
from nwkit.rsc_inference import _Design, _finite, _label, _orientations, _probability


def _binary_tree(tree, states):
    if not getattr(tree, "is_root", False):
        raise ValueError("Supply a rooted ETE species tree.")
    _validate_contrast_tree(tree, "unit", "--species-tree")
    clades = CladeIndex(tree)
    if not isinstance(states, Mapping) or set(states) != set(clades.names):
        raise ValueError("Binary states must cover exactly the species tree tips.")
    if any(
        not isinstance(value, Real) or value not in (0, 1) for value in states.values()
    ):
        raise ValueError("Expected binary tip states (0 or 1).")
    return clades, {name for name, state in states.items() if state}


def _maximal_clades(tree, clades, positive):
    mask = sum(1 << i for i, tip in enumerate(clades.names) if tip in positive)
    pure = {node for node, tips in clades.mask_by_node.items() if tips & mask == tips}
    return {
        clades.clade_id_for_node(node): frozenset(clades.names_for_node(node))
        for node in tree.traverse()
        if node in pure and node.up not in pure
    }


def positive_clades(tree, states):
    """Map maximal all-positive extant clade IDs to tips, including singletons."""
    clades, positive = _binary_tree(tree, states)
    return _maximal_clades(tree, clades, positive)


def _gain_partition(gains, positive):
    if not isinstance(gains, Mapping) or not gains:
        raise ValueError("Supply labelled, nonempty proposed gain groups.")
    groups = {}
    seen: set[str] = set()
    for name, tips in gains.items():
        if (
            not _label(name)
            or not isinstance(tips, (list, tuple, set, frozenset))
            or not tips
            or not all(map(_label, tips))
        ):
            raise ValueError(
                "Each proposed gain needs a label and a nonempty tip collection."
            )
        members = frozenset(tips)
        if len(members) != len(tips) or seen & members:
            raise ValueError("Gain groups must be disjoint with no repeated tips.")
        seen.update(members)
        groups[name] = members
    if seen != positive:
        raise ValueError("Proposed gains must partition exactly the positive tips.")
    return groups


def group_slopes(rows, tree, states, *, gains=None):
    """Summarize group-only and omit-group slopes using full original events.

    By default groups are maximal positive extant clades. Explicit gains are
    user hypotheses and must partition positive tips. Neither implies independence.
    """
    clades, positive = _binary_tree(tree, states)
    if not positive:
        raise ValueError("Group analysis needs at least one positive tip.")
    groups = (
        _maximal_clades(tree, clades, positive)
        if gains is None
        else _gain_partition(gains, positive)
    )
    design = _Design(rows)
    group_by_tip = {tip: name for name, tips in groups.items() for tip in tips}
    nodes = {
        clades.clade_id_for_node(node): node
        for node in tree.traverse()
        if not node.is_leaf
    }
    touches = {}
    for event, sides in _orientations(rows).items():
        node = nodes.get(event)
        if node is None or set(sides) != {
            clades.clade_id_for_node(c) for c in node.children
        }:
            raise ValueError("Event or daughter IDs disagree with the species tree.")
        touches[event] = {
            group_by_tip[tip] for tip in clades.names_for_node(node) if tip in positive
        }

    results = []
    for name, tips in groups.items():
        for mode, selected in (
            ("group-only", [e for e, labels in touches.items() if labels == {name}]),
            ("omit-group", [e for e, labels in touches.items() if name not in labels]),
        ):
            summary = design.summary(selected)
            slope = summary["coefficient"]
            status = "estimable"
            if slope is None:
                status = "no-variation" if selected else "no-events"
            results.append(
                dict(
                    group=name,
                    group_type="extant-clade" if gains is None else "hypothesized-gain",
                    tips=tuple(sorted(tips)),
                    mode=mode,
                    event_ids=tuple(selected),
                    status=status,
                    sign=None if slope is None else (slope > 0) - (slope < 0),
                    **summary,
                )
            )
    return pd.DataFrame(results)


def sampling_plan(scenarios, *, signal, pair_variance, tip_variance, alpha=0.05):
    """Two-sided paired-t power for explicit (independent pairs, tips per side, distance) scenarios."""
    signal = _finite(signal, "signal")
    pair_variance = _finite(pair_variance, "pair_variance")
    tip_variance = _finite(tip_variance, "tip_variance")
    alpha = _probability(alpha, "alpha")
    if min(pair_variance, tip_variance) < 0:
        raise ValueError("Variance components must be nonnegative.")
    records = []
    for pairs, r, distance in scenarios:
        if not isinstance(pairs, Integral) or pairs < 2:
            raise ValueError("Each scenario needs at least two independent pairs.")
        if not isinstance(r, Integral) or isinstance(r, bool) or r < 1:
            raise ValueError("r must be a positive integer per side.")
        distance = _finite(distance, "distance")
        if distance < 0:
            raise ValueError("distance must be nonnegative.")
        variance = pair_variance + 2 * distance * tip_variance / r
        if not math.isfinite(variance) or variance <= 0:
            raise ValueError("Each pair difference needs finite positive variance.")
        df = pairs - 1
        se = math.sqrt(variance) / math.sqrt(pairs)
        critical = t.isf(alpha / 2, df)
        nc = abs(signal) / se
        power = nct.cdf(-critical, df, nc) + nct.sf(critical, df, nc)
        if not math.isfinite(power):
            raise ValueError("Noncentral t power is outside numerical range.")
        records.append(
            dict(
                pairs=pairs,
                r=r,
                distance=distance,
                signal=signal,
                alpha=alpha,
                difference_variance=variance,
                degrees_of_freedom=df,
                standard_error=se,
                power=power,
            )
        )
    if not records:
        raise ValueError("Supply at least one proposed sampling scenario.")
    return pd.DataFrame(records)

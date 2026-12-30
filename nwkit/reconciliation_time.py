"""Species time coordinates for a single embedded reconciliation."""

import math
from itertools import pairwise

from nwkit.reconciliation_document import _number
from nwkit.reconciliation_view import default_view, validate_view

# The document also accepts substitution units and free-form source labels.
_TIME_UNITS = {
    "billion years",
    "million years",
    "thousand years",
    *"ga gyr gya ma myr mya ka kyr kya yr yrs".split(),
    *"generation generations year years month months week weeks".split(),
    *"day days hour hours minute minutes second seconds".split(),
}


def _validate_history(rec, upper, lower):
    """Every occupied species edge needs a recorded event to reserve its lane."""
    by_node = {}
    for event in rec["events"]:
        kind, branch = event["type"], event["upper_node"]
        if kind not in {"speciation", "duplication", "loss", "leaf"}:
            raise ValueError(f"upper_scale does not support {kind} events.")
        if branch not in upper.nodes:
            raise ValueError("upper_scale requires explicit placement of every event.")
        if branch == upper.root and kind != "speciation":
            raise ValueError(
                "upper_scale has no root stem for events before the species root."
            )
        if event.get("annotations", {}).get("marginalized_species") is not None:
            raise ValueError(
                "upper_scale does not support marginalized side histories."
            )
        by_node[event["lower_node"]] = event
    if len(by_node) != len(rec["events"]) or by_node.keys() != lower.nodes.keys():
        raise ValueError("upper_scale requires exactly one event per lower node.")

    for nid in reversed(lower.order):
        event = by_node[nid]
        kind, branch = event["type"], event["upper_node"]
        daughters = [by_node[c]["upper_node"] for c in lower.nodes[nid]["children"]]
        if kind in {"loss", "leaf"}:
            if daughters:
                raise ValueError(f"upper_scale requires {kind} events to be terminal.")
            continue
        if any(not upper.ancestral(branch, child) for child in daughters):
            raise ValueError(
                "Embedded placement changes upper branch without a recorded transfer."
            )
        if kind == "duplication":
            if daughters != [branch, branch]:
                raise ValueError(
                    "upper_scale requires two duplication daughters starting on "
                    "the duplication branch."
                )
        elif len(daughters) != 2 or set(daughters) != set(
            upper.nodes[branch]["children"]
        ):
            raise ValueError(
                "upper_scale requires a speciation's daughters to enter distinct "
                "immediate species branches. Record every intervening split."
            )


def _validated_upper(document, view):
    recs = document.record["reconciliations"]
    if (
        len(recs) != 1
        or len(document.trees) != 2
        or document.record["transformations"]
        or not isinstance(view, dict)
        or view.get("layout", "topology_embedded") != "topology_embedded"
    ):
        raise ValueError(
            "upper_scale requires a single embedded reconciliation with two trees "
            "and no transformations."
        )
    validate_view({**default_view(document), **view}, document)
    if document.record["provenance"].get("display_selection") or view.get(
        "collapsed_clades"
    ):
        raise ValueError(
            "upper_scale requires a complete history without clade selection or collapse."
        )
    rec = recs[0]
    upper = document.trees[rec["upper_tree"]]
    if rec["lower_tree"] in view.get("leaf_order", {}):
        raise ValueError(
            "upper_scale supports manual leaf order on the upper tree only."
        )
    if not upper.nodes[upper.root]["children"] or any(
        len(node["children"]) not in (0, 2) for node in upper.nodes.values()
    ):
        raise ValueError(
            "upper_scale requires a rooted binary species tree with a root split."
        )
    _validate_history(rec, upper, document.trees[rec["lower_tree"]])
    return upper


def scaled_upper_x(document, view, scale):
    """Keep the root at the left margin and scale each recorded non-root edge."""
    _number(scale, "upper_scale")
    if scale <= 0:
        raise ValueError("upper_scale must be positive.")
    upper = _validated_upper(document, view)
    unit = upper.record.get("branch_length_unit")
    if not isinstance(unit, str) or unit.strip().casefold() not in _TIME_UNITS:
        raise ValueError(
            "upper_scale requires an explicit upper time unit such as Ma or years."
        )
    scale = float(scale)
    distances = {upper.root: 0.0}
    tips = []
    for nid in upper.order[1:]:
        node = upper.nodes[nid]
        length = node.get("branch_length")
        _number(length, f"Upper branch length at {nid}")
        if length is None or length == 0:
            raise ValueError(f"Missing or zero upper branch length at {nid}.")
        distance = distances[upper.parents[nid]] + length * scale
        # Even a finite coordinate may be too large to represent point offsets.
        if not math.isfinite(distance) or math.ulp(distance) > 1:
            raise ValueError(f"upper_scale is too large to resolve tracks at {nid}.")
        distances[nid] = distance
        if not node["children"]:
            tips.append(distance)
    if not math.isclose(min(tips), max(tips)):
        raise ValueError("upper_scale requires an ultrametric species tree.")
    return {nid: 30 + distance for nid, distance in distances.items()}


def check_corridor_clearance(upper, xy, width):
    """Keep returning splits and terminal caps clear of older corridors."""
    radius = (width + 1.8) / 2  # Include the renderer's corridor outline.

    def vertical_span(node):
        # Both arms of a split sweep out one vertical strip, including the
        # mitered corners. A leaf ends in a flat cap centered on its own y.
        ends = upper.nodes[node]["children"] or [node]
        ys = [xy[end][1] for end in ends]
        return min(ys) - radius, max(ys) + radius

    # Adjacent turns share a junction. Two edges on, the returning subtree
    # must clear the older strip. Deeper turns are farther right, and the
    # subtree turning away stays outside the strip by corridor_centers packing.
    for node, parent in upper.parents.items():
        if xy[node][0] <= xy[parent][0]:
            raise ValueError(f"upper_scale cannot resolve the species edge at {node}.")
        grandparent = upper.parents.get(parent)
        if grandparent is None:
            continue
        left = xy[node][0] - (radius if upper.nodes[node]["children"] else 0)
        if left > xy[grandparent][0] + radius:
            continue
        low, high = vertical_span(node)
        old_low, old_high = vertical_span(grandparent)
        if low <= old_high and old_low <= high:
            raise ValueError(
                f"Increase upper_scale to separate species corridors at {grandparent} and {node}."
            )


def check_loss_clearance(scene, rec, time_x):
    """Keep stroked loss crosses clear of end caps and vertical gene tracks."""
    clearance = 4 + 1.2  # HTML cross radius plus half of each stroke.
    turns = [
        (x, min(y, end), max(y, end))
        for path in scene.primitives
        if path.kind == "line"
        for (x, y), (other_x, end) in pairwise(path.points)
        if x == other_x and y != end
    ]
    for event in rec["events"]:
        if event["type"] != "loss":
            continue
        x, y = scene.event_points[rec["id"], event["id"]]
        if time_x[event["upper_node"]] - x <= clearance or any(
            abs(turn - x) <= clearance and low - clearance <= y <= high + clearance
            for turn, low, high in turns
        ):
            raise ValueError(
                "Insufficient clearance for a loss marker at this upper_scale."
            )

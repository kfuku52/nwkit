"""Two-level geometry, independent of matplotlib and inference."""

from __future__ import annotations

import math
import textwrap
from collections import defaultdict
from dataclasses import dataclass, field

from nwkit.reconciliation_colors import GENE_COLORS
from nwkit.reconciliation_corridors import (
    add_marginalized_side_stubs,
    corridor_centers,
    corridor_lanes,
    corridor_pitch,
    speciation_forks,
)
from nwkit.reconciliation_document import ReconciliationDocument
from nwkit.reconciliation_labels import model_label, source_label, summary_label
from nwkit.reconciliation_time import (
    check_corridor_clearance,
    check_loss_clearance,
    scaled_upper_x,
)
from nwkit.reconciliation_view import default_view


@dataclass
class Primitive:
    kind: str
    id: str
    points: list[tuple[float, float]]
    text: str = ""
    color: str = "#27364b"
    width: float = 1.2
    marker: str = "o"
    owner: tuple[str, str] | None = None
    panel: str | None = None
    tree: str | None = None
    outline_color: str | None = None
    annotation: str = ""
    dashed: bool = False
    source_event_ids: tuple[tuple[str, str], ...] = ()


@dataclass
class Scene:
    width: float
    height: float
    primitives: list[Primitive] = field(default_factory=list)
    event_points: dict[tuple[str, ...], tuple[float, float]] = field(
        default_factory=dict
    )
    caption: str = "Topology layout; event positions do not represent times."
    notices: list[str] = field(default_factory=list)


EVENT_STYLE = {
    "leaf": ("#27364b", "o"),
    "speciation": ("#0072b2", "o"),
    "duplication": ("#d62728", "s"),
    "loss": ("#d62728", "x"),
    "transfer": ("#e67e00", "O"),
    "transfer_out": ("#e67e00", "O"),
    "transfer_in": ("#e67e00", "<"),
    "origin": ("#15803d", "*"),
    "unresolved": ("#6b7280", "X"),
    "empty_observation": ("#6b7280", "D"),
}


def _signatures(tree):
    result: dict[str, tuple[str, ...]] = {}
    for nid in reversed(tree.order):
        node = tree.nodes[nid]
        result[nid] = (
            tuple(sorted(label for c in node["children"] for label in result[c]))
            if node["children"]
            else (node["label"],)
        )
    return result


def _coordinates(
    tree,
    width,
    spacing=12,
    leaf_order=None,
    branch_widths=None,
    time_x=None,
):
    signatures = _signatures(tree)
    depth, leaves, stack = {}, [], [(tree.root, 1)]
    while stack:
        nid, d = stack.pop()
        depth[nid] = d
        children = sorted(tree.nodes[nid]["children"], key=lambda c: (signatures[c], c))
        if not children:
            leaves.append(nid)
        stack.extend((c, d + 1) for c in reversed(children))
    if leaf_order is not None:
        leaves = list(leaf_order)
    if branch_widths is not None:
        y, current = corridor_centers(
            tree, leaves, branch_widths, spacing, time_scaled=time_x is not None
        )
    else:
        y, current = {}, 0.0
        for nid in leaves:
            lines = max(1, len(textwrap.wrap(tree.nodes[nid]["label"], 24)))
            y[nid] = current + spacing * lines
            current += 2 * spacing * lines
        for nid in reversed(tree.order):
            children = tree.nodes[nid]["children"]
            if children:
                y[nid] = sum(y[c] for c in children) / len(children)
    if time_x is not None:
        # The incoming root path has no duration in a crown-time layout.
        return {nid: (time_x[nid], y[nid]) for nid in depth}, 0.0, current
    unit = (width - 160) / max(depth.values())
    xy = {nid: (30 + d * unit, y[nid]) for nid, d in depth.items()}
    if branch_widths is not None:
        tip_x = 30 + max(depth.values()) * unit
        xy.update({nid: (tip_x, y[nid]) for nid in leaves})
    return xy, unit, current


def _upper_paths(tree, xy, unit):
    result = {}
    for nid in tree.order:
        x, y = xy[nid]
        if nid in tree.parents:
            parent = xy[tree.parents[nid]]
            result[nid] = [parent, (parent[0], y), (x, y)]
        else:
            result[nid] = [(x - unit, y), (x, y)]
    return result


def _upper_primitives(scene, upper, xy, unit, widths, *, time_scaled):
    for nid, points in _upper_paths(upper, xy, unit).items():
        width = widths[nid]
        scene.primitives.append(
            Primitive(
                "upper",
                f"upper:{upper.id}:{nid}",
                points,
                color="#e1e8ee",
                width=width,
                owner=(upper.id, nid),
                tree=upper.id,
                outline_color="#a6b6c4",
            )
        )
        node = upper.nodes[nid]
        if not time_scaled and node["label"]:
            x, y = xy[nid]
            y -= max(9, width / 2 + 5)
            scene.primitives.append(
                Primitive(
                    "text",
                    f"upper-label:{nid}",
                    [(x, y)],
                    text=node["label"],
                    color="#596b80",
                    owner=(upper.id, nid),
                    tree=upper.id,
                )
            )


def _descendant_path(tree, start, end):
    path = [end]
    while path[-1] != start:
        if path[-1] not in tree.parents:
            raise ValueError(
                "Embedded placement changes upper branch without a recorded transfer."
            )
        path.append(tree.parents[path[-1]])
    return list(reversed(path))


def _route(upper, xy, start_branch, end_branch, start, end, *, start_fork_x=None):
    if start_branch == end_branch:
        if end[0] < start[0] - 1e-9:
            raise ValueError(
                "Recorded event order runs backwards within an upper branch."
            )
        return [start, (start[0], end[1]), end] if start[1] != end[1] else [start, end]
    branches = _descendant_path(upper, start_branch, end_branch)
    start_offset = start[1] - xy[start_branch][1]
    end_offset = end[1] - xy[end_branch][1]
    first_fork = xy[start_branch][0] if start_fork_x is None else start_fork_x
    points = [start, (first_fork, start[1])]
    previous_offset = start_offset
    for index, branch in enumerate(branches[1:], 1):
        parent = xy[upper.parents[branch]]
        offset = start_offset + (end_offset - start_offset) * index / (
            len(branches) - 1
        )
        elbow = first_fork if index == 1 else parent[0]
        points.extend(
            [(elbow, parent[1] + previous_offset), (elbow, xy[branch][1] + offset)]
        )
        if branch != end_branch:
            points.append((xy[branch][0], xy[branch][1] + offset))
        previous_offset = offset
    points.append(end)
    return points


def _canonical_order(tree):
    signatures = _signatures(tree)
    result, stack = [], [tree.root]
    while stack:
        nid = stack.pop()
        result.append(nid)
        stack.extend(
            reversed(
                sorted(tree.nodes[nid]["children"], key=lambda c: (signatures[c], c))
            )
        )
    return result


def _event_geometry(rec, lower, upper, xy, unit, lanes, forks, pitches):
    by_node, by_branch = defaultdict(list), defaultdict(list)
    rank = {nid: index for index, nid in enumerate(_canonical_order(lower))}
    event_rank = {e["id"]: index for index, e in enumerate(rec["events"])}
    for event in rec["events"]:
        if event["upper_node"] is None:
            raise ValueError(
                "Embedded view requires explicit placement; use the existing paired report for unmapped TSV events."
            )
        by_node[event["lower_node"]].append(event)
        by_branch[event["upper_node"]].append(event)
    if set(by_node) != set(lower.nodes):
        raise ValueError(
            "Embedded history requires at least one recorded event per lower node."
        )
    positions, branches = {}, {}
    for branch, events in by_branch.items():
        pitch = pitches[branch] if isinstance(pitches, dict) else pitches
        events.sort(key=lambda e: (rank[e["lower_node"]], event_rank[e["id"]]))
        interior_end = min(
            (forks[rec["id"], e["id"]] for e in events if e["type"] == "speciation"),
            default=xy[branch][0],
        )
        free = [e for e in events if e["type"] not in {"leaf", "speciation"}]
        offsets, cursor = {}, 0.0
        for event in reversed(free):
            if event["type"] == "origin":
                cursor += pitch  # The larger origin star is not a vertical fork.
            offsets[event["id"]] = cursor
            cursor += pitch
        parent_x = (
            xy[upper.parents[branch]][0]
            if branch in upper.parents
            else xy[branch][0] - unit
        )
        if any(e["type"] == "speciation" for e in events):
            free_right = interior_end - pitch
        else:
            free_right = (parent_x + xy[branch][0]) / 2 + (
                min(offsets.values(), default=0) + max(offsets.values(), default=0)
            ) / 2
        free_positions = {eid: free_right - offset for eid, offset in offsets.items()}
        for event in events:
            x, y = xy[branch]
            y += lanes[rec["id"], branch, event["lower_node"]]
            if event["type"] == "speciation":
                event_x = forks[rec["id"], event["id"]]
            elif event["type"] == "leaf":
                event_x = x
            else:
                event_x = free_positions[event["id"]]
            positions[event["id"]] = (event_x, y)
            branches[event["id"]] = branch
    return by_node, positions, branches


def _lower_primitives(
    scene, rec, lower, upper, xy, unit, offset, lanes, forks, pitch, *, time_scaled
):
    by_node, positions, branches = _event_geometry(
        rec, lower, upper, xy, unit, lanes, forks, pitch
    )
    color = GENE_COLORS[offset % len(GENE_COLORS)]
    for nid in lower.order:
        events = by_node[nid]
        links = [(events[i - 1], events[i]) for i in range(1, len(events))]
        if nid in lower.parents:
            parent_events = by_node[lower.parents[nid]]
            links.insert(0, (parent_events[-1], events[0]))
        for before, after in links:
            start, end = positions[before["id"]], positions[after["id"]]
            transfer = before.get("recipient_lower_node") == nid and before["type"] in {
                "transfer",
                "transfer_out",
            }
            if transfer:
                if before["recipient_node"] != branches[after["id"]]:
                    raise ValueError(
                        "Transfer endpoint does not match its recorded recipient entry."
                    )
                # Reserve a fresh recipient entry before its first event.
                branch = branches[after["id"]]
                parent_x = (
                    xy[upper.parents[branch]][0]
                    if branch in upper.parents
                    else xy[branch][0] - unit
                )
                entry = (
                    end
                    if after["type"] == "transfer_in"
                    else ((parent_x + end[0]) / 2, end[1])
                )
                scene.primitives.append(
                    Primitive(
                        "transfer",
                        f"transfer:{rec['id']}:{before['id']}",
                        [start, entry],
                        color=EVENT_STYLE["transfer"][0],
                        owner=(rec["id"], nid),
                        tree=lower.id,
                    )
                )
                if entry != end:
                    scene.primitives.append(
                        Primitive(
                            "line",
                            f"transfer-entry:{rec['id']}:{before['id']}",
                            [entry, end],
                            color=color,
                            owner=(rec["id"], nid),
                            tree=lower.id,
                        )
                    )
            else:
                points = _route(
                    upper,
                    xy,
                    branches[before["id"]],
                    branches[after["id"]],
                    start,
                    end,
                    start_fork_x=start[0] if before["type"] == "speciation" else None,
                )
                scene.primitives.append(
                    Primitive(
                        "line",
                        f"line:{rec['id']}:{before['id']}:{after['id']}",
                        points,
                        color=color,
                        owner=(rec["id"], nid),
                        tree=lower.id,
                    )
                )
        for event in events:
            point = positions[event["id"]]
            scene.event_points[rec["id"], event["id"]] = point
            event_color, marker = EVENT_STYLE[event["type"]]
            scene.primitives.append(
                Primitive(
                    "event",
                    f"event:{rec['id']}:{event['id']}",
                    [point],
                    text=event["type"],
                    color=event_color,
                    marker=marker,
                    owner=(rec["id"], nid),
                    tree=lower.id,
                )
            )
        if (
            not time_scaled
            and not lower.nodes[nid]["children"]
            and lower.nodes[nid]["label"]
        ):
            x, y = positions[events[-1]["id"]]
            scene.primitives.append(
                Primitive(
                    "text",
                    f"lower-label:{rec['id']}:{nid}",
                    [(x + 5, y)],
                    text=lower.nodes[nid]["label"],
                    color=color,
                    owner=(rec["id"], nid),
                    tree=lower.id,
                )
            )
    add_marginalized_side_stubs(scene, rec, upper, xy, positions, color, lanes)


def _standalone_scene(document, width, spacing, view=None):
    scene = Scene(width, 0)
    for tree in document.trees.values():
        xy, unit, height = _coordinates(
            tree,
            width,
            spacing=spacing,
            leaf_order=(view or {}).get("leaf_order", {}).get(tree.id),
        )
        shifted = {nid: (x, y + scene.height) for nid, (x, y) in xy.items()}
        for nid, points in _upper_paths(tree, shifted, unit).items():
            scene.primitives.append(
                Primitive(
                    "line",
                    f"tree:{tree.id}:{nid}",
                    points,
                    owner=(tree.id, nid),
                    tree=tree.id,
                )
            )
        for nid, node in tree.nodes.items():
            if node["label"]:
                x, y = shifted[nid]
                scene.primitives.append(
                    Primitive(
                        "text",
                        f"label:{tree.id}:{nid}",
                        [(x + 5, y)],
                        text=node["label"],
                        owner=(tree.id, nid),
                        tree=tree.id,
                    )
                )
        scene.height += height + 35
    return scene


def _display_selection(scene, document):
    selection = document.record["provenance"].get("display_selection")
    if not selection:
        return scene
    tree = document.trees[selection["tree"]]
    selected = {nid for nid in tree.nodes if tree.ancestral(selection["node"], nid)}
    rec_ids = {
        r["id"]
        for r in document.record["reconciliations"]
        if r["lower_tree"] == tree.id
    }
    owners = rec_ids or {tree.id}
    scene.primitives = [
        p
        for p in scene.primitives
        if p.owner is None or p.tree != tree.id or p.owner[1] in selected
    ]
    event_keys = {
        (r["id"], e["id"])
        for r in document.record["reconciliations"]
        if r["id"] in owners
        for e in r["events"]
        if e["lower_node"] in selected
    }
    scene.event_points = {
        key: xy
        for key, xy in scene.event_points.items()
        if key[0] not in rec_ids or key in event_keys
    }
    scene.notices.append(
        "Display-only clade selection; scientific trees/events are unchanged. Incoming transfer arrows retain their recorded external donor context."
    )
    return scene


def build_scene(
    document: ReconciliationDocument,
    *,
    width=720.0,
    font_size=8,
    view=None,
    upper_scale: float | None = None,
) -> Scene:
    """Lay out a history. With upper_scale (points per upper time unit),
    return geometry and metadata for a caller that draws its own labels.
    """
    if not math.isfinite(width) or width < 360:
        raise ValueError("Document width must be at least 5 inches.")
    if not math.isfinite(font_size) or not 0 < font_size <= 72:
        raise ValueError("Font size must be positive and at most 72 points.")
    if view is None:
        view = default_view(document)
    time_scaled = upper_scale is not None
    time_x = scaled_upper_x(document, view, upper_scale) if time_scaled else None
    spacing = 12 if time_scaled else max(12, font_size * 1.5)
    recs = document.record["reconciliations"]
    upper_ids = {r["upper_tree"] for r in recs}
    lower_ids = {r["lower_tree"] for r in recs}
    if (view or {}).get("layout") == "observed_embedded":
        from nwkit.reconciliation_composition import compose_observed_document

        return _display_selection(
            compose_observed_document(
                document, width=width, font_size=font_size, view=view
            ),
            document,
        )
    if (view or {}).get("layout") == "standalone" or not recs:
        scene = _standalone_scene(document, width, spacing, view)
        scene.notices.append(source_label(document.record))
        return _display_selection(scene, document)
    if _needs_composition(document, upper_ids, lower_ids, view):
        from nwkit.reconciliation_composition import compose_document

        return _display_selection(
            compose_document(document, width=width, font_size=font_size, view=view),
            document,
        )
    if any(r["history_kind"] == "expectation" for r in recs):
        raise ValueError(
            "Expectation maps require a separate view; N2 renders histories, not expectation values as events."
        )
    upper = document.trees[next(iter(upper_ids))]
    lanes, widths = corridor_lanes(
        recs, document.trees, spacing, time_scaled=time_scaled
    )
    corridor_width = max(spacing + 8, max(widths.values(), default=0))
    for nid in upper.nodes:
        widths[nid] = corridor_width
    xy, unit, height = _coordinates(
        upper,
        width,
        spacing=spacing,
        leaf_order=(view or {}).get("leaf_order", {}).get(upper.id),
        branch_widths=widths,
        time_x=time_x,
    )
    branch_spans = None
    if time_x is not None:
        check_corridor_clearance(upper, xy, corridor_width)
        width = max(width, max(time_x.values()) + 130)
        # Only gene edges need track spacing. A gene root fixed at a species
        # split has no incoming track, even if the species has a parent.
        rec = recs[0]
        lower = document.trees[rec["lower_tree"]]
        routed = {
            e["upper_node"] for e in rec["events"] if e["lower_node"] in lower.parents
        }
        branch_spans = {
            n: time_x[n] - time_x[p] for n, p in upper.parents.items() if n in routed
        }
    scene = Scene(width, height)
    pitch = corridor_pitch(
        recs, unit, lanes, widths, spacing, branch_spans=branch_spans
    )
    forks = speciation_forks(recs, xy, unit, lanes, widths, pitch=pitch)
    _upper_primitives(scene, upper, xy, unit, widths, time_scaled=time_scaled)
    for index, rec in enumerate(sorted(recs, key=lambda r: r["id"])):
        _lower_primitives(
            scene,
            rec,
            document.trees[rec["lower_tree"]],
            upper,
            xy,
            unit,
            index,
            lanes,
            forks,
            pitch,
            time_scaled=time_scaled,
        )
        scene.notices.append(model_label(rec))
        if (
            rec["selection"].get("measurement")
            == "partially_marginalized_ordered_derivation_v1"
        ):
            scene.notices.append(
                "Nonobserved side histories are integrated in E; this representative is not full R MAP or marginal H MAP, and its events are not posterior support."
            )
        if rec.get("summary"):
            scene.notices.append(summary_label(rec))
    ys = [y for p in scene.primitives for _, y in p.points]
    low = min(ys) if ys else 0
    for primitive in scene.primitives:
        primitive.points = [(x, y - low + 15) for x, y in primitive.points]
    scene.event_points = {
        key: (x, y - low + 15) for key, (x, y) in scene.event_points.items()
    }
    scene.height = (max(ys) - low + 35) if ys else height
    scene.notices.append(source_label(document.record))
    if time_x is not None:
        check_loss_clearance(scene, recs[0], time_x)
        time_unit = upper.record["branch_length_unit"]
        scene.caption = (
            f"Species time ({time_unit}). Gene event positions are schematic."
        )
        scene.notices.append(
            f"Upper tree {upper.id} uses {upper_scale} points per {time_unit}. "
            "Event positions within branches do not imply gene dates."
        )
    else:
        scene.notices.append(
            "Retained branch units (not used as layout time): "
            + ", ".join(
                f"{t.id}={t.record['branch_length_unit']}"
                for t in document.trees.values()
            )
        )
    return _display_selection(scene, document)


def _needs_composition(document, upper_ids, lower_ids, view):
    return bool(
        document.record["transformations"]
        or len(upper_ids) != 1
        or upper_ids & lower_ids
        or set(document.trees) != upper_ids | lower_ids
        or (view or {}).get("layout") == "paired"
    )

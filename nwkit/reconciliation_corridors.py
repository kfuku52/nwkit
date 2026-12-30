"""Display geometry for species corridors and required terminal extinctions."""

from __future__ import annotations

import textwrap
from bisect import bisect_left, bisect_right
from collections import defaultdict

from nwkit.reconciliation_spacing import horizontal_pitch, horizontal_tracks


def sibling_corridor_widths(tree, widths):
    """Keep both sides of each species split as wide as its crowded child."""
    result = dict(widths)
    for node in tree.nodes.values():
        children = node["children"]
        if children:
            width = max(widths[child] for child in children)
            result.update((child, width) for child in children)
    return result


def corridor_pitch(recs, unit, lanes, widths, spacing=12, *, branch_spans=None):
    """Use one pitch for topology, or an independent pitch per dated edge."""
    counts: defaultdict[str, list[int]] = defaultdict(lambda: [0, 0])
    offsets: defaultdict[str, float] = defaultdict(float)
    for rec in recs:
        for event in rec["events"]:
            branch = event["upper_node"]
            if branch is None:
                continue
            if event["type"] == "speciation":
                counts[branch][1] += 1
            elif event["type"] != "leaf":
                counts[branch][0] += 2 if event["type"] == "origin" else 1
            offsets[branch] = max(
                offsets[branch], abs(lanes[rec["id"], branch, event["lower_node"]])
            )
    if branch_spans is not None:
        # Mitered junctions bound x and y independently. Each additional
        # lane adds 9 points of half-width for at most 6 points of fork offset.
        pitches = dict.fromkeys(offsets, spacing / 2)
        for branch, span in branch_spans.items():
            free, forks = counts[branch]
            # The last fork or a fixed tip occupies the endpoint. Without
            # forks, leave one final interval after the centered events.
            gaps = free + max(1, forks)
            pitches[branch] = min(spacing / 2, span / gaps)
            # Circle/square radius plus both half-strokes. Loss crosses
            # need a separate check against the actual routed turns.
            if pitches[branch] <= 3 + 1.2:
                raise ValueError(
                    f"Insufficient room for gene tracks at {branch}. Increase upper_scale."
                )
        return pitches
    return horizontal_pitch(
        unit,
        [sum(c) for c in counts.values()],
        [(c[1], widths[b], offsets[b]) for b, c in counts.items()],
        spacing,
    )


def corridor_lanes(recs, trees, spacing, *, time_scaled=False):
    """Share lanes across an ancestor and its descendant copy branches."""
    from nwkit.reconciliation_scene import _canonical_order

    ranks: dict[str, dict[str, int]] = {}
    ends: dict[str, dict[str, int]] = {}
    grouped: defaultdict[str, defaultdict[str, set[str]]] = defaultdict(
        lambda: defaultdict(set)
    )
    empty: defaultdict[str, defaultdict[str, list[dict]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for rec in recs:
        rid, tree = rec["id"], trees[rec["lower_tree"]]
        order = _canonical_order(tree)
        ranks[rid] = {nid: i for i, nid in enumerate(order)}
        ends[rid] = {}
        for nid in reversed(order):
            ends[rid][nid] = max(
                [ranks[rid][nid]] + [ends[rid][c] for c in tree.nodes[nid]["children"]]
            )
        for event in rec["events"]:
            grouped[event["upper_node"]][rid].add(event["lower_node"])
        for event, branch in marginalized_terminal_sides(rec, trees[rec["upper_tree"]]):
            grouped[branch][rid]  # Keep empty-side lanes separate from H ancestry.
            empty[branch][rid].append(event)
    lanes: dict[tuple[str, ...], float] = {}
    widths = {}
    lower = {r["id"]: trees[r["lower_tree"]] for r in recs}
    for branch, histories in grouped.items():
        frontiers = {}
        for rid, members in histories.items():
            ordered = sorted(members, key=ranks[rid].__getitem__)
            frontiers[rid] = [
                nid
                for i, nid in enumerate(ordered)
                if i == len(ordered) - 1 or ranks[rid][ordered[i + 1]] > ends[rid][nid]
            ]
        count = sum(
            len(nodes) + len(empty[branch][rid]) for rid, nodes in frontiers.items()
        )
        if time_scaled:
            # A duplication sits halfway between its two daughters. Leave
            # nine points for its square and a daughter's stroked loss cross.
            step = 18
        else:
            step = spacing * max(
                max(1, len(textwrap.wrap(lower[rid].nodes[nid]["label"], 24)))
                for rid, members in histories.items()
                for nid in members | {e["lower_node"] for e in empty[branch][rid]}
            )
        widths[branch] = step * count + 8
        base = 0
        for rid in sorted(histories):
            indices = [ranks[rid][nid] for nid in frontiers[rid]]
            for nid in histories[rid]:
                first = bisect_left(indices, ranks[rid][nid])
                last = bisect_right(indices, ends[rid][nid]) - 1
                center = base + (first + last) / 2 - (count - 1) / 2
                lanes[rid, branch, nid] = step * center
            for index, event in enumerate(empty[branch][rid]):
                center = base + len(indices) + index - (count - 1) / 2
                lanes[rid, branch, event["id"], "empty"] = step * center
            base += len(indices) + len(empty[branch][rid])
    return lanes, widths


def corridor_centers(tree, leaves, widths, spacing, *, time_scaled=False):
    """Pack subtree envelopes so neighboring corridors retain visible space."""
    rank = {nid: i for i, nid in enumerate(leaves)}
    ranges, heights, centers, offsets = {}, {}, {}, {}
    for nid in reversed(tree.order):
        children = tree.nodes[nid]["children"]
        if not children:
            ranges[nid] = (rank[nid], rank[nid], 1)
            heights[nid] = widths.get(nid, 12) + spacing
            if not time_scaled:
                lines = max(1, len(textwrap.wrap(tree.nodes[nid]["label"], 24)))
                heights[nid] = max(heights[nid], 2 * spacing * lines)
            centers[nid] = heights[nid] / 2
            continue
        children = sorted(children, key=lambda c: ranges[c][0])
        ranges[nid] = (
            min(ranges[c][0] for c in children),
            max(ranges[c][1] for c in children),
            sum(ranges[c][2] for c in children),
        )
        # In a dated tree put the incoming corridor between its two subtrees.
        gap = spacing + widths[nid] if time_scaled else spacing
        cursor = 0.0
        for child in children:
            offsets[child] = cursor
            cursor += heights[child] + gap
        cursor -= gap
        if time_scaled:
            center = offsets[children[1]] - gap / 2
        else:
            center = sum(offsets[c] + centers[c] for c in children) / len(children)
        half = widths.get(nid, 12) / 2 + spacing / 2
        low, high = min(0, center - half), max(cursor, center + half)
        for child in children:
            offsets[child] -= low
        centers[nid], heights[nid] = center - low, high - low
    if any(hi - lo + 1 != count for lo, hi, count in ranges.values()):
        # An explicit interleaved leaf order cannot be packed as planar subtrees.
        if time_scaled:
            raise ValueError(
                "upper_scale requires a leaf order that keeps each clade together."
            )
        # Preserve that order with conservative clearance rather than reorder it.
        step = max(widths.values(), default=12) + 2 * spacing
        y = {nid: (i + 0.5) * step for i, nid in enumerate(leaves)}
        for nid in reversed(tree.order):
            children = tree.nodes[nid]["children"]
            if children:
                y[nid] = sum(y[c] for c in children) / len(children)
        return y, len(leaves) * step
    starts, y = {tree.root: 0.0}, {}
    for nid in tree.order:
        y[nid] = starts[nid] + centers[nid]
        for child in tree.nodes[nid]["children"]:
            starts[child] = starts[nid] + offsets[child]
    return y, heights[tree.root]


def speciation_forks(recs, xy, unit, lanes, widths, *, pitch=None):
    """Separate concurrent copy forks inside the species junction envelope."""
    groups = defaultdict(list)
    for rec in recs:
        for event in rec["events"]:
            if event["type"] == "speciation" and event["upper_node"] is not None:
                branch = event["upper_node"]
                lane = lanes[rec["id"], branch, event["lower_node"]]
                groups[branch].append((lane, rec["id"], event["id"]))
    if pitch is None:
        pitch = corridor_pitch(recs, unit, lanes, widths)
    forks = {}
    for branch, events in groups.items():
        events.sort()
        step = pitch[branch] if isinstance(pitch, dict) else pitch
        tracks = horizontal_tracks(xy[branch][0], len(events), step)
        for (_, rid, eid), x in zip(events, tracks, strict=True):
            forks[rid, eid] = x
    return forks


def required_terminal_losses(rec, upper):
    """Only interpret the documented aioi pure-loss terminal boundary case.

    General empty observations are not biological losses. Even here the stub
    represents required extinction; its midpoint is never an inferred time.
    """
    model = rec["model"]
    conditions = model.get("conditions", {})
    if (
        not isinstance(model.get("id"), str)
        or model.get("id") not in {"undated_DL", "undated_DTL", "undated_DTLX"}
        or rec["history_kind"] != "representative"
        or rec["selection"].get("measurement")
        != "partially_marginalized_ordered_derivation_v1"
        or not isinstance(conditions, dict)
        or any(
            isinstance(conditions.get(key), bool) or conditions.get(key) != 0
            for key in ("duplication", "transfer")
        )
    ):
        return []
    detection = conditions.get("detection", {})
    mapping = conditions.get("mapping", {})
    if not isinstance(detection, dict) or not isinstance(mapping, dict) or not mapping:
        return []
    observed = {e["upper_node"] for e in rec["events"] if e["type"] == "leaf"}
    result = []
    for event in rec["events"]:
        annotations = event.get("annotations", {})
        branch = annotations.get("marginalized_species")
        if (
            event["type"] != "speciation"
            or type(annotations.get("observed_arity")) is not int
            or annotations.get("observed_arity") != 1
        ):
            continue
        if not isinstance(branch, str) or branch not in upper.nodes:
            continue
        node = upper.nodes[branch]
        if (
            not node["children"]
            and upper.parents.get(branch) == event["upper_node"]
            and detection.get(node["label"]) == 1
            and not isinstance(detection.get(node["label"]), bool)
            and node["label"] not in mapping.values()
            and branch not in observed
            and isinstance(conditions.get("loss"), (int, float))
            and not isinstance(conditions.get("loss"), bool)
            and conditions["loss"] > 0
        ):
            result.append((event, branch))
    return result


def marginalized_terminal_sides(rec, upper):
    if (
        rec["history_kind"] != "representative"
        or rec["selection"].get("measurement")
        != "partially_marginalized_ordered_derivation_v1"
    ):
        return []
    result = []
    for event in rec["events"]:
        annotations = event.get("annotations", {})
        branch = annotations.get("marginalized_species")
        if (
            event["type"] == "speciation"
            and type(annotations.get("observed_arity")) is int
            and annotations["observed_arity"] == 1
            and isinstance(branch, str)
            and branch in upper.nodes
            and not upper.nodes[branch]["children"]
            and upper.parents.get(branch) == event["upper_node"]
        ):
            result.append((event, branch))
    return result


def terminal_side_annotations(rec, upper):
    """Share the same conservative interpretation across all displayed layers."""
    losses = required_terminal_losses(rec, upper)
    loss_ids = {event["id"] for event, _ in losses}
    for event, branch in marginalized_terminal_sides(rec, upper):
        is_loss = event["id"] in loss_ids
        prefix = "integrated-loss" if is_loss else "empty-side"
        name = f"{prefix}:{rec['id']}:{event['id']}:{branch}"
        note = (
            (
                "Display interpretation: required terminal extinction with recorded "
                "D=T=0 and detection=1. The nonobserved side is integrated in E. "
                "The midpoint is a layout convention, not an inferred loss time "
                "or an additional recorded event."
            )
            if is_loss
            else (
                "Display of the source-recorded marginalized terminal side E. "
                "Biological loss and incomplete detection histories remain integrated. "
                "The midpoint is a layout convention, not an inferred event time "
                "or an additional recorded event."
            )
        )
        yield event, branch, "loss" if is_loss else "empty_observation", name, note


def add_marginalized_side_stubs(scene, rec, upper, xy, positions, lineage_color, lanes):
    from nwkit.reconciliation_scene import EVENT_STYLE, Primitive, _route

    for event, branch, kind, name, note in terminal_side_annotations(rec, upper):
        start = positions[event["id"]]
        x, y = xy[branch]
        y += lanes[rec["id"], branch, event["id"], "empty"]
        parent_x = xy[upper.parents[branch]][0]
        end = ((parent_x + x) / 2, y)
        owner = (rec["id"], event["lower_node"])
        tree = rec["lower_tree"]
        scene.primitives.append(
            Primitive(
                "line",
                f"{name}:stub",
                _route(
                    upper,
                    xy,
                    event["upper_node"],
                    branch,
                    start,
                    end,
                    start_fork_x=start[0],
                ),
                color=lineage_color if kind == "loss" else "#6b7280",
                owner=owner,
                tree=tree,
                annotation=note,
            )
        )
        color, marker = EVENT_STYLE[kind]
        scene.primitives.append(
            Primitive(
                "event",
                name,
                [end],
                text=kind,
                color=color,
                marker=marker,
                owner=owner,
                tree=tree,
                annotation=note,
            )
        )
    add_terminal_side_notice(scene, rec, upper)


def add_terminal_side_notice(scene, rec, upper):
    if required_terminal_losses(rec, upper):
        scene.notices.append(
            "Loss stubs show required terminal extinction only for recorded "
            "aioi D=T=0, detection=1 boundaries. Their midpoint is a display "
            "convention; the side history remains integrated in E and no loss "
            "time, additional event record or posterior support is inferred."
        )

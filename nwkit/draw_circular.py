"""Sparse tip labels and clade arcs in the original units of a circular tree."""

from __future__ import annotations

import csv
import math
import sys
from collections import defaultdict
from contextlib import nullcontext
from dataclasses import dataclass
from pathlib import Path

from matplotlib.colors import is_color_like, to_rgba
from matplotlib.lines import Line2D

from nwkit.draw_quality import DrawingArtist

_MARKERS = {"circle": ("o", 0.44), "diamond": ("D", 0.70), "square": ("s", 0.48)}


@dataclass(frozen=True)
class CircularAnnotation:
    label: str
    color: str
    radius: float | None
    weight: float | None
    marker: str
    placement: str
    legend: str = ""
    marker_size: float | None = None


def _positive(value, column):
    if not value:
        return None
    number = float(value)
    if not math.isfinite(number) or number <= 0:
        raise ValueError(
            f"--circular-annotations {column} must be positive and finite."
        )
    return number


def _entry(node, row):
    placement = row.get("placement") or ("tip" if node.is_leaf else "arc")
    if placement not in ({"tip"} if node.is_leaf else {"arc", "callout"}):
        raise ValueError(f"Invalid circular placement for {node.name}: {placement}")
    color = row.get("color") or "#181818"
    if not is_color_like(color):
        raise ValueError(f"Invalid circular annotation color for {node.name}: {color}")
    marker = row.get("marker", "")
    if marker and marker not in _MARKERS:
        raise ValueError("Circular marker must be circle, diamond, square or empty.")
    legend = row.get("legend", "")
    marker_size = _positive(row.get("marker_size"), "marker_size")
    if (legend or marker_size) and not marker:
        raise ValueError(
            f"Circular legend or marker_size needs a marker for {node.name}."
        )
    radius = _positive(row.get("radius"), "radius")
    weight = _positive(row.get("weight"), "weight")
    label = row.get("label", "")
    if not node.is_leaf and (weight or radius is None):
        raise ValueError("Clade arcs need a radius and cannot have tip weights.")
    if node.is_leaf and not (label or marker or weight):
        raise ValueError("Circular tips need a label, marker or weight.")
    return CircularAnnotation(
        label, color, radius, weight, marker, placement, legend, marker_size
    )


def _annotation_rows(stream):
    # Preserve literal, numeric-looking identifiers without loading pandas.
    reader = csv.reader(stream, delimiter="\t", strict=True)
    try:
        header = next((r for r in reader if r), [])
        if header:
            header[0] = header[0].removeprefix("\ufeff")
        columns = {
            "node",
            "label",
            "color",
            "radius",
            "weight",
            "marker",
            "marker_size",
            "placement",
            "legend",
        }
        if (
            "node" not in header
            or set(header) - columns
            or len(set(header)) != len(header)
        ):
            raise ValueError(
                "--circular-annotations requires a node table with unique, known columns."
            )
        for row in reader:
            if not row:
                continue
            if len(row) > len(header):
                raise ValueError(
                    f"Extra fields in --circular-annotations on line {reader.line_num}."
                )
            yield dict(zip(header, row, strict=False))
    except csv.Error as error:
        raise ValueError(
            f"Invalid --circular-annotations TSV on line {reader.line_num}."
        ) from error


def read_circular_annotations(path, tree, *, layout, packing, densitree, tip_spacing):
    if path is None:
        return {}
    if (layout, packing, densitree, tip_spacing) != (
        "circular",
        "standard",
        "none",
        "uniform",
    ):
        raise ValueError(
            "--circular-annotations requires --layout circular, standard packing, uniform base spacing and no densitree."
        )
    nodes = defaultdict(list)
    for node in tree.traverse():
        if node.name:
            nodes[str(node.name)].append(node)
    entries = {}
    source = (
        nullcontext(sys.stdin)
        if path == "-"
        else Path(path).open(encoding="utf-8-sig", newline="")
    )
    legend_styles: dict[str, tuple[str, float | None, tuple[float, ...]]] = {}
    with source as stream:
        for row in _annotation_rows(stream):
            name = row.get("node", "")
            if len(nodes[name]) != 1:
                raise ValueError(
                    f"Circular annotation node is missing or ambiguous: {name}"
                )
            node = nodes[name][0]
            if node in entries:
                raise ValueError(f"Duplicate circular annotation node: {name}")
            entry = _entry(node, row)
            if entry.legend:
                style = (entry.marker, entry.marker_size, to_rgba(entry.color))
                if legend_styles.setdefault(entry.legend, style) != style:
                    raise ValueError(
                        f"Conflicting circular legend styles for {entry.legend}."
                    )
            entries[node] = entry
    if not entries:
        raise ValueError("--circular-annotations requires a nonempty node table.")
    return entries


def _xy(degrees, radius):
    angle = math.radians(degrees)
    return (radius * math.cos(angle), radius * math.sin(angle))


def _draw_text(frame, node, entry, angle, radius, size, tangent=False, italic=False):
    flip = math.cos(math.radians(angle)) < 0
    rotation = angle + (180 if flip else 0)
    align = "right" if flip else "left"
    if tangent:
        rotation = angle - 90 if math.sin(math.radians(angle)) >= 0 else angle + 90
        align = "center"
    artist = frame.ax.text(
        *_xy(angle, radius),
        entry.label,
        ha=align,
        va="center",
        fontsize=size,
        rotation=rotation,
        rotation_mode="anchor",
        color=entry.color,
        fontweight="normal" if node.is_leaf else "bold",
        fontstyle="italic" if italic else "normal",
        parse_math=False,
        zorder=7,
        clip_on=False,
    )
    frame.drawing_artists.append(
        DrawingArtist(artist, kind="circular_label", owner=node)
    )


def _draw_tip(frame, layout, node, entry, size, unit, italic):
    angle = layout.label_angles[node]
    start = math.hypot(layout.xcoord[node], layout.ycoord[node])
    radius = entry.radius or start + unit * size * 0.6
    if radius < start:
        raise ValueError(f"Circular label radius is inside the branch for {node.name}.")
    gap = unit * size * 0.27
    if radius - start > 2 * gap:
        frame.ax.plot(
            *zip(_xy(angle, start + gap), _xy(angle, radius - gap), strict=True),
            color="#888888",
            linewidth=0.3,
            linestyle=(0, (2.4, 3.3)),
            zorder=1,
        )
    _draw_text(frame, node, entry, angle, radius, size, italic=italic)


def _draw_arc(frame, layout, node, entry, size, unit):
    values = [layout.label_angles[t] for t in node.leaves()]
    a, b = min(values), max(values)
    radius = entry.radius
    steps = max(2, math.ceil((b - a) * 2))
    points = [_xy(a + (b - a) * i / steps, radius) for i in range(steps + 1)]
    tangent = entry.placement == "arc"
    frame.ax.plot(
        *zip(*points, strict=True),
        color=entry.color,
        linewidth=size * (0.12 if tangent else 0.24),
        solid_capstyle="butt",
        zorder=4,
    )
    if entry.label:
        _draw_text(
            frame,
            node,
            entry,
            (a + b) / 2,
            radius + unit * size * (1.4 if tangent else 0.6),
            size * (1.28 if tangent else 1.13),
            tangent=tangent,
        )


def _draw_marker_legend(frame, handles, size):
    artist = frame.ax.legend(
        handles=list(handles.values()),
        labels=list(handles),
        loc="upper left",
        bbox_to_anchor=(0.022, 0.978),
        bbox_transform=frame.fig.transFigure,
        fontsize=size * 1.13,
        markerscale=1.45,
        frameon=False,
        borderaxespad=0,
        borderpad=0,
        labelspacing=0.5,
        handlelength=1,
        handletextpad=0.45,
    )
    for text in artist.get_texts():
        text.set_parse_math(False)
    # This legend sits inside the canvas, so check it against branches as well.
    frame.drawing_artists.append(
        DrawingArtist(artist, kind="circular_legend", priority=100)
    )


def draw_circular_annotations(frame, layout, entries, font_size, italic, legend=True):
    """Center the annotated tree, retaining its branch-length transform."""
    limit = max(
        [math.hypot(layout.xcoord[n], layout.ycoord[n]) for n in layout.xcoord]
        + [entry.radius or 0 for entry in entries.values()]
    )
    size = float(font_size)
    side = min(frame.fig.get_size_inches()) * 72
    usable = side / 2 - size * 3.4
    if usable <= 0 or limit <= 0:
        raise ValueError(
            "Circular annotations need a positive tree extent and a larger canvas."
        )
    unit = limit / usable
    extent = unit * side / 2
    frame.ax.set_position([0, 0, 1, 1])
    frame.ax.set_xlim(-extent, extent)
    frame.ax.set_ylim(-extent, extent)
    handles: dict[str, Line2D] = {}
    for node, entry in entries.items():
        if entry.marker:
            symbol, scale = _MARKERS[entry.marker]
            (handle,) = frame.ax.plot(
                layout.xcoord[node],
                layout.ycoord[node],
                marker=symbol,
                linestyle="none",
                color=entry.color,
                markersize=entry.marker_size or size * scale,
                markeredgewidth=0.3,
                markeredgecolor="white",
                zorder=6,
            )
            if entry.legend:
                handles.setdefault(entry.legend, handle)
        if not node.is_leaf:
            _draw_arc(frame, layout, node, entry, size, unit)
        elif entry.label:
            _draw_tip(frame, layout, node, entry, size, unit, italic)
    if legend and handles:
        _draw_marker_legend(frame, handles, size)

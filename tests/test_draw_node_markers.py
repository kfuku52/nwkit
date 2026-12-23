"""Numeric markers belong at the vertices of the displayed phylogram."""

import json
import xml.etree.ElementTree as ET

import pytest
from ete4 import Tree
from matplotlib import colormaps
from matplotlib.colors import to_hex

from nwkit import draw, draw_render
from nwkit.cli import main
from nwkit.draw_layouts import make_tree_layout

TREE = (
    "(((A:1[&&NHX:ufboot=88],B:1)AB:1[&&NHX:ufboot=0],"
    "(C:1,D:1)CD:1[&&NHX:ufboot=50])ABCD:1[&&NHX:ufboot=100],"
    "((E:1,F:1):1[&&NHX:ufboot=bad],(G:1,H:1):1[&&NHX:ufboot=inf],"
    "(I:1,J:1):1[&&NHX:ufboot=nan]):1)Root[&&NHX:ufboot=90];"
)


def _render(tmp_path, layout, tree, *options):
    output = tmp_path / "tree.svg"
    main(
        [
            "draw",
            "-i",
            tree,
            "-o",
            str(output),
            "--layout",
            layout,
            "--species-overlap-node-plot",
            "no",
            "--support-labels",
            "no",
            "--legend",
            "no",
            "--collision-policy",
            "error",
            *options,
        ]
    )
    return output.read_bytes()


@pytest.mark.parametrize("layout", ["rectangular", "circular"])
def test_marker_centers_colors_and_size(tmp_path, monkeypatch, layout):
    axes = []
    save = draw.save_drawing

    def capture(figure, *args, **kwargs):
        axes.append(figure.axes[0])
        return save(figure, *args, **kwargs)

    monkeypatch.setattr(draw, "save_drawing", capture)
    svg = _render(tmp_path, layout, TREE, "--node-marker-property", "ufboot")
    assert len(ET.fromstring(svg).findall(".//{*}use")) == 3
    (ax,) = axes
    (markers,) = ax.collections
    assert markers.get_sizes() == pytest.approx([2.5**2])
    assert markers.get_linewidths() == pytest.approx([0.2])
    r, g, b, alpha = markers.get_edgecolors()[0]
    assert 0 < r == g == b < 1 and alpha == 1
    assert max(line.zorder for line in ax.lines) < markers.zorder
    assert markers.zorder < min(text.zorder for text in ax.texts)

    centers = {
        to_hex(color): tuple(point)
        for color, point in zip(
            markers.get_facecolors(), markers.get_offsets(), strict=True
        )
    }
    geometry = make_tree_layout(Tree(TREE, parser=1), layout=layout)
    for name, fraction in [("AB", 0.0), ("CD", 0.5), ("ABCD", 1.0)]:
        vertex = next(
            path[-1] for node, path in geometry.edge_paths.items() if node.name == name
        )
        assert centers[to_hex(colormaps["viridis"](fraction))] == pytest.approx(vertex)


@pytest.mark.parametrize("layout", ["rectangular", "circular"])
def test_fixed_scale_support_and_custom_diameter(tmp_path, layout):
    # The unlabeled clade carries NWKIT's finite missing-support sentinel.
    tree = "(((A:1,B:1)0:1,(C:1,D:1)1:1)100:1,(E:1,F:1):2)90;"
    svg = ET.fromstring(
        _render(
            tmp_path,
            layout,
            tree,
            "-f",
            "0",
            "--node-marker-property",
            "support",
            "--node-marker-palette",
            "plasma",
            "--node-marker-min",
            "-1",
            "--node-marker-max",
            "3",
            "--node-marker-size",
            "4",
        )
    )
    markers = svg.findall(".//{*}use")
    assert len(markers) == 3
    for fraction in (0.25, 0.5, 1.0):
        color = to_hex(colormaps["plasma"](fraction))
        assert any(f"fill: {color}" in marker.get("style") for marker in markers)
    paths = [p.get("d") for p in svg.findall(".//{*}path[@id]")]
    assert any(d.startswith("M 0 2 ") and "C " in d for d in paths)


@pytest.mark.parametrize("layout", ["rectangular", "circular"])
def test_coincident_markers_allowed_but_label_collisions_still_fail(tmp_path, layout):
    tree = "(((A:1,B:1):0[&&NHX:ufboot=5]):1[&&NHX:ufboot=95],C:2);"
    options = ["--node-marker-property", "ufboot"]
    svg = ET.fromstring(_render(tmp_path, layout, tree, *options))
    first, second = svg.findall(".//{*}use")
    assert (first.get("x"), first.get("y")) == (second.get("x"), second.get("y"))
    with pytest.raises(ValueError, match="unresolved collision"):
        _render(tmp_path, layout, TREE, *options, "--figure-height", "0.5")


@pytest.mark.parametrize("layout", ["rectangular", "circular"])
def test_time_constraint_does_not_cover_numeric_fill(tmp_path, layout):
    tree = "((A:1,B:1)'B(2,4,0.025,0.025)':1[&&NHX:ufboot=75],C:2);"
    svg = ET.fromstring(
        _render(
            tmp_path,
            layout,
            tree,
            "--figure-height",
            "4",
            "--node-marker-property",
            "ufboot",
        )
    )
    constraint, marker = svg.findall(".//{*}use")
    assert "fill: #ffffff" in constraint.get("style")
    assert to_hex(colormaps["viridis"](0.75)) in marker.get("style")
    assert "2–4" in {text.text for text in svg.findall(".//{*}text")}


@pytest.mark.parametrize("layout", ["rectangular", "circular"])
def test_markers_are_opt_in_and_absent_property_changes_nothing(tmp_path, layout):
    plain = _render(tmp_path, layout, TREE)
    assert not ET.fromstring(plain).findall(".//{*}use")
    assert _render(tmp_path, layout, TREE, "--node-marker-property", "absent") == plain


@pytest.mark.parametrize(
    ("option", "value"),
    [
        ("--node-marker-property", " "),
        ("--node-marker-palette", "unknown-palette"),
        ("--node-marker-size", "0"),
        ("--node-marker-size", "-1"),
        ("--node-marker-min", "100"),
        ("--node-marker-max", "-1"),
    ],
)
def test_invalid_marker_options_preserve_output(tmp_path, option, value):
    output = tmp_path / "tree.svg"
    output.write_bytes(b"previous")
    with pytest.raises(ValueError, match=option):
        _render(
            tmp_path,
            "rectangular",
            TREE,
            "--node-marker-property",
            "ufboot",
            option,
            value,
        )
    assert output.read_bytes() == b"previous"


@pytest.mark.parametrize(
    "option", ["--node-marker-min", "--node-marker-max", "--node-marker-size"]
)
def test_marker_numbers_must_be_finite(option, capsys):
    with pytest.raises(SystemExit) as exc:
        main(["draw", option, "nan"])
    assert exc.value.code == 2
    error = capsys.readouterr().err
    assert option in error and "finite" in error


@pytest.mark.parametrize("layout", ["rectangular", "circular"])
@pytest.mark.parametrize("legend", ["yes", "no"])
def test_batched_branches_match_individual_lines_and_full_fit(
    tmp_path, monkeypatch, layout, legend
):
    # Unequal lengths, coincident vertices, mixed widths and terminal colors.
    clades = [
        f"(A{i}:1,B{i}:2):{i % 4}[&&NHX:ufboot={i * 2}:group={i % 2}]"
        for i in range(48)
    ]
    tree = tmp_path / "branches.nwk"
    tree.write_text("(" + ",".join(clades) + ");")
    report = tmp_path / "report.json"
    line_counts = []
    save = draw.save_drawing

    def capture(figure, *args, **kwargs):
        line_counts.append(len(figure.axes[0].lines))
        return save(figure, *args, **kwargs)

    monkeypatch.setattr(draw, "save_drawing", capture)

    def render():
        svg = _render(
            tmp_path,
            layout,
            str(tree),
            "--node-marker-property",
            "ufboot",
            "--ladderize",
            "no",
            "--branch-width-property",
            "ufboot",
            "--branch-color-property",
            "group",
            "--terminal-branch-color",
            "#237847",
            "--legend",
            legend,
            "--figure-height",
            "2.5",
            "--collision-policy",
            "resolve",
            "--layout-report",
            str(report),
        )
        return svg, json.loads(report.read_bytes())

    svg, quality = render()
    markers = ET.fromstring(svg).findall(".//{*}use")
    assert len(markers) == len(clades)
    palette = colormaps["viridis"]
    for i, marker in enumerate(markers):
        assert f"fill: {to_hex(palette(i * 2 / 100))}" in marker.get("style")
    assert quality["final_collision_count"] > 0
    assert quality["branch_collision_check_complete"]
    assert quality["branch_crossing_check_complete"]

    fit = draw_render._fit_artists_within_figure

    def full_fit(**kwargs):
        kwargs["only_tip_labels"] = False
        return fit(**kwargs)

    monkeypatch.setattr(draw_render, "_fit_artists_within_figure", full_fit)
    monkeypatch.setattr(draw_render, "_BRANCH_BATCH_THRESHOLD", 1000)
    assert render() == (svg, quality)
    assert line_counts[1] - line_counts[0] == 3 * len(clades)


def test_circular_constraint_area_matches_fresh_render(tmp_path, monkeypatch):
    # The calibration leader's extent depends on the first full layout pass.
    evaluate = draw_render.evaluate_drawing
    areas = []

    def compare(**kwargs):
        reported = evaluate(**kwargs)
        kwargs["extents"] = None
        fresh = evaluate(**kwargs)
        areas.append(fresh["annotation_occupied_fraction"])
        return reported

    monkeypatch.setattr(draw_render, "evaluate_drawing", compare)
    report = tmp_path / "layout.json"
    _render(
        tmp_path,
        "circular",
        "((A:1,B:1)'B(2,4,0.025,0.025)':1[&&NHX:ufboot=75],C:2);",
        "--figure-height",
        "2.3",
        "--node-marker-property",
        "ufboot",
        "--layout-report",
        str(report),
    )
    assert json.loads(report.read_bytes())["annotation_occupied_fraction"] == areas[-1]

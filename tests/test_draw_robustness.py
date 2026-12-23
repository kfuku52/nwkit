import json
import math
import os
import random
from pathlib import Path

import matplotlib.pyplot as plt
import pytest
from ete4 import Tree
from matplotlib.transforms import Bbox

import nwkit.draw as draw_module
from nwkit.draw import (
    _branch_style_maps,
    _property_color,
    _tip_track_colors,
    draw_main,
)
from nwkit.draw_layouts import (
    _graph_has_crossing,
    _undirected_graph_edges,
    _unrooted_graph,
    make_tree_layout,
)
from nwkit.draw_prep import collapse_tree_for_drawing
from nwkit.draw_quality import (
    DrawingArtist,
    _proper_segment_intersection,
    _rectangle_union_area,
    evaluate_drawing,
)
from tests.test_draw import make_draw_args, write_test_png


def _random_binary_tree(tip_count, seed):
    generator = random.Random(seed)
    pool = []
    for index in range(tip_count):
        leaf = Tree()
        leaf.name = "L{}".format(index)
        pool.append(leaf)
    while len(pool) > 1:
        first = pool.pop(generator.randrange(len(pool)))
        second = pool.pop(generator.randrange(len(pool)))
        parent = Tree()
        parent.add_child(first, dist=generator.uniform(0.1, 2.0))
        parent.add_child(second, dist=generator.uniform(0.1, 2.0))
        pool.append(parent)
    return pool[0]


def _layout_branch_crossings(layout):
    crossings = set()
    paths = list(layout.edge_paths.items())
    for first_index, (first_owner, first_path) in enumerate(paths):
        for second_owner, second_path in paths[first_index + 1 :]:
            if first_owner is second_owner:
                continue
            for first_segment in zip(first_path, first_path[1:], strict=False):
                for second_segment in zip(second_path, second_path[1:], strict=False):
                    if _proper_segment_intersection(first_segment, second_segment):
                        crossings.add((id(first_owner), id(second_owner)))
                        break
                if (id(first_owner), id(second_owner)) in crossings:
                    break
    return crossings


@pytest.mark.parametrize("seed", [0, 7, 19])
def test_randomized_complete_circular_tidy_layouts_remain_planar(seed):
    tree = _random_binary_tree(20, 81000 + seed)
    generator = random.Random(82000 + seed)
    layout = make_tree_layout(
        tree,
        layout="circular",
        subtree_packing="tidy",
        angular_span=360.0,
        tip_spacing="label-aware",
        label_size_by_leaf={
            leaf: (generator.uniform(0.1, 1.0), generator.uniform(0.05, 1.5))
            for leaf in tree.leaves()
        },
        terminal_extent_by_leaf={
            leaf: generator.uniform(0.0, 2.0) for leaf in tree.leaves()
        },
    )
    angles = list(layout.label_angles.values())

    assert max(angles) - min(angles) < 360.0
    assert not _layout_branch_crossings(layout)


@pytest.mark.parametrize("subtree_packing", ["standard", "tidy"])
@pytest.mark.parametrize("seed", [0, 11, 19])
def test_randomized_spiral_layouts_remain_planar(subtree_packing, seed):
    tree = _random_binary_tree(20, 83000 + seed)
    layout = make_tree_layout(
        tree,
        layout="spiral",
        subtree_packing=subtree_packing,
        spiral_turns=3.0,
        aspect_ratio=1.7,
    )

    assert not _layout_branch_crossings(layout)


def _deep_caterpillar(depth):
    root = Tree()
    node = root
    for index in range(depth):
        node.add_child(name="L{}".format(index), dist=1.0)
        node = node.add_child(dist=1.0)
    node.name = "last"
    return root


def test_equal_daylight_randomized_layouts_preserve_lengths_without_crossings():
    for seed in (0, 5, 11):
        tree = _random_binary_tree(40, 9200 + seed)
        layout = make_tree_layout(
            tree,
            layout="unrooted",
            unrooted_method="equal-daylight",
        )
        adjacency, _ = _unrooted_graph(tree, use_topology_depth=False)
        edges = _undirected_graph_edges(adjacency)

        assert not _graph_has_crossing(edges, layout.xcoord, layout.ycoord)
        for first, neighbors in adjacency.items():
            for second, expected_length in neighbors:
                observed_length = math.hypot(
                    layout.xcoord[first] - layout.xcoord[second],
                    layout.ycoord[first] - layout.ycoord[second],
                )
                assert observed_length == pytest.approx(expected_length, abs=1e-10)
        assert layout.metadata["daylight_iterations_actual"] <= 5


@pytest.mark.parametrize(
    "layout_name",
    ["rectangular", "cladogram", "fractal", "circular"],
)
def test_deep_caterpillar_layouts_do_not_depend_on_python_recursion(layout_name):
    tree = _deep_caterpillar(1200)

    layout = make_tree_layout(tree, layout=layout_name)

    assert len(layout.xcoord) == 2401
    assert len(layout.leaf_order) == 1201


def test_deep_caterpillar_tidy_packing_does_not_depend_on_python_recursion():
    tree = _deep_caterpillar(1200)

    layout = make_tree_layout(
        tree,
        layout="rectangular",
        subtree_packing="tidy",
    )

    assert len(layout.xcoord) == 2401
    assert len(layout.leaf_order) == 1201


def test_deep_caterpillar_collapse_uses_iterative_copy():
    tree = _deep_caterpillar(1200)

    drawing_tree, collapsed = collapse_tree_for_drawing(tree, 100)

    assert len(list(drawing_tree.leaves())) <= 100
    assert collapsed


def test_draw_rejects_output_report_alias_before_mutation(tmp_nwk, tmp_path):
    infile = tmp_nwk("(A:1,B:1);")
    destination = tmp_path / "same.svg"
    destination.write_text("sentinel", encoding="utf-8")

    with pytest.raises(ValueError, match="Output paths must be distinct"):
        draw_main(
            make_draw_args(
                infile=str(infile),
                outfile=str(destination),
                layout_report=str(destination),
                species_overlap_node_plot="no",
            )
        )

    assert destination.read_text(encoding="utf-8") == "sentinel"


@pytest.mark.parametrize("alias_kind", ["hardlink", "symlink", "case"])
def test_draw_rejects_filesystem_aliases_of_inputs(tmp_nwk, tmp_path, alias_kind):
    source = Path(tmp_nwk("(A:1,B:1);", "Tree.nwk"))
    alias = tmp_path / "alias.svg"
    if alias_kind == "hardlink":
        os.link(source, alias)
    elif alias_kind == "symlink":
        try:
            alias.symlink_to(source)
        except OSError:
            pytest.skip("symlink creation unavailable")
    else:
        alias = source.with_name("tree.nwk")
        if not alias.exists() or not os.path.samefile(source, alias):
            pytest.skip("case-sensitive filesystem")
    with pytest.raises(ValueError, match="must not overwrite"):
        draw_main(
            make_draw_args(
                infile=str(source), outfile=str(alias), species_overlap_node_plot="no"
            )
        )
    assert source.read_text() == "(A:1,B:1);"


def test_draw_rejects_case_aliases_of_future_outputs(monkeypatch, tmp_path):
    monkeypatch.setattr(
        "nwkit.file_paths._filesystem_is_case_insensitive", lambda path: True
    )
    with pytest.raises(ValueError, match="must be distinct"):
        draw_module._validate_draw_paths(
            str(tmp_path / "Figure.svg"), str(tmp_path / "figure.svg"), {}
        )


def test_draw_protects_species_mapping_input(tmp_nwk, tmp_path):
    source = tmp_nwk("(A:1,B:1);")
    mapping = tmp_path / "mapping.tsv"
    mapping.write_text("leaf_name\tspecies\nA\tA\nB\tB\n")
    with pytest.raises(ValueError, match="species-map-tsv"):
        draw_main(
            make_draw_args(
                infile=source, outfile=str(mapping), species_map_tsv=str(mapping)
            )
        )
    assert mapping.read_text().startswith("leaf_name\tspecies")


def test_draw_report_failure_preserves_existing_image_and_report(
    monkeypatch, tmp_nwk, tmp_path
):
    source = tmp_nwk("(A:1,B:1);")
    image, report = tmp_path / "image.svg", tmp_path / "layout.json"
    image.write_text("original image")
    report.write_text("original report")

    def fail_report(path, data):
        Path(path).write_text("partial report")
        raise OSError("report failure")

    monkeypatch.setattr("nwkit.draw_output.write_layout_report", fail_report)
    with pytest.raises(OSError, match="report failure"):
        draw_main(
            make_draw_args(
                infile=source,
                outfile=str(image),
                layout_report=str(report),
                species_overlap_node_plot="no",
            )
        )
    assert image.read_text() == "original image"
    assert report.read_text() == "original report"


def test_draw_rejects_report_aliasing_input_before_mutation(tmp_nwk, tmp_path):
    infile = tmp_nwk("(A:1,B:1);")
    original = Path(infile).read_text(encoding="utf-8")

    with pytest.raises(ValueError, match="must not overwrite"):
        draw_main(
            make_draw_args(
                infile=str(infile),
                outfile=str(tmp_path / "tree.svg"),
                layout_report=str(infile),
                species_overlap_node_plot="no",
            )
        )

    assert Path(infile).read_text(encoding="utf-8") == original


def test_draw_rejects_output_aliasing_tip_image_asset(tmp_nwk, tmp_path):
    infile = tmp_nwk("(A:1,B:1);")
    image_path = tmp_path / "tip.png"
    write_test_png(image_path)
    original = image_path.read_bytes()
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text(
        "leaf_name\tlocal_path\nA\ttip.png\n",
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="must not overwrite"):
        draw_main(
            make_draw_args(
                infile=str(infile),
                outfile=str(image_path),
                tip_image_manifest=str(manifest),
                species_overlap_node_plot="no",
            )
        )

    assert image_path.read_bytes() == original


def test_noop_max_visible_tips_can_be_combined_with_trait(tmp_nwk, tmp_path):
    infile = tmp_nwk("(A:1,B:1);")
    trait = tmp_path / "trait.tsv"
    trait.write_text("leaf_name\tgroup\nA\tx\nB\ty\n", encoding="utf-8")
    outfile = tmp_path / "tree.svg"

    draw_main(
        make_draw_args(
            infile=str(infile),
            outfile=str(outfile),
            max_visible_tips=100,
            trait=str(trait),
            group_by="group",
            species_overlap_node_plot="no",
        )
    )

    assert outfile.is_file()


def test_collapsed_property_summary_distinguishes_missing_mixed_and_mean():
    tree = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=1)
    values = {
        "A": {"state": "X", "score": 10},
        "B": {"score": 20},
        "C": {"state": "Y", "score": 30},
        "D": {},
    }
    for leaf in tree.leaves():
        leaf.add_props(**values[leaf.name])

    default_tree, default_report = collapse_tree_for_drawing(tree, 2)
    mean_tree, mean_report = collapse_tree_for_drawing(
        tree,
        2,
        property_aggregation="mean",
    )

    assert [leaf.props["state"] for leaf in default_tree.leaves()] == [
        "partial",
        "partial",
    ]
    default_leaves = list(default_tree.leaves())
    mean_leaves = list(mean_tree.leaves())
    assert default_leaves[0].props["score"] == "mixed"
    assert mean_leaves[0].props["score"] == pytest.approx(15.0)
    assert mean_leaves[1].props["score"] == "partial"
    assert default_report[0]["property_summary"]["score"]["status"] == "mixed"
    assert mean_report[0]["property_summary"]["score"]["status"] == "mean"


def test_implicit_branch_colors_are_stable_distinct_and_match_legend_mapping():
    tree = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=1)
    values = ["z", "x", "y"]
    nodes = [node for node in tree.traverse() if not node.is_root]
    for index, node in enumerate(nodes):
        node.add_props(regime=values[index % len(values)])

    colors, _ = _branch_style_maps(
        tree,
        base_color="#000000",
        base_width=0.8,
        color_property="regime",
        width_property=None,
        width_range="0.4,2.5",
        property_colors={},
        palette="tab10",
    )
    expected = {
        value: _property_color(
            "regime",
            value,
            {},
            fallback_index=index,
            palette="tab10",
        )
        for index, value in enumerate(sorted(values))
    }

    assert len(set(expected.values())) == 3
    assert all(colors[node] == expected[node.props["regime"]] for node in nodes)


def test_tip_track_legends_cover_constant_missing_and_many_categories():
    constant_tree = Tree("(A:1,B:1,C:1);", parser=1)
    constant_tree["A"].add_props(score=2)
    constant_tree["B"].add_props(score=2)
    _, constant_legend = _tip_track_colors(
        constant_tree,
        ["score"],
        "auto",
        {},
        "tab10",
        "viridis",
    )
    assert [label for label, _ in constant_legend] == ["score: 2", "score: missing"]

    category_tree = Tree(
        "(" + ",".join("L{}:1".format(index) for index in range(13)) + ");",
        parser=1,
    )
    for index, leaf in enumerate(category_tree.leaves()):
        leaf.add_props(group="g{}".format(index))
    _, category_legend = _tip_track_colors(
        category_tree,
        ["group"],
        "categorical",
        {},
        "tab20",
        "viridis",
    )
    assert len(category_legend) == 13


@pytest.mark.parametrize("layout_name", ["slanted", "radial"])
def test_scale_bar_rejects_depth_projection_layouts(
    tmp_nwk,
    tmp_path,
    layout_name,
):
    infile = tmp_nwk("((A:1,B:2):1,C:3);")

    with pytest.raises(ValueError, match="directly measurable"):
        draw_main(
            make_draw_args(
                infile=str(infile),
                outfile=str(tmp_path / "{}.svg".format(layout_name)),
                layout=layout_name,
                tip_label_position="branch-end",
                scale_bar="1",
                species_overlap_node_plot="no",
            )
        )


def test_scale_bar_rejects_value_larger_than_tree_depth(tmp_nwk, tmp_path):
    infile = tmp_nwk("(A:1,B:2);")

    with pytest.raises(ValueError, match="must not exceed"):
        draw_main(
            make_draw_args(
                infile=str(infile),
                outfile=str(tmp_path / "tree.svg"),
                scale_bar="100",
                species_overlap_node_plot="no",
            )
        )


def test_layout_report_discloses_overflow_and_rendering_metadata(
    tmp_nwk,
    tmp_path,
    capsys,
):
    infile = tmp_nwk("({}:1,B:1);".format("LONG_" + ("X" * 500)))
    report_path = tmp_path / "layout.json"

    draw_main(
        make_draw_args(
            infile=str(infile),
            outfile=str(tmp_path / "tree.svg"),
            layout_report=str(report_path),
            figure_width=1.5,
            figure_height=1.5,
            tip_label_position="branch-end",
            species_overlap_node_plot="no",
        )
    )

    report = json.loads(report_path.read_text(encoding="utf-8"))
    assert report["fits_within_figure"] is False
    assert report["maximum_overflow_points"] > 0.0
    assert report["branch_collision_check_complete"] is True
    assert report["nwkit_version"]
    assert report["font_size_points"] == 8.0
    assert report["output_format"] == "svg"
    assert "exceed the fixed figure boundary" in capsys.readouterr().err


def test_new_matplotlib_figures_are_closed_when_rendering_raises(
    tmp_nwk,
    tmp_path,
    monkeypatch,
):
    infile = tmp_nwk("(A:1,B:1);")
    existing = set(plt.get_fignums())

    def fail_quality_check(*args, **kwargs):
        raise RuntimeError("quality failure")

    monkeypatch.setattr("nwkit.draw_render.evaluate_drawing", fail_quality_check)
    with pytest.raises(RuntimeError, match="quality failure"):
        draw_main(
            make_draw_args(
                infile=str(infile),
                outfile=str(tmp_path / "tree.svg"),
                species_overlap_node_plot="no",
            )
        )

    assert set(plt.get_fignums()) == existing


def test_rectangle_union_area_uses_exact_sweep_line_union():
    rectangles = [
        Bbox.from_extents(0, 0, 2, 2),
        Bbox.from_extents(1, 1, 3, 3),
        Bbox.from_extents(10, 10, 11, 11),
    ]

    assert _rectangle_union_area(rectangles) == pytest.approx(8.0)


def test_collision_audit_remains_complete_above_500_artists():
    figure, axes = plt.subplots(figsize=(4.0, 12.0))
    axes.set_xlim(0, 1)
    axes.set_ylim(0, 600)
    artists = [
        DrawingArtist(
            axes.text(0.8, index, "x", fontsize=4),
            kind="tip_label",
            owner=index,
        )
        for index in range(600)
    ]
    line = axes.plot([0.1, 0.1], [0, 600])[0]
    try:
        report = evaluate_drawing(
            figure,
            artists,
            [("tree", line)],
            policy="ignore",
        )
    finally:
        plt.close(figure)

    assert report["branch_collision_check_complete"] is True


@pytest.mark.parametrize("transpose", [False, True])
def test_collision_sweep_preserves_pair_order_and_tolerance(transpose):
    from nwkit.draw_quality import _artist_collisions

    # Equal starts retain input order. The fourth box overlaps the first
    # by exactly the tolerance, so only its two other overlaps count.
    spans = [(0, 2), (1, 4), (1, 5), (1.25, 6), (7, 9)]
    items = [DrawingArtist(object(), "tip_label") for _ in spans]
    bounds = {
        id(item): Bbox.from_extents(0, lo, 3, hi)
        if transpose
        else Bbox.from_extents(lo, 0, hi, 3)
        for item, (lo, hi) in zip(items, spans, strict=True)
    }
    assert _artist_collisions(items, bounds, {}) == [
        ("artist", items[i], items[j])
        for i, j in [(1, 0), (2, 0), (2, 1), (3, 1), (3, 2)]
    ]


def test_collision_audit_reports_crossing_branch_pairs():
    figure, axes = plt.subplots(figsize=(3.0, 3.0))
    first = axes.plot([0.0, 1.0], [0.0, 1.0])[0]
    second = axes.plot([0.0, 1.0], [1.0, 0.0])[0]
    try:
        report = evaluate_drawing(
            figure,
            [],
            [("first", first), ("second", second)],
            policy="ignore",
        )
    finally:
        plt.close(figure)

    assert report["branch_crossing_check_complete"] is True
    assert report["branch_crossing_count"] == 1


@pytest.mark.parametrize("layout_name", ["radial", "circular"])
def test_spatial_root_stub_occupies_an_empty_angular_gap(layout_name):
    tree = Tree("(A:1,B:1,C:1,D:1);", parser=1)
    layout = make_tree_layout(tree, layout=layout_name)
    root_start, root_end = layout.root_path
    stub_angle = math.atan2(
        root_start[1] - root_end[1],
        root_start[0] - root_end[0],
    )
    child_angles = [
        math.atan2(
            layout.ycoord[child] - layout.ycoord[tree],
            layout.xcoord[child] - layout.xcoord[tree],
        )
        for child in tree.get_children()
    ]

    assert all(
        abs(math.sin(stub_angle - child_angle)) > 1e-6 for child_angle in child_angles
    )


def test_crossing_sweep_matches_exhaustive_branch_pairs():
    from itertools import combinations

    from matplotlib.lines import Line2D

    from nwkit.draw_quality import _count_branch_crossings, _line_segments

    rng = random.Random(71)
    owners = [object() for _ in range(18)]
    lines = [
        (
            owner,
            Line2D(
                [rng.uniform(-1e6, 1e6) for _ in range(4)],
                [rng.uniform(-1e6, 1e6) for _ in range(4)],
            ),
        )
        for owner in owners
    ]
    exhaustive = sum(
        any(
            _proper_segment_intersection(a, b)
            for a in _line_segments(line1)
            for b in _line_segments(line2)
        )
        for (_, line1), (_, line2) in combinations(lines, 2)
    )
    assert _count_branch_crossings(lines) == (exhaustive, True)
    assert _count_branch_crossings(lines, segment_limit=53) == (0, False)


def test_collision_iterations_remeasure_only_moved_annotations(monkeypatch):
    from nwkit import draw_quality

    fig, ax = plt.subplots()
    a, b = [
        ax.annotate("same", (0.5, 0.5), xytext=(0, 0), textcoords="offset points")
        for _ in range(2)
    ]
    artists = [
        draw_quality.DrawingArtist(a, "node_label"),
        draw_quality.DrawingArtist(b, "node_label", movable=True),
    ]
    original = draw_quality.measure_figure_renderer
    renders = []

    def measure(figure):
        renders.append(figure)
        return original(figure)

    monkeypatch.setattr(draw_quality, "measure_figure_renderer", measure)
    try:
        report = draw_quality.evaluate_drawing(fig, artists, [])
        assert report["initial_collision_count"] == 1
        assert report["final_collision_count"] == 0
        assert renders == [fig]
        check = draw_quality.evaluate_drawing(fig, artists, [], policy="ignore")
        assert check["annotation_occupied_fraction"] == pytest.approx(
            report["annotation_occupied_fraction"]
        )
        assert check["final_collision_count"] == 0
    finally:
        plt.close(fig)


def test_fitting_reuses_initialized_renderer_after_axes_resize(monkeypatch):
    from nwkit import draw_helpers

    figure, axes = plt.subplots(figsize=(3, 2))
    text = axes.annotate(
        "wide annotation", xy=(1, 0.5), xytext=(1.0, 0), textcoords="offset points"
    )
    calls = []
    measure = draw_helpers.measure_figure_renderer

    def record(fig):
        calls.append(fig)
        return measure(fig)

    monkeypatch.setattr(draw_helpers, "measure_figure_renderer", record)
    try:
        width = axes.get_position().width
        report = draw_helpers._fit_artists_within_figure(figure, axes, [text])
        assert axes.get_position().width < width
        if hasattr(figure, "get_layout_engine") and figure.get_layout_engine() is None:
            assert calls == [figure]
        renderer = measure(figure)
        right = text.get_window_extent(renderer).x1
        assert report["overflow_right_points"] == pytest.approx(
            max(0, (right - figure.bbox.x1) * 72 / figure.dpi + 2)
        )
    finally:
        plt.close(figure)

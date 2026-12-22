"""Round trips and layout checks for sparse circular annotations."""

import json
import math
import xml.etree.ElementTree as ET

import pytest

from nwkit.cli import main
from nwkit.draw_layouts import _sample_arc


def _files(tmp_path, content):
    path = tmp_path / "annot.tsv"
    path.write_text(content, encoding="utf-8-sig")
    tree = tmp_path / "tree.nwk"
    tree.write_text("((A:0.4,B:0.5)AB:0.5,C:1)R;", encoding="utf-8")
    return [
        "draw",
        "-i",
        str(tree),
        "-f",
        "1",
        "--layout",
        "circular",
        "--circular-annotations",
        str(path),
        "--species-overlap-node-plot",
        "no",
        "--ladderize",
        "no",
    ]


def test_circular_selective_labels_and_clades(tmp_path, monkeypatch):
    import nwkit.draw as draw

    artist_data = {}
    original = draw.draw_circular_annotations

    def record(frame, layout, *args):
        artist_data["angles"] = {n.name: a for n, a in layout.label_angles.items()}
        artist_data["lengths"] = {
            n.name: math.dist(*path[-2:]) for n, path in layout.edge_paths.items()
        }
        return original(frame, layout, *args)

    monkeypatch.setattr(draw, "draw_circular_annotations", record)
    args = _files(
        tmp_path,
        "node\tlabel\tradius\tweight\tcolor\tmarker\tplacement\n"
        "A\tGeneA  ID001\t1.15\t3\t#911111\tcircle\ttip\n"
        "B\t\t\t\t\tdiamond\t\n"
        "AB\tGroup (92)\t2.1\t\t#331122\t\tarc\n"
        "R\tAll\t2.5\t\t\t\tcallout\n",
    )
    report = tmp_path / "layout.json"
    out = tmp_path / "image.svg"
    cmd = args + [
        "--layout-report",
        str(report),
        "-o",
        str(out),
        "--font-size",
        "7",
        "--figure-width",
        "6",
    ]
    main(cmd)
    raw = out.read_bytes()
    svg = ET.fromstring(raw)
    assert {t.text for t in svg.findall(".//{*}text")} == {
        "GeneA  ID001",
        "Group (92)",
        "All",
    }
    assert b"#911111" in raw and b"#331122" in raw
    assert json.loads(report.read_text())["artist_counts"]["circular_label"] == 3
    assert artist_data["lengths"] == pytest.approx(dict(A=0.4, B=0.5, C=1, AB=0.5))
    a = artist_data["angles"]
    assert a["B"] - a["A"] == pytest.approx(2 * (a["C"] - a["B"]))
    main(cmd)
    assert out.read_bytes() == raw


@pytest.mark.parametrize(
    ("options", "unit"),
    [
        ([], ""),
        (["--branch-length-unit", "Ma"], "Ma"),
        (["--scale-bar-unit", "substitutions/site"], "substitutions/site"),
        (["--scale-bar-unit", " per site ", "--branch-length-unit", "Ma"], "per site"),
        (["--branch-length-unit", "Ma", "--scale-bar-unit", ""], ""),
    ],
)
def test_scale_bar_unit_and_report(tmp_path, options, unit):
    args = _files(tmp_path, "node\tlabel\tradius\nA\tGene A\t1.2\n")
    out = tmp_path / "scale.svg"
    report = tmp_path / "layout.json"
    main(
        args
        + ["--scale-bar", "0.5", "--layout-report", str(report), "-o", str(out)]
        + options
    )
    texts = [item.text for item in ET.parse(out).findall(".//{*}text")]
    assert sorted(texts) == ["0.5" + (" " + unit if unit else ""), "Gene A"]
    data = json.loads(report.read_text())
    assert data["scale_bar"] == 0.5
    assert data["branch_length_unit"] == unit


def test_circular_marker_key_uses_plotted_symbols_and_respects_legend(tmp_path):
    args = _files(
        tmp_path,
        "node\tmarker\tcolor\tlegend\tmarker_size\n"
        "C\tsquare\t#595959\tOther candidates\t3\n"
        "A\tcircle\tred\tReference\t4\n"
        "B\tsquare\t#595959\tOther candidates\t3\n",
    )
    out, report = tmp_path / "markers.svg", tmp_path / "report.json"
    args += ["-o", str(out), "--layout-report", str(report)]
    main(args)
    svg = ET.parse(out)
    key = svg.find('.//{*}g[@id="legend_1"]')
    assert [t.text for t in key.findall(".//{*}text")] == [
        "Other candidates",
        "Reference",
    ]
    assert json.loads(report.read_text())["artist_counts"]["circular_legend"] == 1
    assert len(svg.findall(".//{*}use")) == 5
    square, circle = key.findall(".//{*}use")
    assert "#595959" in square.get("style") and "#ff0000" in circle.get("style")
    main(args + ["--legend", "no"])
    svg = ET.parse(out)
    assert not svg.findall(".//{*}text")
    assert len(svg.findall(".//{*}use")) == 3
    assert "circular_legend" not in json.loads(report.read_text())["artist_counts"]
    symbols = [e.get("d") for e in svg.findall(".//{*}path[@id]")]
    assert any("M -1.5 1.5" in d and "C " not in d for d in symbols)
    assert any("M 0 2" in d and "C " in d for d in symbols)


@pytest.mark.parametrize(
    ("body", "match"),
    [
        ("node\tlabel\nX\tx", "missing or ambiguous"),
        ("node\tlabel\tlabel\nA\tx\ty", "unique"),
        ("node\tlabel\nB\tx\ty", "Extra fields"),
        ('node\tlabel\nB\t"broken', "Invalid --circular-annotations TSV"),
        ("node\tlabel", "nonempty"),
        ("node\tlabel\nA\ta\nA\tb", "Duplicate circular"),
        ("node\tweight\nB\tnan", "positive and finite"),
        ("node\tcolor\tmarker\nA\tnot-a-color\tcircle", "annotation color"),
        ("node\tlegend\nA\tCandidate", "needs a marker"),
        ("node\tmarker_size\nA\t3", "needs a marker"),
        ("node\tmarker\tmarker_size\nA\tsquare\t0", "positive and finite"),
        ("node\tmarker\tlegend\nA\tdiamond\tX\nB\tsquare\tX", "Conflicting"),
        (
            "node\tmarker\tlegend\tcolor\nA\tcircle\tX\tred\nB\tcircle\tX\tblue",
            "Conflicting",
        ),
        (
            "node\tmarker\tlegend\tmarker_size\nA\tcircle\tX\t3\nB\tcircle\tX\t4",
            "Conflicting",
        ),
        ("node\tlabel\nAB\tgroup", "need a radius"),
        ("node\tradius\tlabel\nA\t.2\tbad", "inside the branch"),
        ("node\tlabel\tplacement\nAB\tgroup\ttip", "Invalid circular placement"),
        ("node\tlabel\tjunk\nB\tother\tna", "known columns"),
    ],
)
def test_circular_annotations_reject_invalid_data_before_install(tmp_path, body, match):
    out = tmp_path / "orig.svg"
    out.write_text("sentinel")
    with pytest.raises(ValueError, match=match):
        main(_files(tmp_path, body + "\n") + ["-o", str(out)])
    assert out.read_text() == "sentinel"


def test_circular_annotations_protect_input_and_reject_wrong_layout(tmp_path):
    args = _files(tmp_path, "node\tlabel\nA\tGene\n")
    with pytest.raises(ValueError, match="overwrite|distinct"):
        main(args + ["-o", str(tmp_path / "annot.tsv"), "--image-format", "svg"])
    with pytest.raises(ValueError, match="layout circular"):
        main(args + ["--layout", "rectangular", "-o", str(tmp_path / "a.svg")])


def test_circular_subdivision_limits_sagitta():
    path = _sample_arc(1.0, 0, 0.05, radial_clearance=1e-6)
    assert len(path) > 2
    for a, b in zip(path, path[1:], strict=False):
        assert math.hypot((a[0] + b[0]) / 2, (a[1] + b[1]) / 2) > 1 - 1e-6


def test_circular_nearby_long_labels_and_genuine_collision(tmp_path):
    args = _files(
        tmp_path,
        "node\tlabel\tradius\nA\tLong gene label one\t1.2\nB\tLong gene label two\t1.2\n",
    )
    report = tmp_path / "layout.json"
    args += [
        "-o",
        str(tmp_path / "image.svg"),
        "--figure-width",
        "7",
        "--angular-center",
        "45",
        "--collision-policy",
        "ignore",
        "--layout-report",
        str(report),
    ]
    main(args + ["--angular-span", "12"])
    assert json.loads(report.read_text())["final_collision_count"] == 0
    main(args + ["--angular-span", "1"])
    assert json.loads(report.read_text())["final_collision_count"] > 0


def test_circular_annotation_stream_preserves_literal_fields():
    from io import StringIO

    from nwkit.draw_circular import _annotation_rows

    text = '\ufeffnode\tlabel\tcolor\n\n0001\t"Gene\tA"\nNA\t0012\tred\n'
    assert list(_annotation_rows(StringIO(text))) == [
        {"node": "0001", "label": "Gene\tA"},
        {"node": "NA", "label": "0012", "color": "red"},
    ]


def test_circular_quality_reuses_transforms_only_within_one_evaluation(
    tmp_path, monkeypatch
):
    from nwkit import draw_quality

    transformed = []
    original = draw_quality._line_segments

    def record(line):
        transformed.append(line)
        return original(line)

    monkeypatch.setattr(draw_quality, "_line_segments", record)
    args = _files(tmp_path, "node\tlabel\tradius\nA\tA\t1.2\nB\tB\t1.1\n")
    for side in ("5", "7"):
        transformed.clear()
        main(args + ["--figure-width", side, "-o", str(tmp_path / "plot.svg")])
        assert len(set(transformed)) == len(transformed) == 4

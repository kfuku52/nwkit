"""Meaningful geometry and real vector-output/rollback checks for N2."""

import copy
import json
from itertools import pairwise
from pathlib import Path

import pytest
from pypdf import PdfReader

from nwkit.cli import main
from nwkit.reconciliation_document import (
    read_document,
    select_document_clade,
    validate_document,
)
from nwkit.reconciliation_render import write_scene
from nwkit.reconciliation_scene import Primitive, Scene, build_scene

ROOT = Path(__file__).resolve().parents[1]
TOY = ROOT / "examples/reconciliation/toy.recphyloxml"


# Event type, species branch and gene daughters.
S, D = "speciation", "duplication"
HISTORY = {
    "s": (S, "R", "d", "c"),
    "d": (D, "AB", "s1", "s2"),
    "s1": (S, "AB", "a", "lostB"),
    "s2": (S, "AB", "lostA", "b"),
    "a": ("leaf", "A"),
    "lostB": ("loss", "B"),
    "lostA": ("loss", "A"),
    "b": ("leaf", "B"),
    "c": ("leaf", "C"),
}


def dated_doc(history=HISTORY, species="((A:2,B:2)AB:3,C:5)R:91;"):
    from ete4 import Tree

    from nwkit.reconciliation_import import empty_document

    def node(nid, children, length=None):
        return dict(id=nid, label=nid, branch_length=length, children=children)

    tree = Tree(species, parser=1)
    nodes = [
        node(n.name, [c.name for c in n.children], n.dist) for n in tree.traverse()
    ]
    upper = dict(id="S", root="R", branch_length_unit="Ma", nodes=nodes)
    lower = dict(id="G", root="s", branch_length_unit="substitutions/site", nodes=[])
    events = []
    for nid, (kind, branch, *children) in history.items():
        gene = node(nid, children)
        if kind == "loss":
            gene.update(label="", annotations={"observed": False})
        lower["nodes"].append(gene)
        events.append(dict(id=f"e-{nid}", type=kind, lower_node=nid, upper_node=branch))
    record = empty_document()
    record["trees"] = [upper, lower]
    record["reconciliations"] = [
        dict(
            id="h",
            upper_tree="S",
            lower_tree="G",
            history_kind="sample",
            events=events,
            selection={},
            model={},
        )
    ]
    return validate_document(record)


@pytest.fixture
def dated():
    return dated_doc()


def reject(doc, match="upper_scale", scale=80, **kwargs):
    with pytest.raises(ValueError, match=match):
        build_scene(doc, upper_scale=scale, **kwargs)


def geometry(doc, scale=80, **kwargs):
    scene = build_scene(doc, upper_scale=scale, **kwargs)
    (rec,) = doc.record["reconciliations"]
    upper, lower = doc.trees[rec["upper_tree"]], doc.trees[rec["lower_tree"]]
    assert {p.kind for p in scene.primitives} == {"upper", "line", "event"}
    species = {p.owner[1]: p for p in scene.primitives if p.kind == "upper"}
    root = species[upper.root].points
    assert root[0] == root[-1]
    for child, parent in upper.parents.items():
        path = species[child].points
        assert path[0] == species[parent].points[-1]
        assert path[-1][0] - path[0][0] == upper.nodes[child]["branch_length"] * scale
    markers = {p.owner[1]: p for p in scene.primitives if p.kind == "event"}
    points = {}
    for e in rec["events"]:
        key = rec["id"], e["id"]
        nid = e["lower_node"]
        marker = markers[nid]
        assert marker.id == f"event:{key[0]}:{key[1]}" and marker.text == e["type"]
        assert marker.owner == (rec["id"], nid) and marker.tree == lower.id
        points[nid] = scene.event_points[key]
        assert marker.points == [points[nid]]
    assert len(set(points.values())) == len(scene.event_points) == len(lower.nodes)
    lines = {p.owner[1]: p.points for p in scene.primitives if p.kind == "line"}
    assert lines.keys() == lower.parents.keys()
    for child, parent in lower.parents.items():
        path = lines[child]
        assert (path[0], path[-1]) == (points[parent], points[child])
        for (x, y), (xx, yy) in pairwise(path):
            assert x <= xx and (y == yy or x == xx == points[parent][0])
    return scene, species, points, lines


def test_time_scaled_species_tree(dated, tmp_path):
    original = copy.deepcopy(dated.record)
    view = {"leaf_order": {"S": list("CBA")}}
    scene, species, points, _ = geometry(dated, view=view, width=360)
    assert sorted("ABC", key=lambda n: species[n].points[-1][1]) == list("CBA")
    root = species["R"].points[-1][0]
    assert {species[n].points[-1][0] for n in "ABC"} == {root + 400}
    assert scene.width > root + 400
    ab = species["AB"].points[-1][0]
    assert points["s"][0] == root < points["d"][0] < ab - 6
    assert {points["s1"][0], points["s2"][0]} == {ab - 6, ab}
    for n in "AB":
        loss, leaf = points[f"lost{n}"], points[n.lower()]
        assert loss[0] == ab + 80 and leaf[0] == ab + 160 and loss[1] != leaf[1]
    assert "Ma" in scene.caption and "schematic" in scene.caption
    assert any("do not imply gene dates" in n for n in scene.notices)
    assert not any("not used as layout time" in n for n in scene.notices)
    output = tmp_path / "dated.svg"
    write_scene(scene, output)
    assert "event:h:e-lostB" in output.read_text()
    assert dated.record == original


def test_stem_and_default_layout(dated):
    default = build_scene(dated)
    scaled = build_scene(dated, upper_scale=80)
    tree = dated.trees["S"]
    tree.nodes["R"]["branch_length"] = None
    for nid in tree.parents:
        tree.nodes[nid]["branch_length"] /= 1024
    short = build_scene(dated, upper_scale=80 * 1024)
    assert short.primitives == scaled.primitives
    assert short.event_points == scaled.event_points
    assert build_scene(dated, upper_scale=None) == default
    assert default.caption.startswith("Topology layout")
    assert default.event_points["h", "e-s"][0] == pytest.approx(30 + 560 / 3)


def test_short_internal_branch():
    doc = dated_doc(species="((A:2,B:2)AB:0.125,C:2.125)R;")
    reject(doc, scale=96)
    _, species, p, _ = geometry(doc, 132)
    split = p["s"][0] + 16.5
    assert species["AB"].points[-1][0] == split
    tracks = sorted(p[n][0] for n in ("d", "s1", "s2"))
    assert tracks == [split - 11, split - 5.5, split]


@pytest.mark.parametrize("duration,scale", [(0.03125, 384), (0.1, 120), (0.125, 96)])
def test_loss_cross_clears_vertical_fork(duration, scale):
    doc = dated_doc(species=f"((A:{duration},B:{duration})AB:3,C:{3 + duration})R;")
    reject(doc)
    scene, _, p, lines = geometry(doc, scale)
    x, y = p["lostB"]
    assert lines["b"][0][1] < y < lines["b"][-2][1]
    widths = {m.id: m.width for m in scene.primitives}
    clearance = 4 + (widths["event:h:e-lostB"] + widths["line:h:e-s2:e-b"]) / 2
    assert clearance < x - lines["b"][-2][0] == p["s1"][0] - p["d"][0] == 6


def ab_copies(count):
    history = {}
    for i in range(count):
        history[f"s{i}"] = (S, "AB", f"a{i}", f"b{i}")
        history[f"a{i}"] = ("leaf", "A")
        history[f"b{i}"] = ("leaf", "B")
    return history


C_COPIES = dict(
    c=(D, "C", "cc", "z"),
    cc=(D, "C", "c1", "c2"),
    c1=("leaf", "C"),
    c2=("leaf", "C"),
    z=("loss", "C"),
)


@pytest.mark.parametrize(
    "count,scale,step",
    [(10, 28.5, 4.5), (14, 40.5, 4.5)]
    + [(n, scale, 6) for n in (10, 14) for scale in (80, 500, 2000)],
)
def test_crowded_junction(count, scale, step):
    h = ab_copies(count)
    h["s"] = (S, "R", f"d{count - 1}", "c")
    for i in range(1, count):
        left = f"d{i - 1}" if i > 1 else "s0"
        h[f"d{i}"] = (D, "AB", left, f"s{i}")
    doc = dated_doc(dict(h, c=HISTORY["c"]))
    reject(doc, scale=25)
    _, species, p, _ = geometry(doc, scale)
    forks = sorted(p[f"s{i}"][0] for i in range(count))
    end = p["s"][0] + 3 * scale
    assert end - species["AB"].width / 2 < forks[0] < forks[-1] == end
    assert all(b - a == step for a, b in pairwise(forks))

    _, mixed, p, _ = geometry(dated_doc(dict(h, c=("loss", "C"))), scale)
    assert mixed == species and p["c"][0] == 30 + 2.5 * scale

    doc = dated_doc(h | C_COPIES)
    geometry(doc, scale)
    doc.trees["G"].nodes["z"]["label"] = "z"
    _, _, p, lines = geometry(doc, scale)
    assert p["z"][0] - lines["c2"][0][0] == 6


def test_loss_near_short_turn():
    h = dict(
        C_COPIES,
        s=(S, "R", "a", "d"),
        a=HISTORY["a"],
        d=(D, "C", "c", "r"),
        r=(D, "C", "r1", "r2"),
        r1=("leaf", "C"),
        r2=("leaf", "C"),
    )
    doc = dated_doc(h, "(A:1,C:1)R;")
    reject(doc, "loss marker", 30)
    doc.trees["G"].nodes["z"]["label"] = "z"
    _, _, p, lines = geometry(doc, 30)
    x, y = p["z"]
    assert 0 < x - lines["c2"][0][0] < 5.2 < x - lines["z"][0][0]
    assert y - lines["c2"][-1][1] == 18


def test_short_fixed_endpoints():
    h = {n: HISTORY[n] for n in "abc"}
    h.update(s=(S, "R", "ab", "d"), ab=(S, "AB", "a", "b"), d=(D, "C", "c", "z"))
    h["z"] = ("loss", "C")
    doc = dated_doc(h, "((A:0.0625,B:0.0625)AB:2,C:2.0625)R;")
    reject(doc, "gene tracks", 64)
    _, _, p, _ = geometry(doc)
    assert p["a"][0] == p["b"][0] == p["ab"][0] + 5
    assert p["z"][0] - p["d"][0] == 6


SHORT_AB = "(((A:1.95,B:1.95)AB:0.05,C:2)ABC:3,D:5)R;"


def test_gene_root_at_short_split():
    h = {n: HISTORY[n] for n in ("a", "b", "lostB")}
    h.update(s=(S, "AB", "a", "d"), d=(D, "B", "b", "lostB"))
    _, species, p, lines = geometry(dated_doc(h, SHORT_AB))
    assert p["s"] == species["AB"].points[-1]
    assert min(x for path in lines.values() for x, _ in path) == 274

    h.update(ab=h["s"], s=(S, "ABC", "ab", "c"), c=HISTORY["c"])
    reject(dated_doc(h, SHORT_AB), "gene tracks at AB")


def test_empty_edge_does_not_limit_pitch():
    h = dict(s=(S, "R", "lostABC", "d"), lostABC=("loss", "ABC"), d=("leaf", "D"))
    doc = dated_doc(h, SHORT_AB)
    _, species, p, _ = geometry(doc)
    assert sorted(x for x, _ in p.values()) == [30, 150, 430]
    ab = species["AB"].points
    assert ab[-1][0] - ab[0][0] == 4
    reject(dated_doc(h, "(((A:2,B:2)AB:1e-20,C:2)ABC:3,D:5)R;"), "resolve")


def test_scaled_layout_ignores_wrapping():
    h = ab_copies(4)
    h.update(
        s=HISTORY["s"],
        c=HISTORY["c"],
        d=(D, "AB", "d1", "d2"),
        d1=(D, "AB", "s0", "s1"),
        d2=(D, "AB", "s2", "s3"),
    )
    h["a3"] = ("loss", "A")
    doc = dated_doc(h)
    loss = doc.trees["G"].nodes["a3"]
    species = doc.trees["S"].nodes
    loss["label"] = "lostA"
    species["AB"]["label"] = " ".join(["abcdefghijkl"] * 5)
    scene, _, p, _ = geometry(doc, 44)
    assert p["a3"][0] == 206
    assert any(p.text == "lostA" for p in build_scene(doc).primitives)
    species["AB"]["label"] = ""
    species["A"]["label"] = "A long name " * 20
    loss["label"] *= 20
    assert build_scene(doc, upper_scale=44, font_size=20) == scene


def test_returning_species_corridors(tmp_path):
    h = dict(
        s=(S, "R", "sab", "d"),
        sab=(S, "ABC", "a", "sbc"),
        sbc=(S, "BC", "b", "lostC"),
        a=HISTORY["a"],
        b=HISTORY["b"],
        lostC=("loss", "C"),
        d=(D, "D", "d1", "d2"),
        d1=("leaf", "D"),
        d2=("leaf", "D"),
    )
    doc = dated_doc(h, "((A:3,(B:2,C:2)BC:1)ABC:1,D:4)R;")
    for scale in (4, 12):
        reject(doc, "upper_scale.*corridor", scale)
    scene, species, p, _ = geometry(doc, 24)
    abc, c = species["ABC"], species["C"]
    x, y = p["lostC"]
    assert abc.points[1][1] < y == c.points[-1][1] < abc.points[0][1]
    assert c.points[0][0] - abc.points[0][0] > (abc.width + c.width) / 2
    assert c.points[0][0] < x < c.points[-1][0]
    write_scene(scene, tmp_path / "corridors.svg")


@pytest.mark.parametrize("view", [None, {"leaf_order": {"S": list("CBA")}}])
def test_terminal_cap_after_internal_loss(view):
    h = dict(
        s=(S, "R", "lostAB", "d"),
        lostAB=("loss", "AB"),
        d=(D, "C", "c1", "c2"),
        c1=("leaf", "C"),
        c2=("leaf", "C"),
    )
    doc = dated_doc(h, "((A:1,B:1)AB:2,C:3)R;")
    for scale in (6, 7.5):
        reject(doc, "Increase upper_scale.*corridor", scale, view=view)
    _, species, _, _ = geometry(doc, 60, view=view)
    ab = species["AB"]
    x, y = species["B"].points[-1]
    low, high = sorted((ab.points[0][1], ab.points[1][1]))
    assert low < y < high and x > ab.points[0][0] + (ab.width + 1.8) / 2


def test_skipped_and_expanded_splits():
    species = "(((A1:1,A2:1)A:1,B:2)AB:3,C:5)R;"
    h = dict(
        HISTORY,
        a=("leaf", "A1"),
        d=(D, "AB", "d2", "s2"),
        d2=(D, "AB", "s1", "lostAB"),
        lostAB=("loss", "AB"),
    )
    reject(dated_doc(h, species), "immediate")
    h.update(
        s1=(S, "AB", "sa", "lostB"),
        sa=(S, "A", "a", "lostA2"),
        lostA2=("loss", "A2"),
    )
    doc = dated_doc(h, species)
    doc.trees["G"].nodes["lostA"]["label"] = "lostA"
    _, _, p, lines = geometry(doc)
    x, y = p["lostA"]
    assert lines["sa"][-2][0] < x < p["sa"][0]
    assert abs(p["sa"][1] - y) >= 12
    dx, dy = p["d2"]
    lx, ly = p["lostAB"]
    assert dx < lx < p["s1"][0] and abs(ly - dy) > 4 + 3 + 1.2


def test_named_losses_on_short_branches(tmp_path):
    def clade(name, length, children=""):
        return f'<clade branch_length="{length}"><name>{name}</name>{children}</clade>'

    def gene(kind, branch, children=""):
        label = f"<name>lost{branch}</name>" if kind == "loss" else ""
        leaf = f' geneName="{branch.lower()}"' if kind == "leaf" else ""
        event = f'<{kind} speciesLocation="{branch}"{leaf}/>'
        return f"<clade>{label}<eventsRec>{event}</eventsRec>{children}</clade>"

    ab = clade("AB", 0.75, clade("A", 0.75) + clade("B", 0.75))
    upper = clade("R", 91, clade("ABC", 1, ab + clade("C", 1.5)) + clade("D", 2.5))
    c = gene(D, "C", gene("loss", "C") + gene("leaf", "C"))
    abc = gene(S, "ABC", gene("loss", "AB") + c)
    lower = gene(S, "R", abc + gene("leaf", "D"))
    path = tmp_path / "short.recphyloxml"
    path.write_text(f"""<recPhylo>
      <spTree><phylogeny rooted="true" branch_length_unit="Ma">{upper}</phylogeny></spTree>
      <recGeneTree><phylogeny rooted="true">{lower}</phylogeny></recGeneTree>
    </recPhylo>""")
    doc = read_document(path)
    ids = {n["label"]: n["id"] for n in doc.trees["upper"].nodes.values()}
    order = [ids[n] for n in "DCBA"]
    view = {"leaf_order": {"upper": order}}
    reject(doc, scale=12, view=view)
    scene, paths, _, _ = geometry(doc, 16, view=view)
    tips = {n: paths[nid].points[-1] for n, nid in ids.items()}
    assert sorted("ABCD", key=lambda n: tips[n][1]) == list("DCBA")
    assert tips["ABC"][0] == 46 and tips["C"][0] == 70
    losses = [p for p in scene.primitives if p.text == "loss"]
    assert len(losses) == 2 and all(p.marker == "x" for p in losses)
    named = {doc.trees[p.tree].nodes[p.owner[1]]["label"]: p for p in losses}
    for branch in ("AB", "C"):
        assert 46 < named[f"lost{branch}"].points[0][0] < tips[branch][0]
    assert set(named) <= {p.text for p in build_scene(doc, view=view).primitives}


def test_unsupported_splits():
    h = {n: HISTORY[n] for n in ("s", "b", "c")}
    h.update(d=(D, "AB", "lost", "b"), lost=("loss", "AB"))
    doc = dated_doc(h)
    reject(doc, "duplication")
    assert len(build_scene(doc).event_points) == 5
    h = dict(s=(S, "R", "a", "b"), a=HISTORY["a"], b=HISTORY["b"])
    reject(dated_doc(h), "distinct")
    h = {n: HISTORY[n] for n in ("a", "lostB", "c")}
    h["s"] = (S, "R", "a", "lostB", "c")
    reject(dated_doc(h, "(A:1,B:1,C:1)R;"), "binary", 36)


def test_marginalized_sides():
    h = {n: HISTORY[n] for n in ("s", "d", "c")}
    for i in (1, 2):
        h[f"s{i}"] = (S, "AB", f"a{i}")
        h[f"a{i}"] = ("leaf", "A")
    doc = dated_doc(h, "((A:1,B:1)AB:3,C:4)R;")
    rec = doc.record["reconciliations"][0]
    rec.update(
        history_kind="representative",
        selection=dict(
            method="viterbi_derivation",
            measurement="partially_marginalized_ordered_derivation_v1",
        ),
        model=dict(id="undated_DL", conditions=dict(duplication=0.1)),
    )
    for event in rec["events"]:
        if event["lower_node"] in {"s1", "s2"}:
            event["annotations"] = dict(observed_arity=1, marginalized_species="B")
    doc = validate_document(doc.record)
    reject(doc, "marginalized", 4)
    assert sum(p.marker == "D" for p in build_scene(doc).primitives) == 2


@pytest.mark.parametrize("case", ["branching-loss", "loss-leaf", "leaf-leaf"])
def test_terminal_events(dated, case):
    events = dated.record["reconciliations"][0]["events"]
    if case == "branching-loss":
        events[1]["type"] = "loss"
    else:
        events.insert(-1, dict(events[-1], id="before-c", type=case.split("-")[0]))
    reject(validate_document(dated.record), "terminal|one event")


@pytest.mark.parametrize(
    "scale", [0, -1, True, "2", float("nan"), float("inf"), 1e-12, 2.5e307, 1e308]
)
def test_invalid_upper_scale(dated, scale):
    reject(dated, scale=scale)
    assert build_scene(dated, upper_scale=80) == build_scene(
        dated_doc(), upper_scale=80
    )


@pytest.mark.parametrize("unit", [" ", "unspecified", "unknown", "substitutions/site"])
def test_missing_time_unit(dated, unit):
    dated.trees["S"].record["branch_length_unit"] = unit
    reject(dated, "time unit")


@pytest.mark.parametrize("length", [None, 0, -1, float("nan"), float("inf"), True, "2"])
def test_invalid_duration(dated, length):
    dated.trees["S"].nodes["A"]["branch_length"] = length
    reject(dated, "branch length")


@pytest.mark.parametrize(
    "branch,match",
    [(None, "explicit placement"), ("C", "without a recorded transfer"), ("R", "stem")],
)
def test_unroutable_event(dated, branch, match):
    dated.record["reconciliations"][0]["events"][1]["upper_node"] = branch
    reject(dated, match)


@pytest.mark.parametrize("order", ["ACB", "BCA"])
def test_interleaved_order(dated, order):
    view = {"leaf_order": {"S": list(order)}}
    reject(dated, "leaf order", view=view)
    scene = build_scene(dated, view=view)
    y = {p.owner[1]: p.points[-1][1] for p in scene.primitives if p.kind == "upper"}
    assert sorted("ABC", key=y.get) == list(order)


@pytest.mark.parametrize("layout", ["standalone", "paired", "observed_embedded"])
def test_unsupported_layout(dated, layout):
    reject(dated, view={"layout": layout})


def test_unsupported_dated_inputs(dated):
    selected = select_document_clade(dated, "G/d")
    reject(selected, "upper_scale.*clade")
    assert len(build_scene(selected).event_points) == 7
    reject(
        dated,
        "upper_scale.*clade",
        view={"collapsed_clades": [{"tree": "G", "node": "d"}]},
    )
    reject(dated, "leaf order", view={"leaf_order": {"S": ["A", "C"]}})
    reject(read_document(TOY), "transfer")
    dated.trees["S"].nodes["C"]["branch_length"] = 4
    reject(dated, "ultrametric")
    dated.trees["S"].nodes["C"]["branch_length"] = 5
    recs = dated.record["reconciliations"]
    recs.append(dict(recs[0], id="second"))
    reject(dated, "single")


def test_every_recorded_event_and_transfer_endpoint_is_in_scene():
    doc = read_document(TOY)
    scene = build_scene(doc)
    rec = doc.record["reconciliations"][0]
    assert set(scene.event_points) == {(rec["id"], e["id"]) for e in rec["events"]}
    donor = next(e for e in rec["events"] if e["type"] == "transfer_out")
    receiver = next(e for e in rec["events"] if e["type"] == "transfer_in")
    arrow = next(p for p in scene.primitives if p.kind == "transfer")
    continuation = next(
        p
        for p in scene.primitives
        if p.kind == "line"
        and p.points[0] == scene.event_points[rec["id"], receiver["id"]]
    )
    assert arrow.points[0] == scene.event_points[rec["id"], donor["id"]]
    assert arrow.points[-1] == continuation.points[0]
    assert arrow.points[-1] == scene.event_points[rec["id"], receiver["id"]]
    assert continuation.points[0][0] < continuation.points[-1][0]
    assert "do not represent times" in scene.caption


def test_multiple_lower_trees_have_separate_lanes():
    doc = read_document(TOY)
    record = copy.deepcopy(doc.record)
    tree = copy.deepcopy(record["trees"][1])
    tree["id"] = "lower:second"
    rec = copy.deepcopy(record["reconciliations"][0])
    rec.update(id="second", lower_tree=tree["id"])
    record["trees"].append(tree)
    record["reconciliations"].append(rec)
    scene = build_scene(validate_document(record))
    eid = rec["events"][0]["id"]
    assert (
        scene.event_points["history:0", eid][1] != scene.event_points["second", eid][1]
    )


def test_child_order_does_not_change_scene():
    doc = read_document(TOY)
    record = copy.deepcopy(doc.record)
    for tree in record["trees"]:
        tree["nodes"].reverse()
        for node in tree["nodes"]:
            node["children"].reverse()
    assert (
        build_scene(validate_document(record)).event_points
        == build_scene(doc).event_points
    )


@pytest.mark.parametrize("extension", ["pdf", "svg"])
def test_cli_real_vector_outputs_and_normalized_document(
    tmp_path, extension, monkeypatch
):
    import nwkit.reconcile

    def forbidden(*args, **kwargs):
        raise AssertionError("Drawing must not infer reconciliation")

    monkeypatch.setattr(nwkit.reconcile, "build_reconciliation_table", forbidden)
    output, normalized = tmp_path / f"figure.{extension}", tmp_path / "document.json"
    main(
        [
            "draw",
            "--document",
            str(TOY),
            "--outfile",
            str(output),
            "--document-out",
            str(normalized),
        ]
    )
    assert read_document(normalized).record == read_document(TOY).record
    if extension == "svg":
        text = output.read_text()
        assert (
            "event:history:0:" in text
            and "gA1" in text
            and "transfer:history:0:" in text
        )
        assert "<image" not in text
    else:
        pdf = PdfReader(output)
        assert "gA1" in "".join(page.extract_text() for page in pdf.pages)
        fonts = pdf.pages[0]["/Resources"]["/Font"].values()
        assert any(
            "/FontFile2"
            in f.get_object()["/DescendantFonts"][0].get_object()["/FontDescriptor"]
            for f in fonts
            if "/DescendantFonts" in f.get_object()
        )


def test_tiled_pdf_repeats_caption_and_marks_cross_page_transfer(tmp_path):
    scene = Scene(
        720,
        1000,
        [
            Primitive(
                "transfer", "transfer:test", [(100, 100), (400, 900)], color="#9c4caa"
            )
        ],
    )
    path = tmp_path / "tiled.pdf"
    write_scene(scene, path, image_format="pdf", pdf_pages="tiled")
    pages = PdfReader(path).pages
    assert len(pages) == 3
    assert all(
        "event positions do not represent times" in p.extract_text() for p in pages
    )
    assert any("Transfer continues: p" in p.extract_text() for p in pages)


@pytest.mark.parametrize(
    "points,crossings",
    [([(100, 100), (400, 900)], 1), ([(100, 400), (650, 400)], 2)],
)
def test_page_labels_follow_actual_rendered_curve_and_branch(points, crossings):
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.path import Path as ArtistPath

    from nwkit.reconciliation_render import _figure

    primitives = [
        Primitive("transfer", "curved", points),
        Primitive("line", "bent", [(60, 50), (60, 600), (450, 600)]),
    ]
    scene = Scene(720, 1000, primitives)
    edge = 455
    figure = _figure(scene, primitives, "QA", 8, 842, 595, 0, edge, 0, 3, edge, False)
    try:
        figure.canvas.draw()
        ax = figure.axes[0]
        curve = ax.patches[0].get_path()
        samples = np.concatenate(
            [
                segment(np.linspace(0, 1, 20001))
                for segment, code in curve.iter_bezier()
                if code == ArtistPath.CURVE3
            ]
        )
        boundary_x = samples[np.abs(samples[:, 1] - edge) < 0.1, 0]
        labels = [t for t in ax.texts if t.get_text() == "Transfer continues: p2"]
        assert len(labels) == crossings
        for label in labels:
            assert np.min(np.abs(boundary_x - label.get_position()[0])) < 2
        branch = next(t for t in ax.texts if t.get_text() == "Branch continues: p2")
        assert branch.get_position()[0] == 60
    finally:
        plt.close(figure)


def test_clade_selection_retains_upper_context_and_marks_display_only():
    doc = read_document(TOY)
    tree = doc.trees["lower:0"]
    nid = next(nid for nid, n in tree.nodes.items() if n["label"] == "dup")
    selected = select_document_clade(doc, f"lower:0/{nid}")
    assert selected.trees["upper"].record == doc.trees["upper"].record
    assert selected.trees["lower:0"].record == doc.trees["lower:0"].record
    assert (
        selected.record["provenance"]["display_selection"]["inference_recomputed"]
        is False
    )
    expected = [
        e
        for e in selected.record["reconciliations"][0]["events"]
        if tree.ancestral(nid, e["lower_node"])
    ]
    assert len(build_scene(selected).event_points) == len(expected)


def test_transferred_clade_selection_retains_incoming_context():
    doc = read_document(TOY)
    tree = doc.trees["lower:0"]
    nid = next(nid for nid, node in tree.nodes.items() if node["label"] == "gA3")
    selected = select_document_clade(doc, f"lower:0/{nid}")
    assert selected.record["trees"] == doc.record["trees"]
    scene = build_scene(selected)
    assert len(scene.event_points) == 2
    assert len([p for p in scene.primitives if p.kind == "transfer"]) == 1


def test_input_aliases_and_unsupported_options_leave_files_intact(tmp_path):
    source = tmp_path / "source.json"
    source.write_text((ROOT / "examples/reconciliation/toy.json").read_text())
    before = source.read_bytes()
    with pytest.raises(ValueError, match="overwrite input"):
        main(["draw", "--document", str(source), "--outfile", str(source)])
    assert source.read_bytes() == before
    with pytest.raises(ValueError, match="layout.*not supported"):
        main(
            [
                "draw",
                "--document",
                str(source),
                "--layout",
                "radial",
                "--outfile",
                str(tmp_path / "f.svg"),
            ]
        )
    with pytest.raises(ValueError, match="require --document"):
        main(["draw", "--pdf-pages", "tiled"])


def test_failed_related_output_preserves_previous_bundle(tmp_path, monkeypatch):
    import nwkit.output_transaction as transaction

    figure, document = tmp_path / "old.svg", tmp_path / "old.json"
    figure.write_text("previous figure")
    document.write_text("previous document")
    original = transaction._StagedOutputs.write_text

    def fail(self, target, writer):
        if target == str(document):
            raise OSError("injected document write failure")
        return original(self, target, writer)

    monkeypatch.setattr(transaction._StagedOutputs, "write_text", fail)
    with pytest.raises(OSError, match="injected"):
        main(
            [
                "draw",
                "--document",
                str(TOY),
                "--outfile",
                str(figure),
                "--document-out",
                str(document),
            ]
        )
    assert figure.read_text() == "previous figure"
    assert document.read_text() == "previous document"


def test_audit_lists_document_and_does_not_consume_stdin(tmp_path, monkeypatch):
    import sys

    class ForbiddenInput:
        def read(self, *args):
            raise AssertionError("Must not consume implicit STDIN")

    monkeypatch.setattr(sys, "stdin", ForbiddenInput())
    audit = tmp_path / "audit.json"
    main(
        [
            "draw",
            "--document",
            str(TOY),
            "--outfile",
            str(tmp_path / "audit.svg"),
            "--audit",
            str(audit),
        ]
    )
    inputs = json.loads(audit.read_text(encoding="utf-8"))["inputs"]
    assert any(
        row["argument"] == "document" and Path(row["path"]) == TOY.resolve()
        for row in inputs
    )


def test_expectations_and_missing_placements_are_explicit():
    record = copy.deepcopy(read_document(TOY).record)
    record["reconciliations"][0]["history_kind"] = "expectation"
    with pytest.raises(ValueError, match="Expectation"):
        build_scene(validate_document(record))
    record["reconciliations"][0]["history_kind"] = "unspecified"
    record["reconciliations"][0]["events"][0]["upper_node"] = None
    with pytest.raises(ValueError, match="explicit placement"):
        build_scene(validate_document(record))


def test_long_labels_have_distinct_copy_lanes():
    record = copy.deepcopy(read_document(TOY).record)
    lower = record["trees"][1]
    for n in lower["nodes"]:
        if not n["children"] and n["label"].startswith("gA"):
            n["label"] += "_" + "long_identifier_" * 5
    scene = build_scene(validate_document(record))
    labels = [
        p for p in scene.primitives if p.kind == "text" and p.text.startswith("gA")
    ]
    ys = sorted(p.points[0][1] for p in labels)
    assert min(b - a for a, b in zip(ys, ys[1:], strict=False)) >= 48


def test_thousand_species_and_genes_geometry_is_finite_and_complete():
    import math

    from nwkit.reconciliation_import import RawNode, empty_document, flatten_tree

    pairs = [(RawNode(f"S{i:04d}"), RawNode(f"g{i:04d}")) for i in range(1000)]
    correspondence = {lower: upper for upper, lower in pairs}
    while len(pairs) > 1:
        level = []
        for i in range(0, len(pairs), 2):
            if i + 1 == len(pairs):
                level.append(pairs[i])
            else:
                upper = RawNode(children=[pairs[i][0], pairs[i + 1][0]])
                lower = RawNode(children=[pairs[i][1], pairs[i + 1][1]])
                correspondence[lower] = upper
                level.append((upper, lower))
        pairs = level
    upper, uids = flatten_tree(pairs[0][0], "S", "upper")
    lower, gids = flatten_tree(pairs[0][1], "G", "lower")
    record = empty_document("Synthetic 1000-tip geometry fixture")
    record["trees"] = [upper, lower]
    record["reconciliations"] = [
        {
            "id": "history",
            "lower_tree": "G",
            "upper_tree": "S",
            "history_kind": "unspecified",
            "selection": {},
            "model": {"source": "synthetic"},
            "events": [
                {
                    "id": nid,
                    "type": "speciation" if node.children else "leaf",
                    "lower_node": nid,
                    "upper_node": uids[correspondence[node]],
                }
                for node, nid in gids.items()
            ],
        }
    ]
    scene = build_scene(validate_document(record))
    assert len(scene.event_points) == 1999
    assert all(
        math.isfinite(value)
        for p in scene.primitives
        for xy in p.points
        for value in xy
    )


def test_saved_tsv_keeps_loss_counts_as_summaries(tmp_path):
    gene, species, events = (
        tmp_path / "gene.nwk",
        tmp_path / "species.nwk",
        tmp_path / "events.tsv",
    )
    gene.write_text("((A_1:1,B_1:1):1,A_2:1);")
    species.write_text("(A:1,B:1);")
    mapping = tmp_path / "mapping.tsv"
    mapping.write_text("leaf_name\tspecies_label\nA_1\tA\nB_1\tB\nA_2\tA\n")
    main(
        [
            "reconcile",
            "--infile",
            str(gene),
            "--species-tree",
            str(species),
            "--species-map-tsv",
            str(mapping),
            "--outfile",
            str(events),
        ]
    )
    normalized = tmp_path / "saved.json"
    main(
        [
            "draw",
            "--infile",
            str(gene),
            "--species-tree",
            str(species),
            "--reconciliation",
            str(events),
            "--view",
            "embedded",
            "--outfile",
            str(tmp_path / "saved.svg"),
            "--document-out",
            str(normalized),
        ]
    )
    rec = read_document(normalized).record["reconciliations"][0]
    assert rec["summary"]["implied_losses"]
    assert all(e["type"] != "loss" for e in rec["events"])

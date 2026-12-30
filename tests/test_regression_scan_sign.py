"""Independent signed-path, exhaustive copy-subset and inclusive-rank checks."""

import itertools
import json
import math

import numpy as np
import pandas as pd
import pytest
from ete4 import Tree
from numpy.testing import assert_array_equal

from nwkit import regression_scan_sign as sign_model
from nwkit.cli import main
from nwkit.regression_scan_copies import _best_prefix
from nwkit.regression_scan_null import calibrate
from tests.test_regression_scan_cli import (
    _inject_output_failure,
    bundle,
    digest,
    options,
)
from tests.test_regression_scan_paths import (
    NESTED,
    VALUES,
    clade,
    full_table,
    nested_paths,
    reject_scan,
    sign_scan,
)
from tests.test_regression_scan_reconciled import (
    SPECIES,
    _assert_same,
    labels,
    scan,
)

PANEL = (
    f"((({NESTED}:1,((A4:1,B4:1):1,(A5:1,B5:1):1):1):1,"
    "(C1:1,(D1:1,D2:1):1):1):1,(E1:1,F1:1):1);"
)
TRAITS = VALUES | dict(A4=10, B4=0, A5=9, B5=1, C1=1, D1=7, D2=-3, E1=2, F1=0)


def _support(anchors, sign, adaptive):
    # Exhaust every subset of qualifying anchor maxima.
    best = [max(sign * v for v in paths) for paths in anchors]
    positive = [v for v in best if v > 0]
    if not adaptive:
        return max(positive, default=0)
    scores = (
        math.fsum(subset) / math.sqrt(m)
        for m in range(1, len(positive) + 1)
        for subset in itertools.combinations(positive, m)
    )
    return max(scores, default=0)


def _oracle(table, tip, adaptive, draws, seed):
    # Specify all used splits independently of the scan traversal.
    names = [
        "A1,A2,A3,B1,B2,B3",
        f"{tip}1,{tip}2,{tip}3",
        "A1,A2" if tip == "A" else "B2,B3",
        "A4,B4",
        "A5,B5",
        "C1,D1,D2",
        "D1,D2",
        "E1,F1",
    ]
    rows = table.set_index("descendant_taxa").loc[names]
    ids = list(rows.gene_clade_id)
    order = [sorted(ids).index(g) for g in ids]
    z = rows.raw_contrast.to_numpy() / np.sqrt(rows.contrast_variance.to_numpy())
    if draws >= 255:
        signs = np.array(list(itertools.product((1, -1), repeat=8)))
    else:
        n = (draws + 1) // 2
        random = np.random.default_rng(seed).integers(0, 2, size=(n - 1, 8))
        half = np.vstack([np.ones(8), 2 * random - 1])
        signs = np.vstack([half, -half])
        if draws == 254:
            assert len(np.unique(signs, axis=0)) < len(signs)
    pool = signs[:, order] * z
    statistics = []
    for a, b, c, p, q, x, y, w in pool:
        paths = nested_paths(tip, a, b, c)
        if tip == "B":
            p, q = -p, -q
        focal = [paths, [p], [q]]
        d = [[(-x + y) / math.sqrt(2), (-x - y) / math.sqrt(2)]]
        e = [[w]]
        stats = []
        for sign in (1, -1):
            scores = [_support(group, sign, adaptive) for group in (focal, d, e)]
            stats.extend(sorted(scores, reverse=True))
        statistics.append(stats)
    statistics = np.array(statistics)
    lower = statistics - 64 * 6 * np.finfo(float).eps * abs(statistics)
    ranks = (statistics[:, None, :] >= lower).sum(axis=0)
    minima = ranks.min(axis=1)
    calibrated = [np.mean(minima <= r) for r in ranks[0]]
    return (
        statistics[0],
        ranks[0] / len(pool),
        calibrated,
        np.mean(minima == minima.min()),
    )


@pytest.mark.parametrize("tip", ["A", "B"])
@pytest.mark.parametrize("aggregation", ["directional", "adaptive"])
@pytest.mark.parametrize("draws", [1, 2, 37, 254, 255, 2111])
def test_shared_pic_oracle(tip, aggregation, draws):
    table = full_table(PANEL, TRAITS)
    before = table.copy(deep=True)
    seed = 79
    result = sign_scan(
        table,
        tip + "DE",
        copy_aggregation=aggregation,
        seed=seed,
        replicates=draws,
        alpha=0.9,
        adjustment="bh",
    )
    pd.testing.assert_frame_equal(before, table, check_exact=True)
    stats, raw, calibrated, attainable = _oracle(
        table, tip, aggregation == "adaptive", draws, seed
    )
    components = result.components
    assert list(components.k) == [1, 2, 3] * 2
    assert list(components.direction) == ["positive"] * 3 + ["negative"] * 3
    np.testing.assert_allclose(components.statistic, stats, rtol=1e-14, atol=0)
    assert_array_equal(components.raw_p, raw)
    assert_array_equal(components.calibrated_p, calibrated)
    row = result.summary.iloc[0]
    assert row.p_global == min(calibrated) and row.min_p == min(raw)
    assert row.minimum_attainable_p == attainable
    n = min(256, 2 * ((draws + 1) // 2))
    assert row.num_signs == 8 and row.replicates == draws
    assert row.pic_sign_method == ("exact" if draws >= 255 else "paired")
    assert row.pool_size == n and row.p_resolution == 1 / n
    assert round(row.p_global * n) % 2 == 0
    assert row.num_covered_clades == 3
    assert row.copy_aggregation == aggregation and row.null_model == "pic-sign"


def test_catalog_with_mixed_sign_pools():
    tables = [full_table("(C1:1,D1:1);", dict(C1=1, D1=0), family="00")]
    for m in (3, 9, 10):
        tree = "(A0:1,B0:1)"
        for i in range(1, m):
            tree = f"({tree}:1,(A{i}:1,B{i}:1):1)"
        values = {f"{s}{i}": int(s == "A") for i in range(m) for s in "AB"}
        tables.append(full_table(tree + ";", values, family=f"{m:02d}"))
    summary = sign_scan(
        pd.concat(tables), "A", copy_aggregation="adaptive", replicates=600, seed=1
    ).summary
    assert list(summary.num_signs) == [0, 3, 9, 10]
    assert list(summary.pic_sign_method) == ["exact"] * 3 + ["paired"]
    sizes = np.array([1, 8, 512, 600])
    assert_array_equal(summary.pool_size, sizes)
    assert_array_equal(summary.p_resolution, 1 / sizes)
    # Count repeats of the unanimous observed orbit.
    draws = np.random.default_rng(1).integers(0, 2, (299, 10))
    unanimous = 1 + np.sum(draws.min(axis=1) == draws.max(axis=1))
    assert unanimous == 3
    assert_array_equal(summary.p_global, [1, 2 / 8, 2 / 512, 6 / 600])
    assert_array_equal(summary.p_bh, [1, 1 / 3, 1 / 64, 1 / 50])
    assert_array_equal(summary.p_by, [1, 25 / 36, 25 / 768, 1 / 24])
    assert list(summary.catalog_reject) == [False, False, True, True]


def test_tiny_anchor_contrasts_depend_on_tip_spacing():
    pairs = [f"(A{i}:0.5,B{i}:0.5)" for i in range(6)]
    tree = pairs[0]
    for pair in pairs[1:]:
        tree = f"({tree}:1,{pair}:1)"
    traits = {f"{s}{i}": v for i in range(6) for s, v in [("A", 5e-21), ("B", -5e-21)]}
    table = full_table(tree + ";", traits)
    options = dict(copy_aggregation="adaptive", replicates=63)
    result = sign_scan(table, "A", **options)
    assert result.summary.p_global.item() == 2 / 64
    # The same six differences of 1e-20 cannot occur near 10.
    reject_scan("terminal", table.assign(ancestral_estimate=10.0), "A", **options)


def test_paired_panel_preserves_tied_tails():
    table = full_table(
        "(((A1:1,B1:1):1,(A2:1,B2:1):1):1,((A3:1,B3:1):1,(A4:1,B4:1):1):1);",
        dict(A1=2, A2=-2, A3=1, A4=-1, B1=0, B2=0, B3=0, B4=0),
    )
    c = sign_scan(table, "A", replicates=11, copy_aggregation="adaptive").components
    assert c.statistic.nunique() == 1 and c.raw_p.eq(7 / 12).all()
    assert c.is_min_p.all() and c.calibrated_p.eq(1).all()


def test_adaptive_paired_anchor_terminal_provenance():
    table = full_table(PANEL, TRAITS)
    result = sign_scan(
        table, "ADE", copy_aggregation="adaptive", alpha=0.99, replicates=201
    )
    row = clade(result, "A")
    assert row.num_candidates == 3 and row.num_path_candidates == 5
    assert row.num_expanded_anchors == 1
    assert row.num_positive_copies == 3 and row.num_negative_copies == 1
    indexed = table.set_index("gene_clade_id")
    for direction, expected in [("positive", ["A1", "A4", "A5"]), ("negative", ["A2"])]:
        genes = row[direction + "_gene_clade_ids"].split(",")
        assert genes == sorted(genes)
        lineages = row[direction + "_lineage_clade_ids"].split(",")
        terminal_ids = row[direction + "_terminal_gene_clade_ids"].split(",")
        groups = json.loads(row[direction + "_terminal_gene_taxa"])
        assert sorted(groups) == [[tip] for tip in expected]
        for gene, lineage, terminal, (tip,) in zip(
            genes, lineages, terminal_ids, groups, strict=True
        ):
            parent = indexed.loc[gene]
            assert tip in parent.numerator_taxa.split(",")
            assert parent.lineage_clade_id == lineage
            assert any(
                (table[s + "_clade_id"].eq(terminal) & table[s + "_taxa"].eq(tip)).any()
                for s in ("numerator", "denominator")
            )
    selected = result.components[result.components.selected]
    assert not selected.empty
    by_edge = result.clades.set_index("branch_clade_id")
    for component in selected.itertuples():
        edges = component.selected_clade_ids.split(",")
        assert component.selected_gene_clade_ids == ",".join(
            by_edge.loc[e, component.direction + "_gene_clade_ids"] for e in edges
        )


@pytest.mark.parametrize("budget", [203, 607])
def test_pair_seed_order_and_chunking(monkeypatch, budget):
    first = full_table(PANEL, TRAITS, multiple=True)
    second = full_table(PANEL, TRAITS, family="002", reverse=True)
    kwargs = dict(seed=36, replicates=budget, responses="z,y", planned_responses=5)
    observed = sign_scan(pd.concat([first, second]), "ADE", **kwargs)
    assert list(
        zip(observed.summary.tree_id, observed.summary.response, strict=True)
    ) == [("001", "z"), ("001", "y"), ("002", "y")]
    p = list(observed.summary.p_global)
    assert p[1] == p[2]
    for col, h in [("p_bh", 1), ("p_by", sum(1 / i for i in range(1, 6)))]:
        expected = [
            min(1, min(5 * h * v / i for i, v in enumerate(sorted(p), 1) if v >= q))
            for q in p
        ]
        np.testing.assert_allclose(observed.summary[col], expected)
    monkeypatch.setattr(sign_model, "_BATCH_ELEMENTS", 700)
    shuffled = pd.concat(
        [second, full_table(PANEL, TRAITS, multiple=True, reverse=True)]
    ).sample(frac=1, random_state=12)
    tree = Tree(SPECIES)
    for node in tree.traverse():
        if not node.is_leaf:
            node.swap_children()
    other = sign_scan(
        shuffled,
        data=labels("ADE").iloc[::-1],
        tree=tree,
        copy_aggregation="directional",
        **kwargs,
    )
    _assert_same(observed, other)
    single = sign_scan(first, "ADE", seed=36 if budget == 203 else 9, replicates=budget)
    assert_array_equal(single.components.raw_p, observed.components.iloc[6:12].raw_p)


def test_singletons_and_zero_support():
    table = full_table("(A1:1,B1:1);", {"A1": 1, "B1": 2})
    result = sign_scan(table, "ACE")
    row = clade(result, "A")
    assert row.num_candidates == row.num_path_candidates == 1
    assert row.num_expanded_anchors == row.num_positive_copies == 0
    assert row.negative_score == -table.standardized_contrast.item()
    assert row.negative_terminal_gene_clade_ids == table.numerator_clade_id.item()
    assert row.negative_terminal_gene_taxa == '[["A1"]]'
    assert row.positive_terminal_gene_taxa == "[]"
    for width, zero in (
        (0, sign_scan(table, "CE")),
        (3, sign_scan(full_table(values=dict.fromkeys(VALUES, 0)))),
    ):
        summary = zero.summary.iloc[0]
        assert summary.num_signs == width and summary.pic_sign_method == "exact"
        assert summary.pool_size == 2**width and summary.p_resolution == 2**-width
        assert zero.components.statistic.eq(0).all()
        assert zero.components[["raw_p", "calibrated_p"]].eq(1).all().all()
        assert summary.p_global == summary.minimum_attainable_p == 1
        assert not zero.clades.selected.any()
        assert zero.clades.positive_terminal_gene_clade_ids.eq("").all()
        assert zero.clades.negative_terminal_gene_taxa.eq("[]").all()
    assert clade(result, "C").num_path_candidates == 0
    assert not clade(result, "C").covered


def test_terminal_tie_by_id_and_legacy_schema():
    table = full_table("((A1:1,A2:1):1,B1:1);", {"A1": 1, "A2": 1, "B1": 0})
    dup = table[table.event_type == "duplication"].iloc[0]
    row = clade(sign_scan(table), "A")
    assert row.positive_terminal_gene_clade_ids == min(
        dup.numerator_clade_id, dup.denominator_clade_id
    )
    assert row.positive_score == pytest.approx(
        table.standardized_contrast.max() / math.sqrt(2)
    )
    with pytest.raises(ValueError, match="speciation"):
        scan(table)
    legacy = scan(table[table.eligible == "yes"], copy_aggregation="directional")
    assert not legacy.clades.filter(regex="terminal|expanded|path").columns.size
    assert not {"num_signs", "pic_sign_method"}.intersection(legacy.summary)


@pytest.mark.parametrize(
    "options,match",
    [
        (dict(mode="branch-change"), "reconciled"),
        (dict(mode="clade-effect"), "reconciled"),
        (dict(copy_aggregation="extreme"), "directional"),
        (dict(copy_aggregation="mean"), "directional"),
        (dict(copy_conditioning="covered"), "copy_conditioning"),
        (dict(copy_conditioning="copies"), "copy_conditioning"),
        (dict(strata="group"), "strata"),
        (dict(covariates="group"), "covariates"),
        (dict(partial_conjunction=2), "clade-effect"),
        (dict(replicates=10**14), "workspace"),
    ],
)
def test_incompatible_api(options, match):
    reject_scan(match, full_table(), **options)


def test_guard_path_overflow_and_workspace(monkeypatch):
    huge = full_table(
        "((A1:0.25,A2:0.25):0.1,B1:0.1);", dict(A1=5e307, A2=-5e307, B1=-8e307)
    )
    reject_scan("path score", huge)
    monkeypatch.setattr(sign_model, "_WORKSPACE_LIMIT", 2048)
    reject_scan("workspace", full_table())


def test_tied_panel_workspace(monkeypatch):
    tree = "(A1:1,A2:1)"
    for i in range(3, 10):
        tree = f"({tree}:1,A{i}:1)"
    tree = f"({tree}:1,B1:1);"
    table = full_table(
        tree, dict.fromkeys(Tree(tree).leaf_names(), 0) | dict(A1=1, A2=-1)
    )
    result = sign_scan(table, "A", replicates=511)
    assert result.summary.pool_size.item() == 512
    assert (
        result.components.statistic.gt(0).all() and result.components.raw_p.eq(1).all()
    )
    # Two statistics and eight rank vectors leave no space for temporaries.
    monkeypatch.setattr(sign_model, "_WORKSPACE_LIMIT", 512 * 10 * 8)
    reject_scan("workspace", table, "A", replicates=511)


@pytest.mark.parametrize("sign", [1, -1])
def test_finite_score_despite_overflowing_path_sum(sign):
    table = full_table(
        "((A1:0.5,A2:0.5):0.25,B1:0.5);",
        dict(A1=5e307, A2=-5e307, B1=-sign * 1e308),
    )
    assert table.standardized_contrast.abs().eq(1e308).all()
    result = sign_scan(table, "A")
    expected = 1e308 * math.sqrt(2)
    scores = [expected, 0] if sign > 0 else [0, expected]
    assert_array_equal(result.components.statistic, scores)
    assert_array_equal(result.components.raw_p, [0.5 if v else 1 for v in scores])
    assert result.summary.p_global.item() == 1


def test_overflowing_shared_prefix():
    tree = "(((A1:0.5,A2:0.5):0.25,A3:0.5):0.25,B1:0.5);"
    values = dict(A1=4e307, A2=-4e307, A3=1e308, B1=-5e307)
    result = sign_scan(full_table(tree, values), "A")
    assert result.summary.pool_size.item() == 8
    # Half the positive root patterns reach (1 + 1 + 0.8)e308 / sqrt(3).
    assert result.components.raw_p.iloc[0] == 0.5
    values.update(A1=6e307, A2=-6e307)
    reject_scan("randomized", full_table(tree, values), "A")


@pytest.mark.parametrize("value", [1.0, 1e308])
def test_cancelled_path_underflow(value):
    # The A1 path sums to the smallest subnormal before division by two.
    tree = "((((A1:0.5,A2:0.5):0.25,A3:0.5):0.25,A4:0.5):0.25,B1:0.5);"
    traits = dict(A1=value / 2, A2=-value / 2, A3=-5e-324, A4=0, B1=value)
    reject_scan("Underflow", full_table(tree, traits), "A")


def test_constant_adaptive_support():
    # Zero anchor, unit lengths and duplication tips at ±0.3.
    magnitude = 0.6 / math.sqrt(2) / math.sqrt(2)
    count = 4096
    score, m = _best_prefix([(magnitude, "", "")] * count)
    assert m == count and score == magnitude * 64
    draws = np.empty((2, 37))
    sign_model._adaptive_scores(np.full((*draws.shape, count), magnitude), draws)
    observed = np.array([[score, score]])
    tolerance = 64 * 3 * np.finfo(float).eps
    (result,) = calibrate(observed, draws.T, tolerance, relative=True)
    assert result.global_p == 1
    assert_array_equal(draws, score)


def test_identical_adaptive_reductions(monkeypatch):
    table = full_table(
        "(((A1:1,A2:1):1,B1:1):1,((A3:1,A4:1):1,B2:1):1);",
        dict(A1=1, A2=-1, A3=1, A4=-1, B1=0, B2=0),
    )
    # Exact and floating reductions differ by one ulp. All draws must tie.
    pools = []

    def compare(observed, simulated, *args, **kwargs):
        pools.append(simulated.shape)
        assert_array_equal(simulated, np.broadcast_to(observed, simulated.shape))
        return calibrate(observed, simulated, *args, **kwargs)

    monkeypatch.setattr(sign_model, "calibrate", compare)
    result = sign_scan(table, "A", copy_aggregation="adaptive")
    assert pools == [(15, 2)] and result.summary.p_global.item() == 1


def test_cancelling_path():
    # The three contrast variances are all exactly one.
    table = full_table(
        "(((A1:0.5,A2:0.5):0.25,A3:0.5):0.25,B1:0.5);",
        dict(A1=1e16, A2=-1e16, A3=-1, B1=2e16),
    )
    by_gene = table.set_index("descendant_taxa")
    terms = by_gene.loc[["A1,A2,A3,B1", "A1,A2,A3", "A1,A2"]]
    assert list(terms.standardized_contrast) == [-2e16, 1, 2e16]
    result = sign_scan(table, "A", replicates=97)
    row = clade(result, "A")
    assert row.positive_score == 1 / math.sqrt(3)
    assert json.loads(row.positive_terminal_gene_taxa) == [["A1"]]
    # Negative anchors require a positive middle term for positive support.
    assert result.components.raw_p.iloc[0] == 6 / 8


def test_double_cancellation():
    tree = "(((((A1:0.5,A2:0.5):0.25,A3:0.5):0.25,A4:0.5):0.25,A5:0.5):0.25,B1:0.5);"
    table = full_table(tree, dict(A1=5e39, A2=-5e39, A3=1e20, A4=-5e19, A5=-1, B1=1e40))
    assert list(table.standardized_contrast) == [-1e40, 1, 1e20, -1e20, 1e40]
    row = clade(sign_scan(table, "A"), "A")
    assert row.positive_score == 1 / math.sqrt(5)
    assert json.loads(row.positive_terminal_gene_taxa) == [["A1"]]


@pytest.mark.parametrize("value", [1e308, 5e-324])
def test_extreme_adaptive_scores(value):
    table = full_table(
        "((A1:0.5,B1:0.5):1,(A2:0.5,B2:0.5):1);",
        dict(A1=value, A2=value, B1=0, B2=0),
    )
    result = sign_scan(table, "A", copy_aggregation="adaptive", replicates=607)
    row = clade(result, "A")
    assert row.num_positive_copies == 2
    assert row.positive_score == value * math.sqrt(2)
    # At the smallest subnormal the two-copy statistic rounds to a singleton.
    assert result.components.raw_p.iloc[0] == (1 / 4 if value > 1 else 3 / 4)


@pytest.mark.integration
@pytest.mark.parametrize("nhx", [False, True])
@pytest.mark.parametrize("draws,method,n", [(36, "paired", 36), (255, "exact", 256)])
def test_cli_workflow_audit_and_rollback(tmp_path, monkeypatch, draws, method, n, nhx):
    species, gene, traits, data, rec, pics, audit = (
        tmp_path / name for name in "species gene traits data map pics audit".split()
    )
    species.write_text(SPECIES)
    gene.write_text(PANEL)
    pd.Series(TRAITS, name="y").to_csv(traits, sep="\t", index_label="leaf_name")
    labels("ADE").to_csv(data, sep="\t", index=False)
    mapping = {
        "infile": gene,
        "outfile": rec,
        "species-tree": species,
        "species-parser": "legacy",
        "species-regex": "^[A-F]",
        "tree-id": "001",
    }
    table = full_table(PANEL, TRAITS)
    if nhx:
        # Reconcile a different serialization of the same gene tree.
        annotated = Tree(PANEL)
        events = table.set_index("descendant_taxa").event_type
        for node in annotated.traverse():
            if not node.is_leaf:
                taxa = ",".join(sorted(node.leaf_names()))
                node.add_prop("D", "Y" if events[taxa] == "duplication" else "N")
                node.swap_children()
        source = tmp_path / "reversed.nhx"
        source.write_text(annotated.write(props=["D"], format_root_node=True))
        mapping.update({"infile": source, "event-source": "nhx"})
    assert main(["reconcile", *options(mapping)]) is None
    contrast = {
        "infile": gene,
        "outfile": pics,
        "trait": traits,
        "columns": "y",
        "reconciliation": rec,
        "event-type": "all",
        "eligible-only": "no",
        "branch-length": "original",
        "evolution-model": "brownian",
    }
    assert main(["contrast", *options(contrast)]) is None
    files = bundle(tmp_path)
    inputs = {
        "mode": "reconciled",
        "tree": species,
        "data": data,
        "response-contrasts": pics,
        "foreground": "fg",
        "responses": "y",
        "null-model": "pic-sign",
        "min-support": "1",
        "replicates": draws,
        "audit": audit,
    }
    args = ["regress-scan", *options(inputs), *options(files)]
    assert main(args) == 0
    result = sign_scan(table, "ADE", replicates=draws)
    row = result.summary.iloc[0]
    assert row.pic_sign_method == method and row.pool_size == n and row.num_signs == 8
    for path, frame in zip(
        files.values(), (result.summary, result.components, result.clades), strict=True
    ):
        assert path.read_text() == frame.to_csv(
            sep="\t", index=False, lineterminator="\n"
        )
    record = json.loads(audit.read_text().splitlines()[-1])
    assert record["arguments"]["null_model"] == "pic-sign"
    assert {o["argument"]: o["sha256"] for o in record["outputs"]} == {
        key.replace("-", "_"): digest(path) for key, path in files.items()
    }
    before = [p.read_bytes() for p in files.values()]
    for extra in (
        ["--copy-conditioning", "copies"],
        ["--strata", "group"],
        ["--mode", "branch-change"],
        ["--copy-aggregation", "extreme"],
    ):
        with pytest.raises(ValueError):
            main([*args, *extra])
    _inject_output_failure(monkeypatch, "install", files)
    with pytest.raises(OSError, match="injected"):
        main([*args, "--copy-aggregation", "adaptive"])
    assert [p.read_bytes() for p in files.values()] == before
    failed = json.loads(audit.read_text().splitlines()[-1])
    assert failed["status"] == "error" and failed["outputs"] == []
    assert len(failed["planned_outputs"]) == 3

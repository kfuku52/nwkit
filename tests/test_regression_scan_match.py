"""Externally specified post-speciation terminals and analytic cross-clade tests."""

import json
import math

import numpy as np
import pandas as pd
import pytest
from ete4 import Tree
from scipy.optimize import minimize_scalar
from scipy.stats import norm

from nwkit.clade_index import CladeIndex
from nwkit.cli import main
from nwkit.regression_scan_match import _match
from tests.test_regression_scan_cli import (
    _inject_output_failure,
    bundle,
    digest,
    options,
)
from tests.test_regression_scan_paths import full_table
from tests.test_regression_scan_reconciled import SPECIES, _assert_same, labels, scan

GENES = "(((((A1:1,A2:1):1,A3:1):1,B1:1):1,(D1:1,(C1:1,C2:1):1):1):1,((E1:1,E2:1):1,F1:1):2);"
VALUES = dict(A1=11, A2=1, A3=31, B1=5, C1=1, C2=11, E1=10, E2=0, D1=4, F1=0)


def cid(tree, name):
    root = Tree(tree)
    return CladeIndex(root).clade_id_for_node(root[name])


def fixture(family="001", count=2, reverse=False):
    frame = full_table(GENES, VALUES, family=family, reverse=reverse)
    targets = pd.DataFrame(
        [
            (family, "y", cid(SPECIES, g[0]), cid(GENES, g))
            for g in ["A1", "C2", "E1"][:count]
        ],
        columns=["tree_id", "trait", "branch_clade_id", "terminal_gene_clade_id"],
    )
    return frame, targets


def match(frame, targets, **opts):
    return scan(frame, copy_targets=targets, **(dict(null_model="copy-match") | opts))


@pytest.mark.parametrize("ratio", [0.0001, 0.2, 0.6, 0.92, 0.999])
def test_scale_bound(ratio):
    def loss(log_scale):
        scale = math.exp(log_scale)
        return norm.cdf(ratio / scale) - norm.cdf(1 / (ratio * scale))

    best = minimize_scalar(loss, bounds=(-20, 20), method="bounded")
    for sign in (-1, 1):
        for k in (2, 3, 7):
            direction, r, p = _match([sign * ratio] + [sign] * (k - 1))
            assert direction == ("positive" if sign > 0 else "negative")
            assert r == ratio
            assert p == pytest.approx(
                max(1e-12, (-best.fun) ** (k - 1)), rel=1e-8, abs=1e-14
            )


def test_conservative_boundaries():
    for scores in [[0, 0], [0, 1], [-1, 2], [3, 3], [-2, -2.0000000000001]]:
        assert _match(scores)[2] == 1
    assert _match([1e-300, 1e300])[2] == 0.5
    assert _match([1, 0.99999, 1, 1])[2] == 1e-12


def test_producer_order_orientation_final_sister_and_catalog():
    frame, t = fixture()
    result = match(frame, t)
    other, rev = fixture(reverse=True)
    _assert_same(result, match(other[::-1], rev[::-1], seed=3, replicates=1000000000))
    r = result.clades.set_index("descendant_taxa")
    # A1 versus A2 at the last duplication, not the A1,A2 ancestor versus A3.
    assert (
        r.loc["A", "oriented_raw_contrast"] == r.loc["C", "oriented_raw_contrast"] == 10
    )
    assert json.loads(r.loc["C", "terminal_gene_taxa"]) == ["C2"]
    np.testing.assert_allclose(r.loc[["A", "C"], "score"], 10 / np.sqrt([2.6, 2.5]))
    assert result.summary.direction.item() == "positive"
    assert result.summary.p_global.item() < 0.05
    assert result.summary.catalog_reject.item()
    assert result.components.calibrated_p.item() == result.summary.p_global.item()
    frame2, t2 = fixture("002", 3)
    t2.loc[2, "terminal_gene_clade_id"] = cid(GENES, "E2")
    combined = match(
        pd.concat([frame, frame2]), pd.concat([t, t2]), planned_responses=4
    )
    assert list(combined.summary.num_targets) == [2, 3]
    assert combined.summary.p_global.iloc[1] == 1
    assert combined.summary.p_bh.iloc[0] == pytest.approx(
        4 * result.summary.p_global.item()
    )
    assert combined.summary.p_by.iloc[0] == pytest.approx(
        25 / 12 * combined.summary.p_bh.iloc[0]
    )
    assert not combined.summary.catalog_reject.any()


def test_missing_or_incompatible_targets():
    frame, t = fixture()
    for targets in (
        None,
        t[:1],
        pd.concat([t, t]),
        t.assign(extra="x"),
        t.assign(trait="z"),
        pd.concat([t, t.assign(tree_id="002")]),
        t.assign(branch_clade_id=cid(SPECIES, "B")),
        t.assign(terminal_gene_clade_id=cid(GENES, "C2")),
        t.assign(tree_id=" 001"),
        t.assign(tree_id=None),
        t.assign(terminal_gene_clade_id=frame.gene_clade_id.iloc[1]),
    ):
        with pytest.raises(ValueError):
            match(frame, targets)
    for opts in [
        dict(null_model="pic-sign"),
        dict(null_model="conditional-ctmc"),
        dict(mode="branch-change"),
        dict(strata="group"),
        dict(copy_aggregation="directional"),
        dict(copy_conditioning="copies"),
        dict(min_support=1),
        dict(support_sizes="2"),
        dict(partial_conjunction=2),
        dict(covariates="group"),
    ]:
        with pytest.raises(ValueError):
            match(frame, t, **opts)
    with pytest.raises(ValueError, match="Missing internal"):
        match(frame[frame.event_type == "speciation"], t)


def test_cli_copy_match(tmp_path, monkeypatch):
    frame, t = fixture()
    files = bundle(tmp_path)
    tree, traits, full, targets, audit = [
        tmp_path / name for name in ("tree", "labels", "all", "targets", "audit")
    ]
    tree.write_text(SPECIES)
    for path, table in [(traits, labels()), (full, frame), (targets, t)]:
        table.to_csv(path, sep="\t", index=False)
    args = [
        "regress-scan",
        "--tree",
        str(tree),
        "--data",
        str(traits),
        "--response-contrasts",
        str(full),
        "--responses",
        "y",
        "--foreground",
        "fg",
        "--mode",
        "reconciled",
        "--null-model",
        "copy-match",
        "--copy-targets",
        str(targets),
    ]
    assert main([*args, *options(files), "--audit", str(audit)]) == 0
    assert files["outfile"].read_text() == match(frame, t).summary.to_csv(
        index=False, sep="\t"
    )
    logged = json.loads(audit.read_text())
    assert any(
        item["argument"] == "copy_targets" and item["sha256"] == digest(targets)
        for item in logged["inputs"]
    )
    original = targets.read_bytes()
    for role in ("--outfile", "--audit", "--components-out"):
        with pytest.raises(ValueError):
            main([*args, role, str(targets)])
    assert targets.read_bytes() == original
    with pytest.raises(ValueError, match="STDIN"):
        main([*args[:-1], "-", "--data", "-"])
    before = [p.read_bytes() for p in files.values()]
    _inject_output_failure(monkeypatch, "install", files)
    with pytest.raises(OSError, match="injected"):
        main([*args, *options(files)])
    assert before == [p.read_bytes() for p in files.values()]


def test_rank_all_candidates_without_reading_the_response():
    frame, t = fixture()
    other = cid(GENES, "C1")
    ranked = pd.concat(
        [
            t.assign(priority="1"),
            t.iloc[[1]].assign(
                terminal_gene_clade_id=other, priority="1.00000000000000000000001"
            ),
        ]
    )
    result = match(frame, ranked)
    _assert_same(result, match(frame[::-1], ranked[::-1]))
    r = result.clades.set_index("descendant_taxa").loc["C"]
    assert r.terminal_gene_clade_id == other and r.num_candidates == 2
    assert r.oriented_raw_contrast == -10 and result.summary.p_global.item() == 1
    tied = match(frame, ranked.assign(priority=1))
    assert tied.clades.set_index("descendant_taxa").loc[
        "C", "terminal_gene_clade_id"
    ] == min(other, cid(GENES, "C2"))
    for v in [float("inf"), float("nan"), True, None, "missing"]:
        with pytest.raises(ValueError, match="priority"):
            match(frame, t.assign(priority=v))
    with pytest.raises(ValueError, match="terminal"):
        match(frame, pd.concat([ranked, ranked]))
    bad = ranked.reset_index(drop=True)
    bad.at[1, "terminal_gene_clade_id"] = cid(GENES, "B1")
    with pytest.raises(ValueError, match="terminal"):
        match(frame, bad)

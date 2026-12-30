"""Condition reconciled scans by counting matches directly in the label stream."""

import json
from fractions import Fraction

import numpy as np
import pandas as pd
import pytest
from ete4 import Tree

from nwkit.cli import main
from nwkit.conditional_binary import ConditionalBinaryNull
from nwkit.regression_scan import regress_scan
from tests.test_regression_scan import brute_force, example
from tests.test_regression_scan_cli import (
    _inject_output_failure,
    bundle,
    digest,
    inputs,
    options,
)
from tests.test_regression_scan_copies import MODES, _oracle
from tests.test_regression_scan_reconciled import (
    LOST,
    SPECIES,
    Y,
    _assert_same,
    _cli_inputs,
    _reference_scores,
    contrasts,
    labels,
    scan,
)


def _partial():
    # Two AB copies (one exactly zero), one CD, one EF, one ABCD, no root PIC.
    genes = "(((A_1:1,B_1:1):1,(C_1:1,D_1:1):1):1,((A_2:1,B_2:1):1,(E_1:1,F_1:1):1):1);"
    return contrasts(genes=genes, family="loss", y=dict(Y, A_1=2))


def _check_catalog(result, probabilities, adjustment):
    # Include the fourth planned test explicitly and use exact rational tails.
    ordered = sorted([*probabilities, Fraction(1)])
    harmonic = sum(Fraction(1, i) for i in range(1, 5))
    for rule, factor in (("bh", 1), ("by", harmonic)):
        scaled = [(q, 4 * factor * q / i) for i, q in enumerate(ordered, 1)]
        expected = [
            float(min(1, min(v for q, v in scaled if q >= p))) for p in probabilities
        ]
        np.testing.assert_array_equal(result.summary[f"p_{rule}"], expected)
    factor = harmonic if adjustment == "by" else 1
    limits = [Fraction(1, 2) * i / (4 * factor) for i in range(1, 5)]
    cutoff = float(
        max((t for t, p in zip(limits, ordered, strict=True) if p <= t), default=0)
    )
    assert result.summary.catalog_cutoff.eq(cutoff).all()
    for row in result.summary.itertuples():
        comp = result.components
        comp = comp[(comp.tree_id == row.tree_id) & (comp.response == row.response)]
        passing = comp.calibrated_p <= cutoff
        np.testing.assert_array_equal(comp.passes_cutoff, passing)
        assert row.catalog_reject == passing.any()
        if passing.any():
            assert row.selected_k == comp.k[passing].max()
            np.testing.assert_array_equal(
                comp.selected, passing & comp.k.eq(row.selected_k)
            )
        else:
            assert pd.isna(row.selected_k) and not comp.selected.any()


@pytest.mark.parametrize("aggregation", ["extreme", *MODES])
@pytest.mark.parametrize("rule,adjustment", [("covered", "bh"), ("copies", "by")])
def test_retained_ranks_and_joint_catalog(aggregation, rule, adjustment, monkeypatch):
    tree, data = Tree(SPECIES), labels("ACDE")
    pics = pd.concat([contrasts(multiple=True), _partial()])
    strata = "group" if rule == "copies" else None
    draws = 103 if strata else 531
    sampler = ConditionalBinaryNull(
        tree,
        list("ABCDEF"),
        conditioning_strata=data.group.to_numpy() if strata else None,
    )
    fg = data.fg.to_numpy()
    pool = np.vstack([fg, sampler.sample(fg, replicates=draws, seed=91)])
    calls = []
    blocks = ConditionalBinaryNull._blocks

    def track(self, response, replicates, seed, histories):
        calls.append((replicates, seed))
        yield from blocks(self, response, replicates, seed, histories)

    monkeypatch.setattr(ConditionalBinaryNull, "_blocks", track)
    result = scan(
        pics,
        tree=tree,
        data=data,
        responses="z,y",
        strata=strata,
        replicates=draws,
        seed=91,
        min_support=1,
        copy_aggregation=aggregation,
        copy_conditioning=rule,
        planned_responses=4,
        adjustment=adjustment,
        alpha=0.5,
    )
    assert calls == [(draws, 91)]
    for table in (result.summary, result.components, result.clades):
        assert table.copy_conditioning.eq(rule).all()
    assert result.summary.pool_size.nunique() == 2
    probabilities = []
    for row in result.summary.itertuples():
        # Four tips in three maximal clades give one cherry and two singletons.
        # An EF cherry lacks a parent PIC only in the partial family. An AB
        # cherry loses the extra AB copy in either family.
        retained = pool
        if row.tree_id == "loss":
            retained = retained[~retained[:, 4:6].all(axis=1)]
        if rule == "copies":
            retained = retained[~retained[:, :2].all(axis=1)]
        assert len(np.unique(retained, axis=0)) < len(retained)
        assert row.num_covered_clades == 3 and row.num_candidates == 4
        assert row.replicates == draws and row.seed == 91
        assert row.retained_replicates == len(retained) - 1
        assert row.pool_size == len(retained) and row.p_resolution == 1 / len(retained)
        part = pics[(pics.tree_id == row.tree_id) & (pics.trait == row.response)]
        if aggregation == "extreme":
            scores = [_reference_scores(tree, data, tips, part) for tips in retained]
            expected = brute_force(np.array(scores), [1, 2, 3])
        else:
            expected = _oracle(tree, data, part, retained, [1, 2, 3], aggregation)
        stats, raw, calibrated, attainable = expected
        comp = result.components
        comp = comp[(comp.tree_id == row.tree_id) & (comp.response == row.response)]
        np.testing.assert_allclose(comp.statistic, stats, rtol=1e-14, atol=0)
        np.testing.assert_array_equal(comp.raw_p, raw)
        np.testing.assert_array_equal(comp.calibrated_p, calibrated)
        assert row.min_p == min(raw) and row.p_global == min(calibrated)
        assert row.minimum_attainable_p == attainable
        probabilities.append(Fraction(min(calibrated)).limit_denominator(len(retained)))
    _check_catalog(result, probabilities, adjustment)


def test_covered_zero_score_and_absent_edge_have_different_pools():
    # Only the AB split is observable, and even its PIC is zero. The observed
    # labelings have the same tip and clade counts, hence the same CTMC draws.
    pics = contrasts(genes=LOST, y=dict(Y, A_1=2))
    rows = [
        scan(pics, data=labels(tips), copy_conditioning="covered").summary.iloc[0]
        for tips in ("CE", "AC")
    ]
    for count, row in enumerate(rows):
        assert row.num_covered_clades == row.num_candidates == count
        assert row.p_global == 1 and 0 < row.retained_replicates < row.replicates
    assert sum(row.retained_replicates for row in rows) == rows[0].replicates


@pytest.mark.parametrize("rule,positive", [("covered", "ACEF"), ("copies", "ABCF")])
def test_observed_only_when_no_draw_matches(rule, positive, monkeypatch):
    # ABCF covers three clades with three candidates. ACDF has three covered
    # with four candidates, ADEF has only two covered but three candidates.
    def blocks(self, response, replicates, seed, histories):
        yield np.array(
            [labels("ACDF").fg, labels("ADEF" if rule == "copies" else "ACDE").fg]
        )

    monkeypatch.setattr(ConditionalBinaryNull, "_blocks", blocks)
    result = scan(
        _partial(),
        data=labels(positive),
        copy_conditioning=rule,
        copy_aggregation="adaptive",
        replicates=2,
        alpha=0.99,
        min_support=1,
    )
    row = result.summary.iloc[0]
    assert row.replicates == 2 and row.retained_replicates == 0
    assert row.pool_size == row.p_resolution == row.minimum_attainable_p == 1
    assert row.min_p == row.p_global == row.p_bh == row.p_by == 1
    assert (
        not row.catalog_reject
        and pd.isna(row.selected_k)
        and row.num_selected_clades == 0
    )
    assert result.components[["raw_p", "calibrated_p"]].eq(1).all(axis=None)
    assert not result.components[["passes_cutoff", "selected"]].any(axis=None)
    assert not result.clades[["selected", "boundary"]].any(axis=None)


@pytest.mark.parametrize("bad", ["", "none", "COVERED", False, ["copies"]])
def test_invalid_conditioning(bad):
    with pytest.raises(ValueError, match="copy_conditioning"):
        scan(contrasts(), copy_conditioning=bad)


@pytest.mark.parametrize("mode", ["branch-change", "clade-effect"])
def test_conditioning_requires_reconciled(tmp_path, mode):
    with pytest.raises(ValueError, match="copy_conditioning.*reconciled"):
        regress_scan(
            *example(),
            responses="y",
            foreground="fg",
            mode=mode,
            copy_conditioning="covered",
        )
    with pytest.raises(ValueError, match="copy-conditioning.*reconciled"):
        main([*inputs(tmp_path), "--mode", mode, "--copy-conditioning", "copies"])


@pytest.mark.integration
def test_cli_conditioning_alias_audit_and_rollback(tmp_path, capsys, monkeypatch):
    args = _cli_inputs(tmp_path)
    data = labels("ACDE")
    data.to_csv(tmp_path / "data.tsv", sep="\t", index=False)
    files, audit = bundle(tmp_path), tmp_path / "audit.jsonl"
    args += [*options(files), "--audit", str(audit)]
    pics = contrasts(family="001")
    _assert_same(scan(pics, data=data), scan(pics, data=data, copy_conditioning=None))
    assert main(args) == 0
    assert "copy_conditioning" not in json.loads(audit.read_text())["arguments"]
    assert "num_candidates" not in files["outfile"].read_text()
    for path in files.values():
        assert "copy_conditioning" not in path.read_text()
        assert "retained_replicates" not in path.read_text()
    expected = scan(pics, data=data, copy_conditioning="copies")
    assert main([*args, "--copy-conditioning", "copies"]) == 0
    for path, table in zip(
        files.values(),
        (expected.summary, expected.components, expected.clades),
        strict=True,
    ):
        assert path.read_text() == table.to_csv(
            index=False, sep="\t", lineterminator="\n"
        )
    record = json.loads(audit.read_text().splitlines()[-1])
    assert record["arguments"]["copy_conditioning"] == "copies"
    assert {r["argument"]: r["sha256"] for r in record["outputs"]} == {
        key.replace("-", "_"): digest(path) for key, path in files.items()
    }
    capsys.readouterr()
    assert main([*args, "--copy_conditioning", "copies"]) == 0
    assert "--copy-conditioning" in capsys.readouterr().err
    before = [path.read_bytes() for path in files.values()]
    with pytest.raises(SystemExit) as error:
        main([*args, "--copy-conditioning", "none"])
    assert error.value.code == 2
    _inject_output_failure(monkeypatch, "install", files)
    with pytest.raises(OSError, match="injected"):
        main([*args, "--copy-conditioning", "covered"])
    assert before == [path.read_bytes() for path in files.values()]
    failed = json.loads(audit.read_text().splitlines()[-1])
    assert failed["status"] == "error" and failed["outputs"] == []
    assert len(failed["planned_outputs"]) == 3

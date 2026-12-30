"""Joint foreground and reconciled copy scans against exhaustive copy subsets."""

import math
import sys
from itertools import combinations

import numpy as np
import pandas as pd
import pytest
from ete4 import Tree

from nwkit.cli import main
from nwkit.conditional_binary import ConditionalBinaryNull
from nwkit.regression_scan import regress_scan
from tests.test_regression_scan import example, foreground_nodes
from tests.test_regression_scan_cli import bundle, inputs, options
from tests.test_regression_scan_reconciled import (
    LOST,
    SPECIES,
    _assert_same,
    _cli_inputs,
    contrasts,
    labels,
    scan,
)

MODES = ("mean", "directional", "adaptive")


def _panel(a=(10, 9, 1, -10, -9, 0), **kwargs):
    """Six duplicated subtrees. The E/F split has coverage but zero support."""
    genes = ""
    y = {}
    for i, (left, right) in enumerate(zip(a, (8, 8, 8, -16, -1, 0), strict=True), 1):
        names = {taxon: f"{taxon}_{i}" for taxon in "ABCDEF"}
        subtree = SPECIES[:-1].translate(str.maketrans(names))
        genes = f"({genes}:1,{subtree}:1)" if genes else subtree
        for name in names:
            y[names[name]] = {"A": left, "C": right}.get(name, 0)
    return contrasts(genes=genes + ";", y=y, **kwargs)


def _contributors(table, taxon, indices):
    taxa = [f"{taxon}_{i},{chr(ord(taxon) + 1)}_{i}" for i in indices]
    return table[table.descendant_taxa.isin(taxa)].sort_values("gene_clade_id")


@pytest.mark.parametrize("mode", MODES)
def test_opposing_copies_selected_together_and_auditable_by_component(mode):
    pics = _panel()
    result = scan(
        pics,
        copy_aggregation=mode,
        data=labels("AC"),
        min_support=1,
        seed=37,
        replicates=76,
        alpha=0.95,
    )
    summary = result.summary.iloc[0]
    assert summary.selected_k == summary.num_selected_clades == 2
    assert summary.num_covered_clades == 2
    rows = result.clades.set_index("descendant_taxa")
    for frame in (result.summary, result.clades, result.components):
        assert frame.copy_aggregation.eq(mode).all()
    assert rows.num_candidates.eq(6).all()
    assert rows.num_positive_candidates.eq(3).all()
    assert rows.num_negative_candidates.eq(2).all()
    assert rows.selected_positive.all()
    assert rows.selected_negative.eq(mode != "mean").all()
    assert rows.selected.all()
    assert (rows.boundary == (rows.positive_boundary | rows.negative_boundary)).all()
    if mode == "mean":
        expected = {"A": (range(1, 7), []), "C": (range(1, 7), [])}
        np.testing.assert_allclose(rows.score, np.array([1, 7]) / (6 * math.sqrt(2)))
        assert summary.selected_directions == "positive"
        assert summary.selected_negative_ids == ""
    else:
        assert rows.score.isna().all()
        assert summary.selected_directions == "positive,negative"
        assert summary.selected_negative_ids == summary.selected_positive_ids
        if mode == "adaptive":
            expected = {"A": ([1, 2], [4, 5]), "C": ([1, 2, 3], [4])}
            assert rows.positive_boundary.tolist() == [True, False]
            np.testing.assert_allclose(rows.positive_score, [9.5, 24 / math.sqrt(6)])
            np.testing.assert_allclose(rows.negative_score, [9.5, 16 / math.sqrt(2)])
        else:
            # One of three equal maxima, by stable gene ID.
            first = _contributors(pics, "C", [1, 2, 3]).iloc[0]
            winner = int(first.descendant_taxa.split(",")[0].split("_")[1])
            expected = {"A": ([1], [4]), "C": ([winner], [4])}
            assert rows.positive_boundary.tolist() == [False, True]
            np.testing.assert_allclose(
                rows.positive_score, np.array([10, 8]) / math.sqrt(2)
            )
            np.testing.assert_allclose(
                rows.negative_score, np.array([10, 16]) / math.sqrt(2)
            )
        assert rows.negative_boundary.tolist() == [True, False]
    for taxon, groups in expected.items():
        for direction, indices in zip(("positive", "negative"), groups, strict=True):
            selected = _contributors(pics, taxon, indices)
            assert rows.loc[taxon, f"num_{direction}_copies"] == len(indices)
            for kind in ("gene", "lineage"):
                assert rows.loc[taxon, f"{direction}_{kind}_clade_ids"] == ",".join(
                    selected[f"{kind}_clade_id"]
                )
    ordered = rows.sort_values("branch_clade_id")
    for component in result.components.itertuples():
        sign = component.direction
        included = (
            ordered[ordered[f"selected_{sign}"]]
            if component.selected
            else ordered.iloc[:0]
        )
        assert component.selected_clade_ids == ",".join(included.branch_clade_id)
        assert component.selected_copy_counts == ",".join(
            map(str, included[f"num_{sign}_copies"])
        )
        assert component.selected_gene_clade_ids == ",".join(
            included[f"{sign}_gene_clade_ids"]
        )
        assert component.selected_lineage_clade_ids == ",".join(
            included[f"{sign}_lineage_clade_ids"]
        )


def _all_subsets(values, mode, sign):
    """No sorting or prefix search. Even enumerate subsets with opposite signs."""
    if not values:
        return 0.0
    if mode == "mean":
        return max(0.0, sign * math.fsum(values) / len(values))
    maximum = len(values) if mode == "adaptive" else 1
    return max(
        0.0,
        max(
            sign * math.fsum(subset) / math.sqrt(m)
            for m in range(1, maximum + 1)
            for subset in combinations(values, m)
        ),
    )


@pytest.mark.parametrize("mode", ["directional", "adaptive"])
def test_selected_subset_tracks_each_sign_independently(mode):
    result = scan(
        _panel(a=(10, 9, 1, -2, -1, 0)),
        data=labels("AC"),
        copy_aggregation=mode,
        min_support=1,
        support_sizes=[1],
        seed=37,
        replicates=76,
        alpha=0.95,
    )
    rows = result.clades.set_index("descendant_taxa")
    pos = rows.loc["A" if mode == "directional" else "C"]
    neg = rows.loc["C"]
    assert pos.selected_positive and neg.selected_negative
    assert rows.selected_positive.sum() == rows.selected_negative.sum() == 1
    assert result.summary.num_selected_clades.item() == (
        2 if mode == "directional" else 1
    )
    assert result.components.selected_clade_ids.tolist() == [
        pos.branch_clade_id,
        neg.branch_clade_id,
    ]
    assert result.components.selected_gene_clade_ids.tolist() == [
        pos.positive_gene_clade_ids,
        neg.negative_gene_clade_ids,
    ]


def _oracle(tree, data, pics, pool, sizes, mode):
    # Match raw contrasts by taxon sets, independently orient each daughter,
    # and re-enumerate the copy choices for every draw including duplicates.
    mapped = {}
    for row in pics.itertuples():
        z = row.raw_contrast / math.sqrt(row.contrast_variance)
        for taxa, value in (
            (row.numerator_species_clade_taxa, z),
            (row.denominator_species_clade_taxa, -z),
        ):
            mapped.setdefault(frozenset(taxa.split(",")), []).append(value)
    values = []
    for tips in pool:
        clades = foreground_nodes(tree, data.leaf_name, tips)
        stats = []
        for sign in (1, -1):
            scores = [
                _all_subsets(mapped.get(frozenset(node.leaf_names())), mode, sign)
                for node in clades
            ]
            stats.extend(sorted(scores, reverse=True)[k - 1] for k in sizes)
        values.append(stats)
    values = np.array(values)
    tolerance = 64 * len(data) * np.finfo(float).eps
    ranks = np.array([(values >= row - tolerance * row).sum(axis=0) for row in values])
    minima = ranks.min(axis=1)
    adjusted = [(minima <= rank).mean() for rank in ranks[0]]
    return values[0], ranks[0] / len(pool), adjusted, (minima == minima.min()).mean()


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("stratified,draws", [(False, 519), (True, 73)])
def test_joint_conditional_pool_against_exhaustive_copy_subsets(
    mode, stratified, draws
):
    tree = Tree(SPECIES)
    data = labels("ABCF" if stratified else "AC")
    pics = pd.concat([_panel(multiple=True), contrasts(genes=LOST, family="loss")])
    sizes = [1, 3] if stratified else [1, 2]
    result = scan(
        pics,
        data=data,
        tree=tree,
        responses="z,y",
        copy_aggregation=mode,
        min_support=1,
        support_sizes=sizes,
        strata="group" if stratified else None,
        seed=91,
        replicates=draws,
        planned_responses=4,
        alpha=0.8,
    )
    sampler = ConditionalBinaryNull(
        tree,
        data.leaf_name.tolist(),
        conditioning_strata=data.group.to_numpy() if stratified else None,
    )
    observed = data.fg.to_numpy()
    pool = np.vstack([observed, sampler.sample(observed, replicates=draws, seed=91)])
    assert len(np.unique(pool, axis=0)) < len(pool)
    assert result.summary.tree_id.tolist() == ["loss", "og1", "og1"]
    for row in result.summary.itertuples():
        part = pics[(pics.tree_id == row.tree_id) & (pics.trait == row.response)]
        components = result.components
        components = components[
            (components.tree_id == row.tree_id) & (components.response == row.response)
        ]
        stats, raw, adjusted, attainable = _oracle(tree, data, part, pool, sizes, mode)
        np.testing.assert_allclose(components.statistic, stats, rtol=1e-14, atol=0)
        np.testing.assert_array_equal(components.raw_p, raw)
        np.testing.assert_array_equal(components.calibrated_p, adjusted)
        assert row.min_p == min(raw) and row.p_global == min(adjusted)
        assert row.minimum_attainable_p == attainable
        assert row.pool_size == len(pool)
    ps = sorted([*result.summary.p_global, 1.0])
    for name, factor in [("p_bh", 1), ("p_by", 1 + 1 / 2 + 1 / 3 + 1 / 4)]:
        expected = [
            min(1, min(4 * factor * v / i for i, v in enumerate(ps, 1) if v >= p))
            for p in result.summary.p_global
        ]
        np.testing.assert_allclose(result.summary[name], expected)
    assert result.summary.catalog_reject.eq(result.summary.p_by <= 0.8).all()


@pytest.mark.parametrize("mode", MODES)
def test_missing_zero_and_cancelling_copies(mode):
    pics = pd.concat(
        [contrasts(genes=LOST, family="loss"), _panel(a=(9, -9, 0, 0, 0, 0))]
    )
    result = scan(pics, data=labels("AE"), copy_aggregation=mode, min_support=1)
    rows = result.clades.set_index(["tree_id", "descendant_taxa"])
    absent, zero = rows.loc["loss", "E"], rows.loc["og1", "E"]
    assert not absent.covered and absent.num_candidates == 0
    assert zero.covered and zero.num_candidates == 6
    for row in (absent, zero):
        assert row.positive_score == row.negative_score == 0
        assert row.num_positive_copies == row.num_negative_copies == 0
        assert row.positive_gene_clade_ids == row.negative_gene_clade_ids == ""
        assert not row.selected and not row.boundary
    opposed = rows.loc["og1", "A"]
    if mode == "mean":
        assert opposed.score == opposed.positive_score == opposed.negative_score == 0
        assert len(opposed.winning_gene_clade_ids.split(",")) == 6
    else:
        assert (
            opposed.positive_score
            == opposed.negative_score
            == pytest.approx(9 / math.sqrt(2))
        )
        assert opposed.num_positive_copies == opposed.num_negative_copies == 1
    assert result.components.query("k == 2").raw_p.eq(1).all()


def test_adaptive_search_continues_after_a_decrease_and_prefers_first_tied_size():
    for values, count, score in [
        ((10, 4, 4, 4, 0, 0), 4, 11),
        ((9, 3, 3, 3, 0, 0), 1, 9),
    ]:
        result = scan(_panel(a=values), copy_aggregation="adaptive")
        row = result.clades.set_index("descendant_taxa").loc["A"]
        assert row.num_positive_candidates == 4
        assert row.num_positive_copies == count
        assert row.positive_score == pytest.approx(score / math.sqrt(2))
        assert row.negative_score == row.num_negative_copies == 0


def _unit_variance_copies(values):
    """Each duplicated A/B split produces exactly the requested standardized PIC."""
    genes = ""
    y = {}
    for i, value in enumerate(values, 1):
        split = f"(A_{i}:0.5,B_{i}:0.5)"
        genes = f"({genes}:1,{split}:1)" if genes else split
        y[f"A_{i}"] = value
        y[f"B_{i}"] = 0
    return contrasts(genes=genes + ";", y=y)


@pytest.mark.parametrize("sign,direction", [(1, "positive"), (-1, "negative")])
@pytest.mark.parametrize("last,count", [(3, 2), (math.nextafter(3, math.inf), 8)])
def test_adaptive_exact_prefix_tie_and_nearby_winner(sign, direction, last, count):
    # 23/sqrt(2) == 46/sqrt(8). One step up in the last PIC breaks the tie
    # even though the two statistics still round to the same float.
    pics = _unit_variance_copies(sign * x for x in (13, 10, 4, 4, 4, 4, 4, last))
    result = scan(
        pics, data=labels("A"), copy_aggregation="adaptive", min_support=1, alpha=0.95
    )
    row = result.clades.iloc[0]
    selected = result.components.loc[result.components.selected]
    assert selected.direction.item() == direction
    assert selected.statistic.item() == row[f"{direction}_score"]
    assert selected.statistic.item() == pytest.approx(23 / math.sqrt(2))
    assert row[f"num_{direction}_copies"] == count
    assert selected.selected_copy_counts.item() == str(count)
    expected = _contributors(pics, "A", range(1, count + 1))
    for kind in ("gene", "lineage"):
        ids = ",".join(expected[f"{kind}_clade_id"])
        assert row[f"{direction}_{kind}_clade_ids"] == ids
        assert selected[f"selected_{kind}_clade_ids"].item() == ids


@pytest.mark.parametrize("sign,direction", [(1, "positive"), (-1, "negative")])
def test_adaptive_finite_maximum_at_float_limit(sign, direction):
    # The exact maximum is just below the limit and rounds up to it.
    pics = _unit_variance_copies([sign * 7.339051490861631e307] * 6)
    result = scan(pics, data=labels("A"), copy_aggregation="adaptive", min_support=1)
    assert result.clades[f"num_{direction}_copies"].item() == 6
    assert result.clades[f"{direction}_score"].item() == sys.float_info.max
    assert result.components.statistic.max() == sys.float_info.max


@pytest.mark.parametrize(
    "value",
    [
        math.ulp(0.0),
        sys.float_info.min - math.ulp(0.0),
        sys.float_info.min - 3 * math.ulp(0.0),
    ],
)
def test_adaptive_subnormal_and_midpoint_rounding(value):
    # Nine equal copies give 3 * value. The last two cases land exactly
    # halfway between adjacent floats, rounding down and up respectively.
    pics = _unit_variance_copies([value] * 9)
    result = scan(pics, data=labels("A"), copy_aggregation="adaptive", min_support=1)
    assert result.clades.num_positive_copies.item() == 9
    assert result.clades.positive_score.item() == 3 * value


@pytest.mark.parametrize("sign", [1, -1])
@pytest.mark.parametrize("second", [1.2423220123072924e308, 1.2423220123072922e308])
def test_adaptive_rejects_exact_overflow_before_rounding(sign, second):
    # Both maxima exceed the limit. The smaller one would round down to it.
    pics = _unit_variance_copies([sign * 1.3e308, sign * second])
    with pytest.raises(ValueError, match="Unrepresentable adaptive"):
        scan(pics, data=labels("A"), copy_aggregation="adaptive", min_support=1)


@pytest.mark.parametrize("mode", MODES)
def test_row_order_sister_order_and_orientation(mode):
    pics = _panel(multiple=True)
    before = pics.copy(deep=True)
    settings = dict(
        copy_aggregation=mode, min_support=1, responses="y,z", seed=27, alpha=0.99
    )
    result = scan(pics, data=labels("AC"), **settings)
    pd.testing.assert_frame_equal(pics, before)
    tree = Tree(SPECIES)
    for node in tree.traverse():
        if not node.is_leaf:
            node.swap_children()
    reordered = _panel(multiple=True, reverse=True).sample(frac=1, random_state=45)
    reordered["species_branch_id"] += 1000
    _assert_same(
        result, scan(reordered, tree=tree, data=labels("AC").iloc[::-1], **settings)
    )
    sisters = scan(pics, data=labels("BD"), **settings)
    for name in ("score", "gene_clade_ids", "lineage_clade_ids"):
        for a, b in (("positive", "negative"), ("negative", "positive")):
            np.testing.assert_array_equal(
                result.clades[f"{a}_{name}"], sisters.clades[f"{b}_{name}"]
            )
    if mode == "mean":
        np.testing.assert_array_equal(result.clades.score, -sisters.clades.score)


@pytest.mark.parametrize("mode", MODES)
def test_copy_units_preserve_ranks_and_membership(mode):
    original = _panel()
    settings = dict(copy_aggregation=mode, min_support=1, data=labels("AC"), alpha=0.9)
    result = scan(original, **settings)
    for factor in (1e-180, 1e140):
        pics = original.copy()
        for name in ("raw_contrast", "standardized_contrast", "ancestral_estimate"):
            pics[name] *= factor
        scaled = scan(pics, **settings)
        pd.testing.assert_frame_equal(result.summary, scaled.summary, check_exact=True)
        for frame, values in (
            (
                "clades",
                ["positive_score", "negative_score"]
                + (["score"] if mode == "mean" else []),
            ),
            ("components", ["statistic"]),
        ):
            old, new = getattr(result, frame), getattr(scaled, frame)
            pd.testing.assert_frame_equal(
                old.drop(columns=values), new.drop(columns=values), check_exact=True
            )
            np.testing.assert_allclose(
                old[values] * factor, new[values], rtol=1e-14, atol=0
            )


def test_large_finite_scores_normalize_before_overflow_and_fail_closed():
    pics = contrasts()
    ab = pics.species_event_taxa == "A,B"
    pics.loc[ab, "raw_contrast"] = math.sqrt(2) * 1e308
    pics.loc[ab, "standardized_contrast"] = 1e308
    with np.errstate(over="raise", invalid="raise"):
        for mode, expected in (("mean", 1e308), ("adaptive", math.sqrt(2) * 1e308)):
            result = scan(pics, copy_aggregation=mode, min_support=1)
            assert result.clades.positive_score.max() == pytest.approx(expected)
            assert np.isfinite(result.components.statistic).all()
        many = _panel()
        ab = many.species_event_taxa == "A,B"
        many.loc[ab, "raw_contrast"] = math.sqrt(2) * 1e308
        many.loc[ab, "standardized_contrast"] = 1e308
        # Even a currently unobserved split could appear in a simulated pattern.
        with pytest.raises(ValueError, match="adaptive"):
            scan(many, data=labels("CE"), copy_aggregation="adaptive")


def test_nonzero_mean_cannot_silently_underflow():
    pics = contrasts()
    pics.loc[
        pics.species_event_taxa == "A,B", ["raw_contrast", "standardized_contrast"]
    ] = [[0.0, 0.0], [math.ulp(0.0), math.ulp(0.0)]]
    with pytest.raises(ValueError, match="Unrepresentable mean"):
        scan(pics, copy_aggregation="mean")


@pytest.mark.parametrize("mode", MODES)
def test_workspace_limit_before_draws(mode):
    with pytest.raises(ValueError, match="workspace"):
        scan(contrasts(), copy_aggregation=mode, replicates=10**10)


@pytest.mark.parametrize("bad", ["", "median", "ADAPTIVE", 1, False, ["mean"]])
def test_reject_unknown_aggregation(bad):
    with pytest.raises(ValueError, match="copy_aggregation"):
        scan(contrasts(), copy_aggregation=bad)


@pytest.mark.parametrize("mode", ["branch-change", "clade-effect"])
def test_explicit_option_requires_reconciliation_in_api_and_cli(tmp_path, mode):
    tree, data = example()
    args = inputs(tmp_path)
    for aggregation in ("extreme", *MODES):
        with pytest.raises(ValueError, match="copy_aggregation.*reconciled"):
            regress_scan(
                tree,
                data,
                responses="y",
                foreground="fg",
                mode=mode,
                copy_aggregation=aggregation,
            )
        with pytest.raises(ValueError, match="copy-aggregation.*reconciled"):
            main([*args, "--mode", mode, "--copy-aggregation", aggregation])


@pytest.mark.integration
def test_cli_tables_alias_rejection_and_extreme_compatibility(tmp_path, capsys):
    args = _cli_inputs(tmp_path)
    files = bundle(tmp_path)
    args += options(files)
    assert main(args) == 0
    original = [path.read_bytes() for path in files.values()]
    assert main([*args, "--copy-aggregation", "extreme"]) == 0
    assert original == [path.read_bytes() for path in files.values()]
    assert all(b"copy_aggregation" not in table for table in original)
    assert (
        b"positive_score" not in original[2]
        and b"selected_copy_counts" not in original[1]
    )
    for method in MODES:
        assert main([*args, "--copy-aggregation", method]) == 0
        expected = scan(contrasts(family="001"), copy_aggregation=method)
        for path, frame in zip(
            files.values(),
            (expected.summary, expected.components, expected.clades),
            strict=True,
        ):
            assert path.read_text() == frame.to_csv(
                index=False, sep="\t", lineterminator="\n"
            )
    capsys.readouterr()
    assert main([*args, "--copy_aggregation", "mean"]) == 0
    assert "--copy-aggregation" in capsys.readouterr().err
    before = [path.read_bytes() for path in files.values()]
    with pytest.raises(SystemExit) as err:
        main([*args, "--copy-aggregation", "max"])
    assert err.value.code == 2
    assert before == [path.read_bytes() for path in files.values()]

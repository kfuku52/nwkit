"""Reconciled PICs from real producers, an independent draw oracle and I/O."""

import hashlib
import io
import json
import os

import numpy as np
import pandas as pd
import pytest
from ete4 import Tree

from nwkit.cli import main
from nwkit.conditional_binary import ConditionalBinaryNull
from nwkit.contrast import build_contrast_table
from nwkit.reconcile import build_reconciliation_table
from nwkit.regression_scan import regress_scan
from tests.test_regression_scan import brute_force, foreground_nodes
from tests.test_regression_scan_cli import (
    _inject_output_failure,
    bundle,
    digest,
    options,
)

SPECIES = "(((A:1,B:1):1,(C:1,D:1):1):1,(E:1,F:1):2);"
GENES = "((((A_1:1,B_1:1):1,(C_1:1,D_1:1):1):1,(E_1:1,F_1:1):2):1,(A_2:1,B_2:1):3);"
LOST = "((A_1:1,B_1:1):1,C_1:2);"
Y = dict(A_1=1, B_1=2, C_1=4, D_1=1, E_1=6, F_1=1, A_2=8, B_2=1)


def labels(positive="ACE"):
    return pd.DataFrame(
        dict(
            leaf_name=list("ABCDEF"),
            fg=[int(name in positive) for name in "ABCDEF"],
            group=[0, 0, 1, 0, 1, 1],
        )
    )


def contrasts(*, genes=GENES, family="og1", y=Y, reverse=False, multiple=False):
    gene = Tree(genes)
    species = Tree(SPECIES)
    if reverse:
        for tree in (gene, species):
            for node in tree.traverse():
                if not node.is_leaf:
                    node.swap_children()
    mapping = {name: name[0] for name in gene.leaf_names()}
    table = build_reconciliation_table(gene, species, mapping, tree_id=family)
    rec = table.set_index("gene_clade_id", drop=False).to_dict("index")
    values = {"y": {name: y[name] for name in mapping}}
    if multiple:
        values["z"] = {name: -(y[name] ** 2) for name in mapping}
    return build_contrast_table(
        gene,
        values,
        tree_id=family,
        reconciliation_by_id=rec,
        event_type="speciation",
        speciation_coverage="complete",
    )


def scan(pics, *, tree=None, data=None, **kwargs):
    kwargs = dict(
        dict(responses="y", foreground="fg", mode="reconciled", replicates=37), **kwargs
    )
    return regress_scan(
        Tree(SPECIES) if tree is None else tree,
        labels() if data is None else data,
        response_contrasts=pics,
        **kwargs,
    )


def _assert_same(first, second):
    for name in ("summary", "clades", "components"):
        pd.testing.assert_frame_equal(
            getattr(first, name), getattr(second, name), check_exact=True
        )


def _reference_scores(tree, data, tips, table):
    # Match by taxon sets and recompute each candidate in raw units.
    orientation = {}
    for row in table.itertuples():
        pic = row.raw_contrast / np.sqrt(row.contrast_variance)
        for names, value in (
            (row.numerator_species_clade_taxa, pic),
            (row.denominator_species_clade_taxa, -pic),
        ):
            orientation.setdefault(frozenset(names.split(",")), []).append(value)
    scores = []
    for node in foreground_nodes(tree, data.leaf_name, tips):
        candidates = orientation.get(frozenset(node.leaf_names()), [0.0])
        largest = max(map(abs, candidates))
        scores.append(
            0
            if largest in candidates and -largest in candidates
            else max(candidates, key=abs)
        )
    return scores


@pytest.mark.parametrize("stratified,draws", [(False, 531), (True, 67)])
def test_all_ranks_include_every_duplicate_and_uncovered_draw(stratified, draws):
    tree, data = Tree(SPECIES), labels("ABCF" if stratified else "ACE")
    pics = pd.concat([contrasts(genes=LOST, family="og2"), contrasts(multiple=True)])
    before = pics.copy(deep=True)
    result = scan(
        pics,
        data=data,
        tree=tree,
        responses="z,y",
        min_support=1,
        strata="group" if stratified else None,
        seed=32,
        replicates=draws,
        adjustment="bh",
        alpha=0.9,
        planned_responses=5,
    )
    pd.testing.assert_frame_equal(before, pics)
    observed = data.fg.to_numpy()
    sampler = ConditionalBinaryNull(
        tree,
        data.leaf_name.tolist(),
        conditioning_strata=data.group.to_numpy() if stratified else None,
    )
    pool = np.vstack([observed, sampler.sample(observed, replicates=draws, seed=32)])
    assert len(np.unique(pool, axis=0)) < len(pool)
    summary = result.summary
    assert list(zip(summary.tree_id, summary.response, strict=True)) == [
        ("og1", "z"),
        ("og1", "y"),
        ("og2", "y"),
    ]
    assert summary.num_covered_clades.tolist() == [3, 3, 0 if stratified else 1]
    assert summary.filter(regex="^pooled_").isna().all(axis=None)
    assert result.clades[["estimate", "scale", "df"]].isna().all(axis=None)
    assert summary.pool_size.eq(draws + 1).all()
    assert not summary.filter(regex="^pc_").columns.size
    for row in summary.itertuples():
        selected = pics[(pics.tree_id == row.tree_id) & (pics.trait == row.response)]
        components = result.components
        components = components[
            (components.tree_id == row.tree_id) & (components.response == row.response)
        ]
        scores = np.array(
            [_reference_scores(tree, data, tips, selected) for tips in pool]
        )
        if row.tree_id == "og2" and stratified:
            assert not scores[0].any()
            assert scores[1:].any() and (~scores[1:].any(axis=1)).any()
        stats, raw, adjusted, attainable = brute_force(scores, [1, 2, 3])
        np.testing.assert_allclose(components.statistic, stats, rtol=1e-14, atol=0)
        np.testing.assert_array_equal(components.raw_p, raw)
        np.testing.assert_array_equal(components.calibrated_p, adjusted)
        assert row.minimum_attainable_p == attainable
        assert row.min_p == min(raw) and row.p_global == min(adjusted)
        assert row.planned_responses == 5
    p = sorted([*summary.p_global, 1, 1])
    for col, factor in [("p_bh", 1), ("p_by", sum(1 / i for i in range(1, 6)))]:
        expected = [
            min(1, min(5 * factor * v / j for j, v in enumerate(p, 1) if v >= q))
            for q in summary.p_global
        ]
        np.testing.assert_allclose(summary[col], expected)
    assert (summary.catalog_reject == (summary.p_bh <= 0.9)).all()
    with pytest.raises(ValueError, match="planned_responses"):
        scan(pics, responses="z,y", planned_responses=2)
    assert scan(pics, responses="z,y").summary.planned_responses.eq(3).all()


def test_child_order_mixed_sister_and_paralog_winner_invariance():
    pics = contrasts(multiple=True)
    combined = scan(pics, responses="y,z")
    reordered = contrasts(reverse=True, multiple=True).sample(frac=1, random_state=11)
    reordered["species_branch_id"] += 100
    other = scan(
        reordered,
        tree=Tree("((F:1,E:1):2,((D:1,C:1):1,(B:1,A:1):1):1);"),
        data=labels().iloc[::-1],
        responses="y,z",
    )
    _assert_same(combined, other)
    a = combined.clades.query("response == 'y' and descendant_taxa == 'A'").iloc[0]
    winner = pics.query("trait == 'y' and descendant_taxa == 'A_2,B_2'").iloc[0]
    assert a.score == pytest.approx(7 / np.sqrt(2))
    assert a.num_candidates == 2 and a.covered and not a.opposite_sign_tie
    assert a.winning_gene_clade_ids == winner.gene_clade_id
    assert a.winning_lineage_clade_ids == winner.lineage_clade_id
    assert a.species_event_id == winner.species_event_id
    # AB is foreground even though its sister contains another positive tip C.
    mixed = scan(pics, data=labels("ABCF")).clades.set_index("descendant_taxa")
    assert set(mixed.index) == {"A,B", "C", "F"}
    assert mixed.loc["A,B", "score"] == pytest.approx((1.5 - 2.5) / np.sqrt(3))
    assert mixed.loc["F", "score"] == pytest.approx(-5 / np.sqrt(2))


def test_both_daughters_of_every_species_event_and_single_clade_diagnostic():
    pics = contrasts()
    for node in Tree(SPECIES).descendants():
        taxa = sorted(node.leaf_names())
        result = scan(pics, data=labels(taxa), min_support=1, replicates=3)
        row = result.clades.iloc[0]
        assert row.descendant_taxa == ",".join(taxa)
        assert row.num_candidates == (2 if taxa in (["A"], ["B"]) else 1)
        winner = pics[pics.gene_clade_id == row.winning_gene_clade_ids].iloc[0]
        assert row.species_event_id == winner.species_event_id
        sign = 1 if winner.numerator_species_clade_taxa == row.descendant_taxa else -1
        assert row.score == sign * winner.standardized_contrast


@pytest.mark.parametrize("opposite", [False, True])
def test_ties_are_auditable_and_cannot_supply_extra_support(opposite):
    pics = contrasts(y=dict(Y, A_1=-5 if opposite else 9))
    baseline = scan(pics, min_support=1)
    _assert_same(baseline, scan(pics.iloc[::-1], min_support=1))
    a = baseline.clades.set_index("descendant_taxa").loc["A"]
    tied = pics[pics.species_event_taxa == "A,B"].sort_values("gene_clade_id")
    assert a.winning_gene_clade_ids.split(",") == tied.gene_clade_id.tolist()
    assert a.winning_lineage_clade_ids.split(",") == tied.lineage_clade_id.tolist()
    assert a.opposite_sign_tie == opposite
    assert a.score == pytest.approx(0 if opposite else 7 / np.sqrt(2))
    assert a.covered and a.num_candidates == 2
    assert baseline.summary.num_covered_clades.item() == 3
    assert baseline.components.k.max() == 3
    if opposite:
        assert not a.selected and not a.boundary
        assert (baseline.components.query("k == 3").raw_p == 1).all()


def test_shuffled_family_peaks_match_direct_maximum_and_paired_ids():
    # Copies 1 and 2 tie. Copy 3 is close to 1 but outside the tolerance
    # of 2, so its opposite sign must not cancel the negative maximum.
    tol = 64 * 6 * np.finfo(float).eps
    y = dict(Y, A_1=-1 + 0.75 * tol, B_1=0, A_2=-1, B_2=0, A_3=1 - 1.5 * tol, B_3=0)
    many = contrasts(genes=f"({GENES[:-1]}:1,(A_3:1,B_3:1):4);", y=y, multiple=True)
    zeros = contrasts(family="og2", y=dict(Y, A_1=2, A_2=1))
    lost = contrasts(family="og3", genes=LOST)
    pics = pd.concat([lost, zeros, many])
    result = scan(pics.sample(frac=1, random_state=7), responses="z,y")
    _assert_same(result, scan(pics, responses="z,y"))
    assert result.summary.num_covered_clades.tolist() == [3, 3, 3, 1]
    for row in result.clades.itertuples():
        candidates = [
            r
            for r in pics.itertuples()
            if (r.tree_id, r.trait, r.numerator_species_clade_taxa)
            == (row.tree_id, row.response, row.descendant_taxa)
        ]
        assert row.num_candidates == len(candidates)
        assert row.covered == bool(candidates)
        peak = max((abs(r.standardized_contrast) for r in candidates), default=0)
        tied = sorted(
            (r.gene_clade_id, r.lineage_clade_id, r.standardized_contrast)
            for r in candidates
            if abs(r.standardized_contrast) >= peak - tol * peak
        )
        assert row.winning_gene_clade_ids == ",".join(g for g, _, _ in tied)
        assert row.winning_lineage_clade_ids == ",".join(lid for _, lid, _ in tied)
        signs = {np.sign(s) for _, _, s in tied}
        assert row.opposite_sign_tie == (signs == {-1, 1})
        assert row.score == (peak * signs.pop() if len(signs) == 1 else 0)


def test_losses_allow_zero_coverage_without_inventing_scores_or_fits():
    pics = contrasts(genes=LOST)
    assert pics.species_event_taxa.tolist() == ["A,B"]
    data = labels("CF")
    result = scan(pics, data=data, min_support=1, strata="group", replicates=55)
    row = result.summary.iloc[0]
    assert row.num_covered_clades == 0 and row.num_clades == 2
    assert not row.catalog_reject and row.p_global == 1 and row.pool_size == 56
    assert result.components.raw_p.eq(1).all()
    assert result.clades.score.eq(0).all()
    assert result.clades.num_candidates.eq(0).all()
    assert not result.clades.covered.any()
    assert result.clades.species_event_id.nunique() == 2
    assert result.clades.winning_gene_clade_ids.eq("").all()
    assert result.clades.winning_lineage_clade_ids.eq("").all()


def test_large_negative_pic_and_genuine_covered_zero():
    pics = contrasts(y=dict(Y, A_1=-8, E_1=1))
    rows = scan(pics).clades.set_index("descendant_taxa")
    assert rows.loc["A", "score"] == pytest.approx(-10 / np.sqrt(2))
    assert rows.loc["E", "score"] == 0 and rows.loc["E", "covered"]
    assert not rows.loc["E", "opposite_sign_tie"]
    assert rows.loc["E", "winning_gene_clade_ids"]


def test_duplication_within_one_species_is_not_an_extra_speciation_candidate():
    pics = contrasts(genes="(((A_1:1,A_2:1):1,B_1:2):1,(C_1:1,D_1:1):2);")
    a = scan(pics).clades.set_index("descendant_taxa").loc["A"]
    assert a.num_candidates == 1
    assert a.score == pytest.approx(((1 + 8) / 2 - 2) / np.sqrt(1.5 + 2))
    assert (
        a.winning_lineage_clade_ids
        == pics.query("node_class == 'root'").gene_clade_id.item()
    )
    broken = pics.copy()
    broken.loc[broken.node_class == "root", "lineage_clade_id"] = (
        a.winning_gene_clade_ids
    )
    with pytest.raises(ValueError, match="lineage"):
        scan(broken)


@pytest.mark.parametrize("factor", [1e-180, 1e140])
def test_trait_units_do_not_change_ranks_winners_or_membership(factor):
    pics = contrasts(multiple=True)
    settings = dict(
        min_support=1, responses="y,z", adjustment="bh", alpha=0.99, replicates=523
    )
    ordinary = scan(pics, **settings)
    assert ordinary.clades.selected.any() and ordinary.clades.boundary.any()
    for column in ["raw_contrast", "standardized_contrast", "ancestral_estimate"]:
        pics[column] *= factor
    scaled = scan(pics, **settings)
    pd.testing.assert_frame_equal(scaled.summary, ordinary.summary, check_exact=True)
    for attr, col in (("components", "statistic"), ("clades", "score")):
        old, new = getattr(ordinary, attr), getattr(scaled, attr)
        pd.testing.assert_frame_equal(
            old.drop(columns=col), new.drop(columns=col), check_exact=True
        )
        np.testing.assert_allclose(old[col] * factor, new[col], rtol=1e-14, atol=0)


@pytest.mark.parametrize(
    "column,bad",
    [
        ("tree_id", ""),
        ("tree_id", "  "),
        ("tree_id", None),
        ("trait", ""),
        ("gene_clade_id", "wrong"),
        ("lineage_clade_id", "branch-1"),
        ("branch_clade_id", "wrong"),
        ("species_event_id", "unknown"),
        ("species_numerator_event_id", "wrong"),
        ("species_denominator_event_id", "wrong"),
        ("numerator_clade_id", "wrong"),
        ("denominator_clade_id", "wrong"),
        ("event_type", "duplication"),
        ("event_status", "unresolved"),
        ("mapping_status", "unmapped"),
        ("eligible", "no"),
        ("coverage_status", "partial"),
        ("node_class", "leaf"),
        ("event_source", "species-overlap"),
        ("reason", "unmapped"),
        ("species_branch_id", ""),
        ("lineage_id", "-1"),
        ("descendant_taxa", "A_1,A_1"),
        ("num_taxa", "8"),
        ("numerator_taxa", "bad"),
        ("denominator_taxa", ""),
        ("species_event_taxa", "A,C"),
        ("num_species_event_taxa", "99"),
        ("descendant_species_taxa", "A,C"),
        ("num_descendant_species_taxa", "0"),
        ("numerator_species_clade_taxa", "A"),
        ("denominator_observed_species_taxa", "E"),
        ("num_numerator_observed_species_taxa", "0"),
        ("num_denominator_species_clade_taxa", "2.5"),
        ("denominator_species_coverage", "nan"),
        ("numerator_species_coverage", "0.5"),
        ("numerator_species_coverage", "0.99999999999999999999"),
        ("numerator_species_coverage", "unknown"),
        ("evolution_parameter", 0),
        ("evolution_parameter_name", "lambda"),
        ("branch_length_mode", "unit"),
        ("evolution_model", "independent"),
        ("standardized_contrast", 3.7),
        ("standardized_contrast", "inf"),
        ("contrast_variance", 0),
        ("contrast_variance", -1),
        ("raw_contrast", "NaN"),
        ("raw_contrast", ""),
        ("ancestral_estimate", "inf"),
    ],
)
def test_corrupted_selected_row_fails_instead_of_becoming_a_coverage_gap(column, bad):
    table = contrasts().astype(object)
    table.at[0, column] = bad
    with pytest.raises(ValueError):
        scan(table)


@pytest.mark.parametrize(
    "column",
    [
        "replicate_model",
        "sampling_variance",
        "evolutionary_variance",
        "min_n_biological",
    ],
)
def test_reject_even_zero_measurement_error_metadata(column):
    with pytest.raises(ValueError, match="unreplicated"):
        scan(contrasts().assign(**{column: 0}))


def test_schema_trait_selection_duplicates_and_missing_splits():
    table = contrasts(multiple=True)
    with pytest.raises(ValueError, match="DataFrame"):
        scan("bad")
    with pytest.raises(ValueError, match="unique headers"):
        scan(pd.concat([table, table[["branch_id"]]], axis=1))
    with pytest.raises(ValueError, match="direct"):
        scan(table.assign(transformed="yes"))
    with pytest.raises(ValueError, match="missing required"):
        scan(table.drop(columns="standardized_contrast"))
    with pytest.raises(ValueError, match="nonempty"):
        scan(table.iloc[:0])
    with pytest.raises(ValueError, match="absent"):
        scan(table, responses="y,absent")
    with pytest.raises(ValueError, match="distinct"):
        scan(table, responses="y,y")
    with pytest.raises(ValueError, match="duplicated"):
        scan(pd.concat([table, table.iloc[[0]]]))
    with pytest.raises(ValueError, match="Missing gene splits"):
        scan(table.iloc[1:], responses="y,z")
    different = table.copy()
    different.loc[0, "lineage_clade_id"] = table.loc[1, "lineage_clade_id"]
    with pytest.raises(ValueError, match="inconsistent mappings"):
        scan(different, responses="y,z")
    different = table.copy()
    different.loc[0, "contrast_variance"] *= 4
    different.loc[0, "standardized_contrast"] /= 2
    with pytest.raises(ValueError, match="variances"):
        scan(different, responses="y,z")
    _assert_same(scan(different, responses="z"), scan(table, responses="z"))
    # A coherent transform is still outside the permitted workflow.
    with pytest.raises(ValueError, match="original lengths"):
        scan(table.assign(branch_length_mode="unit"))
    with pytest.raises(ValueError, match="Brownian"):
        scan(
            table.assign(
                evolution_model="kappa",
                evolution_parameter_name="kappa",
                evolution_parameter=0.7,
            )
        )


def test_topology_and_cross_row_mapping_constraints():
    table = contrasts()
    other_topology = Tree("(((A:1,D:1):1,(C:1,B:1):1):1,(E:1,F:1):2);")
    with pytest.raises(ValueError, match="species"):
        scan(table, tree=other_topology)
    swapped = table.copy()
    a, b = "species_numerator_event_id", "species_denominator_event_id"
    swapped[[a, b]] = swapped[[b, a]]
    with pytest.raises(ValueError, match="orientation"):
        scan(swapped)
    repeated = table.copy()
    ab = repeated.species_event_taxa == "A,B"
    repeated.loc[ab, "lineage_clade_id"] = repeated.loc[ab, "lineage_clade_id"].iloc[0]
    with pytest.raises(ValueError, match="Repeated species event"):
        scan(repeated)
    broken = table.copy()
    cd = broken.species_event_taxa == "C,D"
    broken.loc[cd, "lineage_clade_id"] = broken.loc[cd, "gene_clade_id"]
    with pytest.raises(ValueError, match="lineage"):
        scan(broken)
    detached = table.copy()
    paralog = detached.descendant_taxa == "A_2,B_2"
    detached.loc[paralog, "lineage_clade_id"] = table.loc[
        cd, "numerator_clade_id"
    ].item()
    with pytest.raises(ValueError, match="ancestor"):
        scan(detached)
    # Both halves hash correctly, but these genes cannot belong to this parent.
    wrong_child = table.copy()
    cols = ["numerator_clade_id", "numerator_taxa"]
    wrong_child.loc[cd, cols] = table.loc[ab, cols].iloc[0].to_numpy()
    with pytest.raises(ValueError, match="partition"):
        scan(wrong_child)
    # Swap two complete gene daughters, preserving both hashes but breaking
    # their agreement with the exported descendant species events.
    misplaced = table.copy()
    above = table.species_event_taxa == "A,B,C,D"
    for suffix in ("taxa", "clade_id"):
        cols = [f"numerator_{suffix}", f"denominator_{suffix}"]
        misplaced.loc[above, cols] = table.loc[above, cols[::-1]].to_numpy()
    with pytest.raises(ValueError, match="nested gene split"):
        scan(misplaced)
    mixed = pd.concat([table, contrasts(genes="(A_1:1,B_3:1);", y=dict(Y, B_3=4))])
    with pytest.raises(ValueError, match="overlapping"):
        scan(mixed)


def test_nonrepresentable_and_inconsistent_tiny_contrasts_are_rejected():
    table = contrasts().astype(object)
    table.loc[0, ["raw_contrast", "standardized_contrast"]] = ["1e-500", "0"]
    with pytest.raises(ValueError, match="representable"):
        scan(table)
    table.loc[0, ["raw_contrast", "standardized_contrast"]] = ["1e-150", "0"]
    with pytest.raises(ValueError, match="Incoherent"):
        scan(table)
    table.loc[0, ["raw_contrast", "contrast_variance"]] = ["1e-300", "1e100"]
    with pytest.raises(ValueError, match="Incoherent"):
        scan(table)


def test_complete_coverage_requires_enough_genes_on_each_side():
    table = contrasts()
    # The single gene has a genuine hash, but cannot cover both A and B.
    parent = table.species_event_taxa == "A,B,C,D"
    cherry = table.descendant_taxa == "A_1,B_1"
    cols = ["numerator_clade_id", "numerator_taxa"]
    table.loc[parent, cols] = table.loc[cherry, cols].to_numpy()
    with pytest.raises(ValueError, match="Too few numerator genes"):
        scan(table)


def test_disjoint_gene_roots_require_distinct_family_ids():
    ab = contrasts(genes="(A_1:1,B_1:1);")
    cd = contrasts(genes="(C_1:1,D_1:1);")
    with pytest.raises(ValueError, match="Gene root"):
        scan(pd.concat([ab, cd]))
    distinct = scan(pd.concat([ab, cd.assign(tree_id="og2")]))
    assert distinct.summary.tree_id.tolist() == ["og1", "og2"]
    assert distinct.summary.num_covered_clades.tolist() == [1, 1]


@pytest.mark.parametrize(
    "kwargs,match",
    [
        (dict(covariates="x"), "covariates"),
        (dict(null_model="parametric-bootstrap"), "conditional-ctmc"),
        (dict(partial_conjunction=2), "clade-effect"),
        (dict(partial_method="hybrid"), "partial_conjunction"),
        (dict(mode="branch-change"), "response_contrasts"),
        (dict(mode="clade-effect"), "response_contrasts"),
        (dict(evolution_model="ou"), "brownian"),
        (dict(replicates=10**10), "workspace"),
    ],
)
def test_incompatible_options(kwargs, match):
    with pytest.raises(ValueError, match=match):
        scan(contrasts(), **kwargs)


def test_missing_contrasts_and_binary_strata_only():
    with pytest.raises(ValueError, match="response_contrasts"):
        scan(None)
    table = contrasts()
    data = labels()
    data["group"] = data.fg
    # Fixing all label assignments is valid. There is no nuisance regression.
    fixed = scan(table, data=data, strata="group")
    assert fixed.summary.p_global.item() == 1
    assert fixed.components.raw_p.eq(1).all()
    data["group"] = data.group.astype(str)
    data.at[1, "group"] = "1e-600"
    with pytest.raises(ValueError, match="binary"):
        scan(table, data=data, strata="group")


def _cli_inputs(tmp_path):
    species, gene, tips, traits, rec, pics = [
        tmp_path / name
        for name in (
            "species.nwk",
            "genes.nwk",
            "data.tsv",
            "traits.tsv",
            "rec.tsv",
            "pics.tsv",
        )
    ]
    species.write_text(SPECIES)
    gene.write_text(GENES)
    labels().to_csv(tips, sep="\t", index=False)
    pd.DataFrame({"leaf_name": list(Y), "y": list(Y.values())}).to_csv(
        traits, sep="\t", index=False
    )
    assert (
        main(
            [
                "reconcile",
                "-i",
                str(gene),
                "--species-tree",
                str(species),
                "--tree-id",
                "001",
                "--species-parser",
                "legacy",
                "--species-regex",
                "^[A-F]",
                "-o",
                str(rec),
            ]
        )
        is None
    )
    assert pd.read_csv(rec, sep="\t", dtype=str).tree_id.eq("001").all()
    assert (
        main(
            [
                "contrast",
                "-i",
                str(gene),
                "--trait",
                str(traits),
                "--columns",
                "y",
                "--event-type",
                "speciation",
                "--speciation-coverage",
                "complete",
                "--reconciliation",
                str(rec),
                "-o",
                str(pics),
            ]
        )
        is None
    )
    assert len(pd.read_csv(pics, sep="\t", dtype=str)) == 6
    return [
        "regress-scan",
        "--mode",
        "reconciled",
        "--tree",
        str(species),
        "--data",
        str(tips),
        "--responses",
        "y",
        "--foreground",
        "fg",
        "--replicates",
        "37",
        "--response-contrasts",
        str(pics),
    ]


@pytest.mark.integration
def test_cli_real_producers_three_outputs_and_audited_stdin(
    tmp_path, monkeypatch, capsys
):
    args = _cli_inputs(tmp_path)
    files, audit = bundle(tmp_path), tmp_path / "scan.jsonl"
    assert main([*args, *options(files), "--audit", str(audit)]) == 0
    expected = scan(contrasts(family="001"))
    for file, frame in zip(
        files.values(),
        (expected.summary, expected.components, expected.clades),
        strict=True,
    ):
        assert file.read_text() == frame.to_csv(
            sep="\t", index=False, lineterminator="\n"
        )
        assert pd.read_csv(file, sep="\t", dtype=str).tree_id.eq("001").all()
    record = json.loads(audit.read_text())
    assert record["primary_input"]["first_tree_tip_count"] == 6
    assert {r["argument"]: r["sha256"] for r in record["inputs"]} == {
        key: digest(tmp_path / name)
        for key, name in [
            ("data", "data.tsv"),
            ("tree", "species.nwk"),
            ("response_contrasts", "pics.tsv"),
        ]
    }
    assert {r["argument"]: r["sha256"] for r in record["outputs"]} == {
        key.replace("-", "_"): digest(path) for key, path in files.items()
    }
    capsys.readouterr()
    text = "\ufeff" + (tmp_path / "pics.tsv").read_text()
    monkeypatch.setattr("sys.stdin", io.StringIO(text))
    assert main([*args[:-1], "-", "--audit", str(audit)]) == 0
    assert capsys.readouterr().out == files["outfile"].read_text()
    last = json.loads(audit.read_text().splitlines()[-1])
    assert last["stdin"]["argument"] == "response_contrasts"
    assert last["stdin"]["sha256"] == hashlib.sha256(text.encode()).hexdigest()


@pytest.mark.integration
def test_cli_contrast_path_protection_and_option_failures(tmp_path):
    args = _cli_inputs(tmp_path)
    alias = tmp_path / "alias.tsv"
    os.link(args[-1], alias)
    original = alias.read_bytes()
    for option in ("--outfile", "--components-out", "--clades-out", "--audit"):
        with pytest.raises(ValueError, match="overwrite input|distinct from input"):
            main([*args, option, str(alias)])
    assert alias.read_bytes() == original
    for other in ("--data", "--tree"):
        with pytest.raises(ValueError, match="STDIN"):
            main([*args[:-1], "-", other, "-"])
    with pytest.raises(ValueError, match="response-contrasts"):
        main(args[:-2])
    for extra in (
        ["--covariates", "group"],
        ["--mode", "branch-change"],
        ["--null-model", "parametric-bootstrap"],
        ["--partial-conjunction", "2"],
    ):
        with pytest.raises(ValueError):
            main([*args, *extra])
    files = bundle(tmp_path)
    alias.write_bytes(original.replace(b"\tcomplete\t", b"\tpartial\t", 1))
    with pytest.raises(ValueError, match="complete"):
        main([*args, *options(files)])
    assert not any(path.exists() for path in files.values())


@pytest.mark.integration
@pytest.mark.parametrize("failure", ["serialize", "install", "stdout"])
def test_cli_reconciled_transaction_rolls_back(tmp_path, monkeypatch, failure):
    args = _cli_inputs(tmp_path)
    files, audit = bundle(tmp_path), tmp_path / "scan.jsonl"
    if failure == "stdout":
        files.pop("outfile")
    files["clades-out"].write_text("previous")
    before = {p: p.read_bytes() for p in tmp_path.iterdir()}
    _inject_output_failure(monkeypatch, failure, files)
    with pytest.raises(OSError, match="injected"):
        main([*args, *options(files), "--audit", str(audit)])
    assert before == {p: p.read_bytes() for p in tmp_path.iterdir() if p != audit}
    record = json.loads(audit.read_text())
    assert record["status"] == "error" and record["outputs"] == []
    assert len(record["planned_outputs"]) == len(files)

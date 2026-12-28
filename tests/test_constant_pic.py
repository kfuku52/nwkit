import math
from sys import float_info

import numpy as np
import pytest
from ete4 import Tree

from nwkit.contrast import build_contrast_table, calculate_contrasts
from nwkit.reconcile import build_reconciliation_table
from nwkit.regress import fit_reconciled_pgls

NEWICK = "(((A:0.1,B:0.1):0.1,C:4.0):1,D:1);"


@pytest.mark.parametrize("value", [1.0, -3.25, math.ulp(0.0)])
def test_constant_brownian_pic_is_exact(value):
    table = build_contrast_table(
        Tree(NEWICK, parser=1), {"x": dict.fromkeys("ABCD", value)}
    )

    assert (table["ancestral_estimate"] == value).all()
    assert (table["raw_contrast"] == 0.0).all()
    assert (table["standardized_contrast"] == 0.0).all()
    assert table.set_index("descendant_taxa")[
        "contrast_variance"
    ].to_dict() == pytest.approx({"A,B": 0.2, "A,B,C": 4.15, "A,B,C,D": 2 + 12 / 83})


def test_equal_daughters_preserve_a_one_step_difference_above_them():
    tree = Tree(NEWICK, parser=1)
    d = math.nextafter(1.0, 0.0)
    rows = calculate_contrasts(tree, {"A": 0.0, "B": 2.0, "C": 1.0, "D": d})

    # A and B differ, but their estimate is exactly equal to C.
    assert rows[tree.common_ancestor(["A", "B", "C"])]["ancestral_estimate"] == 1.0
    assert rows[tree]["raw_contrast"] == 1.0 - d
    assert rows[tree]["standardized_contrast"] == (1.0 - d) / math.sqrt(
        rows[tree]["contrast_variance"]
    )


def test_equal_finite_daughters_cannot_overflow_their_mean():
    tree = Tree("((A:0.1,B:4.0):1,C:1);", parser=1)
    rows = calculate_contrasts(
        tree, {"A": float_info.max, "B": float_info.max, "C": 0.0}
    )
    assert rows[tree]["raw_contrast"] == float_info.max


@pytest.fixture
def reconciled_trees():
    species = Tree(NEWICK, parser=1)
    gene = species.copy()
    records = build_reconciliation_table(
        gene, species, {name: name for name in "ABCD"}, tree_id="family"
    )
    return (
        gene,
        species,
        records.set_index("gene_clade_id", drop=False).to_dict("index"),
    )


def test_equal_daughters_keep_reconciled_sampling_covariance(reconciled_trees):
    gene, _, records = reconciled_trees
    variances = [1.0, 2.0, 3.0, 4.0]
    table, sidecar = build_contrast_table(
        gene,
        {"x": dict.fromkeys("ABCD", 1.0)},
        reconciliation_by_id=records,
        event_type="speciation",
        sampling_covariance_by_trait={"x": variances},
        replicate_model_by_trait={"x": "known-se"},
        return_sampling_covariance=True,
    )

    assert table["descendant_taxa"].tolist() == ["A,B,C,D", "A,B,C", "A,B"]
    assert (table["raw_contrast"] == 0.0).all()
    assert (table["ancestral_estimate"] == 1.0).all()
    loadings = np.array(
        [[40 / 83, 40 / 83, 3 / 83, -1], [0.5, 0.5, -1, 0], [1, -1, 0, 0]]
    )
    expected = loadings @ np.diag(variances) @ loadings.T
    np.testing.assert_allclose(
        table["sampling_variance"].astype(float), expected.diagonal()
    )
    np.testing.assert_allclose(
        sidecar["sampling_covariance"], expected[np.triu_indices(3)]
    )


def test_single_predictor_fit_rejects_only_the_exactly_constant_trait(reconciled_trees):
    gene, species, records = reconciled_trees
    response = build_contrast_table(
        gene,
        {"y": {"A": 2, "B": 5, "C": 7, "D": 8}},
        reconciliation_by_id=records,
        event_type="speciation",
        tree_id="family",
    )
    values = dict.fromkeys("ABCD", 1.0)
    predictor = build_contrast_table(species, {"x": values}, tree_id="species")
    with pytest.raises(ValueError, match="predictor matrix is rank deficient"):
        fit_reconciled_pgls(response, predictor, ["y"], ["x"])

    values["D"] = math.nextafter(1.0, 0.0)
    predictor = build_contrast_table(species, {"x": values}, tree_id="species")
    fit = fit_reconciled_pgls(response, predictor, ["y"], ["x"])
    assert fit["matrix_rank"].tolist() == [1]

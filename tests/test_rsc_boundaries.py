"""Small tree-to-fit references for reconciled speciation contrasts."""

import numpy as np
import pytest
from ete4 import Tree

from nwkit.contrast import build_contrast_table
from nwkit.reconcile import build_reconciliation_table
from nwkit.regress import fit_reconciled_pgls


@pytest.mark.parametrize("reml", [False, True])
@pytest.mark.parametrize("estimand", ["event-average", "common"])
def test_discordant_short_paralogs_use_the_single_scale_likelihood(reml, estimand):
    species = Tree("((D:1,C:1):1,(B:1,A:1):1);", parser=1)
    gene = Tree(
        "(((A1:5e-11,B1:5e-11):1,(B2:5e-11,A2:5e-11):1):1,(C1:1,D1:1):1);",
        parser=1,
    )
    reconciliation = build_reconciliation_table(
        gene, species, {name: name[0] for name in gene.leaf_names()}, tree_id="family"
    )
    records = {r["gene_clade_id"]: r for r in reconciliation.to_dict("records")}
    # The annotated and dated trees need not have the same child order.
    for node in gene.traverse():
        if not node.is_leaf:
            node.reverse_children()
    response = build_contrast_table(
        gene,
        {"y": {"A1": 4, "B1": 2, "A2": 5, "B2": 1, "C1": 3, "D1": -3}},
        reconciliation_by_id=records,
        event_type="speciation",
        tree_id="family",
    )
    predictor = build_contrast_table(
        species, {"x": {"A": 2, "B": 1, "C": 1, "D": -1}}, tree_id="species"
    )
    result = fit_reconciled_pgls(
        response, predictor, ["y"], ["x"], reml=reml, regression_estimand=estimand
    ).iloc[0]

    # Two AB contrasts, one CD contrast and the root. The duplication
    # contributes to the root's ancestral variance but supplies no fit row.
    x = np.array([1.0, 1.0, 2.0, 1.5])
    y = np.array([2.0, 4.0, 6.0, 3.0])
    q = np.array([1e-10, 1e-10, 2.0, 3.0 + 1.25e-11])
    information = (x / q) @ x
    gls = (x / q) @ y / information
    df = len(y) - int(reml)
    rate = np.sum((y - gls * x) ** 2 / q) / df
    logdet = np.log(q).sum() + np.log(information) * int(reml)
    expected_ll = -0.5 * (df * (np.log(2 * np.pi * rate) + 1) + logdet)
    weights = 1 / q if estimand == "common" else np.array([0.5, 0.5, 1.0, 1.0])
    operator = weights * x / (weights @ x**2)
    assert (result.n_gene_contrasts, result.n_species_events) == (4, 3)
    assert result.coefficient == pytest.approx(operator @ y)
    assert result.evolutionary_rate == pytest.approx(rate)
    assert result.standard_error == pytest.approx(np.sqrt(rate * (operator**2 @ q)))
    assert result.log_likelihood == pytest.approx(expected_ll)
    assert result.boundary_warning == "no"

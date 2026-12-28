"""Full-tree attribution, explicit gain hypotheses and prospective power."""

import math

import numpy as np
import pandas as pd
import pytest
from ete4 import Tree
from scipy.stats import f, ncf

from nwkit.clade_index import CladeIndex
from nwkit.rooting_state import set_rooting_info
from nwkit.rsc_groups import group_slopes, positive_clades, sampling_plan
from nwkit.speciation_support import rsc_design_rows
from tests.test_rsc_matched import SPECIES, _tables

STATES = dict(A=1, B=0, C=0, D=1, E=0)


def _design(policy="matched"):
    genes, species, options = _tables()
    if policy != "matched":
        options = dict(coverage_policy=policy)
    rows = rsc_design_rows(genes, species, "y", "x", **options)
    event = species.set_index("descendant_taxa").branch_clade_id
    return rows, Tree(SPECIES, parser=1), event


def test_maximal_extant_clades_are_stable_and_include_singletons():
    tree = Tree(SPECIES, parser=1)
    groups = positive_clades(tree, dict(STATES, B=1))
    assert set(groups.values()) == {frozenset("AB"), frozenset("D")}
    ids = CladeIndex(tree)
    assert groups[ids.clade_id_for_node(tree["D"])] == {"D"}
    tree.reverse_children()
    assert groups == positive_clades(tree, dict(STATES, B=1))
    assert list(positive_clades(tree, dict.fromkeys(STATES, 1)).values()) == [
        set(STATES)
    ]
    assert positive_clades(tree, dict.fromkeys(STATES, 0)) == {}


def test_group_attribution_includes_whole_partial_events_and_removes_mixed_ancestors():
    rows, tree, event = _design()
    summary = group_slopes(rows, tree, STATES)
    assert set(summary.group_type) == {"extant-clade"}
    assert len(summary) == 4
    a = summary[summary.tips == ("A",)].set_index("mode")
    # The B2,C2 copy misses A. Its full ABC event still belongs with A.
    own = a.loc["group-only"]
    assert own.event_ids == (event["A,B,C"],)
    assert own.n_gene_contrasts == 2
    assert own.n_species_events == own.n_contributing_events == 1
    assert own.n_contributing_lineages == 2
    assert own.coefficient == pytest.approx(64 / 96.5)
    assert own.sign == 1 and own.status == "estimable"
    omit = a.loc["omit-group"]
    assert omit.event_ids == (event["D,E"],)
    assert omit.coefficient == pytest.approx(8 / 16)
    assert omit.design_share_lost == pytest.approx((10 + 96.5) / 122.5)
    assert all(event["A,B,C,D,E"] not in ids for ids in summary.event_ids)
    assert set(summary.coefficient) == {64 / 96.5, 8 / 16}


@pytest.mark.parametrize("policy", ["complete", "any", "matched"])
def test_single_hypothesis_combines_non_sisters_and_exposes_loss(policy):
    rows, tree, _ = _design(policy)
    result = group_slopes(rows, tree, STATES, gains={"proposal": {"A", "D"}})
    assert set(result.group_type) == {"hypothesized-gain"}
    own, omit = result.itertuples(index=False)
    assert own.group == "proposal"
    assert own.n_gene_contrasts == len(rows)
    weights = 1 / rows.species_event_id.map(rows.species_event_id.value_counts())
    assert own.coefficient == pytest.approx(
        (weights * rows.x * rows.y).sum() / (weights * rows.x**2).sum()
    )
    assert own.design_share_lost == 0
    assert omit.status == "no-events"
    assert omit.n_gene_contrasts == omit.n_contributing_events == 0
    assert omit.design_share_lost == 1
    assert pd.isna(omit.coefficient) and pd.isna(omit.sign)


def test_no_variation_and_signed_slopes():
    rows, tree, event = _design()
    rows.loc[rows.species_event_id == event["D,E"], "x"] = 0
    rows["y"] *= -1
    result = group_slopes(rows, tree, STATES, gains={"a": ["A"], "d": ["D"]})
    own, omit = result[result.group == "a"].itertuples(index=False)
    assert own.sign == -1
    assert omit.n_gene_contrasts == 2 and omit.status == "no-variation"
    assert omit.design_share_lost == 1 and pd.isna(omit.sign)
    null = group_slopes(rows.assign(y=0), tree, STATES)
    assert set(null.sign.dropna()) == {0}
    zero = group_slopes(rows.assign(x=0), tree, STATES)
    assert zero.design_share_lost.isna().all() and zero.coefficient.isna().all()


@pytest.mark.parametrize(
    "bad",
    [
        {},
        {"a": ["A"]},
        {"a": ["A", "D"], "b": ["A"]},
        {"": ["A", "D"]},
        {"a": ["A", "D", "B"]},
        {"a": ["A", "D", "F"]},
        {"a": "AD"},
        {"a": ["A", "A", "D"]},
        {"a": ["A", "D"], "b": []},
    ],
)
def test_bad_gain_partitions(bad):
    rows, tree, _ = _design()
    with pytest.raises(ValueError):
        group_slopes(rows, tree, STATES, gains=bad)


def test_binary_tree_and_event_checks():
    rows, tree, _ = _design()
    for states in (
        {"A": 1},
        dict(STATES, F=0),
        dict(STATES, E=2),
        dict(STATES, B=np.nan),
    ):
        with pytest.raises(ValueError):
            positive_clades(tree, states)
    for nwk in ("(A,B,C,D,E);", "(((A,B,C),D),E);", "((A,A),(C,D));"):
        with pytest.raises(ValueError):
            positive_clades(Tree(nwk, parser=1), STATES)
    with pytest.raises(ValueError, match="species tree"):
        group_slopes(rows, Tree("((A,B),(C,(D,E)));", parser=1), STATES)
    with pytest.raises(ValueError, match="daughter"):
        group_slopes(rows.assign(species_denominator_event_id="wrong"), tree, STATES)
    with pytest.raises(ValueError, match="positive"):
        group_slopes(rows, tree, dict.fromkeys(STATES, 0))
    set_rooting_info(tree, False)
    with pytest.raises(ValueError, match="rooted"):
        positive_clades(tree, STATES)


def test_pair_power_against_noncentral_f_and_limits():
    scenarios = [(2, 1, 2), (7, 1, 2), (7, 8, 2), (7, 100000, 2), (7, 1, 0)]

    def plan(signal):
        return sampling_plan(
            scenarios, signal=signal, pair_variance=4, tip_variance=3, alpha=0.1
        )

    result = plan(-2)
    np.testing.assert_allclose(result.power, plan(2).power)
    np.testing.assert_allclose(plan(0).power, 0.1)
    for row, (pairs, r, distance) in zip(result.itertuples(), scenarios, strict=True):
        assert row.degrees_of_freedom == pairs - 1
        se = math.sqrt((4 + 6 * distance / r) / pairs)
        assert row.standard_error == pytest.approx(se)
        critical = f.ppf(0.9, 1, pairs - 1)
        assert row.power == pytest.approx(ncf.sf(critical, 1, pairs - 1, 4 / se**2))
    assert result.power.is_monotonic_increasing
    assert result.standard_error.iat[-1] == pytest.approx(math.sqrt(4 / 7))


@pytest.mark.parametrize(
    "bad",
    [
        dict(scenarios=[]),
        dict(scenarios=[(1, 1, 1)]),
        dict(scenarios=[(2.1, 1, 1)]),
        dict(scenarios=[(2, 0, 2)]),
        dict(scenarios=[(2, 2, -1)]),
        dict(scenarios=[(2, True, 2)]),
        dict(signal=math.inf),
        dict(alpha=1),
        dict(pair_variance=-1),
        dict(tip_variance=math.nan),
        dict(pair_variance=0, tip_variance=0),
    ],
)
def test_bad_plans(bad):
    inputs = dict(scenarios=[(2, 2, 1)], signal=1, pair_variance=2, tip_variance=1)
    with pytest.raises(ValueError):
        sampling_plan(**(inputs | bad))

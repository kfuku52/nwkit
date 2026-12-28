"""Matched RSC references with gene loss on different paralog lineages."""

import io
from fractions import Fraction

import numpy as np
import pandas as pd
import pytest
from ete4 import Tree

from nwkit.contrast import build_contrast_table
from nwkit.reconcile import build_reconciliation_table
from nwkit.regress import fit_reconciled_pgls
from nwkit.rooting_state import set_rooting_info
from nwkit.rsc_matched import MatchedPredictor
from nwkit.speciation_support import diagnose_rsc_support, rsc_design_rows
from tests.test_regress import _sampling_covariance_table

SPECIES = "(((A:1,B:2):3,C:2):2,(D:1,E:3):4);"
GENES = "(((A1:1,C1:1):1,(D1:1,E1:1):1):1,((B2:1,C2:1):1,(D2:1,E2:1):1):1);"
X = dict(A=12, B=-7, C=0, D=3, E=-1)
Y = dict(A1=8, C1=2, D1=1, E1=3, B2=-2, C2=6, D2=7, E2=1)


def _tables(values=X, *, complete=False, reorder=False, quoted=False):
    tree = Tree(SPECIES, parser=1)
    gene = Tree(SPECIES if complete else GENES, parser=1)
    response = dict(zip("ABCDE", [4, 1, -2, 7, 3], strict=True)) if complete else Y
    mapping = {name: name[0] for name in gene.leaf_names()}
    if quoted:
        tree["A"].name = "A,one"
        mapping["A1"] = "A,one"
        values = {"A,one" if k == "A" else k: v for k, v in values.items()}
    reconciliation = build_reconciliation_table(gene, tree, mapping, tree_id="family")
    species = build_contrast_table(tree, {"x": values}, tree_id="species")
    if reorder:
        for t in (tree, gene):
            for node in t.traverse():
                if not node.is_leaf:
                    node.reverse_children()
    genes = build_contrast_table(
        gene,
        {"y": response},
        tree_id="family",
        reconciliation_by_id={
            r["gene_clade_id"]: r for r in reconciliation.to_dict("records")
        },
        event_type="speciation",
        speciation_coverage="any",
    )
    options = dict(
        coverage_policy="matched", matched_predictor=MatchedPredictor(tree, values)
    )
    return genes, species, options


@pytest.mark.parametrize("d", [1.0, 1.0000000000000002])
@pytest.mark.parametrize("scale", [1.0, 1e-200, 1e200])
def test_partial_contrast_rounds_only_after_subtracting_means(d, scale):
    tree = Tree(f"(((A:0.5,E:1):0.5,B:1):1,(C:1,D:{d}):1);", parser=1)
    x = dict(A=scale, E=scale, C=scale, B=0, D=0)
    design = MatchedPredictor(tree, x)
    expected = float(
        Fraction(scale) * (Fraction(1, 2) - Fraction(d) / (1 + Fraction(d)))
    )
    assert design.contrast({"A", "B"}, {"C", "D"}) == expected
    assert design.contrast({"C", "D"}, {"A", "B"}) == -expected
    assert (expected < 0) == (d > 1)

    # An intact event must still match the original full-tree PIC table.
    species = build_contrast_table(tree, {"x": x}, tree_id="species")
    root = species[species.num_taxa == 5].iloc[0]
    assert design.contrast({"A", "B", "E"}, {"C", "D"}) == root.raw_contrast


@pytest.mark.parametrize(
    ("a", "p", "b", "c", "q", "d"),
    [
        (0.1, 0.7, 0.8, 0.6, 0.7, 1.3),  # Rounded means reverse the sign.
        (0.1, 0.1, 0.2, 0.1, 0.3, 0.4),  # Rounded means hide a nonzero contrast.
        (0.1, 0.1, 0.5, 0.2, 0.4, 1.5),  # Equal ratios look different.
    ],
)
def test_two_partial_daughters_use_exact_unary_paths(a, p, b, c, q, d):
    tree = Tree(f"(((A:{a},E:1):{p},B:{b}):1,((C:{c},F:1):{q},D:{d}):1);", parser=1)
    x = dict(A=1, C=1, B=0, D=0, E=0, F=0)
    design = MatchedPredictor(tree, x)
    # Build the reference from the input floats, including both unary edges.
    va, vp, vb, vc, vq, vd = map(Fraction, (a, p, b, c, q, d))
    expected = float(vb / (va + vp + vb) - vd / (vc + vq + vd))
    assert design.contrast({"A", "B"}, {"C", "D"}) == expected
    assert design.contrast({"C", "D"}, {"A", "B"}) == -expected


def test_partial_replay_handles_deep_paths_and_signed_cancellation():
    tree = Tree("((A:1,B:1101):1,(C:1,D:1.0000000000000002):1);", parser=1)
    node = tree["A"]
    for i in range(1100):
        node.name = ""
        node.add_child(name=f"missing{i}", dist=1)
        node = node.add_child(name="A", dist=1)
    x = dict.fromkeys(tree.leaf_names(), 0)
    x.update(A=1, B=-1, C=1, D=-1)
    design = MatchedPredictor(tree, x)
    # After loss, A and B have equal path lengths and mean zero.
    d = Fraction(tree["D"].dist)
    assert design.contrast({"A", "B"}, {"C", "D"}) == float((1 - d) / (1 + d))


def test_matched_rows_retain_difference_between_exact_and_rounded_thirds():
    genes, species, options = _tables(dict(A=1, B=0, C=0, D=0, E=4 / 3))
    root = genes[genes.descendant_taxa == "A1,C1,D1,E1"]
    rows = rsc_design_rows(root, species, "y", "x", **options)
    assert rows.x.iat[0] == float(Fraction(1, 3) - Fraction(4 / 3) / 4) > 0
    support = diagnose_rsc_support(root, species, "y", "x", **options)
    assert support.n_contributing_events.iat[0] == 1


@pytest.mark.parametrize("reorder", [False, True])
def test_unary_paths_and_oppositely_signed_copies_use_original_events(reorder):
    genes, species, options = _tables(reorder=reorder)
    # A alone retains 1+3 before meeting C:2. For B alone this is 2+3.
    # D:E has estimate (3*3 - 1)/4 = 2. Full ABC has estimate 2.
    design = options["matched_predictor"]
    assert design.contrast({"A", "C"}, {"D", "E"}) == pytest.approx(2)
    assert design.contrast({"B", "C"}, {"D", "E"}) == pytest.approx(-4)
    assert design.contrast({"D", "E"}, {"B", "C"}) == pytest.approx(4)
    rows = rsc_design_rows(genes, species, "y", "x", **options)
    indexed = rows.set_index("gene_clade_id").loc[genes.gene_clade_id]
    for key in ("species_event_id", "lineage_clade_id"):
        assert indexed[key].tolist() == genes[key].tolist()
    reference = {
        "A1,C1,D1,E1": (2, 3, 3),
        "B2,C2,D2,E2": (-4, -2, 3),
        "A1,C1": (12, 6, 2),
        "B2,C2": (-7, -8, 2),
        "D1,E1": (4, -2, 2),
        "D2,E2": (4, 6, 2),
    }
    expected = np.array([reference[key] for key in genes.descendant_taxa])
    np.testing.assert_allclose(indexed[["x", "y", "q"]], expected)
    for side in ("numerator", "denominator"):
        col = f"{side}_observed_species_taxa"
        assert indexed[col].tolist() == [frozenset(s.split(",")) for s in genes[col]]
    result, effects, states, details = fit_reconciled_pgls(
        genes,
        species,
        ["y"],
        ["x"],
        **options,
        return_support=True,
        return_random_effects=True,
        return_fit_state=True,
        event_random_effect="yes",
        lineage_random_slope="yes",
    )
    fit = result.iloc[0]
    assert (fit.n_gene_contrasts, fit.n_species_events, fit.n_lineages) == (6, 3, 2)
    assert fit.coverage_policy == "matched" and fit.estimand == "event-average"
    np.testing.assert_allclose(states[("family", "y")]["design"][:, 0], expected[:, 0])
    for kind, key in (
        ("species_event", "species_event_id"),
        ("lineage_slope", "lineage_clade_id"),
    ):
        counts = (
            effects[effects.effect_type == kind].set_index("group_id").n_observations
        )
        assert counts.to_dict() == genes[key].value_counts().to_dict()
    event = species.set_index("descendant_taxa").branch_clade_id
    # Per-event (mean x^2, mean xy) are (10,7), (96.5,64), (16,8).
    assert fit.coefficient == pytest.approx(79 / 122.5)
    support = details.iloc[0]
    assert support.n_contributing_lineages == 2
    assert support.coefficient == pytest.approx(fit.coefficient)
    assert support.max_share_event_id == event["A,B,C"]
    assert support.support_warnings == ["majority-design-share"]
    assert support.max_design_share == pytest.approx(96.5 / 122.5)
    assert support.effective_design_events == pytest.approx(
        122.5**2 / (10**2 + 96.5**2 + 16**2)
    )
    assert support.leave_one_event_out == pytest.approx(
        {
            event["A,B,C,D,E"]: 72 / 112.5,
            event["A,B,C"]: 15 / 26,
            event["D,E"]: 71 / 106.5,
        }
    )
    for omitted, beta in support.leave_one_event_out.items():
        retained = genes[genes.species_event_id != omitted]
        refit = fit_reconciled_pgls(
            retained, species, ["y"], ["x"], model="replicate-reml", **options
        )
        assert beta == pytest.approx(refit.coefficient.iat[0])
    pd.testing.assert_frame_equal(
        details,
        diagnose_rsc_support(genes, species, "y", "x", **options, include_details=True),
    )


def test_unequal_copies_and_correlated_response_errors_use_event_operator():
    genes, species, options = _tables()
    genes = genes[genes.descendant_taxa != "D2,E2"].iloc[::-1]
    sampling = 0.2 * np.eye(len(genes)) + 0.03
    genes = genes.assign(sampling_variance=0.23)
    with pytest.raises(ValueError, match="sampling-covariance"):
        fit_reconciled_pgls(genes, species, ["y"], ["x"], **options)
    fit = fit_reconciled_pgls(
        genes,
        species,
        ["y"],
        ["x"],
        **options,
        model="replicate-reml",
        response_sampling_covariance=_sampling_covariance_table(genes, sampling),
    ).iloc[0]
    rows = rsc_design_rows(genes, species, "y", "x", **options)
    x = rows.x.to_numpy()
    weights = np.where(genes.species_event_taxa == "D,E", 1, 0.5)
    operator = weights * x / (weights @ x**2)
    covariance = sampling + fit.evolutionary_rate * np.diag(rows.q)
    assert fit.coefficient == pytest.approx(63 / 122.5)
    assert fit.standard_error**2 == pytest.approx(operator @ covariance @ operator)
    assert fit.mean_sampling_variance == pytest.approx(0.23)


def _round_trip(table):
    return pd.read_csv(
        io.StringIO(table.to_csv(sep="\t", index=False)),
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )


def test_complete_round_trip_and_legacy_policies():
    genes, species, options = _tables(complete=True)
    args = (_round_trip(genes), _round_trip(species), ["y"], ["x"])
    legacy = fit_reconciled_pgls(*args)
    matched = fit_reconciled_pgls(*args, **options)
    pd.testing.assert_frame_equal(matched.assign(coverage_policy="complete"), legacy)
    genes, species, options = _tables()
    any_rows = rsc_design_rows(genes, species, "y", "x", coverage_policy="any")
    assert any_rows.groupby("species_event_id").x.nunique().max() == 1
    matched_rows = rsc_design_rows(
        _round_trip(genes), _round_trip(species), "y", "x", **options
    )
    assert matched_rows.groupby("species_event_id").x.nunique().max() == 2
    default = diagnose_rsc_support(genes, species, "y", "x")
    assert default.n_gene_contrasts.iat[0] == 2
    assert "n_contributing_lineages" not in default
    assert list(default) == list(
        diagnose_rsc_support(genes, species, "y", "x", **options)
    )
    result, detailed = fit_reconciled_pgls(
        genes, species, ["y"], ["x"], coverage_policy="any", return_support=True
    )
    assert detailed.coefficient.iat[0] == pytest.approx(result.coefficient.iat[0])
    assert len(detailed.leave_one_event_out.iat[0]) == 3


def test_single_contributing_lineage_warns_even_with_multiple_events():
    # Both lineages have three rows. Only A1's lineage has nonzero x (6 and 2).
    genes, species, options = _tables(dict(A=6, B=0, C=0, D=0, E=0))
    args = (genes, species, ["y"], ["x"])
    with pytest.warns(
        RuntimeWarning, match="one lineage.*REML.*unidentified"
    ) as caught:
        fit = fit_reconciled_pgls(*args, **options)
    assert caught[0].filename == __file__
    assert fit.n_lineages.iat[0] == 2
    assert fit.lineage_random_slope.iat[0] == "yes"
    with pytest.warns(RuntimeWarning, match="one lineage.*REML.*unidentified"):
        _, details = fit_reconciled_pgls(
            *args, lineage_random_slope="yes", return_support=True, **options
        )
    pd.testing.assert_frame_equal(
        details,
        diagnose_rsc_support(genes, species, "y", "x", include_details=True, **options),
    )
    summary = details.iloc[0]
    assert summary.n_contributing_events == 2
    assert summary.n_contributing_lineages == 1
    assert summary.support_warnings == [
        "majority-design-share",
        "single-contributing-lineage",
    ]


@pytest.mark.filterwarnings("error")
@pytest.mark.parametrize(
    "kwargs",
    [{"lineage_random_slope": "no"}, {"reml": False}, {"model": "replicate-reml"}],
)
def test_single_lineage_fit_warning_requires_reml_random_slope(kwargs):
    genes, species, options = _tables(dict(A=6, B=0, C=0, D=0, E=0))
    _, details = fit_reconciled_pgls(
        genes, species, ["y"], ["x"], return_support=True, **options, **kwargs
    )
    assert "single-contributing-lineage" in details.support_warnings.iat[0]


@pytest.mark.filterwarnings("error")
def test_tiny_nonzero_x_counts_as_a_second_lineage():
    genes, species, options = _tables(dict(A=6, B=1e-200, C=0, D=0, E=0))
    _, details = fit_reconciled_pgls(
        genes, species, ["y"], ["x"], return_support=True, **options
    )
    assert details.n_contributing_lineages.iat[0] == 2
    assert details.support_warnings.iat[0] == ["majority-design-share"]


@pytest.mark.parametrize("scale", [1e-200, 1e-20])
def test_dominant_deletion_and_tiny_decimal_round_trip(scale):
    genes, species, options = _tables(dict(A=1, B=1, C=0, D=scale, E=0))
    genes = genes[genes.species_event_taxa != "A,B,C,D,E"]
    species = _round_trip(species)
    species.loc[species.descendant_taxa == "D,E", "raw_contrast"] = format(
        scale, ".220f"
    )
    result = diagnose_rsc_support(
        genes, species, "y", "x", **options, include_details=True
    ).iloc[0]
    assert result.n_contributing_events == 2 and result.max_design_share == 1
    assert result.coefficient_without_max * scale == pytest.approx(2)
    assert result.leave_one_event_out[
        result.max_share_event_id
    ] * scale == pytest.approx(2)
    assert result.support_warnings == ["majority-design-share"]


@pytest.mark.parametrize("constant", [0.1, 1e-200])
def test_zero_design_and_deletion_of_noncontributors(constant):
    genes, species, options = _tables(dict.fromkeys(X, constant))
    summary = diagnose_rsc_support(
        genes, species, "y", "x", **options, include_details=True
    ).iloc[0]
    assert summary.n_contributing_lineages == 0
    assert summary.support_warnings == ["no-variation"]
    assert list(summary.leave_one_event_out.values()) == [None] * 3
    with pytest.raises(ValueError, match="rank deficient"):
        fit_reconciled_pgls(genes, species, ["y"], ["x"], **options)
    genes, species, options = _tables(dict(A=1, B=1, C=1, D=0, E=0))
    summary = diagnose_rsc_support(
        genes, species, "y", "x", **options, include_details=True
    ).iloc[0]
    assert summary.support_warnings == ["single-contributing-event"]
    assert summary.coefficient == 0.5
    assert summary.leave_one_event_out.pop(summary.max_share_event_id) is None
    assert list(summary.leave_one_event_out.values()) == [0.5, 0.5]


@pytest.mark.parametrize(
    "column,value",
    [
        ("coverage_status", "complete"),
        ("numerator_observed_species_taxa", "A,A"),
        ("numerator_observed_species_taxa", "A,Z"),
        ("denominator_observed_species_taxa", "A,D"),
        ("numerator_observed_species_taxa", ""),
        ("numerator_species_clade_taxa", "A,B,D"),
        ("numerator_species_coverage", 0.9),
        ("num_numerator_observed_species_taxa", 3),
        ("species_numerator_event_id", "wrong"),
        ("species_event_id", "wrong"),
        ("descendant_species_taxa", "A,C,D"),
        ("species_event_taxa", "A,C,D,E"),
    ],
)
def test_inconsistent_gene_evidence_rejected(column, value):
    genes, species, options = _tables()
    genes.loc[genes.descendant_taxa == "A1,C1,D1,E1", column] = value
    with pytest.raises(ValueError):
        fit_reconciled_pgls(genes, species, ["y"], ["x"], **options)
    with pytest.raises(ValueError):
        rsc_design_rows(genes, species, "y", "x", **options)


@pytest.mark.parametrize(
    "change,match",
    [
        ("species events", "events"),
        ("observed", "coverage evidence"),
        ("variance", "contrast_variance"),
        ("branch length", "contrast_variance"),
        ("value", "raw_contrast"),
        ("mode", "Brownian"),
        ("replicate", "exact"),
        ("orientation", "orientation"),
        ("daughter", "daughter"),
    ],
)
def test_missing_or_conflicting_tree_and_predictor_evidence(change, match):
    genes, species, options = _tables()
    if change == "species events":
        species = species.iloc[:-1]
    elif change == "observed":
        genes = genes.drop(columns="numerator_observed_species_taxa")
    elif change == "variance":
        species = species.drop(columns="contrast_variance")
    elif change == "branch length":
        # Same split IDs and same raw values, different root daughter length.
        tree = Tree(SPECIES.replace("E:3):4", "E:3):5"), parser=1)
        options["matched_predictor"] = MatchedPredictor(tree, X)
    elif change == "value":
        species.loc[species.descendant_taxa == "D,E", "raw_contrast"] = 9
    elif change == "mode":
        species["branch_length_mode"] = "unit"
    elif change == "replicate":
        species["replicate_model"] = "known-se"
    elif change == "orientation":
        species.loc[0, "numerator_clade_id"] = "bad"
    elif change == "daughter":
        for suffix in (
            "observed_species_taxa",
            "species_clade_taxa",
            "species_coverage",
        ):
            for prefix in ["", "num_"] if suffix.endswith("taxa") else [""]:
                a, b = (
                    prefix + side + "_" + suffix
                    for side in ("numerator", "denominator")
                )
                genes[a], genes[b] = genes[b], genes[a]
    with pytest.raises(ValueError, match=match):
        fit_reconciled_pgls(genes, species, ["y"], ["x"], **options)


@pytest.mark.parametrize(
    "kwargs,match",
    [
        ({"matched_predictor": None}, "MatchedPredictor"),
        ({"coverage_policy": "any"}, "matched_predictor"),
        ({"model": "cluster-hc1"}, "event-average"),
        ({"regression_estimand": "common"}, "event-average"),
        ({"event_weighting": "contrast"}, "event-average"),
        ({"lineage_leave_one_out": True}, "sensitivity"),
        ({"sensitivity_omissions": [{"event_ids": {"x"}}]}, "sensitivity"),
        ({"predictor_sampling_covariance": pd.DataFrame()}, "exact"),
        ({"predictor_group_uncertainties": [{}]}, "exact"),
        ({"predictors": ["x", "z"]}, "exact"),
    ],
)
def test_unsupported_options_are_explicit(kwargs, match):
    genes, species, options = _tables()
    with pytest.raises(ValueError, match=match):
        fit_reconciled_pgls(
            genes, species, ["y"], **{"predictors": ["x"], **options, **kwargs}
        )


def test_predictor_validates_tree_mapping_and_sets_and_snapshots_inputs():
    tree = Tree(SPECIES, parser=1)
    for values in ({"A": 1}, {**X, "extra": 0}, {**X, "C": np.inf}, {**X, "C": [1, 2]}):
        with pytest.raises(ValueError):
            MatchedPredictor(tree, values)
    for newick in ("(A:1,B:2,C:1);", "(A:1,B:0);", "(A,B);", "(A:1,A:1);"):
        with pytest.raises(ValueError):
            MatchedPredictor(Tree(newick, parser=1), {"A": 1, "B": 2})
    values = dict(X)
    design = MatchedPredictor(tree, values)
    values["A"] = 0
    next(tree.leaves()).dist = 9
    assert design.contrast({"A", "C"}, {"D", "E"}) == pytest.approx(2)
    for left, right in (
        (set(), {"B"}),
        ({"A"}, {"A"}),
        ({"A", "D"}, {"E"}),
        ({"Z"}, {"A"}),
    ):
        with pytest.raises(ValueError):
            design.contrast(left, right)
    set_rooting_info(tree, False)
    with pytest.raises(ValueError, match="rooted"):
        MatchedPredictor(tree, X)


@pytest.mark.parametrize(("scale", "reml"), [(1e-200, True), (1e200, False)])
def test_matched_fit_avoids_squaring_extreme_predictor_units(scale, reml):
    def fit(units):
        genes, species, options = _tables({k: v * units for k, v in X.items()})
        result, states, support = fit_reconciled_pgls(
            genes,
            species,
            ["y"],
            ["x"],
            model="replicate-reml",
            reml=reml,
            return_fit_state=True,
            return_support=True,
            **options,
        )
        state = states[("family", "y")]
        assert result.coefficient.iat[0] * units == pytest.approx(
            support.coefficient.iat[0] * units
        )
        return result.iloc[0], state

    base, original = fit(1)
    scaled, state = fit(scale)
    for key in (
        "coefficient",
        "standard_error",
        "confidence_interval_lower",
        "confidence_interval_upper",
    ):
        assert scaled[key] * scale == pytest.approx(base[key])
    np.testing.assert_allclose(state["design"] / scale, original["design"])
    np.testing.assert_allclose(state["beta"] * scale, original["beta"])
    assert scaled.log_likelihood == pytest.approx(
        base.log_likelihood - reml * np.log(scale)
    )


def test_quoted_species_names_and_ineligible_rows_round_trip():
    genes, species, options = _tables(quoted=True)
    excluded = genes.iloc[[0]].assign(
        gene_clade_id="excluded",
        eligible="no",
        coverage_status="not-applicable",
        numerator_observed_species_taxa="",
    )
    genes = _round_trip(pd.concat([genes, excluded]))
    species = _round_trip(species)
    rows = rsc_design_rows(genes, species, "y", "x", **options)
    assert frozenset({"A,one", "C"}) in rows.numerator_observed_species_taxa.tolist()
    assert len(rows) == 6
    result = fit_reconciled_pgls(genes, species, ["y"], ["x"], **options).iloc[0]
    assert result.n_excluded_ineligible == 1
    assert result.coefficient == pytest.approx(79 / 122.5)


def test_matched_lineage_variance_overflow_is_explicit_and_support_survives():
    genes, species, options = _tables(
        {name: value * 1e-200 for name, value in X.items()}
    )
    with pytest.raises(ValueError, match="lineage_slope_variance exceeds"):
        fit_reconciled_pgls(
            genes, species, ["y"], ["x"], lineage_random_slope="yes", **options
        )
    support = diagnose_rsc_support(genes, species, "y", "x", **options).iloc[0]
    assert support.coefficient * 1e-200 == pytest.approx(79 / 122.5)

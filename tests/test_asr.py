import math

import numpy as np
import pandas as pd
import pytest
from ete4 import Tree
from scipy.linalg import expm

import nwkit.asr as asr
from nwkit import rsc_diagnostics
from nwkit.asr import _er_transition_matrix, asr_main
from nwkit.clade_index import CladeIndex
from nwkit.cli import main
from nwkit.util import MISSING_SUPPORT_VALUE, read_tree
from tests.helpers import make_args


def _write_trait(tmp_path, rows, name="traits.tsv"):
    path = tmp_path / name
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return str(path)


def test_initial_rate_stays_scaled_for_huge_finite_branch_lengths():
    tree = Tree(
        "((A:1e308,B:1e308):1e308,C:1e308);",
        parser=1,
    )

    rate = asr._initial_rate_value(
        tree,
        rate=None,
        rate_bounds=(1e-320, 1e3),
    )
    assert rate == pytest.approx(1e-308, rel=1e-12, abs=0.0)


def test_er_transition_preserves_tiny_positive_probabilities():
    matrix = _er_transition_matrix(1.0, 1e-300, 2)
    assert matrix[0, 1] == pytest.approx(1e-300)
    assert matrix[1, 0] == pytest.approx(1e-300)
    assert matrix[0, 0] == matrix[1, 1] == 1.0


def test_fixed_tiny_er_rate_has_a_finite_likelihood():
    tree = read_tree("[&R](A:1,B:1)R;", "1", True, quiet=True, rooted="yes")
    states = ["0", "1"]
    observed = {"A": "0", "B": "1"}
    likelihood = {
        name: np.asarray([state == value for state in states], dtype=float)
        for name, value in observed.items()
    }
    _, fit = asr.compute_mk_marginals(
        tree,
        states,
        observed,
        likelihood,
        model="ER",
        rate=1e-300,
    )
    assert math.isfinite(fit["log_likelihood"])


def test_cli_defaults_and_stochastic_maps_do_not_depend_on_time_units(tmp_path):
    trait = tmp_path / "trait.tsv"
    trait.write_text("leaf_name\tstate\nA\tx\nB\ty\n")
    maps, posteriors = [], []
    for index, scale in enumerate((1.0, 1e9)):
        tree = tmp_path / f"tree{index}.nwk"
        tree.write_text(f"(A:{scale},B:{scale});")
        table = tmp_path / f"posterior{index}.tsv"
        mapping = tmp_path / f"map{index}.tsv"
        main(
            [
                "asr",
                "-i",
                str(tree),
                "--trait",
                str(trait),
                "--state-column",
                "state",
                "--rate",
                str(0.2 / scale),
                "--n-sim",
                "20",
                "--seed",
                "9",
                "--stochastic-map-out",
                str(mapping),
                "-o",
                str(table),
            ]
        )
        maps.append(pd.read_csv(mapping, sep="\t"))
        posteriors.append(pd.read_csv(table, sep="\t"))
    pd.testing.assert_frame_equal(maps[0], maps[1])
    pd.testing.assert_frame_equal(posteriors[0], posteriors[1])
    assert maps[0]["total_count"].sum() >= 20


def test_tiny_asymmetric_rates_are_not_misclassified_as_er():
    matrix = np.asarray([[-1.0, 1.0], [2.0, -2.0]])
    assert asr._get_er_rate_from_matrix(matrix * 1e-18) is None
    assert asr._transition_matrix(matrix, 1.0) == pytest.approx(
        asr._transition_matrix(matrix * 1e-18, 1e18)
    )


def test_tree_transitions_match_independent_matrix_exponential():
    tree = Tree("((A:0.2,B:0.7):0.4,C:1.3);", parser=1)
    off_diagonal = np.asarray([[0.0, 0.3, 0.8], [0.3, 0.0, 0.5], [0.8, 0.5, 0.0]])
    matrix = off_diagonal.copy()
    np.fill_diagonal(matrix, -matrix.sum(axis=1))
    transitions = asr._transition_matrices_for_tree(tree, matrix)
    for node, transition in transitions.items():
        assert transition == pytest.approx(expm(matrix * float(node.dist)), abs=2e-15)


def test_tree_transitions_preserve_asymmetric_rates_in_reciprocal_units():
    tree = Tree("(A:1e18,B:1e18);", parser=1)
    matrix = np.array([[-1.0, 1.0], [2.0, -2.0]])
    expected = expm(matrix)
    for transition in asr._transition_matrices_for_tree(tree, matrix * 1e-18).values():
        np.testing.assert_allclose(transition, expected, rtol=1e-14)


def test_symmetric_tree_transitions_reach_equilibrium_on_extreme_branches():
    tree = Tree("(A:1e200,B:1e200);", parser=1)
    matrix = np.array([[-2.2, 0.8, 1.4], [0.8, -1.7, 0.9], [1.4, 0.9, -2.3]])
    expected = np.full((3, 3), 1.0 / 3.0)
    for transition in asr._transition_matrices_for_tree(tree, matrix).values():
        np.testing.assert_allclose(transition, expected, rtol=1e-14)


def test_short_ordered_mk_branch_keeps_two_step_changes_possible():
    length = 1e-10
    tree = Tree(f"(A:0,B:{length});", parser=1)
    matrix = np.array([[-1.0, 1.0, 0.0], [1.0, -3.0, 2.0], [0.0, 2.0, -2.0]])
    posterior, fit = asr.compute_mk_marginals(
        tree,
        ["x", "y", "z"],
        {"A": "x", "B": "z"},
        {"A": np.array([1.0, 0.0, 0.0]), "B": np.array([0.0, 0.0, 1.0])},
        model="CUSTOM",
        fixed_rate_matrix=matrix,
    )
    # First nonzero term of exp(Qt)[x, z] is Q[x, y] * Q[y, z] * t² / 2.
    assert fit["log_likelihood"] == pytest.approx(math.log(length**2 / 3.0), abs=1e-9)
    np.testing.assert_array_equal(posterior[tree], [1.0, 0.0, 0.0])


@pytest.mark.parametrize("num_states,length", [(8, 1e-20), (16, 1e-15)])
def test_short_ordered_mk_branch_resolves_small_many_step_likelihood(
    num_states, length
):
    tree = Tree(f"(A:0,B:{length});", parser=1)
    states = list(map(str, range(num_states)))
    neighboring_rates = np.ones(num_states - 1)
    matrix = np.diag(neighboring_rates, 1) + np.diag(neighboring_rates, -1)
    np.fill_diagonal(matrix, -matrix.sum(axis=1))
    tip_likelihoods = np.eye(num_states)
    _, fit = asr.compute_mk_marginals(
        tree,
        states,
        {"A": states[0], "B": states[-1]},
        {"A": tip_likelihoods[0], "B": tip_likelihoods[-1]},
        model="CUSTOM",
        fixed_rate_matrix=matrix,
    )
    num_jumps = num_states - 1
    leading_term = num_jumps * math.log(length) - math.lgamma(num_jumps + 1)
    assert fit["log_likelihood"] == pytest.approx(
        leading_term - math.log(num_states), abs=3e-12
    )


def test_rsc_origin_mapping_preserves_a_fixed_process_across_time_units(monkeypatch):
    original_fit = asr.compute_mk_marginals
    results, omissions = [], []
    for scale in (1.0, 1e9):
        tree = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=1)
        for node in tree.traverse():
            if not node.is_root:
                node.dist *= scale

        def fixed_process(*args, _scale=scale, **kwargs):
            return original_fit(*args, rate=0.2 / _scale, **kwargs)

        # Hold Q*t fixed at the fitting boundary; exercise the real mapping
        # consumer, origin labels, and descendant-event sensitivity sets.
        monkeypatch.setattr(rsc_diagnostics, "compute_mk_marginals", fixed_process)
        clades = CladeIndex(tree)
        frame, omitted = rsc_diagnostics.build_categorical_origin_diagnostics(
            tree,
            {"state": {"A": "x", "B": "y", "C": "x", "D": "y"}},
            ["state"],
            [
                clades.clade_id_for_node(node)
                for node in tree.traverse()
                if not node.is_leaf
            ],
            num_simulations=20,
            seed=9,
        )
        results.append(frame.drop(columns=["mk_rates"]))
        omissions.append(omitted)
    pd.testing.assert_frame_equal(results[0], results[1])
    assert omissions[0] == omissions[1]
    assert results[0]["total_count"].sum() >= 40


@pytest.mark.parametrize(
    "length, matrix", [(0.0, [[-1, 1], [1, -1]]), (1.0, [[0, 0], [0, 0]])]
)
def test_impossible_zero_event_bridge_is_rejected(length, matrix):
    with pytest.raises(ValueError, match="cannot change state"):
        asr._sample_bridge_event_count(
            0, 1, length, np.asarray(matrix), np.random.default_rng(0)
        )


def test_unreachable_stochastic_bridge_is_rejected():
    matrix = np.asarray([[-1.0, 1.0, 0.0], [1.0, -1.0, 0.0], [0.0, 0.0, 0.0]])
    with pytest.raises(ValueError, match="No feasible stochastic bridge"):
        asr._sample_bridge_event_count(0, 2, 1.0, matrix, np.random.default_rng(0))


def test_stochastic_bridge_retains_two_changes_below_probability_range():
    matrix = np.array(
        [
            [-1.0, 1e-180, 0.0, 1.0],
            [0.0, -1.0, 1e-180, 1.0],
            [0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0],
        ]
    )
    context = asr._build_uniformization_context(matrix, 0.01)
    rng = np.random.default_rng(89)
    for _ in range(8):
        counts = asr._draw_bridge_transition_counts(0, 2, context, rng)
        assert counts == {(0, 1): 1, (1, 2): 1}


def test_stochastic_bridge_retains_event_weights_below_intensity_range():
    rate = 1e-200
    matrix = np.array([[-rate, rate], [0.0, 0.0]])
    count = asr._sample_bridge_event_count(
        0, 1, 1e-200, matrix, np.random.default_rng(1)
    )
    assert count == 1


def test_uniformization_context_avoids_dense_power_history_at_high_event_count():
    matrix = np.full((4, 4), 1.0 / 3.0)
    np.fill_diagonal(matrix, -1.0)
    context = asr._build_uniformization_context(matrix, 10_000.0)
    assert "powers" not in context
    assert "event_count_probabilities" not in context
    assert context["backward_by_end"] is None
    assert len(context["event_counts"]) > 10_000


def test_uniformization_rejects_intractable_single_branch_event_history():
    matrix = np.array([[-1.0, 1.0], [1.0, -1.0]])
    with pytest.raises(ValueError, match="more than 2,000,000 potential events"):
        asr._build_uniformization_context(matrix, 2_000_001.0)


def test_uniformization_rejects_oversized_endpoint_history_before_allocation():
    matrix = np.full((64, 64), 1.0 / 63.0)
    np.fill_diagonal(matrix, -1.0)
    with pytest.raises(ValueError, match="more than 256 MiB"):
        asr._build_uniformization_context(matrix, 600_000.0)


def test_stochastic_mapping_rejects_excessive_aggregate_work():
    tree = Tree("(A:1,B:1);", parser=1)
    matrix = np.asarray([[-250_000.0, 250_000.0], [250_000.0, -250_000.0]])
    with pytest.raises(ValueError, match="2,000,000 bounded uniformization steps"):
        asr._validate_stochastic_map_work(
            {"rate_matrix": matrix}, list(tree.leaves()), num_simulations=5
        )


@pytest.mark.parametrize("size,rate", [(2, 0.1), (32, None), (32, 0.1)])
def test_structured_er_is_limited_to_large_fixed_rate_posterior(
    size, rate, monkeypatch
):
    tree = Tree("((A:1,B:0.7):0.6,(C:0.8,D:0.4):0.3);", parser=1)
    states = [str(i) for i in range(size)]
    observed = {name: str(i % size) for i, name in enumerate("ABCD")}
    likelihoods = {
        name: np.array([float(state == value) for state in states])
        for name, value in observed.items()
    }
    calls = []
    original = asr._er_log_transition_description

    def description(matrix):
        calls.append(1)
        return original(matrix)

    monkeypatch.setattr(asr, "_er_log_transition_description", description)
    actual, fit = asr.compute_mk_marginals(
        tree, states, observed, likelihoods, rate=rate
    )
    assert bool(calls) == (size >= 32 and rate is not None)
    inside = asr._compute_log_inside_likelihoods

    def generic(*args, **kwargs):
        kwargs["_structured_er"] = False
        return inside(*args, **kwargs)

    monkeypatch.setattr(asr, "_compute_log_inside_likelihoods", generic)
    expected, reference = asr.compute_mk_marginals(
        tree, states, observed, likelihoods, rate=rate
    )
    assert fit["log_likelihood"] == reference["log_likelihood"]
    np.testing.assert_array_equal(fit["rates"], reference["rates"])
    for node in tree.traverse():
        np.testing.assert_allclose(actual[node], expected[node], rtol=0, atol=1e-13)


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_mk_score_matches_retained_messages_on_polytomy(dtype):
    tree = Tree("((A:0,B:0,C:1):1,D:2,E:2);", parser=1)
    matrix = asr._build_rate_matrix("ER", list("ABCD"), [0.17])
    fixed = {
        node: transition.astype(dtype)
        for node, transition in asr._transition_matrices_for_tree(tree, matrix).items()
    }
    evidence = dict(
        zip("ABCDE", [np.eye(4)[0], np.ones(4), *np.eye(4)[1:]], strict=True)
    )
    for missing in (True, False):
        if not missing:
            evidence["B"] = np.eye(4)[1]  # impossible on the two zero edges
        args = (tree, evidence, matrix)
        expected = asr._compute_log_inside_likelihoods(
            *args, fixed_transition_matrices=fixed
        )
        actual = asr._compute_log_inside_likelihoods(
            *args, fixed_transition_matrices=fixed, retain_messages=False
        )
        np.testing.assert_array_equal(actual[0][tree], expected[0][tree])
        assert actual[1][tree] == expected[1][tree]
        assert actual[2:] == ({}, {})


def test_structured_er_checks_supplied_transition_exactly_and_per_call():
    tree = Tree("(A:1,B:1);", parser=1)
    matrix = asr._build_rate_matrix("ER", list(map(str, range(32))), [0.01])
    transition = asr._transition_matrix(matrix, 1.0)
    evidence = {"A": np.eye(32)[0], "B": np.eye(32)[1]}
    fixed = {node: transition for node in tree.leaves()}
    assert asr._er_log_transition_description(transition) is not None
    asr._compute_log_inside_likelihoods(
        tree, evidence, matrix, fixed_transition_matrices=fixed, _structured_er=True
    )
    transition[0, 1] = np.nextafter(transition[0, 1], np.inf)
    assert asr._er_log_transition_description(transition) is None
    actual = asr._compute_log_inside_likelihoods(
        tree, evidence, matrix, fixed_transition_matrices=fixed, _structured_er=True
    )
    expected = asr._compute_log_inside_likelihoods(
        tree, evidence, matrix, fixed_transition_matrices=fixed
    )
    for node in tree.traverse():
        np.testing.assert_array_equal(actual[0][node], expected[0][node])
        assert actual[1][node] == expected[1][node]


def test_uniformized_two_state_bridge_samples_only_feasible_event_parity():
    matrix = np.array([[-1.0, 1.0], [1.0, -1.0]])
    contexts = {2.0: asr._build_uniformization_context(matrix, 2.0)}
    rng = np.random.default_rng(123)
    draws = np.array(
        [
            asr._sample_bridge_event_count(
                0, 1, 2.0, matrix, rng, uniformization_contexts=contexts
            )
            for _ in range(5_000)
        ]
    )
    assert np.all(draws % 2 == 1)
    assert float(np.mean(draws)) == pytest.approx(2.0 / math.tanh(2.0), abs=0.06)


@pytest.mark.parametrize(
    "tree_text, expected_names",
    [
        ("((A:1,B:1)'95':1,C:2)'20';", {"95", "20"}),
        ("((A:1,B:1):1,C:2);", set()),
    ],
)
def test_annotated_tree_preserves_numeric_names_and_missing_support(
    tmp_path, tree_text, expected_names
):
    source = tmp_path / "source.nwk"
    source.write_text(tree_text)
    tree = read_tree(str(source), "auto", True)
    posterior = {node: np.asarray([0.25, 0.75]) for node in tree.traverse()}
    destination = tmp_path / "annotated.nwk"
    asr._write_annotated_tree(
        tree,
        ["x", "y"],
        posterior,
        {},
        make_args(
            tree_out=str(destination), tree_outformat="auto", tree_annotation="all"
        ),
    )
    assert str(int(MISSING_SUPPORT_VALUE)) not in destination.read_text()
    restored = read_tree(str(destination), "auto", True)
    assert {
        node.name for node in restored.traverse() if not node.is_leaf and node.name
    } == expected_names
    assert all(node.props["asr_state"] == "y" for node in restored.traverse())


class TestAsrMain:
    def test_rejects_colliding_primary_and_model_outputs(self, tmp_path):
        output = tmp_path / "same.tsv"
        args = make_args(
            outfile=str(output),
            model_out=str(output),
            tree_out=None,
            stochastic_map_out=None,
        )
        with pytest.raises(ValueError, match="Output paths must be distinct"):
            asr_main(args)

    def test_probabilities_report_internal_nodes_and_missing_tips(
        self, tmp_nwk, tmp_path
    ):
        infile = tmp_nwk("((A:1,B:1):1,(C:1,D:1):1);", "tree.nwk")
        trait = _write_trait(
            tmp_path,
            [
                {"leaf_name": "A", "habitat": "x"},
                {"leaf_name": "B", "habitat": "x"},
                {"leaf_name": "C", "habitat": "y"},
                {"leaf_name": "D", "habitat": ""},
            ],
        )
        outfile = tmp_path / "asr.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            trait=trait,
            state_column="habitat",
            states="x,y",
            missing_values=None,
            model="ER",
            rate=0.1,
            rate_bounds=None,
            root_prior="equal",
            target="intnode,missing_tip",
            output="probabilities",
        )
        asr_main(args)
        table = pd.read_csv(outfile, sep="\t")
        assert {
            "branch_id",
            "parent",
            "node_class",
            "name",
            "map_state",
            "map_probability",
            "p_x",
            "p_y",
        }.issubset(table.columns)
        assert len(table.index) == 4
        assert set(table["node_class"]) == {"root", "intnode", "leaf"}
        for _, row in table.iterrows():
            assert abs((row["p_x"] + row["p_y"]) - 1.0) < 1e-9
            assert row["map_state"] in ["x", "y"]
            assert abs(row["map_probability"] - max(row["p_x"], row["p_y"])) < 1e-9
        d_row = table.loc[table["name"] == "D"].iloc[0]
        assert bool(d_row["is_imputed"]) is True
        assert d_row["p_y"] > d_row["p_x"]

    def test_map_output_can_report_all_nodes(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:1,B:1):1,C:2);", "tree.nwk")
        trait = _write_trait(
            tmp_path,
            [
                {"leaf_name": "A", "state": "red"},
                {"leaf_name": "B", "state": "red"},
                {"leaf_name": "C", "state": "blue"},
            ],
        )
        outfile = tmp_path / "asr_map.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            trait=trait,
            state_column="state",
            states="red,blue",
            missing_values=None,
            model="ER",
            rate=0.2,
            rate_bounds=None,
            root_prior="equal",
            target="all",
            output="map",
        )
        asr_main(args)
        table = pd.read_csv(outfile, sep="\t")
        assert list(table.columns) == [
            "branch_id",
            "parent",
            "node_class",
            "name",
            "observed_state",
            "is_imputed",
            "state",
            "probability",
        ]
        assert len(table.index) == 5
        a_row = table.loc[table["name"] == "A"].iloc[0]
        assert a_row["state"] == "red"
        assert abs(a_row["probability"] - 1.0) < 1e-9

    def test_default_output_includes_observed_tips(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:1,B:1):1,C:2);", "tree.nwk")
        trait = _write_trait(
            tmp_path,
            [
                {"leaf_name": "A", "state": "red"},
                {"leaf_name": "B", "state": "red"},
                {"leaf_name": "C", "state": "blue"},
            ],
        )
        outfile = tmp_path / "asr_default.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            trait=trait,
            state_column="state",
            states="red,blue",
            missing_values=None,
            model="ER",
            rate=0.2,
            rate_bounds=None,
            root_prior="equal",
            output="probabilities",
        )
        asr_main(args)
        table = pd.read_csv(outfile, sep="\t")
        assert len(table.index) == 5
        tip_rows = table.loc[table["node_class"] == "leaf"].set_index("name")
        assert set(tip_rows.index) == {"A", "B", "C"}
        assert tip_rows.loc["A", "observed_state"] == "red"
        assert bool(tip_rows.loc["A", "is_imputed"]) is False
        assert tip_rows.loc["A", "p_red"] == pytest.approx(1.0)
        assert tip_rows.loc["C", "observed_state"] == "blue"
        assert tip_rows.loc["C", "p_blue"] == pytest.approx(1.0)

    def test_omitted_trait_leaf_is_imputed(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:1,B:1):1,C:2);", "tree.nwk")
        trait = _write_trait(
            tmp_path,
            [
                {"leaf_name": "A", "state": "red"},
                {"leaf_name": "B", "state": "red"},
            ],
            name="partial_traits.tsv",
        )
        outfile = tmp_path / "imputed.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            trait=trait,
            state_column="state",
            states="red,blue",
            missing_values=None,
            model="ER",
            rate=0.2,
            rate_bounds=None,
            root_prior="equal",
            target="missing_tip",
            output="probabilities",
        )
        asr_main(args)
        table = pd.read_csv(outfile, sep="\t")
        assert table["name"].tolist() == ["C"]
        assert bool(table.loc[0, "is_imputed"]) is True
        assert abs((table.loc[0, "p_red"] + table.loc[0, "p_blue"]) - 1.0) < 1e-9

    def test_rejects_observed_state_not_listed_in_states(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("(A:1,B:1);", "tree.nwk")
        trait = _write_trait(
            tmp_path,
            [
                {"leaf_name": "A", "state": "red"},
                {"leaf_name": "B", "state": "green"},
            ],
        )
        args = make_args(
            infile=infile,
            outfile=str(tmp_path / "out.tsv"),
            trait=trait,
            state_column="state",
            states="red,blue",
            missing_values=None,
            model="ER",
            rate=0.2,
            rate_bounds=None,
            root_prior="equal",
            target="all",
            output="probabilities",
        )
        with pytest.raises(ValueError, match="--states"):
            asr_main(args)

    def test_zero_rate_rejects_conflicting_tip_states(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("(A:1,B:1);", "tree.nwk")
        trait = _write_trait(
            tmp_path,
            [
                {"leaf_name": "A", "state": "red"},
                {"leaf_name": "B", "state": "blue"},
            ],
        )
        args = make_args(
            infile=infile,
            outfile=str(tmp_path / "out.tsv"),
            trait=trait,
            state_column="state",
            states="red,blue",
            missing_values=None,
            model="ER",
            rate=0.0,
            rate_bounds=None,
            root_prior="equal",
            target="all",
            output="probabilities",
        )
        with pytest.raises(ValueError, match="zero likelihood"):
            asr_main(args)

    def test_er_transition_matrix_matches_two_state_formula(self):
        matrix = _er_transition_matrix(branch_length=1.5, rate=0.2, num_states=2)
        decay = math.exp(-2.0 * 0.2 * 1.5)
        assert matrix[0, 0] == pytest.approx(0.5 + 0.5 * decay)
        assert matrix[0, 1] == pytest.approx(0.5 - 0.5 * decay)
        assert matrix[1, 0] == pytest.approx(0.5 - 0.5 * decay)
        assert matrix[1, 1] == pytest.approx(0.5 + 0.5 * decay)

    def test_inside_likelihood_reuses_transition_matrix_for_equal_branch_lengths(
        self, monkeypatch
    ):
        tree = Tree("((A:1,B:1):1,C:1);", parser=1)
        states = ["red", "blue"]
        likelihood_by_leaf = {
            "A": pd.Series([1.0, 0.0]).to_numpy(),
            "B": pd.Series([1.0, 0.0]).to_numpy(),
            "C": pd.Series([0.0, 1.0]).to_numpy(),
        }
        rate_matrix = asr._build_rate_matrix("ER", states, [0.2])
        lengths = []
        original_transition_matrix = asr._er_transition_matrix

        def counted_transition_matrix(length, rate, num_states):
            lengths.append(length)
            return original_transition_matrix(length, rate, num_states)

        monkeypatch.setattr(asr, "_er_transition_matrix", counted_transition_matrix)
        _, _, _, transitions = asr._compute_inside_likelihoods(
            tree, likelihood_by_leaf, rate_matrix
        )
        assert lengths == [1.0]
        assert all(matrix is transitions[tree["A"]] for matrix in transitions.values())

    def test_model_out_reports_fixed_er_metadata(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:1,B:1):1,C:2);", "tree.nwk")
        trait = _write_trait(
            tmp_path,
            [
                {"leaf_name": "A", "state": "red"},
                {"leaf_name": "B", "state": "red"},
                {"leaf_name": "C", "state": "blue"},
            ],
        )
        model_out = tmp_path / "model.tsv"
        args = make_args(
            infile=infile,
            outfile=str(tmp_path / "asr.tsv"),
            trait=trait,
            state_column="state",
            states="red,blue",
            missing_values=None,
            model="ER",
            rate=0.2,
            rate_bounds=None,
            root_prior="equal",
            target="all",
            output="map",
            model_out=str(model_out),
        )
        asr_main(args)
        table = pd.read_csv(model_out, sep="\t")
        row = table.iloc[0]
        assert row["model"] == "ER"
        assert bool(row["rate_estimated"]) is False
        assert row["states"] == "red,blue"
        assert row["rate"] == pytest.approx(0.2)
        assert row["rate_red_to_blue"] == pytest.approx(0.2)
        assert row["rate_blue_to_red"] == pytest.approx(0.2)

    def test_sym_and_ard_models_estimate_rates(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:1,B:1):1,(C:1,D:1):1);", "tree.nwk")
        trait = _write_trait(
            tmp_path,
            [
                {"leaf_name": "A", "state": "red"},
                {"leaf_name": "B", "state": "blue"},
                {"leaf_name": "C", "state": "green"},
                {"leaf_name": "D", "state": "red"},
            ],
        )
        for model in ["SYM", "ARD"]:
            outfile = tmp_path / "{}.tsv".format(model.lower())
            model_out = tmp_path / "{}_model.tsv".format(model.lower())
            args = make_args(
                infile=infile,
                outfile=str(outfile),
                trait=trait,
                state_column="state",
                states="red,blue,green",
                missing_values=None,
                model=model,
                rate=None,
                rate_bounds="1e-4,10",
                root_prior="equal",
                target="intnode",
                output="probabilities",
                model_out=str(model_out),
            )
            asr_main(args)
            model_table = pd.read_csv(model_out, sep="\t")
            assert model_table.loc[0, "model"] == model
            assert bool(model_table.loc[0, "rate_estimated"]) is True
            rate_columns = [
                column
                for column in model_table.columns
                if column.startswith("rate_")
                and column != "rate_bounds"
                and column != "rate_estimated"
            ]
            assert all(
                float(model_table.loc[0, column]) >= 0.0 for column in rate_columns
            )
            out_table = pd.read_csv(outfile, sep="\t")
            probability_columns = [
                column for column in out_table.columns if column.startswith("p_")
            ]
            for _, row in out_table.iterrows():
                assert (
                    abs(sum(float(row[column]) for column in probability_columns) - 1.0)
                    < 1e-6
                )

    def test_ambiguous_states_use_multi_hot_tip_likelihood(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:1,B:1):1,C:2);", "tree.nwk")
        trait = _write_trait(
            tmp_path,
            [
                {"leaf_name": "A", "state": "red|blue"},
                {"leaf_name": "B", "state": "red"},
                {"leaf_name": "C", "state": "blue"},
            ],
        )
        outfile = tmp_path / "ambiguous.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            trait=trait,
            state_column="state",
            states="red,blue",
            missing_values=None,
            model="ER",
            rate=0.2,
            rate_bounds=None,
            root_prior="empirical",
            target="tip",
            output="probabilities",
            ambiguous_separator="|",
        )
        asr_main(args)
        table = pd.read_csv(outfile, sep="\t")
        a_row = table.loc[table["name"] == "A"].iloc[0]
        assert a_row["observed_state"] == "red|blue"
        assert a_row["p_red"] > 0.0
        assert a_row["p_blue"] > 0.0

    def test_custom_ambiguous_separator_preserves_structured_states(
        self, tmp_nwk, tmp_path
    ):
        infile = tmp_nwk("(A:1,B:1);", "tree.nwk")
        trait = _write_trait(
            tmp_path,
            [
                {"leaf_name": "A", "state": "red|warm;blue"},
                {"leaf_name": "B", "state": "red|warm"},
            ],
        )
        outfile = tmp_path / "custom_ambiguous.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            trait=trait,
            state_column="state",
            states="red|warm,blue",
            missing_values=None,
            model="ER",
            rate=0.2,
            rate_bounds=None,
            root_prior="equal",
            target="leaf",
            output="probabilities",
            ambiguous_separator=";",
        )

        asr_main(args)

        table = pd.read_csv(outfile, sep="\t")
        a_row = table.loc[table["name"] == "A"].iloc[0]
        warm_column = "p_{}".format(asr._safe_column_state("red|warm"))
        assert a_row["observed_state"] == "red|warm;blue"
        assert a_row[warm_column] > 0.0
        assert a_row["p_blue"] > 0.0

    def test_state_identifiers_are_injective_across_output_artifacts(self):
        states = ["a-b", "a b", "state_612d62", "A"]
        state_ids = [asr._safe_column_state(state) for state in states]
        assert len(state_ids) == len(set(state_ids))

        tree = Tree("(A:1,B:1);", parser=1)
        posterior_by_node = {
            node: pd.Series([0.1, 0.2, 0.3, 0.4]).to_numpy() for node in tree.traverse()
        }
        observed_state_by_leaf = {"A": "a-b", "B": "a b"}
        table = asr._build_output_table(
            tree=tree,
            states=states,
            observed_state_by_leaf=observed_state_by_leaf,
            posterior_by_node=posterior_by_node,
            targets={"all"},
            output_mode="probabilities",
        )
        probability_columns = ["p_{}".format(state_id) for state_id in state_ids]
        assert all(column in table.columns for column in probability_columns)
        assert len(table.columns) == len(set(table.columns))

        asr._annotate_tree(tree, states, posterior_by_node, observed_state_by_leaf)
        for node in tree.traverse():
            assert all(
                "asr_p_{}".format(state_id) in node.props for state_id in state_ids
            )

    def test_state_identifiers_preserve_legacy_safe_underscores(self):
        assert asr._safe_column_state("dark_blue") == "dark_blue"
        assert asr._safe_column_state("café_2") == "café_2"

    def test_optimizer_non_success_is_rejected(self, monkeypatch):
        tree = Tree("(A:1,B:1);", parser=1)
        states = ["red", "blue"]
        likelihood_by_leaf = {
            "A": pd.Series([1.0, 0.0]).to_numpy(),
            "B": pd.Series([0.0, 1.0]).to_numpy(),
        }

        class FailedResult:
            success = False
            fun = 1.0
            x = pd.Series([0.0]).to_numpy()
            message = "iteration limit reached"

        monkeypatch.setattr(asr, "minimize", lambda *args, **kwargs: FailedResult())
        with pytest.raises(ValueError, match="iteration limit reached"):
            asr._fit_rate_matrix(
                tree=tree,
                model="ER",
                states=states,
                likelihood_by_leaf=likelihood_by_leaf,
                root_prior=pd.Series([0.5, 0.5]).to_numpy(),
            )

    def test_tree_out_writes_nhx_annotations(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:1,B:1):1,C:2);", "tree.nwk")
        trait = _write_trait(
            tmp_path,
            [
                {"leaf_name": "A", "state": "red"},
                {"leaf_name": "B", "state": "red"},
                {"leaf_name": "C", "state": "blue"},
            ],
        )
        tree_out = tmp_path / "annotated.nwk"
        args = make_args(
            infile=infile,
            outfile=str(tmp_path / "asr.tsv"),
            trait=trait,
            state_column="state",
            states="red,blue",
            missing_values=None,
            model="ER",
            rate=0.2,
            rate_bounds=None,
            root_prior="equal",
            target="intnode",
            output="map",
            tree_out=str(tree_out),
            tree_outformat="auto",
            tree_annotation="all",
        )
        asr_main(args)
        annotated = tree_out.read_text()
        assert "&&NHX" in annotated
        assert "asr_state=" in annotated
        assert "asr_probability=" in annotated
        assert "asr_p_red=" in annotated

    def test_stochastic_map_out_is_reproducible_with_seed(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:1,B:1):1,C:2);", "tree.nwk")
        trait = _write_trait(
            tmp_path,
            [
                {"leaf_name": "A", "state": "red"},
                {"leaf_name": "B", "state": "red"},
                {"leaf_name": "C", "state": "blue"},
            ],
        )
        first_out = tmp_path / "map1.tsv"
        second_out = tmp_path / "map2.tsv"
        common = dict(
            infile=infile,
            trait=trait,
            state_column="state",
            states="red,blue",
            missing_values=None,
            model="ER",
            rate=0.5,
            rate_bounds=None,
            root_prior="equal",
            target="intnode",
            output="map",
            n_sim=20,
            seed=7,
        )
        asr_main(
            make_args(
                outfile=str(tmp_path / "asr1.tsv"),
                stochastic_map_out=str(first_out),
                **common,
            )
        )
        asr_main(
            make_args(
                outfile=str(tmp_path / "asr2.tsv"),
                stochastic_map_out=str(second_out),
                **common,
            )
        )
        first = pd.read_csv(first_out, sep="\t")
        second = pd.read_csv(second_out, sep="\t")
        pd.testing.assert_frame_equal(first, second)
        assert {
            "from_state",
            "to_state",
            "mean_count",
            "posterior_frequency",
            "num_simulations",
        }.issubset(first.columns)
        assert set(first["num_simulations"]) == {20}

    def test_threaded_stochastic_map_matches_single_thread_with_seed(
        self,
        tmp_nwk,
        tmp_path,
        monkeypatch,
    ):
        executor_calls = dict()

        class InlineExecutor:
            def __init__(self, **kwargs):
                executor_calls["kwargs"] = kwargs

            def __enter__(self):
                return self

            def __exit__(self, exc_type, exc, traceback):
                return False

            def map(self, function, payloads):
                payloads = list(payloads)
                executor_calls["chunk_sizes"] = [
                    len(seed_sequences) for _, seed_sequences in payloads
                ]
                return [function(payload) for payload in payloads]

        monkeypatch.setattr(asr, "ProcessPoolExecutor", InlineExecutor)
        monkeypatch.setattr(asr, "_get_process_pool_context", lambda: None)
        infile = tmp_nwk("((A:1,B:1):1,C:2);", "tree.nwk")
        trait = _write_trait(
            tmp_path,
            [
                {"leaf_name": "A", "state": "red"},
                {"leaf_name": "B", "state": "red"},
                {"leaf_name": "C", "state": "blue"},
            ],
        )
        single_out = tmp_path / "single.tsv"
        threaded_out = tmp_path / "threaded.tsv"
        common = dict(
            infile=infile,
            trait=trait,
            state_column="state",
            states="red,blue",
            missing_values=None,
            model="ER",
            rate=0.5,
            rate_bounds=None,
            root_prior="equal",
            target="intnode",
            output="map",
            n_sim=8,
            seed=11,
        )
        asr_main(
            make_args(
                outfile=str(tmp_path / "asr_single.tsv"),
                stochastic_map_out=str(single_out),
                threads=1,
                **common,
            )
        )
        asr_main(
            make_args(
                outfile=str(tmp_path / "asr_threaded.tsv"),
                stochastic_map_out=str(threaded_out),
                threads=4,
                **common,
            )
        )
        single = pd.read_csv(single_out, sep="\t")
        threaded = pd.read_csv(threaded_out, sep="\t")
        pd.testing.assert_frame_equal(single, threaded)
        assert executor_calls == {
            "kwargs": {"max_workers": 4},
            "chunk_sizes": [2, 2, 2, 2],
        }

    def test_stochastic_map_rejects_non_positive_threads(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("(A:1,B:1);", "tree.nwk")
        trait = _write_trait(
            tmp_path,
            [
                {"leaf_name": "A", "state": "red"},
                {"leaf_name": "B", "state": "blue"},
            ],
        )
        args = make_args(
            infile=infile,
            outfile=str(tmp_path / "asr.tsv"),
            trait=trait,
            state_column="state",
            states="red,blue",
            missing_values=None,
            model="ER",
            rate=0.5,
            rate_bounds=None,
            root_prior="equal",
            target="all",
            output="map",
            stochastic_map_out=str(tmp_path / "smap.tsv"),
            n_sim=5,
            seed=1,
            threads=0,
        )
        with pytest.raises(ValueError, match="--threads"):
            asr_main(args)

    @pytest.mark.parametrize("option,value", [("threads", 2.5), ("n_sim", 2.5)])
    def test_stochastic_map_rejects_fractional_counts(
        self, tmp_nwk, tmp_path, option, value
    ):
        infile = tmp_nwk("(A:1,B:1);", "tree.nwk")
        trait = _write_trait(
            tmp_path,
            [
                {"leaf_name": "A", "state": "red"},
                {"leaf_name": "B", "state": "blue"},
            ],
        )
        settings = {
            "infile": infile,
            "outfile": str(tmp_path / "asr.tsv"),
            "trait": trait,
            "state_column": "state",
            "states": "red,blue",
            "missing_values": None,
            "model": "ER",
            "rate": 0.5,
            "rate_bounds": None,
            "root_prior": "equal",
            "target": "all",
            "output": "map",
            "stochastic_map_out": str(tmp_path / "smap.tsv"),
            "n_sim": 5,
            "seed": 1,
            "threads": 1,
        }
        settings[option] = value
        with pytest.raises(ValueError, match="must be an integer"):
            asr_main(make_args(**settings))

    @pytest.mark.parametrize("option", ["n_sim", "threads"])
    def test_stochastic_map_controls_require_output(self, tmp_nwk, tmp_path, option):
        infile = tmp_nwk("(A:1,B:1);", "tree.nwk")
        trait = _write_trait(
            tmp_path,
            [
                {"leaf_name": "A", "state": "red"},
                {"leaf_name": "B", "state": "blue"},
            ],
        )
        settings = {
            "infile": infile,
            "outfile": str(tmp_path / "asr.tsv"),
            "trait": trait,
            "state_column": "state",
            "states": "red,blue",
            "missing_values": None,
            "model": "ER",
            "rate": 0.5,
            "rate_bounds": None,
            "root_prior": "equal",
            "target": "all",
            "output": "map",
            "stochastic_map_out": None,
            "n_sim": None,
            "threads": None,
        }
        settings[option] = 2
        with pytest.raises(ValueError, match="require --stochastic-map-out"):
            asr_main(make_args(**settings))


@pytest.mark.parametrize("states", [2, 3, 16])
def test_packed_mk_fit_matches_log_messages_in_sibling_order(states):
    tree = Tree("((A:0,B:0,C:1e-18):1,D:1,E:0.6,F:10);", parser=1)
    labels = list(map(str, range(states)))
    evidence = {
        "A": np.eye(states)[0],
        "B": np.ones(states),
        "C": np.eye(states)[-1],
        "D": np.arange(1.0, states + 1.0)[::-1],
        "E": np.ones(states),
        "F": np.eye(states)[1],
    }
    posterior, fit = asr.compute_mk_marginals(
        tree, labels, dict.fromkeys(evidence), evidence, rate=0.17
    )
    inside, scales, terms, transitions = asr._compute_log_inside_likelihoods(
        tree, evidence, fit["rate_matrix"]
    )
    prior = fit["root_prior"]
    outside = asr._compute_log_outside_likelihoods(tree, terms, transitions, prior)
    score = asr._mk_root_log_likelihood(prior, inside[tree], scales[tree])
    assert fit["log_likelihood"] == score
    assert asr._mk_scorer(tree, evidence, states)(prior, fit["rate_matrix"]) == score
    assert list(posterior) == list(tree.traverse())
    assert list(fit["log_inside"]) == list(inside)
    matrices = fit["transition_matrices"]
    assert list(matrices) == list(transitions)
    assert matrices[tree["A"]] is matrices[tree["B"]]
    for node in tree.traverse():
        if node is not tree:
            np.testing.assert_array_equal(matrices[node], transitions[node])
        np.testing.assert_array_equal(fit["log_inside"][node], inside[node])
        np.testing.assert_array_equal(
            posterior[node], asr._probabilities_from_logs(inside[node] + outside[node])
        )


def test_small_mk_transition_checks_before_roundoff_correction():
    matrix = np.array([[1.0, -1e-15], [0.75, 0.25]])
    actual = asr._validated_transition_matrix(matrix, 1.0)
    np.testing.assert_array_equal(actual, [[1.0, 0.0], [0.75, 0.25]])
    assert matrix[0, 1] < 0.0
    for value, reason in [(np.nan, "finite"), (-0.1, "negative"), (0.1, "invalid")]:
        matrix[0, 1] = value
        with pytest.raises(ValueError, match=reason):
            asr._validated_transition_matrix(matrix, 1.0)

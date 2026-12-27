import math
from io import StringIO

import pandas as pd
import pytest

from nwkit.consensus import _read_tree_weights, _read_weight_table, consensus_main
from nwkit.util import read_tree
from tests.helpers import make_args
from tests.helpers import write_tree_collection as _write_tree_collection


def test_tree_weights_preserve_weight_parsing_and_reorder_stdin(monkeypatch):
    table = (
        '\ufeff"tree_id"\t"weight"\tnote\n'
        '"2.0"\t0.10000000000000004\t"two\tfields"\n'
        '"10e-1"\t3e-2\t"two\nlines"\n'
    )
    expected = pd.read_csv(StringIO(table), sep="\t")["weight"].tolist()
    monkeypatch.setattr("sys.stdin", StringIO(table))
    assert _read_tree_weights("-", num_trees=2) == expected[::-1]


def test_nul_in_extra_columns_preserves_literal_text_and_weight_rounding(monkeypatch):
    prefix = "x" * 150_000
    text = (
        '\ufeff"weight\x00old"\ttree_id\x00old\t"tree_id"\tweight\tnote\n'
        f'8\t1\t"02.00"\t"0.10000000000000004"\t"{prefix}\t""quoted""\n\x00end"\n'
        "9\t2\t10e-1\t3e-2\tleft\x00right\n"
    )
    table = _read_weight_table(StringIO(text))
    assert table.columns.tolist() == [
        "weight\x00old",
        "tree_id\x00old",
        "tree_id",
        "weight",
        "note",
    ]
    assert table["tree_id"].tolist() == ["02.00", "10e-1"]
    assert table["note"].tolist() == [prefix + '\t"quoted"\n\x00end', "left\x00right"]

    # The exact rounded value depends on the installed pandas version.
    clean = StringIO("weight\n0.10000000000000004\n3e-2\n")
    expected = pd.read_csv(clean, sep="\t")["weight"].tolist()
    monkeypatch.setattr("sys.stdin", StringIO(text))
    assert _read_tree_weights("-", num_trees=2) == expected[::-1]


@pytest.mark.parametrize("quoted", [False, True])
def test_weight_table_accepts_long_fields(quoted):
    note = "x" * 150_000
    field = f'"{note}\t""quoted""\n   \nend"' if quoted else note
    table = _read_weight_table(StringIO(f"weight\tnote\n2\t{field}\n"))
    assert table["weight"].tolist() == [2]
    assert table.at[0, "note"] == (note + '\t"quoted"\n   \nend' if quoted else note)


def test_tree_weights_skip_unquoted_blank_lines():
    table = "  \r\ntree_id\tweight\r\n1\t1\r\n   \r\n2\t2\r\n  \r\n"
    assert _read_tree_weights(StringIO(table), num_trees=2) == [1.0, 2.0]


@pytest.mark.parametrize("row", ['"   "', '""', "\t", "  \t  "])
def test_tree_weights_reject_ragged_whitespace_records(row):
    table = f"tree_id\tweight\tnote\n1\t2\tok\n{row}\n"
    with pytest.raises(ValueError, match="--weight-tsv.*fields"):
        _read_tree_weights(StringIO(table))


def test_tree_weights_reject_text_after_closing_quote():
    table = 'weight\tnote\n2\t"first\nsecond"extra\n'
    with pytest.raises(ValueError, match="--weight-tsv.*malformed"):
        _read_tree_weights(StringIO(table))


@pytest.mark.parametrize("header", ["weight", "tree_id\tweight"])
def test_tree_weights_require_one_row_per_known_tree(header):
    row = "1" if header == "weight" else "1\t1"
    with pytest.raises(ValueError, match="--weight-tsv.*one row per input tree"):
        _read_tree_weights(StringIO(f"{header}\n{row}\n"), num_trees=2)


@pytest.mark.parametrize(
    "weight, message",
    [("0", "positive"), ("-1", "positive"), ("inf", "finite"), ("x", "numeric")],
)
def test_invalid_tree_weights(weight, message):
    with pytest.raises(ValueError, match=message):
        _read_tree_weights(StringIO(f"tree_id\tweight\n1\t{weight}\n"))


class TestConsensusMain:
    def test_one_tip_consensus_outputs_a_direct_leaf(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            ["(A:1);", "(A:3);"],
            name="one_tip.nwk",
        )
        outfile = str(tmp_path / "one_tip_consensus.nwk")
        args = make_args(
            infile=infile,
            outfile=outfile,
            min_freq=0.5,
            reference=None,
            reference_format="auto",
            support_scale="percent",
            method="greedy",
            branch_length="mean",
            weight_tsv=None,
            threads=1,
        )

        consensus_main(args)

        tree = read_tree(outfile, format="auto", quoted_node_names=True, quiet=True)
        assert tree.is_leaf
        assert tree.name == "A"
        assert tree.dist == pytest.approx(2.0)
        assert (tmp_path / "one_tip_consensus.nwk").read_text() == "A:2;"

    def test_one_tip_consensus_is_branch_length_idempotent(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            ["A:2;"],
            name="direct_one_tip.nwk",
        )
        outfile = str(tmp_path / "direct_one_tip_consensus.nwk")
        args = make_args(
            infile=infile,
            outfile=outfile,
            min_freq=0.5,
            reference=None,
            reference_format="auto",
            support_scale="percent",
            method="greedy",
            branch_length="mean",
            weight_tsv=None,
            threads=1,
        )

        consensus_main(args)

        tree = read_tree(outfile, format="auto", quoted_node_names=True, quiet=True)
        assert tree.is_leaf
        assert tree.name == "A"
        assert tree.dist == pytest.approx(2.0)
        assert (tmp_path / "direct_one_tip_consensus.nwk").read_text() == "A:2;"

    def test_direct_and_wrapped_one_tip_lengths_are_both_observed(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            ["A:2;", "(A:4);"],
            name="mixed_one_tip.nwk",
        )
        outfile = str(tmp_path / "mixed_one_tip_consensus.nwk")
        args = make_args(
            infile=infile,
            outfile=outfile,
            min_freq=0.5,
            reference=None,
            reference_format="auto",
            support_scale="percent",
            method="greedy",
            branch_length="mean",
            weight_tsv=None,
            threads=1,
        )

        consensus_main(args)

        tree = read_tree(outfile, format="auto", quoted_node_names=True, quiet=True)
        assert tree.is_leaf
        assert tree.name == "A"
        assert tree.dist == pytest.approx(3.0)

    def test_threaded_consensus_matches_single_thread(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:2):1,(C:3,D:4):5);",
                "((A:5,B:6):3,(C:7,D:8):9);",
                "((A:1,C:1):1,(B:1,D:1):1);",
            ],
            name="threaded.nwk",
        )
        single_out = str(tmp_path / "single.nwk")
        threaded_out = str(tmp_path / "threaded.nwk")
        common = dict(
            infile=infile,
            min_freq=0.5,
            reference=None,
            reference_format="auto",
            support_scale="percent",
            method="greedy",
            branch_length="mean",
            weight_tsv=None,
        )

        consensus_main(make_args(outfile=single_out, threads=1, **common))
        consensus_main(make_args(outfile=threaded_out, threads=2, **common))

        assert (
            read_tree(
                single_out, format="auto", quoted_node_names=True, quiet=True
            ).write()
            == read_tree(
                threaded_out,
                format="auto",
                quoted_node_names=True,
                quiet=True,
            ).write()
        )

    def test_strict_consensus_removes_conflicting_clades(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,C:1):1,(B:1,D:1):1);",
            ],
            name="strict.nwk",
        )
        outfile = str(tmp_path / "strict_consensus.nwk")
        args = make_args(
            infile=infile,
            outfile=outfile,
            min_freq=0.5,
            reference=None,
            reference_format="auto",
            support_scale="percent",
            method="strict",
            branch_length="none",
            weight_tsv=None,
        )
        consensus_main(args)
        tree = read_tree(outfile, format="auto", quoted_node_names=True, quiet=True)
        assert {frozenset(child.leaf_names()) for child in tree.get_children()} == {
            frozenset({"A"}),
            frozenset({"B"}),
            frozenset({"C"}),
            frozenset({"D"}),
        }

    @pytest.mark.parametrize("method", ["greedy", "majority"])
    def test_builds_majority_consensus_tree(self, tmp_path, method):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,C:1):1,(B:1,D:1):1);",
            ],
        )
        outfile = str(tmp_path / "consensus.nwk")
        args = make_args(
            infile=infile,
            outfile=outfile,
            min_freq=0.5,
            reference=None,
            reference_format="auto",
            support_scale="percent",
            method=method,
            branch_length="none",
            weight_tsv=None,
        )
        consensus_main(args)
        tree = read_tree(outfile, format="auto", quoted_node_names=True, quiet=True)
        root_children = {frozenset(child.leaf_names()) for child in tree.get_children()}
        assert root_children == {frozenset({"A", "B"}), frozenset({"C", "D"})}
        assert abs(tree.common_ancestor(["A", "B"]).support - (200.0 / 3.0)) < 1e-4
        assert abs(tree.common_ancestor(["C", "D"]).support - (200.0 / 3.0)) < 1e-4

    def test_transfers_consensus_support_to_reference_tree(self, tmp_path, tmp_nwk):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,C:1):1,(B:1,D:1):1);",
            ],
        )
        reference = tmp_nwk("((A:5,C:6):7,(B:8,D:9):10);", "reference.nwk")
        outfile = str(tmp_path / "reference_supported.nwk")
        args = make_args(
            infile=infile,
            outfile=outfile,
            min_freq=0.5,
            reference=reference,
            reference_format="auto",
            support_scale="percent",
            method="greedy",
            branch_length="median",
            weight_tsv=None,
        )
        consensus_main(args)
        tree = read_tree(outfile, format="auto", quoted_node_names=True, quiet=True)
        assert abs(tree.common_ancestor(["A", "C"]).support - (100.0 / 3.0)) < 1e-4
        assert abs(tree.common_ancestor(["B", "D"]).support - (100.0 / 3.0)) < 1e-4
        assert tree.common_ancestor(["A", "C"]).dist == 7.0
        assert {leaf.name: leaf.dist for leaf in tree.leaves()} == {
            "A": 5.0,
            "B": 8.0,
            "C": 6.0,
            "D": 9.0,
        }

    def test_rejects_mismatched_leaf_sets(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,B:1):1,(C:1,E:1):1);",
            ],
        )
        args = make_args(
            infile=infile,
            outfile="-",
            min_freq=0.5,
            reference=None,
            reference_format="auto",
            support_scale="percent",
            method="greedy",
            branch_length="none",
            weight_tsv=None,
        )
        with pytest.raises(ValueError, match="Leaf labels must be identical"):
            consensus_main(args)

    @pytest.mark.parametrize(
        "table",
        [
            "weight\n3.0\n1.0\n",
            "tree_id\tweight\n2e0\t1.0\n1.00\t3.0\n",
            "tree_id\x00old\tweight\n2\t3.0\n1\t1.0\n",
        ],
    )
    def test_weighted_consensus_prefers_heavier_tree(self, tmp_path, table):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,C:1):1,(B:1,D:1):1);",
            ],
            name="weighted.nwk",
        )
        weight_tsv = tmp_path / "weights.tsv"
        weight_tsv.write_text(table)
        outfile = str(tmp_path / "weighted_consensus.nwk")
        args = make_args(
            infile=infile,
            outfile=outfile,
            min_freq=0.5,
            reference=None,
            reference_format="auto",
            support_scale="percent",
            method="greedy",
            branch_length="none",
            weight_tsv=str(weight_tsv),
        )
        consensus_main(args)
        tree = read_tree(outfile, format="auto", quoted_node_names=True, quiet=True)
        assert {frozenset(child.leaf_names()) for child in tree.get_children()} == {
            frozenset({"A", "B"}),
            frozenset({"C", "D"}),
        }
        assert abs(tree.common_ancestor(["A", "B"]).support - 75.0) < 1e-6

    @pytest.mark.parametrize(
        "threshold,keep_ab",
        [
            (math.nextafter(0.9, 0.0), True),
            (0.9, True),
            (math.nextafter(0.9, 1.0), False),
        ],
    )
    def test_greedy_compares_rounded_weighted_frequency(
        self, tmp_path, threshold, keep_ab
    ):
        weights = tmp_path / "weights.tsv"
        weights.write_text("weight\n9\n1\n")
        args = make_args(
            infile=_write_tree_collection(tmp_path, ["((A,B),C);", "((A,C),B);"]),
            outfile=str(tmp_path / "consensus.nwk"),
            reference=None,
            method="greedy",
            min_freq=threshold,
            support_scale="proportion",
            weight_tsv=str(weights),
        )

        consensus_main(args)

        tree = read_tree(args.outfile, format=0, quoted_node_names=True, quiet=True)
        ab = tree.common_ancestor(["A", "B"])
        if keep_ab:
            assert set(ab.leaf_names()) == {"A", "B"}
            assert ab.support == 0.9
        else:
            assert len(tree.children) == 3

    @pytest.mark.parametrize("method,min_freq", [("strict", 0.5), ("greedy", 1.0)])
    @pytest.mark.parametrize("branch_length,expected", [("mean", 10), ("median", 1)])
    def test_unanimous_clade_keeps_weighted_lengths(
        self, tmp_path, method, min_freq, branch_length, expected
    ):
        infile = _write_tree_collection(
            tmp_path, ["((A:2,B:1):1,C:1);"] + ["((A:21,B:1):20,C:1);"] * 9
        )
        weights = tmp_path / "weights.tsv"
        weights.write_text("weight\n1\n" + "0.1\n" * 9)
        args = make_args(
            infile=infile,
            outfile=str(tmp_path / "consensus.nwk"),
            reference=None,
            method=method,
            min_freq=min_freq,
            support_scale="percent",
            branch_length=branch_length,
            weight_tsv=str(weights),
        )

        consensus_main(args)

        tree = read_tree(args.outfile, format=0, quoted_node_names=True, quiet=True)
        ab = tree.common_ancestor(["A", "B"])
        assert set(ab.leaf_names()) == {"A", "B"}
        assert ab.support == 100
        assert ab.dist == expected
        assert next(tree.search_nodes(name="A")).dist == expected + 1

    @pytest.mark.parametrize("method,min_freq", [("strict", 0.5), ("greedy", 1.0)])
    def test_tiny_weight_conflict_in_second_worker_chunk(
        self, tmp_path, method, min_freq
    ):
        # The first tree is parsed separately, then two chunks of 32 trees.
        infile = _write_tree_collection(
            tmp_path, ["((A,B),(C,(D,E)));"] * 64 + ["((A,C),(B,(D,E)));"]
        )
        weights = tmp_path / "weights.tsv"
        weights.write_text("weight\n0.5\n" + "1\n" * 63 + "1e-20\n")
        args = make_args(
            infile=infile,
            outfile=str(tmp_path / "consensus.nwk"),
            reference=None,
            method=method,
            min_freq=min_freq,
            comparison="unrooted",
            support_scale="proportion",
            weight_tsv=str(weights),
            threads=2,
        )

        consensus_main(args)

        tree = read_tree(args.outfile, format=0, quoted_node_names=True, quiet=True)
        assert {
            tuple(sorted(node.leaf_names())): node.support
            for node in tree.traverse()
            if not node.is_root and not node.is_leaf
        } == {("D", "E"): 1.0}

    @pytest.mark.parametrize("method,min_freq", [("strict", 0.5), ("greedy", 1.0)])
    def test_reference_support_uses_weights_even_at_unanimity_threshold(
        self, tmp_path, tmp_nwk, method, min_freq
    ):
        infile = _write_tree_collection(tmp_path, ["((A,B),C);", "((A,C),B);"])
        weights = tmp_path / "weights.tsv"
        weights.write_text("weight\n3\n1\n")
        args = make_args(
            infile=infile,
            outfile=str(tmp_path / "reference_supported.nwk"),
            reference=tmp_nwk("((A:1,B:1):7,C:1);"),
            reference_format="auto",
            method=method,
            min_freq=min_freq,
            support_scale="percent",
            weight_tsv=str(weights),
        )

        consensus_main(args)

        tree = read_tree(args.outfile, format=0, quoted_node_names=True, quiet=True)
        ab = tree.common_ancestor(["A", "B"])
        assert ab.support == 75
        assert ab.dist == 7

    def test_consensus_can_average_branch_lengths(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:2):1,(C:3,D:4):5);",
                "((A:5,B:6):3,(C:7,D:8):9);",
            ],
            name="branch_lengths.nwk",
        )
        outfile = str(tmp_path / "branch_length_consensus.nwk")
        args = make_args(
            infile=infile,
            outfile=outfile,
            min_freq=0.5,
            reference=None,
            reference_format="auto",
            support_scale="percent",
            method="majority",
            branch_length="mean",
            weight_tsv=None,
        )
        consensus_main(args)
        tree = read_tree(outfile, format="auto", quoted_node_names=True, quiet=True)
        assert abs(tree.common_ancestor(["A", "B"]).dist - 2.0) < 1e-6
        assert abs(next(tree.search_nodes(name="A")).dist - 3.0) < 1e-6

    def test_extreme_finite_weights_are_normalized_before_aggregation(
        self,
        tmp_path,
    ):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:2):1,(C:3,D:4):5);",
                "((A:5,B:6):3,(C:7,D:8):9);",
            ],
            name="extreme_weights.nwk",
        )
        weight_tsv = tmp_path / "extreme_weights.tsv"
        pd.DataFrame({"weight": [1e308, 1e308]}).to_csv(
            weight_tsv,
            sep="\t",
            index=False,
        )
        outfile = str(tmp_path / "extreme_weight_consensus.nwk")

        consensus_main(
            make_args(
                infile=infile,
                outfile=outfile,
                min_freq=0.5,
                reference=None,
                reference_format="auto",
                support_scale="proportion",
                method="strict",
                branch_length="mean",
                weight_tsv=str(weight_tsv),
            )
        )

        tree = read_tree(
            outfile,
            format="auto",
            quoted_node_names=True,
            quiet=True,
        )
        assert tree.common_ancestor(["A", "B"]).support == pytest.approx(1.0)
        assert tree.common_ancestor(["A", "B"]).dist == pytest.approx(2.0)
        assert next(tree.search_nodes(name="A")).dist == pytest.approx(3.0)

    @pytest.mark.parametrize("comparison", ["rooted", "unrooted"])
    @pytest.mark.parametrize("threads", [1, 2])
    def test_mean_branch_lengths_avoid_overflow(
        self,
        tmp_path,
        comparison,
        threads,
    ):
        infile = _write_tree_collection(
            tmp_path,
            [
                "(A:1e308,B:1e308,(C:1e308,D:1e308):1e308);",
                "(A:1e308,B:1e308,(C:1e308,D:1e308):1e308);",
            ],
            name="large_branch_lengths_{}_{}.nwk".format(
                comparison,
                threads,
            ),
        )
        outfile = str(
            tmp_path
            / "large_branch_consensus_{}_{}.nwk".format(
                comparison,
                threads,
            )
        )

        consensus_main(
            make_args(
                infile=infile,
                outfile=outfile,
                min_freq=0.5,
                reference=None,
                reference_format="auto",
                support_scale="proportion",
                method="strict",
                comparison=comparison,
                branch_length="mean",
                weight_tsv=None,
                threads=threads,
            )
        )

        tree = read_tree(
            outfile,
            format="auto",
            quoted_node_names=True,
            quiet=True,
        )
        assert tree.common_ancestor(["C", "D"]).dist == pytest.approx(1e308)
        assert all(
            math.isfinite(float(node.dist))
            for node in tree.traverse()
            if node.dist is not None
        )

    def test_singleton_clades_are_counted_once_and_lengths_are_collapsed(
        self, tmp_path
    ):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((((A:1,B:1):2):3,C:1):1,D:1);",
                "(((A:1,B:1):4,C:1):1,D:1);",
            ],
            name="singleton_clades.nwk",
        )
        outfile = str(tmp_path / "singleton_consensus.nwk")
        args = make_args(
            infile=infile,
            outfile=outfile,
            min_freq=0.5,
            reference=None,
            reference_format="auto",
            support_scale="percent",
            method="strict",
            branch_length="mean",
            weight_tsv=None,
        )

        consensus_main(args)

        tree = read_tree(outfile, format="auto", quoted_node_names=True, quiet=True)
        ab = tree.common_ancestor(["A", "B"])
        assert ab.support == pytest.approx(100.0)
        assert ab.dist == pytest.approx(4.5)

    def test_consensus_accepts_its_own_root_polytomy_output(self, tmp_path):
        first_input = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,C:1):1,(B:1,D:1):1);",
            ],
            name="conflicting.nwk",
        )
        first_output = str(tmp_path / "polytomy.nwk")
        common = dict(
            min_freq=0.5,
            reference=None,
            reference_format="auto",
            support_scale="percent",
            method="strict",
            branch_length="none",
            weight_tsv=None,
        )
        consensus_main(make_args(infile=first_input, outfile=first_output, **common))

        second_output = str(tmp_path / "polytomy_roundtrip.nwk")
        consensus_main(make_args(infile=first_output, outfile=second_output, **common))

        tree = read_tree(
            second_output, format="auto", quoted_node_names=True, quiet=True
        )
        assert {frozenset(child.leaf_names()) for child in tree.get_children()} == {
            frozenset({"A"}),
            frozenset({"B"}),
            frozenset({"C"}),
            frozenset({"D"}),
        }

    def test_unrooted_consensus_is_independent_of_newick_root_position(
        self,
        tmp_path,
    ):
        infile = _write_tree_collection(
            tmp_path,
            [
                "(A,B,(C,(D,E)));",
                "(D,E,(C,(A,B)));",
            ],
            name="rerooted-unrooted.nwk",
        )
        outfile = str(tmp_path / "unrooted-consensus.nwk")
        args = make_args(
            infile=infile,
            outfile=outfile,
            min_freq=0.5,
            reference=None,
            reference_format="auto",
            support_scale="proportion",
            method="greedy",
            comparison="unrooted",
            branch_length="none",
            weight_tsv=None,
        )

        consensus_main(args)

        tree = read_tree(outfile, format=0, quoted_node_names=True, quiet=True)
        assert tree.common_ancestor(["D", "E"]).support == pytest.approx(1.0)
        assert tree.common_ancestor(["C", "D", "E"]).support == pytest.approx(1.0)

    @pytest.mark.parametrize(
        "tree_ids",
        [
            ["1.5", "2.0"],
            ["1.00000000000000000001"],
            ["1000000000000000000000000000000"],
            ["1e10000"],
            ["1e9999999999999999999999999"],
            ["1e-10000"],
            ["1e_0"],
            ["1\x00.5"],
            ["inf"],
            [""],
            ["0"],
            ["1", "3"],
            ["1.0", "10e-1"],
        ],
    )
    def test_weight_tsv_rejects_invalid_tree_ids(self, tmp_path, tree_ids):
        infile = _write_tree_collection(
            tmp_path,
            ["((A:1,B:1):1,(C:1,D:1):1);"] * len(tree_ids),
            name="weighted_invalid.nwk",
        )
        weight_tsv = tmp_path / "weights.tsv"
        weight_tsv.write_text(
            "tree_id\tweight\n" + "".join(f"{tree_id}\t1\n" for tree_id in tree_ids)
        )
        outfile = tmp_path / "consensus.nwk"
        outfile.write_text("original tree\n")
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            min_freq=0.5,
            reference=None,
            reference_format="auto",
            support_scale="percent",
            method="greedy",
            branch_length="none",
            weight_tsv=str(weight_tsv),
        )
        with pytest.raises(ValueError, match="tree_id") as error:
            consensus_main(args)
        assert "--weight-tsv" in str(error.value)
        assert outfile.read_text() == "original tree\n"

    def test_nul_in_quoted_weight_leaves_stdout_empty(
        self, tmp_path, monkeypatch, capsys
    ):
        monkeypatch.setattr("sys.stdin", StringIO('weight\n"3\x00bad"\n'))
        args = make_args(
            infile=_write_tree_collection(tmp_path, ["((A:1,B:1):1,C:1);"]),
            min_freq=0.5,
            reference=None,
            support_scale="percent",
            weight_tsv="-",
        )
        with pytest.raises(ValueError, match="--weight-tsv.*'weight'"):
            consensus_main(args)
        assert capsys.readouterr().out == ""

    def test_weight_tsv_rejects_nan_weights(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,C:1):1,(B:1,D:1):1);",
            ],
            name="weighted_nan.nwk",
        )
        weight_tsv = tmp_path / "weights.tsv"
        pd.DataFrame({"weight": [float("nan"), 1.0]}).to_csv(
            weight_tsv, sep="\t", index=False
        )
        args = make_args(
            infile=infile,
            outfile="-",
            min_freq=0.5,
            reference=None,
            reference_format="auto",
            support_scale="percent",
            method="greedy",
            branch_length="none",
            weight_tsv=str(weight_tsv),
        )
        with pytest.raises(ValueError, match="weight"):
            consensus_main(args)


def test_unanimity_compares_integer_counts_before_division():
    from nwkit.consensus import _select_consensus_masks

    total = 2**54
    counts = {0b0011: total - 1, 0b1100: total}
    assert (total - 1) / total == 1.0
    assert _select_consensus_masks(counts, total, 1.0, exact_counts=True) == [
        (0b1100, total, 1.0)
    ]


def test_exact_consensus_counts_keep_greedy_order_among_conflicting_half_ties():
    from nwkit.consensus import _select_consensus_masks

    weights = {
        0b110000: 4.0,
        0b001111: 4.0,
        0b000011: 2.0,
        0b001100: 2.0,
        0b000101: 2.0,
        0b001010: 2.0,
    }

    result = _select_consensus_masks(weights, 4.0, 0.5, exact_counts=True)

    assert [mask for mask, _, _ in result] == [0b001111, 0b110000, 0b000011, 0b001100]


@pytest.mark.parametrize("reverse_masks", [False, True])
def test_build_consensus_subtree_preserves_noncontiguous_clades_and_leaf_order(
    reverse_masks,
):
    from nwkit.consensus import _build_consensus_subtree

    # Only A/C/E/F belong to this parent; B/D is a selected clade elsewhere.
    masks = [0b010101, 0b000101, 0b001010]
    if reverse_masks:
        masks.reverse()
    tree = _build_consensus_subtree(
        parent_mask=0b110101,
        selected_masks=masks,
        support_by_mask={0b000101: 54.25, 0b010101: 0, 0b110101: 77},
        dist_by_mask={1: None, 4: 0.0, 16: 1.25, 32: 2.0, 5: -2.0, 53: 2.5},
        bit_to_name={1 << i: name for i, name in enumerate("ABCDEF")},
        bit_to_order={1: 3, 2: 2, 4: 0, 8: 6, 16: 5, 32: 1},
        all_mask=0b111111,
    )

    assert list(tree.leaf_names()) == ["C", "A", "E", "F"]
    assert [list(child.leaf_names()) for child in tree.children] == [
        ["C", "A", "E"],
        ["F"],
    ]
    inner = tree.children[0]
    pair = inner.children[0]
    assert [child.name for child in pair.children] == ["C", "A"]
    assert (tree.dist, tree.support) == (2.5, 77)
    assert (inner.dist, inner.support) == (None, 0)
    assert (pair.dist, pair.support) == (-2.0, 54.25)
    assert [leaf.dist for leaf in tree.leaves()] == [0.0, None, 1.25, 2.0]


def test_build_consensus_tree_preserves_deep_clade_hierarchy():
    from nwkit.consensus import _build_consensus_tree

    n = 2048
    tree = _build_consensus_tree(
        ["tip_{}".format(i) for i in range(n)],
        (1 << n) - 1,
        [(1 << size) - 1 for size in range(n - 1, 1, -1)],
        {},
        {},
    )

    assert list(tree.leaf_names()) == ["tip_{}".format(i) for i in range(n)]
    assert sum(1 for _ in tree.traverse()) == 2 * n - 1
    assert tree.dist is None
    assert tree.support is None
    current = tree
    for size in range(n, 2, -1):
        assert len(current.children) == 2
        assert current.children[1].name == "tip_{}".format(size - 1)
        current = current.children[0]
    assert [child.name for child in current.children] == ["tip_0", "tip_1"]

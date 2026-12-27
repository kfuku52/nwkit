import numpy as np
import pandas as pd
import pytest
from ete4 import Tree

from nwkit.cli import main
from nwkit.sample import (
    _leaf_path_edges,
    _path_gain,
    _select_tree_max_pd,
    _select_tree_ranked,
    apply_filters,
    parse_filter_spec,
    sample_main,
    select_max_pd,
    select_ranked,
    sort_candidates,
)
from nwkit.util import read_tree
from tests.helpers import make_args


def make_sample_args(**kwargs):
    defaults = {
        "trait": None,
        "n": 1,
        "method": "max-pd",
        "filter": [],
        "rank": [],
        "allow_fewer": False,
        "report": None,
    }
    defaults.update(kwargs)
    return make_args(**defaults)


class TestFilterAndRankParsing:
    @pytest.mark.parametrize("missing", [None, np.nan, pd.NA])
    @pytest.mark.parametrize(
        "direction,expected", [("asc", ["B", "C", "A"]), ("desc", ["C", "B", "A"])]
    )
    def test_text_ranks_keep_missing_values_last(self, missing, direction, expected):
        dataframe = pd.DataFrame(
            {"leaf_name": ["A", "B", "C"], "quality": [missing, "apple", "zebra"]}
        )
        ranked = sort_candidates(dataframe, [f"quality:{direction}"])
        assert ranked["leaf_name"].tolist() == expected
        assert pd.isna(ranked.iloc[-1]["quality"])

    def test_rank_helpers_do_not_overwrite_metadata_or_duplicate_indices(self):
        dataframe = pd.DataFrame(
            {
                "leaf_name": ["A", "B"],
                "score": [2, 1],
                "__nwkit_rank_0_score": ["keep A", "keep B"],
            },
            index=[5, 5],
        )
        ranked = sort_candidates(dataframe, ["score:asc"])
        pd.testing.assert_frame_equal(ranked, dataframe.iloc[[1, 0]])

    def test_parse_filter_spec_accepts_threshold_expression(self):
        assert parse_filter_spec("busco_complete_pct:ge:80") == (
            "busco_complete_pct",
            "ge",
            "80",
        )

    def test_parse_filter_spec_rejects_invalid_operator(self):
        with pytest.raises(ValueError, match="Invalid --filter operator"):
            parse_filter_spec("busco_complete_pct:min:80")

    def test_apply_filters_supports_numeric_bounds(self):
        dataframe = pd.DataFrame(
            {
                "leaf_name": ["A", "B", "C"],
                "busco_complete_pct": [90, 75, 85],
                "num_seq": [50000, 10000, 300000],
            }
        )
        filtered = apply_filters(
            dataframe,
            ["busco_complete_pct:ge:80", "num_seq:le:200000"],
        )
        assert filtered["leaf_name"].tolist() == ["A"]

    def test_sort_candidates_uses_multiple_rank_columns(self):
        dataframe = pd.DataFrame(
            {
                "leaf_name": ["A", "B", "C"],
                "busco_complete_pct": [90, 95, 95],
                "num_seq": [50000, 100000, 75000],
            }
        )
        ranked = sort_candidates(
            dataframe,
            ["busco_complete_pct:desc", "num_seq:asc"],
        )
        assert ranked["leaf_name"].tolist() == ["C", "B", "A"]


class TestSampleMain:
    @pytest.mark.parametrize("with_report", [False, True])
    def test_filter_and_rank_use_original_report_columns(self, tmp_path, with_report):
        trait = tmp_path / "traits.tsv"
        trait.write_text(
            "leaf_name\tscore\tpd_gain\tpd_gain_x\tpd_gain_y\tpd_gain_input\t"
            "pd_gain_input_2\tpd_total\tsample_order\n"
            "A\t1\t10\tax\tay\ta1\ta2\tkeep\t8\n"
            "B\t2\t20\tbx\tby\tb1\tb2\tkeep\t9\n"
            "C\t3\t30\tcx\tcy\tc1\tc2\tdrop\t7\n"
        )
        tree = tmp_path / "selected.nwk"
        report = tmp_path / "report.tsv"
        command = [
            "sample",
            "-i",
            "((A:1,B:1):2,C:4);",
            "-o",
            str(tree),
            "-n",
            "2",
            "--trait",
            str(trait),
            "--filter",
            "pd_total:eq:keep",
            "--rank",
            "pd_gain:desc",
        ]
        if with_report:
            command += ["--report", str(report)]

        main(command)

        assert set(read_tree(str(tree), "auto", True, quiet=True).leaf_names()) == {
            "A",
            "B",
        }
        if with_report:
            assert report.read_text() == (
                "sample_order\tleaf_name\tpd_gain\tpd_total\tscore\tpd_gain_input_3\t"
                "pd_gain_x\tpd_gain_y\tpd_gain_input\tpd_gain_input_2\tpd_total_input\t"
                "sample_order_input\n"
                "1\tB\t3.0\t3.0\t2\t20\tbx\tby\tb1\tb2\tkeep\t9\n"
                "2\tA\t1.0\t4.0\t1\t10\tax\tay\ta1\ta2\tkeep\t8\n"
            )

    def test_report_can_be_reused_as_traits(self, tmp_path):
        trait = tmp_path / "traits.tsv"
        trait.write_text("leaf_name\tpd_gain\nA\ta\nB\tb\nC\tc\n")
        tree = tmp_path / "first.nwk"
        report = tmp_path / "first.tsv"
        sample_main(
            make_sample_args(
                infile="((A:1,B:1):2,C:4);",
                outfile=str(tree),
                n=2,
                trait=str(trait),
                report=str(report),
            )
        )
        assert report.read_text() == (
            "sample_order\tleaf_name\tpd_gain\tpd_total\tpd_gain_input\n"
            "1\tC\t4.0\t4.0\tc\n"
            "2\tA\t3.0\t7.0\ta\n"
        )

        second = tmp_path / "second.tsv"
        sample_main(
            make_sample_args(
                infile=str(tree),
                outfile=str(tmp_path / "second.nwk"),
                n=2,
                trait=str(report),
                method="ranked",
                rank=["sample_order:desc"],
                report=str(second),
            )
        )
        assert second.read_text() == (
            "sample_order\tleaf_name\tpd_gain\tpd_total\tsample_order_input\t"
            "pd_gain_input_2\tpd_total_input\tpd_gain_input\n"
            "1\tA\t3.0\t3.0\t2\t3.0\t7.0\ta\n"
            "2\tC\t4.0\t7.0\t1\t4.0\t4.0\tc\n"
        )

    @pytest.mark.parametrize("method", ["ranked", "max-pd"])
    def test_selected_tip_shares_internal_node_name(self, tmp_path, method):
        trait = tmp_path / "trait.tsv"
        trait.write_text("leaf_name\tscore\nA\t2\nB\t1\nC\t3\n", encoding="utf-8")
        out_tree = tmp_path / "sampled.nwk"
        report = tmp_path / "sampled.tsv"
        args = make_sample_args(
            infile="((A:1,B:1)C:2,C:4);",
            format=1,
            outfile=str(out_tree),
            trait=str(trait),
            method=method,
            rank=["score:desc"],
            n=2,
            report=str(report),
        )

        sample_main(args)

        tree = read_tree(str(out_tree), 1, True, quiet=True)
        assert sorted(
            (leaf.name, tree.get_distance(tree, leaf)) for leaf in tree.leaves()
        ) == [("A", 3), ("C", 4)]
        assert pd.read_csv(report, sep="\t").to_dict("list") == {
            "sample_order": [1, 2],
            "leaf_name": ["C", "A"],
            "pd_gain": [4, 3],
            "pd_total": [4, 7],
            "score": [3, 2],
        }

    def test_duplicate_leaf_labels_raise_clear_error(self):
        args = make_sample_args(infile="((A:1,A:2)C:2,C:4);", format=1)
        with pytest.raises(ValueError, match="Duplicated leaf labels"):
            sample_main(args)

    @pytest.mark.parametrize("stdout_fails", [False, True])
    def test_report_and_stdout_are_committed_together(
        self, monkeypatch, tmp_path, capsys, stdout_fails
    ):
        import nwkit.sample as sample_module

        infile = tmp_path / "input.nwk"
        infile.write_text("(A:1,B:2)R;")
        report = tmp_path / "report.tsv"
        report.write_text("original report")
        args = make_sample_args(infile=str(infile), outfile="-", report=str(report))
        if stdout_fails:

            class BrokenStdout:
                def write(self, text):
                    raise BrokenPipeError("injected broken stdout")

            monkeypatch.setattr(sample_module.sys, "stdout", BrokenStdout())
            with pytest.raises(BrokenPipeError, match="injected broken stdout"):
                sample_main(args)
            assert report.read_text() == "original report"
        else:
            sample_main(args)
            tree_text = capsys.readouterr().out
            assert tree_text.endswith("\n")
            tree = read_tree(tree_text, "auto", True, quiet=True)
            assert list(tree.leaf_names()) == ["B"]
            assert pd.read_csv(report, sep="\t")["leaf_name"].tolist() == ["B"]
        assert set(tmp_path.iterdir()) == {infile, report}

    def test_commit_failure_restores_both_outputs(self, monkeypatch, tmp_path):
        from nwkit import output_transaction as transaction_module

        infile = tmp_path / "input.nwk"
        infile.write_text("(A:1,B:2)R;")
        outfile = tmp_path / "output.nwk"
        outfile.write_text("original tree")
        report = tmp_path / "report.tsv"
        report.write_text("original report")
        original_replace = transaction_module.replace_output
        calls = 0

        def fail_second(source, target):
            nonlocal calls
            calls += 1
            if calls == 2:
                raise OSError("injected second output failure")
            original_replace(source, target)

        monkeypatch.setattr(transaction_module, "replace_output", fail_second)
        with pytest.raises(OSError, match="injected second output failure"):
            sample_main(
                make_sample_args(
                    infile=str(infile), outfile=str(outfile), report=str(report)
                )
            )
        assert outfile.read_text() == "original tree"
        assert report.read_text() == "original report"
        assert set(tmp_path.iterdir()) == {infile, outfile, report}

    def test_report_survives_invalid_tree_destination(self, tmp_path):
        infile = tmp_path / "input.nwk"
        infile.write_text("(A:1,B:2)R;")
        outfile = tmp_path / "tree-directory"
        outfile.mkdir()
        report = tmp_path / "report.tsv"
        report.write_text("original report")
        with pytest.raises((ValueError, OSError)):
            sample_main(
                make_sample_args(
                    infile=str(infile), outfile=str(outfile), report=str(report)
                )
            )
        assert report.read_text() == "original report"

    def test_outputs_survive_tree_serialization_failure(self, monkeypatch, tmp_path):
        import nwkit.tree_outputs as sample_module

        infile = tmp_path / "input.nwk"
        infile.write_text("(A:1,B:2)R;")
        outfile = tmp_path / "output.nwk"
        outfile.write_text("original tree")
        report = tmp_path / "report.tsv"
        report.write_text("original report")

        def fail_write(*args, **kwargs):
            raise OSError("injected tree serialization failure")

        monkeypatch.setattr(sample_module, "write_tree", fail_write)
        with pytest.raises(OSError, match="injected tree serialization"):
            sample_main(
                make_sample_args(
                    infile=str(infile), outfile=str(outfile), report=str(report)
                )
            )
        assert report.read_text() == "original report"
        assert outfile.read_text() == "original tree"

    def test_select_max_pd_matches_reference_greedy_order(self):
        tree = Tree("(((A:1.5,B:0.5):2,C:1):1,(D:3,(E:1,F:1):2):1);", parser=1)
        candidate_order = ["C", "E", "A", "F", "D", "B"]
        leaf_by_name = {leaf.name: leaf for leaf in tree.leaves()}
        path_edges_by_leaf = {
            leaf_name: _leaf_path_edges(leaf_by_name[leaf_name])
            for leaf_name in candidate_order
        }

        covered_edges = set()
        expected = []
        pd_total = 0.0
        for _ in range(4):
            best_leaf = None
            best_gain = None
            for leaf_name in candidate_order:
                if any(row["leaf_name"] == leaf_name for row in expected):
                    continue
                gain = _path_gain(path_edges_by_leaf[leaf_name], covered_edges)
                if best_leaf is None or gain > best_gain:
                    best_leaf = leaf_name
                    best_gain = gain
            for edge, _length in path_edges_by_leaf[best_leaf]:
                covered_edges.add(edge)
            pd_total += best_gain
            expected.append(
                {"leaf_name": best_leaf, "pd_gain": best_gain, "pd_total": pd_total}
            )

        assert select_max_pd(candidate_order, path_edges_by_leaf, 4) == expected
        assert _select_tree_max_pd(tree, candidate_order, 4) == expected

    def test_max_pd_retains_small_differences_below_a_large_shared_edge(self):
        tree = Tree("((A:1,B:2):1e308,C:3);", parser=1)
        candidate_order = ["A", "B"]
        leaf_by_name = {leaf.name: leaf for leaf in tree.leaves()}
        path_edges_by_leaf = {
            leaf_name: _leaf_path_edges(leaf_by_name[leaf_name])
            for leaf_name in candidate_order
        }

        selected = select_max_pd(candidate_order, path_edges_by_leaf, 2)

        assert [row["leaf_name"] for row in selected] == ["B", "A"]
        assert selected[1]["pd_gain"] == pytest.approx(1.0)
        assert _select_tree_max_pd(tree, candidate_order, 2) == selected

    def test_ranked_pd_retains_uncovered_small_edge_after_large_path(self):
        tree = Tree("((A:1,B:2):1e308,C:3);", parser=1)
        candidate_order = ["A", "B"]
        leaf_by_name = {leaf.name: leaf for leaf in tree.leaves()}
        path_edges_by_leaf = {
            leaf_name: _leaf_path_edges(leaf_by_name[leaf_name])
            for leaf_name in candidate_order
        }

        selected = select_ranked(candidate_order, path_edges_by_leaf, 2)

        assert [row["leaf_name"] for row in selected] == ["A", "B"]
        assert selected[1]["pd_gain"] == pytest.approx(2.0)
        assert _select_tree_ranked(tree, candidate_order, 2) == selected

    @pytest.mark.parametrize("method", ["max-pd", "ranked"])
    @pytest.mark.parametrize(
        ("newick", "n", "match"),
        [
            ("(A:-1,B:1,C:1);", 1, "finite"),
            (
                "((A:1e308,B:1):1e308,C:1);",
                1,
                "gain exceeds the finite floating-point range",
            ),
            (
                "(A:1e308,B:1e308,C:1);",
                2,
                "total exceeds the finite floating-point range",
            ),
            (
                f"(A:{float.fromhex('0x1.fffffffffffffp+1023')},B:1,C:0);",
                2,
                "total exceeds the finite floating-point range",
            ),
        ],
        ids=("invalid-length", "path-gain", "pd-total", "pd-total-overflow"),
    )
    def test_rejects_unrepresentable_inputs_before_outputs(
        self, tmp_path, method, newick, n, match
    ):
        tree_path = tmp_path / "tree.nwk"
        out_tree = tmp_path / "sampled.nwk"
        out_table = tmp_path / "sampled.tsv"
        tree_path.write_text(newick, encoding="utf-8")
        args = make_sample_args(
            infile=str(tree_path),
            outfile=str(out_tree),
            report=str(out_table),
            method=method,
            n=n,
        )

        with pytest.raises(ValueError, match=match):
            sample_main(args)

        assert not out_tree.exists()
        assert not out_table.exists()

    @pytest.mark.parametrize("method", ["max-pd", "ranked"])
    def test_missing_branch_lengths_use_unit_pd_edges(self, tmp_path, method):
        tree_path = tmp_path / "tree.nwk"
        out_tree = tmp_path / "sampled.nwk"
        out_table = tmp_path / "sampled.tsv"
        tree_path.write_text("(A,B,C);", encoding="utf-8")
        args = make_sample_args(
            infile=str(tree_path),
            outfile=str(out_tree),
            report=str(out_table),
            method=method,
        )

        sample_main(args)

        selected = pd.read_csv(out_table, sep="\t")
        assert selected.loc[0, "pd_gain"] == pytest.approx(1.0)

    def test_sample_without_trait_uses_tree_only_max_pd(self, tmp_path):
        tree_path = tmp_path / "tree.nwk"
        tree_path.write_text("(((A:1,B:1):1,C:1):1,(D:1,E:1):1);", encoding="utf-8")
        out_tree = tmp_path / "sampled.nwk"
        out_table = tmp_path / "sampled.tsv"

        args = make_sample_args(
            infile=str(tree_path),
            outfile=str(out_tree),
            n=2,
            report=str(out_table),
        )
        sample_main(args)

        selected = pd.read_csv(out_table, sep="\t")
        assert selected["leaf_name"].tolist() == ["A", "D"]
        out_text = out_tree.read_text(encoding="utf-8")
        assert "A" in out_text
        assert "D" in out_text
        for excluded in ["B", "C", "E"]:
            assert excluded not in out_text

    @pytest.mark.parametrize("method", ["max-pd", "ranked"])
    def test_sampling_one_tip_outputs_a_direct_leaf(self, tmp_path, method):
        tree_path = tmp_path / "tree.nwk"
        out_tree = tmp_path / "sampled.nwk"
        tree_path.write_text("((A:1,B:2):3,C:4);", encoding="utf-8")
        args = make_sample_args(
            infile=str(tree_path),
            outfile=str(out_tree),
            method=method,
            n=1,
        )

        sample_main(args)

        tree = read_tree(
            str(out_tree), format="auto", quoted_node_names=True, quiet=True
        )
        assert tree.is_leaf
        assert tree.name in {"A", "B", "C"}
        assert "(" not in out_tree.read_text(encoding="utf-8")

    def test_sample_filters_quality_size_and_uses_rank_as_pd_tiebreaker(self, tmp_path):
        tree_path = tmp_path / "tree.nwk"
        trait_path = tmp_path / "trait.tsv"
        out_tree = tmp_path / "sampled.nwk"
        out_table = tmp_path / "sampled.tsv"
        tree_path.write_text("((A:1,B:1):1,(C:1,D:1):1,E:1);", encoding="utf-8")
        pd.DataFrame(
            {
                "leaf_name": ["A", "B", "C", "D", "E"],
                "busco_complete_pct": [90, 79, 95, 95, 85],
                "num_seq": [50000, 10000, 150000, 300000, 100000],
            }
        ).to_csv(trait_path, sep="\t", index=False)

        args = make_sample_args(
            infile=str(tree_path),
            outfile=str(out_tree),
            trait=str(trait_path),
            n=2,
            filter=["busco_complete_pct:ge:80", "num_seq:le:200000"],
            rank=["num_seq:asc", "busco_complete_pct:desc"],
            report=str(out_table),
        )
        sample_main(args)

        selected = pd.read_csv(out_table, sep="\t")
        assert selected["leaf_name"].tolist() == ["A", "C"]
        assert selected["num_seq"].tolist() == [50000, 150000]
        assert "B" not in selected["leaf_name"].tolist()
        assert "D" not in selected["leaf_name"].tolist()

    def test_ranked_method_selects_ranked_candidates_after_filters(self, tmp_path):
        tree_path = tmp_path / "tree.nwk"
        trait_path = tmp_path / "trait.tsv"
        out_tree = tmp_path / "sampled.nwk"
        out_table = tmp_path / "sampled.tsv"
        tree_path.write_text("((A:1,B:1):1,(C:1,D:1):1,E:1);", encoding="utf-8")
        pd.DataFrame(
            {
                "leaf_name": ["A", "B", "C", "D", "E"],
                "busco_complete_pct": [90, 79, 95, 95, 85],
                "num_seq": [50000, 10000, 150000, 300000, 100000],
            }
        ).to_csv(trait_path, sep="\t", index=False)

        args = make_sample_args(
            infile=str(tree_path),
            outfile=str(out_tree),
            trait=str(trait_path),
            n=2,
            method="ranked",
            filter=["busco_complete_pct:ge:80", "num_seq:le:200000"],
            rank=["num_seq:asc"],
            report=str(out_table),
        )
        sample_main(args)

        selected = pd.read_csv(out_table, sep="\t")
        assert selected["leaf_name"].tolist() == ["A", "E"]

    def test_sample_requires_enough_filtered_candidates_by_default(self, tmp_path):
        tree_path = tmp_path / "tree.nwk"
        trait_path = tmp_path / "trait.tsv"
        tree_path.write_text("(A:1,B:1,C:1);", encoding="utf-8")
        pd.DataFrame(
            {
                "leaf_name": ["A", "B", "C"],
                "busco_complete_pct": [90, 70, 60],
            }
        ).to_csv(trait_path, sep="\t", index=False)

        args = make_sample_args(
            infile=str(tree_path),
            outfile=str(tmp_path / "sampled.nwk"),
            trait=str(trait_path),
            n=2,
            filter=["busco_complete_pct:ge:80"],
        )
        with pytest.raises(ValueError, match="fewer than --n"):
            sample_main(args)

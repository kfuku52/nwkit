from argparse import Namespace

import numpy as np
import pandas as pd
import pytest
from ete4 import Tree

from nwkit.cli import main, parser
from nwkit.skim import (
    add_contrastive_clade_ids,
    add_group_ids,
    mark_traits_to_nodes,
    read_trait,
    sample_from_groups,
    skim_main,
)
from nwkit.util import read_tree
from tests.helpers import make_args


def make_skim_args(**kwargs):
    defaults = {
        "trait": None,
        "group_by": None,
        "retain_per_clade": 1,
        "prioritize_non_missing": True,
        "filter_by": None,
        "filter_mode": "ascending",
        "only_contrastive_clades": False,
        "output_groupfile": False,
        "seed": None,
    }
    defaults.update(kwargs)
    return Namespace(**defaults)


class TestReadTrait:
    def test_read_trait_fills_missing_tree_leaves(self, tmp_path):
        tree = Tree("((A:1,B:1):1,C:1);", parser=1)
        trait_path = tmp_path / "trait.tsv"
        pd.DataFrame({"leaf_name": ["A", "B"], "trait": ["x", "x"]}).to_csv(
            trait_path, sep="\t", index=False
        )
        args = make_skim_args(trait=str(trait_path))
        out = read_trait(args, tree)
        assert set(out["leaf_name"]) == {"A", "B", "C"}
        assert int((out["leaf_name"] == "C").sum()) == 1

    def test_read_trait_rejects_unknown_leaf_names(self, tmp_path):
        tree = Tree("((A:1,B:1):1,C:1);", parser=1)
        trait_path = tmp_path / "trait.tsv"
        pd.DataFrame({"leaf_name": ["A", "B", "D"], "trait": ["x", "x", "z"]}).to_csv(
            trait_path, sep="\t", index=False
        )
        args = make_skim_args(trait=str(trait_path), unmatched="error")
        with pytest.raises(ValueError, match="--trait and tree tips differ"):
            read_trait(args, tree)

    def test_duplicate_leaf_names_raise(self, tmp_path):
        tree = Tree("((A:1,B:1):1,C:1);", parser=1)
        trait_path = tmp_path / "trait.tsv"
        pd.DataFrame({"leaf_name": ["A", "A", "B"], "trait": ["x", "y", "x"]}).to_csv(
            trait_path, sep="\t", index=False
        )
        args = make_skim_args(trait=str(trait_path))
        with pytest.raises(ValueError, match="Duplicated 'leaf_name'"):
            read_trait(args, tree)

    def test_duplicate_non_string_leaf_names_do_not_trigger_typeerror(self, tmp_path):
        tree = Tree("(A:1,:1,:1);", parser=0)
        trait_path = tmp_path / "trait.tsv"
        pd.DataFrame(
            {"leaf_name": [float("nan"), float("nan"), "A"], "trait": ["x", "y", "z"]}
        ).to_csv(trait_path, sep="\t", index=False)
        args = make_skim_args(trait=str(trait_path))
        try:
            out = read_trait(args, tree)
            assert int((out["leaf_name"] == "A").sum()) == 1
        except ValueError as exc:
            assert ("Duplicated 'leaf_name'" in str(exc)) or (
                "must not contain empty values" in str(exc)
            )

    def test_missing_leaf_name_column_raises(self, tmp_path):
        tree = Tree("((A:1,B:1):1,C:1);", parser=1)
        trait_path = tmp_path / "trait.tsv"
        pd.DataFrame({"species": ["A", "B"], "trait": ["x", "y"]}).to_csv(
            trait_path, sep="\t", index=False
        )
        args = make_skim_args(trait=str(trait_path))
        with pytest.raises(ValueError, match="Column 'leaf_name'"):
            read_trait(args, tree)

    def test_read_trait_accepts_numeric_leaf_names(self, tmp_path):
        tree = Tree("((1:1,2:1):1,3:1);", parser=1)
        trait_path = tmp_path / "trait.tsv"
        pd.DataFrame({"leaf_name": [1, 2], "trait": ["x", "y"]}).to_csv(
            trait_path, sep="\t", index=False
        )
        args = make_skim_args(trait=str(trait_path))
        out = read_trait(args, tree)
        assert set(out["leaf_name"]) == {"1", "2", "3"}
        assert int((out["leaf_name"] == "1").sum()) == 1
        assert int((out["leaf_name"] == "2").sum()) == 1

    def test_read_trait_preserves_leading_zero_leaf_names(self, tmp_path):
        tree = Tree("((001:1,002:1):1,003:1);", parser=1)
        trait_path = tmp_path / "trait.tsv"
        pd.DataFrame({"leaf_name": ["001", "002"], "trait": ["x", "y"]}).to_csv(
            trait_path, sep="\t", index=False
        )
        args = make_skim_args(trait=str(trait_path))
        out = read_trait(args, tree)
        assert set(out["leaf_name"]) == {"001", "002", "003"}
        assert int((out["leaf_name"] == "001").sum()) == 1
        assert int((out["leaf_name"] == "002").sum()) == 1

    def test_read_trait_preserves_na_literal_leaf_names(self, tmp_path):
        tree = Tree("((NA:1,B:1):1,C:1);", parser=1)
        trait_path = tmp_path / "trait.tsv"
        pd.DataFrame({"leaf_name": ["NA", "B"], "trait": ["x", "y"]}).to_csv(
            trait_path, sep="\t", index=False
        )
        args = make_skim_args(trait=str(trait_path))
        out = read_trait(args, tree)
        assert set(out["leaf_name"]) == {"NA", "B", "C"}
        assert int((out["leaf_name"] == "NA").sum()) == 1
        assert int((out["leaf_name"] == "B").sum()) == 1


class TestGrouping:
    def test_add_group_ids_for_two_homogeneous_clades(self):
        tree = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=1)
        args = make_skim_args(group_by="trait")
        trait_df = pd.DataFrame(
            {"leaf_name": ["A", "B", "C", "D"], "trait": ["x", "x", "y", "y"]}
        )
        marked_tree = mark_traits_to_nodes(tree, trait_df, args)
        grouped = add_group_ids(trait_df.copy(), marked_tree)
        leaf_to_group = dict(zip(grouped["leaf_name"], grouped["group"], strict=True))
        assert leaf_to_group["A"] == leaf_to_group["B"]
        assert leaf_to_group["C"] == leaf_to_group["D"]
        assert leaf_to_group["A"] != leaf_to_group["C"]

    def test_add_contrastive_clade_ids_marks_minimal_mixed_clades(self):
        tree = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=1)
        args = make_skim_args(group_by="trait")
        trait_df = pd.DataFrame(
            {"leaf_name": ["A", "B", "C", "D"], "trait": ["x", "y", "z", "z"]}
        )
        marked_tree = mark_traits_to_nodes(tree, trait_df, args)
        contrastive = add_contrastive_clade_ids(trait_df.copy(), marked_tree)
        marked = contrastive[~contrastive["contrastive_clade"].isna()]
        assert set(marked["leaf_name"]) == {"A", "B"}
        assert len(set(marked["contrastive_clade"])) == 1

    def test_missing_group_by_column_raises(self):
        tree = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=1)
        args = make_skim_args(group_by="trait")
        trait_df = pd.DataFrame({"leaf_name": ["A", "B", "C", "D"]})
        with pytest.raises(ValueError, match="group-by"):
            mark_traits_to_nodes(tree, trait_df, args)

    def test_mark_traits_to_nodes_handles_unnamed_leaves_without_keyerror(self):
        tree = Tree("(A:1,:1,:1);", parser=0)
        args = make_skim_args(group_by=None)
        trait_df = pd.DataFrame({"leaf_name": list(tree.leaf_names())})
        marked = mark_traits_to_nodes(tree, trait_df, args)
        assert set(marked.leaf_names()) == {"A", None}


class TestSampling:
    def test_seed_makes_sampling_reproducible(self):
        trait_df = pd.DataFrame(
            {
                "leaf_name": list("ABCDEFGH"),
                "group": [1, 1, 1, 1, 2, 2, 2, 2],
            }
        )
        args = make_skim_args(retain_per_clade=2, seed=42)

        first = sample_from_groups(trait_df, args)
        second = sample_from_groups(trait_df, args)

        assert first["leaf_name"].tolist() == second["leaf_name"].tolist()

    def test_sample_from_groups_prioritizes_non_missing(self):
        trait_df = pd.DataFrame(
            {
                "leaf_name": ["A", "B", "C", "D"],
                "group": [1, 1, 2, 2],
                "trait": ["x", np.nan, "y", np.nan],
                "score": [10, 0, 20, 0],
            }
        )
        args = make_skim_args(
            group_by="trait",
            retain_per_clade=1,
            prioritize_non_missing=True,
            filter_by=None,
        )
        sampled = sample_from_groups(trait_df, args)
        assert set(sampled["leaf_name"]) == {"A", "C"}

    def test_missing_filter_by_column_raises(self):
        trait_df = pd.DataFrame(
            {
                "leaf_name": ["A", "B"],
                "group": [1, 1],
            }
        )
        args = make_skim_args(filter_by="score")
        with pytest.raises(ValueError, match="filter-by"):
            sample_from_groups(trait_df, args)


class TestSkimTraitColumns:
    @pytest.fixture
    def command(self, tmp_path):
        return [
            "skim",
            "-i",
            "((A:1,B:1):1,(C:1,D:1):1);",
            "-o",
            str(tmp_path / "out.nwk"),
            "--trait",
            str(tmp_path / "traits.tsv"),
            "--seed",
            "42",
        ]

    @pytest.mark.parametrize("filter_by", ["group", "contrastive_clade"])
    @pytest.mark.parametrize("tables", [False, True])
    def test_filter_uses_input_before_ids(self, tmp_path, command, filter_by, tables):
        (tmp_path / "traits.tsv").write_text(
            f"leaf_name\tcategory\t{filter_by}\nA\tx\t1\nB\tx\t2\nC\ty\t3\nD\ty\t4\n"
        )
        command += ["--group-by", "category", "--filter-by", filter_by]
        command += ["--only-contrastive-clades", "yes"]
        if tables:
            command += ["--group-table-prefix", str(tmp_path / "groups")]

        main(command)

        tree = read_tree(str(tmp_path / "out.nwk"), "auto", True, quiet=True)
        assert set(tree.leaf_names()) == {"A", "C"}
        if tables:
            self.assert_reports(
                tmp_path,
                pd.DataFrame(
                    {
                        "leaf_name": list("ABCD"),
                        "category": list("xxyy"),
                        f"{filter_by}_input": [1, 2, 3, 4],
                        "group": [1, 1, 2, 2],
                        "contrastive_clade": [1, 1, 1, 1],
                    }
                ),
            )

    @pytest.mark.parametrize(
        ("category", "rank", "contrastive"),
        [
            ("group", "contrastive_clade", "no"),
            ("group", "contrastive_clade", "yes"),
            ("contrastive_clade", "group", "yes"),
        ],
    )
    def test_missing_category_and_occupied_aliases(
        self, tmp_path, command, category, rank, contrastive
    ):
        traits = pd.DataFrame(
            {
                "leaf_name": list("ABCD"),
                category: ["x", "", "y", "y"],
                rank: [4, 1, 2, 3],
                "group_input": list("abcd"),
                "group_input_2": list("efgh"),
                "contrastive_clade_input": list("ijkl"),
            }
        )
        traits.to_csv(tmp_path / "traits.tsv", sep="\t", index=False)
        command += ["--group-by", category, "--filter-by", rank]
        command += ["--only-contrastive-clades", contrastive]
        command += ["--group-table-prefix", str(tmp_path / "groups")]
        args = parser.parse_args(command)
        original = vars(args).copy()

        skim_main(args)

        assert vars(args) == original
        tree = read_tree(str(tmp_path / "out.nwk"), "auto", True, quiet=True)
        assert set(tree.leaf_names()) == {"A", "C"}
        expected = traits.rename(columns={"group": "group_input_3"})
        expected["group"] = [1, 1, 2, 2]
        if contrastive == "yes":
            expected = expected.rename(
                columns={"contrastive_clade": "contrastive_clade_input_2"}
            )
            expected["contrastive_clade"] = 1
        self.assert_reports(tmp_path, expected)

    def assert_reports(self, tmp_path, expected):
        expected = expected.set_index("leaf_name")
        for suffix, names in [("all", "ABCD"), ("sampled", "AC")]:
            report = pd.read_csv(
                tmp_path / f"groups.{suffix}.tsv",
                sep="\t",
                keep_default_na=False,
                index_col="leaf_name",
            )
            pd.testing.assert_frame_equal(
                report.sort_index(), expected.loc[list(names)]
            )

    @pytest.mark.parametrize(
        ("option", "missing", "field"),
        [
            ("--filter-by", "group", "rank"),
            ("--filter-by", "contrastive_clade", "rank"),
            ("--filter-by", "group_input", "group"),
            ("--filter-by", "contrastive_clade_input", "contrastive_clade"),
            ("--group-by", "group_input", "group"),
        ],
    )
    def test_generated_names_cannot_supply_missing_inputs(
        self, tmp_path, command, option, missing, field
    ):
        (tmp_path / "traits.tsv").write_text(
            f"leaf_name\tcategory\t{field}\nA\tx\t1\nB\tx\t2\nC\ty\t3\nD\ty\t4\n"
        )
        if option == "--filter-by":
            command += ["--group-by", "category"]
        command += [option, missing, "--only-contrastive-clades", "yes"]
        command += ["--group-table-prefix", str(tmp_path / "groups")]

        with pytest.raises(ValueError, match=f"Column '{missing}'.*'{option}'"):
            main(command)
        assert not (tmp_path / "out.nwk").exists()
        assert not list(tmp_path.glob("groups.*.tsv"))


class TestSkimMainValidation:
    @pytest.mark.parametrize(
        ("newick", "all_names", "sampled_names"),
        [
            ("((A:1,B:1)C:2,C:4);", "ABC", "ABC"),
            ("((A:1,B:1,D:5)C:2,C:4);", "ABDC", "CBA"),
        ],
    )
    def test_selected_tip_shares_internal_node_name(
        self, tmp_path, newick, all_names, sampled_names
    ):
        out_tree = tmp_path / "skimmed.nwk"
        args = make_skim_args(
            infile=newick,
            format=1,
            quoted_node_names=True,
            outfile=str(out_tree),
            outformat="auto",
            retain_per_clade=3,
            seed=18,
            group_table_prefix=str(tmp_path / "groups"),
        )

        skim_main(args)

        tree = read_tree(str(out_tree), 1, True, quiet=True)
        clade, tip = tree.children
        assert clade.name == tip.name == "C"
        assert list(clade.leaf_names()) == ["A", "B"]
        assert [
            (leaf.name, tree.get_distance(tree, leaf)) for leaf in tree.leaves()
        ] == [("A", 3), ("B", 3), ("C", 4)]
        for suffix, names in [("all", all_names), ("sampled", sampled_names)]:
            table = pd.read_csv(tmp_path / f"groups.{suffix}.tsv", sep="\t")
            assert table.to_dict("list") == {
                "leaf_name": list(names),
                "group": [1] * len(names),
            }

    def test_sampling_one_tip_outputs_a_direct_leaf(self, tmp_path):
        nwk_path = tmp_path / "tree.nwk"
        nwk_path.write_text("((A:1,B:2):3,C:4);")
        out_tree = tmp_path / "out.nwk"
        args = make_args(
            infile=str(nwk_path),
            outfile=str(out_tree),
            format="auto",
            outformat="auto",
            quoted_node_names=True,
            trait=None,
            group_by=None,
            retain_per_clade=1,
            prioritize_non_missing=True,
            filter_by=None,
            filter_mode="ascending",
            only_contrastive_clades=False,
            output_groupfile=False,
            seed=1,
        )

        skim_main(args)

        tree = read_tree(
            str(out_tree), format="auto", quoted_node_names=True, quiet=True
        )
        assert tree.is_leaf
        assert tree.name in {"A", "B", "C"}
        assert "(" not in out_tree.read_text()

    def test_only_contrastive_clades_with_no_contrastive_raises(self, tmp_path):
        nwk_path = tmp_path / "tree.nwk"
        nwk_path.write_text("((A:1,B:1):1,(C:1,D:1):1);")
        trait_path = tmp_path / "trait.tsv"
        pd.DataFrame(
            {"leaf_name": ["A", "B", "C", "D"], "trait": ["x", "x", "x", "x"]}
        ).to_csv(trait_path, sep="\t", index=False)
        out_tree = tmp_path / "out.nwk"
        args = make_args(
            infile=str(nwk_path),
            outfile=str(out_tree),
            format="auto",
            outformat="auto",
            quoted_node_names=True,
            trait=str(trait_path),
            group_by="trait",
            retain_per_clade=1,
            prioritize_non_missing=True,
            filter_by=None,
            filter_mode="ascending",
            only_contrastive_clades=True,
            output_groupfile=False,
        )
        with pytest.raises(ValueError, match="No leaves were selected"):
            skim_main(args)

    def test_retain_per_clade_must_be_positive(self, tmp_path):
        nwk_path = tmp_path / "tree.nwk"
        nwk_path.write_text("((A:1,B:1):1,(C:1,D:1):1);")
        trait_path = tmp_path / "trait.tsv"
        pd.DataFrame(
            {"leaf_name": ["A", "B", "C", "D"], "trait": ["x", "x", "y", "y"]}
        ).to_csv(trait_path, sep="\t", index=False)
        out_tree = tmp_path / "out.nwk"
        args = make_args(
            infile=str(nwk_path),
            outfile=str(out_tree),
            format="auto",
            outformat="auto",
            quoted_node_names=True,
            trait=str(trait_path),
            group_by="trait",
            retain_per_clade=0,
            prioritize_non_missing=True,
            filter_by=None,
            filter_mode="ascending",
            only_contrastive_clades=False,
            output_groupfile=False,
        )
        with pytest.raises(ValueError, match="retain-per-clade"):
            skim_main(args)

    def test_output_groupfile_requires_file_out(self, tmp_path):
        nwk_path = tmp_path / "tree.nwk"
        nwk_path.write_text("((A:1,B:1):1,(C:1,D:1):1);")
        trait_path = tmp_path / "trait.tsv"
        pd.DataFrame(
            {"leaf_name": ["A", "B", "C", "D"], "trait": ["x", "x", "y", "y"]}
        ).to_csv(trait_path, sep="\t", index=False)
        args = make_args(
            infile=str(nwk_path),
            outfile="-",
            format="auto",
            outformat="auto",
            quoted_node_names=True,
            trait=str(trait_path),
            group_by="trait",
            retain_per_clade=1,
            prioritize_non_missing=True,
            filter_by=None,
            filter_mode="ascending",
            only_contrastive_clades=False,
            output_groupfile=True,
        )
        with pytest.raises(ValueError, match="output-groupfile"):
            skim_main(args)

    def test_empty_leaf_labels_raise_clear_error(self, tmp_path):
        nwk_path = tmp_path / "tree.nwk"
        nwk_path.write_text("(A:1,:1,B:1);")
        out_tree = tmp_path / "out.nwk"
        args = make_args(
            infile=str(nwk_path),
            outfile=str(out_tree),
            format="auto",
            outformat="auto",
            quoted_node_names=True,
            trait=None,
            group_by=None,
            retain_per_clade=1,
            prioritize_non_missing=True,
            filter_by=None,
            filter_mode="ascending",
            only_contrastive_clades=False,
            output_groupfile=False,
        )
        with pytest.raises(ValueError, match="Empty leaf labels"):
            skim_main(args)

    def test_duplicate_leaf_labels_raise_clear_error(self, tmp_path):
        nwk_path = tmp_path / "tree.nwk"
        nwk_path.write_text("((A:1,A:1):1,B:1);")
        out_tree = tmp_path / "out.nwk"
        args = make_args(
            infile=str(nwk_path),
            outfile=str(out_tree),
            format="auto",
            outformat="auto",
            quoted_node_names=True,
            trait=None,
            group_by=None,
            retain_per_clade=1,
            prioritize_non_missing=True,
            filter_by=None,
            filter_mode="ascending",
            only_contrastive_clades=False,
            output_groupfile=False,
        )
        with pytest.raises(ValueError, match="Duplicated leaf labels"):
            skim_main(args)

import pandas as pd
import pytest

from nwkit.validate import validate_main
from tests.helpers import make_args
from tests.helpers import write_tree_collection as _write_tree_collection


class TestValidateMain:
    def test_reports_non_finite_branch_length(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("(A:nan,B:0);", "nonfinite.nwk")
        outfile = tmp_path / "validate.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            check_species=False,
            require_rooted=False,
            require_ultrametric=False,
            require_same_leaf_set=True,
            fail_on_issue=False,
        )
        validate_main(args)
        table = pd.read_csv(outfile, sep="\t")
        assert table.loc[0, "status"] == "invalid"
        assert table.loc[0, "num_non_finite_branch_nodes"] == 1
        assert "non_finite_branch_length" in table.loc[0, "issues"]
        assert bool(table.loc[0, "is_ultrametric"]) is False

    @pytest.mark.parametrize("root_length", ["nan", "inf"])
    def test_reports_non_finite_root_stem(self, tmp_nwk, tmp_path, root_length):
        infile = tmp_nwk(
            "(A:1,B:1):{};".format(root_length),
            "nonfinite-root.nwk",
        )
        outfile = tmp_path / "validate.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            format=0,
            check_species=False,
            require_rooted=False,
            require_ultrametric=False,
            require_same_leaf_set=True,
            fail_on_issue=False,
        )

        validate_main(args)

        table = pd.read_csv(outfile, sep="\t")
        assert table.loc[0, "status"] == "invalid"
        assert table.loc[0, "num_non_finite_branch_nodes"] == 1
        assert "non_finite_branch_length" in table.loc[0, "issues"]

    def test_reports_negative_root_stem(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("(A:1,B:1):-1;", "negative-root.nwk")
        outfile = tmp_path / "validate.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            format=1,
            check_species=False,
            require_rooted=False,
            require_ultrametric=False,
            require_same_leaf_set=True,
            fail_on_issue=False,
        )

        validate_main(args)

        table = pd.read_csv(outfile, sep="\t")
        assert table.loc[0, "status"] == "invalid"
        assert table.loc[0, "num_negative_branch_nodes"] == 1
        assert "negative_branch_length" in table.loc[0, "issues"]

    @pytest.mark.parametrize("root_support", ["nan", "inf"])
    def test_reports_non_finite_root_support(self, tmp_nwk, tmp_path, root_support):
        infile = tmp_nwk(
            "(A:1,B:1){};".format(root_support),
            "nonfinite-root-support.nwk",
        )
        outfile = tmp_path / "validate.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            format=0,
            check_species=False,
            require_rooted=False,
            require_ultrametric=False,
            require_same_leaf_set=True,
            fail_on_issue=False,
        )

        validate_main(args)

        table = pd.read_csv(outfile, sep="\t")
        assert table.loc[0, "status"] == "invalid"
        assert table.loc[0, "num_non_finite_support_internal_nodes"] == 1
        assert "non_finite_support" in table.loc[0, "issues"]

    def test_missing_branch_lengths_are_not_ultrametric(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A,B),C);", "missing-lengths.nwk")
        outfile = tmp_path / "validate.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            check_species=False,
            require_rooted=False,
            require_ultrametric=True,
            require_same_leaf_set=True,
            fail_on_issue=False,
        )
        validate_main(args)
        table = pd.read_csv(outfile, sep="\t")
        assert bool(table.loc[0, "is_ultrametric"]) is False
        assert "not_ultrametric" in table.loc[0, "issues"]

    def test_reports_duplicate_leaf_and_negative_branch_length(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:-1,A:1):1,B:1);", "tree.nwk")
        outfile = tmp_path / "validate.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            check_species=False,
            require_rooted=False,
            require_ultrametric=False,
            require_same_leaf_set=True,
            fail_on_issue=False,
        )
        validate_main(args)
        table = pd.read_csv(outfile, sep="\t")
        assert table.loc[0, "status"] == "invalid"
        assert "duplicate_leaf_names" in table.loc[0, "issues"]
        assert "negative_branch_length" in table.loc[0, "issues"]

    def test_reports_leaf_set_mismatch_across_tree_collection(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,B:1):1,(C:1,E:1):1);",
            ],
        )
        outfile = tmp_path / "validate.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            check_species=False,
            require_rooted=False,
            require_ultrametric=False,
            require_same_leaf_set=True,
            fail_on_issue=False,
        )
        validate_main(args)
        table = pd.read_csv(outfile, sep="\t")
        assert table.loc[0, "status"] == "ok"
        assert table.loc[1, "status"] == "invalid"
        assert "leaf_set_mismatch" in table.loc[1, "issues"]

    def test_require_same_rooting_compares_root_bipartition(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,(D:1,E:1):1):1);",
                "(A:0.5,(B:1,(C:1,(D:1,E:1):1):2):0.5);",
                "(((E:1,D:1):1,C:1):1,(B:1,A:1):1);",
            ],
        )
        outfile = tmp_path / "validate.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            check_species=False,
            require_rooted=False,
            require_ultrametric=False,
            require_same_leaf_set=True,
            require_same_rooting=True,
            fail_on_issue=False,
        )

        validate_main(args)

        table = pd.read_csv(outfile, sep="\t")
        assert bool(table.loc[0, "rooting_matches_first"]) is True
        assert bool(table.loc[1, "rooting_matches_first"]) is False
        assert table.loc[1, "status"] == "invalid"
        assert "rooting_mismatch" in table.loc[1, "issues"]
        assert bool(table.loc[2, "rooting_matches_first"]) is True
        assert table.loc[2, "status"] == "ok"

    def test_species_check_reports_non_monophyletic_species(self, tmp_nwk, tmp_path):
        infile = tmp_nwk(
            "((Homo_sapiens_gene1:1,Pan_troglodytes_gene1:1):1,(Homo_sapiens_gene2:1,Mus_musculus_gene1:1):1);",
            "tree.nwk",
        )
        outfile = tmp_path / "validate.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            check_species=True,
            require_rooted=False,
            require_ultrametric=False,
            require_same_leaf_set=True,
            fail_on_issue=False,
        )
        validate_main(args)
        table = pd.read_csv(outfile, sep="\t")
        assert bool(table.loc[0, "species_parseable"]) is True
        assert bool(table.loc[0, "species_groups_monophyletic"]) is False
        assert "species_not_monophyletic" in table.loc[0, "issues"]

    @pytest.mark.parametrize("fail_on_issue", [False, True])
    def test_species_check_reports_all_trees_with_repeated_names(
        self, tmp_path, fail_on_issue
    ):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((Homo_sapiens_G1:1,Homo_sapiens_G1:1):1,Mus_musculus_G1:2);",
                "((Homo_sapiens_G1:1,Homo_sapiens_G2:1):1,Mus_musculus_G1:2);",
                "((Homo_sapiens_G1:1,Mus_musculus_G1:1):1,Homo_sapiens_G1:2);",
                "((Homo_sapiens_G1:1,Homo_sapiens_G2:1):1,"
                "(Mus_musculus_G1:1,Pan_troglodytes_G1:1)Homo_sapiens_G1:1);",
            ],
        )
        outfile = tmp_path / "validate.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            check_species=True,
            require_same_leaf_set=False,
            fail_on_issue=fail_on_issue,
        )
        if fail_on_issue:
            with pytest.raises(
                ValueError, match=r"Validation failed for tree_id\(s\): 1, 3$"
            ):
                validate_main(args)
        else:
            validate_main(args)

        table = pd.read_csv(outfile, sep="\t", keep_default_na=False)
        assert table["tree_id"].tolist() == [1, 2, 3, 4]
        assert table["status"].tolist() == ["invalid", "ok", "invalid", "ok"]
        assert table["leaf_names_unique"].tolist() == [False, True, False, True]
        assert table["num_duplicate_leaf_names"].tolist() == [1, 0, 1, 0]
        assert table["species_parseable"].tolist() == [True] * 4
        assert table["species_groups_monophyletic"].tolist() == [
            True,
            True,
            False,
            True,
        ]
        assert table["issues"].tolist() == [
            "duplicate_leaf_names",
            "",
            "duplicate_leaf_names,species_not_monophyletic",
            "",
        ]

    def test_species_check_propagates_invalid_regex(self, tmp_nwk):
        args = make_args(
            infile=tmp_nwk("(Homo_sapiens_G1:1,Homo_sapiens_G1:1);"),
            check_species=True,
            species_regex="[",
        )
        with pytest.raises(ValueError, match="--species-regex"):
            validate_main(args)

    def test_can_report_format_ambiguity_and_support_requirements(
        self, tmp_nwk, tmp_path
    ):
        infile = tmp_nwk("((A:1,B:1)40:1,(C:1,D:1):1);", "tree.nwk")
        outfile = tmp_path / "validate.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            check_species=False,
            require_rooted=False,
            require_ultrametric=False,
            require_same_leaf_set=True,
            require_same_rooting=False,
            require_binary=False,
            require_all_support=True,
            require_unambiguous_format=True,
            require_unquoted_names=False,
            fail_on_issue=False,
        )
        validate_main(args)
        table = pd.read_csv(outfile, sep="\t")
        assert bool(table.loc[0, "format_ambiguous"]) is True
        assert "format_ambiguous" in table.loc[0, "issues"]
        assert "missing_support" in table.loc[0, "issues"]

    def test_parse_errors_are_reported_instead_of_aborting(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,B:1):1,(C:1,D:1):1));",
            ],
            name="invalid_collection.nwk",
        )
        outfile = tmp_path / "validate.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            check_species=False,
            require_rooted=False,
            require_ultrametric=False,
            require_same_leaf_set=True,
            require_same_rooting=False,
            require_binary=False,
            require_all_support=False,
            require_unambiguous_format=False,
            require_unquoted_names=False,
            fail_on_issue=False,
        )
        validate_main(args)
        table = pd.read_csv(outfile, sep="\t")
        assert table.loc[0, "status"] == "ok"
        assert table.loc[1, "status"] == "invalid"
        assert bool(table.loc[1, "parse_ok"]) is False
        assert "parse_error" in table.loc[1, "issues"]

    def test_malformed_first_tree_leaves_first_tree_comparisons_blank(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,D:1):1));",
                "((A:1,B:1):1,(C:1,D:1):1);",
            ],
            name="first_invalid_collection.nwk",
        )
        outfile = tmp_path / "validate.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            check_species=False,
            require_rooted=False,
            require_ultrametric=False,
            require_same_leaf_set=True,
            require_same_rooting=True,
            require_binary=False,
            require_all_support=False,
            require_unambiguous_format=False,
            require_unquoted_names=False,
            fail_on_issue=False,
        )
        validate_main(args)
        table = pd.read_csv(outfile, sep="\t")
        assert table.loc[0, "status"] == "invalid"
        assert table.loc[1, "status"] == "ok"
        assert pd.isna(table.loc[1, "leaf_set_matches_first"])
        assert pd.isna(table.loc[1, "rooting_matches_first"])
        issues = "" if pd.isna(table.loc[1, "issues"]) else str(table.loc[1, "issues"])
        assert "leaf_set_mismatch" not in issues
        assert "rooting_mismatch" not in issues


@pytest.mark.parametrize(
    "text,required,missing",
    [
        ("(A,B);", True, True),
        ("(A:1,B);", True, True),
        ("(A:1,B:2);", True, False),
        ("(A,B);", False, False),
    ],
)
def test_require_all_lengths_reports_only_missing_nonroot_lengths(
    tmp_nwk, tmp_path, text, required, missing
):
    outfile = tmp_path / "lengths.tsv"
    validate_main(
        make_args(
            infile=tmp_nwk(text), outfile=str(outfile), require_all_lengths=required
        )
    )
    table = pd.read_csv(outfile, sep="\t", keep_default_na=False)
    assert ("missing_branch_length" in table.loc[0, "issues"]) is missing

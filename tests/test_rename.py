import sys

import pytest

from nwkit.cli import main
from nwkit.rename import read_name_tsv, rename_main
from nwkit.util import read_tree
from tests.helpers import make_args


@pytest.mark.parametrize("preserve", [None, "no", "yes"])
def test_mapping_nhx_properties_are_opt_in(tmp_path, capsys, preserve):
    source = (
        "((A:0.12345678912345678[&&NHX:note=first],B:1[&&NHX:note=second])"
        "95:2[&&NHX:D=N],C:3)90:4[&&NHX:S=root];"
    )
    mapping = tmp_path / "names.tsv"
    mapping.write_text("old_name\tnew_name\nA\tAlpha\n")
    options = [] if preserve is None else ["--preserve-properties", preserve]
    main(["rename", "-i", source, "-f", "0", "--name-tsv", str(mapping), *options])

    output = capsys.readouterr().out
    tree = read_tree(output, "0", True, quiet=True)
    assert tree["Alpha"].dist == 0.12345678912345678
    assert tree["Alpha"].up.support == 95
    assert tree.support == 90
    assert all(key not in output for key in ("_nwkit_", "name=", "dist=", "support="))
    if preserve == "yes":
        assert tree["Alpha"].props["note"] == "first"
        assert tree["B"].props["note"] == "second"
        assert tree["Alpha"].up.props["D"] == "N"
        assert tree.props["S"] == "root"
    else:
        assert "NHX" not in output


def test_regex_preserves_nhx_with_explicit_outformat(capsys):
    source = "(A:1[&&NHX:note=tip],B:2)R:3[&&NHX:note=top:nwkit_rooted=no];"
    args = ["rename", "-i", source, "-t", "root", "-of", "8"]
    regex = ["--pattern", "^R$", "--replacement", "Root"]
    main([*args, *regex, "--preserve-properties", "yes"])

    tree = read_tree(capsys.readouterr().out, "8", True, quiet=True)
    assert tree.name == "Root"
    assert tree.props["nwkit_rooted"] == "no"
    assert tree.props["note"] == "top"
    assert tree["A"].props["note"] == "tip"
    assert all(node.dist is None for node in tree.traverse())


@pytest.mark.parametrize("new_name", ["Alpha", "A"])
def test_mapping_round_trips_lengths(tmp_path, tmp_outfile, new_name):
    source = (
        "((A:0.12345678901234566,B:1.0000000000000002)95:2.8765432109876543,"
        "C:0):0.9876543210987654;"
    )
    mapping = tmp_path / "names.tsv"
    mapping.write_text(f"old_name\tnew_name\nA\t{new_name}\n")
    args = ["rename", "-i", source, "-f", "0", "--name-tsv", str(mapping)]
    main([*args, "-o", tmp_outfile])

    tree = read_tree(tmp_outfile, "0", True, quiet=True)
    assert tree["B"].up.support == 95
    assert [(node.name, node.dist) for node in tree.traverse("preorder")] == [
        (None, 0.9876543210987654),
        (None, 2.8765432109876543),
        (new_name, 0.12345678901234566),
        ("B", 1.0000000000000002),
        ("C", 0.0),
    ]


@pytest.mark.parametrize("pattern, clade", [("^X$", "AB"), ("^Z$", "X")])
def test_regex_round_trips_lengths(capsys, pattern, clade):
    source = "((A:1.2345678901234567,B)X:3.456789012345678,C:0)R:0.9876543210987654;"
    args = ["rename", "-i", source, "-t", "intnode", "--pattern", pattern]
    main([*args, "--replacement", "AB", "--require-match", "no"])

    tree = read_tree(capsys.readouterr().out, "1", True, quiet=True)
    assert [(node.name, node.dist) for node in tree.traverse("preorder")] == [
        ("R", 0.9876543210987654),
        (clade, 3.456789012345678),
        ("A", 1.2345678901234567),
        ("B", None),
        ("C", 0.0),
    ]


@pytest.mark.parametrize(
    "outformat, expected",
    [
        ("4", "((Alpha:0.123456789,B:1),C:3);"),
        ("6", "((Alpha,B):2.87654321,C):4.123456789;"),
        ("9", "((Alpha,B),C);"),
    ],
)
def test_rename_respects_explicit_distance_fields(capsys, outformat, expected):
    source = "((A:0.123456789,B:1)X:2.87654321,C:3)R:4.123456789;"
    args = ["rename", "-i", source, "--pattern", "^A$", "--replacement", "Alpha"]
    main([*args, "-of", outformat])
    assert capsys.readouterr().out.strip() == expected


@pytest.mark.parametrize(
    "text",
    [
        "old_name\tnew_name\tnew_name\nA\tB\tC\n",
        "old_name\tnew_name\t\nA\tB\tC\n",
        "old_name\tnew_name\nA\tB\tC\n",
        "old_name\tnew_name\nA\n",
    ],
)
def test_mapping_rejects_ambiguous_columns_and_row_width(tmp_path, text):
    source = tmp_path / "mapping.tsv"
    source.write_text(text)
    with pytest.raises(ValueError, match="column headers|number of fields"):
        read_name_tsv(source)


@pytest.mark.parametrize(
    "rows, options, expected_tree, changed, used",
    [
        ("A\tA\n", [], "(A:1,B:1,C:1);", 0, 1),
        ("A\tA\nB\tBee\nC\tC\n", [], "(A:1,Bee:1,C:1);", 1, 3),
        ("A\tB\nB\tA\n", [], "(B:1,A:1,C:1);", 2, 2),
        ("B\tD\nD\tE\n", ["--require-all-old-names", "no"], "(A:1,D:1,C:1);", 1, 1),
    ],
)
def test_mapping_summary(tmp_path, capsys, rows, options, expected_tree, changed, used):
    mapping = tmp_path / "names.tsv"
    mapping.write_text("old_name\tnew_name\n" + rows)
    main(["rename", "-i", "(A:1,B:1,C:1);", "--name-tsv", str(mapping), *options])
    captured = capsys.readouterr()
    assert captured.out.strip() == expected_tree
    assert (
        f"Renamed {changed} target node(s) using {used} mapping row(s)."
        in captured.err.splitlines()
    )


def test_failed_output_has_no_rename_summary(tmp_path, capsys):
    mapping = tmp_path / "names.tsv"
    mapping.write_text("old_name\tnew_name\nA\tAlpha\n")
    args = ["rename", "-i", "(A:1,B:1);", "--name-tsv", str(mapping)]
    with pytest.raises(ValueError, match="regular file"):
        main([*args, "-o", str(tmp_path)])
    assert "Renamed " not in capsys.readouterr().err


@pytest.mark.parametrize(
    "pattern, replacement, option, detail",
    [
        ("[", "X", "--pattern", "unterminated"),
        (r"\2", "X", "--pattern", "group reference"),
        ("A", r"\q", "--replacement", "bad escape"),
        ("(A)", r"\2", "--replacement", "group reference"),
        ("(Z)", r"\g<2>", "--replacement", "group reference"),
        ("(Z)", r"\g<missing>", "--replacement", "missing"),
    ],
)
def test_console_regex_error_identifies_option(
    monkeypatch, capsys, pattern, replacement, option, detail
):
    argv = ["nwkit", "rename", "-i", "(A:1,B:1);", "--pattern", pattern]
    monkeypatch.setattr(sys, "argv", [*argv, "--replacement", replacement])
    assert main() == 2
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "nwkit: error:" in captured.err
    assert option in captured.err and detail in captured.err
    assert "Traceback" not in captured.err
    assert "Renamed " not in captured.err


@pytest.mark.parametrize(
    "tree, target, require_match, replacement",
    [
        ("A:1;", "intnode", "no", r"\g<missing>"),
        ("A:1;", "intnode", "yes", r"\2"),
        ("(A:1,B:1);", "root", "no", r"\q"),
    ],
)
def test_invalid_replacement_without_named_targets_preserves_output(
    tmp_path, capsys, tree, target, require_match, replacement
):
    outfile = tmp_path / "renamed.nwk"
    outfile.write_bytes(b"previous\n")
    args = ["rename", "-i", tree, "-t", target, "-o", str(outfile)]
    with pytest.raises(ValueError, match="--replacement"):
        main(
            [
                *args,
                "--pattern",
                "(Z)",
                "--replacement",
                replacement,
                "--require-match",
                require_match,
            ]
        )
    assert outfile.read_bytes() == b"previous\n"
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "Renamed " not in captured.err


def test_regex_replaces_every_match_with_groups_and_literal_backslash(capsys):
    args = ["rename", "-i", "(A1A2:1,B3:2);", "--pattern", r"(?P<letter>[AB])(\d)"]
    main([*args, "--replacement", r"\2\\\g<letter>"])
    captured = capsys.readouterr()
    assert captured.out.strip() == r"(1\A2\A:1,3\B:2);"
    assert "Renamed 2 target node(s) using 2 matched target node(s)." in captured.err


def test_valid_replacement_allows_no_matches(capsys):
    args = ["rename", "-i", "(A:1,B:1);", "--pattern", "(Z)", "--replacement", r"\1"]
    main([*args, "--require-match", "no"])
    captured = capsys.readouterr()
    assert captured.out.strip() == "(A:1,B:1);"
    assert "Renamed 0 target node(s) using 0 matched target node(s)." in captured.err


class TestRenameMain:
    def test_renames_leaf_nodes_from_tsv(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:1,B:1):1,(C:1,D:1):1);", "tree.nwk")
        mapping_tsv = tmp_path / "names.tsv"
        mapping_tsv.write_text("old_name\tnew_name\nA\tAlpha\nC\tCharlie\n")
        outfile = tmp_path / "renamed.nwk"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            name_tsv=str(mapping_tsv),
            target="leaf",
            require_all_old_names=True,
            check_leaf_uniqueness=True,
        )
        rename_main(args)
        tree = read_tree(
            str(outfile), format="auto", quoted_node_names=True, quiet=True
        )
        assert set(tree.leaf_names()) == {"Alpha", "B", "Charlie", "D"}

    def test_can_rename_internal_nodes(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root;", "tree.nwk")
        mapping_tsv = tmp_path / "names.tsv"
        mapping_tsv.write_text("old_name\tnew_name\nAB\tclade_ab\nroot\tnew_root\n")
        outfile = tmp_path / "renamed.nwk"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            name_tsv=str(mapping_tsv),
            target="intnode",
            require_all_old_names=True,
            check_leaf_uniqueness=True,
        )
        rename_main(args)
        tree = read_tree(
            str(outfile), format="auto", quoted_node_names=True, quiet=True
        )
        assert tree.name == "new_root"
        assert tree.common_ancestor(["A", "B"]).name == "clade_ab"

    def test_unused_old_name_raises_by_default(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:1,B:1):1,C:1);", "tree.nwk")
        mapping_tsv = tmp_path / "names.tsv"
        mapping_tsv.write_text("old_name\tnew_name\nZ\tZeta\n")
        args = make_args(
            infile=infile,
            outfile="-",
            name_tsv=str(mapping_tsv),
            target="leaf",
            require_all_old_names=True,
            check_leaf_uniqueness=True,
        )
        with pytest.raises(ValueError, match="were not found"):
            rename_main(args)

    def test_duplicate_leaf_names_after_rename_raise(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:1,B:1):1,C:1);", "tree.nwk")
        mapping_tsv = tmp_path / "names.tsv"
        mapping_tsv.write_text("old_name\tnew_name\nA\tX\nB\tX\n")
        args = make_args(
            infile=infile,
            outfile="-",
            name_tsv=str(mapping_tsv),
            target="leaf",
            require_all_old_names=True,
            check_leaf_uniqueness=True,
        )
        with pytest.raises(ValueError, match="Duplicated leaf labels"):
            rename_main(args)

    def test_duplicate_old_name_in_target_is_ambiguous(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:1,A:2):1,B:1);", "tree.nwk")
        mapping_tsv = tmp_path / "names.tsv"
        mapping_tsv.write_text("old_name\tnew_name\nA\tX\n")
        args = make_args(
            infile=infile,
            outfile="-",
            name_tsv=str(mapping_tsv),
            target="leaf",
            require_all_old_names=True,
            check_leaf_uniqueness=False,
        )
        with pytest.raises(ValueError, match="Matched multiple target nodes"):
            rename_main(args)

    def test_regex_rename_updates_matching_nodes(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((sample_A:1,sample_B:1):1,C:1);", "tree.nwk")
        outfile = tmp_path / "renamed_regex.nwk"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            name_tsv=None,
            pattern=r"^sample_",
            replacement="",
            target="leaf",
            require_match=True,
            check_leaf_uniqueness=True,
        )
        rename_main(args)
        tree = read_tree(
            str(outfile), format="auto", quoted_node_names=True, quiet=True
        )
        assert set(tree.leaf_names()) == {"A", "B", "C"}

    def test_regex_rename_requires_a_match_by_default(self, tmp_nwk):
        infile = tmp_nwk("((A:1,B:1):1,C:1);", "tree.nwk")
        args = make_args(
            infile=infile,
            outfile="-",
            name_tsv=None,
            pattern=r"^sample_",
            replacement="",
            target="leaf",
            require_match=True,
            check_leaf_uniqueness=True,
        )
        with pytest.raises(ValueError, match="No target node names matched"):
            rename_main(args)

    def test_leaf_rename_preserves_support_values_in_auto_mode(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:1,B:1)0.95:1,(C:1,D:1)80:1);", "tree.nwk")
        outfile = tmp_path / "renamed_with_support.nwk"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            name_tsv=None,
            pattern=r"^A$",
            replacement="A1",
            target="leaf",
            require_match=True,
            check_leaf_uniqueness=True,
            outformat="auto",
            format="0",
        )
        rename_main(args)
        tree = read_tree(str(outfile), format="0", quoted_node_names=True, quiet=True)
        assert abs(tree.common_ancestor(["A1", "B"]).support - 0.95) < 1e-9
        assert abs(tree.common_ancestor(["C", "D"]).support - 80.0) < 1e-9

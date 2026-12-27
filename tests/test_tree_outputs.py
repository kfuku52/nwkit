import io

import pandas as pd
import pytest

from nwkit.cli import main
from nwkit.rooting_state import get_rooting_info
from nwkit.tree_outputs import write_tree_with_tables
from nwkit.util import read_tree
from tests.helpers import make_args


@pytest.mark.parametrize(
    "argv, tip, root_support",
    [
        (["drop", "--target", "root", "--support", "yes"], "'A,1'", None),
        (["sanitize", "--name-quote", "double"], '"A,1"', 98),
    ],
)
def test_metadata_edits_round_trip_lengths(argv, tip, root_support, tmp_nwk, capsys):
    source = tmp_nwk(
        "[&U](('A,1':0.12345678901234566[&&NHX:S=tip],B)0.987654321:1.2345678901234567,"
        "C:2.345678901234568e-08)98:3.456789012345678[&&NHX:S=base];"
    )
    original = read_tree(source, "0", True, quiet=True)
    options = ["--preserve-properties", "yes", "--rooting-token", "yes"]
    main([*argv, "-i", source, "-f", "0", *options])

    output = capsys.readouterr().out
    assert output.startswith(f"[&U](({tip}:")
    tree = read_tree(output, "0", True, quiet=True)
    assert tree.support == root_support
    assert tree["A,1"].up.support == 0.987654
    assert tree["A,1"].props["S"] == "tip"
    assert tree.props["S"] == "base"
    assert [node.dist for node in tree.traverse()] == [
        node.dist for node in original.traverse()
    ]


@pytest.mark.parametrize(
    "options, parser, root_label, inner_label",
    [
        ([], "0", 98, 91),
        (["--node-label", "S"], "1", "base", "inner"),
        (["--node-label", "S", "--outformat", "0"], "0", 98, 91),
    ],
)
def test_nhx2nwk_round_trips_lengths(
    options, parser, root_label, inner_label, tmp_nwk, tmp_outfile
):
    source = tmp_nwk(
        "((A:1.0000000000000002,B)91:2.8765432109876543[&&NHX:S=inner],"
        "C:0)98:0.9876543210987654[&&NHX:S=base];"
    )
    main(["nhx2nwk", "-i", source, "-f", "0", "-o", tmp_outfile, *options])

    tree = read_tree(tmp_outfile, parser, True, quiet=True)
    field = "name" if parser == "1" else "support"
    assert tree.props[field] == root_label
    assert tree["A"].up.props[field] == inner_label
    assert all("S" not in node.props for node in tree.traverse())
    assert [node.dist for node in tree.traverse("preorder")] == [
        0.9876543210987654,
        2.8765432109876543,
        1.0000000000000002,
        None,
        0,
    ]


@pytest.mark.parametrize(
    "argv, expected",
    [
        (["drop", "-of", "4"], "((A:0.123456789,B:1),C:3);"),
        (["sanitize", "-of", "6"], "((A,B):2.87654321,C):4.123456789;"),
        (["nhx2nwk", "--node-label", "S", "-of", "9"], "((A,B),C);"),
    ],
)
def test_metadata_writers_respect_explicit_distance_fields(argv, expected, capsys):
    source = "((A:0.123456789,B:1):2.87654321[&&NHX:S=inner],C:3):4.123456789;"
    main([*argv, "-i", source])
    assert capsys.readouterr().out.strip() == expected


@pytest.mark.parametrize("command", [["mark", "--insert-text", "_tag"], ["drop"]])
@pytest.mark.parametrize("value", ["99", "auto-strict", "names"])
def test_unsupported_output_format_preserves_file(command, value, tmp_path, capsys):
    output = tmp_path / "tree.nwk"
    output.write_bytes(b"previous\n")
    with pytest.raises(ValueError) as error:
        main([*command, "-i", "(A:1,B:2);", "-of", value, "-o", str(output)])
    message = str(error.value)
    assert "--outformat" in message and repr(value) in message
    choices = message.split(repr(value))[-1]
    assert "auto" in choices and "auto-strict" not in choices
    assert "0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 100" in choices
    assert capsys.readouterr().out == ""
    assert output.read_bytes() == b"previous\n"


def test_drop_validates_lengths_before_reporting_unsupported_format(tmp_path):
    output = tmp_path / "tree.nwk"
    output.write_text("previous output")
    args = ["drop", "-i", "(A:1,B:2);", "-o", str(output), "-of", "99"]
    with pytest.raises(ValueError, match="branch lengths must be finite"):
        main([*args, "--length", "yes", "--fill", "nan"])
    assert output.read_text() == "previous output"


@pytest.mark.parametrize(
    "argv, name",
    [
        (
            ["rename", "-i", "A:1;", "--pattern", "^A$", "--replacement", "#NEXUS"],
            "#NEXUS",
        ),
        (
            ["subtree", "-i", "('#nexus.cz':1,B:2);", "--leaves", "#nexus.cz"],
            "#nexus.cz",
        ),
    ],
)
def test_single_tip_output_is_readable_as_newick(argv, name, capsys):
    main(argv)
    output = capsys.readouterr().out
    assert output == f"'{name}':1;\n"
    tree = read_tree(output, "auto-strict", True, quiet=True)
    assert tree.is_leaf and tree.name == name and tree.dist == 1


@pytest.mark.parametrize(
    "source, name, expected, rooted",
    [
        ("[&U]Old:1;", "A", "[&U]A:1;", False),
        ("[&R]Old:1;", "#NEXUS", "[&R]#NEXUS:1;", True),
        (
            "[&U]Old:2[&&NHX:tag=kept];",
            "#NeXuS",
            "[&U]#NeXuS:2[&&NHX:tag=kept];",
            False,
        ),
    ],
)
def test_rename_single_tip_with_rooting_declaration(
    source, name, expected, rooted, capsys
):
    main(
        [
            "rename",
            "-i",
            source,
            "--pattern",
            "^Old$",
            "--replacement",
            name,
            "--preserve-properties",
            "yes",
            "--rooting-token",
            "yes",
        ]
    )
    output = capsys.readouterr().out
    assert output == expected + "\n"
    original = read_tree(source, "1", True, quiet=True)
    tree = read_tree(output, "auto-strict", True, quiet=True)
    assert tree.is_leaf and tree.name == name
    assert tree.dist == original.dist
    assert tree.props.get("tag") == original.props.get("tag")
    info = get_rooting_info(tree)
    assert info.source == "marker" and info.rooted is rooted


@pytest.mark.parametrize(
    "command", ["sample", "skim", "annotate", "transfer", "compose"]
)
def test_failed_tree_output_preserves_companion_files(tmp_path, command):
    table = tmp_path / "input.tsv"
    table.write_text("leaf_name\ttrait\nA\tx\nB\tx\n")
    source = tmp_path / "source.nwk"
    source.write_text("(A:1,B:1)R;")
    report = tmp_path / "report.tsv"
    outputs = [report]
    options = {
        "sample": ["--n", "1", "--report", str(report)],
        "skim": ["--group-table-prefix", str(tmp_path / "group")],
        "annotate": ["--table", str(table), "--report", str(report)],
        "transfer": [
            "--infile2",
            str(source),
            "--format2",
            "1",
            "--name",
            "yes",
            "--report",
            str(report),
        ],
        "compose": [
            "--name-source",
            str(source),
            "--source-format",
            "1",
            "--report",
            str(report),
        ],
    }
    if command == "skim":
        outputs = [tmp_path / "group.all.tsv", tmp_path / "group.sampled.tsv"]
    for output in outputs:
        output.write_text("previous output\n")
    with pytest.raises(OSError):
        main(
            [
                command,
                "--infile",
                str(source),
                "--format",
                "1",
                "--outfile",
                str(tmp_path / "missing" / "out.nwk"),
                *options[command],
            ]
        )
    assert all(output.read_text() == "previous output\n" for output in outputs)


def test_tree_and_table_rollback_after_install_failure(tmp_path, monkeypatch):
    from nwkit import output_transaction as transaction

    tree_path, table_path = tmp_path / "tree.nwk", tmp_path / "table.tsv"
    for path in (tree_path, table_path):
        path.write_text("previous\n")
    original = transaction.replace_output
    calls = 0

    def fail_second(source, target):
        nonlocal calls
        calls += 1
        if calls == 2:
            raise OSError("injected installation failure")
        return original(source, target)

    monkeypatch.setattr(transaction, "replace_output", fail_second)
    tree = read_tree("(A:1,B:1)R;", "1", True, quiet=True)
    with pytest.raises(OSError, match="injected"):
        write_tree_with_tables(
            tree,
            make_args(outfile=str(tree_path)),
            format=1,
            tables=[(table_path, pd.DataFrame({"x": [1]}))],
        )
    assert tree_path.read_text() == table_path.read_text() == "previous\n"
    assert sorted(path.name for path in tmp_path.iterdir()) == ["table.tsv", "tree.nwk"]


def test_stream_failure_restores_table(tmp_path):
    class BrokenStream(io.StringIO):
        def write(self, text):
            raise OSError("broken stream")

    path = tmp_path / "table.tsv"
    path.write_text("previous\n")
    tree = read_tree("(A:1,B:1)R;", "1", True, quiet=True)
    with pytest.raises(OSError, match="broken stream"):
        write_tree_with_tables(
            tree,
            make_args(outfile=BrokenStream()),
            format=1,
            tables=[(path, pd.DataFrame({"x": [1]}))],
        )
    assert path.read_text() == "previous\n"


def test_successful_stream_and_table(tmp_path, capsys):
    tree = read_tree("(A:1,B:1)R;", "1", True, quiet=True)
    path = tmp_path / "table.tsv"
    write_tree_with_tables(
        tree,
        make_args(outfile="-"),
        format=1,
        tables=[(path, pd.DataFrame({"x": [1]}))],
    )
    assert capsys.readouterr().out == "(A:1,B:1)R;\n"
    assert path.read_text() == "x\n1\n"


def test_standalone_tree_preserves_existing_output_on_partial_write(
    tmp_path, monkeypatch
):
    import os

    from nwkit import output_transaction as transaction
    from nwkit.util import write_tree

    path = tmp_path / "tree.nwk"
    path.write_text("previous output\n")
    original_fdopen = os.fdopen

    class FailingWriter:
        def __init__(self, handle):
            self.handle = handle

        def __enter__(self):
            return self

        def __exit__(self, *args):
            self.handle.close()

        def write(self, text):
            self.handle.write(text[:5])
            self.handle.flush()
            raise OSError("injected partial write")

    def fdopen(descriptor, mode, **kwargs):
        handle = original_fdopen(descriptor, mode, **kwargs)
        return FailingWriter(handle) if mode == "w" else handle

    monkeypatch.setattr(transaction.os, "fdopen", fdopen)
    tree = read_tree("(A:1,B:1);", "1", True, quiet=True)
    with pytest.raises(OSError, match="injected partial write"):
        write_tree(tree, make_args(outfile=str(path)), format=1)
    assert path.read_text() == "previous output\n"
    assert list(tmp_path.iterdir()) == [path]


def test_tree_serializer_reuses_enclosing_transaction_stage(tmp_path):
    from nwkit.output_transaction import output_transaction
    from nwkit.util import write_tree

    path = tmp_path / "tree.nwk"
    tree = read_tree("(A:1,B:1);", "1", True, quiet=True)
    with output_transaction([path]) as staged:
        write_tree(tree, make_args(outfile=staged[path]), format=1)
        assert not path.exists()
    assert path.read_text() == "(A:1,B:1);"
    # Leaving the context must also restore normal standalone publication.
    write_tree(tree, make_args(outfile=str(path)), format=1)
    assert path.read_text() == "(A:1,B:1);"

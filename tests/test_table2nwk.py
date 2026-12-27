import gzip
import io
import sys

import pandas as pd
import pytest

from nwkit.cli import main
from nwkit.nwk2table import nwk2table_main
from nwkit.table2nwk import _read_table, table2nwk_main
from nwkit.util import compute_node_ages, read_tree
from tests.helpers import make_args


def _table_input(tmp_path, monkeypatch, mode, text):
    if mode == "stdin":
        monkeypatch.setattr("sys.stdin", io.StringIO(text))
        return "-"
    source = tmp_path / ("input.tsv.gz" if mode == "gzip" else "input.tsv")
    if mode == "gzip":
        with gzip.open(source, "wt", encoding="utf-8") as handle:
            handle.write(text)
    else:
        source.write_text(text, encoding="utf-8")
    return str(source)


class TestTable2NwkMain:
    @pytest.mark.parametrize("mode", ["stdin", "gzip", "plain"])
    @pytest.mark.parametrize(
        ("table", "error"),
        [
            ('"branch_"id\tparent\n0\t-1\n1\t0\n', "malformed"),
            ('branch_id\tparent\tdist\n0\t-1\t\n1\t0\t"1"0\n', "malformed"),
            ('branch_id\tparent\n0\t-1\n"1"0\t0\n2\t10\n', "malformed"),
            ('branch_id\tparent\tname\n0\t-1\tR\n1\t0\t"A"x', "malformed"),
            ('branch_id\tparent\tnote\n0\t-1\t"a\nb" \n1\t0\t\n', "malformed"),
            ('branch_id\tparent\tname\n0\t-1\tR\n1\t0\t"A\n', "malformed"),
            (
                "branch_id\tparent\tname\n9\t0\t-1\tR\n8\t1\t0\tA\n",
                "expected 3 fields, found 4",
            ),
            ("branch_id\tparent\n0\t-1\n1\t0\t\n", "expected 2 fields, found 3"),
            ("branch_id\tparent\tdist\n0\t-1\n1\t0\t1\n", "expected 3 fields, found 2"),
            (
                'branch_id\tparent\tnote\n0\t-1\t"a\nb"\n1\t0',
                "expected 3 fields, found 2",
            ),
            ('branch_id\tparent\n0\t-1\n""\n', "expected 2 fields, found 1"),
            ("branch_id\tparent\tname\n0\t-1\tR\n\t\n", "expected 3 fields, found 2"),
        ],
        ids=[
            "header-junk",
            "dist-junk",
            "id-junk",
            "name-junk",
            "multiline-junk",
            "unclosed",
            "implicit-index",
            "extra-empty",
            "short-first",
            "short-last",
            "quoted-empty-record",
            "tabs-only",
        ],
    )
    def test_rejects_malformed_records_before_output(
        self, tmp_path, monkeypatch, capsys, mode, table, error
    ):
        source = _table_input(tmp_path, monkeypatch, mode, "\ufeff" + table)
        output = tmp_path / "out.nwk"
        output.write_bytes(b"previous tree\n")
        with pytest.raises(ValueError, match=error):
            main(["table2nwk", "-i", source, "-o", str(output)])
        assert capsys.readouterr().out == ""
        assert output.read_bytes() == b"previous tree\n"

    @pytest.mark.parametrize("mode", ["stdin", "gzip", "plain"])
    def test_roundtrip_quoted_fields_and_explicit_empty_cells(
        self, tmp_path, monkeypatch, mode
    ):
        text = (
            '\ufeff\r\n  \r\n"branch_id"\tparent\tname\tdist\r\n'
            '0\t-1\tR\t""\r\n\r\n'
            '1\t0\tA"one\t"1.0000000000000002"\r\n'
            '2\t0\t"B""two\tand\nmore"\t'
        )
        source = _table_input(tmp_path, monkeypatch, mode, text)
        tree = tmp_path / "tree.nwk"
        table = tmp_path / "nodes.tsv"
        main(["table2nwk", "-i", source, "-o", str(tree)])
        main(["nwk2table", "-i", str(tree), "-o", str(table)])
        restored = _read_table(table)
        assert restored["name"].tolist() == ["R", 'A"one', 'B"two\tand\nmore']
        assert restored["dist"].tolist() == ["", "1.0000000000000002", ""]

    @pytest.mark.parametrize("mode", ["stdin", "gzip", "plain"])
    def test_input_containers_preserve_literal_node_names(
        self, tmp_path, monkeypatch, mode
    ):
        text = "\ufeffbranch_id\tparent\tname\n2\t0\t001\n0\t-1\tR\n1\t0\tNA\n"
        source = _table_input(tmp_path, monkeypatch, mode, text)
        output = tmp_path / "out.nwk"
        table2nwk_main(make_args(infile=source, outfile=str(output)))
        tree = read_tree(str(output), "1", True, quiet=True)
        assert list(tree.leaf_names()) == ["001", "NA"]

    @pytest.mark.parametrize("mode", ["stdin", "gzip", "plain"])
    def test_nul_in_names_and_extra_headers_is_literal(
        self, tmp_path, monkeypatch, mode
    ):
        text = (
            '\ufeff\n  \nbranch_id\tparent\tname\tbranch_id\x00bad\t"name\x00bad"\n'
            "0\t-1\tR\tignored\tother\n\n"
            '1\t0\t"A\x00B"\tignored\tother\n'
            "2\t0\tA\x00C\tignored\tother\n"
            "3\t0\t\x01n\x00\x00\x01e\x00\tignored\tother\n"
        )
        source = _table_input(tmp_path, monkeypatch, mode, text)
        output = tmp_path / "out.nwk"
        main(["table2nwk", "-i", source, "-o", str(output)])
        tree = read_tree(str(output), "1", True, quiet=True)
        assert list(tree.leaf_names()) == ["A\x00B", "A\x00C", "\x01n\x00\x00\x01e\x00"]

    @pytest.mark.parametrize("mode", ["stdin", "gzip", "plain"])
    @pytest.mark.parametrize(
        ("header", "leaf", "error"),
        [
            (
                "branch_id\tparent\tname",
                "1\x00bad\t0\tA",
                "'branch_id' must contain integers",
            ),
            (
                "branch_id\tparent\tname",
                "1\t0\x00bad\tA",
                "'parent' must contain integers",
            ),
            (
                "branch_id\tparent\tdist",
                "1\t0\t1.5\x00bad",
                "'dist' must contain numeric",
            ),
            (
                "branch_id\tparent\tsupport",
                '1\t0\t"90\x00bad"',
                "'support' must contain numeric",
            ),
            (
                "branch_id\x00bad\tparent\tname",
                "1\t0\tA",
                "Missing required column(s): branch_id",
            ),
            (
                "branch_id\tparent\x00bad\tname",
                "1\t0\tA",
                "Missing required column(s): parent",
            ),
        ],
        ids=[
            "branch_id",
            "parent",
            "dist",
            "support",
            "branch-header",
            "parent-header",
        ],
    )
    def test_nul_cannot_hide_invalid_numbers_or_missing_columns(
        self, tmp_path, monkeypatch, capsys, mode, header, leaf, error
    ):
        text = f"{header}\n0\t-1\t\n{leaf}\n2\t0\t\n"
        source = _table_input(tmp_path, monkeypatch, mode, text)
        output = tmp_path / "out.nwk"
        output.write_bytes(b"previous tree\n")
        monkeypatch.setattr(
            "sys.argv", ["nwkit", "table2nwk", "-i", source, "-o", str(output)]
        )

        assert main() == 2
        captured = capsys.readouterr()
        assert error in captured.err
        assert captured.out == ""
        assert output.read_bytes() == b"previous tree\n"

    def test_nul_late_in_quoted_field_is_preserved(self, monkeypatch):
        note = "x" * 300_000 + "\n\t\x00end"
        text = (
            "branch_id\tparent\tname\tnote\x00extra\n0\t-1\tR\t\x01n\n"
            f'1\t0\tNA\t"{note}"\n\n2\t0\t001\t\n'
        )
        stream = io.StringIO(text)
        monkeypatch.setattr("sys.stdin", stream)
        table = _read_table("-")
        assert table["note\x00extra"].tolist() == ["\x01n", note, ""]
        assert table["name"].tolist() == ["R", "NA", "001"]
        assert not stream.closed

    def test_invalid_id_after_long_quoted_field_leaves_stdout_empty(
        self, monkeypatch, capsys
    ):
        note = "x" * 300_000
        stream = io.StringIO(
            f'branch_id\tparent\tnote\n0\t-1\t"{note}\nend"\n1\x00bad\t0\t\n'
        )
        monkeypatch.setattr("sys.stdin", stream)
        with pytest.raises(ValueError, match="'branch_id' must contain integers"):
            main(["table2nwk"])
        assert capsys.readouterr().out == ""
        assert not stream.closed

    @pytest.mark.parametrize("column", ["branch_id", "parent", "name", "dist"])
    @pytest.mark.parametrize("prefix", ["", "\ufeff", "\n \n"])
    def test_rejects_ambiguous_duplicate_headers_before_output(
        self, tmp_path, column, prefix
    ):
        table_path = tmp_path / "ambiguous.tsv"
        table_path.write_text(
            f"{prefix}branch_id\tparent\tname\tdist\t{column}\n"
            "0\t-1\troot\t0\t0\n1\t0\t001\t1\t99\n",
            encoding="utf-8",
        )
        outfile = tmp_path / "output.nwk"
        outfile.write_text("original tree")
        with pytest.raises(ValueError, match="duplicat.*column"):
            table2nwk_main(make_args(infile=str(table_path), outfile=str(outfile)))
        assert outfile.read_text() == "original tree"

    def test_roundtrip_exact_lengths_through_file(self, tmp_nwk, tmp_path, tmp_outfile):
        source = tmp_nwk(
            "((A:0.012345678901234567,B:0.012345678901234567)"
            "X:0.9876543210987654,C:1)ROOT:0.275416287654321;"
        )
        table = str(tmp_path / "tree.tsv")
        main(["nwk2table", "-i", source, "-o", table, "--age", "yes"])
        main(["table2nwk", "-i", table, "-o", tmp_outfile])

        original = read_tree(source, "auto", True, quiet=True)
        tree = read_tree(tmp_outfile, "auto", True, quiet=True)
        assert [(n.name, n.dist) for n in tree.traverse()] == [
            (n.name, n.dist) for n in original.traverse()
        ]
        assert compute_node_ages(tree)[tree] == 1.0

    def test_roundtrip_exact_lengths_through_stdin(self, monkeypatch, capsys):
        source = f"[&U]((A:{sys.float_info.max},B:0)0.987654321:5e-324,C);"
        monkeypatch.setattr(sys, "stdin", io.StringIO(source))
        main(["nwk2table", "-f", "0"])
        monkeypatch.setattr(sys, "stdin", io.StringIO(capsys.readouterr().out))
        main(["table2nwk"])

        tree = read_tree(capsys.readouterr().out, "0", True, quiet=True)
        assert tree.props["nwkit_rooted"] == "no"
        assert tree.dist is None
        ab = tree.common_ancestor(["A", "B"])
        assert ab.support == 0.987654
        assert ab.dist == 5e-324
        assert tree["A"].dist == sys.float_info.max
        assert tree["B"].dist == 0.0
        assert tree["C"].dist is None

    @pytest.mark.parametrize(
        "outformat, expected",
        [
            ("auto", "(A:0.123456789,B:1)80:0.987654321;"),
            ("1", "(A:0.123456789,B:1)R:0.987654321;"),
            ("4", "(A:0.123456789,B:1);"),
            ("6", "(A,B):0.987654321;"),
            ("9", "(A,B);"),
        ],
    )
    def test_length_fields_follow_table_format(
        self, monkeypatch, capsys, outformat, expected
    ):
        table = (
            "branch_id\tparent\tname\tdist\tsupport\n"
            "0\t-1\tR\t0.987654321\t80\n1\t0\tA\t0.123456789\t\n2\t0\tB\t1\t\n"
        )
        monkeypatch.setattr(sys, "stdin", io.StringIO(table))
        main(["table2nwk", "-of", outformat])
        captured = capsys.readouterr()
        assert captured.out.strip() == expected
        assert ("internal node names may not be retained" in captured.err) == (
            outformat == "auto"
        )

    def test_roundtrip_support_tree(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:1,B:2)80:3,C:4);", "tree.nwk")
        table_path = tmp_path / "tree.tsv"
        outfile = tmp_path / "roundtrip.nwk"
        nwk2table_main(
            make_args(infile=infile, outfile=str(table_path), age=False, sister=True)
        )
        table2nwk_main(
            make_args(infile=str(table_path), outfile=str(outfile), outformat="auto")
        )
        tree = read_tree(
            str(outfile), format="auto", quoted_node_names=True, quiet=True
        )
        assert set(tree.leaf_names()) == {"A", "B", "C"}
        assert abs(next(tree.search_nodes(name="A")).dist - 1.0) < 1e-6
        assert abs(next(tree.search_nodes(name="B")).dist - 2.0) < 1e-6
        assert abs(tree.common_ancestor(["A", "B"]).support - 80.0) < 1e-6

    def test_roundtrip_named_internal_nodes(self, tmp_nwk, tmp_path):
        infile = tmp_nwk("((A:1,B:2)AB:3,C:4)root;", "tree.nwk")
        table_path = tmp_path / "tree.tsv"
        outfile = tmp_path / "roundtrip_named.nwk"
        nwk2table_main(
            make_args(infile=infile, outfile=str(table_path), age=False, sister=True)
        )
        table2nwk_main(
            make_args(infile=str(table_path), outfile=str(outfile), outformat="auto")
        )
        tree = read_tree(
            str(outfile), format="auto", quoted_node_names=True, quiet=True
        )
        assert tree.name == "root"
        assert tree.common_ancestor(["A", "B"]).name == "AB"
        assert abs(next(tree.search_nodes(name="A")).dist - 1.0) < 1e-6

    def test_rejects_multiple_roots(self, tmp_path):
        table_path = tmp_path / "invalid.tsv"
        pd.DataFrame(
            [
                {"branch_id": 0, "parent": -1, "name": "root1"},
                {"branch_id": 1, "parent": -1, "name": "root2"},
            ]
        ).to_csv(table_path, sep="\t", index=False)
        args = make_args(infile=str(table_path), outfile="-", outformat="auto")
        with pytest.raises(ValueError, match="exactly one root"):
            table2nwk_main(args)

    @pytest.mark.parametrize(
        "column,value",
        [
            ("dist", "inf"),
            ("dist", "-Infinity"),
            ("support", "NAN"),
            ("support", "1e9999"),
        ],
    )
    def test_rejects_non_finite_numeric_values(self, tmp_path, column, value):
        table_path = tmp_path / "invalid.tsv"
        rows = [
            {"branch_id": 0, "parent": -1, "name": "root", column: ""},
            {"branch_id": 1, "parent": 0, "name": "A", column: value},
        ]
        pd.DataFrame(rows).to_csv(table_path, sep="\t", index=False)

        with pytest.raises(
            ValueError, match="Column '{}' must contain finite".format(column)
        ):
            table2nwk_main(
                make_args(
                    infile=str(table_path),
                    outfile=str(tmp_path / "output.nwk"),
                    outformat="auto",
                )
            )


@pytest.mark.parametrize(
    ("links", "message"),
    [
        ("0\t-1\n2\t1\n1\t2\n", "cycle"),
        ("0\t-1\n2\t1\n", "Parent branch_id 1 was not found"),
    ],
)
def test_invalid_parent_chain_preserves_output(tmp_path, links, message):
    source = tmp_path / "invalid.tsv"
    source.write_text("branch_id\tparent\n" + links)
    target = tmp_path / "tree.nwk"
    target.write_text("previous tree")
    with pytest.raises(ValueError, match=message):
        table2nwk_main(make_args(infile=str(source), outfile=str(target)))
    assert target.read_text() == "previous tree"

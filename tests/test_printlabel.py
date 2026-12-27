import sys

import pytest

from nwkit.cli import main
from nwkit.printlabel import printlabel_main
from tests.helpers import make_args


@pytest.mark.parametrize("tree", ["(A:1,B:1);", "A:1;"])
def test_invalid_pattern_preserves_report_even_without_targets(
    tree, tmp_path, monkeypatch, capsys
):
    outfile = tmp_path / "labels.txt"
    outfile.write_bytes(b"previous\n")
    argv = ["nwkit", "printlabel", "-i", tree, "-t", "intnode", "-p", "["]
    monkeypatch.setattr(sys, "argv", [*argv, "-o", str(outfile)])
    assert main() == 2
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "nwkit: error:" in captured.err
    assert "--pattern" in captured.err and "unterminated" in captured.err
    assert "Traceback" not in captured.err
    assert outfile.read_bytes() == b"previous\n"


def test_invalid_pattern_debug_reraises(monkeypatch):
    argv = ["nwkit", "printlabel", "-i", "(A,B);", "--pattern", "(", "--debug"]
    monkeypatch.setattr(sys, "argv", argv)
    with pytest.raises(ValueError, match="--pattern") as error:
        main()
    assert error.value.__cause__ is not None


def test_pattern_matches_whole_label(capsys):
    main(["printlabel", "-i", "(A:1,AA:1,BA:1);", "-p", "A"])
    assert capsys.readouterr().out == "A\n"


class TestPrintlabelMain:
    def test_print_all_labels(self, tmp_nwk, capsys):
        path = tmp_nwk("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root;")
        args = make_args(
            infile=path,
            format="1",
            pattern=".*",
            target="all",
            sister=False,
        )
        printlabel_main(args)
        captured = capsys.readouterr()
        assert "A" in captured.out
        assert "B" in captured.out
        assert "AB" in captured.out

    def test_print_leaf_labels(self, tmp_nwk, capsys):
        path = tmp_nwk("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root;")
        args = make_args(
            infile=path,
            format="1",
            pattern=".*",
            target="leaf",
            sister=False,
        )
        printlabel_main(args)
        captured = capsys.readouterr()
        assert "A" in captured.out
        assert "B" in captured.out
        assert "AB" not in captured.out

    def test_no_match(self, tmp_nwk, capsys):
        path = tmp_nwk("((A:1,B:1):1,(C:1,D:1):1);")
        args = make_args(
            infile=path,
            pattern="Z.*",
            target="leaf",
            sister=False,
        )
        printlabel_main(args)
        captured = capsys.readouterr()
        assert captured.out.strip() == ""

    def test_exact_leaf_label_set(self, tmp_nwk, capsys):
        """Verify exact set of leaf labels printed with pattern filter."""
        path = tmp_nwk("((A1:1,A2:1):1,(B1:1,B2:1):1);")
        args = make_args(
            infile=path,
            pattern="A.*",
            target="leaf",
            sister=False,
        )
        printlabel_main(args)
        captured = capsys.readouterr()
        printed = set(captured.out.strip().split("\n"))
        assert printed == {"A1", "A2"}

    def test_sister_exact_labels(self, tmp_nwk, capsys):
        """Verify exact sister labels for pattern-matched leaves."""
        path = tmp_nwk("((A:1,B:1):1,(C:1,D:1):1);")
        args = make_args(
            infile=path,
            pattern="A",
            target="leaf",
            sister=True,
        )
        printlabel_main(args)
        captured = capsys.readouterr()
        assert captured.out.splitlines() == ["B"]

    def test_sister_output_unnamed_internal_does_not_raise(self, tmp_nwk, capsys):
        path = tmp_nwk("(A:1,(B:1,C:1):1);")
        args = make_args(
            infile=path,
            format="1",
            pattern="A",
            target="leaf",
            sister=True,
        )
        printlabel_main(args)
        captured = capsys.readouterr()
        assert captured.out.strip() == ""

    def test_unnamed_node_does_not_print_literal_none(self, tmp_nwk, capsys):
        path = tmp_nwk("((A:1,B:1):1,(C:1,D:1):1);")
        args = make_args(
            infile=path,
            format="1",
            pattern=".*",
            target="intnode",
            sister=False,
        )
        printlabel_main(args)
        captured = capsys.readouterr()
        assert "None" not in captured.out

    def test_intnode_exact_labels(self, tmp_nwk, capsys):
        """Verify exact set of internal node names printed."""
        path = tmp_nwk("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root;")
        args = make_args(
            infile=path,
            format="1",
            pattern=".*",
            target="intnode",
            sister=False,
        )
        printlabel_main(args)
        captured = capsys.readouterr()
        printed = set(captured.out.strip().split("\n"))
        assert printed == {"AB", "CD", "root"}

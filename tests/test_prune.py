import io
import sys
from pathlib import Path

import pytest

from nwkit.cli import main
from nwkit.prune import prune_main
from nwkit.util import read_tree
from tests.helpers import make_args


class TestPruneMain:
    @pytest.mark.parametrize(
        "pattern, expected",
        [
            ("cat", "(catfish:1,bobcat:1,dog:1,fox:1,elk:1);"),
            (".*cat.*", "(dog:1,fox:1,elk:1);"),
        ],
    )
    def test_prune_matches_whole_leaf_labels(self, pattern, expected, capsys):
        tree = "(cat:1,catfish:1,bobcat:1,dog:1,fox:1,elk:1);"
        main(["prune", "-i", tree, "--pattern", pattern])
        assert capsys.readouterr().out.strip() == expected

    def test_prune_by_regex(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("(((A1:2,(B1:1,B2:1):1):1,(A2:1,C1:1):2):1,C2:4):0.25;")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            pattern="B.*",
            invert_match=False,
        )
        prune_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        leaf_names = set(tree.leaf_names())
        assert "B1" not in leaf_names
        assert "B2" not in leaf_names
        assert "A1" in leaf_names

    def test_prune_preserves_remaining(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("((A:1,B:1):1,(C:1,D:1):1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            pattern="A",
            invert_match=False,
        )
        prune_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        leaf_names = set(tree.leaf_names())
        assert leaf_names == {"B", "C", "D"}

    def test_prune_to_one_tip_outputs_a_direct_leaf(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("((A:1,B:2):3,C:4);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            pattern="B|C",
            invert_match=False,
        )

        prune_main(args)

        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert tree.is_leaf
        assert tree.name == "A"
        assert tree.dist == pytest.approx(4.0)
        assert Path(tmp_outfile).read_text() == "A:4;"

    def test_prune_writes_exact_collapsed_length_and_nhx(self, capsys):
        source = "(C:1.2345678901234567[&&NHX:k=v],(A:0.1,B:1):0.2)R:1;"
        options = ["--pattern", "B", "--preserve-properties", "yes"]
        main(["prune", "-i", source, "-of", "5", *options])
        assert capsys.readouterr().out.strip() == (
            "(C:1.2345678901234567[&&NHX:k=v],A:0.30000000000000004):1;"
        )

    def test_prune_all_leaves_raises(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("((A:1,B:1):1,(C:1,D:1):1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            pattern=".*",
            invert_match=False,
        )
        with pytest.raises(
            ValueError, match="All leaves would be pruned.*--pattern/--invert-match"
        ):
            prune_main(args)

    def test_keep_file_and_stream_preserve_literal_ids_and_lengths(
        self, tmp_path, tmp_outfile, monkeypatch
    ):
        class LineInput(io.StringIO):
            def read(self, *args):
                pytest.fail("Keep IDs must be read line by line")

            def readlines(self, *args):
                pytest.fail("Keep IDs must be read line by line")

        contents = "\ufeff A.* \r\n\t\r\n 葉+ \r\n葉+\r\n\ufeffA1\r\n"
        keep = tmp_path / "keep.txt"
        keep.write_bytes(contents.encode("utf-8"))
        args = ["prune", "-i", "((A.*:1,A1:1):1,葉+:2);", "--keep-file"]
        main([*args, str(keep), "-o", tmp_outfile])
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert {tip.name: tip.dist for tip in tree.leaves()} == {"A.*": 2, "葉+": 2}

        stream = LineInput(contents)
        monkeypatch.setattr(sys, "stdin", stream)
        output = tmp_path / "piped.nwk"
        main([*args, "-", "-o", str(output)])
        assert output.read_bytes() == Path(tmp_outfile).read_bytes()
        assert sys.stdin is stream and not stream.closed

    @pytest.mark.parametrize("source", ["file", "stdin"])
    @pytest.mark.parametrize(
        "contents, message",
        [
            ("", "--keep-file must contain at least one leaf ID"),
            ("\ufeff", "--keep-file must contain at least one leaf ID"),
            (" \t\n\n", "--keep-file must contain at least one leaf ID"),
            ("\ufeff\ufeffA\n", "--keep-file.*match"),
            ("A.*\n", "--keep-file.*match"),
        ],
    )
    def test_invalid_keep_file_preserves_output(
        self, tmp_path, monkeypatch, source, contents, message
    ):
        stream = io.StringIO(contents)
        monkeypatch.setattr(sys, "stdin", stream)
        keep = "-"
        if source == "file":
            keep = str(tmp_path / "keep.txt")
            Path(keep).write_text(contents, encoding="utf-8")
        output = tmp_path / "out.nwk"
        output.write_bytes(b"previous")
        tree = "(A:1,B:1);"

        with pytest.raises(ValueError, match=message) as error:
            main(["prune", "-i", tree, "--keep-file", keep, "-o", str(output)])

        assert "--pattern" not in str(error.value)
        assert "--invert-match" not in str(error.value)
        assert output.read_bytes() == b"previous"
        assert sys.stdin is stream and not stream.closed

    @pytest.mark.parametrize(
        "option", [("--pattern", "A"), ("-p", "["), ("--invert-match", "yes")]
    )
    def test_keep_stdin_rejects_pattern_options(self, monkeypatch, tmp_path, option):
        stream = io.StringIO("A\n")
        monkeypatch.setattr(sys, "stdin", stream)
        output = tmp_path / "out.nwk"
        output.write_bytes(b"previous")
        args = ["prune", "-i", "(A:1,B:1);", "--keep-file", "-", "-o", str(output)]
        with pytest.raises(ValueError, match="--keep-file.*--pattern.*--invert-match"):
            main([*args, *option])
        assert stream.tell() == 0
        assert output.read_bytes() == b"previous"

    def test_prune_main_rejects_shared_stdin_before_reading(self, monkeypatch):
        stream = io.StringIO("(A:1,B:1);")
        monkeypatch.setattr(sys, "stdin", stream)
        args = make_args(infile="-", keep_file="-", pattern=".*", invert_match=False)
        with pytest.raises(ValueError, match="--infile.*--keep-file"):
            prune_main(args)
        assert stream.tell() == 0

    @pytest.mark.parametrize("option", ["--outfile", "--audit"])
    def test_literal_dash_keep_file_is_protected(self, tmp_path, monkeypatch, option):
        monkeypatch.chdir(tmp_path)
        keep = tmp_path / "-"
        keep.write_bytes(b"A\n")
        args = ["prune", "-i", "(A:1,B:1);", "--keep-file", "./-"]
        with pytest.raises(ValueError, match="keep[-_]file"):
            main([*args, option, str(keep)])
        assert keep.read_bytes() == b"A\n"

    def test_wiki_prune_branch_length_after_removal(self, tmp_nwk, tmp_outfile):
        """Wiki: when B1 is pruned, B2 absorbs the dissolved parent's branch length.

        Input:  (((A1:2.0,(B1:1.0,B2:1.0):1.0):1.0,(A2:1.0,C1:1.0):2.0):1.0,C2:4.0):0.25;
        After pruning B1|C2:
        Output: (((A1:2,B2:2):1,(A2:1,C1:1):2):1):0.25;

        B2 dist = 1.0 (original) + 1.0 (dissolved parent) = 2.0
        A1 dist = 2.0 (unchanged)
        """
        path = tmp_nwk(
            "(((A1:2.0,(B1:1.0,B2:1.0):1.0):1.0,(A2:1.0,C1:1.0):2.0):1.0,C2:4.0):0.25;"
        )
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            pattern="B1|C2",
            invert_match=False,
        )
        prune_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        leaves = {l.name: l.dist for l in tree.leaves()}
        assert set(leaves) == {"A1", "B2", "A2", "C1"}
        assert abs(leaves["B2"] - 2.0) < 1e-6
        assert abs(leaves["A1"] - 2.0) < 1e-6
        assert abs(leaves["A2"] - 1.0) < 1e-6
        assert abs(leaves["C1"] - 1.0) < 1e-6

    def test_wiki_invert_match_exact(self, tmp_nwk, tmp_outfile):
        """Wiki invert_match example: keep only A.* and B.* tips.

        Input:  (((A1:2.0,(B1:1.0,B2:1.0):1.0):1.0,(A2:1.0,C1:1.0):2.0):1.0,C2:4.0):0.25;
        Output: (((A1:2,(B1:1,B2:1):1):1,A2:3):1):0.25;

        A2 absorbs C1's dissolved parent: dist = 1.0 + 2.0 = 3.0
        """
        path = tmp_nwk(
            "(((A1:2.0,(B1:1.0,B2:1.0):1.0):1.0,(A2:1.0,C1:1.0):2.0):1.0,C2:4.0):0.25;"
        )
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            pattern="A.*|B.*",
            invert_match=True,
        )
        prune_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        leaf_names = set(tree.leaf_names())
        assert leaf_names == {"A1", "A2", "B1", "B2"}
        leaves = {l.name: l.dist for l in tree.leaves()}
        assert abs(leaves["A1"] - 2.0) < 1e-6
        assert abs(leaves["B1"] - 1.0) < 1e-6
        assert abs(leaves["B2"] - 1.0) < 1e-6
        assert abs(leaves["A2"] - 3.0) < 1e-6

    def test_unnamed_leaf_does_not_raise(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("(:1,B:1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            pattern="B",
            invert_match=False,
        )
        prune_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert set(tree.leaf_names()) == {None}

    def test_taxonomic_species_like_labels_remain_exact(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk(
            "((Dictyostelium_discoideum:1,Dictyostelium_cf_discoideum:1):1,Amoeba_sp_JDSRuffled:1);"
        )
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            pattern="^Dictyostelium_discoideum$",
            invert_match=False,
        )
        prune_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert set(tree.leaf_names()) == {
            "Dictyostelium_cf_discoideum",
            "Amoeba_sp_JDSRuffled",
        }

    def test_preserve_properties_keeps_nhx_and_marks_collapsed_event_boundary(
        self, tmp_nwk, tmp_outfile
    ):
        path = tmp_nwk(
            "(((A:1,B:1)n1:1[&&NHX:D=N:H=N],"
            "(C:1,D:1)n2:1[&&NHX:D=N:H=N])dup:1[&&NHX:D=Y:H=N],"
            "E:2)root[&&NHX:D=N:H=N];"
        )
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            pattern="A|B",
            invert_match=False,
            preserve_properties=True,
        )
        prune_main(args)
        output = Path(tmp_outfile).read_text()
        assert "D=N" in output
        assert "NWKIT_COLLAPSED_EVENT_BOUNDARY=Y" in output
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        cd = tree.common_ancestor(["C", "D"])
        assert cd.props["NWKIT_COLLAPSED_EVENT_BOUNDARY"] == "Y"

    def test_preserve_properties_propagates_boundary_through_pruned_chain(
        self, tmp_nwk, tmp_outfile
    ):
        path = tmp_nwk(
            "((((A:1,B:1)kept:1[&&NHX:D=N:H=N],"
            "(C:1,D:1)lost1:1[&&NHX:D=N:H=N])middle:1[&&NHX:D=N:H=N],"
            "(E:1,F:1)lost2:1[&&NHX:D=N:H=N])dup:1[&&NHX:D=Y:H=N],"
            "G:3)root[&&NHX:D=N:H=N];"
        )
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            pattern="C|D|E|F",
            invert_match=False,
            preserve_properties=True,
        )
        prune_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        ab = tree.common_ancestor(["A", "B"])
        assert ab.props["NWKIT_COLLAPSED_EVENT_BOUNDARY"] == "Y"


@pytest.mark.parametrize("remove, clean", [("X", False), ("X", True), ("B", True)])
def test_prune_retains_dated_branch_precision(tmp_nwk, tmp_outfile, remove, clean):
    path = tmp_nwk(
        "((A:7.123456789012345,B:7.123456789012345):2.876543210987655,C:10);"
    )
    args = make_args(
        infile=path,
        outfile=tmp_outfile,
        pattern=remove,
        invert_match=False,
        clean_root=clean,
    )
    prune_main(args)
    result = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
    for tip in result.leaves():
        assert result.get_distance(result, tip) == pytest.approx(10.0, abs=1e-14)
    if remove == "X":
        assert next(result.leaves()).dist == 7.123456789012345

import random
from collections import Counter

import pytest
from ete4 import Tree

from nwkit.cli import main
from nwkit.rooting_state import get_rooting_info
from nwkit.shuffle import print_rf_dist, shuffle_main
from nwkit.util import read_tree
from tests.helpers import make_args, make_deep_ladder_tree


def _shuffle_topology(capsys, newick, *options, seed=0, fmt="1"):
    args = ["shuffle", "--topology", "yes", "-i", newick, "-f", fmt]
    main([*args, "--seed", str(seed), *options])
    return capsys.readouterr().out.strip()


class TestPrintRfDist:
    def test_same_tree(self, capsys):
        t1 = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=1)
        t2 = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=1)
        print_rf_dist(t1, t2)
        captured = capsys.readouterr()
        assert "Robinson-Foulds distance" in captured.err
        assert "0" in captured.err

    def test_one_tip_tree_clamps_negative_rf_maximum(self, capsys):
        t1 = Tree("A;", parser=1)
        t2 = Tree("A;", parser=1)

        print_rf_dist(t1, t2)

        assert "Robinson-Foulds distance = 0 (max = 0)" in capsys.readouterr().err

    def test_whitespace_only_leaf_name_skips_rf(self, capsys):
        t1 = Tree("('   ':1,A:1);", parser=1)
        t2 = Tree("('   ':1,A:1);", parser=1)

        print_rf_dist(t1, t2)

        captured = capsys.readouterr()
        assert "Skipping RF distance" in captured.err
        assert "Robinson-Foulds distance =" not in captured.err


class TestShuffleMain:
    @pytest.mark.slow
    def test_deep_ladder_does_not_exceed_python_recursion_limit(
        self,
        monkeypatch,
        tmp_outfile,
    ):
        tree = make_deep_ladder_tree(1200)
        monkeypatch.setattr("nwkit.shuffle.read_tree", lambda *args, **kwargs: tree)
        args = make_args(
            infile="unused",
            outfile=tmp_outfile,
            topology=False,
            branch_length=False,
            label=True,
        )

        shuffle_main(args)

        output = read_tree(
            tmp_outfile,
            format="auto",
            quoted_node_names=True,
            quiet=True,
        )
        assert len(list(output.leaves())) == 1200

    def test_seed_makes_output_reproducible(self, tmp_nwk, tmp_path):
        path = tmp_nwk("(((A:1,B:2):3,C:4):5,(D:6,E:7):8);")
        outputs = [tmp_path / "first.nwk", tmp_path / "second.nwk"]

        for output in outputs:
            args = make_args(
                infile=path,
                outfile=str(output),
                topology=True,
                branch_length=True,
                label=True,
                seed=42,
            )
            state = random.getstate()
            shuffle_main(args)
            assert random.getstate() == state

        assert outputs[0].read_text() == outputs[1].read_text()
        tree = read_tree(
            str(outputs[0]), format="auto", quoted_node_names=True, quiet=True
        )
        assert sorted(tree.leaf_names()) == ["A", "B", "C", "D", "E"]

    @pytest.mark.parametrize(("stem", "expected"), [("", None), (":999", 999)])
    def test_shuffle_branch_length(self, tmp_nwk, tmp_outfile, stem, expected):
        random.seed(42)
        path = tmp_nwk(f"((A:1,B:2):3,(C:4,D:5):6){stem};")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            topology=False,
            branch_length=True,
            label=False,
        )
        shuffle_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert tree.dist == expected
        assert set(tree.leaf_names()) == {"A", "B", "C", "D"}
        # Branch lengths should be shuffled (same values, different assignment)
        branch_lengths = sorted([n.dist for n in tree.traverse() if not n.is_root])
        assert sorted(branch_lengths) == sorted([1, 2, 3, 4, 5, 6])

    def test_shuffle_labels_reports_nonzero_rf_when_topology_changes(
        self, tmp_nwk, tmp_outfile, capsys
    ):
        random.seed(1)
        path = tmp_nwk("((A:1,B:1):1,(C:1,D:1):1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            topology=False,
            branch_length=False,
            label=True,
        )
        shuffle_main(args)
        captured = capsys.readouterr()
        rf_line = [
            line
            for line in captured.err.splitlines()
            if "Robinson-Foulds distance" in line
        ][0]
        rf_value = int(rf_line.split("=")[1].split("(")[0].strip())
        assert rf_value > 0
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert sorted(tree.leaf_names()) == ["A", "B", "C", "D"]

    def test_shuffle_topology(self, tmp_nwk, tmp_outfile):
        random.seed(42)
        path = tmp_nwk("((A:1,B:2):3,(C:4,D:5):6);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            topology=True,
            branch_length=False,
            label=False,
        )
        shuffle_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert set(tree.leaf_names()) == {"A", "B", "C", "D"}

    @pytest.mark.parametrize("stem", [":999", "", ":0"])
    def test_topology_excludes_root_stem(self, capsys, stem):
        source = f"((A:1,B:2)X:3,(C:4,D:5)Y:6)Z{stem};"
        tree = Tree(_shuffle_topology(capsys, source), parser=1)
        assert tree.dist == 0
        assert list(tree.leaf_names()) == list("ABCD")
        lengths = [node.dist for node in tree.descendants()]
        assert len(lengths) == 6
        assert Counter(lengths) <= Counter(list(range(1, 7)) * 2)

    def test_topology_polytomy_preserves_missing_and_zero_edges(self, capsys):
        source = "(A,B:0,C,D:0,E:5,F:6):999;"
        output = _shuffle_topology(capsys, source)
        tree = read_tree(output, format="1", quoted_node_names=True, quiet=True)
        assert get_rooting_info(tree).state == "unknown"
        assert list(tree.leaf_names()) == list("ABCDEF")
        lengths = [node.dist for node in tree.descendants()]
        assert len(lengths) == 10
        assert Counter(lengths) <= Counter([None, 0, None, 0, 5, 6] * 2)

    def test_topology_preserves_seeded_labels_and_valid_draws(self, capsys):
        source = "((A:1,B:2)X:3,(C:4,D:5)Y:6)Z:999;"
        # Seed 6 previously drew both copies of the stem. Seed 9 drew neither.
        output = _shuffle_topology(capsys, source, "--label", "yes", seed=6)
        tree = Tree(output, parser=1)
        assert tree.write(parser=9) == "(C,((A,B),D));"
        assert all(node.dist in range(1, 7) for node in tree.descendants())
        ordered = Tree(_shuffle_topology(capsys, source, seed=6), parser=1)
        assert [n.dist for n in tree.traverse()] == [n.dist for n in ordered.traverse()]
        output = _shuffle_topology(capsys, source, "--label", "yes", seed=9)
        assert output == "(B:4,((A:6,C:3):2,D:6):5):0;"

    @pytest.mark.parametrize(
        ("fmt", "source", "expected_format"),
        [
            ("1", "((A:1,B:2)X:3,(C:4,D:5)Y:6)Z:999;", "1"),
            ("2", "((A:1,B:2)93:3,(C:4,D:5)94:6)90:999;", "0"),
            ("3", "((A:1,B:2)X:3,(C:4,D:5)Y:6)Z:999;", "0"),
            ("4", "((A:1,B:2),(C:4,D:5));", "0"),
            ("5", "((A:1,B:2):3,(C:4,D:5):6):999;", "5"),
            ("6", "((A,B):3,(C,D):6):999;", "0"),
            ("7", "((A:1,B:2)X,(C:4,D:5)Y)Z;", "0"),
            ("8", "((A,B)X,(C,D)Y)Z;", "0"),
        ],
    )
    def test_topology_auto_format(self, capsys, fmt, source, expected_format):
        args = ["shuffle", "--topology", "yes", "-f", fmt, "-i", source, "--seed", "0"]
        main(args)
        auto = capsys.readouterr()
        assert f"Output tree format = {expected_format}\n" in auto.err
        main([*args, "-of", expected_format])
        assert auto.out == capsys.readouterr().out

    def test_topology_format_9_and_explicit_override(self, capsys):
        source = "((A,B),(C,D));"
        assert _shuffle_topology(capsys, source, fmt="9") == source
        explicit = _shuffle_topology(capsys, source, "-of", "1", fmt="9")
        assert explicit == "((A,B),(C,D)):0;"
        rigid = "((A:1,B:2),(C:4,D:5));"
        assert _shuffle_topology(capsys, rigid, "-of", "9", fmt="4") == source

    def test_topology_single_tip(self, capsys):
        assert _shuffle_topology(capsys, "A:999;") == "A:0;"

    def test_shuffle_unrooted_tree_does_not_crash(self, tmp_nwk, tmp_outfile):
        random.seed(7)
        path = tmp_nwk("(A:1,B:1,C:1,D:1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            topology=False,
            branch_length=False,
            label=True,
        )
        shuffle_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert set(tree.leaf_names()) == {"A", "B", "C", "D"}

    def test_shuffle_with_unnamed_leaf_skips_rf_but_writes_output(
        self, tmp_nwk, tmp_outfile, capsys
    ):
        random.seed(9)
        path = tmp_nwk("((:1,B:1):1,(C:1,D:1):1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            topology=False,
            branch_length=False,
            label=True,
        )
        shuffle_main(args)
        captured = capsys.readouterr()
        assert "Skipping RF distance" in captured.err
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert len(list(tree.leaf_names())) == 4

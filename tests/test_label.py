import pytest

from nwkit.cli import main
from nwkit.label import label_main
from nwkit.util import read_tree
from tests.helpers import make_args


@pytest.mark.parametrize("preserve", [None, "no", "yes"])
def test_label_nhx_properties_are_opt_in(capsys, preserve):
    source = (
        "[&U]((A:0.12345678912345678[&&NHX:note=hello],B:1):2[&&NHX:D=N],"
        "C:3):0.9876543210987654[&&NHX:note=top];"
    )
    options = [] if preserve is None else ["--preserve-properties", preserve]
    main(["label", "-i", source, "--target", "intnode", *options])

    output = capsys.readouterr().out
    tree = read_tree(output, "1", True, quiet=True)
    assert (tree.name, tree.dist) == ("n0", 0.9876543210987654)
    assert tree["A"].up.name == "n1"
    assert tree["A"].dist == 0.12345678912345678
    assert tree.props["nwkit_rooted"] == "no"
    assert output.count("nwkit_rooted=") == 1
    assert all(key not in output for key in ("_nwkit_", "name=", "dist=", "support="))
    if preserve == "yes":
        assert tree.props["note"] == "top"
        assert tree["n1"].props["D"] == "N"
        assert tree["A"].props["note"] == "hello"
        assert "note" not in tree["B"].props
    else:
        assert "note=" not in output and "D=" not in output


class TestLabelMain:
    @pytest.mark.parametrize(
        "target, root, clade", [("intnode", "n0", "n1"), ("leaf", None, None)]
    )
    def test_label_round_trips_lengths(self, tmp_nwk, tmp_outfile, target, root, clade):
        path = tmp_nwk(
            "((A:0.12345678901234566,B:0):2.8765432109876543,C):0.9876543210987654;"
        )
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            format="0",
            target=target,
            prefix="n",
            force=False,
        )
        label_main(args)

        assert args.outformat == "auto"
        tree = read_tree(tmp_outfile, "1", True, quiet=True)
        assert [(node.name, node.dist) for node in tree.traverse("preorder")] == [
            (root, 0.9876543210987654),
            (clade, 2.8765432109876543),
            ("A", 0.12345678901234566),
            ("B", 0.0),
            ("C", None),
        ]

    def test_label_leaves_only(self, tmp_nwk, tmp_outfile):
        # Use a tree where leaves have names but we force-overwrite them
        path = tmp_nwk("((X:1,Y:1):1,(Z:1,W:1):1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            target="leaf",
            prefix="leaf",
            force=True,
        )
        label_main(args)
        tree = read_tree(tmp_outfile, format="1", quoted_node_names=True, quiet=True)
        for leaf in tree.leaves():
            assert leaf.name.startswith("leaf")

    def test_wiki_intnode_exact_names(self, tmp_nwk, tmp_outfile):
        """Wiki example: label internal nodes with default prefix 'n'.

        Input:  ((A:1,B:1):1,(C:1,D:1):1);
        Output: ((A:1,B:1)n1:1,(C:1,D:1)n2:1)n0:0;

        All 3 internal nodes get sequential labels n0, n1, n2.
        """
        path = tmp_nwk("((A:1,B:1):1,(C:1,D:1):1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            target="intnode",
            prefix="n",
            force=False,
        )
        label_main(args)
        tree = read_tree(tmp_outfile, format="1", quoted_node_names=True, quiet=True)
        assert set(tree.leaf_names()) == {"A", "B", "C", "D"}
        internal_names = sorted([n.name for n in tree.traverse() if not n.is_leaf])
        assert set(internal_names) == {"n0", "n1", "n2"}
        # Branch lengths preserved
        for leaf in tree.leaves():
            assert abs(leaf.dist - 1.0) < 1e-6

    def test_wiki_preserve_existing_names(self, tmp_nwk, tmp_outfile):
        """Wiki example: preserve existing name AB, label unnamed nodes.

        Input:  ((A:1,B:1)AB:1,(C:1,D:1):1);
        Output: ((A:1,B:1)AB:1,(C:1,D:1)n1:1)n0:0;
        """
        path = tmp_nwk("((A:1,B:1)AB:1,(C:1,D:1):1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            target="all",
            prefix="n",
            force=False,
        )
        label_main(args)
        tree = read_tree(tmp_outfile, format="1", quoted_node_names=True, quiet=True)
        all_names = [n.name for n in tree.traverse()]
        assert "AB" in all_names
        new_names = [n for n in all_names if n.startswith("n")]
        assert len(new_names) == 2
        assert set(tree.leaf_names()) == {"A", "B", "C", "D"}

    def test_wiki_force_overwrite_all(self, tmp_nwk, tmp_outfile):
        """Wiki example: force overwrite all names with custom prefix.

        Input:  ((A:1,B:1)AB:1,(C:1,D:1)CD:1)root;
        Output: ((node3:1,node4:1)node1:1,(node5:1,node6:1)node2:1)node0:0;

        All 7 nodes renamed with prefix 'node' followed by sequential number.
        """
        path = tmp_nwk("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root;")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            target="all",
            prefix="node",
            force=True,
        )
        label_main(args)
        tree = read_tree(tmp_outfile, format="1", quoted_node_names=True, quiet=True)
        all_names = [n.name for n in tree.traverse()]
        assert len(all_names) == 7
        assert all(name.startswith("node") for name in all_names)
        assert len(set(all_names)) == 7
        nums = sorted([int(name.replace("node", "")) for name in all_names])
        assert nums == list(range(7))

    def test_respects_outformat(self, tmp_nwk, tmp_outfile, capsys):
        path = tmp_nwk("((A:1,B:1):1,(C:1,D:1):1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            format="1",
            outformat="9",
            target="intnode",
            prefix="n",
            force=False,
        )
        label_main(args)
        captured = capsys.readouterr()
        assert "Output tree format = 9" in captured.err
        tree = read_tree(tmp_outfile, "1", True, quiet=True)
        assert all(node.dist is None for node in tree.traverse())


def test_label_start_keeps_names_unique_and_lengths_intact(tmp_nwk, tmp_outfile):
    args = make_args(
        infile=tmp_nwk("((s1:1,B:1):1,C:2);"),
        outfile=tmp_outfile,
        target="intnode",
        prefix="s",
        force=True,
        start=1,
    )
    label_main(args)
    tree = read_tree(tmp_outfile, format="1", quoted_node_names=True, quiet=True)
    assert tree.name == "s2"
    assert tree["B"].up.name == "s3"
    assert tree["s1"].dist == 1

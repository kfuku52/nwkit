from argparse import Namespace

import pytest
from ete4 import Tree

from nwkit.cli import main
from nwkit.mark import (
    annotate_tree_attr,
    get_insert_nodes,
    label_insert_nodes,
    mark_main,
)
from nwkit.util import read_tree


def make_mark_args(**kwargs):
    defaults = {
        "infile": "-",
        "outfile": "-",
        "format": "auto",
        "outformat": "auto",
        "quoted_node_names": True,
        "pattern": ".*",
        "target": "clade",
        "target_only_clade": True,
        "insert_txt": "MARKED",
        "insert_sep": "",
        "insert_pos": "suffix",
    }
    defaults.update(kwargs)
    return Namespace(**defaults)


@pytest.mark.parametrize(
    "pattern, expected",
    [
        ("cat", "(cat_tag:1,catfish:1,bobcat:1,dog:1);"),
        (".*cat.*", "(cat_tag:1,catfish_tag:1,bobcat_tag:1,dog:1);"),
    ],
)
def test_mark_matches_whole_leaf_labels(pattern, expected, capsys):
    tree = "(cat:1,catfish:1,bobcat:1,dog:1);"
    main(["mark", "-i", tree, "-p", pattern, "-t", "leaf", "--insert-text", "_tag"])
    assert capsys.readouterr().out.strip() == expected


class TestGetInsertNodes:
    @pytest.mark.parametrize(
        "pattern,only_targets,all_targets",
        [
            ("NONE", [], []),
            ("A", ["A"], ["A"]),
            ("A|B", ["X", "A", "B"], ["X", "A", "B"]),
            ("A|C", ["A", "C"], ["R", "X", "Y", "A", "B", "C", "D"]),
            (
                ".*",
                ["R", "X", "Y", "A", "B", "C", "D"],
                ["R", "X", "Y", "A", "B", "C", "D"],
            ),
        ],
    )
    def test_clade_selection_preserves_membership_and_order(
        self, pattern, only_targets, all_targets
    ):
        tree = Tree("((A:1,B:2)X:3,(C:4,D:5)Y:6)R;", parser=1)
        args = make_mark_args(pattern=pattern, target="clade")
        annotate_tree_attr(tree, args)
        for target_only_clade, expected in [(True, only_targets), (False, all_targets)]:
            args.target_only_clade = target_only_clade
            assert [node.name for node in get_insert_nodes(tree, args)] == expected

    def test_unknown_target_raises(self):
        tree = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=1)
        args = make_mark_args(pattern="A", target="unknown")
        tree = annotate_tree_attr(tree, args)
        with pytest.raises(ValueError, match="Unknown target"):
            get_insert_nodes(tree, args)

    def test_all_mrca_single_target_is_leaf(self):
        tree = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=1)
        args = make_mark_args(pattern="A", target="mrca", target_only_clade=False)
        tree = annotate_tree_attr(tree, args)
        nodes = get_insert_nodes(tree, args)
        assert len(nodes) == 1
        assert nodes[0].is_leaf
        assert nodes[0].name == "A"

    def test_all_mrca_clade_single_target_does_not_include_siblings(self):
        tree = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=1)
        args = make_mark_args(pattern="A", target="clade", target_only_clade=False)
        tree = annotate_tree_attr(tree, args)
        nodes = get_insert_nodes(tree, args)
        node_names = sorted(node.name for node in nodes)
        assert node_names == ["A"]


class TestLabelInsertNodes:
    def test_prefix(self):
        tree = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=1)
        args = make_mark_args(
            pattern="A", target="leaf", insert_txt="Fg", insert_pos="prefix"
        )
        tree = annotate_tree_attr(tree, args)
        tree = label_insert_nodes(tree, args)
        a_leaf = [l for l in tree.leaves() if "A" in l.name][0]
        assert a_leaf.name.startswith("Fg")

    def test_separator(self):
        tree = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=1)
        args = make_mark_args(
            pattern="A",
            target="leaf",
            insert_txt="Fg",
            insert_sep="_",
            insert_pos="suffix",
        )
        tree = annotate_tree_attr(tree, args)
        tree = label_insert_nodes(tree, args)
        a_leaf = [l for l in tree.leaves() if "A" in l.name][0]
        assert a_leaf.name == "A_Fg"


class TestMarkMain:
    def test_wiki_codeml_clade_marking(self, tmp_nwk, tmp_outfile):
        """Wiki example: mark clade with #1 for PAML codeml two-ratio mode.

        nwkit mark --infile input.nwk --pattern "A.*|B.*" --insert-text "#1"
            --target clade --target-only-clade yes --outfile output.nwk

        Input:  (((A1:2.0,(B1:1.0,B2:1.0):1.0):1.0,(A2:1.0,C1:1.0):2.0):1.0,C2:4.0):0.25;
        Output: (((A1#1:2,(B1#1:1,B2#1:1)#1:1)#1:1,(A2#1:1,C1:1):2):1,C2:4):0.25;
        """
        path = tmp_nwk(
            "(((A1:2.0,(B1:1.0,B2:1.0):1.0):1.0,(A2:1.0,C1:1.0):2.0):1.0,C2:4.0):0.25;"
        )
        args = make_mark_args(
            infile=path,
            outfile=tmp_outfile,
            pattern="A.*|B.*",
            target="clade",
            target_only_clade=True,
            insert_txt="#1",
            insert_sep="",
            insert_pos="suffix",
        )
        mark_main(args)
        tree = read_tree(tmp_outfile, format="1", quoted_node_names=True, quiet=True)
        # A1, B1, B2 should be marked with #1 (they are in the target-only clade)
        for leaf in tree.leaves():
            if leaf.name.startswith(("A1", "B1", "B2")):
                assert "#1" in leaf.name
        # C1, C2 should NOT be marked
        c_leaves = [l for l in tree.leaves() if l.name.startswith("C")]
        for leaf in c_leaves:
            assert "#1" not in leaf.name
        assert {leaf.name: leaf.dist for leaf in tree.leaves()} == {
            "A1#1": 2.0,
            "A2#1": 1.0,
            "B1#1": 1.0,
            "B2#1": 1.0,
            "C1": 1.0,
            "C2": 4.0,
        }
        assert tree.common_ancestor(["B1#1", "B2#1"]).name == "#1"
        assert tree.common_ancestor(["A1#1", "B1#1"]).name == "#1"

    def test_mark_all_mrca_clade(self, tmp_nwk, tmp_outfile):
        """Test --target clade --target-only-clade no marks the entire clade
        containing all matched leaves (not just the sub-clade)."""
        path = tmp_nwk("(((A1:2,(B1:1,B2:1):1):1,(A2:1,C1:1):2):1,C2:4):0.25;")
        args = make_mark_args(
            infile=path,
            outfile=tmp_outfile,
            pattern="A.*",
            target="clade",
            target_only_clade=False,
            insert_txt="#1",
            insert_sep="",
            insert_pos="suffix",
        )
        mark_main(args)
        tree = read_tree(tmp_outfile, format="1", quoted_node_names=True, quiet=True)
        # A1 and A2 are not in a target-only clade, so the all_mrca_clade
        # should include all nodes between and up to their MRCA
        marked = [l for l in tree.leaves() if "#1" in l.name]
        assert len(marked) >= 2

    def test_issue9_no_match_no_indexerror(self, tmp_nwk, tmp_outfile):
        """Regression test for GitHub issue #9.

        nwkit mark used to crash with IndexError when the pattern matched
        no leaves in the tree. The fix guards target_leaves[0] access.
        """
        path = tmp_nwk("(((A1:2,(B1:1,B2:1):1):1,(A2:1,C1:1):2):1,C2:4):0.25;")
        args = make_mark_args(
            infile=path,
            outfile=tmp_outfile,
            pattern="NONEXISTENT_SPECIES",
            target="clade",
            target_only_clade=True,
            insert_txt="#1",
            insert_sep="",
            insert_pos="suffix",
        )
        # Should not raise IndexError
        mark_main(args)
        tree = read_tree(tmp_outfile, format="1", quoted_node_names=True, quiet=True)
        # No leaves should be marked
        for leaf in tree.leaves():
            assert "#1" not in leaf.name

    def test_wiki_target_mrca_only(self, tmp_nwk, tmp_outfile):
        """Wiki --target mrca: only the MRCA node of matched leaves is marked.

        Pattern B.*, target mrca, target_only_clade yes:
        Output: (((A1:2,(B1:1,B2:1)#1:1):1,(A2:1,C1:1):2):1,C2:4):0.25;

        Only the parent of B1/B2 gets #1; B1/B2 themselves are NOT marked.
        """
        path = tmp_nwk("(((A1:2,(B1:1,B2:1):1):1,(A2:1,C1:1):2):1,C2:4):0.25;")
        args = make_mark_args(
            infile=path,
            outfile=tmp_outfile,
            pattern="B.*",
            target="mrca",
            target_only_clade=True,
            insert_txt="#1",
            insert_sep="",
            insert_pos="suffix",
        )
        mark_main(args)
        tree = read_tree(tmp_outfile, format="1", quoted_node_names=True, quiet=True)
        # B1 and B2 leaves should NOT be marked
        for leaf in tree.leaves():
            if leaf.name.startswith("B"):
                assert "#1" not in leaf.name
        # The MRCA internal node should be marked
        marked_internal = [
            n for n in tree.traverse() if not n.is_leaf and n.name and "#1" in n.name
        ]
        assert len(marked_internal) >= 1

    def test_wiki_target_leaf_only(self, tmp_nwk, tmp_outfile):
        """Wiki --target leaf: only matched leaves are marked, not internal nodes.

        Pattern B.*, target leaf:
        Output: (((A1:2,(B1#1:1,B2#1:1):1):1,(A2:1,C1:1):2):1,C2:4):0.25;
        """
        path = tmp_nwk("(((A1:2,(B1:1,B2:1):1):1,(A2:1,C1:1):2):1,C2:4):0.25;")
        args = make_mark_args(
            infile=path,
            outfile=tmp_outfile,
            pattern="B.*",
            target="leaf",
            target_only_clade=True,
            insert_txt="#1",
            insert_sep="",
            insert_pos="suffix",
        )
        mark_main(args)
        tree = read_tree(tmp_outfile, format="1", quoted_node_names=True, quiet=True)
        # B1, B2 should be marked
        b_leaves = [l for l in tree.leaves() if l.name.startswith("B")]
        assert len(b_leaves) == 2
        for leaf in b_leaves:
            assert "#1" in leaf.name
        # Non-B leaves should NOT be marked
        other_leaves = [l for l in tree.leaves() if not l.name.startswith("B")]
        for leaf in other_leaves:
            assert "#1" not in leaf.name
        # Internal nodes should NOT be marked
        for node in tree.traverse():
            if not node.is_leaf:
                assert not node.name or "#1" not in node.name

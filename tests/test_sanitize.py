import pytest
from ete4 import Tree

from nwkit.cli import main
from nwkit.sanitize import sanitize_main
from nwkit.util import read_tree
from tests.helpers import make_args


def test_name_quote_help(capsys):
    with pytest.raises(SystemExit) as exc:
        main(["sanitize", "--help"])
    assert exc.value.code == 0
    help_text = " ".join(capsys.readouterr().out.split())
    assert "--name-quote none|single|double" in help_text
    assert "default=none" in help_text
    assert '"none" uses single quotes only when needed' in help_text
    assert "numeric internal names" in help_text
    assert '"single" and "double" quote every output name' in help_text
    assert "matching quotes are doubled" in help_text


@pytest.mark.parametrize(
    "style,quote,ordinary",
    [
        ("none", "'", "7:5)inner"),
        ("single", "'", "'7':5)'inner'"),
        ("double", '"', '"7":5)"inner"'),
    ],
)
def test_name_quote_round_trip(style, quote, ordinary, capsys):
    source = (
        """[&U](('O''Brien "A"':1[&&NHX:S=ok],'a,b:;()[]':2)'42':3,"""
        "(' two words ':4,7:5)inner:6)'1e-3':0;"
    )
    main(
        [
            "sanitize",
            "-i",
            source,
            "--name-quote",
            style,
            "--preserve-properties",
            "yes",
            "--rooting-token",
            "yes",
        ]
    )
    output = capsys.readouterr().out.strip()
    assert output.startswith("[&U]")
    assert ordinary in output
    if style == "double":
        assert '"O\'Brien ""A"""' in output
    else:
        assert """'O''Brien "A"'""" in output
    for name in ("a,b:;()[]", " two words ", "42", "1e-3"):
        assert f"{quote}{name}{quote}" in output

    tree = read_tree(output, "auto-strict", True, quiet=True)
    assert [(n.name, n.dist) for n in tree.traverse("preorder")] == [
        ("1e-3", 0),
        ("42", 3),
        ('O\'Brien "A"', 1),
        ("a,b:;()[]", 2),
        ("inner", 6),
        (" two words ", 4),
        ("7", 5),
    ]
    assert tree['O\'Brien "A"'].props["S"] == "ok"


@pytest.mark.parametrize(
    "style,empty", [("none", "''"), ("single", "''"), ("double", '""')]
)
def test_name_quote_distinguishes_empty_and_absent_names(style, empty, capsys):
    main(["sanitize", "-i", "(('':1,:2)'':3,B:4);", "--name-quote", style])
    output = capsys.readouterr().out.strip()
    assert output.startswith(f"(({empty}:1,:2){empty}:3,")
    tree = read_tree(output, "auto-strict", True, quiet=True)
    assert [n.name for n in tree.traverse("preorder")] == [None, "", "", None, "B"]


def test_default_quoting_protects_single_tip_from_nexus_detection(capsys):
    main(["sanitize", "-i", "('#NEXUS':1):2;"])
    output = capsys.readouterr().out.strip()
    assert output == "'#NEXUS':3;"
    tree = read_tree(output, "auto", True, quiet=True)
    assert tree.is_leaf and tree.name == "#NEXUS"


class TestSanitizeMain:
    def test_remove_singleton_root_wrapper(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("((A:1,B:1):1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            remove_singleton=True,
            resolve_polytomy=False,
            name_quote="none",
        )
        sanitize_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert set(tree.leaf_names()) == {"A", "B"}
        assert len(tree.get_children()) == 2
        for node in tree.traverse():
            if not node.is_leaf:
                assert len(node.get_children()) != 1

    def test_remove_singleton_one_tip_chain_outputs_a_direct_leaf(
        self, tmp_nwk, tmp_outfile
    ):
        path = tmp_nwk("((A:1):2):3;")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            remove_singleton=True,
            resolve_polytomy=False,
            name_quote="none",
        )

        sanitize_main(args)

        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert tree.is_leaf
        assert tree.name == "A"
        assert tree.dist == pytest.approx(6.0)

    def test_preserve_properties_propagates_boundary_through_singleton_chain(
        self, tmp_nwk, tmp_outfile
    ):
        path = tmp_nwk(
            "((((A:1,B:1)kept:1[&&NHX:D=N:H=N])"
            "middle:1[&&NHX:D=N:H=N])dup:1[&&NHX:D=Y:H=N],"
            "C:4)root[&&NHX:D=N:H=N];"
        )
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            remove_singleton=True,
            resolve_polytomy=False,
            name_quote="none",
            preserve_properties=True,
        )
        sanitize_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        ab = tree.common_ancestor(["A", "B"])
        assert ab.props["NWKIT_COLLAPSED_EVENT_BOUNDARY"] == "Y"

    def test_add_single_quote(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("((a:1,b:1):1,(c:1,d:1):1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            remove_singleton=False,
            resolve_polytomy=False,
            name_quote="single",
        )
        sanitize_main(args)
        with open(tmp_outfile) as f:
            content = f.read()
        assert "'''a'''" not in content
        assert "'a'" in content
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert set(tree.leaf_names()) == {"a", "b", "c", "d"}

    def test_add_double_quote(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("((a:1,b:1):1,(c:1,d:1):1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            remove_singleton=False,
            resolve_polytomy=False,
            name_quote="double",
        )
        sanitize_main(args)
        with open(tmp_outfile) as f:
            content = f.read()
        assert '"' in content
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert set(tree.leaf_names()) == {"a", "b", "c", "d"}

    def test_no_quote(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("((a:1,b:1):1,(c:1,d:1):1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            remove_singleton=False,
            resolve_polytomy=False,
            name_quote="none",
        )
        sanitize_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert set(tree.leaf_names()) == {"a", "b", "c", "d"}

    def test_wiki_exact_example(self, tmp_nwk, tmp_outfile):
        """Wiki example: nwkit sanitize --name-quote single

        Input:  ((((a:1,b:1):1):1,c:1):1,((d:1,e:1),f:1):1):0;
        Output: (('c':1,('a':1,'b':1):2):1,(('d':1,'e':1):1,'f':1):1):0;

        The singleton ((a:1,b:1):1):1 is collapsed and branch length summed (1+1=2).
        """
        path = tmp_nwk("((((a:1,b:1):1):1,c:1):1,((d:1,e:1),f:1):1):0;")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            remove_singleton=True,
            resolve_polytomy=False,
            name_quote="single",
        )
        sanitize_main(args)
        # Check raw output for single-quoted leaf names
        with open(tmp_outfile) as f:
            content = f.read()
        assert "'''a'''" not in content
        for name in ["a", "b", "c", "d", "e", "f"]:
            assert f"'{name}'" in content
        # Verify tree structure: no singleton nodes should remain
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        for node in tree.traverse():
            if not node.is_leaf:
                assert len(node.get_children()) >= 2
        assert set(tree.leaf_names()) == {"a", "b", "c", "d", "e", "f"}
        assert tree.common_ancestor(["a", "b"]).dist == pytest.approx(2.0)

    def test_resolve_polytomy_no_change_on_dichotomy(self, tmp_nwk, tmp_outfile):
        """A fully dichotomous tree should not be changed."""
        path = tmp_nwk("((A:1,B:1):1,(C:1,D:1):1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            remove_singleton=False,
            resolve_polytomy=True,
            name_quote="none",
        )
        sanitize_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert set(tree.leaf_names()) == {"A", "B", "C", "D"}
        assert len(list(tree.traverse())) == 7  # 4 leaves + 2 internal + root

    def test_resolve_polytomy_disabled(self, tmp_nwk, tmp_outfile):
        """When resolve_polytomy=False, polytomies should be preserved."""
        path = tmp_nwk("(A:1,B:1,C:1,D:1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            remove_singleton=False,
            resolve_polytomy=False,
            name_quote="none",
        )
        sanitize_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert len(tree.get_children()) == 4

    def test_resolve_polytomy_with_singleton_removal(self, tmp_nwk, tmp_outfile):
        """Singleton removal + polytomy resolution should both work together."""
        path = tmp_nwk("(((A:1,B:1):1):1,C:1,D:1,E:1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            remove_singleton=True,
            resolve_polytomy=True,
            name_quote="none",
        )
        sanitize_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        for node in tree.traverse():
            if not node.is_leaf:
                assert len(node.get_children()) == 2
        assert set(tree.leaf_names()) == {"A", "B", "C", "D", "E"}
        assert tree.common_ancestor(["A", "B"]).dist == pytest.approx(2.0)
        assert all(leaf.dist == 1.0 for leaf in tree.leaves())
        added = [
            node
            for node in tree.traverse()
            if not node.is_leaf
            and not node.is_root
            and set(node.leaf_names()) != {"A", "B"}
        ]
        assert all(node.dist == 0.0 for node in added)

    def test_resolve_polytomy_nested(self, tmp_nwk, tmp_outfile):
        """Multiple nested polytomies should all be resolved."""
        path = tmp_nwk("((A:1,B:1,C:1):1,(D:1,E:1,F:1):1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            remove_singleton=False,
            resolve_polytomy=True,
            name_quote="none",
        )
        sanitize_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        for node in tree.traverse():
            if not node.is_leaf:
                assert len(node.get_children()) == 2
        assert set(tree.leaf_names()) == {"A", "B", "C", "D", "E", "F"}

    def test_pairwise_distances_after_singleton_removal(self, tmp_nwk, tmp_outfile):
        """Singleton removal must preserve all pairwise distances."""
        nwk = "(((A:1,B:2):3):4,C:10);"
        original = Tree(nwk, parser=1)
        path = tmp_nwk(nwk)
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            remove_singleton=True,
            resolve_polytomy=False,
            name_quote="none",
        )
        sanitize_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        for l1 in tree.leaves():
            for l2 in tree.leaves():
                if l1.name != l2.name:
                    orig_d = original.get_distance(l1.name, l2.name)
                    new_d = tree.get_distance(l1, l2)
                    assert abs(orig_d - new_d) < 1e-6, (
                        f"{l1.name}-{l2.name}: {orig_d} vs {new_d}"
                    )

    def test_invalid_name_quote_raises_clear_error(self, tmp_nwk):
        path = tmp_nwk("((a:1,b:1):1,(c:1,d:1):1);")
        args = make_args(
            infile=path,
            outfile="-",
            remove_singleton=False,
            resolve_polytomy=False,
            name_quote="unsupported",
        )
        with pytest.raises(ValueError, match="name-quote"):
            sanitize_main(args)

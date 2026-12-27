import io
import sys

import pytest

from nwkit.cli import main
from nwkit.rescale import rescale_main
from nwkit.rooting_state import get_rooting_info
from nwkit.util import compute_node_ages, read_tree
from tests.helpers import make_args


class TestRescaleMain:
    @pytest.mark.parametrize(
        "target, expected",
        [
            ("root", "((A:1,B:2)X:3,C:4)R:10;"),
            ("intnode", "((A:1,B:2)X:6,C:4)R:10;"),
        ],
    )
    def test_target_scales_root_stem(self, target, expected, capsys):
        source = "((A:1,B:2)X:3,C:4)R:5;"
        main(["rescale", "-i", source, "--target", target, "--factor", "2"])
        assert capsys.readouterr().out.strip() == expected

    @pytest.mark.parametrize(
        "target, expected",
        [("all", "A:10;"), ("root", "A:10;"), ("leaf", "A:10;"), ("intnode", "A:5;")],
    )
    def test_single_node_is_both_root_and_leaf(self, target, expected, capsys):
        main(["rescale", "-i", "A:5;", "--target", target, "--factor", "2"])
        assert capsys.readouterr().out.strip() == expected

    def test_factor_one_preserves_ultrametric_tree(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk(
            "((A:0.12345678901234566,B:0.12345678901234566):2.8765432109876543,C:3);"
        )
        original = read_tree(path, "auto", True, quiet=True)
        assert compute_node_ages(original)[original] == 3.0

        main(["rescale", "-i", path, "-o", tmp_outfile, "--factor", "1"])

        tree = read_tree(tmp_outfile, "auto", True, quiet=True)
        assert compute_node_ages(tree)[tree] == 3.0
        assert [node.dist for node in tree.traverse()] == [
            node.dist for node in original.traverse()
        ]

    def test_leaf_scaling_round_trips_stdin(self, monkeypatch, capsys):
        source = (
            "[&U]((A:1.2345678901234567,B)'123':3.456789012345678,"
            "C:0.1)R:0.9876543210987654;"
        )
        monkeypatch.setattr(sys, "stdin", io.StringIO(source))

        main(["rescale", "--target", "leaf", "--factor", "0.1"])

        tree = read_tree(capsys.readouterr().out, "auto", True, quiet=True)
        assert get_rooting_info(tree).rooted is False
        assert {node.name: node.dist for node in tree.traverse()} == {
            "A": 1.2345678901234567 * 0.1,
            "B": None,
            "C": 0.1 * 0.1,
            "123": 3.456789012345678,
            "R": 0.9876543210987654,
        }

    def test_largest_finite_product_round_trips(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk(f"(A:{sys.float_info.max / 2},B:1);")
        args = make_args(infile=path, outfile=tmp_outfile, target="all", factor=2.0)
        rescale_main(args)
        tree = read_tree(tmp_outfile, "auto", True, quiet=True)
        assert tree["A"].dist == sys.float_info.max

    @pytest.mark.parametrize(
        "outformat, expected",
        [
            ("0", "((A:0.123456789,B:1)0.987654:2.87654321,C:3):4;"),
            ("4", "((A:0.123456789,B:1),C:3);"),
            ("6", "((A,B):2.87654321,C):4;"),
            ("9", "((A,B),C);"),
        ],
    )
    def test_explicit_format_distance_fields(self, outformat, expected, capsys):
        source = "((A:0.123456789,B:1)0.987654321:2.87654321,C:3):4;"
        main(["rescale", "-i", source, "-f", "0", "-of", outformat, "--factor", "1"])
        assert capsys.readouterr().out.strip() == expected

    def test_rescale_factor_zero(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("((A:1,B:2):3,(C:4,D:5):6);")
        args = make_args(infile=path, outfile=tmp_outfile, target="all", factor=0.0)
        rescale_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        for node in tree.traverse():
            if node.dist is not None:
                assert abs(node.dist) < 1e-6

    def test_wiki_all_factor_half(self, tmp_nwk, tmp_outfile):
        """Wiki example: rescale all branches by factor 0.5.

        Input:  ((A:2,B:4):6,(C:8,D:10):12);
        Output: ((A:1,B:2):3,(C:4,D:5):6);
        """
        path = tmp_nwk("((A:2,B:4):6,(C:8,D:10):12);")
        args = make_args(infile=path, outfile=tmp_outfile, target="all", factor=0.5)
        rescale_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        leaves = {l.name: l.dist for l in tree.leaves()}
        assert abs(leaves["A"] - 1.0) < 1e-6
        assert abs(leaves["B"] - 2.0) < 1e-6
        assert abs(leaves["C"] - 4.0) < 1e-6
        assert abs(leaves["D"] - 5.0) < 1e-6
        for node in tree.traverse():
            if not node.is_leaf and not node.is_root:
                assert abs(node.dist - 3.0) < 1e-6 or abs(node.dist - 6.0) < 1e-6

    def test_wiki_leaf_only_factor_tenth(self, tmp_nwk, tmp_outfile):
        """Wiki example: rescale only leaf branches by factor 0.1.

        Input:  ((A:2,B:4):6,(C:8,D:10):12);
        Output: ((A:0.2,B:0.4):6,(C:0.8,D:1):12);
        """
        path = tmp_nwk("((A:2,B:4):6,(C:8,D:10):12);")
        args = make_args(infile=path, outfile=tmp_outfile, target="leaf", factor=0.1)
        rescale_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        leaves = {l.name: l.dist for l in tree.leaves()}
        assert abs(leaves["A"] - 0.2) < 1e-6
        assert abs(leaves["B"] - 0.4) < 1e-6
        assert abs(leaves["C"] - 0.8) < 1e-6
        assert abs(leaves["D"] - 1.0) < 1e-6
        for node in tree.traverse():
            if not node.is_leaf and not node.is_root:
                assert abs(node.dist - 6.0) < 1e-6 or abs(node.dist - 12.0) < 1e-6

    def test_intnode_exact_values(self, tmp_nwk, tmp_outfile):
        """Rescale only internal branches: leaves unchanged, internals scaled."""
        path = tmp_nwk("((A:1,B:2):3,(C:4,D:5):6);")
        args = make_args(infile=path, outfile=tmp_outfile, target="intnode", factor=0.5)
        rescale_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        leaves = {l.name: l.dist for l in tree.leaves()}
        assert abs(leaves["A"] - 1.0) < 1e-6
        assert abs(leaves["B"] - 2.0) < 1e-6
        assert abs(leaves["C"] - 4.0) < 1e-6
        assert abs(leaves["D"] - 5.0) < 1e-6
        for node in tree.traverse():
            if not node.is_leaf and not node.is_root:
                assert abs(node.dist - 1.5) < 1e-6 or abs(node.dist - 3.0) < 1e-6

    @pytest.mark.parametrize("factor", [float("nan"), float("inf"), float("-inf")])
    def test_non_finite_factor_raises(self, tmp_nwk, factor):
        path = tmp_nwk("((A:1,B:2):3,(C:4,D:5):6);")
        args = make_args(infile=path, outfile="-", target="all", factor=factor)
        with pytest.raises(ValueError, match="finite"):
            rescale_main(args)

    def test_rescale_rejects_non_finite_result(self, tmp_nwk, tmp_path):
        path = tmp_nwk("(A:2,B:1);")
        outfile = tmp_path / "output.nwk"
        args = make_args(
            infile=path,
            outfile=str(outfile),
            target="all",
            factor=1e308,
        )

        with pytest.raises(ValueError, match="non-finite branch length"):
            rescale_main(args)

        assert not outfile.exists()

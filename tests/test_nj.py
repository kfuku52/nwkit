import io

import numpy as np
import pytest
from ete4 import Tree

from nwkit.nj import _read_matrix, neighbor_joining
from nwkit.rooting_state import get_rooting_info


@pytest.mark.parametrize("method", ["nj", "bionj"])
def test_additive_matrix_and_input_preservation(method):
    ref = Tree("((A:2,B:3):3,C:4,(D:2,E:1):2);", parser=1)
    names = list("ABCDE")
    d = np.array(
        [[ref.get_distance(i, j) if i != j else 0 for j in names] for i in names]
    )
    saved = d.copy()
    tree = neighbor_joining(d, names, method=method)
    np.testing.assert_array_equal(d, saved)
    assert get_rooting_info(tree).rooted is False
    for a in names:
        for b in names:
            if a != b:
                assert tree.get_distance(a, b) == pytest.approx(ref.get_distance(a, b))


def test_bionj_ape_nonadditive_reference():
    # ape 5.8.1 bionj, R set.seed(7352); dist(matrix(runif(45), nrow=5)).
    d = np.array(
        [
            [
                0,
                0.983778638302499,
                1.21963848291725,
                1.57589733260878,
                1.35221279084884,
            ],
            [0, 0, 1.31071287115152, 1.07187099582833, 0.913098095881001],
            [0, 0, 0, 1.14978074865599, 1.55902355717339],
            [0, 0, 0, 0, 1.17385007785672],
            [0] * 5,
        ]
    )
    names = list("ABCDE")
    expected = Tree(
        "(E:0.58276413,((D:0.53026438,C:0.61951637):0.18375075,A:0.65641820):0.05502845,B:0.33033396);",
        parser=1,
    )
    tree = neighbor_joining(d + d.T, names)
    assert tree.robinson_foulds(expected, unrooted_trees=True)[0] == 0
    for i, a in enumerate(names):
        for b in names[:i]:
            assert tree.get_distance(a, b) == pytest.approx(
                expected.get_distance(a, b), abs=3e-7
            )
    nj = neighbor_joining(d + d.T, names, method="nj")
    assert abs(nj.get_distance("A", "E") - tree.get_distance("A", "E")) > 0.001


def test_negative_branches_and_duplicate_distances():
    d = [[0, 1, 1], [1, 0, 4], [1, 4, 0]]
    assert (neighbor_joining(d, "ABC")["A"]).dist == -1
    assert (neighbor_joining(d, "ABC", negative_lengths="clip")["A"]).dist == 0
    names = ["NA", "001", "a b", "c:d", "D"]
    assert sorted(
        leaf.name for leaf in neighbor_joining(np.zeros((5, 5)), names).leaves()
    ) == sorted(names)
    assert neighbor_joining([[0, 8], [8, 0]], "AB").get_distance("A", "B") == 8


@pytest.mark.parametrize(
    "matrix,names",
    [
        ([[0, 1], [2, 0]], "AB"),
        ([[0, 1], [1, 0]], "AA"),
        ([[1, 0], [0, 1]], "AB"),
        ([[0, -1], [-1, 0]], "AB"),
        ([[0, np.inf], [np.inf, 0]], "AB"),
        ([[0]], "A"),
    ],
)
def test_invalid_matrices(matrix, names):
    with pytest.raises(ValueError):
        neighbor_joining(matrix, names)


def test_distance_table_checks_order():
    with pytest.raises(ValueError, match="order"):
        _read_matrix(io.StringIO("name\tA\tB\nB\t0\t3\nA\t3\t0\n"))

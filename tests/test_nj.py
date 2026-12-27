import csv
import io
import sys

import numpy as np
import pytest
from ete4 import Tree

from nwkit.cli import main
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
    with pytest.raises(ValueError, match="order.*line 2.*expected 'A', got 'B'"):
        _read_matrix(io.StringIO("name\tA\tB\nB\t0\t3\nA\t3\t0\n"))


@pytest.mark.parametrize(
    "text,line",
    [
        ('"name"x\tA\tB\nA\t0\t2\nB\t2\t0\n', 1),
        ('name\tA\tB\nA\t0\t"2"0\nB\t20\t0\n', 2),
        ('name\tA\tB\nA\t0\t2\nB\t2\t"0', 3),
    ],
)
def test_distance_table_rejects_malformed_quoting(text, line):
    with pytest.raises(ValueError, match=f"Malformed distance TSV.*line {line}") as err:
        _read_matrix(io.StringIO(text))
    assert isinstance(err.value.__cause__, csv.Error)


@pytest.mark.parametrize(
    "row,diagnostic",
    [
        ("A\t0", "expected 3 fields, got 2"),
        ("A\t0\t3\t", "expected 3 fields, got 4"),
        ("A\t0\toops", "column 3.*'A'.*'B'.*'oops'"),
    ],
)
def test_distance_table_reports_bad_row_at_physical_line(row, diagnostic):
    def lines():
        yield '"taxon\n'
        yield 'name"\tA\tB\n'
        yield row + "\n"
        pytest.fail("Read past the invalid row")

    with pytest.raises(ValueError, match=diagnostic) as err:
        _read_matrix(lines())
    assert "line 3" in str(err.value)


@pytest.mark.parametrize(
    "tail,diagnostic",
    [
        ("", "Incomplete distance TSV after line 2.*expected 2 rows, got 1"),
        ("B\t3\t0\nC\t1\t1\n", "Extra distance TSV row on line 4"),
    ],
)
def test_distance_table_checks_row_count(tail, diagnostic):
    with pytest.raises(ValueError, match=diagnostic):
        _read_matrix(io.StringIO("name\tA\tB\nA\t0\t3\n" + tail))


def test_distance_table_preserves_quoted_labels_and_numbers():
    text = '\t" A""B "\t"x\ty"\n" A""B "\t0\t"2e1"\n"x\ty"\t20\t0\n'
    data, names = _read_matrix(io.StringIO(text))
    assert names == [' A"B ', "x\ty"]
    np.testing.assert_array_equal(data, [[0, 20], [20, 0]])


@pytest.mark.parametrize("stdin", [False, True])
def test_nj_cli_bom_before_quoted_corner(tmp_path, monkeypatch, capsys, stdin):
    text = '\ufeff"taxon\tname"\t"NA"\t"001"\r\nNA\t0\t"6"\r\n001\t6\t0\r\n'
    if stdin:
        monkeypatch.setattr(sys, "stdin", io.StringIO(text))
        main(["nj", "-i", "-"])
    else:
        path = tmp_path / "distances.tsv"
        path.write_text(text, encoding="utf-8", newline="")
        main(["nj", "-i", str(path)])
    tree = Tree(capsys.readouterr().out.strip(), parser=1)
    assert [leaf.name for leaf in tree.leaves()] == ["NA", "001"]
    assert tree.get_distance("NA", "001") == 6


@pytest.mark.parametrize("options, fmt", [([], 1), (["-of", "9"], 9)])
def test_nj_cli_two_taxon_lengths(monkeypatch, capsys, options, fmt):
    distance = 2.4691357802469134
    text = f"taxon\tA\tB\nA\t0\t{distance}\nB\t{distance}\t0\n"
    monkeypatch.setattr(sys, "stdin", io.StringIO(text))
    main(["nj", *options])

    captured = capsys.readouterr()
    assert f"Output tree format = {fmt}" in captured.err
    tree = Tree(captured.out.strip(), parser=fmt)
    assert get_rooting_info(tree).rooted is False
    expected = distance / 2 if fmt == 1 else None
    assert {leaf.name: leaf.dist for leaf in tree.leaves()} == {
        "A": expected,
        "B": expected,
    }


@pytest.mark.parametrize("method", ["nj", "bionj"])
def test_nj_cli_file_matches_api_branches(tmp_path, method):
    names = ["A", "B", "C", "D", "E"]
    matrix = [
        [0, 2.123456789012345, 5, 7, 8],
        [2.123456789012345, 0, 6, 8, 8],
        [5, 6, 0, 4, 5],
        [7, 8, 4, 0, 1.9876543210987654],
        [8, 8, 5, 1.9876543210987654, 0],
    ]
    infile = tmp_path / "distances.tsv"
    with infile.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["taxon", *names])
        for name, row in zip(names, matrix, strict=True):
            writer.writerow([name, *row])
    outfile = tmp_path / "tree.nwk"
    main(["nj", "-i", str(infile), "-o", str(outfile), "--method", method])

    def branches(tree):
        return {frozenset(n.leaf_names()): n.dist for n in tree.traverse()}

    tree = Tree(outfile.read_text(encoding="utf-8"), parser=1)
    assert get_rooting_info(tree).rooted is False
    assert branches(tree) == branches(neighbor_joining(matrix, names, method=method))


def test_nj_cli_parse_failure_preserves_output(tmp_path, monkeypatch, capsys):
    infile = tmp_path / "bad.tsv"
    infile.write_text('name\tA\tB\nA\t0\t2\nB\t2\t"0', encoding="utf-8")
    outfile = tmp_path / "tree.nwk"
    outfile.write_bytes(b"previous tree\n")
    monkeypatch.setattr(
        sys, "argv", ["nwkit", "nj", "-i", str(infile), "-o", str(outfile)]
    )
    assert main() == 2
    captured = capsys.readouterr()
    assert "line 3" in captured.err
    assert "Traceback" not in captured.err
    assert captured.out == ""
    assert outfile.read_bytes() == b"previous tree\n"

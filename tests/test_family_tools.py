import gzip

import numpy as np
import pytest
from ete4 import Tree

from nwkit.cli import main
from nwkit.nj import neighbor_joining
from nwkit.radte_sequence_fit import default_sequence_model
from nwkit.tree_features import nearest_tips, patristic_distances
from nwkit.util import read_tree


def run(tmp, cmd, source, *options):
    out = tmp / (cmd + ".tree")
    main([cmd, "-i", str(source), "-o", str(out), *options])
    return out.read_text().strip()


def test_selected_subtree_is_first_smallest(tmp_path, capsys):
    trees = tmp_path / "candidates"
    trees.write_text("((a:1,c:1):1,b:1);\n((a:2,b:1):1,c:1);\n((a:3,b:1):1,c:1);\n")
    chosen = run(tmp_path, "subtree", trees, "--leaves", "a,b", "--smallest", "yes")
    assert "smallest: 2, largest: 3, selected: 2" in capsys.readouterr().err
    assert chosen == run(
        tmp_path, "subtree", trees.read_text().splitlines()[1], "--leaves", "a,b"
    )


def test_gzip_intersection_and_model_detection(tmp_path):
    path = tmp_path / "src.fa.gz"
    dest = tmp_path / "kept.fa.gz"
    with gzip.open(path, "wt") as stream:
        stream.write(">a info\nACGT\n>b\nCTTT\n>x\nMELK\n")
    assert default_sequence_model(path) == "lg"
    out = run(
        tmp_path,
        "intersection",
        "((a:1,b:1)99:1,c:1);",
        "--seqin",
        str(path),
        "--seqout",
        str(dest),
        "--drop-internal-support",
        "yes",
    )
    assert "99" not in out
    assert default_sequence_model(dest) == "gtr"
    with gzip.open(dest, "rt") as stream:
        assert stream.read() == ">a info\nACGT\n>b\nCTTT\n"


def test_prune_exact_ids_even_when_nothing_removed(tmp_path):
    ids = tmp_path / "ids"
    ids.write_text("a.b\nc\nc\n")
    params = [
        "--keep-file",
        str(ids),
        "--clean-root",
        "yes",
        "--preserve-properties",
        "yes",
    ]
    for source in ["(((a.b:1):2,c:1):1,axb:2):5;", "((a.b:1):2,c:1):5;"]:
        out = run(tmp_path, "prune", source, *params)
        tree = read_tree(out, "auto", True)
        assert set(tree.leaf_names()) == {"a.b", "c"}
        assert all(len(node.children) != 1 for node in tree.traverse())
        assert tree.dist in (None, 0.0)
    ids.write_text("")
    with pytest.raises(ValueError, match="at least one"):
        run(tmp_path, "prune", source, *params)


def test_root_label_and_mark_match_composed_commands(tmp_path):
    src = "((a:1,b:2)90:1,c:1,d:2);"
    rooted = run(tmp_path, "root", src, "--method", "midpoint")
    expected = run(tmp_path, "label", rooted, "--target", "intnode", "--force", "yes")
    assert (
        run(tmp_path, "root", src, "--method", "midpoint", "--label-internal", "yes")
        == expected
    )
    cleared = run(
        tmp_path,
        "drop",
        expected,
        "--target",
        "intnode",
        "--name",
        "yes",
        "--support",
        "yes",
    )
    opts = [
        "--target",
        "clade",
        "--pattern",
        "a|b",
        "--insert-text",
        "{Foreground}",
        "--outformat",
        "1",
    ]
    marked = run(tmp_path, "mark", cleared, *opts)
    cleaned = run(
        tmp_path,
        "sanitize",
        marked,
        "--remove-singleton",
        "yes",
        "--resolve-polytomy",
        "no",
    )
    assert (
        run(
            tmp_path,
            "mark",
            expected,
            *opts,
            "--clear-internal",
            "yes",
            "--remove-singleton",
            "yes",
        )
        == cleaned
    )
    assert run(
        tmp_path,
        "sanitize",
        expected,
        "--clear-internal",
        "yes",
        "--resolve-polytomy",
        "no",
    ) == run(tmp_path, "sanitize", cleared, "--resolve-polytomy", "no")


@pytest.mark.parametrize("k", [0, 1, 2, 9])
def test_nearest_tips_ties_and_disposable_matrix(k):
    tree = Tree("((b:1,c:1,a:1):1,(d:2,e:1):1);", parser=1)
    ranks = {"a": 1, "b": 4, "c": 4, "d": 8, "e": 1}
    distances = patristic_distances(tree)
    assert nearest_tips(tree, k, priority=ranks) == {
        name: sorted(
            (t for t in ranks if t != name),
            key=lambda t: (distances[name][t], -ranks[t], t),
        )[:k]
        for name in ranks
    }
    matrix = np.array([[distances[i][j] for j in ranks] for i in ranks])
    original = neighbor_joining(matrix, list(ranks))
    assert (
        neighbor_joining(matrix, list(ranks), overwrite=True).write()
        == original.write()
    )
    with pytest.raises(ValueError, match="writable"):
        neighbor_joining(matrix.T, list(ranks), overwrite=True)

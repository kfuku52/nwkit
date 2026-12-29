import pytest

from nwkit.cli import main
from nwkit.rooting_state import get_rooting_info
from nwkit.subtree import subtree_main
from nwkit.util import read_tree
from tests.helpers import make_args


class TestSubtreeMain:
    def test_cli_preserves_named_clade_and_stem(self, capsys):
        source = (
            "[&U](((a:0.12345678901234566,b:0.23456789012345678)'123':0.3456789012345679,"
            "c:0.4567890123456789)Y:0.9876543210987654,d:5)R;"
        )
        main(["subtree", "-i", source, "--leaves", "a,c"])

        tree = read_tree(capsys.readouterr().out, "1", True, quiet=True)
        assert get_rooting_info(tree).rooted is False
        assert tree.name == "Y"
        assert tree.dist == 0.9876543210987654
        ab = tree.common_ancestor(["a", "b"])
        assert ab.name == "123"
        assert ab.dist == 0.3456789012345679
        assert {leaf.name: leaf.dist for leaf in tree.leaves()} == {
            "a": 0.12345678901234566,
            "b": 0.23456789012345678,
            "c": 0.4567890123456789,
        }

    def test_cli_smallest_preserves_first_winner_lengths(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk(
            "((a:1,c:2):3,b:4);\n"
            "((a:1.2345678901234567,b:2.345678901234567)0.987654321:3.456789012345678,c:5);\n"
            "((a:6,b:7)1:8,c:9);"
        )
        main(
            [
                "subtree",
                "-i",
                path,
                "-f",
                "0",
                "--leaves",
                "a,b",
                "--smallest",
                "yes",
                "-o",
                tmp_outfile,
            ]
        )

        tree = read_tree(tmp_outfile, "0", True, quiet=True)
        assert tree.support == 0.987654
        assert tree.dist == 3.456789012345678
        assert {leaf.name: leaf.dist for leaf in tree.leaves()} == {
            "a": 1.2345678901234567,
            "b": 2.345678901234567,
        }

    def test_cli_explicit_internal_lengths_only(self, capsys):
        source = "((a:1,b:2)X:3.456789012345678,c:4)R;"
        main(["subtree", "-i", source, "--leaves", "a,b", "-of", "6"])
        tree = read_tree(capsys.readouterr().out, "6", True, quiet=True)
        assert tree.dist == 3.456789012345678
        assert tree.name is None
        assert {leaf.name: leaf.dist for leaf in tree.leaves()} == {
            "a": None,
            "b": None,
        }

    def test_extract_subtree_left_right_with_whitespace(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("(((a:1,b:1):1,c:1):1,((d:1,e:1),f:1):1):0;")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            left_leaf=" a ",
            right_leaf=" c ",
            leaves=None,
            orthogroup=False,
        )
        subtree_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        leaf_names = set(tree.leaf_names())
        assert leaf_names == {"a", "b", "c"}

    def test_extract_subtree_with_leaves_whitespace_and_trailing_comma(
        self, tmp_nwk, tmp_outfile
    ):
        path = tmp_nwk("(((a:1,b:1):1,c:1):1,((d:1,e:1),f:1):1):0;")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            left_leaf=None,
            right_leaf=None,
            leaves=" a, b, c, ",
            orthogroup=False,
        )
        subtree_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert set(tree.leaf_names()) == {"a", "b", "c"}

    def test_single_leaf(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("(((a:1,b:1):1,c:1):1,((d:1,e:1),f:1):1):0;")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            left_leaf=None,
            right_leaf=None,
            leaves="a",
            orthogroup=False,
        )
        subtree_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert set(tree.leaf_names()) == {"a"}

    def test_leaf_not_found_raises(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("((a:1,b:1):1,c:1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            left_leaf=None,
            right_leaf=None,
            leaves="z",
            orthogroup=False,
        )
        with pytest.raises(
            ValueError, match="^Specified leaf not found in the tree: z$"
        ):
            subtree_main(args)

    @pytest.mark.parametrize(
        "candidate, detail",
        [
            ("(a:2,c:1)", "Specified leaf not found in the tree: b"),
            ("(a:bad,b:1)", "Failed to parse the input tree."),
            ("(a:2,a:1)", "Duplicated leaf labels"),
            ("(a:2,'   ':1)", "Empty leaf labels"),
        ],
    )
    def test_smallest_identifies_failed_candidate(self, tmp_path, candidate, detail):
        output = tmp_path / "out.nwk"
        output.write_text("previous")
        args = make_args(
            infile=f"(a:2,b:3);{candidate};(a,b);",
            outfile=str(output),
            smallest=True,
            leaves="a,b",
            orthogroup=False,
        )
        with pytest.raises(ValueError) as error:
            subtree_main(args)
        cause = error.value.__cause__
        assert detail in str(cause)
        assert str(error.value) == f"Candidate tree 2 of 3: {cause}"
        assert output.read_text() == "previous"

    def test_smallest_preserves_species_map_io_error(self, tmp_path):
        args = make_args(
            infile="(a,b);(b,a);",
            smallest=True,
            leaves="a,b",
            orthogroup=True,
            species_map_tsv=str(tmp_path / "missing.tsv"),
        )
        with pytest.raises(FileNotFoundError):
            subtree_main(args)

    def test_no_seed_leaves_specified_raises(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("((a:1,b:1):1,c:1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            left_leaf=None,
            right_leaf=None,
            leaves=None,
            orthogroup=False,
        )
        with pytest.raises(ValueError, match="Specify either"):
            subtree_main(args)

    def test_duplicate_leaf_names_raise(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("((a:1,a:1):1,c:1);")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            left_leaf=None,
            right_leaf=None,
            leaves="a",
            orthogroup=False,
        )
        with pytest.raises(ValueError, match="Duplicated leaf labels"):
            subtree_main(args)

    def test_whitespace_only_leaf_name_raises(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("('   ':1,a:1);", "whitespace_tip.nwk")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            left_leaf=None,
            right_leaf=None,
            leaves="a",
            orthogroup=False,
        )

        with pytest.raises(ValueError, match="Empty leaf labels"):
            subtree_main(args)

    def test_orthogroup_mode(self, tmp_nwk, tmp_outfile):
        nwk = "((Homo_sapiens_G1:1,(Homo_sapiens_G2:1,Mus_musculus_G1:1):1):1,(Danio_rerio_G1:1,Xenopus_laevis_G1:1):1);"
        path = tmp_nwk(nwk)
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            left_leaf=None,
            right_leaf=None,
            leaves="Homo_sapiens_G1",
            orthogroup=True,
            dup_conf_score_threshold=0,
        )
        subtree_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert len(list(tree.leaf_names())) >= 1

    def test_subtree_all_branch_lengths_preserved(self, tmp_nwk, tmp_outfile):
        """Subtree extraction must preserve all internal branch lengths."""
        path = tmp_nwk("(((a:2,b:3):4,c:5):6,((d:1,e:1):1,f:1):1):0;")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            left_leaf="a",
            right_leaf="c",
            leaves=None,
            orthogroup=False,
        )
        subtree_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert set(tree.leaf_names()) == {"a", "b", "c"}
        leaves = {l.name: l.dist for l in tree.leaves()}
        assert abs(leaves["a"] - 2.0) < 1e-6
        assert abs(leaves["b"] - 3.0) < 1e-6
        assert abs(leaves["c"] - 5.0) < 1e-6
        # Internal branch (a,b) parent should have dist 4
        ab_parent = tree.common_ancestor(["a", "b"])
        assert abs(ab_parent.dist - 4.0) < 1e-6
        assert tree.dist == pytest.approx(6.0)

    def test_leaves_mode_exact_distances(self, tmp_nwk, tmp_outfile):
        """Wiki --leaves mode: verify pairwise distances in extracted subtree."""
        path = tmp_nwk("(((a:2,b:3):4,c:5):6,(d:1,e:1):1):0;")
        args = make_args(
            infile=path,
            outfile=tmp_outfile,
            left_leaf=None,
            right_leaf=None,
            leaves="a,b",
            orthogroup=False,
        )
        subtree_main(args)
        tree = read_tree(tmp_outfile, format="auto", quoted_node_names=True, quiet=True)
        assert set(tree.leaf_names()) == {"a", "b"}
        # a-b pairwise distance should be 2+3 = 5
        ab_dist = tree.get_distance("a", "b")
        assert abs(ab_dist - 5.0) < 1e-6


@pytest.mark.parametrize("orthogroup", [False, True])
def test_subtree_bundle_matches_separate_intersections(tmp_path, orthogroup):
    import gzip

    trees = tmp_path / "roots.nwk"
    trees.write_text("((a:1,d:2)80:3,(b:2,c:1)91:1);\n(((a:1,b:2)87:1,c:1)92:2,d:4);\n")
    other = tmp_path / "other.nwk.gz"
    other.write_bytes(gzip.compress(b"[&U]((b:1,a:1)95:0.333333333333,d:1,x:1);"))
    fasta = tmp_path / "seq.fa.gz"
    fasta.write_bytes(
        gzip.compress(b">b description\nTT\n>a\nCC\n")
        + gzip.compress(b">c\nGG\n>d\nAA\n")
    )
    old = [
        tmp_path / name
        for name in ("sel.nwk", "root.nwk", "seed.fa", "other.nwk", "final.fa")
    ]
    cmd = ["subtree", "-i", str(trees), "--smallest", "yes", "--leaves", "a,b"]
    if orthogroup:
        # The first intersection retains a tip absent from the companion tree.
        # A duplicate species outside the clade limits its extension.
        trees.write_text(
            "[&R]((((A_a_x:1.1234567891,B_b_x:2)85:1,C_c_x:1)95:2,"
            "A_a_y:2)70:1,D_d_x:3);\n"
        )
        other.write_bytes(
            gzip.compress(b"[&U]((A_a_x:4,B_b_x:3)98:1,A_a_y:2,D_d_x:2);")
        )
        fasta.write_bytes(
            gzip.compress(b">B_b_x note\nGG\n>C_c_x\nAC\n>A_a_x\nTT\n>A_a_y\nTA\n")
        )
        cmd[-1] = "A_a_x,B_b_x"
        cmd += ["--orthogroup", "yes", "--dup-conf-score-threshold", "0"]
    main([*cmd, "-o", str(old[0])])
    for src, seq, dst, out in [
        (old[0], fasta, old[1], old[2]),
        (other, old[2], old[3], old[4]),
    ]:
        main(
            [
                "intersection",
                "-i",
                str(src),
                "--seqin",
                str(seq),
                "--match",
                "complete",
                "-o",
                str(dst),
                "--seqout",
                str(out),
            ]
        )
    targets = [
        tmp_path / name for name in ("rooted.nwk.gz", "unrooted.nwk.gz", "result.fa.gz")
    ]
    main(
        [
            *cmd,
            "-o",
            str(targets[0]),
            "--infile2",
            str(other),
            "--tree-out",
            str(targets[1]),
            "--seqin",
            str(fasta),
            "--seqout",
            str(targets[2]),
        ]
    )
    if orthogroup:
        assert b"C_c_x" in old[1].read_bytes() and b"C_c_x" not in old[4].read_bytes()
        assert b"A_a_y" not in old[1].read_bytes()
    for target, original in zip(targets, [old[1], old[3], old[4]], strict=True):
        assert gzip.decompress(target.read_bytes()) == original.read_bytes()


def test_subtree_bundle_rolls_back_and_protects_inputs(tmp_path, monkeypatch):
    from nwkit import intersection

    fasta = tmp_path / "in.fa"
    fasta.write_text(">a\nTT\n>b\nGG\n")
    outputs = [tmp_path / name for name in ("root.nwk", "other.nwk", "out.fa")]
    for path in outputs:
        path.write_text("original")
    cmd = [
        "subtree",
        "-i",
        "(a,b,c);",
        "--leaves",
        "a,b",
        "-o",
        str(outputs[0]),
        "--infile2",
        "(a,b,c);",
        "--tree-out",
        str(outputs[1]),
        "--seqin",
        str(fasta),
    ]
    for extra in ([], ["--seqout", str(fasta)], ["--seqout", str(outputs[0])]):
        with pytest.raises((ValueError, SystemExit)):
            main([*cmd, *extra])

    def fail(*args, **kwargs):
        raise OSError("failed sequence write")

    monkeypatch.setattr(intersection, "write_seqs", fail)
    with pytest.raises((OSError, SystemExit)):
        main([*cmd, "--seqout", str(outputs[2])])
    assert all(p.read_text() == "original" for p in outputs)
    assert fasta.read_text() == ">a\nTT\n>b\nGG\n"

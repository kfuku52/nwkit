"""Gzip Newick through direct handlers, transactions and file-only inputs."""

import gzip
import os
from pathlib import Path

import pandas as pd
import pytest

from nwkit.cladefreq import cladefreq_main
from nwkit.cli import main, parser
from nwkit.compose import compose_main
from nwkit.consensus import consensus_main
from nwkit.output_transaction import output_transaction
from nwkit.regress import _read_tsv, regress_main
from nwkit.root import root_main
from nwkit.tree_outputs import write_tree_with_tables
from nwkit.util import read_input_text, read_tree, write_tree
from tests.helpers import make_args
from tests.test_asr_output import TREE
from tests.test_asr_output import arguments as asr_arguments
from tests.test_ordinary_regression import _write_inputs
from tests.test_regress import _write_raw_regression_inputs
from tests.test_regression_selection import example

symlinks = pytest.mark.skipif(
    os.name == "nt", reason="symlink creation may need privileges"
)


def archive(path, text=TREE):
    path.write_bytes(gzip.compress(text.encode()))
    return str(path)


def unchanged(directory, handler, *args):
    def snapshot():
        return {p: p.read_bytes() for p in directory.rglob("*") if p.is_file()}

    before = snapshot()
    with pytest.raises((ValueError, OSError), match="overwrite|ambiguous|directory"):
        handler(*args)
    assert snapshot() == before


def test_transfer_protects_compressed_reference_without_cli(tmp_path):
    primary = tmp_path / "primary.nwk"
    primary.write_text("(A:1,B:1,(C:1,D:1):1);")
    ref = archive(tmp_path / "ref.gz")
    args = parser.parse_args(
        [
            "root",
            "-i",
            str(primary),
            "--method",
            "transfer",
            "--infile2",
            ref,
            "-o",
            ref,
        ]
    )
    unchanged(tmp_path, root_main, args)


@pytest.mark.skipif(os.name != "posix", reason="POSIX symlink traversal")
@pytest.mark.parametrize("role", ["tree", "data", "raw", "prefix"])
def test_regression_protects_inputs_without_cli(tmp_path, role):
    nested = tmp_path / "other" / "nested"
    nested.mkdir(parents=True)
    link = tmp_path / "link"
    link.symlink_to(nested, target_is_directory=True)
    if role in {"raw", "prefix"}:
        gene, species, target, traits = _write_raw_regression_inputs(tmp_path)
        if role == "prefix":
            target = target.rename(tmp_path / "result.regression.tsv")
        argv = [
            "regress",
            "--species-tree",
            str(species),
            "--expression",
            str(target),
            "--species-traits",
            str(traits),
            "--tree-id",
            "OG1",
            "--gene-tree",
            archive(tmp_path / "gene.gz", gene.read_text()),
        ]
    else:
        species, target = _write_inputs(tmp_path)
        source = archive(tmp_path / "tree.gz", species.read_text())
        argv = ["regress", "--tree", source, "--data", str(target)]
        if role == "tree":
            target = Path(source).rename(tmp_path / "store.bin")
            Path(source).symlink_to(target)
    (nested.parent / target.name).write_bytes(b"other")
    argv += ["--responses", "expression", "--predictors", "body_size"]
    if role == "prefix":
        argv += ["--out-prefix", str(link / ".." / "result")]
    else:
        argv += ["-o", str(link / ".." / target.name)]
    unchanged(tmp_path, regress_main, parser.parse_args(argv))


@symlinks
@pytest.mark.parametrize("data", ["-", "~/data.tsv"])
def test_selection_protects_data_filename(tmp_path, monkeypatch, data):
    monkeypatch.chdir(tmp_path)
    x, y, _, groups = example()
    names = [f"s{i}" for i in range(len(y))]
    tree = archive(Path("tree.gz"), "(" + ",".join(f"{n}:1" for n in names) + ");")
    columns = ["OG1", "OG2", "OG3", "OG4"]
    table = pd.DataFrame(x, columns=columns)
    table.insert(0, "leaf_name", names)
    table["trait"] = y
    if data.startswith("~"):
        monkeypatch.setenv("HOME", str(tmp_path))
        Path("~").mkdir()
        Path(data).write_text(table.to_csv(sep="\t", index=False))
    table.to_csv(data, sep="\t", index=False)
    pd.DataFrame(dict(leaf_name=names, fold=groups)).to_csv(
        "folds.tsv", sep="\t", index=False
    )
    Path("result.cv.tsv").symlink_to(os.path.expanduser(data))
    unchanged(
        tmp_path,
        main,
        [
            "regress-select",
            "--input-rooted",
            "yes",
            "--tree",
            tree,
            "--data",
            data,
            "--folds",
            "folds.tsv",
            "--response",
            "trait",
            "--predictors",
            ",".join(columns),
            "--strengths",
            "0.2,0.05",
            "--l1-ratios",
            "0.5",
            "--out-prefix",
            "result",
        ],
    )
    assert Path("result.cv.tsv").is_symlink()


@pytest.fixture
def embedded_drawing(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    gene = "((A_1:1,B_1:1):1,A_2:1);"
    tree = archive(Path("gene.gz"), gene)
    Path("species.nwk").write_text("(A:1,B:1);")
    Path("map.tsv").write_text("leaf_name\tspecies_label\nA_1\tA\nB_1\tB\nA_2\tA\n")
    main(
        [
            "reconcile",
            "-i",
            gene,
            "--species-tree",
            "species.nwk",
            "--species-map-tsv",
            "map.tsv",
            "-o",
            "events.tsv",
        ]
    )
    return [
        "draw",
        "-i",
        tree,
        "--species-tree",
        "species.nwk",
        "--view",
        "embedded",
        "--image-format",
        "svg",
        "--reconciliation",
    ]


@pytest.mark.parametrize("dash", ["reconciliation", "view"])
def test_embedded_drawing_protects_literal_file(tmp_path, embedded_drawing, dash):
    if dash == "reconciliation":
        Path("events.tsv").rename("-")
    else:
        Path("gene.gz").rename("-")
        Path("gene.gz").symlink_to("-")
    unchanged(
        tmp_path,
        main,
        [
            *embedded_drawing,
            "-" if dash == "reconciliation" else "events.tsv",
            "-o",
            "saved.svg",
            "--view-out",
            "./-" if dash == "reconciliation" else "-",
        ],
    )


def test_draw_protects_expanded_table(tmp_path, embedded_drawing, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("USERPROFILE", str(tmp_path))
    unchanged(tmp_path, main, [*embedded_drawing, "~/events.tsv", "-o", "events.tsv"])


def test_draw_protects_literal_view_output_from_audit(tmp_path, embedded_drawing):
    unchanged(
        tmp_path,
        main,
        [
            *embedded_drawing,
            "events.tsv",
            "-o",
            "plot.svg",
            "--view-out",
            "-",
            "--audit",
            "./-",
        ],
    )


@pytest.mark.parametrize("dest", ["plot", "alias", "audit"])
def test_draw_protects_view_config(tmp_path, embedded_drawing, dest):
    argv = [*embedded_drawing, "events.tsv"]
    main([*argv, "-o", "first.svg", "--view-out", "view.json"])
    Path("view.json").rename("-")
    argv += ["--view-config", "-"]
    if dest == "alias":
        Path("alias.svg").symlink_to("-")
        args = parser.parse_args([*argv, "-o", "alias.svg"])
        unchanged(tmp_path, args.handler, args)
        assert Path("alias.svg").is_symlink()
    else:
        output = (
            ["-o", "./-"] if dest == "plot" else ["-o", "next.svg", "--audit", "./-"]
        )
        unchanged(tmp_path, main, [*argv, *output])


def test_validate_protects_pathlike_input(tmp_path):
    source = archive(tmp_path / "tree.gz")
    args = parser.parse_args(["validate", "-i", source])
    args.outfile = Path(source)
    unchanged(tmp_path, args.handler, args)


@pytest.mark.skipif(os.name != "posix", reason="POSIX symlink traversal")
def test_root_protects_secondary_species_tree(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    Path("other/nested").mkdir(parents=True)
    Path("link").symlink_to("other/nested")
    archive(Path("storage.bin"), "((A_a:1,B_b:1):1,(C_c:1,D_d:1):1);")
    Path("species.gz").symlink_to("storage.bin")
    args = make_args(
        infile="(A_a_g1:2,B_b_g1:3,(C_c_g1:4,D_d_g1:5):6);",
        outfile="link/../storage.bin",
        method="reconciliation",
        species_tree="species.gz",
    )
    unchanged(tmp_path, root_main, args)


def test_consensus_protects_reference_without_cli(tmp_path):
    ref = archive(tmp_path / "reference.gz")
    args = parser.parse_args(["consensus", "-i", TREE, "--reference", ref, "-o", ref])
    unchanged(tmp_path, consensus_main, args)


@symlinks
@pytest.mark.parametrize("command", ["compose", "cladefreq"])
def test_secondary_tree_alias_without_cli(tmp_path, command):
    storage = archive(tmp_path / "storage.bin")
    ref = tmp_path / "ref.gz"
    ref.symlink_to(storage)
    if command == "compose":
        args = make_args(infile=TREE, root_source=str(ref), outfile=storage)
        unchanged(tmp_path, compose_main, args)
    else:
        args = parser.parse_args(
            ["cladefreq", "-i", TREE, "--reference", str(ref), "-o", storage]
        )
        unchanged(tmp_path, cladefreq_main, args)


@symlinks
def test_literal_dash_outputs_and_stdout(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    archive(Path("-"))
    Path("input.gz").symlink_to("-")
    args = parser.parse_args(["validate", "-i", "input.gz"])
    args.handler(args)
    assert "num_leaves" in capsys.readouterr().out
    args.outfile = Path("-")
    unchanged(tmp_path, args.handler, args)

    def write_stage():
        with output_transaction([Path("-")]) as staged:
            args.outfile = staged[Path("-")]
            write_tree(read_tree(args.infile, 1, True), args, format=1)

    unchanged(tmp_path, write_stage)


@symlinks
@pytest.mark.parametrize("encode", [str, os.fsencode])
def test_writer_protects_archive_through_alias(tmp_path, encode):
    storage = tmp_path / "tree.nwk"
    archive(storage)
    alias = tmp_path / "input.gz"
    alias.symlink_to(storage)
    args = make_args(infile=encode(alias), outfile=str(storage))
    unchanged(tmp_path, write_tree, read_tree(args.infile, 1, True), args, 1)


@pytest.mark.skipif(os.name != "posix", reason="POSIX symlink traversal")
@pytest.mark.parametrize("command", ["nj", "table2nwk"])
def test_table_suffix_does_not_affect_plain_tree_output(tmp_path, command):
    nested = tmp_path / "other" / "nested"
    nested.mkdir(parents=True)
    link = tmp_path / "link"
    link.symlink_to(nested, target_is_directory=True)
    content = (
        b"taxon\tA\tB\nA\t0\t4\nB\t4\t0\n"
        if command == "nj"
        else b"branch_id\tparent\tname\n0\t-1\tR\n1\t0\tA\n2\t0\tB\n"
    )
    results = []
    for ext in (".tsv", ".tsv.gz"):
        source = tmp_path / ("input" + ext)
        compressed = command == "table2nwk" and ext.endswith(".gz")
        source.write_bytes(gzip.compress(content) if compressed else content)
        result = link / ".." / f"{len(results)}.nwk"
        main([command, "-i", str(source), "-o", str(result)])
        assert not result.exists()
        results.append((tmp_path / result.name).read_bytes())
    assert results[0] == results[1]


def test_dated_layout_rejects_regular_file_before_parent(tmp_path):
    from nwkit.dated_presentation import render_dated_tree

    source = archive(tmp_path / "tree.gz")
    (tmp_path / "marker").write_bytes(b"regular")
    (tmp_path / "existing").write_bytes(b"previous")

    def draw():
        render_dated_tree(
            source,
            tmp_path / "plot.svg",
            layout_report=tmp_path / "marker" / ".." / "existing",
            font_family="DejaVu Sans",
        )

    unchanged(tmp_path, draw)


@symlinks
@pytest.mark.parametrize("compressed_input", [True, False])
def test_convert_rejects_encoding_change_through_alias(tmp_path, compressed_input):
    storage = tmp_path / "tree.nwk"
    link = tmp_path / "alias.gz"
    link.symlink_to(storage)
    storage.write_bytes(
        gzip.compress(TREE.encode()) if compressed_input else TREE.encode()
    )
    source, output = (link, storage) if compressed_input else (storage, link)
    unchanged(tmp_path, main, ["convert", "-i", str(source), "-o", str(output)])


def test_plain_table_and_tree_named_like_inline_text(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    table = Path("plain.tsv.gz")
    table.write_text("id\tx\nA\t1\n")
    assert read_input_text(table) == table.read_text()
    assert _read_tsv(table, "--data").iloc[0].tolist() == ["A", "1"]
    Path("(A,B);").write_text("(X,Y);")
    assert read_input_text("(A,B);") == "(X,Y);"
    assert list(read_tree("(A,B);", 1, True).leaf_names()) == ["X", "Y"]


@pytest.mark.parametrize("command", ["convert", "consensus", "cladefreq"])
def test_truncated_gzip_preserves_destination(tmp_path, command):
    source = tmp_path / "input.nwk.gz"
    data = TREE + "\n"
    source.write_bytes(
        gzip.compress((data if command == "convert" else data * 512).encode())[:-5]
    )
    target = tmp_path / "previous.gz"
    old = gzip.compress(b"previous output")
    target.write_bytes(old)
    with pytest.raises(EOFError):
        main([command, "-i", str(source), "-o", str(target)])
    assert target.read_bytes() == old
    assert set(tmp_path.iterdir()) == {source, target}


def test_asr_staged_tree_and_table(tmp_path):
    table = tmp_path / "nodes.tsv.gz"
    tree = tmp_path / "tree.nwk.gz"
    main([*asr_arguments(tmp_path), "-o", str(table), "--tree-out", str(tree)])
    assert b"\t" in gzip.decompress(table.read_bytes())
    assert set(read_tree(tree, "auto", True).leaf_names()) == set("ABCD")


def test_gzip_tree_with_plain_report_and_caller_owned_stream(tmp_path):
    source = "('葉 A':1,B:2)R;"
    tree = read_tree(source, 1, True, quiet=True)
    path = tmp_path / "tree.gz"
    report = tmp_path / "report.tsv.gz"
    write_tree_with_tables(
        tree,
        make_args(outfile=path),
        format=1,
        tables=[(report, pd.DataFrame({"x": [1]}))],
    )
    assert gzip.decompress(path.read_bytes()).decode() == source
    assert report.read_text() == "x\n1\n"
    with gzip.open(path, "wt", encoding="utf-8") as stream:
        write_tree(tree, make_args(outfile=stream), format=1)
        stream.write("\n")
    assert gzip.decompress(path.read_bytes()).decode().splitlines() == [source]


@symlinks
@pytest.mark.parametrize("compressed", [False, True])
def test_staged_tree_uses_symlink_suffix(tmp_path, compressed):
    target = tmp_path / ("target" if compressed else "target.gz")
    link = tmp_path / ("tree.gz" if compressed else "tree")
    link.symlink_to(target)
    tree = read_tree("(A,B);", 1, True, quiet=True)
    with output_transaction([link]) as staged:
        write_tree(tree, make_args(outfile=staged[link]), format=1)
        assert not target.exists()
    assert link.is_symlink()
    assert target.read_bytes().startswith(b"\x1f\x8b") == compressed
    assert list(read_tree(link, 1, True, quiet=True).leaf_names()) == ["A", "B"]


def test_gzip_close_failure_preserves_tree_and_report(tmp_path, monkeypatch):
    tree = read_tree("(A,B);", 1, True, quiet=True)
    path, report = tmp_path / "tree.nwk.gz", tmp_path / "report.tsv"
    archive(path, "(C,D);")
    report.write_text("previous\n")
    original = path.read_bytes()
    close = gzip.GzipFile.close

    def fail_close(stream):
        if not stream.closed:
            close(stream)
            raise OSError("gzip finalization failed")

    monkeypatch.setattr(gzip.GzipFile, "close", fail_close)
    with pytest.raises(OSError, match="gzip finalization"):
        write_tree_with_tables(
            tree,
            make_args(outfile=path),
            format=1,
            tables=[(report, pd.DataFrame({"x": [1]}))],
        )
    assert path.read_bytes() == original
    assert report.read_text() == "previous\n"
    assert set(tmp_path.iterdir()) == {path, report}


@pytest.mark.parametrize("command", ["consensus", "cladefreq"])
def test_streaming_cli_matches_plain_output(tmp_path, command):
    # The first record is parsed separately, then two chunks of 32.
    text = (TREE + "\n") * 64 + "((A:1,C:1):1,(B:1,D:1):1);"
    plain = tmp_path / "trees.gz.nwk"
    plain.write_text(text)
    source = archive(tmp_path / "trees.nwk.GZ", text)
    expected = tmp_path / "plain"
    result = tmp_path / "result.gz"
    main([command, "-i", str(plain), "-o", str(expected)])
    main([command, "-i", source, "-o", str(result), "--threads", "2"])
    assert gzip.decompress(result.read_bytes()) == expected.read_bytes()


def test_convert_rejects_bad_crc_before_replacing_input(tmp_path):
    path = tmp_path / "tree.gz"
    invalid = bytearray(gzip.compress(TREE.encode()))
    invalid[-8] ^= 1
    path.write_bytes(invalid)
    with pytest.raises(gzip.BadGzipFile):
        main(["convert", "-i", str(path), "-o", str(path)])
    assert path.read_bytes() == invalid


@pytest.mark.parametrize("suffix", [".nwk.gz", ".gz.gz", ".gz.nwk"])
def test_standalone_writer_uses_final_suffix_once(tmp_path, suffix):
    tree = read_tree(TREE, 1, True)
    path = tmp_path / ("tree" + suffix)
    write_tree(tree, make_args(outfile=path), format=1)
    raw = path.read_bytes()
    if suffix.endswith(".gz"):
        raw = gzip.decompress(raw)
    assert raw.decode() == TREE
    assert list(read_tree(path, 1, True).leaf_names()) == list("ABCD")


@pytest.mark.skipif(os.name != "posix", reason="POSIX symlink traversal")
def test_gzip_tree_rejects_redirected_stage_with_companion(tmp_path):
    nested = tmp_path / "other" / "nested"
    nested.mkdir(parents=True)
    link = tmp_path / "link"
    link.symlink_to(nested, target_is_directory=True)
    for parent in (tmp_path, nested.parent):
        (parent / "result.gz").write_bytes(b"old")
    path = link / ".." / "result.gz"
    report = tmp_path / "report"
    report.write_bytes(b"previous")
    tree = read_tree("(A,B);", 1, True)
    with (
        pytest.raises(ValueError, match="ambiguous"),
        output_transaction([report, path]) as staged,
    ):
        staged.write_text(report, lambda h: h.write("new"))
        write_tree(tree, make_args(outfile=staged[path]), format=1)
    assert report.read_bytes() == b"previous"
    assert path.read_bytes() == (tmp_path / "result.gz").read_bytes() == b"old"


@pytest.mark.skipif(os.name != "posix", reason="POSIX symlink traversal")
def test_broken_output_link_does_not_create_unreachable_result(tmp_path):
    path = tmp_path / "tree.gz"
    path.symlink_to("missing/../new")
    with pytest.raises(OSError):
        write_tree(read_tree(TREE, 1, True), make_args(outfile=path), format=1)
    assert path.is_symlink()
    assert set(tmp_path.iterdir()) == {path}


@pytest.mark.skipif(os.name != "posix", reason="POSIX symlink traversal")
@pytest.mark.parametrize("role", ["tree", "report"])
def test_tree_bundle_checks_original_cli_spelling(tmp_path, role):
    nested = tmp_path / "other" / "nested"
    nested.mkdir(parents=True)
    link = tmp_path / "link"
    link.symlink_to(nested, target_is_directory=True)
    source = archive(nested.parent / "tree.gz")
    (tmp_path / "tree.gz").write_bytes(b"unrelated")
    indirect = str(link / ".." / "tree.gz")
    tree = indirect if role == "tree" else str(tmp_path / "out.nwk")
    report = indirect if role == "report" else str(tmp_path / "report.tsv")
    unchanged(
        tmp_path,
        main,
        ["sample", "-i", source, "--n", "2", "-o", tree, "--report", report],
    )

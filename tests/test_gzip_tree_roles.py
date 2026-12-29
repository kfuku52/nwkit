"""Newick gzip must preserve file roles before publication."""

import gzip
import io
import os
from pathlib import Path

import pandas as pd
import pytest

from nwkit.cli import main, parser
from nwkit.dated_presentation import render_dated_tree
from nwkit.output_transaction import output_transaction
from nwkit.table2nwk import table2nwk_main
from nwkit.tree_outputs import write_tree_with_tables
from nwkit.util import read_tree
from tests.helpers import make_args

TREE = "((A:1,B:1):1,(C:1,D:1):1);"
symlinks = pytest.mark.skipif(
    os.name == "nt", reason="symlink creation may need privileges"
)


@pytest.fixture
def source(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    Path("input.gz").write_bytes(gzip.compress(TREE.encode()))
    return "input.gz"


def direct(*argv):
    args = parser.parse_args(argv)
    args.handler(args)


@pytest.mark.parametrize("cli", [True, False])
def test_midpoint_ignores_unused_secondary_tree_suffix(tmp_path, monkeypatch, cli):
    from nwkit.root import root_main

    monkeypatch.chdir(tmp_path)
    Path("primary.nwk").write_text("(A:1,B:5,(C:2,D:4):2);")
    results = []
    for i, secondary in enumerate((None, "unused.nwk", "unused.gz")):
        name = f"result-{i}.nwk"
        output = "missing-directory/../" + name
        if cli:
            argv = ["root", "--method", "midpoint", "-i", "primary.nwk", "-o", output]
            main(argv + (["--infile2", secondary] if secondary else []))
        else:
            root_main(
                make_args(
                    method="midpoint",
                    infile="primary.nwk",
                    infile2=secondary,
                    outfile=output,
                )
            )
        results.append(Path(name).read_bytes())
    assert results[0] == results[1] == results[2]


@pytest.mark.parametrize("write_tree", [False, True])
def test_asr_stdin_ensemble_is_distinct_from_dash_file(
    source, tmp_path, monkeypatch, write_tree
):
    from tests.test_asr_output import arguments

    args = arguments(tmp_path)
    args[args.index("-i") + 1] = source
    args += ["--model", "BM", "--sigma2", "1", "-o", "reference.tsv"]
    args += ["--tree-ensemble", "-", "--tree-ensemble-out", "./-"]
    if write_tree:
        args += ["--tree-out", "annotated.gz"]
    Path("-").write_bytes(b"previous result")
    monkeypatch.setattr("sys.stdin", io.StringIO(TREE))
    main(args)
    assert (pd.read_csv("-", sep="\t").matched_tree_weight == 1).all()
    if write_tree:
        assert set(read_tree("annotated.gz", "auto", True).leaf_names()) == set("ABCD")


@pytest.mark.parametrize("name", ["out.nwk", "out.nwk.gz"])
def test_table_input_stream_has_no_filename(tmp_path, name):
    stream = io.StringIO("branch_id\tparent\tname\n0\t-1\tR\n1\t0\tA\n2\t0\tB\n")
    output = tmp_path / name
    table2nwk_main(make_args(infile=stream, outfile=output))
    assert not stream.closed
    assert list(read_tree(output, 1, True).leaf_names()) == ["A", "B"]


@symlinks
@pytest.mark.parametrize("command", ["consensus", "cladefreq", "table2nwk"])
def test_pandas_paths_use_expanded_input_only(source, tmp_path, monkeypatch, command):
    monkeypatch.setenv("HOME", str(tmp_path))
    Path("~").mkdir()
    literal = Path("~/data")
    literal.write_bytes(b"distinct")
    actual = Path("data")
    if command == "table2nwk":
        actual.write_text("branch_id\tparent\tname\n0\t-1\tR\n1\t0\tA\n2\t0\tB\n")
        argv = [command, "-i", "~/data"]
    else:
        actual.write_text("weight\n1\n")
        argv = [command, "-i", source, "--weight-tsv", "~/data"]
    before = actual.read_bytes()
    output = Path("out.gz")
    output.symlink_to(actual)
    with pytest.raises(ValueError, match="overwrite"):
        direct(*argv, "-o", str(output))
    assert output.is_symlink() and actual.read_bytes() == before
    output.unlink()
    output.symlink_to(literal)
    main([*argv, "-o", str(output)])
    assert actual.read_bytes() == before
    data = gzip.decompress(literal.read_bytes())
    if command == "cladefreq":
        assert data.startswith(b"descendant_taxa")
    else:
        assert data.strip().endswith(b";")


@symlinks
@pytest.mark.parametrize("bound", [True, False])
def test_consensus_cannot_edit_primary_collection(source, bound):
    from nwkit.consensus import consensus_main

    original = gzip.compress((TREE + "\n" + TREE).encode())
    Path(source).write_bytes(original)
    Path("out.gz").symlink_to(source)
    args = parser.parse_args(["consensus", "-i", source, "-o", "out.gz"])
    if not bound:
        del args.command
    with pytest.raises(ValueError, match="overwrite"):
        consensus_main(args)
    assert Path("out.gz").is_symlink() and Path(source).read_bytes() == original


@symlinks
@pytest.mark.parametrize("command", ["intersection", "sample"])
def test_tree_and_companion_cannot_replace_auxiliary_input(source, command):
    data = Path("data")
    if command == "intersection":
        data.write_text(">A\nAC\n>B\nGT\n")
        options = ["--seqin", "data", "--seqout", "result", "-o", "alias.gz"]
    else:
        data.write_text("leaf_name\tx\nA\t1\nB\t2\nC\t3\nD\t4\n")
        options = [
            "--trait",
            "data",
            "--n",
            "2",
            "--report",
            "alias.gz",
            "-o",
            "result",
        ]
    Path("result").write_bytes(b"previous")
    Path("alias.gz").symlink_to(data)
    before = data.read_bytes(), Path(source).read_bytes()
    with pytest.raises(ValueError, match="overwrite"):
        direct(command, "-i", source, *options)
    assert (data.read_bytes(), Path(source).read_bytes()) == before
    assert Path("result").read_bytes() == b"previous"
    assert Path("alias.gz").is_symlink()


@symlinks
def test_strict_transfer_checks_report_before_diagnostic(source):
    original = gzip.compress(b"(((A:1,C:1)AC:1,B:1):1,D:1);")
    Path(source).write_bytes(original)
    Path("report").symlink_to(source)
    argv = [
        "transfer",
        "-i",
        "(((A:1,B:1):1,C:1):1,D:1);",
        "-i2",
        source,
        "--policy",
        "strict",
        "--target",
        "intnode",
        "--name",
        "yes",
        "-o",
        "output",
        "--report",
    ]
    with pytest.raises(ValueError, match="overwrite"):
        direct(*argv, "report")
    assert Path("report").is_symlink() and Path(source).read_bytes() == original
    with pytest.raises(ValueError, match="Strict transfer failed"):
        direct(*argv, "safe.tsv")
    assert "\tunmatched\tclade_absent_from_source\t" in Path("safe.tsv").read_text()
    assert not Path("output").exists()


def test_true_stdin_keeps_dash_semantics(source, monkeypatch):
    Path("-").write_bytes(b"old result")
    monkeypatch.setattr("sys.stdin", io.StringIO("weight\n1\n"))
    direct("consensus", "-i", source, "--weight-tsv", "-", "-o", "./-")
    assert Path("-").read_text().endswith(";")


def test_literal_dash_is_a_dated_tree_input(source):
    data = b"species_id\nD\nC\nB\nA\n"
    Path("-").write_bytes(data)
    with pytest.raises(ValueError, match="overwrite"):
        render_dated_tree(
            source,
            "plot.svg",
            tip_order="-",
            layout_report="./-",
            font_family="DejaVu Sans",
        )
    assert Path("-").read_bytes() == data and not Path("plot.svg").exists()


@symlinks
@pytest.mark.parametrize("cli", [True, False])
def test_panel_file_named_dash_is_preserved(source, cli):
    data = f"title\tinfile\nPanel\t{source}\n"
    Path("-").write_text(data)
    Path("out.svg").symlink_to("-")
    with pytest.raises(ValueError, match="overwrite"):
        argv = ["draw", "--panel-table", "-", "-o", "out.svg"]
        if cli:
            main(argv)
        else:
            direct(*argv)
    assert Path("out.svg").is_symlink() and Path("-").read_text() == data


@pytest.mark.parametrize("prefix", ["dir/..", "dir/../input.gz", "dir/../"])
def test_skim_checks_only_suffixed_group_tables(source, prefix):
    Path("dir").mkdir()
    before = Path(source).read_bytes()
    main(["skim", "-i", source, "-o", "result.gz", "--group-table-prefix", prefix])
    assert Path(source).read_bytes() == before
    assert gzip.decompress(Path("result.gz").read_bytes()).endswith(b";")
    for suffix in (".all.tsv", ".sampled.tsv"):
        assert "leaf_name" in Path(prefix + suffix).read_text()


@symlinks
def test_skim_checks_original_generated_destinations(source):
    Path("other/nested").mkdir(parents=True)
    Path("link").symlink_to("other/nested", target_is_directory=True)
    Path("p.all.tsv").write_bytes(b"previous")
    with pytest.raises(ValueError, match="ambiguous"):
        main(
            [
                "skim",
                "-i",
                source,
                "-o",
                "result.gz",
                "--group-table-prefix",
                "link/../p",
            ]
        )
    assert Path("p.all.tsv").read_bytes() == b"previous"
    assert not Path("result.gz").exists() and not Path("p.sampled.tsv").exists()


@pytest.mark.parametrize("case", ["duplicate", "mixed", "stream", "independent"])
def test_owner_stages_reject_invalid_bundles_before_publishing(source, case):
    stream = io.StringIO()
    table = pd.DataFrame({"a": [1]})
    Path("report").write_bytes(b"previous")
    with pytest.raises(ValueError, match="distinct|transaction"):
        with output_transaction(["report"]) as stages:
            report = stages["report"]
            tables = [(report, table)]
            output = stream
            if case == "mixed":
                tables.append(("independent", table))
            elif case == "duplicate":
                output = Path(report)
            elif case == "independent":
                output = "independent"
            write_tree_with_tables(
                read_tree(source, 1, True),
                make_args(infile=source, outfile=output),
                format=1,
                tables=tables,
            )
    assert not stream.getvalue() and not Path("independent").exists()
    assert Path("report").read_bytes() == b"previous"

import gzip
import hashlib
import io
import json
import os
import stat
import sys
from argparse import Namespace

import pandas as pd
import pytest

from nwkit import provenance as provenance_mod
from nwkit.cli import main
from nwkit.provenance import (
    _argument_dict,
    _declared_input_path_candidates,
    _TeeTextWriter,
)


def _sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.fixture
def shift_simulation_arguments(tmp_path):
    tree = tmp_path / "tree.nwk"
    tree.write_text("((A:1,B:1):1,(C:1,D:1):1);")
    parameters = tmp_path / "parameters.json"
    parameters.write_text(
        json.dumps(
            {
                "trait_names": ["x"],
                "alpha": 1.0,
                "regime_optima": [[0.0]],
                "process_tip_covariance": [[1.0]],
            }
        )
    )
    paths = {
        "infile": tree,
        "parameters": parameters,
        "truth-out": tmp_path / "truth.json",
        "latent-out": tmp_path / "latent.tsv",
        "outfile": tmp_path / "observed.tsv",
    }
    return paths


def _simulation_command(paths, audit):
    return [
        "shift-simulate",
        "--input-rooted",
        "yes",
        "--audit",
        str(audit),
        *[token for role, path in paths.items() for token in ("--" + role, str(path))],
    ]


def test_simulation_audit_hashes_generating_input_and_all_outputs(
    shift_simulation_arguments, tmp_path
):
    paths = shift_simulation_arguments
    audit = tmp_path / "audit.jsonl"
    main(_simulation_command(paths, audit))
    record = json.loads(audit.read_text())
    for field, roles in [
        ("inputs", ["infile", "parameters"]),
        ("outputs", ["outfile", "truth-out", "latent-out"]),
    ]:
        entries = {entry["argument"]: entry for entry in record[field]}
        for role in roles:
            assert entries[role.replace("-", "_")]["sha256"] == _sha256(paths[role])


@pytest.mark.parametrize("role", ["parameters", "model-in", "truth-out", "latent-out"])
@pytest.mark.parametrize("alias", ["same", "symlink", "hardlink"])
def test_simulation_rejects_audit_collision_before_modifying_files(
    shift_simulation_arguments, tmp_path, role, alias
):
    paths = shift_simulation_arguments
    if role == "model-in":
        paths[role] = paths.pop("parameters")
    target = paths[role]
    if not target.exists():
        target.write_text("previous output\n")
    before = target.read_bytes(), stat.S_IMODE(target.stat().st_mode)
    audit = target
    if alias != "same":
        audit = tmp_path / "alias"
        try:
            if alias == "symlink":
                audit.symlink_to(target)
            else:
                audit.hardlink_to(target)
        except OSError:
            pytest.skip("Filesystem links are unavailable")
    with pytest.raises(ValueError, match="distinct|overwrite|collid"):
        main(_simulation_command(paths, audit))
    assert (target.read_bytes(), stat.S_IMODE(target.stat().st_mode)) == before


def test_argument_dict_omits_private_runtime_caches():
    args = Namespace(
        command="constrain",
        species_parser="legacy",
        _nwkit_species_parser_cache=object(),
        _nwkit_species_parser_cache_key=("legacy", "pattern", None),
        handler=object(),
    )
    assert _argument_dict(args) == {
        "command": "constrain",
        "species_parser": "legacy",
    }


def test_global_audit_records_arguments_hashes_and_messages(tmp_path):
    infile = tmp_path / "input.nwk"
    outfile = tmp_path / "output.nwk"
    audit = tmp_path / "audit.jsonl"
    infile.write_text("((A:1,B:1):1,C:1);")
    main(
        [
            "label",
            "-i",
            str(infile),
            "-o",
            str(outfile),
            "--target",
            "intnode",
            "--audit",
            str(audit),
        ]
    )
    record = json.loads(audit.read_text().strip())
    assert record["schema"] == "nwkit-audit-v1"
    assert record["status"] == "ok"
    assert record["command"] == "label"
    assert record["inputs"][0]["sha256"] == _sha256(infile)
    assert record["outputs"][0]["sha256"] == _sha256(outfile)
    assert record["primary_input"]["kind"] == "newick"
    assert record["primary_input"]["first_tree_tip_count"] == 3
    assert any(
        "Number of labeled target nodes" in message for message in record["messages"]
    )


@pytest.mark.parametrize("extra", ["", "\n"])
def test_audit_bom_tree_summary_and_raw_hashes(tmp_path, monkeypatch, extra):
    trees = "[&R]((葉:1,B:1):1,C:2);\n[&R]((葉:1,C:1):1,B:2);"
    monkeypatch.setattr(provenance_mod, "INPUT_SUMMARY_MAX_CHARS", len(trees))
    data = (trees + extra).encode("utf-8-sig")
    infile = tmp_path / "trees.nwk"
    infile.write_bytes(data)
    stream = io.StringIO(data.decode("utf-8"))
    monkeypatch.setattr(sys, "stdin", stream)
    audit = tmp_path / "audit.jsonl"
    for source in (str(infile), "-"):
        main(["cladefreq", "-i", source, "--audit", str(audit)])

    file_record, piped = map(json.loads, audit.read_text().splitlines())
    assert sys.stdin is stream and not stream.closed
    for raw in (file_record["inputs"][0], piped["stdin"]):
        assert raw["argument"] == "infile"
        assert raw["sha256"] == hashlib.sha256(data).hexdigest()
        assert raw["bytes"] == len(data)
    summary = file_record["primary_input"]
    assert summary == piped["primary_input"]
    assert summary["kind"] == "newick" and summary["parse_ok"]
    assert summary["tree_count"] == 2
    assert summary["first_tree_tip_count"] == 3
    assert summary["first_tree_rooting_state"] == "rooted"
    assert summary["first_tree_rooting_source"] == "marker"
    assert summary.get("truncated", False) is bool(extra)


@pytest.fixture
def table_home(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "~").mkdir()
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("USERPROFILE", str(home))
    return home


@pytest.mark.parametrize(
    ("options", "message"),
    [
        (["table2nwk", "-i", "~/data", "-o", "tree.nwk"], "distinct from input"),
        (
            ["nwk2table", "-i", "(A,B);", "-o", "~/data"],
            "Output paths must be distinct",
        ),
    ],
)
def test_audit_cannot_replace_home_table(tmp_path, table_home, options, message):
    data = table_home / "data"
    original = b"branch_id\tparent\tname\n0\t-1\tR\n1\t0\tA\n2\t0\tB\n"
    data.write_bytes(original)
    with pytest.raises(ValueError, match=message):
        main([*options, "--audit", str(data)])
    assert data.read_bytes() == original
    assert not (tmp_path / "tree.nwk").exists()


@pytest.mark.parametrize("table_arg", ["~/nodes.tsv", "./~/nodes.tsv"])
def test_audit_hashes_effective_table_paths(tmp_path, table_home, table_arg):
    literal = tmp_path / "~"
    table = table_home / "nodes.tsv"
    other = literal / "nodes.tsv"
    if table_arg.startswith("./"):
        table, other = other, table
    other.write_text("untouched")
    audit = ["--audit", "~/audit.jsonl"]
    export = ["nwk2table", "-i", "(A:1,B:2);", "-o", table_arg, *audit]
    restore = ["table2nwk", "-i", table_arg, "-o", "~/tree.nwk", *audit]
    main(export)
    main(restore)

    written, read = map(json.loads, (literal / "audit.jsonl").read_text().splitlines())
    assert written["argv"] == export
    assert read["argv"] == restore
    assert written["planned_outputs"][0]["path"] == str(table.resolve())
    for record in (written["outputs"][0], read["inputs"][0]):
        assert record["path"] == str(table.resolve())
        assert record["sha256"] == _sha256(table)
        assert record["bytes"] == table.stat().st_size
    assert read["primary_input"]["kind"] == "table"
    assert read["primary_input"]["row_count"] == 3
    assert "A:1" in (literal / "tree.nwk").read_text()
    assert other.read_text() == "untouched"


@pytest.mark.parametrize(
    ("args", "flag", "message"),
    [
        (
            ["validate", "-i", "(A:1,B:1);(A:-1,B:1);"],
            "--fail-on-issue",
            "Validation failed for tree_id(s): 2",
        ),
        (
            ["diff", "-i", "((A,B),(C,D));", "-i2", "((A,C),(B,D));"],
            "--fail-on-difference",
            "Tree differences were detected.",
        ),
        (
            ["monophyly", "-i", "((A_a_1,B_b),(A_a_2,C_c));"],
            "--fail-on-non-monophyly",
            "Non-monophyletic group(s): A_a",
        ),
    ],
    ids=["validate", "diff", "monophyly"],
)
def test_audit_completed_report_with_findings(
    tmp_path, monkeypatch, capsys, args, flag, message
):
    audit = tmp_path / "audit.jsonl"
    report = tmp_path / "report.tsv"
    main(args)
    expected = capsys.readouterr().out.encode()
    assert len(expected.splitlines()) > 2

    options = [*args, "--audit", str(audit), flag]
    main([*options, "no", "-o", str(report)])
    assert report.read_bytes() == expected

    # Replacing a report with identical bytes still produces a new report.
    with pytest.raises(ValueError) as error:
        main([*options, "yes", "-o", str(report)])
    assert str(error.value) == message
    assert report.read_bytes() == expected
    assert capsys.readouterr().out == ""

    monkeypatch.setattr(sys, "argv", ["nwkit", *options, "yes", "-o", "-"])
    assert main() == 2
    console = capsys.readouterr()
    assert console.out.encode() == expected
    assert f"nwkit: error: {message}" in console.err

    success, failed, streamed = map(json.loads, audit.read_text().splitlines())
    assert success["status"] == "ok"
    assert success["error"] is None
    for record in (failed, streamed):
        assert record["schema"] == "nwkit-audit-v1"
        assert record["command"] == args[0]
        assert record["status"] == "error"
        assert record["error"] == {"type": "ValueError", "message": message}
    digest = {"sha256": _sha256(report), "bytes": len(expected)}
    for record in (success, failed):
        (planned,) = record["planned_outputs"]
        assert planned["path"] == str(report.resolve())
        assert record["outputs"] == [{**planned, "type": "file", **digest}]
    assert streamed["outputs"] == streamed["planned_outputs"] == []
    assert streamed["stdout"] == digest


@pytest.mark.parametrize(
    ("args", "invalid_tree"),
    [
        (["validate", "--fail-on-issue"], "(A,B)"),
        (
            ["diff", "-i2", "((A_a_1,A_a_2),(B_b,C_c));", "--fail-on-difference"],
            "(A,B);",
        ),
        (["monophyly", "--fail-on-non-monophyly"], "(A_a_1,A_a_1);"),
    ],
    ids=["validate", "diff", "monophyly"],
)
def test_audit_input_error_does_not_claim_previous_report(
    tmp_path, table_home, args, invalid_tree
):
    audit = tmp_path / "audit.jsonl"
    report = table_home / "report.tsv"
    options = [*args, "yes", "--audit", str(audit), "-o", "~/report.tsv", "-i"]
    main([*options, "((A_a_1,A_a_2),(B_b,C_c));"])
    original = report.read_bytes()
    with pytest.raises(ValueError) as error:
        main([*options, invalid_tree])

    assert report.read_bytes() == original
    success, failed = map(json.loads, audit.read_text().splitlines())
    assert success["status"] == "ok"
    assert success["outputs"][0]["sha256"] == _sha256(report)
    assert failed["status"] == "error"
    assert failed["error"] == {"type": "ValueError", "message": str(error.value)}
    assert failed["planned_outputs"] == success["planned_outputs"]
    assert failed["planned_outputs"][0]["path"] == str(report.resolve())
    assert failed["outputs"] == []


@pytest.fixture
def linked_parent(tmp_path):
    # The transaction normalizes ".." before following symlinks.
    folder = tmp_path / "folder"
    nested = tmp_path / "other" / "nested"
    nested.mkdir(parents=True)
    folder.symlink_to(nested, target_is_directory=True)
    return folder / ".."


@pytest.mark.parametrize(
    ("output", "protected"),
    [
        ("--outfile", "--trait"),
        ("--tree-out", "--infile"),
        ("--model-out", "--audit"),
        ("--tree-ensemble-out", "--tree-ensemble"),
        ("--figure-out", "--audit"),
    ],
)
def test_asr_staged_outputs_protect_files(tmp_path, linked_parent, output, protected):
    tree = tmp_path / "input.nwk"
    tree.write_text("((A:1,B:1):1,(C:1,D:1):1);")
    traits = tmp_path / "traits.tsv"
    traits.write_text("leaf_name\tx\nA\t1\nB\t2\nC\t3\nD\t4\n")
    paths = {"--infile": tree, "--trait": traits}
    if output in ("--tree-ensemble-out", "--figure-out"):
        trees = tmp_path / "trees.nwk"
        trees.write_text(tree.read_text())
        paths["--tree-ensemble"] = trees
        paths["--tree-ensemble-out"] = tmp_path / "ensemble.tsv"
    else:
        paths["--tree-out"] = tmp_path / "tree.nwk"
    if protected == "--audit":
        paths["--audit"] = tmp_path / "log.svg"
        paths["--audit"].write_bytes(b"{}\n")
    target = paths[protected]
    original = target.read_bytes()
    paths[output] = linked_parent / target.name
    args = ["asr", "--state-column", "x", "--sigma2", "1"]
    for option, path in paths.items():
        args += [option, str(path)]

    message = (
        "Output paths must be distinct"
        if protected == "--audit"
        else f"must not overwrite input {protected}"
    )
    with pytest.raises(ValueError, match=message):
        main(args)
    assert target.read_bytes() == original
    assert not (tmp_path / "tree.nwk").exists()
    assert not (tmp_path / "ensemble.tsv").exists()


@pytest.mark.parametrize(
    ("command", "source", "destination", "suffix"),
    [
        ("annotate", "--table", "--outfile", ""),
        ("sample", "--trait", "--report", ""),
        ("skim", "--trait", "--group-table-prefix", ".sampled.tsv"),
        ("skim", "--infile", "--group-table-prefix", ".all.tsv"),
        ("compose", "--length-source", "--report", ""),
        ("transfer", "--infile2", "-o", ""),
        ("sample", "--infile", "--report", ""),
    ],
)
def test_staged_tree_outputs_protect_inputs(
    tmp_path, linked_parent, command, source, destination, suffix
):
    tree = "(A:1,B:1);"
    data = "leaf_name\tx\nA\t1\nB\t2\n" if source in ("--table", "--trait") else tree
    protected = tmp_path / ("input" + suffix)
    protected.write_text(data)
    args = [command, source, str(protected), destination, str(linked_parent / "input")]
    if source != "--infile":
        args += ["-i", tree]
    with pytest.raises(ValueError, match=f"must not overwrite input {source}"):
        main(args)
    assert protected.read_text() == data


@pytest.mark.parametrize(
    ("command", "option", "suffix"),
    [
        ("sample", "-o", ""),
        ("sample", "--report", ""),
        ("skim", "--group-table-prefix", ".all.tsv"),
        ("skim", "--group-table-prefix", ".sampled.tsv"),
    ],
)
def test_staged_tree_outputs_protect_audit(
    tmp_path, linked_parent, capsys, command, option, suffix
):
    audit = tmp_path / ("log" + suffix)
    audit.write_bytes(b"{}\n")
    args = [command, "-i", "(A:1,B:1);", option, str(linked_parent / "log")]
    with pytest.raises(ValueError, match="Output paths must be distinct"):
        main([*args, "--audit", str(audit)])
    assert audit.read_bytes() == b"{}\n"
    assert capsys.readouterr().out == ""


def test_staged_annotation_report_with_stdout(tmp_path, linked_parent, capsys):
    table = tmp_path / "other" / "traits.tsv"
    table.write_text("leaf_name\tx\nA\t1\nB\t2\n")
    original = _sha256(table)
    report = tmp_path / table.name
    audit = tmp_path / "audit.jsonl"
    args = ["annotate", "-i", "(A,B);", "--table", str(table), "-o", "-"]
    args += ["--report", str(linked_parent / table.name), "--audit", str(audit)]
    main(args)
    stdout = capsys.readouterr().out.encode()
    assert stdout.endswith(b";\n")
    assert _sha256(table) == original
    record = json.loads(audit.read_text())
    assert record["stdout"] == {
        "bytes": len(stdout),
        "sha256": hashlib.sha256(stdout).hexdigest(),
    }
    (output,) = record["outputs"]
    assert output["path"] == str(report.resolve())
    assert output["sha256"] == _sha256(report)


def test_skim_tree_and_group_table_are_distinct_after_staging(tmp_path, linked_parent):
    tree = tmp_path / "other" / "group.sampled.tsv"
    args = ["skim", "-i", "(A:1,B:1);", "--seed", "1", "-o", str(tree)]
    main([*args, "--group-table-prefix", str(linked_parent / "group")])
    assert tree.read_text().endswith(";")
    assert "leaf_name" in (tmp_path / tree.name).read_text()


@pytest.mark.parametrize(
    ("command", "source"),
    [
        ("annotate", "--table"),
        ("sample", "--trait"),
        ("skim", "--trait"),
        ("compose", "--length-source"),
        ("transfer", "--infile2"),
    ],
)
def test_audit_staged_tree_and_tables(tmp_path, linked_parent, command, source):
    # Following the directory link first would hit the auxiliary input and
    # audit log. Staging actually updates the primary tree in place.
    tree = tmp_path / "tree.nwk"
    tree.write_text("((A:1,B:1):1,C:1);")
    original = _sha256(tree)
    other = tmp_path / "other" / tree.name
    if source in ("--table", "--trait"):
        other.write_text("leaf_name\tx\nA\t1\nB\t1\nC\t2\n")
    else:
        other.write_text("((A:2,B:2):2,C:2);")
    auxiliary = _sha256(other)
    args = [command, "-i", str(tree), source, str(other)]
    if command == "transfer":
        args += ["--length", "yes"]
    args += ["-o", str(linked_parent / tree.name)]
    if command == "skim":
        args += ["--seed", "1"]
        companion = linked_parent / "groups"
        tables = [tmp_path / "groups.all.tsv", tmp_path / "groups.sampled.tsv"]
        role = "group_table_prefix"
    else:
        companion = linked_parent / "report.tsv"
        tables = [tmp_path / "report.tsv"]
        role = "report"
    audit = tmp_path / "other" / tables[0].name
    args += ["--" + role.replace("_", "-"), str(companion), "--audit", str(audit)]
    main(args)

    record = json.loads(audit.read_text())
    assert record["status"] == "ok"
    assert record["argv"] == args
    assert record["arguments"]["outfile"] == str(linked_parent / tree.name)
    assert record["arguments"][role] == str(companion)
    assert {row["path"]: row["sha256"] for row in record["inputs"]} == {
        str(tree.resolve()): original,
        str(other.resolve()): auxiliary,
    }
    assert _sha256(tree) != original
    assert _sha256(other) == auxiliary
    outputs = {tree: "outfile", **{path: role for path in tables}}
    for key in ("planned_outputs", "outputs"):
        assert {row["path"]: row["argument"] for row in record[key]} == {
            str(path.resolve()): option for path, option in outputs.items()
        }
    assert {row["path"]: row["sha256"] for row in record["outputs"]} == {
        str(path.resolve()): _sha256(path) for path in outputs
    }

    # The same in-place edit fails before staging. Both skim tables share a
    # role, but each destination must be checked against its own prior file.
    tree.write_text("(A:nan,B:1);")
    previous = {path: path.read_bytes() for path in outputs}
    with pytest.raises(ValueError, match="branch lengths must be finite") as error:
        main(args)
    assert {path: path.read_bytes() for path in outputs} == previous
    failed = json.loads(audit.read_text().splitlines()[1])
    assert failed["status"] == "error"
    assert failed["error"] == {"type": "ValueError", "message": str(error.value)}
    assert failed["planned_outputs"] == record["planned_outputs"]
    assert failed["outputs"] == []
    assert {row["path"]: row["sha256"] for row in failed["inputs"]} == {
        str(tree.resolve()): _sha256(tree),
        str(other.resolve()): auxiliary,
    }


@pytest.mark.parametrize("failure", ["write", "install"])
def test_audit_skim_write_failure(tmp_path, monkeypatch, failure):
    from nwkit import output_transaction

    tree = tmp_path / "tree.nwk"
    audit = tmp_path / "audit.jsonl"
    previous = {
        tree: b"(A:1,B:1);",
        tmp_path / "tree.all.tsv": b"old groups\n",
        tmp_path / "tree.sampled.tsv": b"old sample\n",
    }
    for path, data in previous.items():
        path.write_bytes(data)

    if failure == "write":

        def fail_write(*args, **kwargs):
            raise OSError("injected tree write failure")

        monkeypatch.setattr("nwkit.tree_outputs.write_tree", fail_write)
    else:
        replace = output_transaction.replace_output

        def fail_install(source, target):
            if target == str(tree.resolve()):
                raise OSError("injected tree install failure")
            replace(source, target)

        monkeypatch.setattr(output_transaction, "replace_output", fail_install)
    args = ["skim", "-i", str(tree), "-o", str(tree), "--seed", "1"]
    with pytest.raises(OSError, match=f"injected tree {failure} failure"):
        main([*args, "--output-groupfile", "yes", "--audit", str(audit)])
    assert {path: path.read_bytes() for path in previous} == previous
    record = json.loads(audit.read_text())
    assert record["status"] == "error"
    assert record["error"]["type"] == "OSError"
    assert {row["path"] for row in record["planned_outputs"]} == {
        str(path.resolve()) for path in previous
    }
    assert record["outputs"] == []


@pytest.mark.parametrize("failure", ["stdout", "wrapped", "after_commit"])
def test_audit_sample_stdout_error(tmp_path, monkeypatch, failure):
    from nwkit.sample import sample_main

    report = tmp_path / "sample.tsv"
    audit = tmp_path / "audit.jsonl"
    args = ["sample", "-i", "(A:1,B:2);", "--n", "1", "-o", "-"]
    args += ["--report", str(report), "--audit", str(audit)]
    main(args)
    previous = report.read_bytes()

    # In both cases the report ends up with identical bytes on a new inode.
    # Only an error after the transaction leaves a committed report.
    class Output(io.StringIO):
        def write(self, text):
            size = super().write(text)
            if failure != "after_commit":
                raise BrokenPipeError("closed consumer")
            return size

    def wrap_stream_error(args):
        try:
            sample_main(args)
        except BrokenPipeError as exc:
            raise BrokenPipeError("wrapped: closed consumer") from exc

    def fail_after_commit(args):
        sample_main(args)
        raise BrokenPipeError("closed consumer")

    stream = Output()
    monkeypatch.setattr(sys, "stdout", stream)
    if failure == "wrapped":
        monkeypatch.setattr("nwkit.sample.sample_main", wrap_stream_error)
    elif failure == "after_commit":
        monkeypatch.setattr("nwkit.sample.sample_main", fail_after_commit)
    with pytest.raises(BrokenPipeError, match="closed consumer") as error:
        main(args)
    assert report.read_bytes() == previous
    success, failed = map(json.loads, audit.read_text().splitlines())
    assert failed["status"] == "error"
    assert failed["error"] == {"type": "BrokenPipeError", "message": str(error.value)}
    assert failed["planned_outputs"] == success["planned_outputs"]
    assert failed["outputs"] == (
        success["outputs"] if failure == "after_commit" else []
    )
    attempted = stream.getvalue().encode()
    assert attempted.endswith(b";\n")
    assert failed["stdout"] == {
        "bytes": len(attempted),
        "sha256": hashlib.sha256(attempted).hexdigest(),
    }


def test_audit_sample_backup_cleanup_error(tmp_path, monkeypatch):
    tree = tmp_path / "tree.nwk"
    report = tmp_path / "sample.tsv"
    audit = tmp_path / "audit.jsonl"
    args = ["sample", "-i", "(A:1,B:2);", "--n", "1", "-o", str(tree)]
    args += ["--report", str(report), "--audit", str(audit)]
    main(args)
    previous = {path: (path.stat(), path.read_bytes()) for path in (tree, report)}
    remove = os.remove

    def fail_cleanup(path):
        if ".backup." in os.path.basename(path):
            raise OSError("backup cleanup failed")
        remove(path)

    monkeypatch.setattr(os, "remove", fail_cleanup)
    with pytest.raises(OSError, match="backup cleanup failed"):
        main(args)
    for path, (original, content) in previous.items():
        assert not os.path.samestat(original, path.stat())
        assert path.read_bytes() == content
    success, failed = map(json.loads, audit.read_text().splitlines())
    assert failed["status"] == "error"
    assert failed["error"] == {"type": "OSError", "message": "backup cleanup failed"}
    assert failed["planned_outputs"] == success["planned_outputs"]
    assert {row["path"] for row in success["outputs"]} == {
        str(path.resolve()) for path in previous
    }
    assert failed["outputs"] == success["outputs"]


@pytest.mark.parametrize(
    ("args", "role", "data"),
    [
        (["info"], "--infile", "(A,B);"),
        (["printlabel"], "--infile", "(A,B);"),
        (["dist", "-i", "(A,B);", "-d", "RF"], "--infile2", "(A,B);"),
        (["consensus", "-i", "(A,B);"], "--weight-tsv", "weight\n2\n"),
        (["mcmctree", "-i", "(A,B);"], "--posterior", "Gen\tt_n3\n1\t2\n"),
    ],
    ids=["info", "printlabel", "dist", "consensus", "mcmctree"],
)
def test_staged_output_preserves_input(tmp_path, linked_parent, args, role, data):
    source = tmp_path / "input"
    source.write_text(data)
    with pytest.raises(ValueError, match=f"must not overwrite input {role}"):
        main([*args, role, str(source), "-o", str(linked_parent / source.name)])
    assert source.read_text() == data


@pytest.mark.parametrize("command", ["mcmctree-tree", "mcmctree"])
def test_mcmctree_staged_report(tmp_path, linked_parent, command):
    source = tmp_path / "fossils.tsv"
    source.write_text(
        "fossil_id\tfossil_taxon\tminimum_age_ma\tplacement\tclade\n"
        "1\tFossil\t12.5\tcrown\tTestaceae\n"
    )
    tree = tmp_path / "tree"
    report = tmp_path / "report"
    audit = tmp_path / "audit.jsonl"
    args = [
        command,
        "-i",
        "((A_a,B_b)Testaceae,C_c);",
        "--angiocal",
        "v1.0",
        "--angiocal-file",
        str(source),
        "--angiocal-taxonomy",
        "no",
        "-o",
        str(linked_parent / tree.name),
        "--report",
        str(linked_parent / report.name),
    ]
    report.write_bytes(b"{}\n")
    with pytest.raises(ValueError, match="Output paths must be distinct"):
        main([*args, "--audit", str(report)])
    assert report.read_bytes() == b"{}\n"
    assert not tree.exists()

    options = [*args, "--audit", str(audit)]
    main(options)
    record = json.loads(audit.read_text())
    assert record["argv"] == options
    for key in ("planned_outputs", "outputs"):
        assert {row["argument"]: row["path"] for row in record[key]} == {
            "outfile": str(tree.resolve()),
            "report": str(report.resolve()),
        }
    assert {row["argument"]: row["sha256"] for row in record["outputs"]} == {
        "outfile": _sha256(tree),
        "report": _sha256(report),
    }

    previous = tree.read_bytes(), report.read_bytes()
    with pytest.raises(ValueError, match="branch lengths must be finite"):
        main([*options, "-i", "(A:nan,B:1);"])
    assert (tree.read_bytes(), report.read_bytes()) == previous
    failed = json.loads(audit.read_text().splitlines()[1])
    assert failed["status"] == "error"
    assert failed["planned_outputs"] == record["planned_outputs"]
    assert failed["outputs"] == []

    with pytest.raises(ValueError, match="No AngioCal constraints"):
        main([*options, "-i", "((A_a,B_b),C_c);"])
    assert tree.read_bytes() == previous[0]
    assert b"skipped" in report.read_bytes()
    excluded = json.loads(audit.read_text().splitlines()[2])
    assert excluded["status"] == "error"
    assert excluded["planned_outputs"] == record["planned_outputs"]
    (diagnostic,) = excluded["outputs"]
    assert diagnostic["argument"] == "report"
    assert diagnostic["sha256"] == _sha256(report)


@pytest.mark.parametrize(
    "command",
    [
        "info",
        "printlabel",
        "dist",
        "nwk2table",
        "cladefreq",
        "consensus",
        "mcmctree-tree",
        "mcmctree",
    ],
)
@pytest.mark.parametrize("via_link", [False, True])
def test_audit_atomic_outfile_replacement(
    tmp_path, table_home, monkeypatch, command, linked_parent, via_link
):
    audit = tmp_path / "audit.jsonl"
    directory = table_home if command in {"nwk2table", "cladefreq"} else tmp_path / "~"
    report = (tmp_path if via_link else directory) / "report"
    outfile = str(linked_parent / "report") if via_link else "~/report"
    report.write_bytes(b"previous\n")
    tree = "((A,B),(C,D));"
    args = [command, "-o", outfile, "--audit", str(audit)]
    if command == "dist":
        args += ["-i2", tree, "--metric", "rf"]
    if command in {"mcmctree-tree", "mcmctree"}:
        args += ["--left-species", "A", "--right-species", "B", "--lower-bound", "1"]

    main([*args, "-i", tree])
    written = report.read_bytes()
    assert written != b"previous\n"
    with pytest.raises(ValueError, match="branch lengths must be finite") as invalid:
        main([*args, "-i", "(A:nan,B:1);"])
    assert report.read_bytes() == written

    def fail_replace(source, target):
        raise OSError("injected replacement failure")

    monkeypatch.setattr("nwkit.output_transaction.replace_output", fail_replace)
    with pytest.raises(OSError, match="injected replacement failure") as failed:
        main([*args, "-i", tree])
    assert report.read_bytes() == written

    success, bad_input, bad_write = map(json.loads, audit.read_text().splitlines())
    assert success["status"] == "ok"
    assert success["argv"] == [*args, "-i", tree]
    (planned,) = success["planned_outputs"]
    assert planned["path"] == str(report.resolve())
    digest = {"sha256": _sha256(report), "bytes": len(written)}
    assert success["outputs"] == [{**planned, "type": "file", **digest}]
    for record, error in ((bad_input, invalid.value), (bad_write, failed.value)):
        assert record["status"] == "error"
        assert record["error"] == {"type": type(error).__name__, "message": str(error)}
        assert record["planned_outputs"] == [planned]
        assert record["outputs"] == []


@pytest.mark.parametrize(
    "args",
    [
        ["drop"],
        ["sanitize"],
        ["mark", "--insert-text", "tag"],
        ["label"],
        ["rename", "--pattern", "A", "--replacement", "X"],
        ["prune", "-p", "C"],
        ["rescale", "--factor", "2"],
        ["nhx2nwk"],
        ["subtree", "--leaves", "A,B"],
        ["collapse", "--max-dist", "0.5"],
        ["shuffle", "--seed", "1"],
        ["nj"],
        ["table2nwk"],
    ],
    ids=lambda args: args[0],
)
def test_audit_strict_tree_output(tmp_path, table_home, args):
    tables = {
        "nj": "taxon\tA\tB\nA\t0\t2\nB\t2\t0\n",
        "table2nwk": "branch_id\tparent\tname\tdist\n0\t-1\tR\t1\n1\t0\tA\t1\n2\t0\tB\t1\n",
    }
    source = tmp_path / "input"
    source.write_text(tables.get(args[0], "((A:1,B:1):1,C:1);"))
    audit = tmp_path / "audit.jsonl"
    tree = tmp_path / "~" / "tree.nwk"
    tree.write_bytes(b"previous")
    options = [*args, "-i", str(source), "-o", "~/tree.nwk", "--audit", str(audit)]
    main(options)
    written = tree.read_bytes()
    assert written != b"previous"
    with pytest.raises(AssertionError, match="missing support") as error:
        main([*options, "--outformat", "2"])

    assert not (table_home / "tree.nwk").exists()
    assert tree.read_bytes() == written
    success, failed = map(json.loads, audit.read_text().splitlines())
    assert success["status"] == "ok"
    (planned,) = success["planned_outputs"]
    assert planned["path"] == str(tree.resolve())
    digest = {"sha256": _sha256(tree), "bytes": len(written)}
    assert success["outputs"] == [{**planned, "type": "file", **digest}]
    assert failed["status"] == "error"
    assert failed["error"] == {"type": "AssertionError", "message": str(error.value)}
    assert failed["planned_outputs"] == [planned]
    assert failed["outputs"] == []


def test_audit_convert_symlink_replacement(tmp_path, monkeypatch, linked_parent):
    from nwkit.convert import convert_main

    audit = tmp_path / "audit.jsonl"
    tree = tmp_path / "tree.nwk"
    link = tmp_path / "link.nwk"
    link.symlink_to(tree)
    path = str(linked_parent / link.name)
    options = ["convert", "--outfile", path, "--audit", str(audit), "-i"]
    valid = "(A:1,B:1);"
    main([*options, valid])
    written = tree.read_bytes()
    original = tree.stat()
    with pytest.raises(ValueError, match="Duplicated leaf labels"):
        main([*options, "(A:1,A:1);"])
    assert os.path.samestat(original, tree.stat()) and tree.read_bytes() == written

    def fail_after_commit(args):
        convert_main(args)
        raise OSError("after replacement")

    monkeypatch.setattr("nwkit.convert.convert_main", fail_after_commit)
    with pytest.raises(OSError, match="after replacement"):
        main([*options, valid])
    assert not os.path.samestat(original, tree.stat())
    assert link.is_symlink() and tree.read_bytes() == written
    success, invalid, replaced = map(json.loads, audit.read_text().splitlines())
    assert success["outputs"][0]["path"] == str(tree.resolve())
    assert invalid["planned_outputs"] == success["planned_outputs"]
    assert invalid["outputs"] == []
    assert replaced["status"] == "error"
    assert replaced["outputs"] == success["outputs"]


@pytest.mark.parametrize(
    ("options", "message"),
    [
        (
            ["transfer", "-i2", "((A,C)AC,B);", "--name", "yes"],
            "Strict transfer failed",
        ),
        (["compose", "--name-source", "((A,C)AC,B);"], "Strict composition failed"),
    ],
)
@pytest.mark.parametrize("via_link", [False, True])
def test_audit_strict_tree_diagnostic_report(
    tmp_path, linked_parent, capsys, options, message, via_link
):
    audit = tmp_path / "audit.jsonl"
    report = tmp_path / "report.tsv"
    dest = linked_parent / report.name if via_link else report
    args = [*options, "-i", "((A,B),C);", "--policy", "strict"]
    args += ["--report", str(dest), "--audit", str(audit)]
    with pytest.raises(ValueError, match=message):
        main(args)
    assert capsys.readouterr().out == ""
    record = json.loads(audit.read_text())
    assert record["status"] == "error"
    (output,) = record["outputs"]
    assert output["path"] == str(report.resolve())
    assert output["argument"] == "report" and output["sha256"] == _sha256(report)

    # Repeat with an existing tree and byte-identical diagnostic report.
    tree = tmp_path / "tree.nwk"
    tree.write_bytes(b"previous tree")
    original = report.stat()
    with pytest.raises(ValueError, match=message):
        main([*args, "-o", str(tree)])
    assert tree.read_bytes() == b"previous tree"
    assert not os.path.samestat(original, report.stat())
    assert _sha256(report) == output["sha256"]
    repeated = json.loads(audit.read_text().splitlines()[1])
    assert repeated["status"] == "error"
    assert {row["argument"]: row["path"] for row in repeated["planned_outputs"]} == {
        "outfile": str(tree.resolve()),
        "report": str(report.resolve()),
    }
    assert repeated["outputs"] == [output]
    empty = {"bytes": 0, "sha256": hashlib.sha256(b"").hexdigest()}
    assert repeated["stdout"] == record["stdout"] == empty


def _audit_tsv(tmp_path, monkeypatch, command, text, source):
    audit = tmp_path / "audit.jsonl"
    tree = tmp_path / "tree.nwk"
    data = text.encode("utf-8")
    if source == "stdin":
        stream = io.StringIO(text)
        monkeypatch.setattr(sys, "stdin", stream)
        infile = "-"
    else:
        path = tmp_path / ("input.tsv.gz" if source == "gzip" else "input.tsv")
        if source == "gzip":
            data = gzip.compress(data)
        path.write_bytes(data)
        infile = str(path)

    main([command, "-i", infile, "-o", str(tree), "--audit", str(audit)])

    record = json.loads(audit.read_text())
    assert record["status"] == "ok"
    if source == "stdin":
        assert sys.stdin is stream and not stream.closed
        assert record["stdin"] == {
            "argument": "infile",
            "sha256": hashlib.sha256(data).hexdigest(),
            "bytes": len(data),
        }
    else:
        assert record["stdin"] is None
        assert record["inputs"][0]["sha256"] == hashlib.sha256(data).hexdigest()
        assert record["inputs"][0]["bytes"] == len(data)
    return record["primary_input"], tree.read_text()


@pytest.mark.parametrize("source", ["file", "stdin"])
def test_nj_audit_reads_quoted_header_after_bom(tmp_path, monkeypatch, source):
    text = '\ufeff"taxon\tids"\t"001"\t"NA"\r\n001\t0\t6\r\nNA\t6\t0\r\n'
    summary, tree = _audit_tsv(tmp_path, monkeypatch, "nj", text, source)
    assert summary == {
        "kind": "table",
        "columns": ["taxon\tids", "001", "NA"],
        "row_count": 2,
    }
    assert "001" in tree and "NA" in tree


@pytest.mark.parametrize("source", ["file", "stdin", "gzip"])
def test_table2nwk_audit_reads_logical_records(tmp_path, monkeypatch, source):
    text = (
        '\ufeff\n  \n"branch_id"\tparent\tname\t"extra\n""header"""\n'
        '0\t-1\troot\t"two\nlines"\n\n1\t0\t001\tx\n  \n2\t0\tNA\ty'
    )
    summary, tree = _audit_tsv(tmp_path, monkeypatch, "table2nwk", text, source)
    assert summary == {
        "kind": "table",
        "columns": ["branch_id", "parent", "name", 'extra\n"header"'],
        "row_count": 3,
    }
    assert "001" in tree and "NA" in tree


@pytest.mark.parametrize("source", ["file", "gzip"])
def test_table_audit_uses_tsv_even_when_input_is_valid_newick(
    tmp_path, monkeypatch, source
):
    # The columns between '[' and ']' also form a legal Newick comment.
    text = "(A,B)[\tbranch_id\tparent\tnote\nx\t0\t-1\tr\ny\t1\t0\ta\nz\t2\t0\t];\n"
    summary, _ = _audit_tsv(tmp_path, monkeypatch, "table2nwk", text, source)
    assert summary == {
        "kind": "table",
        "columns": ["(A,B)[", "branch_id", "parent", "note"],
        "row_count": 3,
    }


def test_table2nwk_audit_counts_long_quoted_fields(tmp_path, monkeypatch):
    note = "x" * 150_000
    text = f'branch_id\tparent\tnote\n0\t-1\t"{note}\nend"\n1\t0\ta\n2\t0\tb\n'
    summary, _ = _audit_tsv(tmp_path, monkeypatch, "table2nwk", text, "gzip")
    assert summary["row_count"] == 3


@pytest.mark.parametrize(
    ("command", "marked_text", "columns", "row_count"),
    [
        ("nj", 'taxon\t"A"\t"B|"\nA\t0\t6\nB\t6\t0\n', [], 0),
        ("nj", "taxon\tA\tB\nA\t0\t6\nB\t6|\t0\n", ["taxon", "A", "B"], 1),
        ("nj", "taxon\tA\tB\nA\t0\t6\n|B\t6\t0\n", ["taxon", "A", "B"], 1),
        (
            "table2nwk",
            'branch_id\tparent\tnote\n0\t-1\troot\n1\t0\t"two\nli|nes"\n2\t0\tb\n',
            ["branch_id", "parent", "note"],
            1,
        ),
    ],
    ids=["header", "unquoted-field", "record-boundary", "multiline-field"],
)
@pytest.mark.parametrize("source", ["file", "stdin"])
def test_truncated_audit_counts_only_complete_records(
    tmp_path, monkeypatch, command, marked_text, columns, row_count, source
):
    prefix, rest = marked_text.split("|")
    monkeypatch.setattr(provenance_mod, "INPUT_SUMMARY_MAX_CHARS", len(prefix))
    summary, _ = _audit_tsv(tmp_path, monkeypatch, command, prefix + rest, source)
    assert summary == {
        "kind": "table",
        "columns": columns,
        "row_count": row_count,
        "truncated": True,
    }


def test_malformed_tsv_preserves_command_error_and_audit(tmp_path, monkeypatch):
    audit = tmp_path / "audit.jsonl"
    monkeypatch.setattr(sys, "stdin", io.StringIO('taxon\tA\tB\nA\t0\t6\nB\t6\t"0'))
    with pytest.raises(ValueError, match="Malformed distance TSV on line 3") as error:
        main(["nj", "-i", "-", "--audit", str(audit)])

    record = json.loads(audit.read_text())
    assert record["status"] == "error"
    assert record["error"]["message"] == str(error.value)
    assert record["primary_input"]["row_count"] == 1


def test_bad_compression_preserves_command_error_and_audit(tmp_path):
    audit = tmp_path / "audit.jsonl"
    path = tmp_path / "nodes.tsv.gz"
    path.write_bytes(b"not a gzip stream")
    with pytest.raises(gzip.BadGzipFile) as error:
        main(["table2nwk", "-i", str(path), "--audit", str(audit)])

    record = json.loads(audit.read_text())
    assert record["status"] == "error"
    assert record["error"]["message"] == str(error.value)
    assert record["inputs"][0]["sha256"] == _sha256(path)


@pytest.mark.parametrize("command", ["cladefreq", "consensus"])
def test_protects_and_hashes_home_weights(tmp_path, table_home, command):
    tree = tmp_path / "~" / "data"
    tree.write_text("((A,B),C);")
    weights = table_home / "weights.tsv"
    weights.write_text("weight\n2\n")
    options = [command, "-i", "~/data", "--weight-tsv", "~/weights.tsv"]
    # Table paths expand ~/ while tree paths use the literal ~ directory.
    if command == "cladefreq":
        collision = "~/weights.tsv"
        outfile = "~/data"
        output = table_home / "data"
    else:
        collision = str(weights)
        outfile = "~/weights.tsv"
        output = tmp_path / "~" / "weights.tsv"

    with pytest.raises(ValueError, match="must not overwrite input --weight-tsv"):
        main([*options, "-o", collision])
    assert weights.read_text() == "weight\n2\n"

    audit = tmp_path / "audit.jsonl"
    main([*options, "-o", outfile, "--audit", str(audit)])
    record = json.loads(audit.read_text())
    assert {item["argument"]: item["sha256"] for item in record["inputs"]} == {
        "infile": _sha256(tree),
        "weight_tsv": _sha256(weights),
    }
    assert record["outputs"][0]["path"] == str(output.resolve())
    assert record["outputs"][0]["sha256"] == _sha256(output)


def test_audit_does_not_treat_non_path_option_values_as_input_files(
    monkeypatch, tmp_path
):
    infile = tmp_path / "input.nwk"
    audit = tmp_path / "audit.jsonl"
    infile.write_text("(A:1,B:1);")
    (tmp_path / "auto").write_text("not an input\n")
    monkeypatch.chdir(tmp_path)

    main(
        [
            "info",
            "-i",
            str(infile),
            "--format",
            "auto",
            "--audit",
            str(audit),
        ]
    )

    record = json.loads(audit.read_text())
    assert {item["path"] for item in record["inputs"]} == {str(infile.resolve())}


def test_audit_hashes_auxiliary_standard_input(monkeypatch, tmp_path):
    infile = tmp_path / "input.nwk"
    outfile = tmp_path / "output.nwk"
    report = tmp_path / "sample.tsv"
    audit = tmp_path / "audit.jsonl"
    infile.write_text("((A:1,B:1):1,C:1);")
    trait_text = "leaf_name\tscore\nA\t1\nB\t2\nC\t3\n"
    monkeypatch.setattr(sys, "stdin", io.StringIO(trait_text))

    main(
        [
            "sample",
            "-i",
            str(infile),
            "--trait",
            "-",
            "-n",
            "1",
            "-o",
            str(outfile),
            "--report",
            str(report),
            "--audit",
            str(audit),
        ]
    )

    record = json.loads(audit.read_text().strip())
    assert record["stdin"]["argument"] == "trait"
    assert record["stdin"]["sha256"] == hashlib.sha256(trait_text.encode()).hexdigest()
    assert record["primary_input"]["first_tree_tip_count"] == 3


@pytest.mark.integration
@pytest.mark.parametrize(
    "command, audited", [("asr", True), ("asrcompare", True), ("asrcompare", False)]
)
@pytest.mark.parametrize(
    "option, column, models, table",
    [
        ("tip-likelihoods", "state", "ER,ARD", '"leaf_name"\ta\tb\n"A"\t0.8\t0.2\n'),
        (
            "misclassification-matrix",
            "state",
            "ER,ARD",
            '"state"\ta\tb\n"a"\t0.9\t0.1\nb\t0.2\t0.8\n',
        ),
        (
            "measurement-covariance",
            "x,y",
            "MV-BM,MV-OU",
            '"leaf_name"\ttrait\tother_trait\tcovariance\n\n'
            + "".join(
                f'{tip}\t{x}\t{y}\t"{0.1 if x == y else 0.04}"\n'
                for tip in "ABCD"
                for x in "xy"
                for y in "xy"
            ),
        ),
        (
            "replicate-observations",
            "x",
            "BM,LAMBDA",
            '"leaf_name"\ttrait\tvalue\tstandard_error\n\n"A"\tx\t1\t0.2\nA\tx\t2\t0.4\n',
        ),
    ],
)
def test_asr_observation_stdin_matches_file(
    command, audited, option, column, models, table, monkeypatch, tmp_path
):
    trait = tmp_path / "traits.tsv"
    trait.write_text(
        "leaf_name\tstate\tx\ty\nA\ta\t0\t1\nB\ta\t1\t0\nC\tb\t3\t4\nD\tb\t4\t2\n"
    )
    observations = tmp_path / "observations.tsv"
    data = table.encode("utf-8-sig")
    observations.write_bytes(data)
    audit = tmp_path / "audit.jsonl"
    model = tmp_path / "model.tsv"
    args = [
        command,
        "-i",
        "[&R]((A:1,B:2):1,(C:1,D:2):1)R;",
        "--trait",
        str(trait),
        "--state-column",
        column,
    ]
    if command == "asr":
        args.extend(["--model", models.split(",")[0], "--model-out", str(model)])
    else:
        args.extend(["--models", models])

    expected = tmp_path / "expected.tsv"
    actual = tmp_path / "actual.tsv"
    main([*args, "--" + option, str(observations), "-o", str(expected)])
    read_fd, write_fd = os.pipe()
    with os.fdopen(read_fd, encoding="utf-8") as stream:
        with os.fdopen(write_fd, "wb") as writer:
            writer.write(data)
        monkeypatch.setattr(sys, "stdin", stream)
        main(
            [
                *args,
                "--" + option,
                "-",
                "-o",
                str(actual),
                *(["--audit", str(audit)] if audited else []),
            ]
        )
        assert not stream.closed

    dest = option.replace("-", "_")
    if command == "asr":
        assert actual.read_bytes() == expected.read_bytes()
        if column != "state":
            assert pd.read_csv(model, sep="\t")[dest].iloc[0] == "-"
    else:
        comparison = pd.read_csv(actual, sep="\t")
        assert list(comparison.model) == models.split(",")
        assert comparison.log_likelihood.notna().all()
        timings = ["elapsed_seconds", "shared_preparation_seconds"]
        pd.testing.assert_frame_equal(
            comparison.drop(columns=timings),
            pd.read_csv(expected, sep="\t").drop(columns=timings),
        )
    if audited:
        record = json.loads(audit.read_text())
        assert record["arguments"][dest] == "-"
        assert record["stdin"] == {
            "argument": dest,
            "sha256": hashlib.sha256(data).hexdigest(),
            "bytes": len(data),
        }
        assert record["primary_input"]["first_tree_tip_count"] == 4


@pytest.mark.parametrize("command", ["asr", "asrcompare"])
@pytest.mark.parametrize(
    "first, second",
    [
        ("--infile", "--tip-likelihoods"),
        ("--trait", "--misclassification-matrix"),
        ("--measurement-covariance", "--replicate-observations"),
    ],
)
@pytest.mark.parametrize("audited", [False, True])
def test_asr_stdin_conflict_precedes_io(
    command, first, second, audited, monkeypatch, tmp_path
):
    stream = io.StringIO("unread")
    monkeypatch.setattr(sys, "stdin", stream)
    audit = tmp_path / "audit.jsonl"
    output = tmp_path / "results.tsv"
    output.write_text("previous result")
    args = [command, "--state-column", "x", "-o", str(output)]
    if first != "--infile":
        args.extend(["-i", "(A:1,B:1);"])
    if first != "--trait":
        args.extend(["--trait", str(tmp_path / "absent.tsv")])
    if audited:
        args.extend(["--audit", str(audit)])
    with pytest.raises(ValueError, match=f"STDIN.*one input.*{first}.*{second}"):
        main([*args, first, "-", second, "-"])
    assert stream.tell() == 0
    assert output.read_text() == "previous result"
    assert not audit.exists()


@pytest.mark.parametrize("piped", ["keep_file", "infile"])
def test_prune_audit_distinguishes_keep_ids_from_tree(piped, monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    tree = "((A:1,B:1):1,葉:2);"
    ids = "\ufeffA\r\n葉\r\n\r\n葉\r\n"
    if piped == "keep_file":
        path = tmp_path / "tree.nwk"
        path.write_text(tree, encoding="utf-8")
        infile, keep = str(path), "-"
        file_role, stdin = "infile", ids
    else:
        path = tmp_path / "-"
        path.write_bytes(ids.encode("utf-8"))
        infile, keep = "-", "./-"
        file_role, stdin = "keep_file", tree
    stream = io.StringIO(stdin)
    monkeypatch.setattr(sys, "stdin", stream)
    audit = tmp_path / "audit.jsonl"
    args = ["prune", "-i", infile, "--keep-file", keep, "--audit", str(audit)]
    main(args)

    assert sys.stdin is stream and not stream.closed
    record = json.loads(audit.read_text())
    data = stdin.encode("utf-8")
    assert record["status"] == "ok"
    assert record["arguments"][piped] == "-"
    assert record["stdin"] == {
        "argument": piped,
        "sha256": hashlib.sha256(data).hexdigest(),
        "bytes": len(data),
    }
    assert {item["argument"]: item["sha256"] for item in record["inputs"]} == {
        file_role: _sha256(path)
    }
    assert record["primary_input"]["kind"] == "newick"
    assert record["primary_input"]["tree_count"] == 1
    assert record["primary_input"]["first_tree_tip_count"] == 3


@pytest.mark.parametrize("tree_args", [[], ["--infile", "-"]])
@pytest.mark.parametrize("audited", [False, True])
def test_prune_rejects_shared_stdin_before_io(
    tree_args, audited, monkeypatch, tmp_path
):
    stream = io.StringIO("(A:1,B:1);")
    monkeypatch.setattr(sys, "stdin", stream)
    audit = tmp_path / "audit.jsonl"
    output = tmp_path / "out.nwk"
    output.write_bytes(b"previous")
    args = ["prune", *tree_args, "--keep-file", "-", "-o", str(output)]
    if audited:
        args.extend(["--audit", str(audit)])
    with pytest.raises(ValueError, match="STDIN.*one input.*--infile.*--keep-file"):
        main(args)
    assert stream.tell() == 0
    assert output.read_bytes() == b"previous"
    assert not audit.exists()


@pytest.mark.parametrize("command", ["mcmctree-tree", "mcmctree"])
@pytest.mark.parametrize("prefix", ["", "\ufeff"], ids=["plain", "utf8-bom"])
def test_audit_hashes_mcmctree_posterior_stdin(
    command, prefix, monkeypatch, tmp_path, capsys
):
    posterior = prefix + "Gen\tt_n3\n1\t2\n2\t4\n"
    data = posterior.encode("utf-8")
    path = tmp_path / "mcmc.txt"
    path.write_bytes(data)
    args = [command, "-i", "(A,B);", "--posterior"]
    main([*args, str(path)])
    expected_tree = capsys.readouterr().out
    assert "age_mean=3.0" in expected_tree

    audit = tmp_path / "audit.jsonl"
    monkeypatch.setattr(sys, "stdin", io.StringIO(posterior))
    main([*args, "-", "--audit", str(audit)])

    assert capsys.readouterr().out == expected_tree
    record = json.loads(audit.read_text())
    assert record["stdin"] == {
        "argument": "posterior",
        "sha256": hashlib.sha256(data).hexdigest(),
        "bytes": len(data),
    }
    assert record["primary_input"]["kind"] == "newick"
    assert record["primary_input"]["tree_count"] == 1
    assert record["primary_input"]["first_tree_tip_count"] == 2


@pytest.mark.parametrize("command", ["mcmctree-tree", "mcmctree"])
def test_mcmctree_rejects_duplicate_stdin_before_audit(command, monkeypatch, tmp_path):
    stream = io.StringIO("(A,B);")
    monkeypatch.setattr(sys, "stdin", stream)
    audit = tmp_path / "audit.jsonl"
    outfile = tmp_path / "dated.nwk"
    with pytest.raises(ValueError, match="STDIN.*one input.*--infile.*--posterior"):
        main(
            [
                command,
                "--infile",
                "-",
                "--posterior",
                "-",
                "--outfile",
                str(outfile),
                "--audit",
                str(audit),
            ]
        )
    assert stream.tell() == 0
    assert not audit.exists()
    assert not outfile.exists()


def test_audit_records_skim_group_table_outputs(tmp_path):
    infile = tmp_path / "input.nwk"
    trait = tmp_path / "trait.tsv"
    outfile = tmp_path / "output.nwk"
    prefix = tmp_path / "groups"
    audit = tmp_path / "audit.jsonl"
    infile.write_text("((A:1,B:1):1,(C:1,D:1):1);")
    trait.write_text("leaf_name\tgroup\nA\tx\nB\tx\nC\ty\nD\ty\n")

    main(
        [
            "skim",
            "-i",
            str(infile),
            "--trait",
            str(trait),
            "--group-by",
            "group",
            "-o",
            str(outfile),
            "--group-table-prefix",
            str(prefix),
            "--audit",
            str(audit),
        ]
    )

    record = json.loads(audit.read_text().strip())
    output_paths = {item["path"] for item in record["outputs"]}
    assert str(outfile.resolve()) in output_paths
    assert str((tmp_path / "groups.all.tsv").resolve()) in output_paths
    assert str((tmp_path / "groups.sampled.tsv").resolve()) in output_paths


def test_audit_records_replicate_contrast_inputs_and_auxiliary_outputs(tmp_path):
    infile = tmp_path / "gene.nwk"
    trait = tmp_path / "expression.tsv"
    outfile = tmp_path / "contrasts.tsv"
    covariance = tmp_path / "sampling-covariance.tsv"
    summary = tmp_path / "tip-summary.tsv"
    audit = tmp_path / "audit.jsonl"
    infile.write_text("((A:1,B:1):1,C:2);")
    trait.write_text(
        "leaf_name\tsample\texpression\n"
        "A\ta1\t1\nA\ta2\t3\n"
        "B\tb1\t4\nB\tb2\t6\n"
        "C\tc1\t7\nC\tc2\t9\n"
    )

    main(
        [
            "contrast",
            "--infile",
            str(infile),
            "--trait",
            str(trait),
            "--columns",
            "expression",
            "--biological-id",
            "sample",
            "--sampling-covariance-out",
            str(covariance),
            "--tip-summary-out",
            str(summary),
            "--outfile",
            str(outfile),
            "--audit",
            str(audit),
        ]
    )

    record = json.loads(audit.read_text())
    input_paths = {item["path"] for item in record["inputs"]}
    output_paths = {item["path"] for item in record["outputs"]}
    assert input_paths == {str(infile.resolve()), str(trait.resolve())}
    assert output_paths == {
        str(outfile.resolve()),
        str(covariance.resolve()),
        str(summary.resolve()),
    }


def test_audit_records_pgls_sampling_covariance_and_random_effect_output(tmp_path):
    response = tmp_path / "response.tsv"
    predictor = tmp_path / "predictor.tsv"
    covariance = tmp_path / "sampling-covariance.tsv"
    outfile = tmp_path / "pgls.tsv"
    random_effects = tmp_path / "random-effects.tsv"
    audit = tmp_path / "audit.jsonl"
    response.write_text(
        "tree_id\tgene_clade_id\tlineage_clade_id\tevent_type\teligible\t"
        "coverage_status\tspecies_event_id\tspecies_event_taxa\t"
        "species_numerator_event_id\tspecies_denominator_event_id\ttrait\t"
        "evolution_model\tevolution_parameter_name\tevolution_parameter\t"
        "branch_length_mode\t"
        "raw_contrast\tcontrast_variance\tsampling_variance\n"
        "OG1\tg1\tl1\tspeciation\tyes\tcomplete\te1\tt1\tn1\td1\texpression\tbrownian\t\t\toriginal\t2\t1\t0.1\n"
        "OG1\tg2\tl1\tspeciation\tyes\tcomplete\te2\tt2\tn2\td2\texpression\tbrownian\t\t\toriginal\t4\t1\t0.1\n"
        "OG1\tg3\tl1\tspeciation\tyes\tcomplete\te3\tt3\tn3\td3\texpression\tbrownian\t\t\toriginal\t6\t1\t0.1\n"
    )
    predictor.write_text(
        "tree_id\tbranch_clade_id\tdescendant_taxa\tnumerator_clade_id\t"
        "denominator_clade_id\ttrait\tevolution_model\t"
        "evolution_parameter_name\tevolution_parameter\tbranch_length_mode\t"
        "raw_contrast\n"
        "species\te1\tt1\tn1\td1\tbody_size\tbrownian\t\t\toriginal\t1\n"
        "species\te2\tt2\tn2\td2\tbody_size\tbrownian\t\t\toriginal\t2\n"
        "species\te3\tt3\tn3\td3\tbody_size\tbrownian\t\t\toriginal\t3\n"
    )
    covariance.write_text(
        "tree_id\ttrait\tcontrast_id_1\tcontrast_id_2\tsampling_covariance\n"
        "OG1\texpression\tg1\tg1\t0.1\n"
        "OG1\texpression\tg1\tg2\t0\n"
        "OG1\texpression\tg1\tg3\t0\n"
        "OG1\texpression\tg2\tg2\t0.1\n"
        "OG1\texpression\tg2\tg3\t0\n"
        "OG1\texpression\tg3\tg3\t0.1\n"
    )

    main(
        [
            "regress",
            "--response-contrasts",
            str(response),
            "--predictor-contrasts",
            str(predictor),
            "--response-sampling-covariance",
            str(covariance),
            "--responses",
            "expression",
            "--predictors",
            "body_size",
            "--random-effects-out",
            str(random_effects),
            "--outfile",
            str(outfile),
            "--audit",
            str(audit),
        ]
    )

    record = json.loads(audit.read_text())
    input_paths = {item["path"] for item in record["inputs"]}
    output_paths = {item["path"] for item in record["outputs"]}
    assert input_paths == {
        str(response.resolve()),
        str(predictor.resolve()),
        str(covariance.resolve()),
    }
    assert output_paths == {str(outfile.resolve()), str(random_effects.resolve())}


def test_audit_records_compose_manifest_dependencies_and_all_roles(tmp_path):
    target = tmp_path / "target.nwk"
    source = tmp_path / "source.nwk"
    manifest = tmp_path / "compose.json"
    outfile = tmp_path / "output.nwk"
    audit = tmp_path / "audit.jsonl"
    target.write_text("((A:1,B:1):1,C:1);")
    source.write_text("((A:1,B:1)AB:1,C:1);")
    manifest.write_text(json.dumps({"name": "source.nwk", "support": "source.nwk"}))
    main(
        [
            "compose",
            "-i",
            str(target),
            "--manifest",
            str(manifest),
            "-o",
            str(outfile),
            "--audit",
            str(audit),
        ]
    )
    record = json.loads(audit.read_text().strip())
    source_record = next(
        item for item in record["inputs"] if item["path"] == str(source.resolve())
    )
    assert source_record["arguments"] == ["manifest:name", "manifest:support"]


def test_audit_records_draw_tip_image_manifest_and_assets(tmp_path):
    Image = pytest.importorskip("PIL.Image")
    infile = tmp_path / "input.nwk"
    image = tmp_path / "tip.png"
    manifest = tmp_path / "manifest.tsv"
    outfile = tmp_path / "tree.svg"
    audit = tmp_path / "audit.jsonl"
    infile.write_text("(A:1,B:1);")
    Image.new("RGBA", (8, 8), (40, 120, 200, 255)).save(image)
    manifest.write_text("leaf_name\tlocal_path\nA\ttip.png\nB\ttip.png\n")

    main(
        [
            "draw",
            "-i",
            str(infile),
            "-o",
            str(outfile),
            "--species-overlap-node-plot",
            "no",
            "--tip-image-manifest",
            str(manifest),
            "--audit",
            str(audit),
        ]
    )

    record = json.loads(audit.read_text().strip())
    records_by_path = {item["path"]: item for item in record["inputs"]}
    assert records_by_path[str(manifest.resolve())]["argument"] == "tip_image_manifest"
    assert records_by_path[str(image.resolve())]["arguments"] == [
        "tip_image_manifest:asset"
    ]


def test_audit_records_densitree_tree_collection(tmp_path):
    infile = tmp_path / "reference.nwk"
    samples = tmp_path / "posterior.trees"
    outfile = tmp_path / "densitree.svg"
    audit = tmp_path / "audit.jsonl"
    infile.write_text("((A:1,B:1):1,(C:1,D:1):1);")
    samples.write_text("((A:1,B:1):1,(C:1,D:1):1);\n((A:1,C:1):1,(B:1,D:1):1);\n")

    main(
        [
            "draw",
            "-i",
            str(infile),
            "-o",
            str(outfile),
            "--species-overlap-node-plot",
            "no",
            "--densitree-trees",
            str(samples),
            "--densitree",
            "all",
            "--audit",
            str(audit),
        ]
    )

    record = json.loads(audit.read_text().strip())
    records_by_path = {item["path"]: item for item in record["inputs"]}
    assert records_by_path[str(samples.resolve())]["argument"] == "densitree_trees"


def test_stderr_capture_is_bounded():
    writer = _TeeTextWriter(io.StringIO(), capture=True, max_lines=3, max_line_chars=10)
    writer.write("warning one\nline two\nline three\nline four\n")
    assert writer.captured_lines == ["warning on", "line two", "line three"]
    assert writer.warning_lines == ["warning on"]
    writer.write("final warning")
    assert writer.captured_warning_lines == ["warning on", "final warn"]


def test_audit_path_cannot_overwrite_primary_output(tmp_path):
    infile = tmp_path / "input.nwk"
    output = tmp_path / "same.out"
    infile.write_text("(A:1,B:1);")
    with pytest.raises(ValueError, match="Output paths must be distinct"):
        main(["label", "-i", str(infile), "-o", str(output), "--audit", str(output)])


def test_audit_path_cannot_modify_an_input_file(tmp_path):
    infile = tmp_path / "input.nwk"
    outfile = tmp_path / "output.nwk"
    original = "(A:1,B:1);"
    infile.write_text(original)
    infile.chmod(0o640)

    with pytest.raises(ValueError, match="distinct from input"):
        main(
            [
                "label",
                "-i",
                str(infile),
                "-o",
                str(outfile),
                "--audit",
                str(infile),
            ]
        )

    assert infile.read_text() == original
    if os.name != "nt":
        assert stat.S_IMODE(infile.stat().st_mode) == 0o640
    assert not outfile.exists()


def test_asrcompare_audit_hashes_auxiliary_model_inputs(tmp_path):
    trait = tmp_path / "traits.tsv"
    matrix = tmp_path / "q.tsv"
    output = tmp_path / "comparison.tsv"
    audit = tmp_path / "audit.jsonl"
    trait.write_text("leaf_name\tx\nA\ta\nB\ta\nC\tb\nD\tb\nE\ta\n")
    matrix.write_text("state\ta\tb\na\t0\t0.2\nb\t0.3\t0\n")

    main(
        [
            "asrcompare",
            "-i",
            "[&R](A:1,B:1,C:1,D:1,E:1)R;",
            "--trait",
            str(trait),
            "--state-column",
            "x",
            "--models",
            "CUSTOM",
            "--rate-matrix",
            str(matrix),
            "-o",
            str(output),
            "--audit",
            str(audit),
        ]
    )

    record = json.loads(audit.read_text())
    records = {item["path"]: item for item in record["inputs"]}
    assert records[str(matrix.resolve())]["argument"] == "rate_matrix"
    assert records[str(matrix.resolve())]["sha256"] == _sha256(matrix)


def test_asrcompare_audit_cannot_modify_auxiliary_model_input(tmp_path):
    trait = tmp_path / "traits.tsv"
    matrix = tmp_path / "q.tsv"
    output = tmp_path / "comparison.tsv"
    trait.write_text("leaf_name\tx\nA\ta\nB\ta\nC\tb\nD\tb\nE\ta\n")
    original = "state\ta\tb\na\t0\t0.2\nb\t0.3\t0\n"
    matrix.write_text(original)
    matrix.chmod(0o640)

    with pytest.raises(ValueError, match="distinct from input"):
        main(
            [
                "asrcompare",
                "-i",
                "[&R](A:1,B:1,C:1,D:1,E:1)R;",
                "--trait",
                str(trait),
                "--state-column",
                "x",
                "--models",
                "CUSTOM",
                "--rate-matrix",
                str(matrix),
                "-o",
                str(output),
                "--audit",
                str(matrix),
            ]
        )

    assert matrix.read_text() == original
    if os.name != "nt":
        assert stat.S_IMODE(matrix.stat().st_mode) == 0o640
    assert not output.exists()


def test_transition_graph_keywords_are_not_audit_input_paths():
    candidates = _declared_input_path_candidates(Namespace(transition_graph="ordered"))
    assert candidates == []


def test_audit_path_cannot_create_a_declared_missing_input(tmp_path):
    missing_infile = tmp_path / "future-input.nwk"

    with pytest.raises(ValueError, match="distinct from input"):
        main(
            [
                "info",
                "-i",
                str(missing_infile),
                "--audit",
                str(missing_infile),
            ]
        )

    assert not missing_infile.exists()


def test_missing_input_audit_collision_respects_case_insensitive_filesystems(
    monkeypatch,
    tmp_path,
):
    monkeypatch.setattr(
        "nwkit.file_paths._filesystem_is_case_insensitive",
        lambda path: True,
    )
    missing_infile = tmp_path / "Future-Input.nwk"
    audit = tmp_path / "future-input.nwk"

    with pytest.raises(ValueError, match="distinct from input"):
        main(
            [
                "info",
                "-i",
                str(missing_infile),
                "--audit",
                str(audit),
            ]
        )

    assert not audit.exists()


def test_audit_hard_link_cannot_modify_an_input_file(tmp_path):
    infile = tmp_path / "input.nwk"
    audit_link = tmp_path / "audit.jsonl"
    outfile = tmp_path / "output.nwk"
    original = "(A:1,B:1);"
    infile.write_text(original)
    infile.chmod(0o640)
    os.link(infile, audit_link)

    with pytest.raises(ValueError, match="distinct from input"):
        main(
            [
                "label",
                "-i",
                str(infile),
                "-o",
                str(outfile),
                "--audit",
                str(audit_link),
            ]
        )

    assert infile.read_text() == original
    if os.name != "nt":
        assert stat.S_IMODE(infile.stat().st_mode) == 0o640
    assert not outfile.exists()


def test_audit_path_cannot_modify_draw_manifest_asset(tmp_path):
    infile = tmp_path / "input.nwk"
    manifest = tmp_path / "manifest.tsv"
    asset = tmp_path / "tip.svg"
    outfile = tmp_path / "output.svg"
    infile.write_text("(A:1,B:1);")
    asset.write_text('<svg xmlns="http://www.w3.org/2000/svg"/>')
    asset.chmod(0o640)
    original_asset = asset.read_bytes()
    manifest.write_text("leaf_name\tlocal_path\nA\ttip.svg\n")

    with pytest.raises(ValueError, match="distinct from input"):
        main(
            [
                "draw",
                "-i",
                str(infile),
                "-o",
                str(outfile),
                "--species-overlap-node-plot",
                "no",
                "--tip-image-manifest",
                str(manifest),
                "--audit",
                str(asset),
            ]
        )

    assert asset.read_bytes() == original_asset
    if os.name != "nt":
        assert stat.S_IMODE(asset.stat().st_mode) == 0o640
    assert not outfile.exists()


def test_audit_snapshots_input_before_in_place_output(tmp_path):
    tree_path = tmp_path / "tree.nwk"
    audit = tmp_path / "audit.jsonl"
    original = "((A:1,B:1):1,C:1);"
    tree_path.write_text(original)
    original_digest = hashlib.sha256(original.encode()).hexdigest()

    main(
        [
            "label",
            "-i",
            str(tree_path),
            "-o",
            str(tree_path),
            "--target",
            "intnode",
            "--audit",
            str(audit),
        ]
    )

    record = json.loads(audit.read_text())
    input_record = next(
        item for item in record["inputs"] if item["path"] == str(tree_path.resolve())
    )
    output_record = next(
        item for item in record["outputs"] if item["path"] == str(tree_path.resolve())
    )
    assert input_record["sha256"] == original_digest
    assert output_record["sha256"] == _sha256(tree_path)
    assert output_record["sha256"] != original_digest


@pytest.mark.skipif(
    os.name == "nt",
    reason="POSIX file modes are unavailable on Windows",
)
def test_new_audit_file_is_private(tmp_path):
    infile = tmp_path / "input.nwk"
    audit = tmp_path / "audit.jsonl"
    infile.write_text("(A:1,B:1);")

    main(["info", "-i", str(infile), "--audit", str(audit)])

    assert stat.S_IMODE(audit.stat().st_mode) == 0o600


@pytest.mark.skipif(
    os.name == "nt",
    reason="POSIX file modes are unavailable on Windows",
)
def test_existing_audit_permissions_are_tightened(tmp_path):
    infile = tmp_path / "input.nwk"
    audit = tmp_path / "audit.jsonl"
    infile.write_text("(A:1,B:1);")
    audit.write_text('{"existing": true}\n')
    audit.chmod(0o666)

    main(["info", "-i", str(infile), "--audit", str(audit)])

    assert stat.S_IMODE(audit.stat().st_mode) == 0o600
    assert len(audit.read_text().splitlines()) == 2


def test_audit_symlink_is_rejected_before_handler_runs(tmp_path):
    infile = tmp_path / "input.nwk"
    outfile = tmp_path / "output.nwk"
    audit_target = tmp_path / "audit-target.jsonl"
    audit_link = tmp_path / "audit.jsonl"
    infile.write_text("(A:1,B:1);")
    audit_target.write_text("unchanged\n")
    audit_link.symlink_to(audit_target)

    with pytest.raises(ValueError, match="symbolic link"):
        main(
            [
                "label",
                "-i",
                str(infile),
                "-o",
                str(outfile),
                "--audit",
                str(audit_link),
            ]
        )

    assert not outfile.exists()
    assert audit_target.read_text() == "unchanged\n"


def test_audit_directory_is_rejected_before_handler_runs(tmp_path):
    infile = tmp_path / "input.nwk"
    outfile = tmp_path / "output.nwk"
    audit_dir = tmp_path / "audit"
    infile.write_text("(A:1,B:1);")
    audit_dir.mkdir()

    with pytest.raises(ValueError, match="regular file"):
        main(
            [
                "label",
                "-i",
                str(infile),
                "-o",
                str(outfile),
                "--audit",
                str(audit_dir),
            ]
        )

    assert not outfile.exists()


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="FIFOs are not available")
def test_audit_directory_hash_rejects_fifo_without_opening_it(tmp_path):
    output_dir = tmp_path / "output"
    output_dir.mkdir()
    fifo_path = output_dir / "blocking.fifo"
    os.mkfifo(fifo_path)

    with pytest.raises(ValueError, match="only supports regular files"):
        provenance_mod._sha256_directory(output_dir)


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="FIFOs are not available")
def test_audit_rejects_declared_fifo_input_before_handler_runs(tmp_path):
    fifo_path = tmp_path / "input.fifo"
    audit = tmp_path / "audit.jsonl"
    os.mkfifo(fifo_path)
    handler_called = False

    def handler(args):
        nonlocal handler_called
        handler_called = True

    with pytest.raises(ValueError, match="regular files"):
        provenance_mod.run_with_audit(
            args=Namespace(
                command="test",
                audit=str(audit),
                infile=str(fifo_path),
            ),
            argv=["test"],
            handler=handler,
        )

    assert handler_called is False
    assert not audit.exists()


def test_requested_audit_write_failure_is_not_silenced(monkeypatch, tmp_path):
    infile = tmp_path / "input.nwk"
    audit = tmp_path / "audit.jsonl"
    infile.write_text("(A:1,B:1);")

    def fail_write(path, record):
        raise OSError("audit disk failed")

    monkeypatch.setattr(provenance_mod, "_write_audit", fail_write)
    with pytest.raises(OSError, match="audit disk failed"):
        main(["info", "-i", str(infile), "--audit", str(audit)])


def test_audit_failure_does_not_mask_original_handler_error(
    monkeypatch, tmp_path, capsys
):
    audit = tmp_path / "audit.jsonl"
    args = Namespace(command="test", audit=str(audit), infile=None)

    def fail_handler(parsed_args):
        raise ValueError("original handler failure")

    def fail_write(path, record):
        raise OSError("audit disk failed")

    monkeypatch.setattr(provenance_mod, "_write_audit", fail_write)

    with pytest.raises(ValueError, match="original handler failure"):
        provenance_mod.run_with_audit(
            args=args,
            argv=["test"],
            handler=fail_handler,
        )

    assert "audit disk failed" in capsys.readouterr().err


@pytest.mark.parametrize("prefix", ["", "\ufeff"])
def test_audit_spools_standard_input_with_bounded_reads(monkeypatch, tmp_path, prefix):
    class GuardedInput(io.StringIO):
        def read(self, size=-1):
            assert size > 0
            return super().read(size)

    infile = tmp_path / "input.nwk"
    outfile = tmp_path / "output.nwk"
    report = tmp_path / "report.tsv"
    audit = tmp_path / "audit.jsonl"
    infile.write_text("((A:1,B:1):1,C:1);")
    trait_text = prefix + "leaf_name\tscore\nA\t1\nB\t2\nC\t3\n"
    monkeypatch.setattr(sys, "stdin", GuardedInput(trait_text))

    main(
        [
            "sample",
            "-i",
            str(infile),
            "--trait",
            "-",
            "-n",
            "1",
            "-o",
            str(outfile),
            "--report",
            str(report),
            "--audit",
            str(audit),
        ]
    )

    record = json.loads(audit.read_text())
    assert record["stdin"]["bytes"] == len(trait_text.encode())
    assert record["stdin"]["sha256"] == hashlib.sha256(trait_text.encode()).hexdigest()


@pytest.mark.parametrize(
    "derived_name", ["manifest.tsv", "ATTRIBUTION.md", "unmatched.tsv"]
)
def test_audit_rejects_image_derived_output_collisions(tmp_path, derived_name):
    infile = tmp_path / "input.nwk"
    out_dir = tmp_path / "images"
    infile.write_text("(A:1,B:1);")

    with pytest.raises(ValueError, match="Output paths must be distinct"):
        main(
            [
                "image",
                "-i",
                str(infile),
                "--out-dir",
                str(out_dir),
                "--audit",
                str(out_dir / derived_name),
            ]
        )

    assert not out_dir.exists()


def test_audit_rejects_path_nested_under_image_output_directory(tmp_path):
    infile = tmp_path / "input.nwk"
    out_dir = tmp_path / "images"
    infile.write_text("(A:1,B:1);")

    with pytest.raises(ValueError, match="must not be inside output directory"):
        main(
            [
                "image",
                "-i",
                str(infile),
                "--out-dir",
                str(out_dir),
                "--audit",
                str(out_dir / "audit.jsonl"),
            ]
        )

    assert not out_dir.exists()


@pytest.mark.parametrize(
    ("argv", "role"),
    [
        (["ksrate"], "--ks-tsv"),
        (["ksrate", "--ks-tsv", "other"], "--trios-out"),
        (["wgd-count"], "--counts"),
        (["wgd-count", "--counts", "other"], "--detection-tsv"),
        (["wgd-count", "--counts", "other"], "--rate-groups-tsv"),
        (["wgd-count", "--counts", "other"], "--fixed-events-tsv"),
        (["wgd-count", "--counts", "other"], "--bootstrap-checkpoint"),
        (["wgd-count", "--counts", "other"], "--fit-checkpoint"),
        (["wgd-tree", "--species-tree", "(A,B);"], "--count-model"),
        (
            [
                "shift",
                "--trait",
                "other",
                "--state-column",
                "x",
                "--model-out",
                "new.json",
            ],
            "--resume-model",
        ),
    ],
)
def test_audit_cannot_append_to_analysis_files(tmp_path, argv, role):
    existing = tmp_path / "analysis"
    existing.write_bytes(b"original content")
    with pytest.raises(ValueError, match="distinct"):
        main([*argv, "-i", "(A,B);", role, str(existing), "--audit", str(existing)])
    assert existing.read_bytes() == b"original content"


@pytest.mark.parametrize("suffix", ["", "-journal", "-wal", "-shm"])
def test_wgd_bootstrap_progress_is_protected_from_audit(tmp_path, suffix):
    checkpoint = tmp_path / "bootstrap.json"
    progress = tmp_path / ("bootstrap.json.partial.sqlite3" + suffix)
    progress.write_bytes(b"prior")
    with pytest.raises(ValueError, match="distinct"):
        main(
            [
                "wgd-count",
                "--counts",
                "unused",
                "--bootstrap-checkpoint",
                str(checkpoint),
                "--audit",
                str(progress),
            ]
        )
    assert progress.read_bytes() == b"prior"


def test_audited_duplicate_stdin_fails_before_reading(tmp_path):
    audit = tmp_path / "audit.jsonl"
    with pytest.raises(ValueError, match="STDIN.*one input"):
        main(
            [
                "wgd-count",
                "-i",
                "(A,B);",
                "--counts",
                "-",
                "--fixed-events-tsv",
                "-",
                "--audit",
                str(audit),
            ]
        )
    assert not audit.exists()


@pytest.mark.parametrize(
    "backbone", ["ncbi", "ncbi_apgiv", "ncbi_apgv", "vertlife", "user", "ncbi_user"]
)
def test_constraint_stdin_belongs_to_the_selected_backbone(backbone):
    from nwkit.cli import parser
    from nwkit.conventions import get_stdin_input_options

    args = parser.parse_args(
        ["constrain", "--backbone", backbone, "--species-list", "-"]
    )
    roles = {dest for dest, _ in get_stdin_input_options(args)}
    assert roles == (
        {"species_list", "infile"} if backbone.endswith("user") else {"species_list"}
    )


def test_audit_cannot_create_generax_workdir(tmp_path):
    workdir = tmp_path / "work"
    with pytest.raises(ValueError, match="inside output directory.*--workdir"):
        main(
            [
                "gene-tree-search",
                "-i",
                "(a,b);",
                "--species-tree",
                "(a,b);",
                "--workdir",
                str(workdir),
                "--audit",
                str(workdir / "audit.jsonl"),
            ]
        )
    assert not workdir.exists()

"""Real regress-scan command, TSV, audit and publication contracts."""

import hashlib
import io
import json
import os
import subprocess
import sys

import pandas as pd
import pytest

from nwkit import output_transaction
from nwkit.cli import main
from nwkit.regression_scan import regress_scan
from tests.test_regression_scan import TREE, example

pytestmark = pytest.mark.integration


def inputs(tmp_path):
    tree = tmp_path / "tree.nwk"
    data = tmp_path / "data.tsv"
    tree.write_text("\ufeff[&R]" + TREE, encoding="utf-8")
    example()[1].iloc[::-1].to_csv(data, sep="\t", index=False, encoding="utf-8-sig")
    return [
        "regress-scan",
        "--tree",
        str(tree),
        "--data",
        str(data),
        "--responses",
        "y,z",
        "--foreground",
        "fg",
        "--covariates",
        "x",
        "--evolution-model",
        "brownian",
        "--replicates",
        "99",
        "--seed",
        "17",
    ]


def bundle(tmp_path):
    return {
        "outfile": tmp_path / "summary.tsv",
        "components-out": tmp_path / "components.tsv",
        "clades-out": tmp_path / "clades.tsv",
    }


def options(paths):
    return [item for name, path in paths.items() for item in ("--" + name, str(path))]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_cli_defaults_and_explicit_minimum_of_five(tmp_path, capsys):
    args = inputs(tmp_path)
    i = args.index("--replicates")
    assert main(args[:i] + args[i + 2 :]) == 0
    summary = pd.read_csv(io.StringIO(capsys.readouterr().out), sep="\t")
    assert (summary.replicates == 9999).all() and (summary.pool_size == 10000).all()
    assert (summary.support_sizes == "2,3,4").all()
    assert (summary.adjustment == "by").all()
    assert (summary.p_by >= summary.p_bh).all()
    assert not any(col.startswith("pc_") for col in summary)
    details = tmp_path / "components.tsv"
    args[args.index("--foreground") + 1] = "stratum"
    assert (
        main(
            [
                *args,
                "--min-support",
                "5",
                "--components-out",
                str(details),
            ]
        )
        == 0
    )
    result = pd.read_csv(io.StringIO(capsys.readouterr().out), sep="\t")
    assert (result.support_sizes == "5,6").all()
    assert pd.read_csv(details, sep="\t").k.tolist() == [5, 6] * 4


@pytest.mark.parametrize("column", ["fg", "stratum"])
@pytest.mark.parametrize("token", ["1e-500", "0.999999999999999999999999999999"])
def test_cli_rejects_nonbinary_decimal_before_rounding(tmp_path, column, token):
    args = inputs(tmp_path)
    data = example()[1].astype(str)
    data.at[0, column] = token
    data.to_csv(tmp_path / "data.tsv", sep="\t", index=False)
    files = bundle(tmp_path)
    with pytest.raises(ValueError, match=column):
        main([*args, "--strata", "stratum", *options(files)])
    assert not any(path.exists() for path in files.values())


@pytest.mark.parametrize("method", [None, "hybrid"])
def test_partial_conjunction_console_summary_audit_and_failure(tmp_path, method):
    args = inputs(tmp_path)
    files = bundle(tmp_path)
    audit = tmp_path / "scan.jsonl"
    tree, frame = example()
    frame["y"] += 50 * frame.fg
    frame.to_csv(tmp_path / "data.tsv", sep="\t", index=False)
    command = [
        sys.executable,
        "-m",
        "nwkit",
        *args,
        "--null-model",
        "parametric-bootstrap",
        "--support-sizes",
        "2",
        "--partial-conjunction",
        "3",
        *(["--partial-method", method] if method else []),
        "--planned-responses",
        "7",
        "--adjustment",
        "bh",
        "--audit",
        str(audit),
        *options(files),
    ]
    run = subprocess.run(command, capture_output=True, text=True, check=True)
    assert run.stdout == ""
    expected = regress_scan(
        tree,
        frame,
        responses="y,z",
        foreground="fg",
        covariates="x",
        null_model="parametric-bootstrap",
        support_sizes=[2],
        partial_conjunction=3,
        partial_method=method,
        planned_responses=7,
        adjustment="bh",
        replicates=99,
        seed=17,
    )
    before = {p: p.read_bytes() for p in files.values()}
    for path, table in zip(
        files.values(),
        (expected.summary, expected.components, expected.clades),
        strict=True,
    ):
        assert (
            before[path]
            == table.to_csv(index=False, sep="\t", lineterminator="\n").encode()
        )
    assert expected.summary.pc_reject.tolist() == [True, False]
    assert (expected.summary.pc_method == (method or "bonferroni")).all()
    assert expected.summary.pc_p.iloc[0] < 1e-6
    assert all(
        not table.filter(regex="^pc_").columns.size
        for table in (expected.components, expected.clades)
    )
    record = json.loads(audit.read_text())
    assert record["arguments"]["partial_conjunction"] == 3
    assert record["arguments"]["min_support"] == 2
    assert record["status"] == "ok"
    invalid = subprocess.run(
        [*command, "--mode", "branch-change"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert invalid.returncode == 2 and not invalid.stdout
    assert "clade-effect" in invalid.stderr and "Traceback" not in invalid.stderr
    assert before == {p: p.read_bytes() for p in files.values()}
    failed = json.loads(audit.read_text().splitlines()[-1])
    assert failed["status"] == "error" and failed["outputs"] == []


@pytest.mark.parametrize("method", ["bonferroni", "hybrid"])
def test_cli_requires_k_for_explicit_partial_method(tmp_path, method):
    with pytest.raises(ValueError, match="partial_conjunction"):
        main([*inputs(tmp_path), "--partial-method", method])


def test_console_invocation_success_failure_and_repeated_audit_hashes(tmp_path):
    files = bundle(tmp_path)
    audit = tmp_path / "audit.jsonl"
    args = [
        *inputs(tmp_path),
        "--mode",
        "branch-change",
        "--null-model",
        "conditional-ctmc",
        "--strata",
        "stratum",
        "--support-sizes",
        "auto",
        "--min-support",
        "2",
        "--planned-responses",
        "7",
        "--adjustment",
        "bh",
        "--alpha",
        "0.1",
        *options(files),
        "--audit",
        str(audit),
    ]
    completed = subprocess.run(
        [sys.executable, "-m", "nwkit", *args],
        capture_output=True,
        text=True,
        check=True,
    )
    assert completed.stdout == ""
    assert main(args) == 0
    initial, again = map(json.loads, audit.read_text().splitlines())
    assert initial["status"] == "ok"
    assert initial["command"] == "regress-scan"
    assert initial["random_seeds"] == {"seed": 17}
    assert initial["primary_input"]["first_tree_rooted"] is True
    assert initial["primary_input"]["first_tree_tip_count"] == 12
    assert initial["outputs"] == again["outputs"]
    assert {r["argument"]: r["sha256"] for r in initial["inputs"]} == {
        "data": digest(tmp_path / "data.tsv"),
        "tree": digest(tmp_path / "tree.nwk"),
    }
    assert {r["argument"]: r["sha256"] for r in initial["outputs"]} == {
        option.replace("-", "_"): digest(path) for option, path in files.items()
    }
    summary, components, clades = (pd.read_csv(p, sep="\t") for p in files.values())
    assert summary.response.tolist() == ["y", "z"]
    assert (summary.support_sizes == "2,3,4").all()
    assert (summary.planned_responses == 7).all()
    assert (summary.strata == "stratum").all()
    assert (summary.pool_size == 100).all()
    assert len(components) == 12 and len(clades) == 8
    assert set(components.k) == {2, 3, 4}
    assert (components.calibrated_p >= components.raw_p).all()
    assert (clades["df"] == 9).all()
    previous = {p: p.read_bytes() for p in files.values()}
    failed = subprocess.run(
        [sys.executable, "-m", "nwkit", *args, "--input-rooted", "no"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert failed.returncode == 2 and "rooted" in failed.stderr
    assert "Traceback" not in failed.stderr and failed.stdout == ""
    record = json.loads(audit.read_text().splitlines()[-1])
    assert record["status"] == "error" and record["outputs"] == []
    assert record["planned_outputs"] == initial["planned_outputs"]
    assert {p: p.read_bytes() for p in files.values()} == previous


@pytest.mark.parametrize("role", ["--tree", "--data"])
def test_stdin_stdout_and_literal_leaf_keys(tmp_path, role, monkeypatch, capsys):
    args = inputs(tmp_path)
    tree = tmp_path / "tree.nwk"
    tree.write_text(
        "\ufeff"
        + TREE.replace("a:", "001:").replace("b:", "NA:").replace("e:", "null:"),
        encoding="utf-8",
    )
    data = tmp_path / "data.tsv"
    example()[1].replace({"leaf_name": {"a": "001", "b": "NA", "e": "null"}}).to_csv(
        data, sep="\t", index=False, encoding="utf-8-sig"
    )
    stream = (data if role == "--data" else tree).read_text(encoding="utf-8")
    monkeypatch.setattr(sys, "stdin", io.StringIO(stream))
    args[args.index(role) + 1] = "-"
    audit, details = tmp_path / "audit", tmp_path / "details"
    assert (
        main(
            [
                *args,
                "--null-model",
                "parametric-bootstrap",
                "--clades-out",
                str(details),
                "--audit",
                str(audit),
            ]
        )
        == 0
    )
    output = capsys.readouterr().out
    summary = pd.read_csv(io.StringIO(output), sep="\t")
    assert summary.response.tolist() == ["y", "z"]
    tips = pd.read_csv(details, sep="\t", keep_default_na=False).descendant_taxa
    assert set(tips) == {"001,NA", "c", "null", "g,h"}
    record = json.loads(audit.read_text())
    assert record["stdin"]["argument"] == role[2:]
    assert record["stdin"]["sha256"] == hashlib.sha256(stream.encode()).hexdigest()
    assert record["stdout"]["sha256"] == hashlib.sha256(output.encode()).hexdigest()
    assert record["primary_input"]["first_tree_tip_count"] == 12


def test_reject_malformed_table_extra_fields_duplicate_headers_and_missing_data(
    tmp_path,
):
    args = inputs(tmp_path)
    data = tmp_path / "data.tsv"
    content = data.read_text(encoding="utf-8-sig")
    for invalid, message in [
        (content.replace("\tx\t", "\ty\t"), "duplicated column"),
        (content + "extra\t0\t1\t2\t3\t4\t\n", "more fields"),
        (content.replace("\t5.6\t", "\tNA\t"), "finite numeric"),
        (content.replace("a\t1\t", "b\t1\t"), "one leaf_name"),
    ]:
        data.write_text(invalid)
        with pytest.raises(ValueError, match=message):
            main(args)


def test_argument_conventions_and_unsupported_inputs(tmp_path, capsys):
    args = inputs(tmp_path)
    assert main([*args, "--support_sizes", "2", "--min_support", "2"]) == 0
    out, err = capsys.readouterr()
    assert "--support-sizes" in err and "--min-support" in err and "deprecated" in err
    assert (pd.read_csv(io.StringIO(out), sep="\t").support_sizes == 2).all()
    assert main([*args, "--partial_conjunction", "2"]) == 0
    out, err = capsys.readouterr()
    assert "--partial-conjunction" in err and "deprecated" in err
    assert (pd.read_csv(io.StringIO(out), sep="\t").pc_k == 2).all()
    for extra in [
        ["--partial-conjunction", "1"],
        ["--partial-conjunction", "5"],
        ["--planned-responses", str(2**53)],
        ["--support-sizes", "1"],
    ]:
        with pytest.raises(ValueError):
            main([*args, *extra])
    for option in ("--components-out", "--clades-out", "--audit"):
        with pytest.raises(ValueError, match="file path"):
            main([*args, option, "-"])
    with pytest.raises(ValueError, match="STDIN"):
        main([*args, "--tree", "-", "--data", "-"])
    for extra in [
        ["--evolution-model", "ou"],
        ["--mode", "subset"],
        ["--null-model", "random"],
        ["--alpha", "nan"],
        ["--partial-conjunction", "2.5"],
        ["--outformat", "1"],
    ]:
        with pytest.raises(SystemExit) as error:
            main([*args, *extra])
        assert error.value.code == 2


@pytest.mark.parametrize("role", ["outfile", "components-out", "clades-out", "audit"])
def test_protect_aliases_of_inputs_and_all_outputs_before_writing(tmp_path, role):
    args = inputs(tmp_path)
    files = bundle(tmp_path)
    files["audit"] = tmp_path / "audit"
    previous = {p: p.read_bytes() for p in tmp_path.iterdir()}
    alias = tmp_path / "alias"
    for target in previous:
        os.link(target, alias)
        with pytest.raises(ValueError, match="overwrite input|distinct from input"):
            main([*args, *options({**files, role: alias})])
        alias.unlink()
    for other in files:
        if other == role:
            continue
        conflicting = {**files, role: files[other]}
        with pytest.raises(ValueError, match="distinct"):
            main([*args, *options(conflicting)])
        if role != "audit" and other != "audit":
            conflicting.pop("audit")
            with pytest.raises(ValueError, match="distinct"):
                main([*args, *options(conflicting)])
    assert {p: p.read_bytes() for p in tmp_path.iterdir()} == previous


def test_collisions_and_audit_use_actual_staged_paths_with_link_and_parent(tmp_path):
    args = inputs(tmp_path)
    files = bundle(tmp_path)
    nested = tmp_path / "nested" / "here"
    nested.mkdir(parents=True)
    link = tmp_path / "link"
    link.symlink_to(nested, target_is_directory=True)
    paths = {k: link / ".." / p.name for k, p in files.items()}
    for role in paths:
        with pytest.raises(ValueError, match="overwrite input"):
            main([*args, *options({**paths, role: link / ".." / "data.tsv"})])
        with pytest.raises(ValueError, match="distinct"):
            main([*args, *options(paths), "--audit", str(files[role])])
    audit = tmp_path / "audit"
    main([*args, *options(paths), "--audit", str(audit)])
    record = json.loads(audit.read_text())
    assert {r["path"] for r in record["outputs"]} == {
        str(p.resolve()) for p in files.values()
    }
    assert record["arguments"]["components_out"] == str(paths["components-out"])
    assert not any(p.is_file() for p in nested.parent.iterdir())


class _BrokenSummary(io.StringIO):
    def __init__(self, failure, components):
        super().__init__()
        self.failure = failure
        self.components = components

    def write(self, text):
        assert self.components.is_file()
        if self.failure == "short":
            return len(text) - 1
        if self.failure == "flush":
            return super().write(text)
        raise BrokenPipeError("injected stdout failure")

    def flush(self):
        if self.failure == "flush" and self.tell():
            raise BrokenPipeError("injected flush failure")
        super().flush()


def _inject_output_failure(monkeypatch, failure, files):
    if failure == "serialize":
        write = pd.DataFrame.to_csv

        def fail_write(frame, *args, **kwargs):
            if "branch_clade_id" in frame:
                raise OSError("injected serialization failure")
            return write(frame, *args, **kwargs)

        monkeypatch.setattr(pd.DataFrame, "to_csv", fail_write)
    elif failure == "install":
        replace = output_transaction.replace_output

        def fail_install(source, target):
            if target == str(files["clades-out"].resolve()):
                raise OSError("injected installation failure")
            replace(source, target)

        monkeypatch.setattr(output_transaction, "replace_output", fail_install)
    else:
        stream = _BrokenSummary(failure, files["components-out"])
        monkeypatch.setattr(sys, "stdout", stream)


@pytest.mark.parametrize(
    "failure", ["serialize", "install", "stdout", "short", "flush"]
)
def test_bundle_rollback_and_no_stale_audit_records(tmp_path, monkeypatch, failure):
    args = inputs(tmp_path)
    files = bundle(tmp_path)
    audit = tmp_path / "audit.jsonl"
    if failure in {"stdout", "short", "flush"}:
        files.pop("outfile")
    for role, path in files.items():
        if role != "components-out":
            path.write_text("old result")
    initial = {p: p.read_bytes() for p in tmp_path.iterdir()}
    _inject_output_failure(monkeypatch, failure, files)
    with pytest.raises(OSError, match="injected|Incomplete write"):
        main([*args, *options(files), "--audit", str(audit)])
    assert {p: p.read_bytes() for p in tmp_path.iterdir() if p != audit} == initial
    record = json.loads(audit.read_text())
    assert record["status"] == "error" and record["outputs"] == []
    assert len(record["planned_outputs"]) == len(files)

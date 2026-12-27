"""Input preservation and publication of related ASR outputs."""

import gzip
import json
import os
import zipfile
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO

import pandas as pd
import pytest

from nwkit import output_transaction
from nwkit.cli import main, parser

TREE = "((A:1,B:1):1,(C:1,D:1):1);"


def arguments(tmp_path, trait_type="continuous"):
    traits = tmp_path / "traits.tsv"
    traits.write_text("leaf_name\tstate\nA\t1\nB\t2\nC\t4\nD\t5\n")
    return [
        "asr",
        "-i",
        TREE,
        "--input-rooted",
        "yes",
        "--trait",
        str(traits),
        "--state-column",
        "state",
        "--trait-type",
        trait_type,
    ]


def digest(data):
    return {"bytes": len(data), "sha256": sha256(data).hexdigest()}


def assert_failed_audit(record, error, paths, stdout=b""):
    assert record["status"] == "error"
    assert record["error"] == {"type": type(error).__name__, "message": str(error)}
    assert record["stdout"] == digest(stdout)
    assert record["planned_outputs"] == [
        {"argument": name, "arguments": [name], "path": str(path.resolve())}
        for name, path in sorted(paths.items())
    ]
    assert record["outputs"] == []


def audited_bundle(tmp_path, bundle, trait_type="continuous"):
    audit = tmp_path / "audit.jsonl"
    paths = {"outfile": tmp_path / "nodes.tsv", "tree_out": tmp_path / "tree.nwk"}
    args = arguments(tmp_path, trait_type) + ["--audit", str(audit)]
    if bundle != "tree":
        paths["model_out"] = tmp_path / "model.tsv"
    if bundle == "ensemble":
        trees = tmp_path / "trees.nwk"
        trees.write_text(TREE)
        args += ["--tree-ensemble", str(trees)]
        paths["tree_ensemble_out"] = tmp_path / "ensemble.tsv"
    for name, path in paths.items():
        args += ["--" + name.replace("_", "-"), str(path)]
    return args, paths, audit


@pytest.fixture
def linked_parent(tmp_path):
    nested = tmp_path / "other" / "nested"
    nested.mkdir(parents=True)
    link = tmp_path / "link"
    link.symlink_to(nested, target_is_directory=True)
    return link / ".."


@pytest.mark.parametrize("ensemble", [False, True])
def test_bundle_audit_uses_staged_paths(tmp_path, linked_parent, ensemble):
    # Following the link first would collide with the trait table, the audit
    # log and another output. All actual destinations are distinct.
    other = tmp_path / "other"
    args = arguments(other) + ["--sigma2", "1"]
    traits = other / "traits.tsv"
    original = traits.read_bytes()
    audit = other / "audit.jsonl"
    (other / "model.tsv.zip").symlink_to(traits)
    paths = {
        "outfile": tmp_path / traits.name,
        "tree_out": tmp_path / audit.name,
        "model_out": tmp_path / "model.tsv.zip",
    }
    if ensemble:
        trees = tmp_path / "trees.nwk"
        trees.write_text(TREE)
        args += ["--tree-ensemble", str(trees)]
        paths["tree_ensemble_out"] = tmp_path / "ensemble.tsv"
        paths["figure_out"] = tmp_path / "figure.svg"
        (other / "figure.svg").symlink_to(traits)
    for name, path in paths.items():
        args += ["--" + name.replace("_", "-"), str(linked_parent / path.name)]
    args += ["--audit", str(audit)]
    main(args)
    failure = args + ["--tree-outformat", "99"]
    with pytest.raises(ValueError, match="Unsupported --tree-outformat") as exc:
        main(failure)

    assert traits.read_bytes() == original
    with zipfile.ZipFile(paths["model_out"]) as archive:
        assert archive.namelist() == ["model.tsv"]
    success, failed = map(json.loads, audit.read_text().splitlines())
    assert_failed_audit(failed, exc.value, paths)
    assert success["status"] == "ok"
    assert success["planned_outputs"] == failed["planned_outputs"]
    assert success["outputs"] == [
        {**item, "type": "file", **digest(paths[item["argument"]].read_bytes())}
        for item in success["planned_outputs"]
    ]
    for record, argv in ((success, args), (failed, failure)):
        expected = vars(parser.parse_args(argv))
        expected.pop("handler")
        assert record["argv"] == argv
        assert record["arguments"] == expected


def independent_arguments(tmp_path, mode):
    if mode == "legacy-map":
        return specialized_arguments(tmp_path, "maps") + [
            "--stochastic-map-out",
            str(tmp_path / "counts.tsv"),
        ]
    args = arguments(tmp_path) + ["--sigma2", "1", "--seed", "7"]
    if mode == "diagnostics":
        args += ["--posterior-samples-out", str(tmp_path / "samples.tsv")]
        args += ["--posterior-samples", "2"]
    if mode == "latent":
        args += ["--model", "JUMP-BM", "--jump-rate", "0.4", "--jump-sd", "2"]
        args += ["--history-samples", "10"]
    return args


@pytest.mark.parametrize("mode", ["table", "diagnostics", "latent", "legacy-map"])
def test_independent_tables_follow_link_before_parent(tmp_path, linked_parent, mode):
    args = independent_arguments(tmp_path, mode)
    traits = tmp_path / "traits.tsv"
    original = traits.read_bytes()
    audit = tmp_path / "audit.jsonl"
    args += ["-o", str(linked_parent / traits.name), "--audit", str(audit)]
    if mode != "table":
        args += ["--tree-out", str(tmp_path / "tree.nwk")]
    if os.name == "nt":
        # Windows collapses link/.. before following the link, reaching the input.
        message = "Output '--outfile' must not overwrite input --trait"
        with pytest.raises(ValueError, match=message):
            main(args)
        assert traits.read_bytes() == original
        table = tmp_path / "nodes.tsv"
        args[args.index("-o") + 1] = str(linked_parent / table.name)
    else:
        table = tmp_path / "other" / traits.name
    main(args)
    assert traits.read_bytes() == original
    record = json.loads(audit.read_text())
    output = next(item for item in record["outputs"] if item["argument"] == "outfile")
    assert output["path"] == str(table.resolve())
    assert output["sha256"] == sha256(table.read_bytes()).hexdigest()


@pytest.mark.parametrize("mode", ["diagnostics", "latent"])
@pytest.mark.parametrize("name", ["traits.tsv", "audit.jsonl", "nodes.tsv"])
def test_independent_tree_protects_files(tmp_path, linked_parent, mode, name):
    args = independent_arguments(tmp_path, mode)
    target = tmp_path / name
    table = tmp_path / "nodes.tsv"
    args += ["-o", str(table), "--tree-out", str(linked_parent / name)]
    # Omit --audit for table collisions so ASR's own check runs.
    if name == "audit.jsonl":
        args += ["--audit", str(target)]
    if name == "traits.tsv":
        message = "must not overwrite input --trait"
    else:
        target.write_text("{}\n")
        message = "Output paths must be distinct: .*--tree-out"
    original = target.read_bytes()
    with pytest.raises(ValueError, match=message):
        main(args)
    assert target.read_bytes() == original
    if table != target:
        assert not table.exists()
    assert not (tmp_path / "samples.tsv").exists()


@pytest.mark.parametrize("mode", ["diagnostics", "latent"])
@pytest.mark.parametrize("name", ["traits.tsv", "audit.jsonl", "nodes.tsv"])
def test_independent_tree_audit_uses_staged_path(tmp_path, linked_parent, mode, name):
    other = tmp_path / "other"
    args = independent_arguments(other, mode)
    traits = other / "traits.tsv"
    original = traits.read_bytes()
    audit = other / "audit.jsonl"
    tree = tmp_path / name
    # Only POSIX follows the link before .. for the independently written table.
    table = (tmp_path if os.name == "nt" else other) / "nodes.tsv"
    args += ["-o", str(linked_parent / table.name), "--audit", str(audit)]
    args += ["--tree-out", str(linked_parent / name)]
    if table == tree:
        previous = b"previous\n"
        tree.write_bytes(previous)
        message = "Output paths must be distinct: --outfile, --tree-out"
        with pytest.raises(ValueError, match=message):
            main(args)
        assert tree.read_bytes() == previous
        assert traits.read_bytes() == original
        table = tmp_path / "estimates.tsv"
        args[args.index("-o") + 1] = str(linked_parent / table.name)
    main(args)

    assert traits.read_bytes() == original
    assert "&&NHX" in tree.read_text()
    assert_audited_paths(audit, args, {"tree_out": tree, "outfile": table})


def assert_audited_paths(audit, args, paths):
    record = json.loads(audit.read_text())
    assert record["status"] == "ok"
    assert record["argv"] == args
    expected = vars(parser.parse_args(args))
    expected.pop("handler")
    assert record["arguments"] == expected
    for role, path in paths.items():
        planned = {"argument": role, "arguments": [role], "path": str(path.resolve())}
        assert planned in record["planned_outputs"]
        output = {**planned, "type": "file", **digest(path.read_bytes())}
        assert output in record["outputs"]


@pytest.mark.parametrize("bundle", ["tree", "model", "ensemble"])
@pytest.mark.parametrize(
    "options, message",
    [
        (["--rate", "1", "--tree-outformat", "99"], "Unsupported --tree-outformat"),
        (["--rate", "0"], "zero likelihood"),
    ],
)
def test_bundle_audit_excludes_previous_files_on_early_error(
    tmp_path, bundle, options, message
):
    args, paths, audit = audited_bundle(tmp_path, bundle, "discrete")
    main(args + ["--rate", "1"])
    original = {path: path.read_bytes() for path in paths.values()}
    with pytest.raises(ValueError, match=message) as exc:
        main(args + options)
    assert {path: path.read_bytes() for path in paths.values()} == original
    first, failed = map(json.loads, audit.read_text().splitlines())
    assert {item["argument"] for item in first["outputs"]} == set(paths)
    assert_failed_audit(failed, exc.value, paths)
    expected = vars(parser.parse_args(args + options))
    expected.pop("handler")
    assert failed["arguments"] == expected


@pytest.mark.parametrize("bundle", ["tree", "model", "ensemble"])
def test_tree_bundle_audit_counts_identical_replacements(tmp_path, bundle):
    args, paths, audit = audited_bundle(tmp_path, bundle)
    args += ["--sigma2", "1"]

    main(args)
    original = {path: path.read_bytes() for path in paths.values()}
    # The legacy spelling produces a warning before serialization fails.
    failure = args + ["--quoted_node_names", "yes", "--tree-outformat", "2"]
    with pytest.raises(AssertionError, match="missing support") as exc:
        main(failure)
    assert str(exc.value) == (
        "Cannot write Newick with --tree-outformat 2. A node is missing support."
    )
    assert {path: path.read_bytes() for path in paths.values()} == original
    main(args)
    assert {path: path.read_bytes() for path in paths.values()} == original

    first, failed, repeated = map(json.loads, audit.read_text().splitlines())
    assert_failed_audit(failed, exc.value, paths)
    assert any("--quoted_node_names" in line for line in failed["warnings"])
    for record, argv in ((first, args), (failed, failure), (repeated, args)):
        expected = vars(parser.parse_args(argv))
        expected.pop("handler")
        assert record["arguments"] == expected
        assert record["argv"] == argv
    for record in (first, repeated):
        assert record["status"] == "ok"
        assert record["planned_outputs"] == failed["planned_outputs"]
        assert record["outputs"] == [
            {**item, "type": "file", **digest(original[paths[item["argument"]]])}
            for item in record["planned_outputs"]
        ]


def test_audit_keeps_independent_tables_on_tree_failure(tmp_path):
    audit = tmp_path / "audit.jsonl"
    table, samples = tmp_path / "nodes.tsv", tmp_path / "samples.tsv"
    # Requesting diagnostics puts these writes outside the basic transaction.
    args = arguments(tmp_path) + ["--audit", str(audit), "-o", str(table)]
    args += ["--posterior-samples-out", str(samples), "--posterior-samples", "2"]
    args += ["--seed", "7", "--tree-out", str(tmp_path / "tree.nwk")]
    with pytest.raises(AssertionError, match="missing support"):
        main(args + ["--tree-outformat", "2"])
    record = json.loads(audit.read_text())
    assert record["status"] == "error"
    assert {item["argument"]: item["sha256"] for item in record["outputs"]} == {
        "outfile": sha256(table.read_bytes()).hexdigest(),
        "posterior_samples_out": sha256(samples.read_bytes()).hexdigest(),
    }


def test_audit_keeps_separate_model_writer_tables_on_tree_failure(tmp_path):
    # The latent-history writer publishes its tables directly, even when the
    # requested filenames look exactly like the basic tree bundle.
    args, paths, audit = audited_bundle(tmp_path, "model")
    args += ["--model", "JUMP-BM", "--sigma2", "1"]
    args += ["--jump-rate", "0.4", "--jump-sd", "2"]
    args += ["--history-samples", "10", "--seed", "7"]
    with pytest.raises(AssertionError, match="missing support"):
        main(args + ["--tree-outformat", "2"])
    record = json.loads(audit.read_text())
    assert record["status"] == "error"
    assert {item["argument"]: item["sha256"] for item in record["outputs"]} == {
        name: sha256(paths[name].read_bytes()).hexdigest()
        for name in ("outfile", "model_out")
    }


@pytest.mark.parametrize("trait_type", ["discrete", "continuous"])
@pytest.mark.parametrize("stdout", [False, True])
@pytest.mark.parametrize("with_model", [False, True])
def test_strict_tree_failure_preserves_bundle(
    tmp_path, capsys, trait_type, stdout, with_model
):
    args = arguments(tmp_path, trait_type)
    args += ["--rate" if trait_type == "discrete" else "--sigma2", "1"]
    table, model, tree = (
        tmp_path / name for name in ("nodes.tsv", "model.tsv", "tree.nwk")
    )
    if not stdout:
        args += ["-o", str(table)]
        table.write_bytes(b"old nodes")
    if with_model:
        args += ["--model-out", str(model)]
        model.write_bytes(b"old model")
    tree.write_bytes(b"old tree")
    before = {p: p.read_bytes() for p in tmp_path.iterdir()}
    # Format 2 is supported, but this input has no internal supports.
    with pytest.raises(AssertionError, match="missing support"):
        main(args + ["--tree-out", str(tree), "--tree-outformat", "2"])
    assert capsys.readouterr().out == ""
    assert {p: p.read_bytes() for p in tmp_path.iterdir()} == before


@pytest.mark.parametrize("failure", ["late", "missing"])
def test_tree_writer_failure_publishes_nothing(tmp_path, monkeypatch, capsys, failure):
    from nwkit import continuous_asr_io

    audit = tmp_path / "audit.jsonl"
    args = arguments(tmp_path) + ["--audit", str(audit)]
    tree, model = tmp_path / "tree.nwk", tmp_path / "model.tsv.gz"
    files = set(tmp_path.iterdir())
    original = continuous_asr_io.write_tree

    def broken_writer(*args, **kwargs):
        if failure == "late":
            original(*args, **kwargs)
            raise OSError("late tree failure")

    monkeypatch.setattr(continuous_asr_io, "write_tree", broken_writer)
    error = OSError if failure == "late" else RuntimeError
    with pytest.raises(error, match="late tree failure|--tree-out"):
        main(args + ["-o", "-", "--tree-out", str(tree), "--model-out", str(model)])
    assert capsys.readouterr().out == ""
    assert set(tmp_path.iterdir()) == files | {audit}
    record = json.loads(audit.read_text())
    assert record["status"] == "error"
    assert record["stdout"]["bytes"] == 0
    assert record["outputs"] == []
    assert {p["path"] for p in record["planned_outputs"]} == {str(tree), str(model)}


def test_missing_model_preserves_existing_bundle(tmp_path, monkeypatch, capsys):
    args = arguments(tmp_path, "discrete") + ["--rate", "1"]
    model, tree = tmp_path / "model.tsv", tmp_path / "tree.nwk"
    model.write_bytes(b"old model")
    before = {p: p.read_bytes() for p in tmp_path.iterdir()}
    monkeypatch.setattr("nwkit.asr._write_model_table", lambda *args: None)
    with pytest.raises(RuntimeError, match="--model-out"):
        main(args + ["--model-out", str(model), "--tree-out", str(tree)])
    assert capsys.readouterr().out == ""
    assert {p: p.read_bytes() for p in tmp_path.iterdir()} == before


def test_fit_error_precedes_tree_destination_error(tmp_path, capsys):
    args = arguments(tmp_path, "discrete")
    with pytest.raises(ValueError, match="zero likelihood"):
        main(args + ["--rate", "0", "--tree-out", str(tmp_path / "missing" / "tree")])
    assert capsys.readouterr().out == ""


def test_tree_install_failure_restores_tables(tmp_path, monkeypatch, capsys):
    audit = tmp_path / "audit.jsonl"
    args = arguments(tmp_path, "discrete") + ["--rate", "1", "--audit", str(audit)]
    table, model, tree = (
        tmp_path / name for name in ("nodes.tsv.gz", "model.zip", "tree.nwk")
    )
    table.write_bytes(b"old nodes")
    tree.write_bytes(b"old tree")
    before = {p: p.read_bytes() for p in tmp_path.iterdir()}
    replace = output_transaction.replace_output

    def fail_tree(source, target):
        if target == str(tree):
            assert table.read_bytes().startswith(b"\x1f\x8b")
            assert zipfile.is_zipfile(model)
            raise OSError("tree install failed")
        replace(source, target)

    monkeypatch.setattr(output_transaction, "replace_output", fail_tree)
    with pytest.raises(OSError, match="tree install failed") as exc:
        main(
            args
            + ["-o", str(table), "--model-out", str(model), "--tree-out", str(tree)]
        )
    assert capsys.readouterr().out == ""
    assert {p: p.read_bytes() for p in tmp_path.iterdir() if p != audit} == before
    assert_failed_audit(
        json.loads(audit.read_text()),
        exc.value,
        {"outfile": table, "model_out": model, "tree_out": tree},
    )


@pytest.mark.parametrize("failure", ["write", "flush"])
def test_tree_bundle_stdout_failure_rolls_back(tmp_path, failure):
    audit = tmp_path / "audit.jsonl"
    args = arguments(tmp_path) + ["--audit", str(audit)]
    tree, model = tmp_path / "tree.nwk", tmp_path / "model.tsv"
    tree.write_bytes(b"old tree")
    files = set(tmp_path.iterdir())
    attempted = bytearray()

    class BrokenOutput:
        def write(self, value):
            assert "asr_mean=" in tree.read_text()
            assert "sigma2" in model.read_text()
            attempted.extend(value.encode())
            if failure == "write":
                raise BrokenPipeError("closed consumer")
            return len(value)

        def flush(self):
            raise BrokenPipeError("closed consumer")

    with (
        redirect_stdout(BrokenOutput()),
        pytest.raises(BrokenPipeError, match="closed consumer") as exc,
    ):
        main(args + ["--tree-out", str(tree), "--model-out", str(model)])
    assert tree.read_bytes() == b"old tree"
    assert set(tmp_path.iterdir()) == files | {audit}
    assert attempted.startswith(b"branch_id\t")
    assert_failed_audit(
        json.loads(audit.read_text()),
        exc.value,
        {"tree_out": tree, "model_out": model},
        attempted,
    )


@pytest.mark.skipif(os.name == "nt", reason="symlink creation may need privileges")
def test_tree_bundle_preserves_archive_names_and_links(tmp_path, capsys):
    args = arguments(tmp_path) + ["--sigma2", "1", "--target", "missing-leaf"]
    plain = tmp_path / "plain.tsv"
    main(args + ["--model-out", str(plain)])
    header = capsys.readouterr().out
    assert header.startswith("branch_id\t") and len(header.splitlines()) == 1
    table, model, tree = (
        tmp_path / name for name in ("nodes.tsv.gz", "model.tsv.zip", "tree.nwk")
    )
    for link in (table, model, tree):
        target = tmp_path / (link.stem + ".data")
        target.write_bytes(b"previous")
        link.symlink_to(target)
    files = set(tmp_path.iterdir())
    main(args + ["-o", str(table), "--model-out", str(model), "--tree-out", str(tree)])
    assert capsys.readouterr().out == ""
    assert set(tmp_path.iterdir()) == files
    assert all(link.is_symlink() for link in (table, model, tree))
    assert gzip.decompress(table.read_bytes()) == header.encode()
    assert table.read_bytes()[10:].partition(b"\0")[0] == b"nodes.tsv"
    with zipfile.ZipFile(model) as archive:
        assert archive.namelist() == ["model.tsv"]
        assert archive.read("model.tsv") == plain.read_bytes()
    assert "asr_mean=" in tree.read_text()


def test_tree_bundle_stdio_and_audit(tmp_path, monkeypatch, capsys):
    args = arguments(tmp_path, "discrete") + ["--rate", "1"]
    args[args.index("--trait") + 1] = "-"
    monkeypatch.setattr("sys.stdin", StringIO((tmp_path / "traits.tsv").read_text()))
    tree, audit = tmp_path / "tree.nwk", tmp_path / "audit.jsonl"
    main(args + ["--tree-out", str(tree), "--audit", str(audit)])
    text = capsys.readouterr().out
    assert text.count("branch_id\t") == 1
    assert len(pd.read_csv(StringIO(text), sep="\t")) == 7
    assert "asr_state=" in tree.read_text()
    record = json.loads(audit.read_text())
    assert record["status"] == "ok"
    assert record["stdout"]["sha256"] == sha256(text.encode()).hexdigest()
    assert record["arguments"]["tree_out"] == str(tree)
    assert record["outputs"][0]["sha256"] == sha256(tree.read_bytes()).hexdigest()


def specialized_arguments(tmp_path, workflow):
    if workflow == "individual":
        traits = tmp_path / "traits.tsv"
        traits.write_text(
            "leaf_name\tindividual_id\ttrait\tvalue\n"
            + "".join(
                f"{tip}\t{i}\tx\t{x + dx}\n{tip}\t{i}\ty\t{y + dy}\n"
                for tip, x, y in zip("ABCD", (1, 2, 4, 5), (2, 4, 1, 3), strict=True)
                for i, (dx, dy) in enumerate(((0, 0), (1, 0), (0, 1)))
            )
        )
        args = ["asr", "-i", TREE, "--trait", str(traits), "--state-column", "x,y"]
        return args + ["--model", "MV-BM", "--within-species-covariance", "full"]
    args = arguments(tmp_path, "discrete" if workflow == "maps" else "continuous")
    if workflow == "ensemble":
        trees = tmp_path / "trees.nwk"
        trees.write_text(TREE)
        args += [
            "--tree-ensemble",
            str(trees),
            "--tree-ensemble-out",
            str(tmp_path / "summary.tsv"),
        ]
    elif workflow == "maps":
        args += ["--rate", "1", "--seed", "1", "--n-sim", "1"]
    else:
        models = tmp_path / "branches.tsv"
        models.write_text(
            "branch_id\tmodel\tsigma2\n" + "".join(f"{i}\tBM\t1\n" for i in range(1, 7))
        )
        args += [
            "--model",
            "BRANCH-GAUSSIAN",
            "--branch-models",
            str(models),
            "--root-prior",
            "flat",
        ]
    return args


@pytest.mark.parametrize("workflow", ["ensemble", "maps", "branch"])
def test_specialized_transaction_keeps_its_tree_stage(tmp_path, capsys, workflow):
    args = specialized_arguments(tmp_path, workflow)
    if workflow == "maps":
        args += ["--map-history-out", str(tmp_path / "maps.tsv")]
    tree = tmp_path / "annotated.nwk"
    # A nested transaction would replace the outer stage and invalidate its inode.
    main(args + ["--tree-out", str(tree)])
    assert capsys.readouterr().out.count("branch_id\t") == 1
    assert "&&NHX" in tree.read_text()


@pytest.mark.parametrize(
    "workflow, role",
    [
        ("branch", "branch_models_out"),
        ("maps", "map_history_out"),
        ("individual", "individual_out"),
    ],
)
def test_specialized_table_paths(tmp_path, linked_parent, workflow, role):
    args = specialized_arguments(tmp_path, workflow)
    traits = tmp_path / "traits.tsv"
    original = traits.read_bytes()
    auxiliary = tmp_path / "aux.tsv"
    args += ["--" + role.replace("_", "-"), str(linked_parent / auxiliary.name)]
    with pytest.raises(ValueError, match="must not overwrite input --trait"):
        main(args + ["-o", str(linked_parent / traits.name)])
    assert traits.read_bytes() == original
    with pytest.raises(ValueError, match="Output paths must be distinct"):
        main(args + ["--audit", str(auxiliary)])
    assert not auxiliary.exists()

    # Following the link first would falsely identify both paths as collisions.
    table = tmp_path / "nodes.tsv"
    audit = tmp_path / "other" / auxiliary.name
    (tmp_path / "other" / table.name).symlink_to(traits)
    args += ["-o", str(linked_parent / table.name), "--audit", str(audit)]
    main(args)
    assert traits.read_bytes() == original
    assert_audited_paths(audit, args, {"outfile": table, role: auxiliary})


@pytest.mark.parametrize("option", ["-o", "--model-out", "--tree-out"])
@pytest.mark.parametrize(
    "alias",
    [
        "same",
        pytest.param(
            "symlink",
            marks=pytest.mark.skipif(
                os.name == "nt", reason="symlink creation may need privileges"
            ),
        ),
        "hardlink",
    ],
)
def test_regime_input_cannot_be_replaced(tmp_path, option, alias):
    args = arguments(tmp_path)
    regimes = tmp_path / "regimes.tsv"
    regimes.write_text("branch_id\tregime\n" + "".join(f"{i}\tr\n" for i in range(7)))
    args += ["--regime-map", str(regimes)]
    parameters = tmp_path / "parameters.tsv"
    original = "regime\tsigma2\nr\t1\n"
    parameters.write_text(original)
    destination = parameters
    if alias != "same":
        destination = tmp_path / "alias.tsv"
        if alias == "symlink":
            destination.symlink_to(parameters)
        else:
            os.link(parameters, destination)
    with pytest.raises(ValueError, match="regime-parameters"):
        main(
            args
            + [
                "--model",
                "BMS",
                "--regime-parameters",
                str(parameters),
                option,
                str(destination),
            ]
        )
    assert parameters.read_text() == original


@pytest.mark.parametrize("suffixes", [(".gz", ".zip", ".gz"), (".zip", ".gz", ".zip")])
def test_ensemble_compressed_tables_match_plain_tsv(tmp_path, capsys, suffixes):
    args = arguments(tmp_path)
    trees = tmp_path / "trees.nwk"
    trees.write_text(TREE + "\n((A:1,C:1):1,(B:1,D:1):1);\n")
    args += ["--model", "BM", "--sigma2", "1", "--tree-ensemble", str(trees)]
    tables = {
        "--outfile": "reference.tsv",
        "--model-out": "model.tsv",
        "--tree-ensemble-out": "ensemble.tsv",
    }
    plain = [tmp_path / name for name in tables.values()]
    compressed = [
        tmp_path / (name + suffix)
        for name, suffix in zip(tables.values(), suffixes, strict=True)
    ]
    inputs = set(tmp_path.iterdir())
    for paths in (plain, compressed):
        argv = args.copy()
        for option, path in zip(tables, paths, strict=True):
            argv.extend([option, str(path)])
        main(argv)
    assert capsys.readouterr().out == ""
    assert set(tmp_path.iterdir()) == inputs.union(plain, compressed)
    for original, path in zip(plain, compressed, strict=True):
        if path.suffix == ".gz":
            data = path.read_bytes()
            assert data.startswith(b"\x1f\x8b")
            assert data[10:].partition(b"\0")[0] == original.name.encode()
            contents = gzip.decompress(data)
        else:
            with zipfile.ZipFile(path) as archive:
                assert archive.namelist() == [original.name]
                contents = archive.read(original.name)
        assert contents == original.read_bytes()
        pd.testing.assert_frame_equal(
            pd.read_csv(path, sep="\t"), pd.read_csv(original, sep="\t")
        )


@pytest.mark.skipif(os.name == "nt", reason="symlink creation may need privileges")
def test_ensemble_uses_requested_archive_name_through_symlink(tmp_path, capsys):
    args = arguments(tmp_path)
    trees = tmp_path / "trees.nwk"
    trees.write_text(TREE)
    target = tmp_path / "target.tsv.gz"
    target.write_bytes(b"previous")
    link = tmp_path / "ensemble.zip"
    link.symlink_to(target)
    files = set(tmp_path.iterdir())
    main(args + ["--tree-ensemble", str(trees), "--tree-ensemble-out", str(link)])
    assert "branch_id\t" in capsys.readouterr().out
    assert link.is_symlink()
    with zipfile.ZipFile(target) as archive:
        assert archive.namelist() == ["ensemble"]
        assert archive.read("ensemble").startswith(b"branch_id\t")
    assert set(tmp_path.iterdir()) == files


@pytest.mark.parametrize("suffix", ["", ".gz", ".zip"])
@pytest.mark.parametrize("stdout", [False, True])
@pytest.mark.parametrize("failure", ["tips", "late"])
@pytest.mark.parametrize("existing", [False, True])
def test_ensemble_failure_preserves_every_output(
    tmp_path, monkeypatch, capsys, stdout, failure, existing, suffix
):
    args = arguments(tmp_path)
    trees = tmp_path / "trees.nwk"
    trees.write_text(TREE if failure == "late" else TREE.replace("D:", "E:"))
    paths = {
        name: tmp_path / (name + suffix)
        for name in ["reference.tsv", "ensemble.tsv", "model.tsv"]
    }
    if existing:
        for path in paths.values():
            path.write_text("previous " + path.name)
    files = set(tmp_path.iterdir())
    if failure == "late":
        import nwkit.asr_tree_ensemble as module

        original = module.write_tree_ensemble

        def fail_after_fit(*args):
            original(*args)
            raise OSError("late ensemble failure")

        monkeypatch.setattr(module, "write_tree_ensemble", fail_after_fit)
    with pytest.raises((ValueError, OSError), match="tip set|late ensemble failure"):
        main(
            args
            + [
                "--model",
                "BM",
                "--sigma2",
                "1",
                "-o",
                "-" if stdout else str(paths["reference.tsv"]),
                "--model-out",
                str(paths["model.tsv"]),
                "--tree-ensemble",
                str(trees),
                "--tree-ensemble-out",
                str(paths["ensemble.tsv"]),
            ]
        )
    assert capsys.readouterr().out == ""
    for path in paths.values():
        if existing:
            assert path.read_text() == "previous " + path.name
        else:
            assert not path.exists()
    assert set(tmp_path.iterdir()) == files


def test_ensemble_publishes_stdout_and_figure(tmp_path, capsys):
    args = arguments(tmp_path)
    trees = tmp_path / "trees.nwk"
    trees.write_text(TREE)
    ensemble = tmp_path / "ensemble.tsv"
    figure = tmp_path / "figure.svg"
    main(
        args
        + [
            "--model",
            "BM",
            "--sigma2",
            "1",
            "-o",
            "-",
            "--tree-ensemble",
            str(trees),
            "--tree-ensemble-out",
            str(ensemble),
            "--figure-out",
            str(figure),
        ]
    )
    assert "branch_id\t" in capsys.readouterr().out
    assert len(pd.read_csv(ensemble, sep="\t")) == 7
    assert "<svg" in figure.read_text()


@pytest.mark.parametrize("failure", ["write", "flush"])
@pytest.mark.parametrize("suffix", [".tsv", ".tsv.gz", ".zip"])
def test_ensemble_stdout_failure_restores_previous_file(tmp_path, failure, suffix):
    args = arguments(tmp_path)
    trees = tmp_path / "trees.nwk"
    trees.write_text(TREE)
    ensemble = tmp_path / ("ensemble" + suffix)
    ensemble.write_text("previous ensemble")
    files = set(tmp_path.iterdir())

    class BrokenOutput:
        def write(self, value):
            if failure == "write":
                raise BrokenPipeError("closed consumer")
            return len(value)

        def flush(self):
            raise BrokenPipeError("closed consumer")

    with (
        redirect_stdout(BrokenOutput()),
        pytest.raises(BrokenPipeError, match="closed consumer"),
    ):
        main(
            args
            + [
                "--model",
                "BM",
                "--sigma2",
                "1",
                "-o",
                "-",
                "--tree-ensemble",
                str(trees),
                "--tree-ensemble-out",
                str(ensemble),
            ]
        )
    assert ensemble.read_text() == "previous ensemble"
    assert set(tmp_path.iterdir()) == files

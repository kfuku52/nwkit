import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from ete4 import Tree

from nwkit import output_transaction
from nwkit.branch_features import nwk2table
from nwkit.cli import main
from tests.test_mapdnds_mapping import reference_inputs


def inputs(tmp_path):
    tree, aln = reference_inputs(tmp_path)
    path = tmp_path / "in.nwk"
    path.write_text(tree.write(parser=1))
    return ["mapdnds", "-i", str(path), "--alignment", str(aln)]


FIXED = [
    "--fixed-branches",
    "yes",
    "--kappa",
    "2",
    "--omega",
    "0.2",
    "--gamma-shape",
    "0.5",
]


def test_joint_fit_and_replay(tmp_path, capsys):
    args = inputs(tmp_path)
    model = tmp_path / "fit.json"
    assert main([*args, "--fit-only", "yes", "--model-out", str(model)]) == 0
    assert capsys.readouterr().out == ""
    data = json.loads(model.read_text())
    assert data["fit"]["converged_starts"] == 1
    assert data["fit"]["boundary_parameters"] == ["gamma_shape"]
    tree = Tree(data["tree"], parser=1)
    assert tree.children[0].dist / tree.children[1].dist == pytest.approx(0.8)
    mapped = tmp_path / "branch.tsv"
    assert main([*args, "-o", str(mapped)]) == 0
    dn, ds = tmp_path / "dn.nwk", tmp_path / "ds.nwk"
    replay = ["mapdnds", "--alignment", args[-1], "--model-in", str(model)]
    for threads in ("1", "auto"):
        assert main([*replay, "--threads", threads]) == 0
        assert capsys.readouterr().out == mapped.read_text()
    assert (
        main(
            [
                *replay,
                "--threads",
                "2",
                "--dn-tree-out",
                str(dn),
                "--ds-tree-out",
                str(ds),
            ]
        )
        == 0
    )
    assert capsys.readouterr().out == mapped.read_text()
    rows = pd.read_csv(mapped, sep="\t")
    assert rows.branch_id.tolist() == list(range(6))
    for path, key in [(dn, "dn"), (ds, "ds")]:
        branches = nwk2table(str(path), attr="dist").dropna()
        np.testing.assert_allclose(branches.dist, rows[key], rtol=1e-12)
    with pytest.raises(ValueError, match="genetic code"):
        main([*replay, "--genetic-code", "2"])
    with pytest.raises(ValueError, match="supplies"):
        main([*replay, "--omega", "0.3"])
    aln = Path(args[-1])
    aln.write_text(aln.read_text().replace("AAA", "GGG", 1))
    with pytest.raises(ValueError, match="Alignment differs"):
        main(replay)


def test_counts_legacy_tree_output(tmp_path):
    dn = tmp_path / "count.nwk"
    table = tmp_path / "values.tsv"
    main(
        [
            *inputs(tmp_path),
            *FIXED,
            "--model",
            "YN98+F+G4",
            "--sites",
            "complete",
            "--tree-values",
            "counts",
            "--dn-tree-out",
            str(dn),
            "-o",
            str(table),
        ]
    )
    r = pd.read_csv(table, sep="\t")
    np.testing.assert_allclose(r.count_n, nwk2table(str(dn), attr="dist").dropna().dist)
    assert r.dn.iloc[1] == pytest.approx(0.0109179, rel=5e-6)
    assert r.count_n.iloc[1] == pytest.approx(1.02455, rel=5e-6)


def test_replay_rejects_changed_frequencies_or_units(tmp_path):
    args = inputs(tmp_path)
    model = tmp_path / "model.json"
    main([*args, *FIXED, "--fit-only", "yes", "--model-out", str(model)])
    data = json.loads(model.read_text())
    replay = ["mapdnds", "--alignment", args[-1], "--model-in", str(model)]
    data["frequencies"]["AAA"] *= 2
    model.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="frequencies"):
        main(replay)
    data["normalization"] = "counts"
    model.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="Invalid or incomplete"):
        main(replay)


@pytest.mark.parametrize(
    "options,message",
    [
        (["--genetic-code", "27"], "genetic code"),
        (["--threads", "0"], "threads"),
        (["--kappa", "0"], "positive"),
        (["--fixed-branches", "yes"], "requires"),
        (["--fit-only", "yes"], "requires"),
        (["--tree-values", "counts"], "tree output"),
        (["--model", "GY+F3X4", "--gamma-shape", "1"], "requires"),
        (["--dn-tree-out", "-"], "file path"),
    ],
)
def test_reject_invalid_options(tmp_path, options, message):
    with pytest.raises(ValueError, match=message):
        main([*inputs(tmp_path), *options])


@pytest.mark.parametrize(
    "newick,message",
    [
        ("[&U]((a:1,b:1):1,(c:1,d:1):1);", "rooted"),
        ("((a:1,b:1,c:1):1,d:1);", "bifurcating"),
        ("((a:1,b:1):1,(c:1,c:1):1);", "Duplicated"),
        ("((a:1,b:1):1,(c:1,e:1):1);", "match"),
        ("((a:1,b:1):1,(c:1,d:-1):1);", "nonnegative"),
        ("((a:1,b:1):1,(c:1,d):1);", "nonnegative"),
    ],
)
def test_bad_tree(tmp_path, newick, message):
    args = inputs(tmp_path)
    Path(args[2]).write_text(newick)
    with pytest.raises(ValueError, match=message):
        main(args)


def test_protect_files_and_rollback(tmp_path, monkeypatch):
    args = inputs(tmp_path) + FIXED
    with pytest.raises(ValueError, match="overwrite"):
        main([*args, "-o", args[2]])
    dn, ds = tmp_path / "dn", tmp_path / "ds"
    dn.write_text("original")
    with pytest.raises(ValueError, match="distinct|duplicate"):
        main([*args, "-o", str(dn), "--ds-tree-out", str(dn)])
    replace = output_transaction.replace_output

    def fail(source, target):
        if Path(target) == ds:
            raise OSError("injected")
        return replace(source, target)

    monkeypatch.setattr(output_transaction, "replace_output", fail)
    with pytest.raises(OSError, match="injected"):
        main([*args, "--dn-tree-out", str(dn), "--ds-tree-out", str(ds)])
    assert dn.read_text() == "original" and not ds.exists()


def test_complete_stop_column(tmp_path):
    args = inputs(tmp_path)
    path = Path(args[-1])
    path.write_text(path.read_text().replace("AAA", "TAA", 1))
    with pytest.raises(ValueError, match="Stop codon"):
        main([*args, *FIXED])
    main([*args, *FIXED, "--sites", "complete", "--model-out", str(tmp_path / "fit")])
    assert json.loads((tmp_path / "fit").read_text())["used_codons"] == 60

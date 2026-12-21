import gzip
import json
import os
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


def test_joint_fit_and_replay(tmp_path, capsys, monkeypatch):
    args = inputs(tmp_path)
    model = tmp_path / "fit.json"
    assert main([*args, "--fit-only", "yes", "--model-out", str(model)]) == 0
    assert capsys.readouterr().out == ""
    data = json.loads(model.read_text())
    assert data["fit"]["converged_starts"] == 1
    assert data["fit"]["boundary_parameters"] == ["gamma_shape"]
    tree = Tree(data["tree"], parser=1)
    assert tree.children[0].dist / tree.children[1].dist == pytest.approx(0.8)
    # Exercise the Windows pandas default even when testing on POSIX.
    monkeypatch.setattr(os, "linesep", "\r\n")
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


def test_direct_compressed_annotated_tree_and_replay(tmp_path):
    args = inputs(tmp_path)
    alignment = Path(args[-1])
    packed = alignment.with_suffix(".fa.gz")
    packed.write_bytes(gzip.compress(alignment.read_bytes()))
    args[-1] = str(packed)
    path = Path(args[2])
    path.write_text(
        "[&R](((a:0.09,b:0.12)AB:0.03[&&NHX:D=N])X:0.01,(c:0.06,d:0.14)CD:0.05)Root;"
    )
    with pytest.raises(ValueError, match="bifurcating"):
        main([*args, *FIXED])
    saved, result = tmp_path / "fit", tmp_path / "map"
    main(
        [
            *args,
            *FIXED,
            "--remove-singleton",
            "yes",
            "--model-out",
            str(saved),
            "-o",
            str(result),
        ]
    )
    branches = pd.read_table(result).set_index("node_name")
    assert set(branches.index) == set("abcd") | {"AB", "CD"}
    assert branches.loc["AB", "branch_length"] == pytest.approx(0.04)
    replay = ["mapdnds", "--model-in", str(saved), "--alignment", str(alignment)]
    check = tmp_path / "check"
    main([*replay, "-o", str(check)])
    assert check.read_bytes() == result.read_bytes()
    for options in [["--genetic-code-tsv", "unused"], ["--remove-singleton", "yes"]]:
        with pytest.raises(ValueError, match="supplies"):
            main([*replay, *options])
    path.write_text("(((a:0.09,b:0.12):0.05):-0.01,(c:0.06,d:0.14):0.05);")
    with pytest.raises(ValueError, match="nonnegative"):
        main([*args, *FIXED, "--remove-singleton", "yes"])
    path.write_text("((a:0.09,b:0.12)98:0.04,(c:0.06,d:0.14)97:0.05);")
    main([*args, *FIXED, "-o", str(check)])
    pd.testing.assert_frame_equal(
        pd.read_table(check).drop(columns="node_name"),
        pd.read_table(result).drop(columns="node_name"),
    )


def test_resolve_species_codes(tmp_path):
    codes = tmp_path / "codes.tsv"
    codes.write_text(
        "# optional overrides\nspecies\tgenetic_code\tsource\nGenus one\t11\ttest\nOther\t2\ttest\n",
        encoding="utf-8-sig",
    )
    labels = tmp_path / "labels.tsv"
    labels.write_text(
        "leaf_name\tspecies_label\n" + "".join(f"{n}\tGenus_one\n" for n in "abcd")
    )
    saved, audit = tmp_path / "fit", tmp_path / "audit"
    args = [
        *inputs(tmp_path),
        *FIXED,
        "--fit-only",
        "yes",
        "--model-out",
        str(saved),
        "--genetic-code-tsv",
        str(codes),
    ]
    with pytest.raises(ValueError, match="resolve all species"):
        main(args)
    mapped = [*args, "--species-map-tsv", str(labels)]
    main([*mapped, "--audit", str(audit)])
    assert json.loads(saved.read_text())["genetic_code"] == 11
    assert {"genetic_code_tsv", "species_map_tsv"} <= {
        row["argument"] for row in json.loads(audit.read_text())["inputs"]
    }
    for path in (codes, labels):
        with pytest.raises(ValueError, match="overwrite"):
            main([*mapped, "--model-out", str(path)])
    labels.write_text(labels.read_text().replace("a\tGenus_one", "a\tOther_name"))
    with pytest.raises(ValueError, match="one genetic code"):
        main(mapped)
    main([*mapped, "--genetic-code", "11"])
    assert json.loads(saved.read_text())["genetic_code"] == 11
    main([*args, "--species-regex", "^([a-d])$"])
    assert json.loads(saved.read_text())["genetic_code"] == 1


@pytest.mark.parametrize(
    "data,reason",
    [
        ("species\tcode\na\t1", "requires species"),
        ("species\tgenetic_code\na b\t1\na_b\t1", "Duplicate species"),
        ("species\tgenetic_code\na\tnone", "Invalid species"),
        ("species\tgenetic_code\n\t1", "Invalid species"),
    ],
)
def test_invalid_species_codes(tmp_path, data, reason):
    codes = tmp_path / "codes.tsv"
    codes.write_text(data)
    with pytest.raises(ValueError, match=reason):
        main([*inputs(tmp_path), *FIXED, "--genetic-code-tsv", str(codes)])

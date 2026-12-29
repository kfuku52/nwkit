"""Exercise every command's real parser and handler with small offline inputs."""

import json

import pandas as pd
import pytest

from nwkit.cli import main
from nwkit.util import read_tree

pytestmark = pytest.mark.integration

CASES = {
    "gene-tree-search": ["--species-tree", "{tree}", "--species-parser", "taxonomic"],
    "mul-reconcile": ["--species-tree", "{tree}", "--species-parser", "taxonomic"],
    "mapdnds": [
        "--alignment",
        "{alignment}",
        "--fixed-branches",
        "yes",
        "--kappa",
        "2",
        "--omega",
        "0.3",
        "--gamma-shape",
        "1",
    ],
    "ksd": [],
    "ksrate": ["--ks-tsv", "{ks}", "--bootstrap", "9"],
    "wgd-tree": [
        "--species-tree",
        "{tree}",
        "--count-model",
        "{count_model}",
        "--species-parser",
        "taxonomic",
    ],
    "wgd-detection": [
        "--counts-out",
        "{fit_counts}",
        "--report-out",
        "{detection_report}",
        "--panel-fraction",
        "0.5",
    ],
    "wgd-count": [
        "--counts",
        "{counts}",
        "--candidate-branches",
        "1",
        "--event-fractions",
        "0.5",
        "--family-gamma-shape",
        "none",
        "--rate-model",
        "homogeneous",
        "--max-states",
        "64",
    ],
    "regress-scan": [
        "--tree",
        "{tree}",
        "--data",
        "{data}",
        "--responses",
        "x,y",
        "--foreground",
        "foreground",
        "--replicates",
        "19",
    ],
    "regress-select": [
        "--input-rooted",
        "yes",
        "--tree",
        "{tree}",
        "--data",
        "{data}",
        "--folds",
        "{folds}",
        "--response",
        "y",
        "--predictors",
        "x",
        "--strengths",
        "0.1",
        "--l1-ratios",
        "0.5",
    ],
    "dtt": ["--trait", "{data}", "--columns", "x,y", "--n-sim", "9"],
    "pca": ["--trait", "{data}", "--columns", "x,y"],
    "signal": ["--trait", "{data}", "--columns", "x", "--n-sim", "9"],
    "shift": ["--trait", "{data}", "--state-column", "x", "--model-out", "{model}"],
    "shift-simulate": [
        "--parameters",
        "{simulation}",
        "--truth-out",
        "{model}",
        "--input-rooted",
        "yes",
    ],
    "annotate": ["--table", "{data}"],
    "asr": ["--trait", "{data}", "--state-column", "state", "--rate", "0.2"],
    "asrcompare": [
        "--trait",
        "{data}",
        "--state-column",
        "state",
        "--models",
        "ER,ARD",
        "--figure-out",
        "{pdf}",
    ],
    "constrain": ["--backbone", "user", "--species-list", "{species}"],
    "collapse": ["--max-dist", "0.5"],
    "compose": ["--length-source", "{other}"],
    "cladefreq": [],
    "consensus": [],
    "convert": [],
    "contrast": ["--trait", "{data}", "--columns", "x"],
    "diff": ["-i2", "{other}"],
    "dist": ["-i2", "{other}"],
    "draw": ["--species-overlap-node-plot", "no"],
    "drop": [],
    "info": [],
    "image": [
        "--source",
        "wikimedia",
        "--out-dir",
        "{images}",
        "--download-dir",
        "{downloads}",
    ],
    "intersection": ["-i2", "{other}"],
    "label": [],
    "rename": ["--pattern", "Genus_a", "--replacement", "Renamed_a"],
    "reconcile": ["--species-tree", "{tree}"],
    "radte-compare": [
        "--fixed-prefix",
        "{tree}",
        "--bounded-prefix",
        "{tree}",
        "--ensemble-prefix",
        "{tree}",
        "--species-tree",
        "{tree}",
    ],
    "radte": [
        "--species-tree",
        "{tree}",
        "--gene-tree",
        "{tree}",
        "--reconcile",
        "lca",
    ],
    "regress": [
        "--tree",
        "{tree}",
        "--data",
        "{data}",
        "--responses",
        "y",
        "--predictors",
        "x",
        "--evolution-model",
        "independent",
    ],
    "mark": ["--insert-text", "marked"],
    "mcmctree-tree": [
        "--left-species",
        "Genus_a",
        "--right-species",
        "Genus_b",
        "--lower-bound",
        "1",
    ],
    "monophyly": [],
    "nhx2nwk": [],
    "nwk2table": [],
    "printlabel": [],
    "prune": ["--pattern", "Genus_a"],
    "rescale": ["--factor", "2"],
    "root": ["--method", "midpoint"],
    "rootcompare": ["--methods", "midpoint", "--figure-out", "{pdf}"],
    "sanitize": [],
    "shuffle": ["--seed", "1"],
    "skim": ["--seed", "1"],
    "sample": [],
    "subtree": ["--leaves", "Genus_a,Genus_b"],
    "transfer": ["-i2", "{other}"],
    "validate": [],
    "table2nwk": [],
    "nj": [],
    "help": ["asr"],
}

TABLE_COLUMNS = {
    "gene-tree-search": "candidate_id",
    "mul-reconcile": "score",
    "mapdnds": "omega",
    "ksd": "Ks",
    "ksrate": "corrected_ks",
    "wgd-detection": "detection_probability",
    "wgd-count": "count_support",
    "wgd-tree": "conditional_wgd_probability",
    "dtt": "relative_disparity",
    "pca": "PC1",
    "signal": "estimate",
    "shift": "regime",
    "shift-simulate": "replicate",
    "asr": "map_state",
    "asrcompare": "model",
    "cladefreq": "frequency",
    "contrast": "standardized_contrast",
    "diff": "status",
    "dist": "metric",
    "reconcile": "event_type",
    "regress": "coefficient",
    "regress-scan": "p_global",
    "monophyly": "status",
    "nwk2table": "branch_id",
    "rootcompare": "method",
    "validate": "tree_id",
}


@pytest.mark.parametrize("command", CASES)
def test_command_parser_reaches_its_real_handler(
    command, tmp_path, monkeypatch, capsys
):
    names = [f"Genus_{letter}" for letter in "abcde"]
    tree = tmp_path / "tree.nwk"
    tree.write_text("(((Genus_a:1,Genus_b:1):1,Genus_c:2):1,(Genus_d:1,Genus_e:1):2);")
    other = tmp_path / "other.nwk"
    other.write_text(tree.read_text())
    data = tmp_path / "data.tsv"
    pd.DataFrame(
        {
            "leaf_name": names,
            "x": [1, 2, 3, 4, 5],
            "y": [2, 5, 5, 9, 8],
            "state": ["x", "x", "y", "y", "y"],
        }
    ).to_csv(data, sep="\t", index=False)
    folds = tmp_path / "folds.tsv"
    counts = tmp_path / "counts.tsv"
    count_model = tmp_path / "count_model.json"
    if command == "wgd-tree":
        from tests.test_wgd_tree import model

        count_model.write_text(json.dumps(model(tree)))
    ks = tmp_path / "ks.tsv"
    pd.DataFrame(
        [
            {"species_a": a, "species_b": b, "family_id": "f1", "ks": 0.5}
            for i, a in enumerate(names)
            for b in names[i + 1 :]
        ]
    ).to_csv(ks, sep="\t", index=False)
    pd.DataFrame(
        {"family_id": ["f1", "f2", "f3"], **{name: [1, 2, 1] for name in names}}
    ).to_csv(counts, sep="\t", index=False)
    if command == "regress-scan":
        table = pd.read_csv(data, sep="\t")
        table["foreground"] = [1, 1, 0, 1, 0]
        table.to_csv(data, sep="\t", index=False)
    if command == "regress-select":
        names = [f"Genus_{i}" for i in range(12)]
        tree.write_text("(" + ",".join(f"{name}:1" for name in names) + ");")
        pd.DataFrame(
            {
                "leaf_name": names,
                "x": range(12),
                "y": [i + (i % 3) * 0.2 for i in range(12)],
            }
        ).to_csv(data, sep="\t", index=False)
        pd.DataFrame(
            {"leaf_name": names, "fold": [str(i // 4) for i in range(12)]}
        ).to_csv(folds, sep="\t", index=False)
    species = tmp_path / "species.txt"
    species.write_text("\n".join(names) + "\n")
    simulation = tmp_path / "simulation.json"
    simulation.write_text(
        json.dumps(
            {
                "trait_names": ["x", "y"],
                "alpha": 1.0,
                "process_tip_covariance": [[1.0, 0.5], [0.5, 1.0]],
                "regime_optima": [[0.0, 0.0]],
            }
        )
    )
    alignment = tmp_path / "alignment.fa"
    if command in {"ksd", "mapdnds"}:
        alignment.write_text("".join(f">{name}\nAAAGCTACC\n" for name in names))
    paths = {
        "alignment": alignment,
        "tree": tree,
        "counts": counts,
        "fit_counts": tmp_path / "fit.tsv",
        "detection_report": tmp_path / "detection.tsv",
        "count_model": count_model,
        "ks": ks,
        "folds": folds,
        "other": other,
        "data": data,
        "species": species,
        "images": tmp_path / "images",
        "downloads": tmp_path / "downloads",
        "pdf": tmp_path / "roots.pdf",
        "model": tmp_path / "model.json",
        "simulation": simulation,
    }
    arguments = [command, *(argument.format(**paths) for argument in CASES[command])]
    if command == "shift":
        from tests.test_shift import fake_backend

        monkeypatch.setattr("nwkit.shift.run_backend", fake_backend)
    if command == "regress-select":
        prefix = tmp_path / "selection"
        assert main([*arguments, "--out-prefix", str(prefix)]) == 0
        coefficients = pd.read_csv(str(prefix) + ".coefficients.tsv", sep="\t")
        assert "coefficient" in coefficients
        assert not any("p_value" in name for name in coefficients)
        return
    if command == "radte-compare":
        with pytest.raises(FileNotFoundError, match="manifest"):
            main([*arguments, "--out-prefix", str(tmp_path / "comparison")])
        return
    if command == "radte":
        prefix = tmp_path / "radte"
        main([*arguments, "--out-prefix", str(prefix)])
        assert prefix.with_suffix(".dated.nwk").is_file()
        assert json.loads(prefix.with_suffix(".manifest.json").read_text())[
            "shared_speciation_ages"
        ]
        return
    if command == "help":
        with pytest.raises(SystemExit) as exc:
            main(arguments)
        assert exc.value.code == 0
        assert "--root-prior" in capsys.readouterr().out
        return
    if command == "image":
        # The only external boundary in these cases: a provider with no hits.
        monkeypatch.setattr(
            "nwkit.image.provider_json_request", lambda *args, **kwargs: {}
        )
        arguments += ["-i", str(tree)]
        main(arguments)
        manifests = list(paths["images"].glob("*.tsv"))
        assert manifests
        assert any("leaf_name" in path.read_text() for path in manifests)
        return
    output = tmp_path / ("drawing.svg" if command == "draw" else "result.txt")
    if command == "nj":
        table = tmp_path / "distances.tsv"
        table.write_text("taxon\tA\tB\tC\nA\t0\t1\t2\nB\t1\t0\t2\nC\t2\t2\t0\n")
        arguments += ["-i", str(table)]
    elif command == "ksd":
        arguments += ["-i", str(alignment)]
    elif command == "table2nwk":
        table = tmp_path / "tree.tsv"
        main(["nwk2table", "-i", str(tree), "-o", str(table)])
        arguments += ["-i", str(table)]
    elif command == "wgd-detection":
        arguments += ["-i", str(counts)]
    elif command not in {"regress", "regress-scan"}:
        arguments += ["-i", str(tree)]
    arguments += ["-o", str(output)]
    main(arguments)
    assert output.is_file() and output.stat().st_size > 0
    if command in TABLE_COLUMNS:
        frame = pd.read_csv(output, sep="\t")
        assert TABLE_COLUMNS[command] in frame.columns
        if command in {"asrcompare", "rootcompare"}:
            assert paths["pdf"].read_bytes().startswith(b"%PDF")
    elif command == "draw":
        assert "<svg" in output.read_text()
    elif command not in {"info", "printlabel", "mcmctree-tree"}:
        result = read_tree(str(output), "auto", True, quiet=True)
        assert list(result.leaves())


@pytest.mark.parametrize(
    "arguments",
    [
        ["--version"],
        ["--help"],
        ["regress", "--help"],
        ["regress-select", "--help"],
        ["regress-scan", "--help"],
    ],
)
def test_help_and_version_do_not_import_numerical_libraries(arguments):
    import subprocess
    import sys

    code = """import json, sys
from nwkit.cli import main
try:
    main(sys.argv[1:])
except SystemExit as exc:
    assert exc.code in (None, 0)
print(json.dumps(sorted(set(sys.modules) & {'numpy', 'pandas', 'scipy', 'ete4', 'matplotlib'})))
"""
    result = subprocess.run(
        [sys.executable, "-c", code, *arguments],
        check=True,
        text=True,
        capture_output=True,
    )
    assert json.loads(result.stdout.splitlines()[-1]) == []


@pytest.mark.parametrize(
    "arguments",
    [
        ["root", "--method", "mad", "--infile", "(A:1,B:1,C:1);"],
        ["reconcile", "--infile", "(A_a_1,B_b_1);", "--species-tree", "(A_a,B_b);"],
        ["info", "--infile", "(A,B);"],
    ],
)
def test_tree_console_skips_unused_statistics_and_restores_imports(arguments):
    import subprocess
    import sys

    code = """import sys
from nwkit.cli import main
assert main() is None
assert 'scipy.stats' not in sys.modules
assert 'pandas' not in sys.modules
from scipy.stats import chi2
assert 0 < chi2.cdf(1, 2) < 1
"""
    result = subprocess.run(
        [sys.executable, "-c", code, *arguments], capture_output=True, text=True
    )
    assert result.returncode == 0, result.stderr


def test_tree_backend_import_failure_removes_temporary_finder(monkeypatch):
    import importlib
    import sys

    from nwkit.cli import _preload_tree_backend

    before = list(sys.meta_path)

    def fail(name):
        assert name == "ete4"
        raise ImportError("broken ete4 installation")

    with monkeypatch.context() as patch:
        patch.delitem(sys.modules, "ete4", raising=False)
        patch.delitem(sys.modules, "scipy.stats", raising=False)
        patch.setattr(importlib, "import_module", fail)
        with pytest.raises(ImportError, match="broken ete4 installation"):
            _preload_tree_backend()
    assert sys.meta_path == before


def test_non_graphical_analysis_without_plot_packages(tmp_path):
    import subprocess
    import sys

    traits = tmp_path / "traits.tsv"
    traits.write_text("leaf_name\tx\nA\t1\nB\t1.4\nC\t2\nD\t\n")
    code = """import sys
for module in ("matplotlib", "PIL", "cairosvg"):
    sys.modules[module] = None

from types import SimpleNamespace
from ete4 import Tree
from nwkit.cli import main
from nwkit.radte_compare import comparison_table
from nwkit.reconciliation_html import _svg
from nwkit.root_compare import evaluate_root_compare_methods

tree = "((A:1,B:1):1,(C:1,D:1):1);"
result = evaluate_root_compare_methods(Tree(tree), ["midpoint"], SimpleNamespace(), False)
assert result[0].status == "ok"
main(["reconcile", "-i", "(A_a_1,B_b_1);", "--species-tree", "(A_a,B_b);"])
main(["asr", "-i", tree, "--trait", sys.argv[1], "--state-column", "x",
      "--trait-type", "continuous", "--model", "BM", "--output", "summary",
      "-o", sys.argv[2]])
"""
    output = tmp_path / "asr.tsv"
    result = subprocess.run(
        [sys.executable, "-c", code, str(traits), str(output)],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    assert len(pd.read_csv(output, sep="\t")) == 7


@pytest.mark.parametrize(
    "arguments",
    [
        ["draw"],
        ["rootcompare", "--figure-out", "tree.pdf"],
        ["asr", "--trait", "traits.tsv", "--map-figure-out", "map.pdf"],
        ["pca", "--trait", "traits.tsv", "--columns", "x,y", "--figure-out", "pca.pdf"],
        ["radte-compare", *CASES["radte-compare"], "--out-prefix", "result"],
    ],
)
def test_missing_plot_extra_fails_before_reading_inputs(
    arguments, monkeypatch, tmp_path
):
    import sys

    monkeypatch.chdir(tmp_path)
    monkeypatch.setitem(sys.modules, "matplotlib", None)
    with pytest.raises(
        RuntimeError, match=r"nwkit\[plot\].*pip install.*conda install"
    ):
        main(arguments)
    assert not list(tmp_path.iterdir())


def test_missing_pillow_before_image_processing(monkeypatch, tmp_path):
    import sys

    monkeypatch.setitem(sys.modules, "PIL", None)
    with pytest.raises(RuntimeError, match="pip install Pillow"):
        main(["image", "--out-dir", str(tmp_path / "media"), "--max-edge", "128"])
    assert not list(tmp_path.iterdir())

import io
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from nwkit.cli import main
from nwkit.discrete_observation import apply_discrete_observation_model


@pytest.mark.parametrize(
    "option, key",
    [("tip_likelihoods", "leaf_name"), ("misclassification_matrix", "state")],
)
@pytest.mark.parametrize(
    "row, message",
    [
        ('1\t0.2\t"0.8', "Malformed TSV"),
        ("1\tbad", "expected 3 fields, got 2"),
        ("1\t0.2\t0.8\t", "expected 3 fields, got 4"),
        ("", "expected 3 fields, got 0"),
    ],
)
def test_invalid_discrete_observation_row(tmp_path, option, key, row, message):
    path = tmp_path / "observations.tsv"
    path.write_text(f"{key}\t0\t1\n0\t0.9\t0.1\n{row}\n")
    with pytest.raises(ValueError, match=message) as error:
        apply_discrete_observation_model(
            ["0", "1"], {"0": [1, 0], "1": [0, 1]}, SimpleNamespace(**{option: path})
        )
    assert f"{path}, line 3" in str(error.value)


@pytest.mark.parametrize(
    "header, message",
    [('leaf_name\t0\t"1', "Malformed TSV"), ("leaf_name\t1\t0", "header")],
)
def test_invalid_tip_likelihood_header(tmp_path, header, message):
    path = tmp_path / "likelihoods.tsv"
    path.write_text(header)
    with pytest.raises(ValueError, match=message) as error:
        apply_discrete_observation_model(
            ["0", "1"], {"a": [1, 0]}, SimpleNamespace(tip_likelihoods=path)
        )
    assert f"{path}, line 1" in str(error.value)


@pytest.mark.parametrize(
    "option, key, expected",
    [
        ("tip_likelihoods", "leaf_name", [0.9, 0.1]),
        ("misclassification_matrix", "state", [0.9, 0.2]),
    ],
)
def test_discrete_observation_tables_accept_bom_and_quotes(
    tmp_path, option, key, expected
):
    path = tmp_path / "observations.tsv"
    path.write_text(
        f'"{key}"\t"0"\t"1"\n"0"\t0.9\t"0.1"\n"1"\t0.2\t"0.8"\n',
        encoding="utf-8-sig",
    )
    result = apply_discrete_observation_model(
        ["0", "1"], {"0": [1, 0], "1": [0, 1]}, SimpleNamespace(**{option: path})
    )
    assert result["0"] == pytest.approx(expected)


def test_misclassification_orientation_and_missing(tmp_path):
    path = tmp_path / "matrix.tsv"
    path.write_text("state\t0\t1\n0\t0.9\t0.1\n1\t0.2\t0.8\n")
    actual = apply_discrete_observation_model(
        ["0", "1"],
        {"a": [1, 0], "b": [0, 1], "c": [1, 1]},
        SimpleNamespace(misclassification_matrix=path),
    )
    assert actual["a"] == pytest.approx([0.9, 0.2])
    assert actual["b"] == pytest.approx([0.1, 0.8])
    assert actual["c"] == pytest.approx([1, 1])


@pytest.mark.parametrize(
    "row", ["a\t0\t0", "a\tNaN\t1", "a\t-0.1\t1", "a\t0.2\t1.2", "unknown\t0.2\t0.8"]
)
def test_invalid_tip_likelihoods_rejected(tmp_path, row):
    path = tmp_path / "likelihoods.tsv"
    path.write_text("leaf_name\t0\t1\n" + row + "\n")
    with pytest.raises(ValueError):
        apply_discrete_observation_model(
            ["0", "1"], {"a": [1, 0]}, SimpleNamespace(tip_likelihoods=path)
        )


@pytest.mark.integration
def test_discrete_observation_cli_and_comparison_consistent(tmp_path):
    traits = tmp_path / "traits.tsv"
    traits.write_text("leaf_name\tstate\nA\t0\nB\t1\nC\t0\n")
    likelihoods = tmp_path / "likelihoods.tsv"
    likelihoods.write_text("leaf_name\t0\t1\nA\t0.6\t0.4\nB\t0.3\t0.7\nC\t0.8\t0.2\n")
    options = [
        "-i",
        "(A:1,B:1,C:1)R;",
        "--input-rooted",
        "yes",
        "--trait",
        str(traits),
        "--trait-type",
        "discrete",
        "--state-column",
        "state",
        "--states",
        "0,1",
        "--tip-likelihoods",
        str(likelihoods),
        "--rate",
        "0.4",
    ]
    main(
        [
            "asr",
            *options,
            "--model",
            "ER",
            "--model-out",
            str(tmp_path / "model.tsv"),
            "-o",
            str(tmp_path / "asr.tsv"),
        ]
    )
    main(
        ["asrcompare", *options, "--models", "ER", "-o", str(tmp_path / "compare.tsv")]
    )
    model = pd.read_csv(tmp_path / "model.tsv", sep="\t")
    comparison = pd.read_csv(tmp_path / "compare.tsv", sep="\t")
    assert comparison.log_likelihood.iloc[0] == pytest.approx(
        model.log_likelihood.iloc[0]
    )
    output = pd.read_csv(tmp_path / "asr.tsv", sep="\t")
    probabilities = output.filter(regex="^p_").to_numpy()
    assert probabilities.size
    assert np.all((probabilities > 0) & (probabilities < 1))


@pytest.mark.integration
def test_tip_likelihood_stdin_is_reused_only_within_one_ensemble(tmp_path, monkeypatch):
    tree = "((A:1,B:1):1,(C:1,D:1):1)R;"
    trees = tmp_path / "trees.nwk"
    trees.write_text(tree + "\n((A:1,C:1):1,(B:1,D:1):1)R;\n")
    traits = tmp_path / "traits.tsv"
    traits.write_text("leaf_name\tstate\nA\ta\nB\ta\nC\tb\nD\tb\n")
    result = tmp_path / "result.tsv"
    ensemble = tmp_path / "ensemble.tsv"
    args = [
        "asr",
        "-i",
        tree,
        "--trait",
        str(traits),
        "--state-column",
        "state",
        "--model",
        "ER",
        "--rate",
        "0.4",
        "--tree-ensemble",
        str(trees),
        "--tree-ensemble-out",
        str(ensemble),
        "-o",
        str(result),
        "--tip-likelihoods",
        "-",
    ]
    header = "leaf_name\ta\tb\n"
    monkeypatch.setattr(sys, "stdin", io.StringIO(header + "A\t0.6\t0.4\n"))
    main(args)
    original = result.read_bytes(), ensemble.read_bytes()

    monkeypatch.setattr(sys, "stdin", io.StringIO(header + 'A\t0.6\t"0.4\n'))
    with pytest.raises(ValueError, match="Malformed TSV in -, line 2"):
        main(args)
    assert (result.read_bytes(), ensemble.read_bytes()) == original

    monkeypatch.setattr(sys, "stdin", io.StringIO(header + "A\t0.1\t0.9\n"))
    main(args)
    assert result.read_bytes() != original[0]
    assert ensemble.read_bytes() != original[1]

"""Reproducible, paired synthetic examples with retained trial denominators."""

import importlib.util
import json
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from ete4 import Tree

_spec = importlib.util.spec_from_file_location(
    "validate_regression_scan",
    Path(__file__).resolve().parents[1] / "tools" / "validate_regression_scan.py",
)
study = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(study)


def test_reference_step_up_retains_inclusive_last_rank():
    harmonic = Fraction(7129, 2520)
    boundary = 126 / 7129
    assert study._cutoff([boundary] * 9, 0.05, harmonic) == boundary
    assert study._cutoff([boundary] * 9, np.nextafter(0.05, 0), harmonic) == 0


def test_signed_localization_ties_missed_trials_and_false_discoveries():
    components = [
        SimpleNamespace(direction=sign, k=k, statistic=score, calibrated_p=p)
        for sign, k, score, p in [
            ("positive", 1, 3, 0.04),
            ("negative", 1, 4, 0.04),
            ("positive", 2, 3, 0.07),
        ]
    ]
    clades = [
        SimpleNamespace(descendant_taxa=name, score=score)
        for name, score in [("a", 3), ("b", 3), ("c", -4)]
    ]
    k, tied = study._members(components, clades, 0.05)
    assert k == 1 and tied == {"a": 1, "b": 1, "c": -1}
    assert study._members(components, clades, 0.03) == (0, {})

    def row(p, selected):
        return dict(
            p=p,
            minimum=0.001,
            k=int(bool(selected)),
            selected=selected,
            bh=p <= 0.05,
            by=p == 0.001,
            by_k=int(p == 0.001),
            by_selected=selected if p == 0.001 else {},
        )

    truth = {"a": 1, "b": -1}
    records = []
    for null, shifted in [
        (row(0.6, {}), row(0.001, truth)),
        (row(0.02, {"a": 1}), row(0.04, tied)),
        (row(0.7, {}), row(0.8, {})),
    ]:
        trial = {m: {"null": null, "shifted": shifted} for m in study.METHODS}
        trial["truth"] = {"null": {}, "shifted": truth}
        records.append(trial)
    result = study._summarize(records, ["null", "shifted"], 0.05)
    for mode in study.MODES:
        entry = result[mode]["shifted"]
        metrics = entry["localization"]
        assert (metrics["selected"], metrics["signed_true"]) == (5, 3)
        assert metrics["precision"] == 3 / 5
        assert metrics["recall"] == 3 / 6
        assert metrics["exact_on_rejection"] == 1 / 2
        assert entry["by_localization"]["recall"] == 2 / 6
        assert result[mode]["bh_fdr"] == 1 / 6
        assert result[mode]["by_fdr"] == 0


@pytest.mark.parametrize(
    "option,value",
    [
        ("--trials", "0"),
        ("--replicates", "0"),
        ("--min-support", "0"),
        ("--min-support", "11"),
        ("--seed", "-1"),
        ("--effect", "inf"),
        ("--alpha", "0"),
    ],
)
def test_invalid_study_options_leave_no_results(tmp_path, option, value):
    output = tmp_path / "invalid"
    with pytest.raises(SystemExit) as exc:
        study.main(["--output", str(output), option, value])
    assert exc.value.code == 2
    assert not output.exists()


def test_ten_clade_generator_truth_and_paired_effects():
    tree = Tree(study._newick(study.NAMES) + ";")
    loadings = study._geometry(tree)
    assert np.linalg.matrix_rank(loadings) == 40
    args = tree, loadings, study.FIXED, study.CASES, 17, 5
    data, truth = study._data(*args, 4.0)
    baseline, same_truth = study._data(*args, 0.0)
    assert truth == same_truth
    assert [len(truth[c]) for c in study.CASES] == [0, 1, 3, 5, 6, 8, 10, 6, 10]
    for case, changes in truth.items():
        increments = np.zeros(40)
        for group, sign in changes.items():
            assert set(group.split(",")) <= set(data.leaf_name[data.foreground == 1])
            increments[data.leaf_name.isin(group.split(","))] = sign * 4
        np.testing.assert_allclose(data[case] - baseline[case], increments, atol=1e-14)
        if case.startswith("opposed"):
            assert sum(changes.values()) == 0
        else:
            assert abs(sum(changes.values())) == len(changes)


def test_study_keeps_historical_range_and_pairs_other_minima(tmp_path, monkeypatch):
    scan = study.regress_scan
    seen = []

    def check_range(*args, **kwargs):
        result = scan(*args, **kwargs)
        seen.append((kwargs["mode"], kwargs["min_support"], set(result.components.k)))
        return result

    monkeypatch.setattr(study, "regress_scan", check_range)
    trials = []
    for label, options in (
        ("historical", []),
        ("one", ["--min-support", "1"]),
        ("two", ["--min-support", "2"]),
        ("five", ["--min-support", "5"]),
    ):
        folder = tmp_path / label
        assert (
            study.main(
                [
                    "--output",
                    str(folder),
                    "--trials",
                    "1",
                    "--replicates",
                    "79",
                    *options,
                ]
            )
            == 0
        )
        protocol = json.loads((folder / "protocol.json").read_text())
        minimum = int(options[-1]) if options else 1
        assert protocol["min_support"] == minimum
        assert seen[-2:] == [
            (mode, minimum, set(range(minimum, 11))) for mode in study.MODES
        ]
        trials.append(json.loads((folder / "trials.jsonl").read_text()))
    assert trials[0] == trials[1]
    for key in ("input_sha256", "foreground", "truth", "pooled"):
        assert all(trial[key] == trials[0][key] for trial in trials[1:])


@pytest.mark.parametrize(
    "null,catalog",
    [("parametric-bootstrap", "mixed"), ("conditional-ctmc", "all-null")],
)
def test_study_repeats_with_complete_denominators(tmp_path, null, catalog):
    args = [
        "--seed",
        "232",
        "--trials",
        "2",
        "--replicates",
        "39",
        "--null-model",
        null,
        "--catalog",
        catalog,
    ]
    first, second = tmp_path / "first", tmp_path / "second"
    for directory in (first, second):
        assert study.main([*args, "--output", str(directory)]) == 0
    for name in ("protocol.json", "trials.jsonl", "summary.json"):
        assert (first / name).read_bytes() == (second / name).read_bytes()
    with pytest.raises(FileExistsError):
        study.main([*args, "--output", str(first)])
    protocol = json.loads((first / "protocol.json").read_text())
    assert protocol["min_support"] == 1
    assert protocol["resolution"] == 1 / 40
    assert protocol["nwkit"] and protocol["ete4"]
    records = list(map(json.loads, (first / "trials.jsonl").read_text().splitlines()))
    assert len(records) == 2
    summary = json.loads((first / "summary.json").read_text())
    assert set(summary) == set(study.METHODS)
    for record in records:
        assert sum(record["foreground"]) == 20
        if catalog == "all-null":
            assert not any(record["truth"].values())
    for method in study.METHODS:
        for case in protocol["cases"]:
            ps = [row[method][case]["p"] for row in records]
            if method != "pooled":
                np.testing.assert_allclose(
                    np.rint(np.array(ps) * 40), np.array(ps) * 40
                )
                assert min(ps) >= protocol["resolution"]
            entry = summary[method][case]
            assert entry["hits"] == sum(p <= 0.05 for p in ps)
            assert entry["rate"] == entry["hits"] / 2
            assert entry["by_hits"] <= entry["bh_hits"] <= entry["hits"]
            if catalog == "all-null" and method != "pooled":
                assert entry["localization"]["signed_true"] == 0
                assert entry["localization"]["recall"] is None


def test_incomplete_study_stops_without_a_success_summary(tmp_path, monkeypatch):
    directory = tmp_path / "failed"
    run = study._trial

    def fail_second(*args):
        if args[-1] == 1:
            raise ValueError("injected study failure")
        return run(*args)

    monkeypatch.setattr(study, "_trial", fail_second)
    with pytest.raises(RuntimeError, match="Trial 1 failed"):
        study.main(["--trials", "2", "--replicates", "19", "--output", str(directory)])
    assert (directory / "protocol.json").is_file()
    assert len((directory / "trials.jsonl").read_text().splitlines()) == 1
    assert not (directory / "summary.json").exists()

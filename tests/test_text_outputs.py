import csv
import os

import pytest

from nwkit import output_transaction
from nwkit.cli import main

TREE = "((A:1,B:1):1,(C:1,猫:1):1);"
INFO = ["info", "-i", TREE]
LABELS = ["printlabel", "-i", TREE, "-t", "leaf"]
DIST = ["dist", "-i", TREE, "-i2", TREE]
LEGACY_RF = [*DIST, "-d", "RF"]
LONG_RF = [*DIST, "--metric", "rf"]
HEADER = "metric\tcomparison\tnum_taxa\tdistance\tmax_distance\n"


def _check_failed_output(argv, tmp_path, existing):
    report = tmp_path / "report.txt"
    if existing:
        report.write_bytes(b"previous\n")
    with pytest.raises(OSError, match="injected"):
        main([*argv, "-o", str(report)])
    if existing:
        assert report.read_bytes() == b"previous\n"
    assert list(tmp_path.iterdir()) == ([report] if existing else [])


@pytest.mark.parametrize("existing", [True, False])
def test_dist_failure_after_header(tmp_path, monkeypatch, existing):
    def fail_rows(self, rows):
        raise OSError("injected failure after header")

    monkeypatch.setattr(csv.DictWriter, "writerows", fail_rows)
    _check_failed_output(LONG_RF, tmp_path, existing)


@pytest.fixture
def fail_after_replacement(monkeypatch):
    replace = output_transaction.replace_output

    def fail_once(source, target):
        monkeypatch.setattr(output_transaction, "replace_output", replace)
        replace(source, target)
        raise OSError("injected failure after replacement")

    monkeypatch.setattr(output_transaction, "replace_output", fail_once)


@pytest.mark.parametrize("argv", [INFO, LABELS, LEGACY_RF, LONG_RF])
@pytest.mark.parametrize("existing", [True, False])
def test_report_rollback_after_replacement(
    argv, tmp_path, fail_after_replacement, existing
):
    _check_failed_output(argv, tmp_path, existing)


@pytest.mark.parametrize(
    "argv,expected,newline",
    [
        (INFO, None, os.linesep),
        (LABELS, "A\nB\nC\n猫\n", os.linesep),
        ([*LABELS, "-p", "missing"], "", os.linesep),
        (LEGACY_RF, "rf_dist\tmax_rf_dist\n0\t4\n", os.linesep),
        (LONG_RF, HEADER + "rf\trooted\t4\t0\t4\n", "\n"),
    ],
)
def test_report_bytes_and_stdout(argv, expected, newline, tmp_path, capsys):
    main([*argv, "-o", "-"])
    text = capsys.readouterr().out
    if expected is None:
        assert text.endswith("Species names: A, B, C, 猫\n")
    else:
        assert text == expected

    report = tmp_path / "report.txt"
    report.write_bytes(b"previous\n")
    main([*argv, "-o", str(report)])
    assert capsys.readouterr().out == ""
    assert report.read_bytes() == text.replace("\n", newline).encode("utf-8")


@pytest.fixture(params=["manual", "point", "ci"])
def calibration(request, monkeypatch):
    mode = request.param
    if mode == "manual":
        tips = ["--left-species", "A", "--right-species", "B"]
        argv = ["mcmctree-tree", "-i", TREE, *tips, "--lower-bound", "1"]
        return argv, "((A,B)'L(1, 0.1, 1, 0.025)',(C,猫));"

    constraint = "'@5'" if mode == "point" else "'B(4, 6, 0.025, 0.025)'"

    def offline_timetree(tree, args):
        assert args.timetree == mode
        tree.name = constraint
        return tree

    monkeypatch.setattr("nwkit.mcmctree.add_timetree_constraint", offline_timetree)
    argv = ["mcmctree", "-i", TREE, "--timetree", mode]
    return argv, f"((A,B),(C,猫)){constraint};"


@pytest.mark.parametrize("existing", [True, False])
def test_calibration_rollback_after_replacement(
    calibration, tmp_path, fail_after_replacement, existing
):
    argv, _ = calibration
    _check_failed_output(argv, tmp_path, existing)


@pytest.mark.parametrize("header", ["yes", "no"])
def test_calibration_bytes_and_stdout(calibration, header, tmp_path, capsys):
    argv, tree = calibration
    argv = [*argv, "--add-header", header]
    expected = "4 1\n" + tree if header == "yes" else tree
    main([*argv, "-o", "-"])
    assert capsys.readouterr().out == expected + "\n"

    output = tmp_path / "calibrated.tre"
    main([*argv, "-o", str(output)])
    assert capsys.readouterr().out == ""
    assert output.read_bytes() == expected.replace("\n", os.linesep).encode("utf-8")

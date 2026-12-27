import io
import zipfile

import pandas as pd
import pytest

from nwkit.cli import main, parser

TREE = "((A,B),(C,D));"
CASES = {
    "validate": ["-i", "(A:1,B:1);(A:-1,B:1);"],
    "diff": ["-i", TREE, "-i2", "((A,C),(B,D));"],
    "cladefreq": ["-i", TREE],
    "monophyly": ["-i", "((A_a_1,B_b),(A_a_2,C_c));"],
}


@pytest.mark.parametrize("command", CASES)
@pytest.mark.parametrize("existing", [True, False])
@pytest.mark.parametrize("suffix", [".tsv", ".tsv.gz"])
def test_partial_write_preserves_destination(
    command, existing, suffix, tmp_path, monkeypatch
):
    report = tmp_path / ("report" + suffix)
    if existing:
        report.write_bytes(b"old report\n")
    to_csv = pd.DataFrame.to_csv

    def fail_after_first_row(frame, *args, **kwargs):
        to_csv(frame.iloc[:1], *args, **kwargs)
        raise OSError("injected partial write")

    monkeypatch.setattr(pd.DataFrame, "to_csv", fail_after_first_row)
    with pytest.raises(OSError, match="injected partial write"):
        main([command, *CASES[command], "-o", str(report)])
    if existing:
        assert report.read_bytes() == b"old report\n"
    assert list(tmp_path.iterdir()) == ([report] if existing else [])


@pytest.mark.parametrize("command", CASES)
def test_handle_and_pathlike_archive_match_stdout(command, tmp_path, capsys):
    argv = [command, *CASES[command]]
    main([*argv, "-o", "-"])
    expected = capsys.readouterr().out
    assert len(expected.splitlines()) > 2

    args = parser.parse_args(argv)
    args.outfile = io.StringIO()
    args.handler(args)
    assert args.outfile.getvalue() == expected

    args.outfile = tmp_path / "report.tsv.zip"
    args.handler(args)
    with zipfile.ZipFile(args.outfile) as archive:
        assert archive.namelist() == ["report.tsv"]
        assert archive.read("report.tsv") == expected.encode()


@pytest.mark.parametrize(
    "command,flag,message",
    [
        ("validate", "--fail-on-issue", "Validation failed"),
        ("diff", "--fail-on-difference", "Tree differences were detected"),
        ("monophyly", "--fail-on-non-monophyly", "Non-monophyletic group"),
    ],
)
def test_diagnostic_error_publishes_full_report(
    command, flag, message, tmp_path, capsys
):
    argv = [command, *CASES[command]]
    main(argv)
    expected = capsys.readouterr().out
    report = tmp_path / "report.tsv"
    report.write_bytes(b"old report\n")
    with pytest.raises(ValueError, match=message):
        main([*argv, "-o", str(report), flag, "yes"])
    assert report.read_bytes() == expected.encode()

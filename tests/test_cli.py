import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

from nwkit import __version__
from nwkit.cli import main, parser


def _subparsers_action():
    return next(
        action
        for action in parser._actions
        if isinstance(action, argparse._SubParsersAction)
    )


def _subcommand_parser(command):
    return _subparsers_action().choices[command]


def _render_help(command_parser, monkeypatch):
    # Keep argparse from wrapping hyphenated terms like "non-leaf".
    monkeypatch.setenv("COLUMNS", "400")
    return " ".join(command_parser.format_help().split())


def test_version_option(capsys):
    with pytest.raises(SystemExit) as exc_info:
        main(["--version"])

    assert exc_info.value.code == 0
    assert capsys.readouterr().out.strip() == f"nwkit {__version__}"


@pytest.mark.parametrize("columns", [80, 100])
def test_top_level_help_is_compact_and_complete(columns, monkeypatch, capsys):
    monkeypatch.setenv("COLUMNS", str(columns))
    with pytest.raises(SystemExit) as exc_info:
        main(["--help"])

    assert exc_info.value.code == 0
    captured = capsys.readouterr()
    assert not captured.err
    assert len(parser.format_usage().splitlines()) == 1
    assert max(map(len, captured.out.splitlines())) <= columns
    assert "nwkit <command> --help" in captured.out

    # argparse can wrap a description immediately after a hyphen.
    text = " ".join(re.sub(r"-\n +", "-", captured.out).split())
    subparsers = _subparsers_action()
    names = []
    for entry in subparsers._get_subactions():
        # The label includes any aliases in parentheses.
        names.extend(re.findall(r"[\w-]+", entry.metavar))
        assert entry.help
        assert text.count(f"{entry.metavar} {entry.help}") == 1, entry.dest
    assert sorted(names) == sorted(subparsers.choices)


@pytest.mark.parametrize(
    "command", ["drop", "label", "printlabel", "rename", "rescale", "transfer"]
)
def test_node_target_help_explains_root_membership(command, monkeypatch):
    command_parser = _subcommand_parser(command)
    default = "leaf" if command == "rename" else "all"
    assert command_parser.get_default("target") == default
    help_text = _render_help(command_parser, monkeypatch)
    assert f"default={default}" in help_text
    assert "non-leaf nodes, including the root" in help_text
    assert "single-node tree" in help_text
    assert '"root" and "leaf" both match' in help_text


@pytest.mark.parametrize(
    "command, label", [("mark", "leaf"), ("prune", "leaf"), ("printlabel", "node")]
)
def test_pattern_help_explains_whole_label_matching(command, label, monkeypatch):
    help_text = _render_help(_subcommand_parser(command), monkeypatch)
    assert f"whole {label} label" in help_text
    assert "substring" in help_text
    assert ".*cat.*" in help_text


def test_rescale_factor_help(monkeypatch):
    help_text = _render_help(_subcommand_parser("rescale"), monkeypatch)
    factor_help = help_text.rsplit("--factor FLOAT", 1)[1].split(" --", 1)[0]
    assert "default=None" not in factor_help
    assert "Required finite multiplier" in factor_help
    assert "branch lengths" in factor_help
    assert "stem length" in factor_help


@pytest.mark.parametrize(
    "command, count", [("info", 1), ("drop", 2), ("nj", 1), ("asr", 2)]
)
def test_shared_tree_format_help(command, count, monkeypatch):
    help_text = _render_help(_subcommand_parser(command), monkeypatch)
    assert help_text.count("0-9 or 100") == count


def test_old_mcmctree_alias_produces_the_same_tree(tmp_path, capsys):
    options = [
        "-i",
        "(a:0.1,b:0.1);",
        "--left-species",
        "a",
        "--right-species",
        "b",
        "--lower-bound",
        "1",
    ]
    canonical, legacy = tmp_path / "current.nwk", tmp_path / "legacy.nwk"
    main(["mcmctree-tree", *options, "-o", str(canonical)])
    assert "deprecated" not in capsys.readouterr().err
    main(["mcmctree", *options, "-o", str(legacy)])
    assert "use 'mcmctree-tree' instead" in capsys.readouterr().err
    assert legacy.read_bytes() == canonical.read_bytes()


def test_regress_replaces_pgls_without_compatibility_alias(capsys):
    assert _subcommand_parser("regress").prog == "nwkit regress"

    with pytest.raises(SystemExit) as exc_info:
        parser.parse_args(["pgls"])

    assert exc_info.value.code == 2
    assert "invalid choice: 'pgls'" in capsys.readouterr().err


def test_regress_help_is_grouped_by_workflow_and_role(capsys):
    with pytest.raises(SystemExit) as exc_info:
        parser.parse_args(["regress", "--help"])

    assert exc_info.value.code == 0
    help_text = capsys.readouterr().out
    for heading in [
        "common regression inputs:",
        "conventional tip-level regression inputs and evolution:",
        "end-to-end reconciled inputs:",
        "precomputed contrast inputs:",
        "response specification:",
        "predictor specification:",
        "reconciled regression model:",
        "inference and computation:",
    ]:
        assert heading in help_text
    assert "--response-contrasts" in help_text
    assert "--reconciled-model" in help_text


@pytest.mark.parametrize(
    ("option", "value"),
    [
        ("--infile", "response.tsv"),
        ("--model", "hierarchical"),
        ("--factor-reference", "habitat=water"),
        ("--factor-coding", "sum"),
        ("--categorical-replicate-policy", "latent"),
        ("--sampling-covariance-out", "response-covariance.tsv"),
        ("--tip-summary-out", "response-summary.tsv"),
        ("--biological-id", "sample_id"),
        ("--technical-id", "technical_id"),
        ("--technical-aggregation", "mean"),
        ("--batch", "batch"),
        ("--within-variance", "pooled"),
        ("--standard-error-columns", "response_se"),
        ("--sample-size-columns", "response_n"),
    ],
)
def test_regress_rejects_replaced_option_names(option, value, capsys):
    with pytest.raises(SystemExit) as exc_info:
        parser.parse_args(
            [
                "regress",
                "--responses",
                "expression",
                "--predictors",
                "body_size",
                option,
                value,
            ]
        )

    assert exc_info.value.code == 2
    assert "unrecognized arguments" in capsys.readouterr().err


def test_regress_has_no_hidden_underscore_option_aliases():
    regress_parser = _subcommand_parser("regress")
    assert not [
        option
        for action in regress_parser._actions
        for option in action.option_strings
        if option.startswith("--") and "_" in option
    ]


@pytest.mark.parametrize(
    "command",
    ["annotate", "asr", "asrcompare", "draw", "monophyly", "sample", "skim"],
)
def test_shared_tip_table_commands_default_to_unmatched_warn(command):
    assert _subcommand_parser(command).get_default("unmatched") == "warn"


def test_contrast_has_independent_unmatched_default_and_allows_override():
    assert _subcommand_parser("contrast").get_default("unmatched") == "error"
    assert (
        parser.parse_args(
            [
                "contrast",
                "--trait",
                "traits.tsv",
                "--columns",
                "expression",
                "--unmatched",
                "ignore",
            ]
        ).unmatched
        == "ignore"
    )
    assert parser.parse_args(["draw", "--unmatched", "error"]).unmatched == "error"


def test_constrain_accepts_apgv_backbone():
    args = parser.parse_args(
        ["constrain", "--backbone", "ncbi_apgv", "--species-list", "species.txt"]
    )

    assert args.backbone == "ncbi_apgv"


@pytest.mark.integration
def test_python_module_entry_point():
    project_root = Path(__file__).parents[1]
    result = subprocess.run(
        [sys.executable, "-m", "nwkit", "--version"],
        cwd=project_root,
        capture_output=True,
        check=False,
        text=True,
    )

    assert result.returncode == 0
    assert result.stdout.strip() == f"nwkit {__version__}"


@pytest.mark.parametrize(
    "arguments",
    [
        ["rescale", "--factor", "nan"],
        ["draw", "--figure-width", "inf"],
        ["consensus", "--min-freq", "-inf"],
        ["consensus", "--min-freq", "1.01"],
        ["mcmctree-tree", "--min-clade-prop", "-0.01"],
        ["subtree", "--dup-conf-score-threshold", "1.01"],
        ["root", "--duplication-cost", "-0.01"],
        ["root", "--loss-cost", "inf"],
    ],
)
def test_float_options_reject_non_finite_or_out_of_range_values(arguments, capsys):
    with pytest.raises(SystemExit) as exc_info:
        main(arguments)

    assert exc_info.value.code == 2
    assert "error:" in capsys.readouterr().err


def test_root_reconciliation_options_parse():
    args = parser.parse_args(
        [
            "root",
            "--method",
            "reconciliation",
            "--species-tree",
            "species.nwk",
            "--duplication-cost",
            "2.5",
            "--loss-cost",
            "0",
        ]
    )

    assert args.method == "reconciliation"
    assert args.species_tree == "species.nwk"
    assert args.species_tree_format == "auto"
    assert args.duplication_cost == pytest.approx(2.5)
    assert args.loss_cost == pytest.approx(0.0)


def test_console_handler_error_is_concise_without_traceback(
    tmp_path,
    monkeypatch,
    capsys,
):
    infile = tmp_path / "broken.nwk"
    infile.write_text("(A:1,B:1)")
    monkeypatch.setattr(
        sys,
        "argv",
        ["nwkit", "info", "-i", str(infile)],
    )

    assert main() == 2
    stderr = capsys.readouterr().err
    assert "nwkit: error:" in stderr
    assert "Traceback" not in stderr


@pytest.mark.parametrize("option", ["--format", "--outformat"])
def test_console_format_error_is_audited(option, tmp_path, monkeypatch, capsys):
    audit = tmp_path / "audit.jsonl"
    argv = ["nwkit", "drop", "-i", "(A:1,B:2);", option, "99", "--audit", str(audit)]
    monkeypatch.setattr(sys, "argv", argv)
    assert main() == 2
    captured = capsys.readouterr()
    assert captured.out == "" and "Traceback" not in captured.err
    record = json.loads(audit.read_bytes())
    assert record["status"] == "error"
    assert record["error"]["type"] == "ValueError"
    message = record["error"]["message"]
    assert option in message and "99" in message
    assert f"nwkit: error: {message}" in captured.err


@pytest.mark.parametrize(
    "options, number, field",
    [
        (["--name", "yes"], 3, "name"),
        (["--outformat", "2"], 2, "support"),
        (["--length", "yes"], 3, "distance"),
    ],
)
def test_strict_newick_error_is_safe_for_console_and_audit(
    options, number, field, tmp_path, monkeypatch, capsys
):
    source = tmp_path / "input.nwk"
    source.write_text("(A:1,B:2)R:3[&&NHX:note=private_value];")
    audit = tmp_path / "audit.jsonl"
    # Automatic output reuses parser 3 even after drop clears a required field.
    argv = ["nwkit", "drop", "-i", str(source), "-f", "3", "--target", "root"]
    monkeypatch.setattr(sys, "argv", [*argv, *options, "--audit", str(audit)])

    assert main() == 2
    captured = capsys.readouterr()
    assert captured.out == ""
    record = json.loads(audit.read_bytes())
    message = (
        f"Cannot write Newick with --outformat {number}. A node is missing {field}."
    )
    assert record["error"] == {"type": "AssertionError", "message": message}
    assert f"nwkit: error: {message}\n" in captured.err
    assert "Traceback" not in captured.err


def test_debug_format_error_preserves_conversion_cause(monkeypatch):
    argv = ["nwkit", "drop", "-i", "(A:1,B:2);", "-of", "typo", "--debug"]
    monkeypatch.setattr(sys, "argv", argv)
    with pytest.raises(ValueError, match="--outformat.*typo") as error:
        main()
    assert isinstance(error.value.__cause__, ValueError)


def test_asr_invalid_tree_outformat_preserves_outputs(tmp_path):
    traits = tmp_path / "traits.tsv"
    traits.write_text("leaf_name\tstate\nA\tx\nB\ty\nC\tx\n")
    table = tmp_path / "result.tsv"
    tree = tmp_path / "result.nwk"
    for path in (table, tree):
        path.write_bytes(b"previous\n")
    with pytest.raises(ValueError, match="--tree-outformat.*99"):
        main(
            [
                "asr",
                "-i",
                "((A:1,B:1):1,C:2);",
                "--trait",
                str(traits),
                "--state-column",
                "state",
                "--rate",
                "0.2",
                "-o",
                str(table),
                "--tree-out",
                str(tree),
                "--tree-outformat",
                "99",
            ]
        )
    assert tree.read_bytes() == table.read_bytes() == b"previous\n"


@pytest.mark.parametrize("command", [["mark", "--insert-text", "_tag"], ["prune"]])
@pytest.mark.parametrize(
    "option, pattern", [("-p", "["), ("--pattern", "A{99999999999999999999}")]
)
def test_invalid_leaf_pattern_preserves_output(
    command, option, pattern, tmp_path, monkeypatch, capsys
):
    with pytest.raises((re.error, OverflowError)) as cause:
        re.compile(pattern)
    message = f"Invalid --pattern (-p): {cause.value}"
    outfile = tmp_path / "tree.nwk"
    outfile.write_bytes(b"previous\n")
    audit = tmp_path / "audit.jsonl"
    argv = ["nwkit", *command, "-i", "(A:1,B:1);", option, pattern]
    monkeypatch.setattr(sys, "argv", [*argv, "-o", str(outfile), "--audit", str(audit)])

    assert main() == 2
    captured = capsys.readouterr()
    assert captured.out == ""
    assert f"nwkit: error: {message}" in captured.err
    assert "Traceback" not in captured.err
    assert outfile.read_bytes() == b"previous\n"
    record = json.loads(audit.read_bytes())
    assert record["status"] == "error"
    assert record["error"] == {"type": "ValueError", "message": message}


@pytest.mark.parametrize(
    "command, option",
    [
        (["mark", "--insert-text", "_tag"], "--pattern (-p)"),
        (["prune"], "--pattern (-p)"),
        (["printlabel"], "--pattern (-p)"),
        (["rename", "--replacement", "X"], "--pattern"),
    ],
)
def test_invalid_label_pattern_debug_preserves_cause(
    command, option, tmp_path, monkeypatch, capsys
):
    outfile = tmp_path / "out"
    argv = ["nwkit", *command, "-i", "(A:1,B:1);", "--pattern", "[", "--debug"]
    monkeypatch.setattr(sys, "argv", [*argv, "-o", str(outfile)])
    with pytest.raises(ValueError) as error:
        main()
    assert isinstance(error.value.__cause__, re.error)
    assert str(error.value) == f"Invalid {option}: {error.value.__cause__}"
    assert capsys.readouterr().out == ""
    assert not outfile.exists()


def test_console_debug_option_reraises_for_traceback(tmp_path, monkeypatch):
    infile = tmp_path / "broken.nwk"
    infile.write_text("(A:1,B:1)")
    monkeypatch.setattr(
        sys,
        "argv",
        ["nwkit", "info", "-i", str(infile), "--debug"],
    )

    with pytest.raises(Exception, match="parse"):
        main()

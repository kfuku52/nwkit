"""Strict TSV input for ASR observation tables."""

import csv
import sys
from copy import copy
from io import StringIO

from nwkit.conventions import ASR_OBSERVATION_INPUTS


def with_observation_stdin(args):
    """Share stdin across model and tree fits without changing source paths."""
    if any(getattr(args, name, None) == "-" for name in ASR_OBSERVATION_INPUTS):
        args = copy(args)
        args._nwkit_observation_stdin = sys.stdin.read()
    return args


def _open_table(path, stdin_text):
    if path != "-":
        return open(path, newline="", encoding="utf-8-sig")
    text = sys.stdin.read() if stdin_text is None else stdin_text
    return StringIO(text.removeprefix("\ufeff"), newline="")


def observation_rows(path, columns, *, skip_blank=False, stdin_text=None):
    """Yield fields only after checking the ordered header and record width."""
    with _open_table(path, stdin_text) as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        try:
            if next(reader, None) != columns:
                raise ValueError(
                    f"Invalid TSV header in {path}, line 1: expected {columns} in that order."
                )
            for row in reader:
                if skip_blank and not row:
                    continue
                if len(row) != len(columns):
                    raise ValueError(
                        f"Invalid TSV row width in {path}, line {reader.line_num}: "
                        f"expected {len(columns)} fields, got {len(row)}."
                    )
                yield row
        except csv.Error as exc:
            raise ValueError(
                f"Malformed TSV in {path}, line {reader.line_num}: {exc}."
            ) from exc

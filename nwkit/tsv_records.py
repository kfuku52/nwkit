"""Internal TSV parsing for mapping tables and readers that need raw tokens."""

import csv
import re
from collections.abc import Iterable, Iterator
from contextlib import contextmanager
from itertools import chain

# Match one field and its terminator without csv.reader's global size limit.
# A leading quote requires a closing quote. Other unquoted quotes are literal.
_FIELD = re.compile(r'("[^"]*(?:""[^"]*)*"|(?!")[^\t\r\n]*)(\t|\r\n?|\n|\Z)')


@contextmanager
def _strict_tsv_reader(
    stream: Iterable[str], *, source: str
) -> Iterator["csv.DictReader[str]"]:
    """Read a caller-owned text stream, reporting CSV errors in headers and rows."""
    lines = iter(stream)
    # Remove one BOM before CSV decides whether the first header is quoted.
    first = next(lines, "").removeprefix("\ufeff")
    if first:
        lines = chain((first,), lines)
    try:
        yield csv.DictReader(lines, delimiter="\t", strict=True)
    except csv.Error as exc:
        raise ValueError(f"{source} contains a malformed quoted field: {exc}") from exc


def _raw_tsv_records(
    text: str, *, source: str = "TSV"
) -> Iterator[tuple[int, list[str]]]:
    """Yield the final physical line number and raw fields of each nonblank record."""
    pos = 0
    line = 1
    while pos < len(text):
        row = []
        while True:
            match = _FIELD.match(text, pos)
            if match is None:
                raise ValueError(f"{source} is malformed at line {line}.")
            field, separator = match.groups()
            pos = match.end()
            row.append(field)
            if field.startswith('"'):
                line += field.count("\n") + field.count("\r") - field.count("\r\n")
            if separator != "\t":
                break
        # Quoted spaces and tab-separated empty fields are records.
        if len(row) > 1 or row[0].strip(" "):
            yield line, row
        line += 1


def _decode_tsv_fields(fields: list[str]) -> list[str]:
    """Remove enclosing quotes and decode doubled quotes in validated fields."""
    return [
        field[1:-1].replace('""', '"') if field.startswith('"') else field
        for field in fields
    ]

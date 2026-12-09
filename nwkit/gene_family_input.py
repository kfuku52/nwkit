"""Strict literal-keyed TSV input for gene-count and Ks family analyses."""

import csv
import os
from contextlib import contextmanager
from io import StringIO

from nwkit.util import read_input_text


@contextmanager
def open_gene_family_rows(path, required):
    """Read the literal header and validate row widths as the caller iterates."""
    source = (
        open(path, encoding="utf-8-sig")
        if path != "-" and os.path.isfile(path)
        else StringIO(read_input_text(path))
    )
    with source:
        reader = csv.reader(source, delimiter="\t")
        header = next(reader, None)
        if not header or any(not key.strip() for key in header):
            raise ValueError(f"{path}: TSV needs nonempty named columns.")
        header_names = set(header)
        if len(header_names) != len(header):
            raise ValueError(f"{path}: duplicated TSV headers.")
        if any(key not in header_names for key in required):
            raise ValueError(f"{path}: required columns: {', '.join(required)}.")

        def rows():
            for line, row in enumerate(reader, 2):
                if len(row) != len(header):
                    raise ValueError(f"{path}: row {line} has incorrect field count.")
                yield row

        yield header, rows()


def read_gene_family_rows(path, required):
    """Validate the literal TSV and return its header and positional data rows."""
    with open_gene_family_rows(path, required) as (header, reader):
        rows = list(reader)
    if not rows:
        raise ValueError(f"{path}: TSV needs at least one data row.")
    return header, rows


def read_gene_family_table(path, required):
    header, rows = read_gene_family_rows(path, required)
    return header, [dict(zip(header, row, strict=True)) for row in rows]

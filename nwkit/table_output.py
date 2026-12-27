"""TSV output for standalone and staged DataFrames."""

import os
import sys
from pathlib import Path

from pandas.io.common import infer_compression

from nwkit.output_transaction import write_text_output


def _output_compression(path):
    # A descriptor has no filename for pandas to infer archive names or TAR mode.
    method = infer_compression(path, "infer")
    if method == "zip":
        member = path.stem if path.suffix == ".zip" else path.name
        return {"method": method, "archive_name": member}
    if method == "tar":
        return {"method": method, "name": path.name}
    if method == "gzip":
        return {"method": method, "filename": path.name}
    return method


def write_table_output(table, outfile, *, compression_path=None):
    """Write a TSV, using the requested name for compression when outfile is a stage."""
    output = sys.stdout if outfile == "-" else outfile
    if not isinstance(output, (str, os.PathLike)):
        table.to_csv(output, sep="\t", index=False)
        return

    # Expand before Path strips the leading './' from a literal './~/file'.
    path = Path(os.path.expanduser(output))
    compression = _output_compression(
        path if compression_path is None else Path(compression_path)
    )

    def write_table(stream):
        # Compress directly into the verified stage using its binary buffer.
        table.to_csv(
            stream.buffer if compression else stream,
            sep="\t",
            index=False,
            encoding="utf-8",
            compression=compression,
        )

    write_text_output(path, write_table)

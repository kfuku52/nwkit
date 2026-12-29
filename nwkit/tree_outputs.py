"""Commit a tree and its companion tables as one recoverable output set."""

import copy
import os
import shutil
import sys
import tempfile
from contextlib import nullcontext

from nwkit.output_transaction import (
    active_tree_bundle,
    output_transaction,
    validate_gzip_tree_paths,
    validate_output_targets,
)
from nwkit.util import tree_output_files, tree_output_inputs, write_tree


def rename_report_inputs(trait_df, generated_columns):
    """Alias input traits that would shadow generated report columns."""
    aliases = {}
    for name in generated_columns:
        if name not in trait_df.columns:
            continue
        alias = f"{name}_input"
        suffix = 2
        while alias in trait_df.columns:
            alias = f"{name}_input_{suffix}"
            suffix += 1
        aliases[name] = alias
    return trait_df.rename(columns=aliases) if aliases else trait_df


def write_table_report(table, path):
    """Write an intentional standalone diagnostic report atomically."""
    if path in (None, ""):
        return
    if path == "-":
        raise ValueError("'--report' requires a file path, not '-'.")
    with output_transaction([path]) as staged:
        staged.write_text(
            path, lambda handle: table.to_csv(handle, sep="\t", index=False)
        )


def validate_tree_bundle(args, companions, *, sources=()):
    """Check the original CLI spellings before any output is staged."""
    original = getattr(args, "_nwkit_original_output_paths", {})
    tree_path = original.get("outfile", args.outfile)
    paths = list(companions)
    if "report" in original:
        paths.append(original["report"])
    if "group_table_prefix" in original:
        # Skim appends the suffix even when the final component is '..'.
        prefix = original["group_table_prefix"]
        paths.extend(f"{prefix}.{suffix}.tsv" for suffix in ("all", "sampled"))
    return validate_gzip_tree_paths(
        (*tree_output_inputs(args), *sources),
        paths,
        tree_output=None
        if tree_path == "-" or hasattr(tree_path, "write")
        else tree_path,
        file_inputs=tree_output_files(args),
    )


def write_tree_with_tables(
    tree,
    args,
    *,
    format,
    tables=(),
    props=None,
    create_table_parents=False,
    parser=None,
):
    tables = [(path, table) for path, table in tables if path not in (None, "")]
    if any(path == "-" for path, _ in tables):
        raise ValueError("Companion tables require file paths, not '-'.")
    paths = [path for path, _ in tables]
    compressed = validate_tree_bundle(args, paths)
    if not tables:
        write_tree(tree, args, format=format, props=props, parser=parser)
        return
    stream_output = args.outfile == "-" or hasattr(args.outfile, "write")
    if not stream_output:
        paths.append(args.outfile)
    targets = validate_output_targets(paths)
    existing = active_tree_bundle(paths) if compressed else None
    if existing is not None and stream_output:
        # Only the transaction owner can emit a stream after installation and
        # roll the files back on failure. Never publish it from a nested writer.
        raise ValueError("Stream output must be managed by the enclosing transaction.")
    if create_table_parents:
        for path, _ in tables:
            os.makedirs(os.path.dirname(targets[path]), exist_ok=True)
    output_args = copy.copy(args)
    # stdout cannot be rolled back, but serialization finishes before any
    # output is installed. A handled stream failure restores companion files.
    with tempfile.SpooledTemporaryFile(
        mode="w+", encoding="utf-8", max_size=1024**2
    ) as buffer:

        def emit_stream():
            buffer.seek(0)
            destination = sys.stdout if args.outfile == "-" else args.outfile
            shutil.copyfileobj(buffer, destination)
            destination.flush()

        transaction = (
            nullcontext(existing)
            if existing is not None
            else output_transaction(
                paths, after_install=emit_stream if stream_output else None
            )
        )
        with transaction as staged:
            for path, table in tables:
                staged.write_text(
                    path,
                    lambda handle, table=table: table.to_csv(
                        handle, sep="\t", index=False
                    ),
                )
            if stream_output:
                output_args.outfile = buffer
                write_tree(tree, output_args, format=format, props=props, parser=parser)
                if args.outfile == "-":
                    # write_tree normally uses print() for stdout, but writes
                    # no newline when given a file-like object.
                    buffer.write("\n")
            else:
                output_args.outfile = staged[args.outfile]
                write_tree(tree, output_args, format=format, props=props, parser=parser)

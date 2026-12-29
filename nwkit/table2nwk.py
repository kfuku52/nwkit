import math
import os
import sys
from itertools import repeat

import pandas as pd
from ete4 import Tree
from pandas.io.common import get_handle

from nwkit.rooting_state import ROOTED_PROP, apply_input_rooting
from nwkit.tsv_records import _decode_tsv_fields, _raw_tsv_records
from nwkit.util import (
    MISSING_SUPPORT_VALUE,
    TREE_FORMAT_PROP,
    is_missing_table_value,
    write_tree_with_roundtrip_lengths,
)


def _table_rows(text):
    # Report logical records, including the header, even for multiline fields.
    record = 1
    try:
        for _, fields in _raw_tsv_records(text):
            yield record, _decode_tsv_fields(fields)
            record += 1
    except ValueError as exc:
        raise ValueError(
            f"TSV record {record} contains a malformed quoted field."
        ) from exc


def _read_table(path):
    source = sys.stdin if path == "-" else path
    with get_handle(source, "r", compression="infer") as handles:
        rows = _table_rows(handles.handle.read().removeprefix("\ufeff"))
    _, header = next(rows, (0, []))
    if not header:
        raise pd.errors.EmptyDataError("No columns to parse from file")
    _validate_column_headers(header)
    data = []
    for record, row in rows:
        if len(row) != len(header):
            raise ValueError(
                f"TSV record {record}: expected {len(header)} fields, found {len(row)}."
            )
        data.append(row)
    return pd.DataFrame(data, columns=header, dtype=object)


def _validate_column_headers(header):
    if len(header) != len(set(header)):
        raise ValueError("TSV input contains duplicated column headers.")


def _is_empty(value):
    if pd.isna(value):
        return True
    return str(value).strip() == ""


def _parse_int(value, column_name):
    try:
        return int(str(value).strip())
    except ValueError as exc:
        raise ValueError(
            "Column '{}' must contain integers.".format(column_name)
        ) from exc


def _parse_optional_float(value, column_name):
    if is_missing_table_value(value):
        return None
    try:
        number = float(str(value).strip())
    except ValueError as exc:
        raise ValueError(
            "Column '{}' must contain numeric values when present.".format(column_name)
        ) from exc
    if not math.isfinite(number):
        raise ValueError(
            "Column '{}' must contain finite numeric values when present.".format(
                column_name
            )
        )
    return number


def _normalize_name(value):
    if _is_empty(value):
        return ""
    return str(value)


def _validate_parent_map(parent_by_id, root_id):
    resolved = {root_id}
    for branch_id in parent_by_id:
        if branch_id in resolved:
            continue
        path = set()
        current = branch_id
        while current not in resolved:
            if current in path:
                raise ValueError(
                    "The parent-child table contains a cycle involving branch_id {}.".format(
                        branch_id
                    )
                )
            path.add(current)
            if current not in parent_by_id:
                raise ValueError(
                    f"Parent branch_id {current} was not found in the table."
                )
            current = parent_by_id[current]
        resolved.update(path)


def _resolve_output_format(args, nodes, parents):
    if args.outformat != "auto":
        return args.outformat
    internal_ids = set(parents.values()) - {-1}
    has_internal_names = any(nodes[i].name for i in internal_ids)
    has_internal_support = any(nodes[i].support is not None for i in internal_ids)
    if has_internal_support and has_internal_names:
        sys.stderr.write(
            "Warning: Auto output format resolved to 0 because the table contains support values; "
            "internal node names may not be retained in standard Newick.\n"
        )
        return 0
    if has_internal_support:
        return 0
    return 1


def table2nwk_main(args):
    table = _read_table(args.infile)
    if table.empty:
        raise ValueError("Input table is empty.")
    required_columns = {"branch_id", "parent"}
    missing_columns = sorted(required_columns - set(table.columns))
    if missing_columns:
        raise ValueError(
            "Missing required column(s): {}".format(", ".join(missing_columns))
        )
    nodes = {}
    parents = {}
    root_ids = []
    row_columns = [
        table.get(column, repeat("", len(table)))
        for column in ("branch_id", "parent", "name", "dist", "support", "rooted")
    ]
    for branch_value, parent_value, name, dist, support, rooted in zip(
        *row_columns, strict=True
    ):
        if _is_empty(branch_value):
            raise ValueError("Column 'branch_id' must not contain missing values.")
        branch_id = _parse_int(branch_value, "branch_id")
        if branch_id in nodes:
            raise ValueError("Duplicated 'branch_id' values are not supported.")
        parent_id = (
            -1 if _is_empty(parent_value) else _parse_int(parent_value, "parent")
        )
        if parent_id == -1:
            root_ids.append(branch_id)
        node = Tree()
        node.name = _normalize_name(name)
        node.dist = _parse_optional_float(dist, "dist")
        node.support = _parse_optional_float(support, "support")
        if str(rooted).strip():
            node.props[ROOTED_PROP] = str(rooted).strip()
        nodes[branch_id] = node
        parents[branch_id] = parent_id
    if len(root_ids) != 1:
        raise ValueError(
            "The table must contain exactly one root row with parent = -1."
        )
    root_id = root_ids[0]
    _validate_parent_map(parents, root_id)
    output_format = _resolve_output_format(args, nodes, parents)
    for branch_id, node in nodes.items():
        node.props[TREE_FORMAT_PROP] = int(output_format)
        if branch_id != root_id:
            if node.support is None:
                node.support = MISSING_SUPPORT_VALUE
            nodes[parents[branch_id]].add_child(child=node)
    tree = nodes[root_id]
    apply_input_rooting(tree)
    inputs = []
    if isinstance(args.infile, (str, bytes, os.PathLike)) and args.infile != "-":
        inputs.append(os.path.expanduser(args.infile))
    write_tree_with_roundtrip_lengths(tree, args, table_inputs=inputs)

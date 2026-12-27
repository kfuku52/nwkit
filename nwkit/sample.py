import heapq
import math
import sys
from fractions import Fraction
from typing import Any

import pandas as pd

from nwkit.tree_outputs import rename_report_inputs, write_tree_with_tables
from nwkit.util import (
    read_tip_table,
    read_tree,
    remove_singleton,
    validate_distinct_output_paths,
    validate_unique_named_leaves,
)

NUMERIC_OPERATORS = {"ge", "gt", "le", "lt"}
COMPARISON_OPERATORS = NUMERIC_OPERATORS | {"eq", "ne"}
RANK_DIRECTIONS = {"asc", "desc"}
MAX_FINITE_PD_VALUE = Fraction.from_float(sys.float_info.max)


def read_sample_trait(args, tree):
    if args.trait is None:
        return pd.DataFrame({"leaf_name": list(tree.leaf_names())})
    leaf_names_list = list(tree.leaf_names())
    leaf_name_set = set(leaf_names_list)
    trait_df, _, missing_leaf_names = read_tip_table(
        args.trait,
        option_name="--trait",
        tree_leaf_names=leaf_names_list,
        unmatched=getattr(args, "unmatched", "warn"),
        missing_values=getattr(args, "missing_values", None),
    )
    trait_df = trait_df[trait_df["leaf_name"].isin(leaf_name_set)].copy()
    if len(missing_leaf_names) > 0:
        trait_df = pd.concat(
            [trait_df, pd.DataFrame({"leaf_name": missing_leaf_names})],
            ignore_index=True,
        )
    return trait_df


def parse_filter_spec(spec):
    parts = str(spec).split(":", 2)
    if len(parts) != 3:
        raise ValueError(
            "Invalid --filter specification: '{}'. Expected COLUMN:OP:VALUE.".format(
                spec
            )
        )
    column, operator, value = parts
    column = column.strip()
    operator = operator.strip().lower()
    if column == "":
        raise ValueError("Invalid --filter specification: column name is empty.")
    if operator not in COMPARISON_OPERATORS:
        raise ValueError(
            "Invalid --filter operator '{}'. Supported operators: {}.".format(
                operator, ", ".join(sorted(COMPARISON_OPERATORS))
            )
        )
    return column, operator, value


def parse_rank_spec(spec):
    parts = str(spec).split(":", 1)
    if len(parts) != 2:
        raise ValueError(
            "Invalid --rank specification: '{}'. Expected COLUMN:asc or COLUMN:desc.".format(
                spec
            )
        )
    column, direction = parts
    column = column.strip()
    direction = direction.strip().lower()
    if column == "":
        raise ValueError("Invalid --rank specification: column name is empty.")
    if direction not in RANK_DIRECTIONS:
        raise ValueError(
            "Invalid --rank direction '{}'. Supported directions: asc, desc.".format(
                direction
            )
        )
    return column, direction


def _require_columns(dataframe, columns, option_name):
    missing = [column for column in columns if column not in dataframe.columns]
    if missing:
        raise ValueError(
            "{} references missing column(s): {}".format(
                option_name, ", ".join(missing)
            )
        )


def _numeric_series(dataframe, column, option_name):
    numeric = pd.to_numeric(dataframe[column], errors="coerce")
    bad_values = (
        dataframe.loc[dataframe[column].notna() & numeric.isna(), column]
        .astype(str)
        .unique()
        .tolist()
    )
    if bad_values:
        raise ValueError(
            "{} requires numeric values in column '{}'. Non-numeric value(s): {}".format(
                option_name, column, ", ".join(sorted(bad_values))
            )
        )
    return numeric


def apply_filters(dataframe, filter_specs):
    parsed_filters = [parse_filter_spec(spec) for spec in (filter_specs or [])]
    _require_columns(
        dataframe, [column for column, _operator, _value in parsed_filters], "--filter"
    )
    keep = pd.Series(True, index=dataframe.index)
    for column, operator, raw_value in parsed_filters:
        if operator in NUMERIC_OPERATORS:
            try:
                threshold = float(raw_value)
            except ValueError as exc:
                raise ValueError(
                    "Numeric --filter operator '{}' requires a numeric threshold: {}".format(
                        operator, raw_value
                    )
                ) from exc
            values = _numeric_series(dataframe, column, "--filter")
            present = values.notna()
            if operator == "ge":
                current = present & (values >= threshold)
            elif operator == "gt":
                current = present & (values > threshold)
            elif operator == "le":
                current = present & (values <= threshold)
            else:
                current = present & (values < threshold)
        else:
            values = dataframe[column]
            present = values.notna()
            values_as_text = values.astype(str)
            if operator == "eq":
                current = present & (values_as_text == str(raw_value))
            else:
                current = present & (values_as_text != str(raw_value))
        keep &= current
    return dataframe.loc[keep].copy()


def sort_candidates(dataframe, rank_specs):
    parsed_ranks = [parse_rank_spec(spec) for spec in (rank_specs or [])]
    _require_columns(
        dataframe, [column for column, _direction in parsed_ranks], "--rank"
    )
    if dataframe.empty:
        return dataframe.copy()

    # Keep sort keys separate from user metadata, including its column names
    # and potentially duplicated row index.
    sort_keys = pd.DataFrame(index=range(len(dataframe)))
    ascending = []
    for index, (column, direction) in enumerate(parsed_ranks):
        numeric_values = pd.to_numeric(dataframe[column], errors="coerce")
        non_missing = dataframe[column].notna()
        if non_missing.any() and numeric_values[non_missing].notna().all():
            sort_keys[index] = numeric_values.to_numpy()
        else:
            sort_keys[index] = dataframe[column].astype("string").to_numpy()
        ascending.append(direction == "asc")

    sort_keys[len(parsed_ranks)] = dataframe["leaf_name"].to_numpy()
    ascending.append(True)
    order = sort_keys.sort_values(
        by=list(sort_keys.columns),
        ascending=ascending,
        kind="mergesort",
        na_position="last",
    ).index
    return dataframe.iloc[order].copy()


def _edge_length(node):
    if node.is_root:
        return 0.0
    if node.dist is None:
        return 1.0
    try:
        length = float(node.dist)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            "Phylogenetic-diversity branch lengths must be numeric."
        ) from exc
    if not math.isfinite(length) or length < 0.0:
        raise ValueError(
            "Phylogenetic-diversity branch lengths must be finite and non-negative."
        )
    return length


def _leaf_path_edges(leaf):
    path_edges = []
    node = leaf
    while not node.is_root:
        path_edges.append((node, _edge_length(node)))
        node = node.up
    return path_edges


def _validate_pd_tree(tree):
    for node in tree.traverse():
        _edge_length(node)


def _exact_length(length):
    try:
        numeric_length = float(length)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            "Phylogenetic-diversity branch lengths must be numeric."
        ) from exc
    if not math.isfinite(numeric_length) or numeric_length < 0.0:
        raise ValueError(
            "Phylogenetic-diversity branch lengths must be finite and non-negative."
        )
    return Fraction.from_float(numeric_length)


def _exact_path_gain(path_edges, covered_edges):
    return sum(
        (
            _exact_length(length)
            for edge, length in path_edges
            if edge not in covered_edges
        ),
        Fraction(0),
    )


def _finite_pd_value(value, quantity):
    if value > MAX_FINITE_PD_VALUE:
        raise ValueError(
            "Phylogenetic-diversity {} exceeds the finite floating-point range.".format(
                quantity
            )
        )
    try:
        numeric_value = float(value)
    except OverflowError as exc:
        raise ValueError(
            "Phylogenetic-diversity {} exceeds the finite floating-point range.".format(
                quantity
            )
        ) from exc
    if not math.isfinite(numeric_value):
        raise ValueError(
            "Phylogenetic-diversity {} exceeds the finite floating-point range.".format(
                quantity
            )
        )
    return numeric_value


def _path_gain(path_edges, covered_edges):
    return _finite_pd_value(
        _exact_path_gain(path_edges, covered_edges),
        "gain",
    )


def select_ranked(candidate_order, path_edges_by_leaf, n):
    covered_edges: set[Any] = set()
    selected = []
    pd_total = Fraction(0)
    for leaf_name in candidate_order[:n]:
        path_edges = path_edges_by_leaf[leaf_name]
        gain = _exact_path_gain(path_edges, covered_edges)
        for edge, _length in path_edges:
            covered_edges.add(edge)
        pd_total += gain
        selected.append(
            {
                "leaf_name": leaf_name,
                "pd_gain": _finite_pd_value(gain, "gain"),
                "pd_total": _finite_pd_value(pd_total, "total"),
            }
        )
    return selected


def _select_tree_ranked(tree, candidate_order, n):
    leaf_by_name = {leaf.name: leaf for leaf in tree.leaves()}
    covered_edges = set()
    selected = []
    zero = Fraction(0)
    total = zero
    for leaf_name in candidate_order[:n]:
        node = leaf_by_name[leaf_name]
        gain = zero
        # Once an edge is covered, every edge above it is covered as well.
        while not node.is_root and node not in covered_edges:
            gain += _exact_length(_edge_length(node))
            covered_edges.add(node)
            node = node.up
        total += gain
        selected.append(
            {
                "leaf_name": leaf_name,
                "pd_gain": _finite_pd_value(gain, "gain"),
                "pd_total": _finite_pd_value(total, "total"),
            }
        )
    return selected


def select_max_pd(candidate_order, path_edges_by_leaf, n):
    leaf_names = list(candidate_order)
    if n <= 0 or len(leaf_names) == 0:
        return []
    leaf_to_index = {leaf_name: index for index, leaf_name in enumerate(leaf_names)}
    rank_index = {leaf_name: index for index, leaf_name in enumerate(candidate_order)}
    path_edges_by_index = [
        [
            (edge, _exact_length(length))
            for edge, length in path_edges_by_leaf[leaf_name]
        ]
        for leaf_name in leaf_names
    ]
    edge_to_leaf_indices: dict[Any, list[int]] = {}
    gains = list()
    versions = [0] * len(leaf_names)
    remaining = [True] * len(leaf_names)
    for leaf_index, path_edges in enumerate(path_edges_by_index):
        gains.append(
            sum(
                (length for _edge, length in path_edges),
                Fraction(0),
            )
        )
        for edge, _length in path_edges:
            edge_to_leaf_indices.setdefault(edge, []).append(leaf_index)
    heap = [
        (-gain, rank_index[leaf_name], leaf_to_index[leaf_name], 0)
        for leaf_name, gain in zip(leaf_names, gains, strict=True)
    ]
    heapq.heapify(heap)
    covered_edges = set()
    selected = []
    pd_total = Fraction(0)
    for _index in range(n):
        best_leaf_index = None
        best_gain = Fraction(0)
        while heap:
            negative_gain, _rank, leaf_index, version = heapq.heappop(heap)
            if (not remaining[leaf_index]) or (version != versions[leaf_index]):
                continue
            best_leaf_index = leaf_index
            best_gain = -negative_gain
            break
        if best_leaf_index is None:
            break
        remaining[best_leaf_index] = False
        best_leaf = leaf_names[best_leaf_index]
        path_edges = path_edges_by_index[best_leaf_index]
        newly_covered_edges = list()
        for edge, length in path_edges:
            if edge in covered_edges:
                continue
            covered_edges.add(edge)
            newly_covered_edges.append((edge, length))
        pd_total += best_gain
        selected.append(
            {
                "leaf_name": best_leaf,
                "pd_gain": _finite_pd_value(best_gain, "gain"),
                "pd_total": _finite_pd_value(pd_total, "total"),
            }
        )
        for edge, length in newly_covered_edges:
            if length == 0:
                continue
            for affected_leaf_index in edge_to_leaf_indices.get(edge, []):
                if not remaining[affected_leaf_index]:
                    continue
                gains[affected_leaf_index] -= length
                versions[affected_leaf_index] += 1
                heapq.heappush(
                    heap,
                    (
                        -gains[affected_leaf_index],
                        rank_index[leaf_names[affected_leaf_index]],
                        affected_leaf_index,
                        versions[affected_leaf_index],
                    ),
                )
    return selected


def _select_tree_max_pd(tree, candidate_order, n):
    """Select by exact greedy rooted PD without materializing every tip path."""
    ranks = {name: rank for rank, name in enumerate(candidate_order)}
    zero = Fraction(0)
    gains = [zero] * len(candidate_order)
    paths: dict[Any, tuple[Fraction, int]] = {}
    for node in tree.traverse(strategy="postorder"):
        if node.is_leaf:
            rank = ranks.get(node.name)
            if rank is None:
                continue
            negative_distance = zero
        else:
            best = None
            for child in node.children:
                path = paths.pop(child, None)
                if path is not None and (best is None or path < best):
                    best = path
            if best is None:
                continue
            negative_distance, rank = best
        length = _exact_length(_edge_length(node))
        gains[rank] += length
        paths[node] = negative_distance - length, rank

    # Each edge belongs to the tip with the longest path below it. A tip
    # that lost a shared edge follows the winning tip in gain and rank
    # order, so its remaining edges are exposed at the same greedy step.
    selected = []
    total = zero
    order = sorted(range(len(candidate_order)), key=lambda rank: (-gains[rank], rank))
    for rank in order[:n]:
        gain = gains[rank]
        total += gain
        selected.append(
            {
                "leaf_name": candidate_order[rank],
                "pd_gain": _finite_pd_value(gain, "gain"),
                "pd_total": _finite_pd_value(total, "total"),
            }
        )
    return selected


def _build_output_table(selected_rows, candidate_df):
    selected_df = pd.DataFrame(selected_rows)
    selected_df.insert(0, "sample_order", range(1, len(selected_df.index) + 1))
    if len(candidate_df.columns) == 1:  # Only the leaf_name key.
        return selected_df
    metadata = rename_report_inputs(candidate_df, selected_df.columns.drop("leaf_name"))
    return selected_df.merge(metadata, on="leaf_name", how="left", sort=False)


def sample_main(args):
    if args.n < 1:
        raise ValueError("'--n' must be a positive integer.")
    report_path = getattr(args, "report", None)
    if report_path is None:
        report_path = getattr(args, "output_table", None)
    if report_path in ["", "-"]:
        raise ValueError("'--report' must be a file path, not '-' or an empty string.")
    validate_distinct_output_paths(
        [
            ("--outfile", getattr(args, "outfile", None)),
            ("--report", report_path),
        ]
    )

    tree = read_tree(
        args.infile,
        args.format,
        args.quoted_node_names,
        rooted=getattr(args, "input_rooted", "auto"),
    )
    validate_unique_named_leaves(tree, option_name="--infile", context=" for 'sample'")
    _validate_pd_tree(tree)
    trait_df = read_sample_trait(args, tree)
    filtered_df = apply_filters(trait_df, args.filter)
    if filtered_df.empty:
        raise ValueError("No leaves passed the requested --filter condition(s).")

    ranked_df = sort_candidates(filtered_df, args.rank)
    candidate_order = ranked_df["leaf_name"].tolist()
    if len(candidate_order) < args.n and not args.allow_fewer:
        raise ValueError(
            "Only {} leaves passed the requested filters, fewer than --n {}. "
            "Adjust --filter/--n or set --allow-fewer yes.".format(
                len(candidate_order), args.n
            )
        )
    n_select = min(args.n, len(candidate_order))

    if args.method == "max-pd":
        selected_rows = _select_tree_max_pd(tree, candidate_order, n_select)
    elif args.method == "ranked":
        selected_rows = _select_tree_ranked(tree, candidate_order, n_select)
    else:
        raise ValueError("Unsupported --method: {}".format(args.method))

    selected_names = [row["leaf_name"] for row in selected_rows]
    if not selected_names:
        raise ValueError("No leaves were selected for output.")
    sys.stderr.write(
        "".join("Selected leaf: {}\n".format(name) for name in selected_names)
    )

    # A unique leaf name can also label an internal node.
    leaf_by_name = {leaf.name: leaf for leaf in tree.leaves()}
    selected_leaves = [leaf_by_name[name] for name in selected_names]
    tree.prune(selected_leaves, preserve_branch_length=True)
    _validate_pd_tree(tree)
    tree = remove_singleton(tree, verbose=False, preserve_branch_length=True)

    tables = (
        []
        if report_path is None
        else [(report_path, _build_output_table(selected_rows, ranked_df))]
    )
    write_tree_with_tables(
        tree, args, format=args.outformat, tables=tables, create_table_parents=True
    )

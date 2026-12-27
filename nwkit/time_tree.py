"""MCMCtree-specific time-tree parsing, summaries, and annotations."""

from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass
from io import StringIO

import numpy as np

from nwkit.rooting_state import require_rooted
from nwkit.util import read_input_text

AGE_PROPERTY_NAMES = (
    "age",
    "age_mean",
    "age_median",
    "age_ci_low",
    "age_ci_high",
    "age_ci_kind",
    "age_ci_level",
    "mcmctree_node_id",
)

CALIBRATION_PROPERTY_NAMES = (
    "calibration_raw",
    "calibration_type",
    "calibration_lower",
    "calibration_upper",
    "calibration_lower_tail",
    "calibration_upper_tail",
    "calibration_offset",
    "calibration_scale",
)

_NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
_POINT_PATTERN = re.compile(r"^@\s*({})$".format(_NUMBER))
_BOUND_PATTERN = re.compile(
    r"^B\(\s*({0})\s*,\s*({0})\s*,\s*({0})\s*,\s*({0})\s*\)$".format(_NUMBER),
    flags=re.IGNORECASE,
)
_LOWER_PATTERN = re.compile(
    r"^L\(\s*({0})\s*,\s*({0})\s*,\s*({0})\s*,\s*({0})\s*\)$".format(_NUMBER),
    flags=re.IGNORECASE,
)
_UPPER_PATTERN = re.compile(
    r"^U\(\s*({0})\s*,\s*({0})\s*\)$".format(_NUMBER),
    flags=re.IGNORECASE,
)
_LEGACY_BOUNDS_PATTERN = re.compile(
    r"^>\s*({0})\s*<\s*({0})$".format(_NUMBER),
)
_LEGACY_LOWER_PATTERN = re.compile(r"^>\s*({})$".format(_NUMBER))
_LEGACY_UPPER_PATTERN = re.compile(r"^<\s*({})$".format(_NUMBER))


def _validated_calibration(record):
    numeric_values = [
        value for key, value in record.items() if key not in {"raw", "type"}
    ]
    if not all(math.isfinite(float(value)) for value in numeric_values):
        raise ValueError("MCMCtree calibration values must be finite.")
    for key in ("lower", "upper"):
        if key in record and float(record[key]) < 0.0:
            raise ValueError("MCMCtree calibration ages must be non-negative.")
    if (
        "lower" in record
        and "upper" in record
        and float(record["lower"]) > float(record["upper"])
    ):
        raise ValueError(
            "MCMCtree calibration lower age must not exceed its upper age."
        )
    for key in ("lower_tail", "upper_tail"):
        if key in record and not 0.0 < float(record[key]) < 1.0:
            raise ValueError(
                "MCMCtree calibration tail probabilities must be between 0 and 1."
            )
    if "offset" in record and float(record["offset"]) < 0.0:
        raise ValueError("MCMCtree calibration offsets must be non-negative.")
    if "scale" in record and float(record["scale"]) <= 0.0:
        raise ValueError("MCMCtree calibration scales must be positive.")
    return record


@dataclass(frozen=True)
class MCMCtreePosterior:
    """Validated MCMCtree node-age samples tied to one fixed topology."""

    node_ids: tuple
    values: np.ndarray
    generations: np.ndarray | None

    @property
    def sample_count(self):
        return int(self.values.shape[0])


def parse_mcmctree_calibration(value):
    """Return a normalized calibration record, or ``None`` for a normal label."""

    if value in (None, ""):
        return None
    text = str(value).strip().strip("'").strip('"')
    match = _POINT_PATTERN.fullmatch(text)
    if match:
        age = float(match.group(1))
        return _validated_calibration(
            {
                "raw": text,
                "type": "point",
                "lower": age,
                "upper": age,
            }
        )
    match = _BOUND_PATTERN.fullmatch(text)
    if match:
        return _validated_calibration(
            {
                "raw": text,
                "type": "bounded",
                "lower": float(match.group(1)),
                "upper": float(match.group(2)),
                "lower_tail": float(match.group(3)),
                "upper_tail": float(match.group(4)),
            }
        )
    match = _LOWER_PATTERN.fullmatch(text)
    if match:
        return _validated_calibration(
            {
                "raw": text,
                "type": "lower",
                "lower": float(match.group(1)),
                "offset": float(match.group(2)),
                "scale": float(match.group(3)),
                "lower_tail": float(match.group(4)),
            }
        )
    match = _UPPER_PATTERN.fullmatch(text)
    if match:
        return _validated_calibration(
            {
                "raw": text,
                "type": "upper",
                "upper": float(match.group(1)),
                "upper_tail": float(match.group(2)),
            }
        )
    match = _LEGACY_BOUNDS_PATTERN.fullmatch(text)
    if match:
        return _validated_calibration(
            {
                "raw": text,
                "type": "bounded",
                "lower": float(match.group(1)),
                "upper": float(match.group(2)),
            }
        )
    match = _LEGACY_LOWER_PATTERN.fullmatch(text)
    if match:
        return _validated_calibration(
            {
                "raw": text,
                "type": "lower",
                "lower": float(match.group(1)),
            }
        )
    match = _LEGACY_UPPER_PATTERN.fullmatch(text)
    if match:
        return _validated_calibration(
            {
                "raw": text,
                "type": "upper",
                "upper": float(match.group(1)),
            }
        )
    return None


def annotate_mcmctree_calibrations(tree):
    """Attach machine-readable properties to calibration-labelled nodes."""

    annotated = 0
    for node in tree.traverse():
        calibration = parse_mcmctree_calibration(node.name)
        if calibration is None:
            continue
        annotated += 1
        for key, value in calibration.items():
            node.props["calibration_{}".format(key)] = value
    return annotated


def paml_node_mapping(tree):
    """Map PAML node numbers to ETE nodes for an MCMCtree species topology.

    PAML numbers tips in their input order from 1, followed by internal nodes
    in root-first preorder.  This mapping agrees with the numbered topology
    printed in MCMCtree's species-tree output block.
    """

    leaves = list(tree.leaves())
    internal = [node for node in tree.traverse(strategy="preorder") if not node.is_leaf]
    mapping = {index: node for index, node in enumerate(leaves, start=1)}
    mapping.update(
        {len(leaves) + index: node for index, node in enumerate(internal, start=1)}
    )
    return mapping


# Only a quote at the start of a field opens a quoted value. As in read_csv,
# any text immediately attached to the closing quote belongs to that field
# (even a # in the first position).
_MCMCTREE_FIELD = re.compile(r'#|"|[^ \t\r\n#]+')
_MCMCTREE_QUOTED_TAIL = re.compile(r'[^"]*(?:""[^"]*)*"(?!")#?[^ \t\r\n#]*')


def _mcmctree_record_width(line, lines):
    if '"' not in line:
        return len(_MCMCTREE_FIELD.findall(line.partition("#")[0]))

    width = 0
    pos = 0
    while field := _MCMCTREE_FIELD.search(line, pos):
        if field[0] == "#":
            break
        width += 1
        pos = field.end()
        if field[0] == '"':
            # A quoted field may span lines and contain doubled quotes.
            while not (end := _MCMCTREE_QUOTED_TAIL.match(line, pos)):
                _, line = next(lines, (0, None))
                if line is None:
                    raise ValueError("Unclosed quote in MCMCtree posterior table.")
                pos = 0
            pos = end.end()
    return width


def _validate_mcmctree_header(table_source):
    import pandas as pd

    try:
        # Read the raw header as data: pandas otherwise silently renames
        # duplicate node-age columns before the validation can inspect them.
        header = pd.read_csv(
            table_source,
            sep=r"\s+",
            comment="#",
            header=None,
            nrows=1,
            dtype=str,
            keep_default_na=False,
        ).iloc[0]
    except Exception as exc:
        raise ValueError("Failed to parse the MCMCtree posterior table.") from exc
    duplicates = header[header.duplicated()].tolist()
    if duplicates:
        raise ValueError(
            "MCMCtree posterior table contains duplicate columns: {}".format(
                ", ".join(str(value) for value in duplicates),
            )
        )
    if isinstance(table_source, StringIO):
        table_source.seek(0)
    return len(header)


def _validate_mcmctree_widths(table_source, expected):
    from pandas.io.common import get_handle

    # Check raw records before pandas can infer an index or pad short rows.
    # Keep only the current line in memory, including for compressed files.
    with get_handle(table_source, "r", compression="infer") as handles:
        lines = enumerate(handles.handle, 1)
        for number, line in lines:
            if number == 1:
                line = line.removeprefix("\ufeff")
            width = _mcmctree_record_width(line, lines)
            if width and width != expected:
                fields = "field" if width == 1 else "fields"
                raise ValueError(
                    f"MCMCtree posterior table line {number} has {width} {fields}, "
                    f"expected {expected}."
                )
    if isinstance(table_source, StringIO):
        table_source.seek(0)


def read_mcmctree_table(source):
    import pandas as pd

    is_file = source != "-" and os.path.isfile(source)
    if is_file:
        if os.path.getsize(source) == 0:
            raise ValueError("MCMCtree posterior file is empty.")
        table_source = source
    else:
        text = read_input_text(source)
        if text.strip() == "":
            raise ValueError("MCMCtree posterior file is empty.")
        table_source = StringIO(text, newline="")
    expected = _validate_mcmctree_header(table_source)
    _validate_mcmctree_widths(table_source, expected)
    try:
        dataframe = pd.read_csv(table_source, sep=r"\s+", comment="#")
    except Exception as exc:
        raise ValueError("Failed to parse the MCMCtree posterior table.") from exc
    if dataframe.empty:
        raise ValueError("MCMCtree posterior table contains no samples.")
    return dataframe


def read_mcmctree_posterior(source, tree, burnin=0, thin=1):
    """Read and validate MCMCtree ``mcmc.txt`` node-age samples."""
    return mcmctree_posterior_from_table(
        read_mcmctree_table(source), tree, burnin, thin
    )


def mcmctree_posterior_from_table(dataframe, tree, burnin=0, thin=1):
    """Validate node ages from a table produced by read_mcmctree_table."""
    if any(
        len(node.get_children()) != 2 for node in tree.traverse() if not node.is_leaf
    ):
        raise ValueError("MCMCtree posterior topology must be rooted and binary.")
    require_rooted(tree, "MCMCtree posterior topology must be rooted and binary.")
    burnin = int(burnin)
    thin = int(thin)
    if burnin < 0:
        raise ValueError("'--posterior-burnin' must be zero or greater.")
    if thin < 1:
        raise ValueError("'--posterior-thin' must be at least 1.")
    mapping = paml_node_mapping(tree)
    internal_ids = tuple(
        node_id for node_id, node in mapping.items() if not node.is_leaf
    )
    expected_columns = ["t_n{}".format(node_id) for node_id in internal_ids]
    missing = [column for column in expected_columns if column not in dataframe.columns]
    if missing:
        raise ValueError(
            "MCMCtree posterior is missing node-age column(s): {}".format(
                ", ".join(missing)
            )
        )
    retained = dataframe.iloc[burnin::thin]
    if retained.empty:
        raise ValueError(
            "No MCMCtree posterior samples remain after burn-in and thinning."
        )
    try:
        values = retained.loc[:, expected_columns].to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            "MCMCtree node-age columns must contain numeric values."
        ) from exc
    minimum = values.min(initial=0.0)
    if not math.isfinite(minimum) or not math.isfinite(values.max(initial=0.0)):
        raise ValueError("MCMCtree node-age samples must be finite.")
    if minimum < 0.0:
        raise ValueError("MCMCtree node-age samples must be non-negative.")
    _validate_age_order(tree, values, mapping, internal_ids, burnin, thin)
    generations = None
    if "Gen" in retained.columns:
        try:
            generations = retained["Gen"].to_numpy(dtype=float)
        except (TypeError, ValueError):
            generations = None
    return MCMCtreePosterior(
        node_ids=internal_ids,
        values=values,
        generations=generations,
    )


def _hpd_interval(ordered, level):
    count = len(ordered)
    alpha = 1.0 - float(level)
    initial_low = int(count * alpha / 2.0 + 1e-12)
    initial_high = int(count * (1.0 - alpha / 2.0) + 1e-12)
    index_width = max(0, min(count - 1, initial_high - initial_low))
    if index_width >= count - 1:
        return float(ordered[0]), float(ordered[-1])
    widths = ordered[index_width:] - ordered[: count - index_width]
    start = int(np.argmin(widths))
    return float(ordered[start]), float(ordered[start + index_width])


def summarize_mcmctree_posterior(tree, posterior, point="mean", ci="hpd", level=0.95):
    """Attach posterior node ages and convert them to dated branch lengths."""

    point = str(point).strip().lower()
    ci = str(ci).strip().lower()
    level = float(level)
    if point not in {"mean", "median"}:
        raise ValueError("'--posterior-point' must be mean or median.")
    if ci not in {"hpd", "equal-tail"}:
        raise ValueError("'--posterior-ci' must be hpd or equal-tail.")
    if not 0.0 < level < 1.0:
        raise ValueError("'--posterior-ci-level' must be between 0 and 1.")
    mapping = paml_node_mapping(tree)
    column_by_id = {node_id: index for index, node_id in enumerate(posterior.node_ids)}
    age_by_node = {}
    for node_id, node in mapping.items():
        node.props["mcmctree_node_id"] = int(node_id)
        if node.is_leaf:
            age_by_node[node] = 0.0
            node.props["age"] = 0.0
            continue
        values = posterior.values[:, column_by_id[node_id]]
        mean = _mean_age(values)
        median, low, high = _age_order_statistics(values, level, ci)
        selected = mean if point == "mean" else median
        age_by_node[node] = selected
        node.props.update(
            {
                "age": selected,
                "age_mean": mean,
                "age_median": median,
                "age_ci_low": low,
                "age_ci_high": high,
                "age_ci_kind": "HPD" if ci == "hpd" else "equal-tail",
                "age_ci_level": level,
            }
        )
    for node in tree.traverse():
        if node.is_root:
            node.dist = None
            continue
        parent_age, child_age = age_by_node[node.up], age_by_node[node]
        distance = parent_age - child_age
        if distance < -max(1e-12 * max(parent_age, child_age), math.ulp(0.0)):
            raise ValueError(
                "Posterior point estimates produce a negative dated branch length."
            )
        node.dist = max(0.0, float(distance))
    return tree


def posterior_sample_tree(tree, posterior, sample_index):
    """Return one branch-length tree reconstructed from a posterior row."""

    sample_index = int(sample_index)
    copied = tree.copy()
    mapping = paml_node_mapping(copied)
    column_by_id = {node_id: index for index, node_id in enumerate(posterior.node_ids)}
    age_by_node = {}
    for node_id, node in mapping.items():
        age_by_node[node] = (
            0.0
            if node.is_leaf
            else float(posterior.values[sample_index, column_by_id[node_id]])
        )
    for node in copied.traverse():
        if node.is_root:
            node.dist = None
        else:
            node.dist = max(0.0, age_by_node[node.up] - age_by_node[node])
    return copied


def node_age_estimates_and_ranges(tree):
    """Compute ages from child means and the range of paths to extant tips."""
    age_by_node = {}
    ranges = {}
    for node in tree.traverse(strategy="postorder"):
        if node.is_leaf:
            age_by_node[node] = 0.0
            ranges[node] = (0.0, 0.0)
            continue
        child_ages, minima, maxima = [], [], []
        for child in node.children:
            distance = 0.0 if child.dist is None else float(child.dist)
            if not math.isfinite(distance) or distance < 0.0:
                raise ValueError(
                    "Dated-tree branch lengths must be finite and nonnegative."
                )
            child_ages.append(age_by_node[child] + distance)
            low, high = ranges[child]
            minima.append(low + distance)
            maxima.append(high + distance)
        age = _mean_age(np.asarray(child_ages))
        if not math.isfinite(age) or not math.isfinite(max(maxima)):
            raise ValueError("Dated-tree path lengths must be finite.")
        age_by_node[node] = age
        ranges[node] = (min(minima), max(maxima))
    return age_by_node, ranges


def infer_node_ages_from_branch_lengths(tree, tolerance=1e-5):
    """Annotate ages, allowing rounding within one whole-tree error budget.

    The root-to-tip spread must not exceed ``max(tolerance, tolerance *
    height)``. Scaling by the tree height keeps rounded short terminal branches
    from failing a much tighter local test. Tracking the extreme paths, rather
    than just child means, prevents errors accumulating unnoticed in deep trees.
    Existing point estimates, intervals and branch lengths are preserved.
    """

    tolerance = float(tolerance)
    if not math.isfinite(tolerance) or tolerance < 0.0:
        raise ValueError("Dated-tree tolerance must be finite and nonnegative.")
    age_by_node, ranges = node_age_estimates_and_ranges(tree)
    low, high = ranges[tree]
    if high - low > max(tolerance, tolerance * high):
        raise ValueError(
            "Dated-tree branch lengths are not ultrametric at an internal node."
        )
    # Publish only after the complete tree passes validation.
    for node, age in age_by_node.items():
        node.props.setdefault("age", age)
        if (
            not node.is_leaf
            and "age_ci_low" in node.props
            and "age_mean" not in node.props
        ):
            node.props["age_mean"] = age
    return tree


def prepare_time_tree_annotations(tree):
    """Recognize constraints and infer ages for PAML/FigTree dated trees."""

    calibration_count = annotate_mcmctree_calibrations(tree)
    ci_count = sum("age_ci_low" in node.props for node in tree.traverse())
    if ci_count:
        infer_node_ages_from_branch_lengths(tree)
    return {
        "calibration_count": calibration_count,
        "credible_interval_count": ci_count,
    }


def _validate_age_order(tree, values, mapping, internal_ids, burnin, thin):
    id_to_column = {node_id: index for index, node_id in enumerate(internal_ids)}
    node_to_id = {node: node_id for node_id, node in mapping.items()}
    for child in tree.traverse():
        if child.is_root or child.is_leaf:
            continue
        parent = child.up
        parent_ages = values[:, id_to_column[node_to_id[parent]]]
        child_ages = values[:, id_to_column[node_to_id[child]]]
        excess = child_ages - parent_ages
        roundoff = np.maximum(
            np.maximum(parent_ages, child_ages) * 1e-12, math.ulp(0.0)
        )
        invalid = np.flatnonzero(excess > roundoff)
        if invalid.size:
            raise ValueError(
                "MCMCtree sample {} makes child node {} older than its parent {}.".format(
                    burnin + (int(invalid[0]) * thin) + 1,
                    node_to_id[child],
                    node_to_id[parent],
                )
            )


def _mean_age(values):
    with np.errstate(over="ignore"):
        mean = float(np.mean(values))
    if math.isinf(mean):
        max_age = float(np.max(values))
        return max_age * float(np.mean(values / max_age))
    return mean


def _age_order_statistics(values, level, kind):
    count = len(values)
    middle_low = (count - 1) // 2
    middle_high = count // 2
    if kind == "hpd":
        ordered = np.sort(values)
        low, high = _hpd_interval(ordered, level)
    else:
        tail = (1.0 - level) / 2.0
        low_index = min(count - 1, int(count * tail + 1e-12))
        high_index = min(count - 1, int(count * (1.0 - tail) + 1e-12))
        ordered = np.partition(
            values, sorted({low_index, middle_low, middle_high, high_index})
        )
        low, high = float(ordered[low_index]), float(ordered[high_index])
    lower_middle = float(ordered[middle_low])
    upper_middle = float(ordered[middle_high])
    total = lower_middle + upper_middle
    median = (
        total * 0.5
        if math.isfinite(total)
        else lower_middle + (upper_middle - lower_middle) * 0.5
    )
    return median, low, high

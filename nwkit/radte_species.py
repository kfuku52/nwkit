"""External species-age intervals are display evidence, never implicit bounds."""

import numpy as np
import pandas as pd

INPUT_INTERVAL_COLUMNS = (
    "input_interval_lower",
    "input_interval_upper",
    "input_interval_level",
    "input_interval_kind",
    "input_interval_source",
)


def _unique_positions(values):
    positions = {}
    for i, value in enumerate(values):
        positions[value] = i if value not in positions else None
    return positions


def _interval_rows(table, path):
    records = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    required = {"lower", "upper", "level", "kind", "source"}
    if not required.issubset(records.columns) or not (
        {"node", "species_event_id"} & set(records.columns)
    ):
        raise ValueError(
            "Species intervals require node or species_event_id, plus lower, upper, level, kind, source."
        )
    # Resolve each key once. A name can be ambiguous even when an ID on the
    # same row uniquely identifies the event.
    names = table["node"].tolist()
    by_name = _unique_positions(names)
    by_event = _unique_positions(table["species_event_id"])
    ages = table["age"].to_numpy()
    seen = set()
    for row in records.to_dict("records"):
        event = row.get("species_event_id")
        value = event or row.get("node", "")
        index = (by_event if event else by_name).get(value)
        if not value or index is None:
            raise ValueError(f"Unknown or ambiguous species interval node: {value}")
        if index in seen:
            raise ValueError("Duplicate species interval node.")
        seen.add(index)
        if event and row.get("node") and names[index] != row["node"]:
            raise ValueError("Species interval node and clade ID disagree.")
        lo, hi, level = float(row["lower"]), float(row["upper"]), float(row["level"])
        if (
            not np.isfinite([lo, hi, level]).all()
            or not 0 <= lo <= hi
            or not 0 < level < 1
        ):
            raise ValueError(
                "Species intervals require finite 0 <= lower <= upper and 0 < level < 1."
            )
        if (
            row["kind"] not in {"confidence", "credible", "hpd", "percentile"}
            or not row["source"].strip()
        ):
            raise ValueError(
                "Species interval kind must be confidence, credible, hpd, or percentile; source is required."
            )
        if ages[index] == 0 and (lo != 0 or hi != 0):
            raise ValueError("Contemporaneous species tips require zero-age intervals.")
        yield index, lo, hi, level, row["kind"], row["source"]


def attach_species_intervals(chronology, path):
    table = chronology.species_table
    # Avoid a full table scan and five pandas assignments per input row.
    columns = [
        np.full(len(table), np.nan) if i < 3 else np.full(len(table), "", dtype=object)
        for i in range(len(INPUT_INTERVAL_COLUMNS))
    ]
    if path:
        for index, *values in _interval_rows(table, path):
            for column, value in zip(columns, values, strict=True):
                column[index] = value
    for key, column in zip(INPUT_INTERVAL_COLUMNS, columns, strict=True):
        table[key] = column

"""Relative per-copy detection estimates from held-out, conserved gene families."""

import csv
import sys

import numpy as np
from scipy.optimize import brentq

from nwkit.gene_family_input import open_gene_family_rows
from nwkit.output_transaction import output_transaction
from nwkit.util import validate_outputs_do_not_replace_inputs


def _per_copy(counts, tip):
    """Solve H(1 - 1/p) = 0, assuming there are no truly absent markers."""
    # Sparse frequencies avoid allocating a histogram up to the largest count.
    copies, frequency = np.unique(counts, return_counts=True)
    if copies[0] > 0:
        return 1.0

    def residual(z):
        return np.dot(frequency, np.power(z, copies))

    # Find the first crossing from p=1. More negative arguments give unstable
    # estimates for high-copy families and are outside the supported range.
    left = 0.0
    for right in np.linspace(0, 1 - 1 / 0.55, 65)[1:]:
        if residual(right) <= 0:
            return 1 / (1 - brentq(residual, right, left))
        left = right
    raise ValueError(f"{tip}: no stable detection estimate in [0.55, 1].")


def estimate_detection(families, tips, counts, *, seed=1, panel_fraction=0.2):
    """Return held-out family IDs and per-tip diagnostics from raw integer counts.

    The matrix is family by tip. Callers must exclude every held-out ID from
    both the corrected and the uncorrected fits, before ascertainment.
    """
    if (
        len(tips) < 3
        or len(set(tips)) != len(tips)
        or any(not name.strip() or any(c in name for c in "\t\r\n") for name in tips)
    ):
        raise ValueError("Detection requires at least three unique named species.")
    if len(set(families)) != len(families) or any(not f.strip() for f in families):
        raise ValueError("Family IDs must be nonempty and unique.")
    if not 0 < panel_fraction < 1 or seed < 0:
        raise ValueError("Require 0 < panel fraction < 1 and a nonnegative seed.")
    size = int(len(families) * panel_fraction)
    if not size or size == len(families):
        raise ValueError("Too few families to split calibration and fit sets.")
    matrix = np.asarray(counts)
    if (
        matrix.shape != (len(families), len(tips))
        or matrix.dtype.kind not in "iu"
        or matrix.min() < 0
    ):
        raise ValueError(
            "Detection requires a complete matrix of nonnegative integer counts."
        )
    # Randomize IDs, not input order or observed counts. PCG64 matches the
    # original seeded experiment, including its floor-rounded sample size.
    order = np.argsort(families)
    indices = order[
        np.random.Generator(np.random.PCG64(seed)).permutation(len(order))[:size]
    ]
    selected = matrix[indices]
    present = np.count_nonzero(selected, axis=1)
    single = np.count_nonzero(selected == 1, axis=1)
    other = len(tips) - 1
    rows = []
    for tip, column in zip(tips, selected.T, strict=True):
        # Select with the other tips only, even when the focal count is zero.
        mask = ((present - (column > 0)) * 10 >= 9 * other) & (
            (single - (column == 1)) * 10 >= 8 * other
        )
        panel = column[mask]
        if not len(panel):
            raise ValueError(
                f"{tip}: empty conserved panel. Check the unfiltered counts and panel fraction."
            )
        rows.append(
            {
                "leaf_name": tip,
                "panel_size": len(panel),
                "coverage": np.count_nonzero(panel) / len(panel),
                "uncalibrated": _per_copy(panel, tip),
            }
        )
    center = float(np.median([row["uncalibrated"] for row in rows]))
    for row in rows:
        row["detection_probability"] = min(1.0, row["uncalibrated"] / center)
    return frozenset(families[i] for i in indices), rows


def _table(path):
    with open_gene_family_rows(path, []) as (header, rows):
        if header[0] not in ("Orthogroup", "family_id"):
            raise ValueError("Expected Orthogroup or family_id as the first column.")
        total = header[0] == "Orthogroup" and header[-1] == "Total"
        tips = header[1:-1] if total else header[1:]
        values = {}
        for family, *cells in rows:
            if not family.strip() or family in values:
                raise ValueError("Family IDs must be nonempty and unique.")
            if not all(cell.isascii() and cell.isdecimal() for cell in cells):
                raise ValueError(
                    f"{family}: require nonnegative integer counts without missing values."
                )
            numbers = list(map(int, cells))
            if total and numbers[-1] != sum(numbers[:-1]):
                raise ValueError(f"{family}: Total disagrees with species counts.")
            values[family] = numbers[:-1] if total else numbers
        return tips, values


def _fit_ids(path, tips, values):
    if path is None:
        return values.keys()
    labels, subset = _table(path)
    if set(labels) != set(tips):
        raise ValueError("Fit and calibration species differ.")
    indices = [labels.index(tip) for tip in tips]
    for family, row in subset.items():
        if values.get(family) != [row[i] for i in indices]:
            raise ValueError(f"{family}: fit counts do not match the raw table.")
    return subset.keys()


def _write(path, header, rows):
    with open(path, "w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def wgd_detection_main(args):
    inputs = [("--infile", args.infile), ("--counts", args.counts)]
    outputs = {"--counts-out": args.counts_out, "--report-out": args.report_out}
    if args.panel_out is not None:
        outputs["--panel-out"] = args.panel_out
    if args.outfile != "-":
        outputs["--outfile"] = args.outfile
    if any(path in ("", "-") for path in outputs.values()):
        raise ValueError("Supplementary outputs require nonempty file paths.")
    validate_outputs_do_not_replace_inputs(inputs, list(outputs.items()))
    tips, values = _table(args.infile)
    eligible = _fit_ids(args.counts, tips, values)
    panel, report = estimate_detection(
        list(values),
        tips,
        list(values.values()),
        seed=args.seed,
        panel_fraction=args.panel_fraction,
    )
    remaining = sorted(eligible - panel)
    if len(remaining) < 2 or any(not any(values[f]) for f in remaining):
        raise ValueError(
            "Need at least two remaining fit families, each with observed copies."
        )
    table = "leaf_name\tdetection_probability\n" + "".join(
        f"{row['leaf_name']}\t{row['detection_probability']}\n" for row in report
    )
    with output_transaction(outputs.values()) as staged:
        header = ["family_id", *tips]
        _write(staged[args.counts_out], header, ([f, *values[f]] for f in remaining))
        if args.panel_out:
            _write(
                staged[args.panel_out], header, ([f, *values[f]] for f in sorted(panel))
            )
        _write(
            staged[args.report_out], report[0].keys(), (row.values() for row in report)
        )
        if args.outfile != "-":
            with open(
                staged[args.outfile], "w", encoding="utf-8", newline=""
            ) as stream:
                stream.write(table)
    if args.outfile == "-":
        sys.stdout.write(table)

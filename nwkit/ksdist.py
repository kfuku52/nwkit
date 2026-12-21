"""Pairwise Ks estimation and average-linkage weights for one CDS family."""

import csv
import sys
from contextlib import nullcontext
from itertools import combinations
from pathlib import Path

import numpy as np

from nwkit.fasta import iter_fasta, open_fasta_text
from nwkit.file_paths import validate_outputs_do_not_replace_inputs
from nwkit.ksdist_model import encode, fit_pair
from nwkit.output_transaction import output_transaction, validate_output_targets

FIELDS = (
    "Paralog1",
    "Paralog2",
    "Ks",
    "Ka",
    "Omega",
    "kappa",
    "codons",
    "status",
    "Node",
    "Distance",
    "Weight",
)


def _weight(rows, size):
    """Give every average-linkage merge one unit of weight across its pairs."""
    if any("Ks" not in row for row in rows):
        return
    if size == 2:
        rows[0].update(Node=2, Distance=rows[0]["Ks"], Weight=1.0)
        return
    from scipy.cluster.hierarchy import linkage

    merges = linkage([row["Ks"] for row in rows], method="average")
    pairs = dict(zip(combinations(range(size), 2), rows, strict=True))
    members = {i: [i] for i in range(size)}
    for node, (i, j, distance, _) in enumerate(merges, size):
        left, right = members.pop(int(i)), members.pop(int(j))
        weight = 1.0 / (len(left) * len(right))
        for x in left:
            for y in right:
                pairs[min(x, y), max(x, y)].update(
                    Node=node, Distance=float(distance), Weight=weight
                )
        members[node] = left + right


def estimate_family(alignment, genetic_code=1, max_pairwise=1000):
    """Fit each unordered pair once, with pairwise deletion of missing codons."""
    size = len(alignment)
    if size < 2 or size * (size - 1) // 2 > max_pairwise:
        raise ValueError(
            "Expected at least two sequences and at most --max-pairwise pairs."
        )
    if any(not name or any(ch.isspace() for ch in name) for name in alignment):
        raise ValueError("Expected nonempty sequence identifiers without whitespace.")
    if len({len(seq) for seq in alignment.values()}) != 1:
        raise ValueError("Unequal aligned sequence lengths.")
    # Collapse identical sequences for likelihood fits only, retaining every
    # gene and its multiplicity in the linkage calculation.
    ids = {}
    encoded: list[np.ndarray] = []
    sequences = {}
    for name in sorted(alignment):
        seq = alignment[name]
        if seq not in sequences:
            sequences[seq] = len(encoded)
            encoded.append(encode(seq, genetic_code))
        ids[name] = sequences[seq]
    fits = {}
    rows = []
    for a, b in combinations(ids, 2):
        i, j = sorted((ids[a], ids[b]))
        if (i, j) not in fits:
            fits[i, j] = fit_pair(encoded[i], encoded[j], genetic_code)
        rows.append({"Paralog1": a, "Paralog2": b, **fits[i, j]})
    _weight(rows, size)
    return rows


def ksd_main(args):
    outputs = [] if args.outfile == "-" else [args.outfile]
    validate_outputs_do_not_replace_inputs(
        [("--infile", args.infile)], [("--outfile", path) for path in outputs]
    )
    validate_output_targets(outputs)
    alignment = {}
    with (
        nullcontext(sys.stdin) if args.infile == "-" else open_fasta_text(args.infile)
    ) as handle:
        for record in iter_fasta(handle):
            if record.name in alignment:
                raise ValueError(f"Duplicate sequence identifier: {record.name}")
            alignment[record.name] = "".join(record.raw.splitlines()[1:]).replace(
                " ", ""
            )
    rows = estimate_family(alignment, args.genetic_code, args.max_pairwise)
    with output_transaction(outputs) as staged:
        with (
            Path(staged[args.outfile]).open("w", encoding="utf-8", newline="")
            if outputs
            else nullcontext(sys.stdout)
        ) as stream:
            writer = csv.DictWriter(
                stream, fieldnames=FIELDS, delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(rows)

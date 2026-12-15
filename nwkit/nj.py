"""Unrooted neighbor joining from a complete symmetric distance matrix."""

import csv
import math
import sys
from contextlib import nullcontext

import numpy as np
from ete4 import Tree

from nwkit import _sequence
from nwkit.rooting_state import set_rooting_info
from nwkit.util import write_tree


def _check_distances(data, names):
    n = len(names)
    if n < 2 or data.shape != (n, n):
        raise ValueError("Expected a square matrix for at least two taxa")
    if (
        any(not isinstance(s, str) or not s.strip() for s in names)
        or len(set(names)) != n
    ):
        raise ValueError("Taxon names must be unique nonempty strings")
    if np.any(data.diagonal() != 0):
        raise ValueError("Distance matrix must have a zero diagonal")
    # Keep validation scratch bounded even for large dense matrices.
    for start in range(0, n, 256):
        part = data[start : start + 256]
        if not np.isfinite(part).all() or (part < 0).any():
            raise ValueError("Distances must be finite and nonnegative")
        if not np.array_equal(part, data.T[start : start + 256]):
            raise ValueError("Distance matrix must be symmetric")


def neighbor_joining(
    distances, names, *, method="bionj", negative_lengths="keep", overwrite=False
):
    """Return an unrooted ETE tree. Matrix rows and columns follow names.

    By default the input is preserved. Pass overwrite=True to reuse a writable C-contiguous float64 array. Ties use the first pair in the live lower triangle.
    'clip' floors output branches at zero after all distance reductions.
    """
    if overwrite:
        if (
            not isinstance(distances, np.ndarray)
            or distances.dtype != np.float64
            or not distances.flags.c_contiguous
            or not distances.flags.writeable
        ):
            raise ValueError("overwrite requires a writable C-contiguous float64 array")
        matrix = distances
    else:
        matrix = np.array(distances, dtype=np.float64, order="C", copy=True)
    return _build(matrix, list(names), method, negative_lengths)


def _build(matrix, names, method, negative_lengths):
    if method not in ("nj", "bionj"):
        raise ValueError("method must be nj or bionj")
    if negative_lengths not in ("clip", "keep"):
        raise ValueError("negative_lengths must be keep or clip")
    _check_distances(matrix, names)
    nodes = [Tree({"name": name}) for name in names]

    def attach(parent, node, length):
        if not math.isfinite(length):
            raise ValueError("Nonfinite NJ branch length")
        node.dist = max(0.0, length) if negative_lengths == "clip" else length
        parent.add_child(child=node)

    if len(names) == 2:
        lengths = [matrix[0, 1] / 2] * 2
    else:
        steps, lengths = _sequence.nj_steps(
            matrix, matrix.sum(axis=1), method == "bionj"
        )
        for a, b, left, right in steps:
            parent = Tree()
            attach(parent, nodes[a], left)
            attach(parent, nodes[b], right)
            nodes[a] = parent
            nodes[b] = nodes[-1]
            nodes.pop()
    root = Tree()
    for node, length in zip(nodes, lengths, strict=True):
        attach(root, node, length)
    set_rooting_info(root, False, source=method)
    return root


def _read_matrix(handle):
    reader = csv.reader(handle, delimiter="\t")
    header = next(reader, [])
    names = header[1:]
    n = len(names)
    data = np.empty((n, n), dtype=float)
    count = 0
    for i, row in enumerate(reader):
        if i >= n or len(row) != n + 1 or row[0] != names[i]:
            raise ValueError("Distance TSV rows must match header labels and order")
        data[i] = row[1:]
        count += 1
    if count != n:
        raise ValueError("Incomplete distance TSV")
    return data, names


def nj_main(args):
    with (
        nullcontext(sys.stdin)
        if args.infile == "-"
        else open(args.infile, encoding="utf-8", newline="")
    ) as handle:
        matrix, names = _read_matrix(handle)
    tree = _build(matrix, names, args.method, args.negative_lengths)
    write_tree(tree, args, format=1 if args.outformat == "auto" else args.outformat)

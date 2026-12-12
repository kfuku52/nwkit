# cython: language_level=3, wraparound=False
"""Numeric tree kernels. Callers own the arrays and parallel work partition."""

from libc.math cimport fma
import numpy as np


cdef inline Py_ssize_t _lca(
    Py_ssize_t a, Py_ssize_t b,
    const Py_ssize_t[::1] depths, const Py_ssize_t[:, ::1] parents,
) except -1 nogil:
    cdef Py_ssize_t level, difference, x, y
    if depths[a] < depths[b]:
        a, b = b, a
    difference = depths[a] - depths[b]
    level = 0
    while difference > 0:
        if difference & 1:
            a = parents[level, a]
        difference >>= 1
        level += 1
    if a == b:
        return a
    for level in range(parents.shape[0] - 1, -1, -1):
        x, y = parents[level, a], parents[level, b]
        if x != y:
            a, b = x, y
    return parents[0, a]


def ancestors(
    const Py_ssize_t[::1] depths, const Py_ssize_t[:, ::1] parents,
    const Py_ssize_t[:, :] left, const Py_ssize_t[:, :] right,
    Py_ssize_t[:, ::1] result,
):
    cdef Py_ssize_t i, j
    with nogil:
        for i in range(result.shape[0]):
            for j in range(result.shape[1]):
                result[i, j] = _lca(left[i, j], right[i, j], depths, parents)


def shared_variance(
    const Py_ssize_t[::1] depths, const Py_ssize_t[:, ::1] parents,
    const Py_ssize_t[::1] rows, const Py_ssize_t[::1] columns,
    const double[::1] variances, double[:, ::1] result,
):
    """Write a disjoint block of rows, without a matrix of ancestor indices."""
    cdef Py_ssize_t i, j
    with nogil:
        for i in range(result.shape[0]):
            for j in range(result.shape[1]):
                result[i, j] = variances[_lca(rows[i], columns[j], depths, parents)]


def path_lengths(
    const Py_ssize_t[::1] depths, const Py_ssize_t[:, ::1] parents,
    const double[:, ::1] jumps, const Py_ssize_t[:, :] nodes,
    const Py_ssize_t[:, :] origins, double[:, ::1] result,
):
    """Sum jumps in increasing order, retaining the Neumaier correction."""
    cdef Py_ssize_t i, j, node, steps, level
    cdef double total, correction, length, updated
    with nogil:
        for i in range(result.shape[0]):
            for j in range(result.shape[1]):
                node = nodes[i, j]
                steps = depths[node] - depths[origins[i, j]]
                total = correction = 0.0
                level = 0
                while steps > 0:
                    if steps & 1:
                        length = jumps[level, node]
                        updated = total + length
                        if total >= length:
                            correction += (total - updated) + length
                        else:
                            correction += (length - updated) + total
                        total = updated
                        node = parents[level, node]
                    level += 1
                    steps >>= 1
                result[i, j] = total + correction


def geometric_transition(double extinction, double ratio, double coefficient,
                         Py_ssize_t bound, Py_ssize_t tip_bound):
    """Geometric offspring convolution in ancestral-count order."""
    matrix = np.empty((bound + 1, tip_bound + 1), dtype=np.float64)
    cdef double[:, ::1] result = matrix
    cdef Py_ssize_t i, j
    cdef double tail
    matrix[0] = 0.0
    result[0, 0] = 1.0
    with nogil:
        for i in range(1, bound + 1):
            result[i, 0] = extinction * result[i - 1, 0]
            tail = 0.0
            for j in range(1, tip_bound + 1):
                tail = fma(coefficient, result[i - 1, j - 1], ratio * tail)
                result[i, j] = extinction * result[i - 1, j] + tail
    return matrix


def rotate(
    double[:, ::1] state, double[:, :] result,
    const Py_ssize_t[::1] destinations, const Py_ssize_t[::1] first,
    const Py_ssize_t[::1] second, const Py_ssize_t[::1] residual_rows,
    const double[::1] cosine, const double[::1] sine, const double[::1] scales,
):
    """Apply independent whitening rotations without gathering row copies."""
    cdef Py_ssize_t i, j, source1, source2, dest, row
    cdef double c, s, scale, left, right
    with nogil:
        for i in range(destinations.shape[0]):
            source1, source2 = first[i], second[i]
            dest, row = destinations[i], residual_rows[i]
            c, s, scale = cosine[i], sine[i], scales[i]
            for j in range(state.shape[1]):
                left, right = state[source1, j], state[source2, j]
                state[dest, j] = (c * left + s * right) * scale
                if row >= 0:
                    result[row, j] = s * left - c * right


def propagate(const Py_ssize_t[::1] parents, const double[::1] deviations,
              double[:, ::1] states):
    """Propagate pre-drawn Brownian increments in preorder."""
    cdef Py_ssize_t i, j, parent
    with nogil:
        for i in range(1, states.shape[0]):
            parent = parents[i]
            for j in range(states.shape[1]):
                states[i, j] = states[parent, j] + deviations[i] * states[i, j]


def scalar_moments(const Py_ssize_t[::1] parents, const Py_ssize_t[::1] counts,
                   double[:, ::1] means, double[:, ::1] sums):
    """Merge child moments in input order, separately for each replicate."""
    cdef Py_ssize_t n = parents.shape[0]
    cdef Py_ssize_t[::1] first = np.full(n, -1, dtype=np.intp)
    cdef Py_ssize_t[::1] sibling = np.empty(n, dtype=np.intp)
    cdef Py_ssize_t node, child, parent, k
    cdef double merged, size, total, delta
    with nogil:
        for node in range(n - 1, 0, -1):
            parent = parents[node]
            sibling[node] = first[parent]
            first[parent] = node
        for node in range(n - 1, -1, -1):
            child = first[node]
            if child < 0:
                continue
            merged = counts[child]
            for k in range(means.shape[1]):
                means[node, k] = 0.0 + means[child, k]
                sums[node, k] = sums[child, k]
            child = sibling[child]
            while child >= 0:
                size = counts[child]
                total = merged + size
                for k in range(means.shape[1]):
                    delta = means[child, k] - means[node, k]
                    sums[node, k] += sums[child, k] + delta * delta * merged * size / total
                    means[node, k] += delta * (size / total)
                merged = total
                child = sibling[child]


def ancestor_row(
    const Py_ssize_t[::1] depths, const Py_ssize_t[::1] gaps,
    Py_ssize_t left, const Py_ssize_t[::1] right, Py_ssize_t[::1] scratch,
):
    """Prefix minima on both sides of a DFS tip, then gather requested ranks."""
    output = np.empty(right.shape[0], dtype=np.intp)
    cdef Py_ssize_t[::1] result = output
    cdef Py_ssize_t i, depth
    with nogil:
        scratch[left] = depths[left]
        depth = depths[left]
        for i in range(left - 1, -1, -1):
            depth = min(depth, gaps[i])
            scratch[i] = depth
        depth = depths[left]
        for i in range(left + 1, depths.shape[0]):
            depth = min(depth, gaps[i - 1])
            scratch[i] = depth
        for i in range(right.shape[0]):
            result[i] = scratch[right[i]]
    return output


def dense_names(bytes packed, names):
    """Decode little-endian clade bits in tip order. Python labels need the GIL."""
    cdef Py_ssize_t i, bit
    cdef unsigned char value
    cdef list result = []
    for i in range(len(packed)):
        value = packed[i]
        bit = i * 8
        while value:
            if value & 1:
                result.append(names[bit])
            value >>= 1
            bit += 1
    return result

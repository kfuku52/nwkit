# cython: language_level=3, wraparound=False
"""Numeric tree kernels. Callers own the arrays and parallel work partition."""

from libc.float cimport DBL_EPSILON, DBL_MANT_DIG, DBL_MAX, DBL_MIN
from libc.stdint cimport int64_t, uint32_t, uint64_t
from libc.math cimport exp, expm1, fabs, fma, frexp, isfinite, ldexp, log, log1p, sqrt
import math
import numpy as np


def contrast_parameters(
    const Py_ssize_t[:, ::1] children, double[::1] variances,
):
    """Fold private edge variances into PIC weights and adjusted variances."""
    cdef Py_ssize_t count = children.shape[0], n = variances.shape[0] - count, i
    result = np.empty((count, 5))
    cdef double[:, ::1] params = result
    cdef double a, b, total, large, small, x, y
    with nogil:
        for i in range(count):
            a, b = variances[children[i, 0]], variances[children[i, 1]]
            total = a + b
            if total <= 0.0 or not isfinite(total):
                raise ValueError("A contrast has non-positive or non-finite variance.")
            # Scale before normalization to preserve very unequal variances.
            large, small = max(a, b), min(a, b)
            x, y = a / large, b / large
            params[i, 0] = total
            params[i, 1] = y / (x + y)
            params[i, 2] = x / (x + y)
            params[i, 3], params[i, 4] = a, b
            variances[n + i] += small / (1.0 + small / large)
            if not isfinite(variances[n + i]):
                raise ValueError("A contrast produced a non-finite adjusted variance.")
    return result


def independent_contrasts(
    const double[::1] tips, const Py_ssize_t[:, ::1] children,
    const double[:, ::1] parameters, tiny_weight,
):
    """Evaluate oriented contrasts in postorder, including non-output nodes."""
    cdef Py_ssize_t n = tips.shape[0], i, count = children.shape[0]
    cdef double[::1] estimates = np.empty(n + count)
    result = np.empty((count, 4))
    cdef double[:, ::1] rows = result
    cdef double a, b, raw, variance, mean, standardized, wa, wb
    with nogil:
        estimates[:n] = tips
        for i in range(count):
            a = estimates[children[i, 0]]
            b = estimates[children[i, 1]]
            raw = a - b
            if not isfinite(raw):
                raise ValueError("A contrast produced a non-finite raw contrast.")
            variance = parameters[i, 0]
            wa, wb = parameters[i, 1], parameters[i, 2]
            if a == b:
                # Separate weighted terms can round away equality or overflow.
                mean = a
            elif wa >= DBL_MIN and wb >= DBL_MIN:
                mean = a * wa + b * wb
            else:
                # A subnormal weight can still give a normal contribution.
                with gil:
                    mean = (tiny_weight(a, wa, parameters[i, 4], variance)
                            + tiny_weight(b, wb, parameters[i, 3], variance))
            if not isfinite(mean):
                raise ValueError("A contrast produced a non-finite ancestral estimate.")
            standardized = raw / sqrt(variance)
            if not isfinite(standardized):
                raise ValueError("A contrast produced a non-finite standardized contrast.")
            estimates[n + i] = mean
            rows[i, 0] = raw
            rows[i, 1] = variance
            rows[i, 2] = standardized
            rows[i, 3] = mean
    return result


def contrast_loadings(
    Py_ssize_t n, const Py_ssize_t[:, ::1] children,
    const double[:, ::1] parameters, const Py_ssize_t[::1] selected,
):
    """Project tip weights into selected CSR rows in output order.

    Each child occupies a contiguous interval in traversal order. Its weights
    are consumed just once, so both children can be replaced in place.
    """
    cdef Py_ssize_t count = children.shape[0], i, a, b, left, right, j, pos
    cdef Py_ssize_t[::1] start = np.arange(n + count, dtype=np.intp)
    cdef Py_ssize_t[::1] stop = np.arange(1, n + count + 1, dtype=np.intp)
    cdef Py_ssize_t[::1] dest = np.full(count, -1, dtype=np.intp)
    offsets = np.zeros(selected.shape[0] + 1, dtype=np.intp)
    cdef Py_ssize_t[::1] ptr = offsets
    with nogil:
        for i in range(count):
            a, b = children[i, 0], children[i, 1]
            if stop[a] != start[b] and stop[b] != start[a]:
                raise ValueError("Contrast children must be adjacent clades.")
            start[n + i] = min(start[a], start[b])
            stop[n + i] = max(stop[a], stop[b])
        for i in range(selected.shape[0]):
            j = selected[i]
            dest[j] = ptr[i]
            ptr[i + 1] = ptr[i] + (stop[n + j] - start[n + j])
    data = np.empty(ptr[selected.shape[0]])
    indices = np.empty(data.size, dtype=np.intp)
    cdef double[::1] values = data, work = np.ones(n)
    cdef Py_ssize_t[::1] columns = indices
    cdef double sign, weight
    with nogil:
        for i in range(count):
            for j in range(2):
                a = children[i, j]
                left, right = start[a], stop[a]
                sign = 1.0 if j == 0 else -1.0
                weight = parameters[i, j + 1]
                for b in range(left, right):
                    if dest[i] >= 0:
                        pos = dest[i] + (b - start[n + i])
                        columns[pos] = b
                        values[pos] = sign * work[b]
                    work[b] *= weight
    return data, indices, offsets


def prune_factor_rows(
    const Py_ssize_t[::1] offsets, double[::1] data, double relative_tolerance,
):
    """Zero roundoff-scale loadings relative to each CSR row's maximum."""
    cdef Py_ssize_t i, j
    cdef double tolerance
    with nogil:
        for i in range(offsets.shape[0] - 1):
            tolerance = 0.0
            for j in range(offsets[i], offsets[i + 1]):
                tolerance = max(tolerance, fabs(data[j]))
            tolerance *= relative_tolerance
            for j in range(offsets[i], offsets[i + 1]):
                if fabs(data[j]) <= tolerance:
                    data[j] = 0.0


cdef inline Py_ssize_t _preorder_lca(
    Py_ssize_t first, Py_ssize_t second,
    const Py_ssize_t[:, ::1] minima, const unsigned char[::1] levels,
) except -1 nogil:
    # The least parent index in (first, second] in preorder is the LCA.
    # Two overlapping power-of-two blocks cover that interval.
    cdef Py_ssize_t level, left, right
    if first > second:
        first, second = second, first
    if first < 0 or second >= minima.shape[1]:
        raise IndexError("Node index out of range.")
    if first == second:
        return first
    level = levels[second - first]
    left = minima[level, first + 1]
    right = minima[level, second - ((<Py_ssize_t>1) << level) + 1]
    return min(left, right)


def mad_pair_sums(
    const Py_ssize_t[::1] tips, const Py_ssize_t[:, ::1] minima,
    const unsigned char[::1] levels, const double[::1] depths, double scale, int workers=1,
):
    """Accumulate all effective pairs in tip-name order without a pair matrix."""
    if workers < 1 or workers > max(1, tips.shape[0]):
        raise ValueError("Invalid MAD worker count.")
    if workers > 1:
        return _mad_parallel(tips, minima, levels, depths, scale, workers)
    weights = np.zeros(depths.shape[0])
    constants = np.zeros(depths.shape[0])
    cdef double[::1] cut = weights, offset = constants
    cdef Py_ssize_t i, j, a, b, ancestor
    cdef double distance, ratio, weight, ca, cb, difference, objective = 0.0
    with nogil:
        for i in range(tips.shape[0]):
            a = tips[i]
            for j in range(i + 1, tips.shape[0]):
                b = tips[j]
                ancestor = _preorder_lca(a, b, minima, levels)
                distance = depths[a] + depths[b] - 2 * depths[ancestor]
                if distance <= 0:
                    raise ValueError("MAD rooting requires at least 3 effective leaves.")
                ratio = scale / distance
                weight = ratio * ratio
                cut[a] += weight
                cut[b] += weight
                cut[ancestor] -= 2 * weight
                ca = weight * (distance - 2 * depths[a])
                cb = weight * (distance - 2 * depths[b])
                offset[a] += ca
                offset[b] += cb
                offset[ancestor] -= ca + cb
                difference = depths[a] - depths[b]
                objective += weight * difference * difference
    return weights.tolist(), constants.tolist(), objective


def _mad_terms(
    const Py_ssize_t[::1] tips, const Py_ssize_t[:, ::1] minima,
    const unsigned char[::1] levels, const double[::1] depths, double scale,
    Py_ssize_t first, Py_ssize_t end, double[:, ::1] terms,
):
    cdef Py_ssize_t i, j, a, b, ancestor, k = 0
    cdef double distance, ratio, weight, difference
    with nogil:
        for i in range(first, end):
            a = tips[i]
            for j in range(i + 1, tips.shape[0]):
                b = tips[j]
                ancestor = _preorder_lca(a, b, minima, levels)
                distance = depths[a] + depths[b] - 2 * depths[ancestor]
                if distance <= 0:
                    raise ValueError("MAD rooting requires at least 3 effective leaves.")
                ratio = scale / distance
                weight = ratio * ratio
                difference = depths[a] - depths[b]
                terms[k, 0] = ancestor
                terms[k, 1] = weight
                terms[k, 2] = weight * (distance - 2 * depths[a])
                terms[k, 3] = weight * (distance - 2 * depths[b])
                terms[k, 4] = weight * difference * difference
                k += 1


cdef double _mad_reduce(
    const Py_ssize_t[::1] tips, Py_ssize_t first, Py_ssize_t end,
    const double[:, ::1] terms, double[::1] cut, double[::1] offset, double objective,
) except? -1 nogil:
    cdef Py_ssize_t i, j, a, b, ancestor, k = 0
    cdef double weight, ca, cb, a_cut, a_offset
    for i in range(first, end):
        a = tips[i]
        a_cut = cut[a]
        a_offset = offset[a]
        for j in range(i + 1, tips.shape[0]):
            b = tips[j]
            ancestor = <Py_ssize_t>terms[k, 0]
            weight = terms[k, 1]
            ca = terms[k, 2]
            cb = terms[k, 3]
            a_cut += weight
            cut[b] += weight
            cut[ancestor] -= 2 * weight
            a_offset += ca
            offset[b] += cb
            offset[ancestor] -= ca + cb
            objective += terms[k, 4]
            k += 1
        cut[a] = a_cut
        offset[a] = a_offset
    return objective


cdef object _mad_parallel(tips, minima, levels, depths, scale, int workers):
    # Compute independent terms concurrently. Consume rows in tip-name
    # order to preserve the serial rounding of every sum, even at near ties.
    from collections import deque
    from concurrent.futures import ThreadPoolExecutor
    cdef Py_ssize_t n = len(tips), width = max(1, 65536 // n)
    cdef Py_ssize_t first, end, start = 0, stop
    cdef double[::1] cut = np.zeros(len(depths)), offset = np.zeros(len(depths))
    cdef double[:, ::1] terms
    cdef const Py_ssize_t[::1] indices = tips
    cdef double objective = 0.
    pending = deque()
    # The caller is the reduction lane. Keep one reusable block per lane,
    # each at most 65536 pairs or one row for still larger trees.
    with ThreadPoolExecutor(workers - 1) as pool:
        while start < n or pending:
            if len(pending) == workers or start >= n:
                first, end, terms, job = pending.popleft()
                job.result()
                with nogil:
                    objective = _mad_reduce(indices, first, end, terms, cut, offset, objective)
                if start >= n:
                    continue
            else:
                terms = np.empty((n * width, 5))
            stop = min(start + width, n)
            job = pool.submit(_mad_terms, tips, minima, levels, depths, scale, start, stop, terms)
            pending.append((start, stop, terms, job))
            start = stop
    return list(cut), list(offset), objective


cdef inline void _multiply_words(
    const uint32_t* a, int n, const uint32_t* b, int m, uint32_t* product,
) noexcept nogil:
    """Multiply little-endian base-2**32 integers into n+m words."""
    cdef int i, j
    cdef uint64_t carry
    for j in range(m):
        product[j] = 0
    for i in range(n):
        carry = 0
        for j in range(m):
            # (B-1)**2 + (B-1) + (B-1) fits in two words.
            carry += <uint64_t>a[i] * b[j] + product[i + j]
            product[i + j] = <uint32_t>carry
            carry >>= 32
        product[i + m] = <uint32_t>carry


cdef inline double _scaled_distance(
    const uint32_t* words, int denominator_bits,
) noexcept nogil:
    """Round a positive 96-bit distance just once, as in int / int."""
    cdef uint64_t prefix, low = (<uint64_t>words[1] << 32) | words[0]
    cdef int shift
    if not words[2] and not (low >> 63):
        return ldexp(<double><int64_t>low, -denominator_bits)
    # Keep 63 leading bits so even the largest prefix converts with a
    # signed integer cast. A sticky bit distinguishes a midpoint from
    # a value above it when rounding the prefix to a 53-bit double.
    frexp(<double>words[2], &shift)
    shift += 1
    prefix = (<uint64_t>words[2] << (64 - shift)) | (low >> shift)
    if low & ((<uint64_t>1 << shift) - 1):
        prefix |= 1
    return ldexp(<double><int64_t>prefix, shift - denominator_bits)


def _mad_word_rows(
    const Py_ssize_t[::1] tips, const Py_ssize_t[:, ::1] minima,
    const unsigned char[::1] levels, const uint32_t[:, ::1] depths,
    double scale, int denominator_bits, int ratio_shift, uint64_t[:, ::1] totals,
    Py_ssize_t lane, Py_ssize_t lanes,
):
    cdef Py_ssize_t i, j, a, b, ancestor
    cdef int k
    cdef int64_t carry
    cdef uint32_t pair[3]
    cdef uint32_t factor[2]
    cdef uint32_t terms[11]
    cdef uint64_t scaled
    cdef double distance, scaled_ratio
    cdef double multiplier = ldexp(1.0, ratio_shift)
    cdef double lower = ldexp(1.0, <int>DBL_MANT_DIG - 1), upper = ldexp(1.0, 64)
    if lanes < 1 or lane < 0 or lane >= lanes:
        raise ValueError("Invalid MAD row partition.")
    with nogil:
        i = lane
        while i < tips.shape[0]:
            a = tips[i]
            for j in range(i + 1, tips.shape[0]):
                b = tips[j]
                ancestor = _preorder_lca(a, b, minima, levels)
                carry = 0
                for k in range(3):
                    carry += (<int64_t>depths[a, k] + depths[b, k]
                              - 2 * <int64_t>depths[ancestor, k])
                    pair[k] = <uint32_t>carry
                    carry >>= 32
                distance = _scaled_distance(pair, denominator_bits)
                if carry or distance <= 0:
                    raise ValueError("MAD rooting requires at least 3 effective leaves.")
                # In this range every binary64 value is an integer that fits
                # exactly in uint64_t. Preserve the original division rounding.
                scaled_ratio = (scale / distance) * multiplier
                if not (lower <= scaled_ratio < upper):
                    with gil:
                        return False
                scaled = <uint64_t>scaled_ratio
                factor[0] = <uint32_t>scaled
                factor[1] = <uint32_t>(scaled >> 32)
                _multiply_words(factor, 2, factor, 2, terms)
                _multiply_words(terms, 4, pair, 3, terms + 4)
                # Accumulate w and w*distance, deferring carries until the end.
                for k in range(11):
                    totals[a, k] += terms[k]
                    totals[b, k] += terms[k]
                    totals[ancestor, k] += terms[k]
            i += lanes
    return True


cdef object _mad_fixed_point(
    const Py_ssize_t[::1] tips, const Py_ssize_t[:, ::1] minima,
    const unsigned char[::1] levels, list depths, double scale,
    int denominator_bits, int ratio_shift, int workers,
):
    cdef uint32_t[:, ::1] words = np.empty((len(depths), 3), dtype=np.uint32)
    storage = np.zeros((workers, len(depths), 11), dtype=np.uint64)
    cdef uint64_t[:, ::1] totals = storage[0]
    cdef Py_ssize_t i
    cdef int k
    cdef object d, w, wd, objective = 0
    for i, d in enumerate(depths):
        for k in range(3):
            words[i, k] = (d >> (32 * k)) & 0xffffffff
    cdef tuple args = (tips, minima, levels, words, scale, denominator_bits, ratio_shift)
    if workers == 1:
        if not _mad_word_rows(*args, storage[0], 0, 1):
            return None
    else:
        from concurrent.futures import ThreadPoolExecutor
        # Interleave triangular rows. Each lane owns its accumulator and
        # the existing pair-count bound also covers the exact integer sum.
        with ThreadPoolExecutor(workers) as pool:
            jobs = []
            for lane in range(workers):
                jobs.append(pool.submit(_mad_word_rows, *args, storage[lane], lane, workers))
            for job in jobs:
                if not job.result():
                    return None
        for lane in range(1, workers):
            storage[0] += storage[lane]

    # For depths x,y and LCA z, D=x+y-2z. Each pair contributes
    # w*(x-y)**2 = w*(2*x*x + 2*y*y - 4*z*z - (x+y+2*z)*D).
    # Thus the two sums per node suffice even for the squared objective.
    # Only effective leaves can be endpoints, never common ancestors.
    leaves = set(tips)
    cut, offset = [], []
    for i, d in enumerate(depths):
        w = wd = 0
        for k in range(3, -1, -1):
            w = (w << 32) + totals[i, k]
        for k in range(10, 3, -1):
            wd = (wd << 32) + totals[i, k]
        twice_depth_weight = 2 * d * w
        if i in leaves:
            cut.append(w)
            offset.append(wd - twice_depth_weight)
            objective += d * (twice_depth_weight - wd)
        else:
            cut.append(-2 * w)
            offset.append(2 * twice_depth_weight)
            objective -= 2 * d * (twice_depth_weight + wd)
    return cut, offset, objective


def mad_exact_pair_sums(
    const Py_ssize_t[::1] tips, const Py_ssize_t[:, ::1] minima,
    const unsigned char[::1] levels, list depths, double scale,
    object depth_denominator, int weight_shift, int workers=1,
):
    """Use fixed-point sums where they are exact, Python integers otherwise."""
    if workers < 1 or workers > max(1, tips.shape[0]):
        raise ValueError("Invalid MAD worker count.")
    # Two 95-bit depths fit a 96-bit pair. At 92,682 tips there are fewer
    # than 2**32 pairs, so a 64-bit sum of 32-bit words cannot overflow.
    # Keep scaled distances normal and skip conversion for small trees.
    if (32 <= tips.shape[0] <= 92682 and 0 <= weight_shift <= 128
            and weight_shift % 2 == 0 and 0 < scale < math.inf
            and 0 < depth_denominator <= 2**1022
            and depth_denominator.bit_count() == 1
            and min(depths) >= 0 and max(depths).bit_length() <= 95):
        result = _mad_fixed_point(tips, minima, levels, depths, scale,
                                  depth_denominator.bit_length() - 1, weight_shift // 2, workers)
        if result is not None:
            return result

    cdef list cut = [0] * len(depths), offset = [0] * len(depths)
    cdef Py_ssize_t i, j, a, b, ancestor
    cdef double distance, ratio
    cdef int shift, exponent, bits = <int>DBL_MANT_DIG
    cdef object pair, weight, mantissa, ca, cb, difference, objective = 0
    for i in range(tips.shape[0]):
        a = tips[i]
        for j in range(i + 1, tips.shape[0]):
            b = tips[j]
            ancestor = _preorder_lca(a, b, minima, levels)
            pair = depths[a] + depths[b] - 2 * depths[ancestor]
            if pair <= 0:
                raise ValueError("MAD rooting requires at least 3 effective leaves.")
            distance = pair / depth_denominator
            ratio = scale / distance
            # Recover the full binary significand without reducing a ratio
            # for every pair. The smallest ratio fixes the common exponent.
            mantissa = <unsigned long long>ldexp(frexp(ratio, &exponent), bits)
            shift = weight_shift + 2 * (exponent - bits)
            weight = (mantissa * mantissa) << shift
            cut[a] += weight
            cut[b] += weight
            cut[ancestor] -= 2 * weight
            ca = weight * (pair - 2 * depths[a])
            cb = weight * (pair - 2 * depths[b])
            offset[a] += ca
            offset[b] += cb
            offset[ancestor] -= ca + cb
            difference = depths[a] - depths[b]
            objective += weight * difference * difference
    return cut, offset, objective


def ancestors(
    const Py_ssize_t[:, ::1] minima, const unsigned char[::1] levels,
    const Py_ssize_t[:, :] left, const Py_ssize_t[:, :] right,
    Py_ssize_t[:, ::1] result,
):
    cdef Py_ssize_t i, j
    with nogil:
        for i in range(result.shape[0]):
            for j in range(result.shape[1]):
                result[i, j] = _preorder_lca(left[i, j], right[i, j], minima, levels)


def shared_variance(
    const Py_ssize_t[:, ::1] minima, const unsigned char[::1] levels,
    const Py_ssize_t[::1] rows, const Py_ssize_t[::1] columns,
    const double[::1] variances, double[:, ::1] result,
):
    """Write a disjoint block of rows, without a matrix of ancestor indices."""
    cdef Py_ssize_t i, j
    with nogil:
        for i in range(result.shape[0]):
            for j in range(result.shape[1]):
                result[i, j] = variances[_preorder_lca(rows[i], columns[j], minima, levels)]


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


def patristic_rows(
    list names, const Py_ssize_t[::1] tips, const Py_ssize_t[::1] offsets,
    const Py_ssize_t[::1] neighbours, const double[::1] lengths, object reduce_row=None,
):
    """Walk from each tip in input order, keeping only one row of scratch space."""
    cdef Py_ssize_t n = offsets.shape[0] - 1
    cdef Py_ssize_t[::1] stack = np.empty(n, dtype=np.intp)
    cdef Py_ssize_t[::1] previous = np.empty(n, dtype=np.intp)
    cdef double[::1] distance = np.empty(n)
    cdef Py_ssize_t[::1] ordered = np.empty(tips.shape[0], dtype=np.intp)
    cdef Py_ssize_t[::1] tip_id = np.full(n, -1, dtype=np.intp)
    cdef Py_ssize_t i, j, node, other, edge, size, count
    cdef dict result = {}, row
    for i in range(tips.shape[0]):
        tip_id[tips[i]] = i
    for i in range(tips.shape[0]):
        with nogil:
            node = tips[i]
            stack[0] = node
            previous[node] = -1
            distance[node] = 0.0
            size, count = 1, 0
            while size:
                size -= 1
                node = stack[size]
                if tip_id[node] >= 0:
                    ordered[count] = node
                    count += 1
                for edge in range(offsets[node], offsets[node + 1]):
                    other = neighbours[edge]
                    if other != previous[node]:
                        previous[other] = node
                        distance[other] = distance[node] + lengths[edge]
                        stack[size] = other
                        size += 1
        if reduce_row is not None:
            result[names[i]] = reduce_row(i, np.asarray(distance)[np.asarray(tips)])
            continue
        row = {}
        for j in range(count):
            node = ordered[j]
            row[names[tip_id[node]]] = distance[node]
        result[names[i]] = row
    return result


def affine_covariance(
    const Py_ssize_t[:, ::1] minima, const unsigned char[::1] levels,
    const Py_ssize_t[::1] indices, const double[::1] factors,
    const double[::1] loadings, const double[::1] variances,
    double[:, ::1] result,
):
    """Fill both triangles and signal when the log-space evaluation is needed."""
    cdef Py_ssize_t i, j, a, b, ancestor
    cdef double value, factor
    with nogil:
        for i in range(indices.shape[0]):
            a = indices[i]
            result[i, i] = variances[a]
            for j in range(i + 1, indices.shape[0]):
                b = indices[j]
                if a == b:
                    value = variances[a]
                else:
                    ancestor = _preorder_lca(a, b, minima, levels)
                    factor = factors[ancestor]
                    value = loadings[a] * loadings[b] * factor
                    if not isfinite(value) or (value == 0 and factor > 0):
                        with gil:
                            return False
                result[i, j] = result[j, i] = value
    return True


def propagate_affine(
    const Py_ssize_t[:] parents, const double[:] slopes, double[::1] state,
    Py_ssize_t start=0,
):
    """Propagate pre-drawn innovations in place, optionally skipping a fixed root."""
    cdef Py_ssize_t i, parent
    cdef double value
    with nogil:
        for i in range(start, state.shape[0]):
            parent = parents[i]
            value = 0.0 if parent < 0 else state[parent]
            state[i] = slopes[i] * value + state[i]


def update_profile_maxima(
    const double[:, :] scores, double[:, ::1] best, Py_ssize_t[:, ::1] at,
    Py_ssize_t index, double tolerance,
):
    """Keep the earliest tied grid point, without allocating masks or gathers."""
    cdef Py_ssize_t i, j
    with nogil:
        for i in range(scores.shape[0]):
            for j in range(scores.shape[1]):
                if scores[i, j] > best[i, j] + tolerance:
                    best[i, j] = scores[i, j]
                    at[i, j] = index


def whitening_coefficients(
    const Py_ssize_t[::1] destinations, const Py_ssize_t[::1] first,
    const Py_ssize_t[::1] second, const Py_ssize_t[::1] rows,
    double[::1] precision, const double[:] slopes, const double[:] innovations,
    double root_variance, double logdet,
):
    """Prepare rotations in postorder, preserving Python's correctly scaled hypot."""
    cdef Py_ssize_t i, dest, n = destinations.shape[0]
    cdef double left, right, norm, divisor, variance
    # A platform C hypot can round differently from math.hypot. Optimizers
    # compare nearby likelihoods, so use the original function for both norms.
    cdef object norm2 = math.hypot
    cosines, sines, scales = np.ones(n), np.zeros(n), np.empty(n)
    cdef double[::1] c = cosines, s = sines, inv = scales
    for i in range(n):
        dest = destinations[i]
        norm = precision[first[i]]
        if rows[i] >= 0:
            left, right = norm, precision[second[i]]
            norm = norm2(left, right)
            if norm:
                c[i], s[i] = left / norm, right / norm
        variance = root_variance if dest == 0 else innovations[dest]
        divisor = norm2(1.0, norm * sqrt(variance))
        logdet += 2 * log(divisor)
        inv[i] = 1 / divisor
        precision[dest] = norm * (slopes[dest] / divisor) if dest else norm
    return cosines, sines, scales, logdet


cdef inline double _logaddexp(double x, double y) noexcept nogil:
    # The equality branch also handles two impossible states (-inf, -inf).
    if x == y:
        return x + 0.69314718055994530942
    if x > y:
        return x + log1p(exp(y - x))
    return y + log1p(exp(x - y))


def mk_parent(terms, Py_ssize_t rows, Py_ssize_t states):
    """Combine child messages in order, without a characters x states² temporary."""
    result = np.zeros((rows, states))
    scales = np.empty(rows)
    cdef double[:, ::1] output = result
    cdef double[::1] maxima = scales
    cdef const double[:, :] matrix, inside
    cdef Py_ssize_t row, i, j
    cdef double total, scale
    for matrix, inside in terms:
        with nogil:
            for row in range(rows):
                for i in range(states):
                    total = matrix[i, 0] + inside[row, 0]
                    for j in range(1, states):
                        total = _logaddexp(total, matrix[i, j] + inside[row, j])
                    output[row, i] += total
    with nogil:
        for row in range(rows):
            scale = output[row, 0]
            for i in range(1, states):
                if output[row, i] > scale:
                    scale = output[row, i]
            maxima[row] = scale
            if isfinite(scale):
                for i in range(states):
                    output[row, i] -= scale
    return result, scales


cdef int _weighted_log_prefix(double[::1] column, double weight) except -1 nogil:
    # Walk backwards so the previous doubling step is still available.
    cdef Py_ssize_t shift = 1, i
    cdef double offset
    while shift < column.shape[0]:
        offset = shift * weight
        for i in range(column.shape[0] - 1, shift - 1, -1):
            column[i] = _logaddexp(column[i], offset + column[i - shift])
        shift *= 2
    return 0


def log_geometric_transition(
    double log_a, double log_b, double log_one,
    Py_ssize_t bound, Py_ssize_t cap, Py_ssize_t block,
):
    """Log-domain offspring convolution, preserving the blocked prefix order."""
    matrix = np.full((bound + 1, cap + 1), -np.inf)
    cdef double[:, ::1] result = matrix
    cdef double[::1] positive = np.full(bound, -np.inf)
    cdef double[::1] column = np.empty(bound)
    cdef bint blocked = bound >= 8 * block and -log_a * (block - 1) <= 1024
    cdef double[::1] carry = np.empty((bound - 1) // block if blocked else 0)
    cdef Py_ssize_t i, k, j, start, stop
    cdef double prefix, offset
    with nogil:
        result[0, 0] = 0.0
        for i in range(bound):
            result[i + 1, 0] = (i + 1) * log_a
        for k in range(1, cap + 1):
            # The last ancestor either produces one copy or continues the
            # positive geometric tail. Extinction adds a weighted prefix.
            for i in range(bound):
                positive[i] = _logaddexp(log_one + result[i, k - 1], log_b + positive[i])
                column[i] = positive[i]
            if blocked:
                for j in range(carry.shape[0] + 1):
                    start = j * block
                    stop = min(start + block, bound)
                    prefix = column[start]
                    for i in range(start + 1, stop):
                        offset = log_a * (i - start)
                        prefix = _logaddexp(prefix, column[i] - offset)
                        column[i] = prefix + offset
                    if j < carry.shape[0]:
                        carry[j] = column[stop - 1]
                _weighted_log_prefix(carry, log_a * block)
                for i in range(block, bound):
                    offset = log_a + log_a * (i % block)
                    column[i] = _logaddexp(column[i], carry[i // block - 1] + offset)
            else:
                _weighted_log_prefix(column, log_a)
            for i in range(bound):
                result[i + 1, k] = column[i]
    return matrix


def censored_columns(
    double extinction, double continuation, double coefficient, double[:, ::1] by_count,
):
    """Fill the observed counts below the censoring threshold."""
    cdef Py_ssize_t i, j, bound = by_count.shape[1] - 1
    cdef double[::1] positive = np.zeros(bound)
    with nogil:
        by_count[0, 0] = 1.0
        for i in range(1, bound + 1):
            by_count[0, i] = by_count[0, i - 1] * extinction
        for j in range(1, by_count.shape[0]):
            for i in range(bound):
                positive[i] = continuation * positive[i] + coefficient * by_count[j - 1, i]
                by_count[j, i + 1] = positive[i] + extinction * by_count[j, i]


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


def scale_observed_rows(
    const Py_ssize_t[::1] nodes, const double[::1] scales,
    const double[:, :] values, double[:, ::1] state,
):
    """Initialize all GLS right-hand sides without an observed-by-column copy."""
    cdef Py_ssize_t i, j, node
    with nogil:
        for i in range(nodes.shape[0]):
            node = nodes[i]
            for j in range(values.shape[1]):
                state[node, j] = values[i, j] * scales[i]


def rotate(
    double[:, ::1] state, double[:, :] result,
    const Py_ssize_t[::1] destinations, const Py_ssize_t[::1] first,
    const Py_ssize_t[::1] second, const Py_ssize_t[::1] residual_rows,
    const double[::1] cosine, const double[::1] sine, const double[::1] scales,
):
    """Apply whitening rotations in the supplied order without gathering row copies."""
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


def shift_regimes(
    const Py_ssize_t[:] parents, const Py_ssize_t[:] labels, const double[:] slopes,
    const double[:] weights, double[:, ::1] design, gradient=None,
):
    """Propagate OU design rows and their optional derivative in preorder."""
    cdef Py_ssize_t node, col, parent
    cdef const double[:] times, dweights
    cdef double[:, ::1] derivative
    cdef bint differentiate = gradient is not None
    if differentiate:
        times, dweights, derivative = gradient
    with nogil:
        for node in range(1, parents.shape[0]):
            parent = parents[node]
            for col in range(1, design.shape[1]):
                if differentiate:
                    derivative[node, col] = slopes[node] * (
                        derivative[parent, col] - times[node] * design[parent, col]
                    )
                design[node, col] = slopes[node] * design[parent, col]
            if labels[node] != 0:
                design[node, labels[node]] += weights[node]
                if differentiate:
                    derivative[node, labels[node]] += dweights[node]


def shift_tip_times(
    const Py_ssize_t[::1] parents, const Py_ssize_t[::1] leaves,
    const double[::1] times, const Py_ssize_t[::1] nodes,
    const Py_ssize_t[:, ::1] intervals, double[::1] durations,
):
    """Pack each branch's actual descendant durations, starting at its parent."""
    cdef double[::1] ages = np.empty(times.shape[0])
    cdef Py_ssize_t i, node, first, last, child, row, pos = 0
    with nogil:
        for i in range(nodes.shape[0]):
            node = nodes[i]
            first, last = intervals[i, 0], intervals[i, 1]
            ages[node] = times[node]
            for child in range(node + 1, leaves[last - 1] + 1):
                ages[child] = ages[parents[child]] + times[child]
            for row in range(first, last):
                durations[pos] = ages[leaves[row]]
                pos += 1


def encode_codon_row(
    str sequence, name, const unsigned char[::1] symbols,
    uint64_t[:, :, ::1] cache, uint64_t[::1] output, decode,
):
    """Only construct a Python token for the first occurrence of each codon."""
    cdef Py_ssize_t j, start
    cdef unsigned int a, b, c
    cdef uint64_t mask
    for j in range(output.shape[0]):
        start = 3 * j
        a, b, c = ord(sequence[start]), ord(sequence[start + 1]), ord(sequence[start + 2])
        if a < 128 and b < 128 and c < 128:
            a, b, c = symbols[a], symbols[b], symbols[c]
            mask = cache[a, b, c]
            if mask == 0:
                mask = decode(sequence[start:start + 3], name, j)
                cache[a, b, c] = mask
        else:
            mask = decode(sequence[start:start + 3], name, j)
        output[j] = mask


ctypedef fused Pattern:
    uint32_t
    uint64_t


def singleton_counts(const Pattern[:, :] patterns, const Py_ssize_t[:] weights,
                     Py_ssize_t states):
    """Tally only unambiguous site patterns with integer multiplicities."""
    cdef Py_ssize_t i, j
    cdef int exponent
    cdef Pattern mask
    cdef Py_ssize_t bins[16]
    result = np.zeros(states, dtype=np.intp)
    cdef Py_ssize_t[::1] counts = result
    if states == 4:
        # All DNA ambiguity masks fit in sixteen bins. Select the four
        # singleton bins after the pass to avoid per-site bit scans.
        with nogil:
            for i in range(16):
                bins[i] = 0
            for j in range(patterns.shape[1]):
                for i in range(patterns.shape[0]):
                    mask = patterns[i, j]
                    if mask < 16:
                        bins[mask] += weights[j]
            for i in range(4):
                counts[i] = bins[1 << i]
        return result
    with nogil:
        for j in range(patterns.shape[1]):
            for i in range(patterns.shape[0]):
                mask = patterns[i, j]
                if mask != 0 and (mask & (mask - 1)) == 0:
                    # A single set bit converts to double exactly, even for GGG.
                    frexp(<double>mask, &exponent)
                    if exponent <= states:
                        counts[exponent - 1] += weights[j]
    return result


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


cdef inline double _brownian_edge(
    double rate, double length, bint allow_underflow,
) except -1.0 nogil:
    cdef double variance = rate * length
    if not isfinite(variance):
        raise ValueError(
            "An evolutionary variance exceeds floating-point range; rescale the input units."
        )
    if variance == 0.0 and rate > 0.0 and length > 0.0 and not allow_underflow:
        raise ValueError(
            "An evolutionary variance underflowed; rescale the input units."
        )
    return variance


cdef struct _BrownianProduct:
    double mean, variance, gain, larger, ratio


cdef inline int _brownian_product(
    _BrownianProduct *result, double a, double b, double left, double right,
    object tiny_ratio_mean,
) except -1 nogil:
    """Multiply messages with at least one positive variance, as in _merge."""
    cdef double larger = max(left, right), smaller = min(left, right)
    cdef double ratio = smaller / larger, denominator = 1.0 + ratio
    result.larger = larger
    result.ratio = ratio
    result.gain = (left / larger) / denominator
    result.mean = ((right / larger) / denominator) * a + result.gain * b
    if smaller > 0.0 and ratio < DBL_MIN:
        with gil:
            result.mean = tiny_ratio_mean(a, b, left, right)
    result.variance = smaller / denominator
    if smaller > 0.0 and result.variance == 0.0:
        raise ValueError(
            "A positive conditional variance underflowed; rescale the input units."
        )
    return 0


def brownian_prune(
    const Py_ssize_t[::1] parents, const double[::1] lengths,
    double[::1] means, double[::1] variances, double rate,
    double local_log_variance, double local_quadratic,
    bint allow_edge_underflow, bint half_quadratic, constraint_error, tiny_ratio_mean,
):
    """Merge Brownian messages in reverse preorder, retaining terms for math.fsum."""
    cdef Py_ssize_t i, p, count = 1, n = parents.shape[0]
    cdef double left, right, denominator, standardized
    cdef _BrownianProduct product
    logs = np.empty(n)
    squares = np.empty(n)
    cdef double[::1] log_terms = logs, quadratic = squares
    log_terms[0] = local_log_variance
    quadratic[0] = local_quadratic
    with nogil:
        for i in range(n - 1, 0, -1):
            if variances[i] < 0.0:
                continue
            right = variances[i] + _brownian_edge(rate, lengths[i], allow_edge_underflow)
            if not isfinite(right):
                raise ValueError("An ancestral variance exceeds floating-point range.")
            p = parents[i]
            left = variances[p]
            if left < 0.0:
                means[p], variances[p] = means[i], right
                continue
            if left == 0.0 and right == 0.0:
                if means[p] != means[i]:
                    with gil:
                        raise constraint_error(
                            "Conflicting exact observations have zero likelihood across "
                            "zero-length branches or under sigma2=0."
                        )
                continue
            _brownian_product(&product, means[p], means[i], left, right, tiny_ratio_mean)
            denominator = 1.0 + product.ratio
            standardized = (means[p] - means[i]) / sqrt(product.larger)
            if half_quadratic:
                quadratic[count] = (0.5 * standardized) * (standardized / denominator)
            else:
                quadratic[count] = (standardized * standardized) / denominator
            log_terms[count] = log(product.larger) + log1p(product.ratio)
            count += 1
            means[p], variances[p] = product.mean, product.variance
    return memoryview(logs)[:count], memoryview(squares)[:count]


def brownian_smooth(
    const Py_ssize_t[::1] parents, const double[::1] lengths,
    double[::1] means, double[::1] variances, double rate, tiny_ratio_mean,
):
    """Replace upward messages with posterior moments from root to tips."""
    cdef Py_ssize_t i, p
    cdef double edge
    cdef _BrownianProduct product
    with nogil:
        if variances[0] < 0.0:
            raise ValueError("The flat root prior is improper without observed tip values.")
        for i in range(1, parents.shape[0]):
            p = parents[i]
            edge = _brownian_edge(rate, lengths[i], False)
            if edge == 0.0:
                means[i], variances[i] = means[p], variances[p]
            elif variances[i] < 0.0:
                means[i], variances[i] = means[p], variances[p] + edge
            else:
                _brownian_product(
                    &product, means[i], means[p], variances[i], edge, tiny_ratio_mean,
                )
                means[i] = product.mean
                variances[i] = product.variance + product.gain * product.gain * variances[p]
            if not isfinite(variances[i]):
                raise ValueError("An ancestral variance exceeds floating-point range.")


cdef struct _Affine:
    double offset, slope, variance
    double quadratic, linear, constant


cdef inline bint _ou_merge(_Affine *left, _Affine right, double log_2pi) noexcept nogil:
    """Accumulate the Gaussian overlap as a polynomial in theta - reference."""
    cdef double variance, scale, offset, slope, small, large, denom, w1, w2
    left.quadratic += right.quadratic
    left.linear += right.linear
    left.constant += right.constant
    if right.variance < 0.0:
        return True
    if left.variance < 0.0:
        left.offset = right.offset
        left.slope = right.slope
        left.variance = right.variance
        return True
    variance = left.variance + right.variance
    if not isfinite(variance) or variance == 0.0:
        return False
    scale = sqrt(variance)
    offset = (left.offset - right.offset) / scale
    slope = (left.slope - right.slope) / scale
    if not isfinite(offset) or not isfinite(slope):
        return False
    left.quadratic += 0.5 * slope * slope
    left.linear += offset * slope
    left.constant += 0.5 * (log_2pi + log(variance) + offset * offset)
    if not isfinite(left.constant):
        return False
    if left.variance == 0.0:
        return True
    if right.variance == 0.0:
        left.offset = right.offset
        left.slope = right.slope
        left.variance = 0.0
        return True
    small = min(left.variance, right.variance)
    large = max(left.variance, right.variance)
    denom = 1.0 + small / large
    w1 = (right.variance / large) / denom
    w2 = (left.variance / large) / denom
    left.offset = w1 * left.offset + w2 * right.offset
    left.slope = w1 * left.slope + w2 * right.slope
    left.variance = small / denom
    return left.variance > 0.0


def ou_profile_coefficients(
    const Py_ssize_t[::1] offsets, const Py_ssize_t[::1] children,
    const double[::1] lengths, const double[:, ::1] local,
    double alpha, double root_variance, double reference, double log_2pi,
):
    """Profile OU in one postorder pass. Defer extreme ranges to scalar arithmetic."""
    cdef Py_ssize_t n = lengths.shape[0], i, j, child
    cdef _Affine factor, incoming, prior
    cdef double exponent, decay, attenuation, innovation
    cdef double[:, ::1] up = np.empty((n, 6))
    if n == 0:
        raise ValueError("An OU tree must have a root.")
    with nogil:
        for i in range(n - 1, -1, -1):
            factor = _Affine(local[i, 0], 0.0, local[i, 1], 0.0, 0.0, local[i, 2])
            for j in range(offsets[i], offsets[i + 1]):
                child = children[j]
                incoming = _Affine(
                    up[child, 0], up[child, 1], up[child, 2],
                    up[child, 3], up[child, 4], up[child, 5],
                )
                if not _ou_merge(&factor, incoming, log_2pi):
                    with gil:
                        return None
            if i == 0:
                prior = _Affine(reference, 1.0, root_variance, 0.0, 0.0, 0.0)
                if not _ou_merge(&prior, factor, log_2pi):
                    with gil:
                        return None
                break
            if factor.variance >= 0.0:
                exponent = alpha * lengths[i]
                decay = exp(-exponent)
                attenuation = -expm1(-exponent)
                innovation = root_variance * -expm1(-2.0 * exponent)
                factor.variance += innovation
                if (exponent < DBL_MIN or innovation <= 0.0 or decay == 0.0
                        or not isfinite(factor.variance)
                        or log(factor.variance) + 2.0 * exponent >= log(DBL_MAX)):
                    with gil:
                        return None
                factor.offset = (factor.offset - attenuation * reference) / decay
                factor.slope = (factor.slope - attenuation) / decay
                factor.variance = factor.variance / decay / decay
                factor.constant -= exponent
            up[i, 0], up[i, 1], up[i, 2] = factor.offset, factor.slope, factor.variance
            up[i, 3], up[i, 4], up[i, 5] = factor.quadratic, factor.linear, factor.constant
    return prior.quadratic, prior.linear, prior.constant


def mk_er_transitions(const double[::1] lengths, double rate, Py_ssize_t states):
    """Evaluate the ER formula for distinct branch lengths."""
    values = np.empty((lengths.shape[0], states, states))
    cdef double[:, :, ::1] output = values
    cdef Py_ssize_t edge, i, j
    cdef double exponent, other, same
    with nogil:
        for edge in range(lengths.shape[0]):
            exponent = -<double>states * (rate * lengths[edge])
            other = -expm1(exponent) / states
            same = other + exp(exponent)
            for i in range(states):
                for j in range(states):
                    output[edge, i, j] = same if i == j else other
    return values


def mk_inside(
    const Py_ssize_t[::1] offsets, const Py_ssize_t[::1] children,
    const Py_ssize_t[::1] indices, const double[:, :, ::1] matrices,
    double[:, ::1] inside, double[:, ::1] terms=None, double[:, ::1] prefix=None,
):
    """Prune one Mk character. Store sibling prefixes only for smoothing."""
    cdef Py_ssize_t n = inside.shape[0], states = inside.shape[1]
    cdef Py_ssize_t node, position, child, edge, i, j
    cdef double total, peak
    cdef double[::1] scales = np.zeros(n)
    with nogil:
        for node in range(n - 1, -1, -1):
            if offsets[node] == offsets[node + 1]:
                continue
            for position in range(offsets[node], offsets[node + 1]):
                child = children[position]
                edge = indices[child]
                scales[node] += scales[child]
                for i in range(states):
                    total = matrices[edge, i, 0] + inside[child, 0]
                    for j in range(1, states):
                        total = _logaddexp(total, matrices[edge, i, j] + inside[child, j])
                    if terms is not None:
                        terms[child, i] = total
                        prefix[child, i] = inside[node, i]
                    inside[node, i] += total
            peak = inside[node, 0]
            for i in range(1, states):
                peak = max(peak, inside[node, i])
            if isfinite(peak):
                for i in range(states):
                    inside[node, i] -= peak
            scales[node] += peak
    return scales[0]


def mk_outside(
    const Py_ssize_t[::1] offsets, const Py_ssize_t[::1] children,
    const Py_ssize_t[::1] indices, const double[:, :, ::1] matrices,
    const double[:, ::1] terms, double[:, ::1] outside,
):
    """Replace sibling prefixes with outside messages in preorder."""
    cdef Py_ssize_t states = outside.shape[1]
    cdef Py_ssize_t node, position, child, edge, i, j
    cdef double total, norm
    cdef double[::1] suffix = np.empty(states), weight = np.empty(states)
    with nogil:
        for node in range(outside.shape[0]):
            if offsets[node] == offsets[node + 1]:
                continue
            for i in range(states):
                suffix[i] = 0.0
            for position in range(offsets[node + 1] - 1, offsets[node] - 1, -1):
                child = children[position]
                edge = indices[child]
                for i in range(states):
                    # Never subtract a child's contribution: both can be -inf.
                    weight[i] = outside[node, i] + (outside[child, i] + suffix[i])
                    suffix[i] += terms[child, i]
                for j in range(states):
                    total = matrices[edge, 0, j] + weight[0]
                    for i in range(1, states):
                        total = _logaddexp(total, matrices[edge, i, j] + weight[i])
                    outside[child, j] = total
                norm = outside[child, 0]
                for j in range(1, states):
                    norm = _logaddexp(norm, outside[child, j])
                if isfinite(norm):
                    for j in range(states):
                        outside[child, j] -= norm


def mk_small_transition(const double[:, :] matrix, double tolerance):
    """Check, clip and normalize a small dense matrix in NumPy's summation order."""
    cdef Py_ssize_t rows = matrix.shape[0], states = matrix.shape[1], i, j
    cdef double raw, clipped, value
    cdef bint negative = False, invalid = False
    result = np.empty((rows, states))
    cdef double[:, ::1] output = result
    with nogil:
        for i in range(rows):
            raw = clipped = 0.0
            for j in range(states):
                value = matrix[i, j]
                if not isfinite(value):
                    raise ValueError("Failed to calculate a finite Mk transition matrix.")
                if value < -tolerance:
                    negative = True
                raw += value
                value = max(value, 0.0)
                clipped += value
                output[i, j] = value
            if raw <= 0.0 or fabs(raw - 1.0) > tolerance:
                invalid = True
            elif not negative:
                for j in range(states):
                    output[i, j] /= clipped
        if negative:
            raise ValueError(
                "Mk matrix exponentiation produced materially negative probabilities."
            )
        if invalid:
            raise ValueError(
                "Mk matrix exponentiation produced invalid transition-probability rows."
            )
    return result


def radte_age_forward(
    const Py_ssize_t[::1] order, const Py_ssize_t[::1] offsets,
    const Py_ssize_t[::1] parents, const double[::1] lower, const double[::1] upper,
    double gap, const double[::1] fractions, double[::1] native,
):
    """Apply parent ceilings in topological order and record the active graph."""
    cdef Py_ssize_t n = order.shape[0], k, i, j, p, active
    cdef double high, candidate
    limiting = np.empty(n, dtype=np.intp)
    widths = np.empty(n)
    cdef Py_ssize_t[::1] selected = limiting
    cdef double[::1] width = widths
    with nogil:
        for k in range(n):
            i = order[k]
            high = upper[i]
            active = -1
            for j in range(offsets[i], offsets[i+1]):
                p = parents[j]
                candidate = native[p] - gap
                if candidate < high:
                    high = candidate
                    active = p
            selected[i] = active
            width[i] = max(high - lower[i], 0.)
            native[i] = lower[i] + fractions[i] * width[i]
    return limiting, widths


def radte_age_reverse(
    const Py_ssize_t[::1] order, const Py_ssize_t[::1] parent,
    const double[::1] width, const double[::1] fractions, double[::1] gradient,
):
    """Accumulate the age derivative of each shared event into its active parent."""
    cdef Py_ssize_t k, i
    with nogil:
        for k in range(order.shape[0]-1, -1, -1):
            i = order[k]
            if parent[i] >= 0:
                gradient[parent[i]] += gradient[i] * fractions[i]
            gradient[i] *= width[i]


# Independent-clock conditional intervals. An incidence is one end of an
# edge, so a shared age can have more than three incidences.
cdef struct RateSlice:
    const double* neighbor
    const double* residual
    Py_ssize_t count
    double center
    double threshold
    double radius


cdef inline double _slice_change(double old, double new, double step) noexcept nogil:
    # Signed durations have the same sign. Near a very short branch the
    # relative step may round to -1, so use the durations directly there.
    if fabs(step) < 0.125 * fabs(old):
        return -log1p(step / old)
    return log(old / new)


cdef double _slice_root(
    RateSlice* row, double inner, double outer
) except -1 nogil:
    """Safeguarded Halley iterations inside a certified first bracket."""
    cdef double x = inner + (outer - inner) * 0.5
    cdef double f, slope, half_second, d, change, r, proposal, last, other, step
    cdef Py_ssize_t k, iteration
    last = fabs(outer - inner)
    for iteration in range(256):
        if x == inner or x == outer:
            return x
        f = -row.threshold
        slope = half_second = 0
        for k in range(row.count):
            other = row.neighbor[k]
            d = x - other
            change = _slice_change(row.center - other, d, x - row.center)
            r = row.residual[k]
            f += change * (2 * r + change)
            r += change
            slope -= 2 * r / d
            half_second += (1 + r) / (d * d)
        if fabs(f) <= DBL_EPSILON * fabs(x * slope):
            return x
        if f > 0:
            outer = x
        else:
            inner = x
        if slope != 0:
            step = f / slope
            if fabs(step * half_second) < 0.75 * fabs(slope):
                step = f / (slope - step * half_second)
            proposal = x - step
            if (fabs(proposal - x) < 0.5 * last and
                    min(inner, outer) < proposal < max(inner, outer)):
                last = fabs(proposal - x)
                x = proposal
                continue
        last = fabs(outer - inner)
        x = inner + (outer - inner) * 0.5
    with gil:
        raise ArithmeticError("Rate-slice root did not converge.")


cdef double _slice_endpoint(
    RateSlice* row, double limit, bint* limited
) except -1 nogil:
    """Scan outward, subdividing only when a crossing could be hidden."""
    cdef double a = row.center, b = limit, fa = -row.threshold
    cdef double fb, change, r, other, curvature, ratio, h, middle
    cdef Py_ssize_t k
    # Avoid bisecting an arbitrarily wide calibration (e.g. --max-age)
    # down to the local branch scale.
    if fabs(b - a) > row.radius:
        b = a + row.radius if b > a else a - row.radius
    while a != limit:
        h = b - a
        fb = -row.threshold
        curvature = 0
        for k in range(row.count):
            other = row.neighbor[k]
            change = _slice_change(row.center - other, b - other, b - row.center)
            r = row.residual[k]
            fb += change * (2 * r + change)
            # On the segment a + u*h, f''(u)/2 is the sum of
            # (1 + residual(u)) * (h / duration(u))**2. Bound the
            # negative part using monotonicity of each edge's duration.
            r += min(0.0, change)
            if r < -1:
                ratio = h / min(fabs(a - other), fabs(b - other))
                curvature += (-1 - r) * ratio * ratio
        # f(u) <= (1-u)*(fa + u*curvature) + u*fb. If curvature <= -fa,
        # a negative fb excludes all crossings. Otherwise any zero has
        # positive outward slope (by the same bound up to that zero).
        middle = a + h * 0.5
        if curvature > -fa and middle != a and middle != b:
            b = middle
            continue
        if fb == 0:
            return b
        if fb > 0:
            return _slice_root(row, a, b)
        a = b
        fa = fb
        b = min(limit, a + 2*h) if h > 0 else max(limit, a + 2*h)
    limited[0] = True
    return limit


def rate_slice_endpoints(
    const Py_ssize_t[::1] free, const Py_ssize_t[::1] offsets,
    const double[::1] neighbors, const double[::1] residuals,
    const double[::1] ages, double[::1] lower, double[::1] upper,
    double threshold,
):
    """Replace chronology limits with endpoints in place, one CSR row at a time."""
    cdef RateSlice row
    cdef Py_ssize_t i, j, start, stop, k
    cdef bint limited = False
    if (neighbors.shape[0] != residuals.shape[0] or
            offsets.shape[0] != free.shape[0] + 1 or
            lower.shape[0] != ages.shape[0] or upper.shape[0] != ages.shape[0]):
        raise ValueError("Inconsistent rate-slice dimensions.")
    row.threshold = threshold
    with nogil:
        # A constraint gap can be violated by the optimizer tolerance.
        # Keep fixed ages at the fitted point even in that case.
        for j in range(ages.shape[0]):
            if lower[j] > ages[j] + 1e-10 or upper[j] < ages[j] - 1e-10:
                with gil:
                    raise ValueError("Fitted ages violate rate-slice chronology bounds.")
            lower[j] = min(lower[j], ages[j])
            upper[j] = max(upper[j], ages[j])
        for i in range(free.shape[0]):
            j = free[i]
            start, stop = offsets[i], offsets[i+1]
            if not 0 <= start <= stop <= neighbors.shape[0]:
                with gil:
                    raise ValueError("Invalid rate-slice offsets.")
            row.center = ages[j]
            if start == stop:
                limited = True
                continue
            row.neighbor = &neighbors[start]
            row.residual = &residuals[start]
            row.count = stop - start
            row.radius = DBL_MAX
            for k in range(start, stop):
                if not (neighbors[k] < lower[j] or neighbors[k] > upper[j]):
                    with gil:
                        raise ValueError("Rate-slice domain must preserve positive durations.")
                row.radius = min(row.radius, 2 * fabs(neighbors[k] - row.center))
            lower[j] = _slice_endpoint(&row, lower[j], &limited)
            upper[j] = _slice_endpoint(&row, upper[j], &limited)
    return limited

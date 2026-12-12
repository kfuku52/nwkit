"""Linear duplication/loss and retained genome-multiplication count likelihoods.

Finite matrices retain, rather than renormalize, probability outside the state
space. Callers must check convergence as the maximum count is increased.
"""

import math
from collections import ChainMap, OrderedDict
from copy import copy
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.special import gammaln, logsumexp
from scipy.stats import binom, gamma

_LOG_PRUNING_WORKSPACE_BYTES = 1024**2
_PULSE_BATCH_ENTRIES = 4096
_TRANSITION_CACHE_BYTES = 8 * 1024**2
_TRANSITION_CACHE_ENTRIES = 4096
_EDGE_PROBABILITY_CACHE_ENTRIES = 4096
_EMISSION_CACHE_BYTES = 16 * 1024**2
_SELECTION_PROBABILITY_FLOOR = np.finfo(float).tiny / np.finfo(float).eps
_GEOMETRIC_RECURRENCE_MIN_COUNT = 256
_LOG_BRANCH_BLOCK_SIZE = 32
_WIDE_PRUNING_MIN_STATES = 256
_PRUNING_UPSCALE = 2.0**500
_PRUNING_DOWNSCALE = 2.0**-1000
_CLOSED_FORM_MIN_COUNT = 32
_CENSORED_RECURRENCE_MIN_CAP = 96
_MIN_NORMAL_FLOAT = float(np.finfo(float).tiny)


def _logsum_probabilities(values, axis):
    """Unweighted log-sum for real log probabilities, including empty support."""
    top = np.max(values, axis=axis, keepdims=True)
    dominant = values == top
    count = np.count_nonzero(dominant, axis=axis)
    shifted = values - np.where(top == -np.inf, 0.0, top)
    shifted[dominant] = -np.inf
    np.exp(shifted, out=shifted)
    # Keep a tiny tail next to an exactly represented dominant term. All
    # impossible rows have sum zero and top -inf, so stay -inf.
    return (np.log1p(shifted.sum(axis=axis) / count) + np.log(count)) + np.squeeze(
        top, axis=axis
    )


def _log_pruning_contribution(matrix, values):
    # Estimate four float-sized broadcast/logsumexp temporaries. Retain the
    # row loop when even a two-family tile would exceed this workspace.
    batch = max(1, min(64, _LOG_PRUNING_WORKSPACE_BYTES // (32 * matrix.size)))
    if len(values) <= 1 or batch == 1:
        return np.array(
            [_logsum_probabilities(matrix + row[None, :], axis=1) for row in values]
        )
    contribution = np.empty((len(values), matrix.shape[0]))
    for start in range(0, len(values), batch):
        end = min(start + batch, len(values))
        contribution[start:end] = _logsum_probabilities(
            matrix[None, :, :] + values[start:end, None, :], axis=2
        )
    return contribution


def _nonnegative(value: float, name: str) -> float:
    value = float(value)
    if not np.isfinite(value) or value < 0:
        raise ValueError(f"{name} must be finite and nonnegative.")
    return value


def birth_death_parameters(duplication: float, loss: float, time: float):
    """Return extinction probability and surviving-lineage geometric parameter."""
    a, b, _, _ = _birth_death_probabilities(duplication, loss, time)
    return a, b


@lru_cache(maxsize=_EDGE_PROBABILITY_CACHE_ENTRIES)
def _edge_probabilities(duplication, loss, time):
    """Compute both probabilities and their small complements directly."""
    if time == 0 or duplication == loss == 0:
        return 0.0, 0.0, 1.0, 1.0
    if duplication == loss:
        product = duplication * time
        if math.isinf(product):
            complement = (1.0 / duplication) / time
            return 1.0, 1.0, complement, complement
        value = product / (1.0 + product)
        complement = 1.0 / (1.0 + product)
        return value, value, complement, complement
    delta = abs(duplication - loss)
    exponent = delta * time
    change = -np.expm1(-exponent)
    extinction = loss * change
    continuation = duplication * change
    denominator = delta + min(extinction, continuation)
    if delta < _MIN_NORMAL_FLOAT or exponent < _MIN_NORMAL_FLOAT:
        # Divide the formula through by the rate difference before either
        # numerator rounds away. For tiny x, (1-exp(-x))/x rounds to one.
        if exponent < _MIN_NORMAL_FLOAT:
            extinction, continuation = loss * time, duplication * time
        else:
            extinction = (loss / delta) * change
            continuation = (duplication / delta) * change
        denominator = 1.0 + min(extinction, continuation)
        delta = 1.0
    complement = delta / denominator
    attenuated = complement * np.exp(-exponent)
    survival, geometric_success = (
        (complement, attenuated) if duplication > loss else (attenuated, complement)
    )
    return (
        extinction / denominator,
        continuation / denominator,
        survival,
        geometric_success,
    )


def _birth_death_probabilities(duplication, loss, time):
    # Matrix construction and selection pruning request the same exact edge
    # probabilities. Only validated finite scalar inputs enter the cache.
    return _edge_probabilities(
        _nonnegative(duplication, "Duplication rate"),
        _nonnegative(loss, "Loss rate"),
        _nonnegative(time, "Time"),
    )


def birth_death_transition(
    duplication: float, loss: float, time: float, max_count: int
) -> np.ndarray:
    """Exact unbounded branching-process probabilities within 0..max_count.

    One ancestral copy is extinct with probability a, and otherwise has a
    geometric number of descendants. Independent copies are convolved. Paths
    that temporarily exceed the count bound and return are included here.
    """
    return _probability_transition(duplication, loss, time, max_count)


def _probability_transition(duplication, loss, time, max_count, max_tip_count=None):
    if isinstance(max_count, bool) or not isinstance(max_count, int) or max_count < 1:
        raise ValueError("max_count must be a positive integer.")
    if max_tip_count is None:
        max_tip_count = max_count
    a, b, survival, geometric_success = _birth_death_probabilities(
        duplication, loss, time
    )
    return _offspring_transition(
        a, b, survival * geometric_success, max_count, max_tip_count
    )


def _offspring_transition(a, b, coefficient, max_count, max_tip_count):
    if coefficient == 1 and a == b == 0:
        return np.eye(max_count + 1, max_tip_count + 1)
    if max_count >= _GEOMETRIC_RECURRENCE_MIN_COUNT:
        return _geometric_transition(a, b, coefficient, max_count, max_tip_count)
    one = np.empty(max_tip_count + 1)
    one[0] = a
    one[1:] = coefficient * b ** np.arange(max_tip_count)
    result = np.zeros((max_count + 1, max_tip_count + 1))
    result[0, 0] = 1.0
    for count in range(1, max_count + 1):
        result[count] = np.convolve(result[count - 1], one)[: max_tip_count + 1]
    return result


def _geometric_transition(
    extinction, geometric_ratio, coefficient, max_count, max_tip_count
):
    from scipy.signal import lfilter

    # Convolution with the geometric tail obeys g[j] = c*p[j-1] + b*g[j-1].
    # Evaluate it in C for each ancestral count, without subtractive cancellation.
    if max_tip_count == 0:
        first_column = np.full(max_count + 1, extinction)
        first_column[0] = 1.0
        return np.cumprod(first_column)[:, None]
    result = np.zeros((max_count + 1, max_tip_count + 1))
    result[0, 0] = 1.0
    numerator, denominator = (coefficient,), (1.0, -geometric_ratio)
    for count in range(1, max_count + 1):
        previous = result[count - 1]
        result[count] = extinction * previous
        result[count, 1:] += lfilter(numerator, denominator, previous[:-1])
    return result


def _birth_death_log_transition(duplication, loss, time, max_count, max_tip_count=None):
    """The same unbounded kernel, including probabilities below float range."""
    duplication = _nonnegative(duplication, "Duplication rate")
    loss = _nonnegative(loss, "Loss rate")
    time = _nonnegative(time, "Time")
    if max_tip_count is None:
        max_tip_count = max_count
    shape = (max_count + 1, max_tip_count + 1)
    if time == 0 or duplication == loss == 0:
        result = np.full(shape, -np.inf)
        np.fill_diagonal(result, 0.0)
        return result
    log_a, log_b, log_survival, log_success = _birth_death_log_probabilities(
        duplication, loss, time
    )
    if max_count >= _CLOSED_FORM_MIN_COUNT and (duplication == 0 or loss == 0):
        return _one_way_log_transition(
            max_count, max_tip_count, log_a, log_b, log_survival, log_success
        )
    return _log_geometric_transition(
        log_a, log_b, log_survival, log_success, max_count, max_tip_count
    )


def _log_geometric_transition(
    log_a, log_b, log_survival, log_success, max_count, max_tip_count
):
    result = np.full((max_count + 1, max_tip_count + 1), -np.inf)
    result[0, 0] = 0.0
    result[1:, 0] = np.arange(1, max_count + 1) * log_a
    log_one = log_survival + log_success
    positive = np.full(max_count, -np.inf)
    block_size = _LOG_BRANCH_BLOCK_SIZE
    blocked = max_count >= 8 * block_size and -log_a * (block_size - 1) <= 1024
    if blocked:
        terms = np.full(
            ((max_count + block_size - 1) // block_size, block_size), -np.inf
        )
        offsets = log_a * np.arange(block_size)
        carry_distances = log_a + offsets
    for descendants in range(1, max_tip_count + 1):
        # For n ancestors and k descendants, the last ancestor produces
        # exactly one copy with probability d, or a positive geometric tail
        # with continuation b. Its positive contribution obeys
        # d*P[n-1,k-1] + b*positive[n,k-1]. Its extinction adds a*P[n-1,k].
        positive = np.logaddexp(
            log_one + result[:-1, descendants - 1], log_b + positive
        )
        if blocked:
            # Remove the geometric weight only within short blocks, keeping
            # the shift bounded. Combine completed blocks without subtraction.
            terms.ravel()[:max_count] = positive
            column_blocks = np.logaddexp.accumulate(terms - offsets, axis=1) + offsets
            carry = column_blocks[:-1, -1].copy()
            _weighted_log_prefix(carry, log_a * block_size)
            column_blocks[1:] = np.logaddexp(
                column_blocks[1:], carry[:, None] + carry_distances
            )
            column = column_blocks.ravel()[:max_count]
        else:
            column = positive.copy()
            _weighted_log_prefix(column, log_a)
        result[1:, descendants] = column
    return result


def _censored_transition(duplication, loss, time, bound, cap, detection, *, log):
    """Observed tip kernel. Column C integrates all detected counts >= C.

    Binomial thinning of a zero-inflated geometric law is again in that
    family. For n ancestors, first crossing C at ancestor n requires j<C
    previous observations and at least C-j from the last ancestor. Summing
    these disjoint crossings avoids both truncation and 1-CDF cancellation.
    """
    if log:
        a, b, survival, success = _birth_death_log_probabilities(
            duplication, loss, time
        )
        if detection < 1:
            p, missed = np.log(detection), np.log1p(-detection)
            denom = np.logaddexp(p, missed + success)
            a = np.logaddexp(a, survival + missed + success - denom)
            survival += p - denom
            b += p - denom
            success -= denom
        result = _log_geometric_transition(a, b, survival, success, bound, cap)
        weights = np.full(cap, survival)
        weights[:-1] += b * np.arange(cap - 1, 0, -1)
        crossings = logsumexp(result[:-1, :cap] + weights, axis=1)
        result[1:, cap] = np.logaddexp.accumulate(crossings)
    else:
        a, b, survival, success = _birth_death_probabilities(duplication, loss, time)
        if detection < 1:
            denom = detection + (1 - detection) * success
            a += survival * (1 - detection) * success / denom
            survival *= detection / denom
            b *= detection / denom
            success /= denom
        weights = survival * b ** np.arange(cap - 1, -1, -1)
        if cap >= _CENSORED_RECURRENCE_MIN_CAP:
            return _censored_recurrence(a, b, survival * success, bound, cap, weights)
        result = _offspring_transition(a, b, survival * success, bound, cap)
        result[1:, cap] = np.cumsum(result[:-1, :cap] @ weights)
    return result


def _censored_recurrence(extinction, continuation, coefficient, bound, cap, weights):
    from scipy.signal import lfilter

    # Loop over detected counts, evaluating all ancestral counts at once.
    # The geometric contribution advances in the detected-count dimension.
    # Extinction of the last ancestor is a second geometric recurrence along
    # the ancestral-count dimension, evaluated by the filter.
    by_count = np.zeros((cap + 1, bound + 1))
    if extinction == continuation == 0.0 and coefficient == 1.0:
        np.fill_diagonal(by_count[:cap], 1.0)
        by_count[cap, cap:] = 1.0
        return by_count.T.copy()
    by_count[0, 0] = 1.0
    by_count[0, 1:] = extinction
    np.cumprod(by_count[0], out=by_count[0])
    positive = np.zeros(bound)
    numerator, denominator = (1.0,), (1.0, -extinction)
    for observed in range(1, cap):
        positive *= continuation
        positive += coefficient * by_count[observed - 1, :-1]
        by_count[observed, 1:] = lfilter(numerator, denominator, positive)
    by_count[cap, 1:] = np.cumsum(weights @ by_count[:cap, :-1])
    return by_count.T.copy()


def _weighted_log_prefix(terms, log_weight):
    # Double the accumulated span at each step without exponentiating.
    shift = 1
    while shift < len(terms):
        terms[shift:] = np.logaddexp(terms[shift:], shift * log_weight + terms[:-shift])
        shift *= 2


def _one_way_log_transition(
    max_count, max_tip_count, log_a, log_b, log_survival, log_success
):
    result = np.full((max_count + 1, max_tip_count + 1), -np.inf)
    result[0, 0] = 0.0
    states = np.arange(max_count + 1)
    log_factorial = gammaln(states + 1.0)
    batch = max(1, _LOG_PRUNING_WORKSPACE_BYTES // (64 * len(states)))
    row_limit = len(states) if log_b == -np.inf else max_tip_count + 1
    for start in range(1, row_limit, batch):
        stop = min(start + batch, row_limit)
        ancestral = states[start:stop, None]
        if log_b == -np.inf:
            width = min(stop, max_tip_count + 1)
            _fill_pure_loss(
                result[start:stop, :width],
                ancestral,
                states[:width],
                log_factorial,
                log_a,
                log_survival,
            )
        else:
            _fill_pure_birth(
                result[start:stop, start:],
                ancestral,
                states[start : max_tip_count + 1],
                log_factorial,
                log_b,
                log_success,
            )
    return result


def _fill_pure_loss(rows, ancestral, descendants, log_factorial, log_a, log_survival):
    # Linear pure loss is binomial thinning of ancestral copies.
    extra = np.maximum(ancestral - descendants, 0)
    log_choose = log_factorial[ancestral] - (
        log_factorial[descendants] + log_factorial[extra]
    )
    with np.errstate(invalid="ignore"):
        losses = np.where(extra, extra * log_a, 0.0)
        surviving = np.where(descendants, descendants * log_survival, 0.0)
    rows[:] = np.where(
        ancestral >= descendants, log_choose + losses + surviving, -np.inf
    )


def _fill_pure_birth(rows, ancestral, descendants, log_factorial, log_b, log_success):
    # Linear pure birth sums one positive geometric count per ancestral copy.
    extra = np.maximum(descendants - ancestral, 0)
    log_choose = log_factorial[descendants - 1] - (
        log_factorial[ancestral - 1] + log_factorial[extra]
    )
    rows[:] = np.where(
        descendants >= ancestral,
        log_choose + ancestral * log_success + extra * log_b,
        -np.inf,
    )


def _birth_death_log_probabilities(duplication, loss, time):
    if time == 0 or duplication == loss == 0:
        return -np.inf, -np.inf, 0.0, 0.0
    if duplication == loss:
        log_product = np.log(duplication) + np.log(time)
        log_denominator = np.logaddexp(0.0, log_product)
        log_probability = -np.logaddexp(0.0, -log_product)
        return log_probability, log_probability, -log_denominator, -log_denominator
    delta = abs(duplication - loss)
    log_delta = np.log(delta)
    product = delta * time
    with np.errstate(divide="ignore"):
        # Work with the denominator divided by delta. Subtracting two
        # nearly equal logarithms would round small hazards to zero.
        log_factor = (
            np.log(time)
            if product < _MIN_NORMAL_FLOAT
            else np.log(-np.expm1(-product)) - log_delta
        )
        log_ratio = np.log(min(duplication, loss)) + log_factor
    complement = -np.logaddexp(0.0, log_ratio)
    attenuated = complement - product
    log_small = -np.logaddexp(0.0, -log_ratio)
    if attenuated < -math.log(2.0):
        log_large = math.log1p(-math.exp(attenuated))
    else:
        log_large = np.log(max(duplication, loss)) + log_factor + complement
    if duplication > loss:
        return log_small, log_large, complement, attenuated
    return log_large, log_small, attenuated, complement


def _log_matrix_product(left, right):
    batch = max(1, min(64, _LOG_PRUNING_WORKSPACE_BYTES // (32 * right.size)))
    if batch == 1:
        return np.array([logsumexp(row[:, None] + right, axis=0) for row in left])
    result = np.empty((len(left), right.shape[1]), dtype=float)
    for first in range(0, len(left), batch):
        last = min(first + batch, len(left))
        # Keep the original reduction order within each matrix row.
        result[first:last] = logsumexp(left[first:last, :, None] + right[None], axis=1)
    return result


def _log_pulse_factors(before, after, event, *, observed_after=False):
    size = len(before)
    if event.retention in (0.0, 1.0):
        # The intermediate count is deterministic. Only include states whose
        # pulse output is within the bound, including for split zero retention.
        multiplier = 1 if event.retention == 0 else event.multiplicity
        limit = 1 + (size - 1) // multiplier
        if event.fraction == 0:
            result = np.full_like(after, -np.inf)
            result[:limit] = after[::multiplier]
            return (result,)
        if event.fraction == 1 and not observed_after:
            result = np.full_like(before, -np.inf)
            result[:, ::multiplier] = before[:, :limit]
            return (result,)
        return before[:, :limit], after[::multiplier]

    kernel = (
        _cached_log_multiplication_transition
        if size * size * 8 <= _TRANSITION_CACHE_BYTES // 8
        else _log_multiplication_transition
    )
    pulse = kernel(event.retention, event.multiplicity, size)
    if event.fraction == 0:
        return pulse, after
    if event.fraction == 1 and not observed_after:
        return before, pulse
    return before, pulse, after


@lru_cache(maxsize=8)
def _cached_log_multiplication_transition(retention, multiplicity, size):
    return _log_multiplication_transition(retention, multiplicity, size)


def _log_multiplication_transition(retention, multiplicity, size):
    states = np.arange(size)
    trials = np.array([count * (multiplicity - 1) for count in range(size)])
    pulse = np.empty((size, size), dtype=float)
    batch = max(1, _PULSE_BATCH_ENTRIES // size)
    for first in range(0, size, batch):
        last = min(first + batch, size)
        extra = states[None, :] - states[first:last, None]
        pulse[first:last] = binom.logpmf(extra, trials[first:last, None], retention)
    return pulse


def _validate_multiplication(retention, multiplicity):
    retention = float(retention)
    if not np.isfinite(retention) or not 0 <= retention <= 1:
        raise ValueError("Retention must be finite and in [0, 1].")
    if isinstance(multiplicity, bool) or not isinstance(multiplicity, int):
        raise ValueError("Multiplicity must be an integer >= 2.")
    if multiplicity < 2:
        raise ValueError("Multiplicity must be an integer >= 2.")
    return retention


def multiplication_transition(
    retention: float, multiplicity: int, max_count: int
) -> np.ndarray:
    """Keep original copies; retain each of (multiplicity-1)*n extra copies."""
    retention = _validate_multiplication(retention, multiplicity)
    if isinstance(max_count, bool) or not isinstance(max_count, int) or max_count < 1:
        raise ValueError("max_count must be a positive integer.")
    states = np.arange(max_count + 1)
    trials = np.array([count * (multiplicity - 1) for count in range(len(states))])
    result = np.empty((len(states), len(states)))
    batch = max(1, _PULSE_BATCH_ENTRIES // len(states))
    for first in range(0, len(states), batch):
        last = min(first + batch, len(states))
        extra = states[None, :] - states[first:last, None]
        result[first:last] = binom.pmf(extra, trials[first:last, None], retention)
    return result


def root_probabilities(mean: float, max_count: int) -> np.ndarray:
    """Positive geometric root prior with its omitted tail left unnormalized."""
    mean = float(mean)
    if not np.isfinite(mean) or mean < 1:
        raise ValueError("Root mean must be finite and >= 1.")
    result = np.zeros(max_count + 1)
    result[1:] = (1.0 / mean) * (1.0 - 1.0 / mean) ** np.arange(max_count)
    return result


def _root_support(prior):
    """Omit exact zeros in wide probability pruning, never in log pruning."""
    if len(prior) < _WIDE_PRUNING_MIN_STATES:
        return slice(None)
    support = np.flatnonzero(prior)
    return slice(support[0], support[-1] + 1)


def _union_survival(probabilities):
    result = np.zeros(probabilities.shape[0])
    for probability in probabilities.T:
        result += (1.0 - result) * probability
    return result


def _log_complement(log_probability):
    with np.errstate(divide="ignore"):
        return np.where(
            log_probability < -np.log(2),
            np.log1p(-np.exp(log_probability)),
            np.log(-np.expm1(log_probability)),
        )


def _log_union_survival(logs):
    seen = np.full(logs.shape[0], -np.inf)
    absent = np.zeros(logs.shape[0])
    for log_probability in logs.T:
        seen = np.logaddexp(seen, absent + log_probability)
        absent += _log_complement(log_probability)
    return np.minimum(seen, 0.0)


def _root_clade_coverage(logs, log_absent, log_continue, log_normalizer):
    # Each ancestral copy observes an independent subset of root clades.
    # Geometric continuation gives a triangular coverage recurrence.
    covered = {0: np.zeros(len(logs))}
    for missing in range(1, 1 << logs.shape[1]):
        columns = [i for i in range(logs.shape[1]) if missing & (1 << i)]
        terms = [logs[:, columns].sum(axis=1)]
        observed = (missing - 1) & missing
        while observed:
            present = [i for i in columns if observed & (1 << i)]
            absent = [i for i in columns if not observed & (1 << i)]
            terms.append(
                log_continue
                + logs[:, present].sum(axis=1)
                + log_absent[:, absent].sum(axis=1)
                + covered[missing ^ observed]
            )
            observed = (observed - 1) & missing
        covered[missing] = logsumexp(terms, axis=0) - log_normalizer(columns)
    return covered[(1 << logs.shape[1]) - 1]


def _root_clade_log_survival(probabilities, mean):
    """Exact geometric-root selection, without alternating subtraction."""
    p = 1.0 / mean
    continuation = 1.0 - p
    with np.errstate(divide="ignore"):
        logs = np.log(probabilities)
        if mean == 1:
            return logs.sum(axis=1)
        if probabilities.shape[1] == 1:
            survival = probabilities[:, 0]
            return logs[:, 0] - np.log(p + continuation * survival)
        if probabilities.shape[1] == 2:
            a, b = probabilities.T
            union = _union_survival(probabilities)
            factor = p * (p + 2 * continuation) + continuation**2 * union
            return (
                logs.sum(axis=1)
                + np.log(factor)
                - np.log(p + continuation * a)
                - np.log(p + continuation * b)
                - np.log(p + continuation * union)
            )

        # Remove the empty-subset self-loop using the chance of stopping or
        # observing at least one of the clades still needed.
        def log_normalizer(columns):
            union = _union_survival(probabilities[:, columns])
            return np.log(p + continuation * union)

        return _root_clade_coverage(
            logs, np.log1p(-probabilities), np.log(continuation), log_normalizer
        )


def _log_pulse_survival(log_survival, event):
    # For one ancestral copy, observe the original lineage or at least one
    # retained extra. Work with the log hazard of observing any extra copy.
    extra = np.log(event.retention) + log_survival
    cutoff = np.log(np.finfo(float).eps)
    with np.errstate(divide="ignore", over="ignore"):
        log_hazard = np.log(event.multiplicity - 1) + np.where(
            extra < cutoff, extra, np.log(-_log_complement(extra))
        )
        log_extra_survival = np.where(
            log_hazard < cutoff, log_hazard, _log_complement(-np.exp(log_hazard))
        )
    return np.minimum(
        np.logaddexp(log_survival, _log_complement(log_survival) + log_extra_survival),
        0.0,
    )


def _selection_log_from_survival(logs, mean, ascertainment):
    if ascertainment == "observed":
        logs = _log_union_survival(logs)[:, None]
    if mean == 1:
        return logs.sum(axis=1)
    log_stop = -np.log(mean)
    log_continue = np.log1p(-1 / mean)

    def log_normalizer(columns):
        union = _log_union_survival(logs[:, columns])
        return np.logaddexp(log_stop, log_continue + union)

    if logs.shape[1] == 1:
        return logs[:, 0] - log_normalizer([0])
    return _root_clade_coverage(
        logs, _log_complement(logs), log_continue, log_normalizer
    )


def rate_categories(shape: float | None, categories: int = 4) -> np.ndarray:
    """Equal-weight gamma quantile categories, normalized to mean one.

    This is a discrete approximation, not analytic gamma integration. None
    selects homogeneous families; shape and category count are recorded by CLI.
    """
    if shape is None:
        return np.ones(1)
    if not np.isfinite(shape) or shape <= 0:
        raise ValueError("Gamma shape must be finite and positive.")
    if (
        isinstance(categories, bool)
        or not isinstance(categories, int)
        or categories < 2
    ):
        raise ValueError("Gamma approximation needs at least two categories.")
    rates = gamma.ppf(
        (np.arange(categories) + 0.5) / categories, shape, scale=1 / shape
    )
    if not np.all(np.isfinite(rates)) or np.any(rates <= 0):
        raise ValueError("Gamma categories are numerically unrepresentable.")
    return rates / rates.mean()


@dataclass(frozen=True)
class CountTree:
    """Preorder tree arrays; root index zero; tip columns have explicit order."""

    parents: tuple[int, ...]
    lengths: tuple[float, ...]
    tip_nodes: tuple[int, ...]
    tip_names: tuple[str, ...]
    branch_ids: tuple[int, ...]
    clade_ids: tuple[str, ...]

    def __post_init__(self):
        n = len(self.parents)
        if n < 3 or self.parents[0] != -1:
            raise ValueError("Count tree needs a root and at least two tips.")
        if any(
            len(items) != n for items in (self.lengths, self.branch_ids, self.clade_ids)
        ):
            raise ValueError("Count tree node arrays must have equal lengths.")
        if any(
            not 0 <= parent < node for node, parent in enumerate(self.parents[1:], 1)
        ):
            raise ValueError("Count tree parents must precede their children.")
        if (
            any(not np.isfinite(t) or t < 0 for t in self.lengths)
            or self.lengths[0] != 0
        ):
            raise ValueError(
                "Count tree needs finite nonnegative lengths and root length zero."
            )
        children = {parent for parent in self.parents[1:]}
        tips = tuple(node for node in range(n) if node not in children)
        if (
            len(self.tip_nodes) != len(tips)
            or len(self.tip_names) != len(tips)
            or set(self.tip_nodes) != set(tips)
        ):
            raise ValueError("Tip columns must exactly and uniquely cover tree leaves.")
        if len(set(self.tip_nodes)) != len(tips) or len(set(self.tip_names)) != len(
            tips
        ):
            raise ValueError("Count tree tips must be unique.")
        if any(not name for name in self.tip_names):
            raise ValueError("Count tree tip names must be nonempty.")
        if len(set(self.branch_ids)) != n or len(set(self.clade_ids)) != n:
            raise ValueError("Count tree node identifiers must be unique.")

    @property
    def children(self):
        result: list[list[int]] = [[] for _ in self.parents]
        for node, parent in enumerate(self.parents[1:], 1):
            result[parent].append(node)
        return result


@dataclass(frozen=True)
class MultiplicationEvent:
    node: int
    retention: float
    fraction: float = 0.5
    multiplicity: int = 2

    def __post_init__(self):
        if (
            isinstance(self.node, bool)
            or not isinstance(self.node, int)
            or self.node < 1
        ):
            raise ValueError("Event node must be a positive integer branch index.")
        if not np.isfinite(self.fraction) or not 0 <= self.fraction <= 1:
            raise ValueError("Event fraction must be in [0, 1], measured from parent.")
        _validate_multiplication(self.retention, self.multiplicity)


@lru_cache(maxsize=8)
def _fixed_pulse_transition(retention, multiplicity, max_count):
    return multiplication_transition(retention, multiplicity, max_count)


def _validate_fixed_events(tree, events):
    if any(not isinstance(event, MultiplicationEvent) for event in events):
        raise ValueError("Fixed genome events must be MultiplicationEvent objects.")
    by_node = {event.node: event for event in events}
    if len(by_node) != len(events) or any(
        not 1 <= event.node < len(tree.parents)
        or tree.lengths[event.node] <= 0
        or event.retention <= 0
        for event in events
    ):
        raise ValueError(
            "Fixed genome events need distinct positive-length branches and positive retention."
        )
    return by_node


def _validated_observations(counts, num_tips, copy_number_cap):
    counts = np.asarray(counts, dtype=float)
    if counts.ndim != 2 or counts.shape[1] != num_tips:
        raise ValueError("Counts need one column per ordered species-tree tip.")
    missing = np.isnan(counts)
    observed = counts[~missing]
    if (
        np.any(~np.isfinite(observed))
        or np.any(observed < 0)
        or np.any(observed != np.floor(observed))
    ):
        raise ValueError("Observed counts must be finite nonnegative integers.")
    del observed
    if (
        isinstance(copy_number_cap, bool)
        or not isinstance(copy_number_cap, int)
        or copy_number_cap < 0
    ):
        raise ValueError("Copy-number cap must be a nonnegative integer.")
    if copy_number_cap:
        counts = np.minimum(counts, copy_number_cap)
    if counts.shape[0] == 0 or np.any(np.nansum(counts, axis=1) == 0):
        raise ValueError("Every analyzed family needs at least one observed copy.")
    return counts, missing


class CountLikelihood:
    """Pruning likelihood conditional on >=1 observed copy per family.

    Missing tips contribute one, not zero copies. Binomial observation models
    use known detection probabilities. Families originate at the species root;
    later family origins and horizontal transfer are outside this model.
    """

    def __init__(
        self,
        tree: CountTree,
        counts: np.ndarray,
        *,
        detection: np.ndarray | None = None,
        rate_scales: np.ndarray | None = None,
        branch_groups: tuple[int, ...] | None = None,
        ascertainment: str = "observed",
        fixed_events: tuple[MultiplicationEvent, ...] = (),
        copy_number_cap: int = 0,
        copy_number_cap_mode: str = "clip",
    ):
        self.tree = tree
        self.fixed_events = tuple(fixed_events)
        self._fixed_by_node = _validate_fixed_events(tree, self.fixed_events)
        self.counts, missing = _validated_observations(
            counts, len(tree.tip_names), copy_number_cap
        )
        self.copy_number_cap = copy_number_cap
        if copy_number_cap_mode not in ("clip", "censored"):
            raise ValueError("Copy-number cap mode must be clip or censored.")
        if copy_number_cap_mode == "censored" and not copy_number_cap:
            raise ValueError("Right censoring requires a positive --copy-number-cap.")
        self.copy_number_cap_mode = copy_number_cap_mode
        # Only affected tips need a tail column. Their detection process is
        # integrated on the terminal edge, so pruning uses direct indices.
        self._censored_tips = {
            node: column
            for column, node in enumerate(tree.tip_nodes)
            if copy_number_cap_mode == "censored"
            and np.any(self.counts[:, column] == copy_number_cap)
        }
        self.detection = (
            np.ones(len(tree.tip_names))
            if detection is None
            else np.asarray(detection, dtype=float)
        )
        if (
            self.detection.shape != (len(tree.tip_names),)
            or np.any(~np.isfinite(self.detection))
            or np.any(self.detection <= 0)
            or np.any(self.detection > 1)
        ):
            raise ValueError("Detection probabilities must be in (0, 1], one per tip.")
        self.rate_scales = (
            np.ones(1) if rate_scales is None else np.asarray(rate_scales, dtype=float)
        )
        if (
            self.rate_scales.ndim != 1
            or self.rate_scales.size == 0
            or np.any(~np.isfinite(self.rate_scales))
            or np.any(self.rate_scales <= 0)
        ):
            raise ValueError("Family rate scales must be a nonempty positive vector.")
        self.branch_groups = branch_groups or tuple(0 for _ in tree.parents)
        if len(self.branch_groups) != len(tree.parents) or any(
            not isinstance(group, int) or group < 0 for group in self.branch_groups
        ):
            raise ValueError(
                "Branch rate groups must be nonnegative integer node assignments."
            )
        active_groups = set(self.branch_groups[1:])
        if active_groups != set(range(max(active_groups) + 1)):
            raise ValueError(
                "Non-root branch rate groups must be contiguous from zero."
            )
        self.num_groups = len(active_groups)
        self.children = tree.children
        if ascertainment not in {"observed", "root-clades"}:
            raise ValueError("Ascertainment must be observed or root-clades.")
        self.ascertainment = ascertainment
        root_child = [0] * len(tree.parents)
        for node, parent in enumerate(tree.parents[1:], 1):
            root_child[node] = node if parent == 0 else root_child[parent]
        columns_by_clade: dict[int, list[int]] = {
            child: [] for child in self.children[0]
        }
        for column, node in enumerate(tree.tip_nodes):
            columns_by_clade[root_child[node]].append(column)
        self.root_clade_columns = list(columns_by_clade.values())
        if ascertainment == "root-clades" and any(
            np.any(np.nansum(self.counts[:, columns], axis=1) == 0)
            for columns in self.root_clade_columns
        ):
            raise ValueError(
                "Root-clade ascertainment requires observed copies in every root-child clade, for every family."
            )
        # Packing the first tip into the most significant bit preserves the
        # lexicographic order of missingness patterns and their inverse indices.
        packed = np.packbits(missing, axis=1)
        patterns, self.pattern_index = np.unique(packed, axis=0, return_inverse=True)
        self.patterns = np.unpackbits(patterns, axis=1, count=missing.shape[1]).view(
            bool
        )
        self.subtree_missing = {
            node: missing[:, column].copy()
            for column, node in enumerate(tree.tip_nodes)
        }
        for node in range(len(tree.parents) - 1, -1, -1):
            if node not in self.subtree_missing:
                self.subtree_missing[node] = np.all(
                    [self.subtree_missing[child] for child in self.children[node]],
                    axis=0,
                )
        self._subtree_has_missing = tuple(
            bool(self.subtree_missing[node].any()) for node in range(len(tree.parents))
        )
        self._transition_cache: OrderedDict[
            tuple[bool, float, float, float, int, int | None, float | None], np.ndarray
        ] = OrderedDict()
        self._transition_cache_bytes = 0
        self._profile_counts = None
        self._profile_layout: (
            tuple[list[np.ndarray | None], list[np.ndarray | None], np.ndarray | None]
            | None
        ) = None
        self._emission_cache: (
            tuple[tuple[int, bytes, bytes], dict[int, np.ndarray]] | None
        ) = None

    def _independent_transition_cache(self):
        """Give a concurrent likelihood its own mutable transition cache."""
        worker = copy(self)
        worker._transition_cache = OrderedDict()
        worker._transition_cache_bytes = 0
        return worker

    def _subset_rows(self, rows):
        """Create a private view of family data for one bounded evaluation."""
        # A shared OrderedDict with a copied byte counter makes eviction
        # depend on other blocks and permits concurrent mutation by workers.
        subset = self._independent_transition_cache()
        subset.counts = self.counts[rows]
        ids, index = np.unique(self.pattern_index[rows], return_inverse=True)
        subset.patterns = self.patterns[ids]
        subset.pattern_index = index.ravel()
        subset.subtree_missing = {
            node: missing[rows] for node, missing in self.subtree_missing.items()
        }
        subset._profile_counts = None
        subset._profile_layout = None
        subset._emission_cache = None
        return subset

    def _tip_detection(self, node):
        column = self._censored_tips.get(node)
        return None if column is None else self.detection[column]

    def _cached_transition(
        self,
        duplication,
        loss,
        time,
        max_count,
        *,
        log=False,
        max_tip_count=None,
        censor_detection=None,
    ):
        # Optimizer perturbations leave many branch groups unchanged. Cache
        # exact keys only, with bounds on both matrix payload and entry count.
        if censor_detection is not None:
            max_tip_count = self.copy_number_cap
        key = (
            log,
            float(duplication),
            float(loss),
            time,
            max_count,
            max_tip_count,
            censor_detection,
        )
        cached = self._transition_cache.get(key)
        if cached is not None:
            self._transition_cache.move_to_end(key)
            return cached
        if censor_detection is not None:
            matrix = _censored_transition(
                duplication,
                loss,
                time,
                max_count,
                self.copy_number_cap,
                censor_detection,
                log=log,
            )
        elif log:
            matrix = _birth_death_log_transition(
                duplication, loss, time, max_count, max_tip_count
            )
        else:
            matrix = _probability_transition(
                duplication, loss, time, max_count, max_tip_count
            )
        if matrix.nbytes <= _TRANSITION_CACHE_BYTES and _TRANSITION_CACHE_ENTRIES > 0:
            while (
                self._transition_cache_bytes + matrix.nbytes > _TRANSITION_CACHE_BYTES
                or len(self._transition_cache) >= _TRANSITION_CACHE_ENTRIES
            ):
                _, discarded = self._transition_cache.popitem(last=False)
                self._transition_cache_bytes -= discarded.nbytes
            self._transition_cache[key] = matrix
            self._transition_cache_bytes += matrix.nbytes
        return matrix

    def transitions(
        self,
        rates,
        scale,
        max_count,
        event=None,
        *,
        _split_zero_event=False,
        _kernel=None,
        _pulse=None,
        _tip_bounds=None,
        _reuse_matrices=None,
        _changed_branch=None,
    ):
        rates = np.asarray(rates, dtype=float)
        if (
            rates.shape != (self.num_groups, 2)
            or np.any(~np.isfinite(rates))
            or np.any(rates < 0)
        ):
            raise ValueError(
                "Each branch group needs finite nonnegative duplication/loss rates."
            )
        if event is not None and (not 1 <= event.node < len(self.tree.parents)):
            raise ValueError("Multiplication event must identify a non-root branch.")
        if event is not None and event.node in self._fixed_by_node:
            raise ValueError("A candidate event cannot overlap a fixed genome event.")
        kernel = _probability_transition if _kernel is None else _kernel
        matrices = {}
        cache = {}
        tip_bounds = _tip_bounds or {}
        nodes = (
            range(1, len(self.tree.lengths))
            if _reuse_matrices is None
            else (_changed_branch,)
        )
        for node in nodes:
            time = self.tree.lengths[node]
            duplication, loss = rates[self.branch_groups[node]] * scale
            tip_bound = tip_bounds.get(node)
            detection = self._tip_detection(node)
            pulse_event = (
                event
                if event is not None and event.node == node
                else self._fixed_by_node.get(node)
            )
            if (
                pulse_event is not None
                and pulse_event.retention == 0
                and not _split_zero_event
            ):
                pulse_event = None
            # Detection and censoring apply only after the final edge segment.
            duration = (
                time if pulse_event is None else time * (1 - pulse_event.fraction)
            )
            key = (float(duplication), float(loss), duration, tip_bound, detection)
            if key not in cache:
                cache[key] = (
                    kernel(
                        duplication, loss, duration, max_count, max_tip_count=tip_bound
                    )
                    if detection is None
                    else self._cached_transition(
                        duplication,
                        loss,
                        duration,
                        max_count,
                        censor_detection=detection,
                    )
                )
            after = cache[key]
            if pulse_event is None:
                matrices[node] = after
            else:
                before = kernel(
                    duplication, loss, time * pulse_event.fraction, max_count
                )
                pulse = (
                    _pulse
                    if pulse_event is event
                    else self._fixed_pulse(pulse_event, max_count)
                )
                if pulse is None:
                    pulse = multiplication_transition(
                        pulse_event.retention, pulse_event.multiplicity, max_count
                    )
                matrices[node] = before @ pulse @ after
        return (
            matrices if _reuse_matrices is None else ChainMap(matrices, _reuse_matrices)
        )

    def _fixed_pulse(self, event, max_count):
        kernel = (
            _fixed_pulse_transition
            if (max_count + 1) ** 2 * 8 <= _TRANSITION_CACHE_BYTES // 8
            else multiplication_transition
        )
        return kernel(event.retention, event.multiplicity, max_count)

    def _observation_profiles(self):
        """Identify identical observations below each node, in input row order."""
        if self._profile_counts is not None and np.array_equal(
            self.counts, self._profile_counts, equal_nan=True
        ):
            return self._profile_layout
        size = len(self.tree.parents)
        tips = {node: column for column, node in enumerate(self.tree.tip_nodes)}
        indices: list[np.ndarray | None] = [None] * size
        representatives: list[np.ndarray | None] = [None] * size
        child_profiles: list[np.ndarray | None] = [None] * size
        for node in range(size - 1, -1, -1):
            children = self.children[node]
            if children:
                keys = np.column_stack([indices[child] for child in children])
                _, first, inverse = np.unique(
                    keys, axis=0, return_index=True, return_inverse=True
                )
                for column, child in enumerate(children):
                    child_profiles[child] = keys[first, column]
                    indices[child] = None
            else:
                _, first, inverse = np.unique(
                    self.counts[:, tips[node]], return_index=True, return_inverse=True
                )
            representatives[node] = first
            indices[node] = inverse.ravel()
        self._profile_counts = self.counts.copy()
        self._profile_layout = representatives, child_profiles, indices[0]
        return self._profile_layout

    def _prune(
        self, emissions, matrices, prior, *, reuse=None, save=False, changed=None
    ):
        representatives, child_profiles, root_profiles = self._observation_profiles()
        size = len(self.tree.parents)
        likelihoods = [None] * size
        scales = [None] * size
        edge_parts = {} if reuse is None else reuse[2]
        nodes: range | list[int] = range(size - 1, -1, -1)
        dirty = set()
        if reuse is not None:
            likelihoods, scales = reuse[0].copy(), reuse[1].copy()
            child = changed
            path = []
            while child > 0:
                dirty.add(child)
                child = self.tree.parents[child]
                path.append(child)
            nodes = path
        root_states = _root_support(prior)
        root_prior = prior[root_states]
        with np.errstate(divide="ignore"):
            for node in nodes:
                members = representatives[node]
                if node in emissions:
                    likelihoods[node] = emissions[node][members]
                    continue
                value = None
                scale = np.zeros(len(members))
                for child in self.children[node]:
                    profiles = child_profiles[child]
                    child_values = likelihoods[child]
                    if reuse is not None and child not in dirty:
                        contribution = edge_parts[child].copy()
                    else:
                        matrix = matrices[child]
                        if node == 0:
                            matrix = matrix[root_states]
                        if child_values.ndim == 1:
                            contribution = matrix.T[child_values[profiles]]
                        else:
                            # Contract each distinct child profile once, then map
                            # its contribution to all matching parent profiles.
                            if len(prior) >= _WIDE_PRUNING_MIN_STATES:
                                # Wide count spaces contain long probability tails.
                                # Shift both inputs by powers of two to avoid most
                                # subnormal products inside BLAS. Both operands are
                                # bounded by one, and their dot product is at most
                                # the number of states before rescaling.
                                contracted = (child_values * _PRUNING_UPSCALE) @ (
                                    matrix.T * _PRUNING_UPSCALE
                                )
                                contracted *= _PRUNING_DOWNSCALE
                            else:
                                contracted = child_values @ matrix.T
                            contribution = contracted[profiles]
                        if save:
                            # Only the first factor becomes the mutable parent
                            # product. Other complete messages stay read-only.
                            edge_parts[child] = (
                                contribution.copy()
                                if value is None or self._subtree_has_missing[child]
                                else contribution
                            )
                    # An entirely missing subtree integrates to one over the
                    # unbounded process, including states past the bound.
                    missing = None
                    if self._subtree_has_missing[child]:
                        missing = self.subtree_missing[child][members]
                        contribution[missing] = 1.0
                    # The contribution is private to this parent. Use it as
                    # the first product without allocating an array of ones.
                    if value is None:
                        value = contribution
                    else:
                        value *= contribution
                    if (child_scale := scales[child]) is not None:
                        inherited_scale = child_scale[profiles]
                        if missing is not None:
                            inherited_scale[missing] = 0.0
                        scale += inherited_scale
                    if not save and reuse is None:
                        likelihoods[child] = scales[child] = None
                    normalizer = value.max(axis=1)
                    positive = normalizer > 0
                    np.divide(
                        value, normalizer[:, None], where=positive[:, None], out=value
                    )
                    scale += np.log(normalizer)
                assert value is not None
                likelihoods[node], scales[node] = value, scale
            logs = (np.log(likelihoods[0] @ root_prior) + scales[0])[root_profiles]
            return (logs, (likelihoods, scales, edge_parts)) if save else logs

    def _log_transitions(
        self,
        rates,
        scale,
        max_count,
        event,
        *,
        _split_zero_event=False,
        factored=False,
        rows=None,
        only_branch=None,
    ):
        matrices, cache = {}, {}
        tip_bounds = {}
        if rows is not None:
            # A perfectly observed tip only reads columns for its exact counts.
            # Keep the full ancestral state space, including at each WGD factor.
            tip_counts = np.nan_to_num(self.counts[rows], nan=0.0).max(axis=0)
            tip_bounds = {
                node: int(count)
                for node, count, detection in zip(
                    self.tree.tip_nodes, tip_counts, self.detection, strict=True
                )
                if detection == 1 and count < max_count
            }
        rates = np.asarray(rates)
        nodes = (
            range(1, len(self.tree.lengths)) if only_branch is None else (only_branch,)
        )
        for node in nodes:
            time = self.tree.lengths[node]
            duplication, loss = rates[self.branch_groups[node]] * scale
            pulse_event = (
                event
                if event is not None and event.node == node
                else self._fixed_by_node.get(node)
            )
            if pulse_event is None or (
                pulse_event.retention == 0 and not _split_zero_event
            ):
                tip_bound = tip_bounds.get(node)
                key = (
                    float(duplication),
                    float(loss),
                    time,
                    tip_bound,
                    self._tip_detection(node),
                )
                if key not in cache:
                    cache[key] = self._cached_transition(
                        duplication,
                        loss,
                        time,
                        max_count,
                        log=True,
                        max_tip_count=tip_bound,
                        censor_detection=self._tip_detection(node),
                    )
                matrices[node] = cache[key]
                continue
            before = self._cached_transition(
                duplication, loss, time * pulse_event.fraction, max_count, log=True
            )
            after = self._cached_transition(
                duplication,
                loss,
                time * (1 - pulse_event.fraction),
                max_count,
                log=True,
                censor_detection=self._tip_detection(node),
            )
            factors = _log_pulse_factors(
                before, after, pulse_event, observed_after=node in self._censored_tips
            )
            if factored:
                matrices[node] = factors
                continue
            matrix = factors[0]
            for factor in factors[1:]:
                matrix = _log_matrix_product(matrix, factor)
            matrices[node] = matrix
        return matrices

    def _prune_log(
        self, matrices, root_mean, max_count, rows, *, cache=None, changed=None
    ):
        states = np.arange(max_count + 1)
        prior = np.full(max_count + 1, -np.inf)
        single_root_state = root_mean == 1
        if not single_root_state:
            prior[1:] = -np.log(root_mean) + np.arange(max_count) * np.log1p(
                -1 / root_mean
            )
        if changed is None:
            likelihoods: dict[int, np.ndarray] = {}
            exact_counts: dict[int, tuple[np.ndarray, np.ndarray]] = {}
            edges: dict[int, np.ndarray] = {}
            self._log_tip_messages(rows, states, likelihoods, exact_counts)
            todo: range | list[int] = range(len(self.children) - 1, -1, -1)
            dirty: set[int] = set()
        else:
            original, exact_counts, edges = cache
            likelihoods = original.copy()
            path = []
            dirty = set()
            while changed > 0:
                dirty.add(changed)
                changed = self.tree.parents[changed]
                path.append(changed)
            todo = path
        for node in todo:
            if not self.children[node]:
                continue
            single_state = node == 0 and single_root_state
            value = np.zeros((len(rows), 1 if single_state else max_count + 1))
            for child in self.children[node]:
                if changed is not None and child not in dirty:
                    contribution = edges[child]
                else:
                    contribution = self._log_edge_message(
                        matrices[child],
                        single_state,
                        likelihoods.get(child),
                        exact_counts.get(child),
                        child,
                        rows,
                    )
                if cache is None:
                    likelihoods.pop(child, None)
                elif changed is None:
                    edges[child] = contribution
                value += contribution
            likelihoods[node] = value
        if cache is not None and changed is None:
            cache.extend((likelihoods, exact_counts, edges))
        if single_root_state:
            return likelihoods[0][:, 0]
        return logsumexp(likelihoods[0] + prior[None, :], axis=1)

    def _log_tip_messages(self, rows, states, likelihoods, exact_counts):
        for column, node in enumerate(self.tree.tip_nodes):
            counts = self.counts[rows, column]
            missing = np.isnan(counts)
            detection = self.detection[column]
            if detection == 1 or node in self._censored_tips:
                exact_counts[node] = (
                    np.where(missing, 0, counts).astype(np.intp),
                    missing,
                )
            else:
                distinct, inverse = np.unique(
                    np.where(missing, 0, counts), return_inverse=True
                )
                value = binom.logpmf(distinct[:, None], states[None, :], detection)[
                    inverse
                ]
                value[missing] = 0.0
                likelihoods[node] = value

    def _log_edge_message(self, edge, single_state, values, tip, node, rows):
        factors = edge if isinstance(edge, tuple) else (edge,)
        if single_state:
            factors = (factors[0][1:2], *factors[1:])
        if tip is not None:
            counts, missing = tip
            contribution = factors[-1].T[counts]
        else:
            contribution = _log_pruning_contribution(factors[-1], values)
        # Apply WGD factors without composing a dense log transition.
        for factor in reversed(factors[:-1]):
            contribution = _log_pruning_contribution(factor, contribution)
        if tip is not None:
            contribution[missing] = 0.0
        if self._subtree_has_missing[node]:
            contribution[self.subtree_missing[node][rows]] = 0.0
        return contribution

    def _selection_logs(self, rates, scale, root_mean, event):
        rates = np.asarray(rates, dtype=float)
        if len(self.patterns) == 1:
            return self._single_pattern_selection(rates, scale, root_mean, event)
        survivals = {
            node: np.where(self.patterns[:, column], 0.0, self.detection[column])
            for column, node in enumerate(self.tree.tip_nodes)
        }
        rare = np.zeros(len(self.patterns), dtype=bool)

        def propagate(survival, duplication, loss, time):
            _, _, survives, success = _birth_death_probabilities(
                duplication, loss, time
            )
            # 1-b and b are computed separately to retain small complements;
            # their rounded sum can fall below one. Rewrite 1-b+b*s as
            # (1-b)*(1-s)+s, so s=1 stays exact and propagation cannot turn a
            # valid survival into a probability above one before a pulse.
            numerator = survives * survival
            rare[:] |= (survival > 0) & (numerator < _SELECTION_PROBABILITY_FLOOR)
            return np.divide(
                numerator,
                success * (1.0 - survival) + survival,
                out=np.zeros_like(survival),
                where=survival > 0,
            )

        for node in range(len(self.tree.parents) - 1, 0, -1):
            if node not in survivals:
                survivals[node] = _union_survival(
                    np.column_stack([survivals[child] for child in self.children[node]])
                )
            duplication, loss = rates[self.branch_groups[node]] * scale
            time = self.tree.lengths[node]
            survival = survivals[node]
            pulse = (
                event
                if event is not None and event.node == node
                else self._fixed_by_node.get(node)
            )
            if pulse is not None and pulse.retention != 0:
                survival = propagate(
                    survival, duplication, loss, time * (1 - pulse.fraction)
                )
                with np.errstate(divide="ignore"):
                    extra = -np.expm1(
                        (pulse.multiplicity - 1) * np.log1p(-pulse.retention * survival)
                    )
                survival += (1 - survival) * extra
                time *= pulse.fraction
            survivals[node] = propagate(survival, duplication, loss, time)
        root_children = np.column_stack(
            [survivals[child] for child in self.children[0]]
        )

        if not np.any(rare):
            return self._condition_selection(root_children, root_mean)
        result = np.empty(len(rare))
        result[rare] = self._rare_selection_logs(rates, scale, root_mean, event, rare)
        if not np.all(rare):
            result[~rare] = self._condition_selection(root_children[~rare], root_mean)
        return result

    def _condition_selection(self, probabilities, root_mean):
        if self.ascertainment == "root-clades":
            return _root_clade_log_survival(probabilities, root_mean)
        survival = _union_survival(probabilities)
        with np.errstate(divide="ignore"):
            return np.log(survival) - np.log(
                1 / root_mean + (1 - 1 / root_mean) * survival
            )

    def _single_pattern_selection(self, rates, scale, root_mean, event):
        # A shared missingness mask needs only one survival probability per node.
        values = [0.0] * len(self.tree.parents)
        for column, node in enumerate(self.tree.tip_nodes):
            if not self.patterns[0, column]:
                values[node] = float(self.detection[column])
        rare = False

        def propagate(survival, duplication, loss, time):
            nonlocal rare
            if survival == 0:
                return 0.0
            _, _, survives, success = _birth_death_probabilities(
                duplication, loss, time
            )
            numerator = survives * survival
            rare |= numerator < _SELECTION_PROBABILITY_FLOOR
            return numerator / (success * (1.0 - survival) + survival)

        scaled_rates = rates * scale
        candidate_node = (
            event.node if event is not None and event.retention != 0 else -1
        )
        for node in range(len(values) - 1, 0, -1):
            survival = values[node]
            for child in self.children[node]:
                survival += (1.0 - survival) * values[child]
            duplication, loss = scaled_rates[self.branch_groups[node]]
            time = self.tree.lengths[node]
            pulse = event if node == candidate_node else self._fixed_by_node.get(node)
            if pulse is not None:
                survival = propagate(
                    survival, duplication, loss, time * (1 - pulse.fraction)
                )
                with np.errstate(divide="ignore"):
                    extra = -np.expm1(
                        (pulse.multiplicity - 1) * np.log1p(-pulse.retention * survival)
                    )
                survival += (1 - survival) * extra
                time *= pulse.fraction
            values[node] = propagate(survival, duplication, loss, time)
        if rare:
            return self._rare_selection_logs(
                rates, scale, root_mean, event, np.array([True])
            )
        return self._condition_selection(
            np.array([[values[child] for child in self.children[0]]]), root_mean
        )

    def _rare_selection_logs(self, rates, scale, root_mean, event, rare):
        survivals = {
            node: np.where(self.patterns[rare, column], -np.inf, np.log(detection))
            for column, (node, detection) in enumerate(
                zip(self.tree.tip_nodes, self.detection, strict=True)
            )
        }

        def propagate(survival, duplication, loss, time):
            _, _, log_survives, log_success = _birth_death_log_probabilities(
                duplication, loss, time
            )
            result = np.full_like(survival, -np.inf)
            present = np.isfinite(survival)
            logs = survival[present]
            result[present] = log_survives - np.logaddexp(
                0, log_success + _log_complement(logs) - logs
            )
            return result

        for node in range(len(self.tree.parents) - 1, 0, -1):
            if node not in survivals:
                survivals[node] = _log_union_survival(
                    np.column_stack([survivals[child] for child in self.children[node]])
                )
            duplication, loss = rates[self.branch_groups[node]] * scale
            time = self.tree.lengths[node]
            survival = survivals[node]
            pulse = (
                event
                if event is not None and event.node == node
                else self._fixed_by_node.get(node)
            )
            if pulse is not None and pulse.retention != 0:
                survival = propagate(
                    survival, duplication, loss, time * (1 - pulse.fraction)
                )
                survival = _log_pulse_survival(survival, pulse)
                time *= pulse.fraction
            survivals[node] = propagate(survival, duplication, loss, time)
        root_children = np.column_stack(
            [survivals[child] for child in self.children[0]]
        )
        return _selection_log_from_survival(
            root_children, root_mean, self.ascertainment
        )

    def _emissions(self, max_count):
        # Observations and the count bound determine all tip emissions. Keep
        # only the current bound and include mutable inputs in the cache key.
        if np.all(self.detection == 1):
            self._emission_cache = None
            return self._build_emissions(max_count)
        cache_key = None
        if (
            self.counts.nbytes * (max_count + 2) + self.detection.nbytes
            <= _EMISSION_CACHE_BYTES
        ):
            cache_key = (max_count, self.counts.tobytes(), self.detection.tobytes())
            if (
                self._emission_cache is not None
                and cache_key == self._emission_cache[0]
            ):
                return self._emission_cache[1]
        self._emission_cache = None
        emissions = self._build_emissions(max_count)
        if cache_key is not None:
            self._emission_cache = (cache_key, emissions)
        return emissions

    def _build_emissions(self, max_count):
        states = np.arange(max_count + 1)
        emissions = {}
        for column, node in enumerate(self.tree.tip_nodes):
            values = self.counts[:, column]
            missing = np.isnan(values)
            probability = self.detection[column]
            if probability == 1 or node in self._censored_tips:
                # Exact tip counts select a transition column. The placeholder
                # index for missing counts is replaced by one during pruning.
                emissions[node] = np.where(missing, 0, values).astype(np.intp)
                continue
            # Families with the same observed count have identical emissions.
            counts, inverse = np.unique(np.nan_to_num(values), return_inverse=True)
            matrix = binom.pmf(counts[:, None], states[None, :], probability)[inverse]
            matrix[missing] = 1.0
            emissions[node] = matrix
        return emissions

    def _rare_observed(
        self, rates, scale, mean, bound, event, rare, *, split_zero, cache, changed
    ):
        same_rows = changed is not None and cache and np.array_equal(cache[0], rare)
        only_branch = changed if same_rows else None
        matrices = self._log_transitions(
            rates,
            scale,
            bound,
            event,
            _split_zero_event=split_zero,
            factored=True,
            rows=rare,
            only_branch=only_branch,
        )
        if same_rows:
            messages = cache[1]
            matrices = ChainMap(matrices, cache[2])
        else:
            messages = [] if changed is None and cache is not None else None
        logs = self._prune_log(
            matrices, mean, bound, rare, cache=messages, changed=only_branch
        )
        if changed is None and cache is not None:
            cache.extend((rare, messages, matrices))
        return logs

    def _bounded_emissions(self, max_count):
        emissions = self._emissions(max_count)
        # With perfect detection a leaf message selects only the observed
        # columns. Keep all ancestral and pulse states at the original bound.
        tip_bounds = {
            node: count
            for node, values in emissions.items()
            if values.ndim == 1 and (count := int(values.max())) < max_count
        }
        tip_maxima = getattr(self, "_full_tip_maxima", None)
        if tip_maxima is not None:
            tip_bounds = {
                node: value
                for node, value in tip_maxima.items()
                if emissions[node].ndim == 1 and value < max_count
            }
        return emissions, tip_bounds

    def family_log_likelihoods(
        self,
        rates,
        root_mean,
        max_count,
        event=None,
        *,
        _split_zero_event=False,
        _cache=None,
        _changed_branch=None,
        _category_logs=None,
        _transition_sets=None,
        _root_messages=None,
    ):
        batch = getattr(self, "_family_batch_size", 0)
        if (
            batch
            and len(self.counts) > batch
            and _cache is None
            and _category_logs is None
            and _root_messages is None
        ):
            return np.concatenate(
                [
                    self._subset_rows(
                        slice(start, start + batch)
                    ).family_log_likelihoods(
                        rates,
                        root_mean,
                        max_count,
                        event,
                        _split_zero_event=_split_zero_event,
                    )
                    for start in range(0, len(self.counts), batch)
                ]
            )
        if max_count < np.nanmax(self.counts):
            raise ValueError("Maximum state count is below an observed count.")
        prior = root_probabilities(root_mean, max_count)
        if _root_messages is not None:
            # A different root mean can change the represented state range.
            # Only reuse normalized subtrees with the same state support.
            support, messages = _root_messages
            if support != _root_support(prior):
                _root_messages = None
        if _root_messages is not None:
            root_prior = prior[support]
            root_profiles = self._observation_profiles()[2]
        elif _changed_branch is not None:
            emissions = {}
            width = _cache[0][0][_changed_branch].shape[1]
            tip_bounds = {_changed_branch: width - 1} if width <= max_count else {}
        else:
            emissions, tip_bounds = self._bounded_emissions(max_count)
        pulse = None
        if (
            event is not None
            and (event.retention != 0 or _split_zero_event)
            and not _transition_sets
            and _root_messages is None
        ):
            # The event matrix only depends on retention and multiplicity, not
            # on the background branch rates or the family's rate category.
            pulse = multiplication_transition(
                event.retention, event.multiplicity, max_count
            )
        observed_logs, selection_logs = [], []
        for category, scale in enumerate(self.rate_scales):
            reuse = _cache[category] if _changed_branch is not None else None
            if _root_messages is not None:
                inside, scales = messages[category]
                with np.errstate(divide="ignore"):
                    logs = (np.log(inside @ root_prior) + scales)[root_profiles]
            else:
                if _transition_sets is not None and category in _transition_sets:
                    transitions = _transition_sets[category]
                else:
                    transitions = self.transitions(
                        rates,
                        scale,
                        max_count,
                        event,
                        _split_zero_event=_split_zero_event,
                        _kernel=self._cached_transition,
                        _pulse=pulse,
                        _tip_bounds=tip_bounds,
                        _reuse_matrices=reuse[0] if reuse is not None else None,
                        _changed_branch=_changed_branch,
                    )
                    if _transition_sets is not None:
                        _transition_sets[category] = transitions
                if _cache is not None and reuse is None:
                    logs, pruning = self._prune(
                        emissions, transitions, prior, save=True
                    )
                    _cache.append((transitions, pruning, []))
                else:
                    logs = self._prune(
                        emissions,
                        transitions,
                        prior,
                        reuse=reuse[1] if reuse is not None else None,
                        changed=_changed_branch,
                    )
            # Scaling cannot recover a transition or latent-state contribution
            # that underflowed before normalization. Evaluate rare families in
            # the log semiring, with the same state bound and probability law.
            # Leave machine-precision headroom for accumulated underflow error
            # over every represented state and branch. This is an arithmetic
            # domain switch, not a likelihood or state-convergence tolerance.
            arithmetic_limit = (
                np.log(np.finfo(float).tiny)
                - np.log(np.finfo(float).eps)
                + np.log(len(self.tree.parents) * (max_count + 1))
            )
            rare = np.flatnonzero(logs < arithmetic_limit)
            if len(rare):
                cache = (
                    _cache[category][2]
                    if _cache is not None and _category_logs is None
                    else None
                )
                logs[rare] = self._rare_observed(
                    rates,
                    scale,
                    root_mean,
                    max_count,
                    event,
                    rare,
                    split_zero=_split_zero_event,
                    cache=cache,
                    changed=_changed_branch,
                )
            observed_logs.append(logs)
            selection_logs.append(self._selection_logs(rates, scale, root_mean, event))
            if _category_logs is not None:
                _category_logs.append((logs, selection_logs[-1], rare))
        scale_log = np.log(len(self.rate_scales))
        observed_log = (
            _logsum_probabilities(np.stack(observed_logs), axis=0) - scale_log
        )
        # Ascertainment is conditioned after mixing, not separately per category.
        survival_log = (
            _logsum_probabilities(np.stack(selection_logs), axis=0) - scale_log
        )
        result = observed_log - survival_log[self.pattern_index]
        if np.any(np.isnan(result)) or np.any(result > 1e-8):
            raise ValueError(
                "Count likelihood is numerically undefined; increase the state bound."
            )
        return result

    def log_likelihood(self, rates, root_mean, max_count, event=None):
        return float(
            self.family_log_likelihoods(rates, root_mean, max_count, event).sum()
        )

    def convergence(
        self,
        rates,
        root_mean,
        max_count,
        event=None,
        *,
        split_zero_events=False,
        _lower=None,
    ):
        """Per-family doubling error, including the q->0+ split-edge boundary."""
        # The positive-q limit has a truncated latent count at the pulse even
        # though q=0 uses the exact full-edge kernel. Evaluate the split kernel
        # at exactly zero, so no epsilon perturbation changes the probability law.
        checks = (
            (False, True)
            if split_zero_events or (event is not None and event.retention == 0)
            else (False,)
        )
        error = 0.0
        for split_zero in checks:
            # The ordinary bound was also evaluated for the reported likelihood.
            # The split-edge limit at zero retention is a separate calculation.
            lower = _lower
            if lower is None or split_zero:
                lower = self.family_log_likelihoods(
                    rates, root_mean, max_count, event, _split_zero_event=split_zero
                )
            upper = self.family_log_likelihoods(
                rates, root_mean, 2 * max_count, event, _split_zero_event=split_zero
            )
            if not np.all(np.isfinite(lower)) or not np.all(np.isfinite(upper)):
                return float("inf")
            error = max(error, float(np.max(np.abs(upper - lower))))
        return error

    def simulate(self, rates, root_mean, rng, event=None, *, max_attempts=10000):
        """Unbounded branching-process simulation, with original missingness masks."""
        rates = np.asarray(rates, dtype=float)
        self.transitions(rates, 1.0, 1, event)
        root_probabilities(root_mean, 1)
        result = np.full_like(self.counts, np.nan)
        observed = ~np.isnan(self.counts)
        tip_columns = {node: col for col, node in enumerate(self.tree.tip_nodes)}
        clade_bits, required = self._simulation_selection_bits()
        branch_plan = lru_cache(maxsize=16)(
            lambda scale: self._simulation_branches(
                rates, scale, event, tip_columns, clade_bits
            )
        )
        for row in range(len(result)):
            for _ in range(max_attempts):
                scale = float(rng.choice(self.rate_scales))
                plan = branch_plan(scale)
                latent = [int(rng.geometric(1 / root_mean))]
                covered = 0
                for parent, probabilities, pulse, after, column, bit in plan:
                    count = _simulate_edge(latent[parent], probabilities, rng)
                    if pulse is not None:
                        count += int(
                            rng.binomial(
                                count * (pulse.multiplicity - 1), pulse.retention
                            )
                        )
                        count = _simulate_edge(count, after, rng)
                    latent.append(count)
                    if column is not None and observed[row, column]:
                        detected = rng.binomial(count, self.detection[column])
                        result[row, column] = detected
                        if detected:
                            covered |= bit
                if covered == required:
                    break
            else:
                raise ValueError(
                    "Simulation cannot sample an ascertained family; check extinction/detection."
                )
        if self.copy_number_cap:
            np.minimum(result, self.copy_number_cap, out=result)
        return result

    def _simulation_selection_bits(self):
        if self.ascertainment != "root-clades":
            return dict.fromkeys(range(len(self.tree.tip_names)), 1), 1
        return {
            int(column): 1 << group
            for group, columns in enumerate(self.root_clade_columns)
            for column in columns
        }, (1 << len(self.root_clade_columns)) - 1

    def _simulation_branches(self, rates, scale, event, tip_columns, clade_bits):
        plan = []
        for node, time in enumerate(self.tree.lengths[1:], 1):
            duplication, loss = rates[self.branch_groups[node]] * scale
            pulse = (
                event
                if event is not None and event.node == node
                else self._fixed_by_node.get(node)
            )
            duration = time if pulse is None else time * pulse.fraction
            pre = _birth_death_probabilities(duplication, loss, duration)[2:]
            post = ()
            if pulse is not None:
                post = _birth_death_probabilities(
                    duplication, loss, time * (1 - pulse.fraction)
                )[2:]
            column = tip_columns.get(node)
            plan.append(
                (
                    self.tree.parents[node],
                    pre,
                    pulse,
                    post,
                    column,
                    clade_bits.get(column, 0),
                )
            )
        return plan


def _simulate_edge(count, probabilities, rng):
    survival, success = probabilities
    surviving = int(rng.binomial(count, survival))
    if surviving == 0:
        return 0
    if success <= 0:
        raise ValueError("Simulated copy counts overflow; rescale rates/time.")
    return surviving + int(rng.negative_binomial(surviving, success))

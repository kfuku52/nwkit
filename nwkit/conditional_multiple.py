"""Experimental multiplicity comparisons for one conditional binary cohort."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from dataclasses import dataclass

import numpy as np

from nwkit.conditional_binary import (
    ConditionalTest,
    _conditional_result,
    _residuals,
    _unit_length,
)


@dataclass(frozen=True)
class ConditionalFamily:
    """Adjusted values are per cohort, including all planned hypotheses."""

    raw: ConditionalTest
    planned: int
    alpha: float
    raw_bh: np.ndarray
    raw_by: np.ndarray
    calibrated_p: np.ndarray
    calibrated_bh: np.ndarray
    discrete_by: np.ndarray
    minimum_p: np.ndarray
    tarone_k: int
    tarone_testable: int
    tarone_reject: np.ndarray
    discrete_bonferroni: np.ndarray
    minp: np.ndarray


def _ranks(scores, epsilon):
    """Upper ranks, including the focal row and its entire local tie band."""
    values = np.abs(scores)
    order = values.argsort()
    ordered = values[order]
    ranks = np.empty(len(values), dtype=np.int64)
    ranks[order] = len(values) - np.searchsorted(ordered, ordered - epsilon)
    return ranks


def _step_up(mass):
    """Input is m times the raw value. Omitted planned tests have P=1."""
    order = np.argsort(mass)
    scaled = mass[order] / np.arange(1, len(order) + 1)
    result = np.empty_like(scaled)
    result[order] = np.minimum(1.0, np.minimum.accumulate(scaled[::-1])[::-1])
    return result


def _adjust(raw, planned, alpha, minimum, calibrated, histogram, row_min):
    n = len(row_min)
    valid = np.isfinite(raw.p_value)
    obs = np.rint(n * raw.p_value[valid]).astype(int)
    # Every skipped column is a point mass at one, including in the CDF sum.
    histogram[n] += (planned - len(obs)) * n
    mass = histogram.cumsum()[obs] / n
    minp = np.bincount(row_min, minlength=n + 1).cumsum()[obs] / n
    steps = np.arange(1, planned + 1)
    harmonic = (1.0 / steps).sum()
    count = np.searchsorted(np.sort(minimum / n), alpha / steps, side="right")
    k = int(steps[np.flatnonzero(count <= steps)[0]])

    def expand(values):
        result = np.full(len(valid), np.nan)
        result[valid] = values
        return result

    return ConditionalFamily(
        raw=raw,
        planned=planned,
        alpha=alpha,
        raw_bh=expand(_step_up(planned * raw.p_value[valid])),
        raw_by=expand(_step_up(planned * harmonic * raw.p_value[valid])),
        calibrated_p=expand(calibrated / n),
        calibrated_bh=expand(_step_up(planned * (calibrated / n))),
        discrete_by=expand(_step_up(harmonic * mass)),
        minimum_p=expand(minimum / n),
        tarone_k=k,
        tarone_testable=int(count[k - 1]),
        tarone_reject=raw.p_value <= alpha / k,
        discrete_bonferroni=expand(np.minimum(1.0, mass)),
        minp=expand(minp),
    )


def test_family(
    null,
    response,
    predictors,
    *,
    replicates,
    seed,
    covariates=None,
    planned=None,
    alpha=0.05,
    workers=1,
):
    """Use one observed row and iid conditional draws, retaining duplicates.

    For direct stratification construct the null with conditioning_strata.
    All predictors must use the same tips, adjustment and simulated responses.
    planned can include additional untestable columns, counted as P=1.
    The minP comparison targets the global null. See the regression guide
    for the conditional exchangeability assumptions and mixed-null caveats.
    """
    if not isinstance(replicates, (int, np.integer)) or replicates < 2:
        raise ValueError("At least two replicates are required.")
    if not isinstance(workers, (int, np.integer)) or workers < 1:
        raise ValueError("Expected a positive number of workers.")
    if not 0 < alpha < 1:
        raise ValueError("Expected alpha strictly between zero and one.")
    positive, clades, valid, y, basis, projections, weights = null._design(
        response, predictors, covariates, None
    )
    if planned is None:
        planned = len(valid)
    if (
        not isinstance(planned, (int, np.integer))
        or not len(valid)
        or planned < len(valid)
    ):
        raise ValueError(
            "Expected one or more predictors and at least that many planned tests."
        )
    n = replicates + 1
    # Retain two transformed response matrices. Predictor batches cap the
    # otherwise much larger N by m correlation and rank workspace.
    units = [np.empty((null.n, n)) for _ in projections]
    for u, p in zip(units, projections, strict=True):
        u[:, 0] = _unit_length(y, p)[0]
    start = 1
    for block in null._blocks(response, replicates, seed, False):
        draws = block - positive / null.n
        keep = np.ones(len(block), dtype=bool)
        if basis is not None:
            draws, keep = _residuals(draws, basis)
        for u, p in zip(units, projections, strict=True):
            part = u[:, start : start + len(block)]
            part[:, ~keep] = 0
            part[:, keep] = _unit_length(draws[keep], p).T
        start += len(block)

    indices = np.flatnonzero(valid)
    observed = np.full((2, len(valid)), np.nan)
    components = np.full_like(observed, np.nan)
    minimum = np.empty(len(indices), dtype=int)
    calibrated = np.empty_like(minimum)
    row_min = np.full(n, n)
    histogram = np.zeros(n + 1, dtype=np.int64)
    epsilon = 64 * null.n * np.finfo(float).eps
    width = max(1, min(512, 2**22 // n))

    def rank_pair(first, second):
        r = _ranks(first, epsilon)
        t = _ranks(second, epsilon)
        component = (r[0] / n, t[0] / n)
        np.maximum(r, t, out=r)
        r[first * second <= 0] = n
        return component, r

    with ThreadPoolExecutor(workers) if workers > 1 else nullcontext() as pool:
        for start in range(0, len(indices), width):
            a, b = (
                w[start : start + width] @ u
                for w, u in zip(weights, units, strict=True)
            )
            pairs = map(rank_pair, a, b) if pool is None else pool.map(rank_pair, a, b)
            for j, (component, r) in enumerate(pairs, start):
                observed[:, indices[j]] = a[j - start, 0], b[j - start, 0]
                components[:, indices[j]] = component
                minimum[j] = r.min()
                calibrated[j] = np.count_nonzero(r <= r[0])
                np.minimum(row_min, r, out=row_min)
                histogram += np.bincount(r, minlength=n + 1)

    raw = _conditional_result(positive, clades, observed, components, replicates)
    return _adjust(raw, planned, alpha, minimum, calibrated, histogram, row_min)

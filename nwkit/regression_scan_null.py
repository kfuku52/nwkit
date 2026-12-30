"""Shared conditional or Gaussian draws and inclusive two-direction min-P ranks."""

from dataclasses import dataclass, replace

import numpy as np

from nwkit.conditional_binary import (
    DEFAULT_FREQUENCIES,
    DEFAULT_RATES,
    ConditionalBinaryNull,
)
from nwkit.regression_scan_model import JointFactors, ScanDesign

# Cap the main floating-point work arrays (in elements). Always allow one
# response's order statistics and one row of Brownian innovations.
_BATCH_ELEMENTS = 2**22
# Additional float64 storage for exact joint designs reused across response
# batches. Designs beyond this prefix are refactored in each batch.
_DESIGN_CACHE_ELEMENTS = 2**23
_WORKSPACE_LIMIT = 512 * 1024**2


def validate_workspace(replicates, sizes, clades, tips, conditional):
    """Check the single-response rank workspace before any large allocation."""
    # Component matrix, minima and 1-D sort/rank temporaries. Conditional
    # calibration also stores integer patterns, reindexing and duplicate rows.
    columns = 2 * sizes + 8
    if conditional:
        columns += 3 * clades + 2 * sizes
        # The conditional sampler checks its larger stratified root table.
        slots = tips * (tips + 1) + 2
        models = len(DEFAULT_FREQUENCIES) * len(DEFAULT_RATES)
        if slots * 2 * models * 8 > _WORKSPACE_LIMIT:
            raise ValueError("Conditional CTMC root table exceeds 512 MiB.")
    if (replicates + 1) * columns * 8 > _WORKSPACE_LIMIT:
        raise ValueError("Estimated single-response scan workspace exceeds 512 MiB.")


def statistics(scores, sizes):
    """Last axis is clades in the input, positive then negative k's in the output."""
    ordered = np.sort(scores, axis=-1)
    return np.maximum(
        0, np.concatenate((ordered[..., -sizes], -ordered[..., sizes - 1]), axis=-1)
    )


def reconciled_statistics(scores, sizes, patterns=None):
    """Rescan the cached edge scores for the observation or each distinct draw."""
    if scores.ndim == 1:
        return statistics(scores if patterns is None else scores[patterns], sizes)
    # Each column is already oriented and nonnegative. Gather and sort one
    # direction at a time within the existing single-response workspace.
    parts = []
    for direction in scores.T:
        ordered = direction.copy() if patterns is None else direction[patterns]
        ordered.sort(axis=-1)
        parts.append(ordered[..., -sizes])
    return np.concatenate(parts, axis=-1)


def lower_bound(values, tolerance, *, relative=False):
    """PICs retain trait units, so only studentized scores get an absolute floor."""
    magnitude = np.abs(values)
    return values - tolerance * (magnitude if relative else np.maximum(1.0, magnitude))


@dataclass(frozen=True)
class Calibration:
    raw: np.ndarray
    calibrated: np.ndarray
    minimum_attainable: float
    pool_size: int | None = None

    @property
    def global_p(self):
        return float(self.calibrated.min())


def _single_calibration(observed, simulated, tolerance, relative):
    """Evaluate the minimum-rank CDF only where it is reported."""
    n = len(simulated) + 1
    raw = np.empty_like(observed, dtype=np.int64)
    bounds = lower_bound(observed, tolerance, relative=relative)
    maxima = np.maximum(observed, simulated.max(axis=0))
    top = lower_bound(maxima, tolerance, relative=relative)
    best = n
    pool = np.empty(n)
    for j, sample in enumerate(simulated.T):
        pool[0] = observed[j]
        pool[1:] = sample
        raw[j] = np.count_nonzero(pool >= bounds[j])
        # Even the largest value can share its rank with several rows.
        best = min(best, np.count_nonzero(pool >= top[j]))

    # For r < n the inclusive tail count at a threshold is <= r exactly
    # when the (r+1)th largest value lies strictly below that threshold.
    # The final bin has rank n and includes all floored zeros.
    targets = np.unique(np.append(raw, [best, n]))
    # Descending ranks give ascending order statistics for searchsorted.
    ranks = targets[:-1][::-1]
    last = len(ranks)
    minima = np.full(n, last, dtype=np.int64)
    for j, sample in enumerate(simulated.T):
        pool[0] = observed[j]
        pool[1:] = sample
        active = np.flatnonzero(pool)
        values = pool[active]
        # Order statistics beyond the positive tail are zero. Preserve
        # positive scores at or below tolerance as possible tie partners.
        indices = len(active) - 1 - ranks
        indices = indices[indices >= 0]
        cuts = np.zeros(last)
        if len(indices):
            cuts[-len(indices) :] = np.partition(values, indices)[indices]
        lower = lower_bound(values, tolerance, relative=relative)
        bins = last - np.searchsorted(cuts, lower)
        minima[active] = np.minimum(minima[active], bins)
    cdf = np.bincount(minima, minlength=len(targets)).cumsum()
    return Calibration(
        raw / n, cdf[np.searchsorted(targets, raw)] / n, float(cdf[0] / n), n
    )


def _shared_ranks(observed, simulated, tolerance, relative):
    """Sort once for a batch of observations with shared null statistics."""
    n = len(simulated) + 1
    ranks = np.empty(observed.shape, dtype=np.int64)
    minima = np.full((len(observed), n), n, dtype=np.int64)
    for j, sample in enumerate(simulated.T):
        ordered = np.sort(sample)
        bounds = lower_bound(sample, tolerance, relative=relative)
        values = observed[:, j]
        ranks[:, j] = n - np.searchsorted(
            ordered, lower_bound(values, tolerance, relative=relative)
        )
        base = n - 1 - np.searchsorted(ordered, bounds)
        np.minimum(
            minima[:, 1:],
            base + (values[:, None] >= bounds),
            out=minima[:, 1:],
        )
    minima[:, 0] = ranks.min(axis=1)
    return ranks, minima


def calibrate(observed, simulated, tolerance, *, relative=False):
    """Include each observation in every simulated rank before taking minima."""
    n = len(simulated) + 1
    # For small pools direct searches cost less than building index arrays.
    # Keep the extra partition indices within the existing batch budget.
    if len(observed) == 1 and 512 <= n <= _BATCH_ELEMENTS:
        yield _single_calibration(observed[0], simulated, tolerance, relative)
        return
    ranks, minima = _shared_ranks(observed, simulated, tolerance, relative)
    for raw, minimum in zip(ranks, minima, strict=True):
        cdf = np.bincount(minimum, minlength=n + 1).cumsum()
        yield Calibration(raw / n, cdf[raw] / n, float(cdf[minimum.min()] / n), n)


def bootstrap_calibrations(model, design, observed, sizes, replicates, seed):
    """Generate the pivotal null scan once, then insert each observed row."""
    rng = np.random.default_rng(seed)
    n = len(model.basis)
    simulated = np.empty((replicates, 2 * len(sizes)))
    block = max(1, min(4096, _BATCH_ELEMENTS // n))
    for start in range(0, replicates, block):
        count = min(block, replicates - start)
        # Whitening X beta_hat + sigma_hat L z and removing X gives
        # sigma_hat Q_perp' z. Studentization cancels sigma_hat exactly.
        residuals = model.basis.T @ rng.standard_normal((count, n)).T
        fit = design.fit(residuals, f"Gaussian draws starting at {start + 1}")
        simulated[start : start + count] = statistics(fit.score.T, sizes)
    width = max(1, _BATCH_ELEMENTS // (replicates + 1))
    for start in range(0, len(observed), width):
        yield from calibrate(
            observed[start : start + width], simulated, model.tolerance
        )


def _conditional_patterns(forest, foreground, strata, count, replicates, seed):
    """Stream the same label blocks as ConditionalBinaryNull.sample."""
    null = ConditionalBinaryNull(forest.tree, forest.names, conditioning_strata=strata)
    patterns = np.empty((replicates, count), dtype=np.int32)
    start = 0
    for labels in null._blocks(foreground, replicates, seed, False):
        if np.any(labels.sum(axis=1) != foreground.sum()) or (
            strata is not None and np.any(labels @ strata != foreground @ strata)
        ):
            raise ArithmeticError("A conditional draw changed a foreground tip count.")
        patterns[start : start + len(labels)] = forest.maximal(labels, count=count)
        start += len(labels)
    if start != replicates:
        raise ArithmeticError(
            f"Expected {replicates} conditional draws, received {start}."
        )
    # Restore the full multiplicity when ranking. Keep the first draw number
    # for failure diagnostics.
    unique, first, inverse = np.unique(
        patterns, axis=0, return_index=True, return_inverse=True
    )
    return unique, first, inverse.ravel()


def _restore_statistics(ordered, inverse, sizes):
    """Expand both tails for just one response, in the original draw order."""
    sample = np.empty((2 * len(sizes), len(inverse)))
    for j, k in enumerate(sizes):
        sample[j] = ordered[inverse, -k]
        sample[j + len(sizes)] = -ordered[inverse, k - 1]
    np.maximum(sample, 0, out=sample)
    return sample.T


def _joint_layout(tips, responses, patterns, columns):
    per_response = max(tips, len(patterns) * columns)
    width = min(len(responses), max(1, _BATCH_ELEMENTS // per_response))
    block = max(1, 2**15 // (tips * (patterns.shape[1] + width)))
    return width, block


def _recheck_failed_batch(model, responses, patterns, first, tips, components, batch):
    """Recover the first diagnostic in the original two-tail layout."""
    width, block = _joint_layout(tips, responses, patterns, components)
    if width == batch.stop - batch.start:
        return
    # A wider batch can encounter a later response first. It can also split
    # a block whose designs were all checked for rank before any fit. Replay
    # only overlapping batches, without drawing again or caching more arrays.
    start = batch.start - batch.start % width
    for offset in range(start, min(batch.stop, len(responses)), width):
        original = slice(offset, offset + width)
        for i in range(0, len(patterns), block):
            part = slice(i, i + block)
            draws = first[part] + 1
            design = model.design("clade-effect", patterns[part], draws)
            design.fit(model.y[:, original], draws, responses=responses[original])


def conditional_calibrations(
    forest,
    model,
    responses,
    foreground,
    strata,
    mode,
    count,
    observed,
    sizes,
    replicates,
    seed,
):
    patterns, first, inverse = _conditional_patterns(
        forest, foreground, strata, count, replicates, seed
    )
    if mode == "branch-change":
        # The background fit is independent of the labels. Reconstruct each
        # sampled stem once, then rescan the actual clades of every label draw.
        used, mapping = np.unique(patterns, return_inverse=True)
        lookup = mapping.reshape(patterns.shape)
        design = model.design(mode, used, "Conditional stems")
        scores = design.fit(model.y, "Conditional stems", responses=responses).score
        for j, row in enumerate(observed):
            simulated = statistics(scores[lookup, j], sizes)
            yield from calibrate(row[None, :], simulated[inverse], model.tolerance)
        return

    n = len(forest.names)
    # Positive and negative k's index the same ordered scores. Keep those
    # scores until ranking if that takes less space than the two tails.
    keep_scores = count < observed.shape[1]
    columns = min(count, observed.shape[1])
    width, block = _joint_layout(n, responses, patterns, columns)
    # Reuse one statistics buffer and keep block boundaries fixed across batches.
    simulated = np.empty((width, len(patterns), columns))
    # Keep expanded weights when they all fit. Otherwise retain the square
    # right factor instead, rebuilding only the weights on each cache hit.
    dim = model.y.shape[0]
    elements = (2 * dim + 1) * count
    compact = len(patterns) * elements > _DESIGN_CACHE_ELEMENTS
    if compact:
        elements = (dim + count + 1) * count
    cache_limit = _DESIGN_CACHE_ELEMENTS // elements if width < len(responses) else 0
    cached: list[ScanDesign | JointFactors] = []
    for start in range(0, len(responses), width):
        batch = slice(start, start + width)
        names = responses[batch]
        y = model.y[:, batch]
        y_norms = np.linalg.norm(y, axis=0)
        for i in range(0, len(patterns), block):
            part = slice(i, i + block)
            draws = first[part] + 1
            try:
                if i // block < len(cached):
                    entry = cached[i // block]
                    design = (
                        entry.expand() if isinstance(entry, JointFactors) else entry
                    )
                else:
                    design = model.design(mode, patterns[part], draws)
                    if i + len(draws) <= cache_limit:
                        cached.append(
                            design.factors if compact else replace(design, factors=None)
                        )
                fit = design.fit(y, draws, responses=names, y_norms=y_norms)
            except (ValueError, ArithmeticError):
                try:
                    _recheck_failed_batch(
                        model, responses, patterns, first, n, observed.shape[1], batch
                    )
                except (ValueError, ArithmeticError) as error:
                    raise error from None
                raise
            scores = fit.score.transpose(2, 0, 1)
            if keep_scores:
                simulated[: len(names), part] = np.sort(scores, axis=-1)
            else:
                simulated[: len(names), part] = statistics(scores, sizes)
        for j, row in enumerate(observed[batch]):
            sample = (
                _restore_statistics(simulated[j], inverse, sizes)
                if keep_scores
                else simulated[j, inverse]
            )
            yield from calibrate(row[None, :], sample, model.tolerance)
            del sample

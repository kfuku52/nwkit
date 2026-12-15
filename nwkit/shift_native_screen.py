"""Deterministic multivariate group-lasso candidate generation.

Whitening uses the fitted null covariance. Screening and penalized coefficients
only propose locations; all retained models are fitted without this penalty.
Every bootstrap search must regenerate this data-dependent candidate set.
"""

import numpy as np

from nwkit._kernels import shift_tip_times
from nwkit.gaussian_whitening import TreeWhitening
from nwkit.shift_native_model import _normalized_ou_duration, covariance_geometry

# Bound temporary whitening storage independently of the number of branches.
_SCREEN_BLOCK_COLUMNS = 512
# Keep the vectors used by expm1 small even on a ladder with nested intervals.
_DURATION_BLOCK_ENTRIES = 65536


def _screen_block_width(factor):
    # Keep the depth-based block boundaries and the resulting reduction order
    # independent of how the whitening rotations are batched internally.
    traversal_width = 1 << (2 * factor.num_levels - 1).bit_length()
    return min(4096, max(_SCREEN_BLOCK_COLUMNS, traversal_width))


def descendant_design(tree, branches=None):
    """Construct only requested columns using contiguous descendant intervals."""
    branches = tuple(
        sorted(set(tree.branch_ids) - {0}) if branches is None else branches
    )
    return _interval_design(tree, branches), branches


def _interval_design(tree, branches):
    matrix = np.zeros((len(tree.compiled.leaf_indices), len(branches)))
    for column, branch in enumerate(branches):
        try:
            index = int(branch)
        except (TypeError, ValueError, OverflowError) as exc:
            raise KeyError(branch) from exc
        if index != branch or not 0 <= index < len(tree.indices_by_branch):
            raise KeyError(branch)
        first, last = tree.tip_intervals[tree.indices_by_branch[index]]
        matrix[first:last, column] = 1
    return matrix


def _effect_design(tree, design, alpha, branches=None):
    """Unstandardized optimum-increment columns, including near-ultrametric tips."""
    branches = sorted(set(tree.branch_ids) - {0}) if branches is None else branches
    if np.isinf(alpha):
        return design.copy()
    parents = tree.compiled.parents
    if tree.exact_ultrametric:
        ages = np.array(
            [tree.remaining_times[parents[tree.indices_by_branch[b]]] for b in branches]
        )
        return design * _normalized_ou_duration(alpha, ages)
    effects = np.zeros_like(design, dtype=float)
    nodes = np.asarray([tree.indices_by_branch[b] for b in branches], dtype=np.intp)
    parents = np.asarray(parents, dtype=np.intp)
    leaves = np.asarray(tree.compiled.leaf_indices, dtype=np.intp)
    width = max(1, _DURATION_BLOCK_ENTRIES // len(leaves))
    for offset in range(0, len(nodes), width):
        block = nodes[offset : offset + width]
        spans = [tree.tip_intervals[node] for node in block]
        durations = np.empty(sum(last - first for first, last in spans))
        shift_tip_times(
            parents,
            leaves,
            tree.times,
            block,
            np.asarray(spans, dtype=np.intp),
            durations,
        )
        weights = _normalized_ou_duration(alpha, durations)
        start = 0
        for column, (first, last) in enumerate(spans, offset):
            stop = start + last - first
            effects[first:last, column] = (
                design[first:last, column] * weights[start:stop]
            )
            start = stop
    return effects


def _screen_factor(data, trait, fit):
    mask = np.isfinite(data.values[:, trait])
    observed = tuple(
        i for i, keep in zip(data.tree.compiled.leaf_indices, mask, strict=True) if keep
    )
    slopes, innovations, root_variance = covariance_geometry(
        data.tree, fit.alpha_height, fit.process_variance, fit.root_model
    )
    factor = TreeWhitening.build(
        data.tree.compiled,
        observed,
        slopes,
        innovations,
        data.variances[mask, trait] + fit.measurement_variance,
        root_variance=root_variance,
    )
    return mask, factor


def _whitened_matrices(data, null_fit, memory_limit, *, optimum_increments=False):
    n, p = data.values.shape
    # Keep the existing conservative admission budget. Blocking reduces actual
    # temporary storage, but this guard is not a whole-process peak RAM bound.
    estimated = (
        8 * n * (len(data.tree.branch_ids) - 1) * (p + (8 if optimum_increments else 4))
    )
    if estimated > memory_limit:
        raise ValueError(
            f"Group-lasso screening needs approximately {estimated} bytes; increase --search-memory-mb or reduce the input."
        )
    branches = tuple(sorted(set(data.tree.branch_ids) - {0}))
    matrices, responses = [], []
    for trait, fit in enumerate(null_fit["fits"]):
        mask, factor = _screen_factor(data, trait, fit)
        x = np.empty((sum(mask), len(branches)))
        white_squared_norm = 0.0
        block_width = _screen_block_width(factor)
        for first in range(0, len(branches), block_width):
            selected = branches[first : first + block_width]
            design = _interval_design(data.tree, selected)
            if optimum_increments:
                design = _effect_design(data.tree, design, fit.alpha_height, selected)
            if first == 0:
                # Share the first traversal with the response and intercept,
                # especially when a deep tree fits into one column block.
                white = factor.apply(
                    np.column_stack(
                        (np.ones(sum(mask)), data.values[mask, trait], design[mask])
                    )
                )
                intercept = white[:, 0] / np.linalg.norm(white[:, 0])
                y = white[:, 1] - intercept * (intercept @ white[:, 1])
                white = white[:, 2:]
            else:
                white = factor.apply(design[mask])
            white_squared_norm += float(np.sum(white * white))
            x[:, first : first + len(selected)] = (
                white - intercept[:, None] * (intercept @ white)[None, :]
            )
        norms = np.linalg.norm(x, axis=0)
        # Preserve the full-design threshold, not a block-dependent threshold.
        informative = norms > (
            np.finfo(float).eps * max(1.0, np.sqrt(white_squared_norm)) * 100
        )
        for first in range(0, len(branches), block_width):
            block = x[:, first : first + block_width]
            keep = informative[first : first + block_width]
            if not optimum_increments:
                block[:, keep] /= norms[first : first + block_width][keep]
            block[:, ~keep] = 0
        matrices.append(x)
        responses.append(y)
    return matrices, responses, branches


def _loss_gradient(matrices, responses, coefficients):
    residuals = [
        x @ coefficients[:, j] - y
        for j, (x, y) in enumerate(zip(matrices, responses, strict=True))
    ]
    loss = 0.5 * sum(float(r @ r) for r in residuals)
    gradient = np.column_stack(
        [x.T @ r for x, r in zip(matrices, residuals, strict=True)]
    )
    return loss, gradient


def _proximal_step(
    matrices, responses, coefficients, strength, step, *, loss, gradient
):
    for _ in range(40):
        trial = coefficients - step * gradient
        norms = np.linalg.norm(trial, axis=1)
        multiplier = np.maximum(
            0, 1 - step * strength / np.maximum(norms, np.finfo(float).tiny)
        )
        trial *= multiplier[:, None]
        delta = trial - coefficients
        trial_loss, trial_gradient = _loss_gradient(matrices, responses, trial)
        bound = (
            loss
            + float(np.sum(gradient * delta))
            + float(np.sum(delta**2)) / (2 * step)
        )
        if trial_loss <= bound + 1e-12 * max(1, loss):
            return trial, trial_loss, trial_gradient, step
        step *= 0.5
    raise ValueError("Group-lasso backtracking could not verify its quadratic bound.")


def _kkt_residual(coefficients, gradient, strength):
    norms = np.linalg.norm(coefficients, axis=1)
    active = norms > 0
    residual = np.maximum(0, np.linalg.norm(gradient, axis=1) - strength)
    if np.any(active):
        residual[active] = np.linalg.norm(
            gradient[active] + strength * coefficients[active] / norms[active, None],
            axis=1,
        )
    return float(np.max(residual))


def _project_block(tree, branches, mask, factor, intercept):
    white = factor.apply(_interval_design(tree, branches)[mask])
    squared = float(np.sum(white * white))
    white -= intercept[:, None] * (intercept @ white)[None, :]
    return white, squared


def _stream_candidates(data, null_fit, branches, count, memory_limit):
    """Score *every* branch, then rebuild only selected columns for the path."""
    n, p = data.values.shape
    # Retained trait matrices, per-branch scores, projected response and
    # temporary design/rotation buffers (including the internal nodes).
    reserved = 8 * (n * (p * (count + 1) + 8) + len(branches) * (p + 4))
    cost = 8 * (4 * n + len(data.tree.branch_ids))
    width = min(_SCREEN_BLOCK_COLUMNS, (memory_limit - reserved) // cost)
    if width < 1:
        raise ValueError(
            f"Group-lasso screening needs approximately {reserved + cost} bytes; increase --search-memory-mb or reduce the input."
        )
    scores = np.empty((len(branches), p))
    responses, thresholds = [], []
    for trait, fit in enumerate(null_fit["fits"]):
        mask, factor = _screen_factor(data, trait, fit)
        white = factor.apply(
            np.column_stack((np.ones(mask.sum()), data.values[mask, trait]))
        )
        intercept = white[:, 0] / np.linalg.norm(white[:, 0])
        y = white[:, 1] - intercept * (intercept @ white[:, 1])
        responses.append(y)
        norms = np.empty(len(branches))
        squared = 0.0
        for first in range(0, len(branches), width):
            chunk = slice(first, first + width)
            block, total = _project_block(
                data.tree, branches[chunk], mask, factor, intercept
            )
            squared += total
            norms[chunk] = np.linalg.norm(block, axis=0)
            # Normalize before taking the dot product, as in the dense path.
            np.divide(block, norms[chunk], out=block, where=norms[chunk] > 0)
            scores[chunk, trait] = block.T @ y
            del block
        threshold = np.finfo(float).eps * max(1.0, np.sqrt(squared)) * 100
        thresholds.append(threshold)
        scores[norms <= threshold, trait] = 0
    correlation = np.linalg.norm(scores, axis=1)
    preliminary = np.argsort(-correlation, kind="stable")[:count]
    selected = tuple(branches[j] for j in preliminary)
    matrices = []
    for trait, fit in enumerate(null_fit["fits"]):
        mask, factor = _screen_factor(data, trait, fit)
        intercept = factor.apply(np.ones(mask.sum()))
        intercept /= np.linalg.norm(intercept)
        x = np.empty((mask.sum(), count), order="F")
        for first in range(0, count, width):
            chunk = slice(first, first + width)
            block, _ = _project_block(
                data.tree, selected[chunk], mask, factor, intercept
            )
            norms = np.linalg.norm(block, axis=0)
            keep = norms > thresholds[trait]
            np.divide(block, norms, out=block, where=keep)
            block[:, ~keep] = 0
            x[:, chunk] = block
            del block
        matrices.append(x)
    return matrices, responses, correlation, preliminary


def _screen_candidates(data, null_fit, branches, count, memory_limit):
    n, p = data.values.shape
    if len(branches) > count and (
        len(branches) > 2 * _SCREEN_BLOCK_COLUMNS
        or 8 * n * len(branches) * (p + 4) > memory_limit
    ):
        return _stream_candidates(data, null_fit, branches, count, memory_limit)
    matrices, responses, _ = _whitened_matrices(data, null_fit, memory_limit)
    gradients = np.column_stack(
        [x.T @ y for x, y in zip(matrices, responses, strict=True)]
    )
    correlation = np.linalg.norm(gradients, axis=1)
    preliminary = np.argsort(-correlation, kind="stable")[:count]
    return [x[:, preliminary] for x in matrices], responses, correlation, preliminary


def group_lasso_screen(
    data, null_fit, *, pool_size=24, iterations=150, paths=6, memory_limit=512 * 1024**2
):
    if pool_size < 1 or iterations < 1 or paths < 1 or memory_limit < 1:
        raise ValueError("Native screening budgets must be positive.")
    branches = tuple(sorted(set(data.tree.branch_ids) - {0}))
    preliminary_count = min(len(branches), max(64, 4 * pool_size))
    matrices, responses, correlation, preliminary = _screen_candidates(
        data, null_fit, branches, preliminary_count, memory_limit
    )
    coefficients = np.zeros((preliminary_count, len(responses)))
    loss, gradient = _loss_gradient(matrices, responses, coefficients)
    maximum = float(np.max(correlation))
    magnitudes = np.zeros(preliminary_count)
    records = []
    step = 1 / max(1, preliminary_count)
    for fraction in np.geomspace(0.95, 0.02, paths):
        strength = maximum * fraction
        residual = 0.0
        for _iteration in range(iterations):
            coefficients, loss, gradient, step = _proximal_step(
                matrices,
                responses,
                coefficients,
                strength,
                step,
                loss=loss,
                gradient=gradient,
            )
            residual = _kkt_residual(coefficients, gradient, strength)
            if residual <= 1e-5 * max(1, maximum):
                break
            step *= 1.05
        magnitudes = np.maximum(magnitudes, np.linalg.norm(coefficients, axis=1))
        records.append(
            {
                "relative_strength": float(fraction),
                "strength": strength,
                "iterations": _iteration + 1,
                "kkt_residual": residual,
                "converged": residual <= 1e-5 * max(1, maximum),
            }
        )
    ranked = sorted(
        range(preliminary_count),
        key=lambda j: (
            -magnitudes[j],
            -correlation[preliminary[j]],
            branches[preliminary[j]],
        ),
    )
    pool = [branches[preliminary[j]] for j in ranked[:pool_size]]
    return pool, {
        "method": "null_whitened_group_lasso",
        "total_branches": len(branches),
        "preliminary_branches": preliminary_count,
        "pool_size": len(pool),
        "pool": pool,
        "path": records,
        "all_paths_converged": all(record["converged"] for record in records),
        "candidate_generation_only": True,
    }

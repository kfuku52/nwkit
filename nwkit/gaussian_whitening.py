"""Square-root Gaussian elimination for many right-hand sides on one tree.

The rotations whiten observed tips without forming their covariance matrix.
They can be reused for observations and mean-design columns at fixed covariance.
The root has known mean zero and an explicitly supplied variance (zero is fixed).
"""

import math
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from nwkit._kernels import rotate, scale_observed_rows, whitening_coefficients
from nwkit.compiled_tree import CompiledTree


def _vector(values, size, label, *, nonnegative=False):
    result = np.asarray(values, dtype=float)
    if result.shape != (size,) or not np.isfinite(result).all():
        raise ValueError(f"{label} must contain {size} finite values.")
    if nonnegative and np.any(result < 0):
        raise ValueError(f"{label} must be nonnegative.")
    return result


@dataclass(frozen=True)
class _WhiteningBatch:
    destinations: np.ndarray
    first: np.ndarray
    second: np.ndarray
    cosine: np.ndarray
    sine: np.ndarray
    residual_rows: np.ndarray
    scales: np.ndarray


@lru_cache(maxsize=16)
def _whitening_structure(children, postorder, parents, observed):
    """Cache topology only; covariance-dependent rotations are always rebuilt.

    Keys contain immutable topology and the ordered observation mask, never tree
    objects or numeric covariance values. The bounded cache retains no trait data.
    """
    heights = [0] * len(children)
    active = set(observed)
    steps = []
    levels = set()
    row = 0
    for index in postorder:
        if index:
            parent = parents[index]
            heights[parent] = max(heights[parent], heights[index] + 1)
        sources = [child for child in children[index] if child in active]
        if not sources:
            continue
        active.add(index)
        paired = len(sources) == 2
        step = (index, sources[0], sources[-1], row if paired else -1)
        steps.append(step)
        levels.add(heights[index])
        row += paired
    # One native traversal can process dependent rotations in postorder.
    # Keep the level count for the existing SHIFT memory-blocking policy.
    columns = tuple(
        np.array(column, dtype=np.intp) for column in zip(*steps, strict=True)
    )
    for column in columns:
        column.flags.writeable = False
    return columns, len(levels), row


@dataclass(frozen=True)
class WhiteningPlan:
    """Validated elimination order shared across covariance trials of one fit."""

    num_nodes: int
    observed_indices: tuple[int, ...]
    observed_nodes: np.ndarray
    structure: tuple[np.ndarray, ...]
    num_levels: int

    @classmethod
    def prepare(cls, compiled: CompiledTree, observed_indices):
        n = len(compiled.nodes)
        if any(len(children) > 2 for children in compiled.children):
            raise ValueError(
                "Square-root tree whitening currently requires at most two children per node."
            )
        indices = tuple(observed_indices)
        if not indices or len(set(indices)) != len(indices):
            raise ValueError("Whitening needs distinct observed tips.")
        leaf_indices = set(compiled.leaf_indices)
        if any(index not in leaf_indices or index == 0 for index in indices):
            raise ValueError("Whitening observations must be non-root tip indices.")
        structure, num_levels, rows = _whitening_structure(
            compiled.children, compiled.postorder, compiled.parents, indices
        )
        if rows != len(indices) - 1:
            raise ValueError("Invalid Gaussian elimination order.")
        observed_nodes = np.asarray(indices, dtype=np.intp)
        observed_nodes.flags.writeable = False
        return cls(n, indices, observed_nodes, structure, num_levels)

    def factor(self, slopes, innovations, errors=None, *, root_variance=0.0):
        n, indices = self.num_nodes, self.observed_indices
        slopes = _vector(slopes, n, "Transition slopes")
        innovations = _vector(innovations, n, "Innovation variances", nonnegative=True)
        errors = _vector(
            np.zeros(len(indices)) if errors is None else errors,
            len(indices),
            "Observation variances",
            nonnegative=True,
        )
        root_variance = float(root_variance)
        if not math.isfinite(root_variance) or root_variance < 0:
            raise ValueError("Root variance must be finite and nonnegative.")
        observed_nodes = self.observed_nodes
        terminal = innovations[observed_nodes]
        with np.errstate(over="ignore"):
            variances = terminal + errors
        if np.any(variances <= 0):
            raise ValueError("Whitening requires positive observed terminal variances.")
        deviations = np.sqrt(variances)
        log_variances = np.log(variances)
        overflow = np.isinf(variances)
        if overflow.any():
            # The standard deviation and log variance remain representable.
            large_deviations = np.hypot(
                np.sqrt(terminal[overflow]), np.sqrt(errors[overflow])
            )
            deviations[overflow] = large_deviations
            log_variances[overflow] = 2 * np.log(large_deviations)
        leaf_scales = 1 / deviations
        precision_roots = np.zeros(n)
        precision_roots[observed_nodes] = slopes[observed_nodes] * leaf_scales
        destinations, first, second, residual_rows = self.structure
        cosines, sines, scales, logdet = whitening_coefficients(
            destinations,
            first,
            second,
            residual_rows,
            precision_roots,
            slopes,
            innovations,
            root_variance,
            float(log_variances.sum()),
        )
        if not math.isfinite(logdet):
            raise ValueError("Invalid or unrepresentable Gaussian elimination.")
        batch = _WhiteningBatch(
            destinations, first, second, cosines, sines, residual_rows, scales
        )
        return TreeWhitening(
            n, indices, leaf_scales, (batch,), logdet, self.num_levels, observed_nodes
        )


@dataclass(frozen=True)
class TreeWhitening:
    """A covariance factor with O(nodes) storage and O(nodes * columns) apply."""

    num_nodes: int
    observed_indices: tuple[int, ...]
    leaf_scales: np.ndarray
    batches: tuple[_WhiteningBatch, ...]
    log_determinant: float
    num_levels: int = 1
    _observed_nodes: np.ndarray | None = None

    @classmethod
    def build(
        cls,
        compiled: CompiledTree,
        observed_indices,
        slopes,
        innovations,
        errors=None,
        *,
        root_variance=0.0,
    ):
        plan = WhiteningPlan.prepare(compiled, observed_indices)
        return plan.factor(slopes, innovations, errors, root_variance=root_variance)

    def apply(self, values):
        matrix = np.asarray(values, dtype=float)
        vector = matrix.ndim == 1
        if vector:
            matrix = matrix[:, None]
        if matrix.ndim != 2 or matrix.shape[0] != len(self.observed_indices):
            raise ValueError("Whitening rows must match the observed-tip order.")
        if not np.isfinite(matrix).all():
            raise ValueError("Whitening requires finite values.")
        state = np.zeros((self.num_nodes, matrix.shape[1]))
        rows = self._observed_nodes
        if rows is None:
            rows = np.asarray(self.observed_indices, dtype=np.intp)
        scale_observed_rows(rows, self.leaf_scales, matrix, state)
        result = np.empty_like(matrix)
        for batch in self.batches:
            rotate(
                state,
                result,
                batch.destinations,
                batch.first,
                batch.second,
                batch.residual_rows,
                batch.cosine,
                batch.sine,
                batch.scales,
            )
        result[-1] = state[0]
        if not np.isfinite(result).all():
            raise ValueError("Gaussian whitening overflow; rescale the inputs.")
        return result[:, 0] if vector else result


def _normalize_mean_design(design):
    with np.errstate(over="ignore", under="ignore"):
        norms = np.linalg.norm(design, axis=0)
    # Squaring can overflow or underflow before the column norm does.
    affected = (norms < math.sqrt(np.finfo(float).tiny)) | ~np.isfinite(norms)
    if affected.any():
        norms[affected] = np.hypot.reduce(design[:, affected], axis=0, initial=0.0)
    if np.any(norms == 0) or not np.isfinite(norms).all():
        raise ValueError("The observed mean design is rank deficient.")
    return design / norms, norms


def _tree_mean_fit(factor, values, design):
    """Rank-checked mean fit shared by OU shifts and PGLS parameter search."""
    y, x = np.asarray(values, dtype=float), np.asarray(design, dtype=float)
    if x.ndim != 2 or y.shape != (len(x),) or not 0 < x.shape[1] < len(y):
        raise ValueError(
            "GLS needs a mean design with positive residual degrees of freedom."
        )
    whitened = factor.apply(np.column_stack((y, x)))
    response, predictors = whitened[:, 0], whitened[:, 1:]
    normalized, norms = _normalize_mean_design(predictors)
    q, r = np.linalg.qr(normalized)
    if np.linalg.matrix_rank(r) < x.shape[1]:
        raise ValueError("The observed mean design is rank deficient.")
    coefficients = np.linalg.solve(r, q.T @ response) / norms
    residual = response - predictors @ coefficients
    quadratic = float(residual @ residual)
    return coefficients, quadratic, r, norms


def tree_scale_objective(factor, values, design, variance_bounds, *, reml):
    """Profile a single Gaussian variance on a unit-scale tree covariance."""
    _, quadratic, r, norms = _tree_mean_fit(factor, values, design)
    count = len(values) - (len(r) if reml else 0)
    lower, upper = variance_bounds
    variance = min(max(quadratic / count, lower), upper)
    determinant = factor.log_determinant
    if reml:
        # Restore column norms before taking log|X' V^-1 X|. Scaling V by
        # the fitted variance contributes n-p log terms instead of n.
        determinant += 2 * (np.log(np.abs(np.diag(r))).sum() + np.log(norms).sum())
    return 0.5 * (
        count * (math.log(2 * math.pi) + math.log(variance))
        + determinant
        + quadratic / variance
    )


def tree_gls(factor: TreeWhitening, values, design):
    """Profile ordinary ML mean coefficients with rank-checked QR."""
    coefficients, quadratic, r, norms = _tree_mean_fit(factor, values, design)
    log_likelihood = -0.5 * (
        len(values) * math.log(2 * math.pi) + factor.log_determinant + quadratic
    )
    inverse = np.linalg.solve(r, np.eye(len(r))) / norms[:, None]
    return coefficients, log_likelihood, quadratic, inverse @ inverse.T

"""Brownian fits and conditional stem increments for regress-scan."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import solve_triangular

from nwkit.clade_index import CladeIndex
from nwkit.ordinary_regression import (
    _validate_ordinary_tree,
    build_phylogenetic_covariance,
)
from nwkit.regress import MAX_DENSE_GAUSSIAN_OBSERVATIONS


class ForegroundTree:
    """Canonical tip and edge orders shared by observed and simulated labels."""

    def __init__(self, tree):
        _validate_ordinary_tree(tree, "original")
        if not tree.is_root or any(
            len(node.children) != 2 for node in tree.traverse() if not node.is_leaf
        ):
            raise ValueError("regress-scan requires a rooted bifurcating tree.")
        if sum(1 for _ in tree.leaves()) > MAX_DENSE_GAUSSIAN_OBSERVATIONS:
            raise ValueError(
                f"Dense Brownian scans support at most {MAX_DENSE_GAUSSIAN_OBSERVATIONS} tips."
            )
        self.tree = tree
        self.index = CladeIndex(tree)
        self.names = self.index.names
        self.tolerance = 64 * len(self.names) * np.finfo(float).eps
        # Every proper submask is smaller. This gives a deterministic bottom-up
        # order even if the input uses a different ordering of sisters.
        self.nodes = sorted(
            (node for node in tree.traverse() if not node.is_root),
            key=self.index.mask_by_node.__getitem__,
        )
        positions = {node: i for i, node in enumerate(self.nodes)}
        self.tips = np.empty(len(self.names), dtype=int)
        self.merges = []
        for i, node in enumerate(self.nodes):
            if node.is_leaf:
                self.tips[self.index.mask_by_node[node].bit_length() - 1] = i
            else:
                a, b = node.children
                self.merges.append((i, positions[a], positions[b]))

    def maximal(self, labels, *, count=None):
        """One row per labeling. The mixed root never contributes a stem."""
        pure = np.zeros((len(labels), len(self.nodes)), dtype=bool)
        pure[:, self.tips] = labels
        for parent, a, b in self.merges:
            both = pure[:, a] & pure[:, b]
            pure[:, parent] = both
            pure[:, a] &= ~both
            pure[:, b] &= ~both
        if count is not None and np.any(pure.sum(axis=1) != count):
            raise ArithmeticError(
                "A conditional draw changed the foreground clade count."
            )
        return np.nonzero(pure)[1].reshape(len(labels), -1)

    def indicators(self):
        columns = np.empty((len(self.names), len(self.nodes)))
        columns[:, self.tips] = np.eye(len(self.names))
        for parent, a, b in self.merges:
            columns[:, parent] = columns[:, a] + columns[:, b]
        return columns


def _center(values):
    # The model always contains an intercept. Work in relative units even when
    # a column is very small or a large displacement obscures its variation.
    centers = values.max(axis=0) / 2 + values.min(axis=0) / 2
    differences = values - centers
    units = np.abs(differences).max(axis=0)
    return differences / np.where(units == 0, 1, units), units


@dataclass(frozen=True)
class Fit:
    """Rows are effects or increments, columns are responses."""

    estimate: np.ndarray
    scale: np.ndarray
    score: np.ndarray
    df: int

    def original_units(self, units):
        estimates = self.estimate * units
        scales = self.scale * units
        if not (
            np.isfinite(estimates).all()
            and np.isfinite(scales).all()
            and (scales > 0).all()
        ):
            raise ValueError(
                "Non-finite estimate or vanishing scale in original response units."
            )
        return Fit(estimates, scales, self.score, self.df)


def _fit_label(context, index):
    if isinstance(context, str):
        return context
    return f"Conditional draw {context[index]}"


@dataclass(frozen=True)
class JointFactors:
    """Thin SVD basis and the rescaled right-hand factor of the pseudoinverse."""

    basis: np.ndarray
    inverse: np.ndarray
    scales: np.ndarray
    tolerance: float

    def expand(self, *, retain=False):
        # Keep the same product and evaluation order on every cache hit.
        weights = self.inverse @ self.basis.swapaxes(-2, -1)
        return ScanDesign(
            weights, self.scales, self.basis, self.tolerance, self if retain else None
        )


@dataclass(frozen=True)
class ScanDesign:
    """One design or a block of designs along a leading draw axis."""

    weights: np.ndarray
    scales: np.ndarray
    basis: np.ndarray | None
    tolerance: float
    factors: JointFactors | None = None

    def fit(self, y, context, *, responses=None, y_norms=None):
        """Refit the appropriate residual variance for each column."""
        df = y.shape[0]
        residuals = y
        if self.basis is not None:
            residuals = y - self.basis @ (self.basis.swapaxes(-2, -1) @ y)
            df -= self.basis.shape[-1]
        norms = np.linalg.norm(residuals, axis=-2)
        if y_norms is None:
            y_norms = np.linalg.norm(y, axis=0)
        failed = (norms <= self.tolerance * y_norms) | ~np.isfinite(norms)
        if np.any(failed):
            index = np.argwhere(failed)[0]
            i = index[-1]
            label = _fit_label(context, index[0])
            column = (
                f"response {responses[i]!r}"
                if responses is not None
                else f"column {i + 1}"
            )
            raise ValueError(
                f"{label}, {column}: zero or non-finite residual variance."
            )
        estimates = self.weights @ y
        scales = self.scales[..., None] * (norms[..., None, :] / np.sqrt(df))
        scores = estimates / scales
        if not np.isfinite(scores).all():
            label = _fit_label(context, np.argwhere(~np.isfinite(scores))[0, 0])
            raise ArithmeticError(f"{label}: non-finite studentized score.")
        return Fit(estimates, scales, scores, df)


class BrownianScan:
    """Work in orthonormal residual coordinates after whitening out nuisance."""

    def __init__(self, forest, responses, y, covariates):
        n = len(forest.names)
        p = covariates.shape[1] + 1
        if n <= p + 1:
            raise ValueError(
                "Pooled PGLS requires positive residual degrees of freedom."
            )
        self.tolerance = forest.tolerance
        covariance = build_phylogenetic_covariance(forest.tree, forest.names)
        height = np.diag(covariance).max()
        if not (np.isfinite(height) and height > 0):
            raise ValueError("Expected finite positive Brownian tip variances.")
        self.lengths = np.array([node.dist for node in forest.nodes]) / height
        lower = np.linalg.cholesky(covariance / height)

        def whiten(values):
            return solve_triangular(lower, values, lower=True)

        x = whiten(np.column_stack((np.ones(n), _center(covariates)[0])))
        norms = np.linalg.norm(x, axis=0)
        x /= np.where(norms == 0, 1, norms)
        if np.linalg.svd(x, compute_uv=False)[-1] <= self.tolerance:
            raise ValueError("Rank-deficient intercept, covariates or strata.")
        self.basis = np.linalg.qr(x, mode="complete")[0][:, p:]
        centered, self.units = _center(y)
        whitened = whiten(centered)
        self.y = self.basis.T @ whitened
        unavailable = np.linalg.norm(self.y, axis=0) <= (
            self.tolerance * np.linalg.norm(whitened, axis=0)
        )
        if np.any(unavailable):
            response = responses[np.flatnonzero(unavailable)[0]]
            raise ValueError(
                f"Response {response!r} is fully explained by the nuisance design."
            )
        indicators = whiten(forest.indicators())
        self.indicators = self.basis.T @ indicators
        self.norms = np.linalg.norm(indicators, axis=0)

    def design(self, mode, edges, context):
        columns = np.moveaxis(self.indicators[:, edges], 0, -2)
        norms = self.norms[edges]
        if mode == "branch-change":
            # Cov(increment, y) = length * descendant indicator, per unit
            # rate. Projecting the indicator too includes nuisance uncertainty.
            lengths = self.lengths[edges]
            learned = lengths * np.sum(columns**2, axis=0)
            if (
                np.any(np.linalg.norm(columns, axis=0) <= self.tolerance * norms)
                or np.any(1 - learned <= self.tolerance)
                or np.any(lengths <= 0)
            ):
                raise ValueError(
                    f"{context}: unidentifiable stem or unresolved conditional variance."
                )
            return ScanDesign(
                lengths[:, None] * columns.T,
                np.sqrt(lengths * (1 - learned)),
                None,
                self.tolerance,
            )
        if mode == "pooled":
            columns = columns.sum(axis=1, keepdims=True)
            norms = np.array([norms.sum()])
        if columns.shape[-2] <= columns.shape[-1]:
            raise ValueError(
                f"{context}: positive residual degrees of freedom required."
            )
        # SVD of the joint residualized design. Reference the *unprojected*
        # column lengths so a covariate identical to an indicator fails closed.
        u, singular, vt = np.linalg.svd(
            columns / norms[..., None, :], full_matrices=False
        )
        deficient = singular[..., -1] <= self.tolerance * np.maximum(
            1, singular[..., 0]
        )
        if np.any(deficient):
            label = _fit_label(context, np.flatnonzero(deficient)[0])
            raise ValueError(f"{label}: rank-deficient foreground design.")
        inverse = (vt.swapaxes(-2, -1) / singular[..., None, :]) / norms[..., None]
        return JointFactors(
            u, inverse, np.linalg.norm(inverse, axis=-1), self.tolerance
        ).expand(retain=u.ndim == 3)

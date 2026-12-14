"""Small linear-algebra helpers for Gaussian covariance calculations."""

import math
from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.linalg import cho_solve
from scipy.sparse.linalg import SuperLU, splu


def center_response(response, design, *, excluded_columns=()):
    """Remove an explicit intercept offset without changing a no-intercept fit.

    Center before solving or taking numerical derivatives: subtracting a large
    fitted intercept afterwards loses useful precision. An uncertain predictor
    cannot be used as the intercept in an errors-in-variables model.
    """
    response = np.asarray(response, dtype=float)
    offset = np.zeros(design.shape[1], dtype=float)
    for column in range(design.shape[1]):
        values = design[:, column]
        if (
            column not in excluded_columns
            and len(values)
            and values[0] != 0.0
            and np.all(values == values[0])
        ):
            mean = finite_mean(response)
            offset[column] = mean / float(values[0])
            return response - mean, offset
    return response, offset


def finite_mean(values):
    """Average finite values without overflowing their sum."""
    values = np.asarray(values, dtype=float)
    magnitude = float(np.max(np.abs(values), initial=0.0))
    if magnitude <= np.finfo(float).max / max(values.size, 1):
        return float(np.mean(values))
    _, exponent = math.frexp(magnitude)
    return math.ldexp(float(np.mean(np.ldexp(values, -exponent))), exponent)


def sample_standard_errors(samples):
    """Column-wise sample standard deviations across the floating-point range."""
    size = np.max(np.abs(samples), axis=0)
    _, exponents = np.frexp(size)
    exponents = np.where(np.abs(exponents) > 450, exponents, 0)
    if not np.any(exponents):
        return np.std(samples, axis=0, ddof=1)
    with np.errstate(under="ignore"):
        working = np.ldexp(samples, -exponents)
        return np.ldexp(np.std(working, axis=0, ddof=1), exponents)


def symmetric_average(matrix: np.ndarray) -> np.ndarray:
    """Average transposed entries across the finite floating-point range."""
    try:
        with np.errstate(over="raise"):
            return 0.5 * (matrix + matrix.T)
    except FloatingPointError:
        with np.errstate(over="ignore"):
            averaged = 0.5 * (matrix + matrix.T)
        large = np.isinf(averaged)
        averaged[large] = 0.5 * matrix[large] + 0.5 * matrix.T[large]
        return averaged


def scale_covariance_by_slope(covariance, slope):
    """Multiply by a squared slope without overflowing the slope alone."""
    mantissa, exponent = math.frexp(float(slope))
    if abs(exponent) < 500:
        return (slope * slope) * covariance
    mantissas, exponents = np.frexp(covariance)
    return np.ldexp(mantissas * (mantissa * mantissa), exponents + 2 * exponent)


def residual_variance_scale(response, residual, sampling_diagonal):
    """Choose variance bounds in residual units, independent of a fitted mean."""
    sampling_scale = finite_mean(sampling_diagonal)
    residual_scale = float(np.mean(np.square(residual)))
    # The floor follows response units and only affects a numerically exact
    # fit. The response passed here has already had its intercept removed.
    return max(
        residual_scale,
        sampling_scale,
        np.finfo(float).eps * float(np.mean(np.square(response))),
        # For an exactly constant response with no sampling error, the ML
        # optimum is zero. Keep the limiting covariance invertible; callers
        # explicitly report the resulting variance-boundary warning.
        math.sqrt(np.finfo(float).tiny),
    )


@dataclass(frozen=True)
class DiagonalLowRankFactor:
    """Factorization of ``diag(diagonal) + low_rank @ low_rank.T``."""

    diagonal: np.ndarray
    low_rank: np.ndarray
    woodbury_cholesky: np.ndarray


@dataclass(frozen=True)
class GroupedDiagonalLowRankFactor:
    """Diagonal covariance with disjoint group and general low-rank updates."""

    diagonal: np.ndarray
    group_index: np.ndarray
    group_loading: np.ndarray
    group_denominator: np.ndarray
    group_exponents: np.ndarray | None
    group_inverse_loading: np.ndarray | None
    group_anchor: np.ndarray | None
    low_rank: np.ndarray
    base_inverse_low_rank: np.ndarray
    woodbury_cholesky: np.ndarray


@dataclass(frozen=True)
class DiagonalLowRankCovariance:
    """Unmaterialized diagonal-plus-low-rank covariance."""

    diagonal: np.ndarray
    low_rank: np.ndarray | sparse.spmatrix


@dataclass(frozen=True)
class DiagonalSparsePrecisionCovariance:
    """Unmaterialized ``diag(d) + L @ Q^-1 @ L.T`` covariance."""

    diagonal: np.ndarray
    loading: sparse.csr_matrix
    precision: sparse.csc_matrix
    marginal_diagonal: np.ndarray | None = None
    grouped_marginal_diagonal: np.ndarray | None = None


@dataclass(frozen=True)
class SparseDiagonalLowRankFactor:
    """Sparse Woodbury factor for ``diag(d) + U @ U.T``."""

    diagonal: np.ndarray
    low_rank: sparse.csr_matrix
    weighted_loading: sparse.csr_matrix
    woodbury_factor: SuperLU
    logdet: float


@dataclass(frozen=True)
class SparseCovarianceFactor:
    """Direct sparse factor for ``diag(d) + U @ U.T``.

    This orientation avoids forming the latent-space Woodbury matrix when a
    sparse loading has at least as many columns as observation rows.
    """

    diagonal: np.ndarray
    low_rank: sparse.csr_matrix
    covariance_factor: SuperLU
    logdet: float


@dataclass(frozen=True)
class DiagonalSparsePrecisionFactor:
    """Factor for ``diag(d) + L @ Q^-1 @ L.T`` with sparse ``L`` and ``Q``."""

    diagonal: np.ndarray
    loading: sparse.csr_matrix
    weighted_loading: sparse.csr_matrix | None
    prior_precision: sparse.csc_matrix
    prior_precision_factor: sparse.csr_matrix
    posterior_factor: SuperLU
    prior_factor: SuperLU
    logdet: float


def effective_likelihood_settings(
    n_observations,
    num_parameters,
    reml,
    likelihood_observations=None,
    likelihood_logdet_offset=0.0,
):
    """Validate the observation count of a normalized Gaussian likelihood."""
    if likelihood_observations is None:
        likelihood_observations = n_observations
    likelihood_observations = float(likelihood_observations)
    if likelihood_observations != n_observations:
        raise ValueError(
            "Gaussian likelihood requires the actual observation count; "
            "event-average estimation must use separate estimating equations."
        )
    if (
        not math.isfinite(likelihood_observations)
        or likelihood_observations <= 0.0
        or likelihood_observations > n_observations
    ):
        raise ValueError(
            "likelihood_observations must be positive and no larger than the "
            "number of observations."
        )
    if reml and likelihood_observations <= num_parameters:
        raise ValueError(
            "REML requires more effective likelihood observations than fixed-effect "
            "parameters."
        )
    likelihood_logdet_offset = float(likelihood_logdet_offset)
    if not math.isfinite(likelihood_logdet_offset):
        raise ValueError("likelihood_logdet_offset must be finite.")
    effective_count = (
        likelihood_observations - num_parameters if reml else likelihood_observations
    )
    return (
        effective_count,
        likelihood_observations / n_observations,
        likelihood_logdet_offset,
    )


@dataclass(frozen=True)
class NestedLowRankFactor:
    """A factored base covariance followed by one dense low-rank update."""

    base_factor: object
    low_rank: np.ndarray
    base_inverse_low_rank: np.ndarray
    woodbury_cholesky: np.ndarray


@dataclass(frozen=True)
class ScaledCovarianceFactor:
    """Covariance in power-of-two working units and its trait-unit exponent."""

    factor: (
        np.ndarray
        | DiagonalLowRankFactor
        | GroupedDiagonalLowRankFactor
        | SparseDiagonalLowRankFactor
        | SparseCovarianceFactor
        | DiagonalSparsePrecisionFactor
    )
    exponent: int
    dimension: int


def regression_total_quadratic(factor, response, *, intercept=False):
    """Compute a GLS null-model quadratic in the covariance's working units."""
    if isinstance(factor, ScaledCovarianceFactor):
        response = np.ldexp(response, -factor.exponent)
        factor = factor.factor
    if intercept:
        null_design = np.ones((len(response), 1))
        inverse_null = solve_factor(factor, null_design)
        null_beta = np.linalg.solve(
            null_design.T @ inverse_null,
            null_design.T @ solve_factor(factor, response),
        )
        response = response - null_design @ null_beta
    return float(response @ solve_factor(factor, response))


def _rescale_covariance_loading(loading, exponent):
    if sparse.issparse(loading):
        result = loading.copy()
        result.data = np.ldexp(result.data, exponent)
        return result
    return np.ldexp(loading, exponent)


def _rescale_optional_variances(values, exponent):
    return None if values is None else np.ldexp(values, 2 * exponent)


def rescale_gaussian_covariance(covariance, exponent):
    """Change trait units while retaining the covariance representation."""
    if isinstance(covariance, DiagonalSparsePrecisionCovariance):
        return DiagonalSparsePrecisionCovariance(
            np.ldexp(covariance.diagonal, 2 * exponent),
            _rescale_covariance_loading(covariance.loading, exponent),
            covariance.precision,
            _rescale_optional_variances(covariance.marginal_diagonal, exponent),
            _rescale_optional_variances(covariance.grouped_marginal_diagonal, exponent),
        )
    if isinstance(covariance, DiagonalLowRankCovariance):
        return DiagonalLowRankCovariance(
            np.ldexp(covariance.diagonal, 2 * exponent),
            _rescale_covariance_loading(covariance.low_rank, exponent),
        )
    return np.ldexp(covariance, 2 * exponent)


def gaussian_response_units(response, sampling_diagonal):
    """Normalize extreme response and sampling scales before fitting."""
    response_size = float(np.max(np.abs(response), initial=0.0))
    sampling_size = math.sqrt(float(np.max(sampling_diagonal, initial=0.0)))
    exponent = math.frexp(max(response_size, sampling_size))[1]
    if -250 <= exponent <= 250:
        return response, sampling_diagonal, 0
    return (
        np.ldexp(response, -exponent),
        np.ldexp(sampling_diagonal, -2 * exponent),
        exponent,
    )


def restore_gaussian_response_units(fit, exponent, effective_likelihood_count):
    """Restore model estimates and the likelihood Jacobian in original units."""
    if exponent == 0:
        return fit
    log_variance_shift = 2 * exponent * math.log(2.0)
    try:
        with np.errstate(over="raise", under="ignore"):
            fit["beta"] = np.ldexp(fit["beta"], exponent)
            fit["beta_covariance"] = np.ldexp(fit["beta_covariance"], 2 * exponent)
            fit["residual"] = np.ldexp(fit["residual"], exponent)
            fit["inverse_residual"] = np.ldexp(fit["inverse_residual"], -exponent)
            fit["covariance"] = rescale_gaussian_covariance(fit["covariance"], exponent)
            fit["component_variances"] = {
                name: math.ldexp(value, 2 * exponent)
                for name, value in fit["component_variances"].items()
            }
            fit["lower_variance"] = np.ldexp(fit["lower_variance"], 2 * exponent)
    except (FloatingPointError, OverflowError) as exc:
        raise ValueError(
            "Gaussian regression estimates exceed the range of the response units."
        ) from exc
    fit["cholesky"] = ScaledCovarianceFactor(
        fit["cholesky"], exponent, len(fit["residual"])
    )
    # Search bounds can extend past representable covariance in trait units.
    with np.errstate(over="ignore", under="ignore"):
        fit["upper_variance"] = min(
            np.finfo(float).max, np.ldexp(fit["upper_variance"], 2 * exponent)
        )
    fit["log_variances"] = fit["log_variances"] + log_variance_shift
    fit["objective"] += 0.5 * effective_likelihood_count * log_variance_shift
    return fit


def _positive_diagonal(values: np.ndarray) -> np.ndarray:
    diagonal = np.asarray(values, dtype=float)
    if diagonal.ndim != 1 or not np.all((diagonal > 0.0) & np.isfinite(diagonal)):
        raise np.linalg.LinAlgError("Covariance diagonal is not positive.")
    return diagonal


def _factor_sparse_lu(matrix, label: str) -> SuperLU:
    solver, _ = _factor_sparse_lu_with_pivots(matrix, label)
    return solver


def _symmetric_sparse_factor_input(matrix, label):
    with np.errstate(over="ignore"):
        difference = matrix - matrix.T
    if not difference.nnz:
        return matrix
    scale = float(np.max(np.abs(matrix.data), initial=0.0))
    relative_asymmetry = float(np.max(np.abs(difference.data))) / scale
    tolerance = np.finfo(float).eps * matrix.shape[0] * 100.0
    if relative_asymmetry > tolerance:
        raise np.linalg.LinAlgError("{} is not symmetric.".format(label))
    # Average the two triangles identically without doubling the diagonal.
    symmetric = (matrix * 0.5 + matrix.T * 0.5).tocsc()
    symmetric.setdiag(matrix.diagonal())
    return symmetric


def _factor_sparse_lu_with_pivots(matrix, label: str) -> tuple[SuperLU, np.ndarray]:
    """Factor an expected symmetric positive-definite sparse matrix.

    SuperLU raises RuntimeError for a singular trial covariance. Optimizers
    must be able to reject that proposal just like a failed Cholesky factor,
    without catching unrelated backend errors or adding covariance jitter.
    A symmetric ordering with diagonal pivoting disabled also preserves the
    positive-pivot test: general row pivoting can otherwise make a rounded,
    indefinite covariance look invertible.
    """
    matrix = sparse.csc_matrix(matrix, dtype=float)
    if matrix.shape[0] != matrix.shape[1] or matrix.shape[0] == 0:
        raise np.linalg.LinAlgError("{} must be non-empty and square.".format(label))
    if not np.isfinite(matrix.data).all():
        raise np.linalg.LinAlgError("{} contains non-finite values.".format(label))
    matrix = _symmetric_sparse_factor_input(matrix, label)
    if np.any(matrix.diagonal() <= 0.0):
        raise np.linalg.LinAlgError("{} is not positive definite.".format(label))
    try:
        solver = splu(
            matrix,
            permc_spec="MMD_AT_PLUS_A",
            diag_pivot_thresh=0.0,
            # Do not enable SuperLU equilibration: unequal row/column scaling
            # would break the symmetric-congruence inertia argument below.
            options={"SymmetricMode": True, "Equil": False},
        )
    except RuntimeError as exc:
        if "exactly singular" not in str(exc).lower():
            raise
        raise np.linalg.LinAlgError("{} is singular.".format(label)) from exc
    pivots = _sparse_lu_pivots(solver, label)
    return solver, pivots


def _sparse_lu_pivots(solver: SuperLU, label: str) -> np.ndarray:
    # Symmetric no-pivot elimination uses the same row and column ordering.
    # SuperLU may still row-pivot around a zero diagonal even when the threshold
    # is zero; accepting that factor would lose the inertia information and can
    # make an indefinite matrix appear to have only positive U pivots.
    if not np.array_equal(solver.perm_r, solver.perm_c):
        raise np.linalg.LinAlgError("{} is not positive definite.".format(label))
    pivots = np.asarray(solver.U.diagonal(), dtype=float)
    if np.any(pivots == 0.0) or not np.isfinite(pivots).all():
        raise np.linalg.LinAlgError("{} is singular.".format(label))
    if np.any(pivots < 0.0):
        raise np.linalg.LinAlgError("{} is not positive definite.".format(label))
    return pivots


def _sparse_lu_logdet(
    solver: SuperLU, label: str, pivots: np.ndarray | None = None
) -> float:
    if pivots is None:
        pivots = _sparse_lu_pivots(solver, label)
    return float(np.log(pivots).sum())


def is_diagonal(matrix: np.ndarray) -> bool:
    """Return whether a square matrix has exactly zero off-diagonal entries."""
    matrix = np.asarray(matrix)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        return False
    if matrix.dtype.kind in "biufc":
        if len(matrix) == 0:
            return True
        # Dense covariances usually fail immediately; retain that cheap exit.
        if np.any(matrix[0, 1:]):
            return False
        return bool(
            np.count_nonzero(matrix[1:]) == np.count_nonzero(np.diag(matrix)[1:])
        )
    # Do not inspect diagonal object truth values: the original contract only
    # evaluates off-diagonal entries, even for custom objects.
    for index, row in enumerate(matrix):
        if np.any(row[:index]) or np.any(row[index + 1 :]):
            return False
    return True


def validate_psd_covariance(matrix, label, *, clip_negative_diagonal=False):
    """Validate symmetry and nonnegative eigenvalues in covariance units."""
    matrix = np.asarray(matrix, dtype=float)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError("{} must be a square matrix.".format(label))
    if not np.isfinite(matrix).all():
        raise ValueError("{} must contain finite values.".format(label))
    relative_tolerance = np.finfo(float).eps * len(matrix) * 100.0
    if is_diagonal(matrix):
        diagonal = np.diag(matrix)
        magnitude = float(np.max(np.abs(diagonal), initial=0.0))
        _, exponent = math.frexp(magnitude)
        scaled_diagonal = np.ldexp(diagonal, -exponent)
        if float(np.min(scaled_diagonal, initial=0.0)) < -relative_tolerance:
            raise ValueError("{} must be positive semidefinite.".format(label))
        if clip_negative_diagonal:
            return np.diag(np.maximum(diagonal, 0.0))
        return matrix.copy()
    _, exponent = math.frexp(float(np.max(np.abs(matrix))))
    scaled = np.ldexp(matrix, -exponent)
    if float(np.max(np.abs(scaled - scaled.T))) > relative_tolerance:
        raise ValueError("{} must be symmetric.".format(label))
    symmetric = 0.5 * (scaled + scaled.T)
    if float(np.min(np.linalg.eigvalsh(symmetric))) < -relative_tolerance:
        raise ValueError("{} must be positive semidefinite.".format(label))
    restored = np.where(matrix == matrix.T, matrix, np.ldexp(symmetric, exponent))
    if clip_negative_diagonal:
        diagonal_indices = np.diag_indices(len(restored))
        restored[diagonal_indices] = np.maximum(restored[diagonal_indices], 0.0)
    return restored


def factor_covariance(covariance: np.ndarray) -> np.ndarray:
    """Factor a positive-definite covariance, preserving diagonal structure."""
    covariance = np.asarray(covariance, dtype=float)
    if is_diagonal(covariance):
        diagonal = np.diag(covariance)
        if np.any(diagonal <= 0.0):
            raise np.linalg.LinAlgError("Covariance is not positive definite.")
        return np.sqrt(diagonal)
    return np.linalg.cholesky(covariance)


def factor_diagonal_low_rank(
    diagonal: np.ndarray, low_rank: np.ndarray
) -> DiagonalLowRankFactor:
    """Factor a positive diagonal covariance plus a low-rank update."""
    diagonal = _positive_diagonal(diagonal)
    low_rank = np.asarray(low_rank, dtype=float)
    if low_rank.ndim != 2 or low_rank.shape[0] != len(diagonal):
        raise ValueError("Low-rank covariance factor has the wrong dimensions.")
    weighted = low_rank / diagonal[:, None]
    woodbury = np.eye(low_rank.shape[1]) + low_rank.T @ weighted
    return DiagonalLowRankFactor(
        diagonal=diagonal,
        low_rank=low_rank,
        woodbury_cholesky=np.linalg.cholesky(woodbury),
    )


def factor_diagonal_sparse_low_rank(
    diagonal: np.ndarray,
    low_rank: sparse.spmatrix,
    *,
    force_observation_space: bool = False,
) -> SparseDiagonalLowRankFactor | SparseCovarianceFactor:
    """Factor diagonal covariance plus a sparse latent loading."""
    diagonal = _positive_diagonal(diagonal)
    loading = sparse.csr_matrix(low_rank, dtype=float)
    if loading.shape[0] != len(diagonal) or not np.isfinite(loading.data).all():
        raise ValueError("Sparse low-rank covariance factor is malformed.")
    if force_observation_space or loading.shape[1] >= loading.shape[0]:
        covariance = (
            sparse.diags(diagonal, format="csc") + loading @ loading.T
        ).tocsc()
        return _factor_sparse_covariance(diagonal, loading, covariance)
    weighted = _inverse_diagonal_sparse_loading(loading, diagonal)
    woodbury = (
        sparse.eye(loading.shape[1], format="csc") + loading.T @ weighted
    ).tocsc()
    solver, pivots = _factor_sparse_lu_with_pivots(woodbury, "Sparse Woodbury matrix")
    logdet = float(np.log(diagonal).sum()) + _sparse_lu_logdet(
        solver, "Sparse Woodbury matrix", pivots
    )
    return SparseDiagonalLowRankFactor(diagonal, loading, weighted, solver, logdet)


def _factor_sparse_covariance(diagonal, loading, covariance):
    solver, pivots = _factor_sparse_lu_with_pivots(
        covariance, "Sparse covariance matrix"
    )
    logdet = _sparse_lu_logdet(solver, "Sparse covariance matrix", pivots)
    return SparseCovarianceFactor(diagonal, loading, solver, logdet)


def _inverse_diagonal_sparse_loading(loading, diagonal):
    # Dividing each stored entry directly avoids an overflowing reciprocal
    # of a subnormal variance when the weighted loading is still finite.
    rows = np.repeat(np.arange(loading.shape[0]), np.diff(loading.indptr))
    row_variance = diagonal[rows]
    with np.errstate(over="ignore"):
        inverse = 1.0 / row_variance
        finite = np.isfinite(inverse)
        data = np.empty_like(loading.data)
        np.multiply(loading.data, inverse, out=data, where=finite)
        np.divide(loading.data, row_variance, out=data, where=~finite)
    return sparse.csr_matrix(
        (data, loading.indices, loading.indptr), shape=loading.shape
    )


def _subnormal_weighted_loading(loading, diagonal):
    return loading if np.min(diagonal) < np.finfo(float).tiny else None


def factor_diagonal_sparse_precision_updates(
    diagonal: np.ndarray,
    updates: list[tuple[sparse.spmatrix, sparse.spmatrix, sparse.spmatrix]],
) -> DiagonalSparsePrecisionFactor:
    """Factor a positive diagonal plus sparse latent precision components.

    Each update is ``(loading, precision, precision_factor)`` and represents
    ``loading @ inv(precision) @ loading.T``.  The final element must satisfy
    ``precision_factor.T @ precision_factor == precision``; retaining it also
    permits exact structured Gaussian draws without a dense covariance.
    """
    diagonal = _positive_diagonal(diagonal)
    if not updates:
        raise ValueError("At least one sparse-precision update is required.")
    loadings = []
    precisions = []
    precision_factors = []
    for loading_value, precision_value, precision_factor_value in updates:
        loading, precision, precision_factor = _validated_sparse_precision_update(
            len(diagonal), loading_value, precision_value, precision_factor_value
        )
        loadings.append(loading)
        precisions.append(precision)
        precision_factors.append(precision_factor)
    loading = sparse.hstack(loadings, format="csr")
    prior_precision = sparse.block_diag(precisions, format="csc")
    prior_precision_factor = sparse.block_diag(precision_factors, format="csr")
    prior_factor, prior_pivots = _factor_sparse_lu_with_pivots(
        prior_precision, "Sparse prior precision"
    )
    weighted_loading = _inverse_diagonal_sparse_loading(loading, diagonal)
    posterior_precision = (prior_precision + loading.T @ weighted_loading).tocsc()
    posterior_factor, posterior_pivots = _factor_sparse_lu_with_pivots(
        posterior_precision, "Sparse posterior precision"
    )
    logdet = (
        float(np.log(diagonal).sum())
        + _sparse_lu_logdet(
            posterior_factor, "Sparse posterior precision", posterior_pivots
        )
        - _sparse_lu_logdet(prior_factor, "Sparse prior precision", prior_pivots)
    )
    return DiagonalSparsePrecisionFactor(
        diagonal=diagonal,
        loading=loading,
        weighted_loading=_subnormal_weighted_loading(weighted_loading, diagonal),
        prior_precision=prior_precision,
        prior_precision_factor=prior_precision_factor,
        posterior_factor=posterior_factor,
        prior_factor=prior_factor,
        logdet=logdet,
    )


def _validated_sparse_precision_update(
    observation_count,
    loading_value,
    precision_value,
    precision_factor_value,
):
    loading = sparse.csr_matrix(loading_value, dtype=float)
    precision = sparse.csc_matrix(precision_value, dtype=float)
    precision_factor = sparse.csr_matrix(precision_factor_value, dtype=float)
    if (
        loading.shape[0] != observation_count
        or precision.shape[0] != precision.shape[1]
        or loading.shape[1] != precision.shape[0]
        or precision_factor.shape[1] != precision.shape[0]
        or not np.isfinite(loading.data).all()
        or not np.isfinite(precision.data).all()
        or not np.isfinite(precision_factor.data).all()
    ):
        raise ValueError("Sparse-precision covariance update is malformed.")
    return loading, precision, precision_factor


def _factor_nested_low_rank(base_factor, low_rank):
    low_rank_array = np.asarray(
        low_rank.toarray() if sparse.issparse(low_rank) else low_rank, dtype=float
    )
    base_inverse_low_rank = solve_factor(base_factor, low_rank_array)
    woodbury = (
        np.eye(low_rank_array.shape[1]) + low_rank_array.T @ base_inverse_low_rank
    )
    return NestedLowRankFactor(
        base_factor=base_factor,
        low_rank=low_rank_array,
        base_inverse_low_rank=base_inverse_low_rank,
        woodbury_cholesky=np.linalg.cholesky((woodbury + woodbury.T) / 2.0),
    )


def _group_base_solve(
    factor: GroupedDiagonalLowRankFactor, values: np.ndarray
) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    if factor.group_anchor is not None:
        return _scaled_group_base_solve(factor, values)
    return _ordinary_group_base_solve(factor, values)


def _ordinary_group_base_solve(factor, values):
    if values.ndim == 1:
        inverse_values = values / factor.diagonal
        group_rhs = np.bincount(
            factor.group_index,
            weights=factor.group_loading * inverse_values,
            minlength=len(factor.group_denominator),
        )
        correction = (
            factor.group_loading
            / factor.diagonal
            * (group_rhs / factor.group_denominator)[factor.group_index]
        )
    else:
        inverse_values = values / factor.diagonal[:, None]
        group_rhs = np.zeros(
            (len(factor.group_denominator), values.shape[1]), dtype=float
        )
        np.add.at(
            group_rhs,
            factor.group_index,
            factor.group_loading[:, None] * inverse_values,
        )
        correction = (
            factor.group_loading[:, None]
            / factor.diagonal[:, None]
            * (group_rhs / factor.group_denominator[:, None])[factor.group_index]
        )
    return inverse_values - correction


def _scaled_group_base_solve(factor, values):
    # Remove a shared loading-aligned component before solving. Its inverse
    # has a direct expression even when subtracting Woodbury terms would
    # erase the result along that direction.
    vector = values.ndim == 1
    matrix = values.reshape(len(factor.diagonal), -1)
    index = factor.group_index
    anchors = factor.group_anchor
    assert anchors is not None
    loading_ratio = factor.group_loading / factor.group_loading[anchors][index]
    residual = matrix - loading_ratio[:, None] * matrix[anchors][index]
    inverse = residual / factor.diagonal[:, None]
    weighted = factor.group_inverse_loading
    assert weighted is not None and factor.group_exponents is not None
    group_rhs = np.zeros((len(anchors), matrix.shape[1]), dtype=float)
    np.add.at(group_rhs, index, weighted[:, None] * residual)
    inverse -= (
        weighted[:, None] * (group_rhs / factor.group_denominator[:, None])[index]
    )
    inverse += _aligned_group_inverse(
        weighted,
        matrix[anchors][index],
        factor.group_loading[anchors][index],
        factor.group_exponents[index],
        factor.group_denominator[index],
    )
    return inverse[:, 0] if vector else inverse


def _aligned_group_inverse(weighted, values, anchor, scale_exp, denominator):
    # Combine binary exponents before division so a tiny aligned component
    # survives when the final inverse is representable.
    weight, weight_exp = np.frexp(weighted)
    value, value_exp = np.frexp(values)
    anchor_value, anchor_exp = np.frexp(anchor)
    mantissa = (weight[:, None] * value) / ((anchor_value * denominator)[:, None])
    return np.ldexp(
        mantissa, value_exp + (weight_exp - anchor_exp - scale_exp)[:, None]
    )


def _disjoint_column_groups(factor: np.ndarray) -> tuple[np.ndarray, np.ndarray] | None:
    nonzero = factor != 0.0
    if factor.shape[1] == 0 or np.any(nonzero.sum(axis=1) != 1):
        return None
    if np.any(nonzero.sum(axis=0) == 0):
        return None
    group_index = np.argmax(nonzero, axis=1)
    return group_index, factor[np.arange(len(factor)), group_index]


def _select_grouped_update(
    updates: list[np.ndarray],
) -> tuple[int, np.ndarray, np.ndarray] | None:
    """Select the widest update whose columns partition the observations."""
    candidates = [
        (update.shape[1], index, groups)
        for index, update in enumerate(updates)
        if (groups := _disjoint_column_groups(update)) is not None
    ]
    if not candidates:
        return None
    _, index, (group_index, group_loading) = max(candidates)
    return index, group_index, group_loading


def _merge_compatible_grouped_updates(updates: list[np.ndarray]) -> list[np.ndarray]:
    """Merge collinear updates that encode the same disjoint groups."""
    merged = list(updates)
    reference_index = 0
    while reference_index < len(merged):
        reference_groups = _disjoint_column_groups(merged[reference_index])
        if reference_groups is None:
            reference_index += 1
            continue
        group_index, group_loading = reference_groups
        first_by_group = np.full(merged[reference_index].shape[1], len(group_index))
        np.minimum.at(first_by_group, group_index, np.arange(len(group_index)))
        candidate_index = reference_index + 1
        while candidate_index < len(merged):
            candidate_groups = _disjoint_column_groups(merged[candidate_index])
            if candidate_groups is None or not np.array_equal(
                candidate_groups[0], group_index
            ):
                candidate_index += 1
                continue
            candidate_loading = candidate_groups[1]
            if np.any(group_loading == 0.0):
                candidate_index += 1
                continue
            replacement = _combined_group_loadings(
                group_loading, candidate_loading, first_by_group[group_index]
            )
            if replacement is None:
                candidate_index += 1
                continue
            group_loading = replacement
            combined = merged[reference_index].copy()
            combined[np.arange(len(combined)), group_index] = group_loading
            merged[reference_index] = combined
            del merged[candidate_index]
        reference_index += 1
    return merged


def _combined_group_loadings(reference, candidate, anchors):
    # The direct ratio preserves the ordinary computation and its relative
    # proportionality check until squaring the ratio approaches overflow.
    if np.all(np.abs(candidate) * 2.0**-500 <= np.abs(reference)):
        ratios = candidate / reference
        if np.allclose(ratios, ratios[anchors], rtol=1e-12, atol=1e-14):
            return reference * np.sqrt(1.0 + np.square(ratios[anchors]))
        return None
    # Normalize both columns by the larger entry in each row. Proportional
    # columns have the same signed direction throughout the group.
    scale = np.maximum(np.abs(reference), np.abs(candidate))
    first, second = reference / scale, candidate / scale
    cross_left = first * second[anchors]
    cross_right = second * first[anchors]
    if not np.allclose(cross_left, cross_right, rtol=1e-12, atol=0.0):
        return None
    return np.copysign(np.hypot(reference, candidate), reference)


def _sparse_base_update(update):
    return update.nnz <= 0.25 * update.shape[0] * update.shape[1]


def prepare_grouped_profile_factor(updates):
    """Reuse the sparse covariance pattern of a group intercept plus slopes.

    The profile rescales each entire loading by a positive scalar. With one
    membership per observation, each within-group entry is a single product.
    Keep the same observation-space LU and outer Woodbury solve as the general
    path, including the positive-pivot check on every new covariance.
    """
    if (
        len(updates) < 2
        or not all(sparse.isspmatrix_csr(update) for update in updates)
        or not _sparse_base_update(updates[0])
        or any(_sparse_base_update(update) for update in updates[1:])
        or not np.all(np.diff(updates[0].indptr) == 1)
    ):
        return factor_diagonal_low_rank_updates
    membership = updates[0].copy()
    membership.data.fill(1.0)
    pattern = (membership @ membership.T).tocsc()
    pattern.sort_indices()
    rows = pattern.indices
    offsets, shape = pattern.indptr, pattern.shape
    columns = np.repeat(np.arange(shape[1], dtype=rows.dtype), np.diff(offsets))
    diagonal_positions = np.flatnonzero(rows == columns)

    def factor(diagonal, scaled):
        diagonal = _positive_diagonal(diagonal)
        if not all(np.isfinite(update.data).all() for update in scaled):
            raise ValueError(
                "Low-rank covariance update has invalid dimensions or values."
            )
        loading = scaled[0]
        data = loading.data[rows] * loading.data[columns]
        data[diagonal_positions] += diagonal
        covariance = sparse.csc_matrix((data, rows, offsets), shape=shape)
        if np.any(data == 0.0):
            # Zero removal mutates CSR/CSC index arrays. Keep the template intact.
            covariance = covariance.copy()
            covariance.eliminate_zeros()
        base = _factor_sparse_covariance(diagonal, loading, covariance)
        outer = np.column_stack([update.toarray() for update in scaled[1:]])
        return _factor_nested_low_rank(base, outer)

    return factor


def _factor_sparse_updates(diagonal, updates):
    sparse_updates = [sparse.csr_matrix(update, dtype=float) for update in updates]
    if any(
        update.shape[0] != len(diagonal) or not np.isfinite(update.data).all()
        for update in sparse_updates
    ):
        raise ValueError("Low-rank covariance update has invalid dimensions or values.")
    sparse_base_updates = [
        update for update in sparse_updates if _sparse_base_update(update)
    ]
    dense_outer_updates = [
        update for update in sparse_updates if not _sparse_base_update(update)
    ]
    if sparse_base_updates and dense_outer_updates:
        base_factor = factor_diagonal_sparse_low_rank(
            diagonal,
            sparse.hstack(sparse_base_updates, format="csr"),
            force_observation_space=True,
        )
        return _factor_nested_low_rank(
            base_factor, sparse.hstack(dense_outer_updates, format="csr")
        )
    return factor_diagonal_sparse_low_rank(
        diagonal, sparse.hstack(sparse_updates, format="csr")
    )


def _factor_dense_updates(diagonal, updates):
    normalized = [np.asarray(update, dtype=float) for update in updates]
    if any(
        update.ndim != 2
        or update.shape[0] != len(diagonal)
        or not np.isfinite(update).all()
        for update in normalized
    ):
        raise ValueError("Low-rank covariance update has invalid dimensions or values.")
    if not normalized:
        return factor_diagonal_low_rank(
            diagonal, np.zeros((len(diagonal), 0), dtype=float)
        )
    normalized = _merge_compatible_grouped_updates(normalized)
    grouped_update = _select_grouped_update(normalized)
    if grouped_update is None:
        return factor_diagonal_low_rank(diagonal, np.column_stack(normalized))
    grouped_index, group_index, group_loading = grouped_update
    low_rank_updates = [
        update for index, update in enumerate(normalized) if index != grouped_index
    ]
    low_rank = (
        np.column_stack(low_rank_updates)
        if low_rank_updates
        else np.zeros((len(diagonal), 0), dtype=float)
    )
    group_count = normalized[grouped_index].shape[1]
    group_denominator, group_exponents, inverse_loading, anchor = (
        _group_base_parameters(diagonal, group_index, group_loading, group_count)
    )
    provisional = GroupedDiagonalLowRankFactor(
        diagonal=diagonal,
        group_index=group_index,
        group_loading=group_loading,
        group_denominator=group_denominator,
        group_exponents=group_exponents,
        group_inverse_loading=inverse_loading,
        group_anchor=anchor,
        low_rank=low_rank,
        base_inverse_low_rank=np.empty_like(low_rank),
        woodbury_cholesky=np.empty((0, 0), dtype=float),
    )
    base_inverse_low_rank = _group_base_solve(provisional, low_rank)
    woodbury = np.eye(low_rank.shape[1]) + low_rank.T @ base_inverse_low_rank
    return GroupedDiagonalLowRankFactor(
        diagonal=diagonal,
        group_index=group_index,
        group_loading=group_loading,
        group_denominator=group_denominator,
        group_exponents=group_exponents,
        group_inverse_loading=inverse_loading,
        group_anchor=anchor,
        low_rank=low_rank,
        base_inverse_low_rank=base_inverse_low_rank,
        woodbury_cholesky=np.linalg.cholesky(woodbury),
    )


def _group_base_parameters(diagonal, index, loading, count):
    with np.errstate(over="ignore", under="ignore"):
        inverse_group_weight = np.square(loading) / diagonal
        denominator = 1.0 + np.bincount(
            index, weights=inverse_group_weight, minlength=count
        )
    if np.all(denominator < 1e12) and np.min(np.abs(loading)) >= math.sqrt(
        np.finfo(float).tiny
    ):
        return denominator, None, None, None

    # Separate the exponent of |L| / sqrt(D) so the quotient itself can
    # exceed binary64 range without losing the signed normalized entries.
    roots = np.sqrt(diagonal)
    load_mantissa, load_exponent = np.frexp(loading)
    root_mantissa, root_exponent = np.frexp(roots)
    load_exponent -= root_exponent
    group_exponents = np.zeros(count, dtype=int)
    np.maximum.at(group_exponents, index, load_exponent)
    scaled_loading = np.ldexp(
        load_mantissa / root_mantissa, load_exponent - group_exponents[index]
    )
    denominator = np.ldexp(np.ones(count), -2 * group_exponents) + np.bincount(
        index, weights=scaled_loading**2, minlength=count
    )
    rows = np.arange(len(index))
    max_loading = np.zeros(count, dtype=float)
    np.maximum.at(max_loading, index, np.abs(loading))
    anchors = np.full(count, len(index), dtype=int)
    np.minimum.at(
        anchors,
        index,
        np.where(np.abs(loading) == max_loading[index], rows, len(index)),
    )
    return denominator, group_exponents, scaled_loading / roots, anchors


def factor_diagonal_low_rank_updates(
    diagonal: np.ndarray, updates: list[np.ndarray]
) -> (
    DiagonalLowRankFactor
    | GroupedDiagonalLowRankFactor
    | SparseDiagonalLowRankFactor
    | SparseCovarianceFactor
    | NestedLowRankFactor
):
    """Factor diagonal covariance plus low-rank updates, exploiting groups."""
    diagonal = _positive_diagonal(diagonal)
    if (
        any(sparse.issparse(update) for update in updates)
        or sum(update.shape[1] for update in updates) > 512
    ):
        return _factor_sparse_updates(diagonal, updates)
    return _factor_dense_updates(diagonal, updates)


def solve_factor(
    factor: np.ndarray
    | DiagonalLowRankFactor
    | GroupedDiagonalLowRankFactor
    | SparseDiagonalLowRankFactor
    | SparseCovarianceFactor
    | DiagonalSparsePrecisionFactor
    | NestedLowRankFactor
    | ScaledCovarianceFactor,
    values: np.ndarray,
) -> np.ndarray:
    """Apply the inverse covariance represented by a Cholesky-style factor."""
    if isinstance(factor, ScaledCovarianceFactor):
        result = solve_factor(factor.factor, np.ldexp(values, -factor.exponent))
        return np.ldexp(result, -factor.exponent)
    if isinstance(factor, DiagonalLowRankFactor):
        values = np.asarray(values, dtype=float)
        if values.ndim == 1:
            inverse_values = values / factor.diagonal
        else:
            inverse_values = values / factor.diagonal[:, None]
        correction_rhs = factor.low_rank.T @ inverse_values
        correction = cho_solve((factor.woodbury_cholesky, True), correction_rhs)
        weighted_low_rank = factor.low_rank / factor.diagonal[:, None]
        return inverse_values - weighted_low_rank @ correction
    if isinstance(factor, GroupedDiagonalLowRankFactor):
        inverse_values = _group_base_solve(factor, values)
        if factor.low_rank.shape[1] == 0:
            return inverse_values
        correction_rhs = factor.low_rank.T @ inverse_values
        correction = cho_solve((factor.woodbury_cholesky, True), correction_rhs)
        return inverse_values - factor.base_inverse_low_rank @ correction
    if isinstance(factor, SparseDiagonalLowRankFactor):
        values = np.asarray(values, dtype=float)
        inverse_values = (
            values / factor.diagonal
            if values.ndim == 1
            else values / factor.diagonal[:, None]
        )
        correction = factor.woodbury_factor.solve(factor.low_rank.T @ inverse_values)
        return inverse_values - np.asarray(factor.weighted_loading @ correction)
    if isinstance(factor, SparseCovarianceFactor):
        return np.asarray(
            factor.covariance_factor.solve(np.asarray(values, dtype=float))
        )
    if isinstance(factor, DiagonalSparsePrecisionFactor):
        return _solve_sparse_precision_factor(factor, values)
    if isinstance(factor, NestedLowRankFactor):
        inverse_values = solve_factor(factor.base_factor, values)
        correction_rhs = factor.low_rank.T @ inverse_values
        correction = cho_solve((factor.woodbury_cholesky, True), correction_rhs)
        return inverse_values - factor.base_inverse_low_rank @ correction
    factor = np.asarray(factor, dtype=float)
    values = np.asarray(values, dtype=float)
    if factor.ndim == 1:
        return _solve_diagonal_cholesky(factor, values)
    return cho_solve((factor, True), values)


def _solve_sparse_precision_factor(factor, values):
    values = np.asarray(values, dtype=float)
    scale = factor.diagonal.reshape((-1,) + (1,) * (values.ndim - 1))
    inverse_values = values / scale
    correction = factor.posterior_factor.solve(factor.loading.T @ inverse_values)
    if factor.weighted_loading is not None:
        return inverse_values - np.asarray(factor.weighted_loading @ correction)
    projected = np.asarray(factor.loading @ correction)
    return inverse_values - projected / scale


def _solve_diagonal_cholesky(factor, values):
    scale = factor if values.ndim == 1 else factor[:, None]
    # Applying the two triangular solves sequentially retains finite results
    # when forming the reciprocal variance would overflow.
    return (values / scale) / scale


def factor_logdet(
    factor: np.ndarray
    | DiagonalLowRankFactor
    | GroupedDiagonalLowRankFactor
    | SparseDiagonalLowRankFactor
    | SparseCovarianceFactor
    | DiagonalSparsePrecisionFactor
    | NestedLowRankFactor
    | ScaledCovarianceFactor,
) -> float:
    """Return the covariance log determinant from its factor."""
    if isinstance(factor, ScaledCovarianceFactor):
        return factor_logdet(
            factor.factor
        ) + 2 * factor.exponent * factor.dimension * math.log(2.0)
    return _native_factor_logdet(factor)


def _native_factor_logdet(factor):
    if isinstance(factor, DiagonalLowRankFactor):
        return float(np.log(factor.diagonal).sum()) + 2.0 * float(
            np.log(np.diag(factor.woodbury_cholesky)).sum()
        )
    if isinstance(factor, GroupedDiagonalLowRankFactor):
        return (
            float(np.log(factor.diagonal).sum())
            + float(np.log(factor.group_denominator).sum())
            + _group_scale_logdet(factor)
            + 2.0 * float(np.log(np.diag(factor.woodbury_cholesky)).sum())
        )
    if isinstance(
        factor,
        (
            SparseDiagonalLowRankFactor,
            SparseCovarianceFactor,
            DiagonalSparsePrecisionFactor,
        ),
    ):
        return factor.logdet
    if isinstance(factor, NestedLowRankFactor):
        return factor_logdet(factor.base_factor) + 2.0 * float(
            np.log(np.diag(factor.woodbury_cholesky)).sum()
        )
    factor = np.asarray(factor, dtype=float)
    diagonal = factor if factor.ndim == 1 else np.diag(factor)
    return 2.0 * float(np.log(diagonal).sum())


def _group_scale_logdet(factor):
    return (
        0.0
        if factor.group_exponents is None
        else 2.0 * math.log(2.0) * float(factor.group_exponents.sum())
    )


def draw_from_factor(
    factor: np.ndarray
    | DiagonalLowRankFactor
    | GroupedDiagonalLowRankFactor
    | SparseDiagonalLowRankFactor
    | SparseCovarianceFactor
    | DiagonalSparsePrecisionFactor
    | NestedLowRankFactor
    | ScaledCovarianceFactor,
    standard_normal: np.ndarray,
    *,
    rng: np.random.Generator | None = None,
) -> np.ndarray:
    """Transform standard-normal draws by a covariance factor."""
    if isinstance(factor, ScaledCovarianceFactor):
        draw = draw_from_factor(factor.factor, standard_normal, rng=rng)
        return np.ldexp(draw, factor.exponent)
    return _draw_native_covariance_factor(factor, standard_normal, rng)


def _draw_native_covariance_factor(factor, standard_normal, rng):
    if isinstance(factor, DiagonalLowRankFactor):
        standard_normal = np.asarray(standard_normal, dtype=float)
        if standard_normal.ndim != 1:
            raise ValueError(
                "Structured covariance draws require one standard-normal vector."
            )
        if rng is None:
            raise ValueError("Structured covariance draws require a random generator.")
        diagonal_draw = np.sqrt(factor.diagonal) * standard_normal
        low_rank_draw = factor.low_rank @ rng.standard_normal(factor.low_rank.shape[1])
        return diagonal_draw + low_rank_draw
    if isinstance(factor, GroupedDiagonalLowRankFactor):
        standard_normal = np.asarray(standard_normal, dtype=float)
        if standard_normal.ndim != 1 or rng is None:
            raise ValueError(
                "Structured covariance draws require a vector and random generator."
            )
        diagonal_draw = np.sqrt(factor.diagonal) * standard_normal
        group_draws = rng.standard_normal(len(factor.group_denominator))
        group_draw = factor.group_loading * group_draws[factor.group_index]
        low_rank_draw = factor.low_rank @ rng.standard_normal(factor.low_rank.shape[1])
        return diagonal_draw + group_draw + low_rank_draw
    if isinstance(factor, (SparseDiagonalLowRankFactor, SparseCovarianceFactor)):
        standard_normal = np.asarray(standard_normal, dtype=float)
        if standard_normal.ndim != 1 or rng is None:
            raise ValueError(
                "Structured covariance draws require a vector and random generator."
            )
        return np.sqrt(factor.diagonal) * standard_normal + np.asarray(
            factor.low_rank @ rng.standard_normal(factor.low_rank.shape[1])
        ).reshape(-1)
    if isinstance(factor, DiagonalSparsePrecisionFactor):
        return _draw_sparse_precision_factor(factor, standard_normal, rng)
    if isinstance(factor, NestedLowRankFactor):
        if rng is None:
            raise ValueError("Structured covariance draws require a random generator.")
        return draw_from_factor(
            factor.base_factor, standard_normal, rng=rng
        ) + factor.low_rank @ rng.standard_normal(factor.low_rank.shape[1])
    factor = np.asarray(factor, dtype=float)
    standard_normal = np.asarray(standard_normal, dtype=float)
    if factor.ndim == 1:
        if standard_normal.ndim == 1:
            return factor * standard_normal
        return factor[:, None] * standard_normal
    return factor @ standard_normal


def _draw_sparse_precision_factor(factor, standard_normal, rng):
    standard_normal = np.asarray(standard_normal, dtype=float)
    if standard_normal.ndim != 1 or rng is None:
        raise ValueError(
            "Structured covariance draws require a vector and random generator."
        )
    perturbation = factor.prior_precision_factor.T @ rng.standard_normal(
        factor.prior_precision_factor.shape[0]
    )
    latent = factor.prior_factor.solve(np.asarray(perturbation).reshape(-1))
    return np.sqrt(factor.diagonal) * standard_normal + np.asarray(
        factor.loading @ latent
    ).reshape(-1)


def materialize_covariance(
    covariance: (
        np.ndarray | DiagonalLowRankCovariance | DiagonalSparsePrecisionCovariance
    ),
) -> np.ndarray:
    """Materialize a diagonal-vector or dense covariance representation."""
    if isinstance(covariance, DiagonalLowRankCovariance):
        return np.diag(covariance.diagonal) + materialize_low_rank_covariance(
            covariance.low_rank
        )
    if isinstance(covariance, DiagonalSparsePrecisionCovariance):
        return _materialize_sparse_precision_covariance(covariance)
    covariance = np.asarray(covariance, dtype=float)
    return np.diag(covariance) if covariance.ndim == 1 else covariance


def materialize_low_rank_covariance(loading):
    """Return the covariance induced by a dense or sparse loading."""
    covariance = loading @ loading.T
    return covariance.toarray() if sparse.issparse(covariance) else covariance


def project_covariance(covariance, operator):
    """Return L C L' without materializing a structured n-by-n covariance."""
    operator = np.asarray(operator, dtype=float)
    if isinstance(covariance, DiagonalLowRankCovariance):
        projected = np.asarray(operator @ covariance.low_rank)
        result = (operator * covariance.diagonal) @ operator.T
        result += projected @ projected.T
    elif isinstance(covariance, DiagonalSparsePrecisionCovariance):
        projected = np.asarray(operator @ covariance.loading)
        solver = _factor_sparse_lu(covariance.precision, "Sparse prior precision")
        result = (operator * covariance.diagonal) @ operator.T
        result += projected @ solver.solve(projected.T)
    else:
        covariance = np.asarray(covariance, dtype=float)
        product = (
            operator * covariance if covariance.ndim == 1 else operator @ covariance
        )
        result = product @ operator.T
    return (result + result.T) / 2.0


def sparse_precision_update_diagonal(loading, precision, *, solver=None) -> np.ndarray:
    """Return ``diag(L @ inv(Q) @ L.T)`` exactly with bounded workspace.

    A stochastic diagonal estimator is not suitable here: these values enter
    event-balanced Gaussian objectives through a sum of logarithms, so even an
    unbiased estimate of each diagonal element would produce a biased
    likelihood.  Blocked solves keep peak memory bounded without changing the
    objective when an analysis crosses an arbitrary observation threshold.
    """
    loading = sparse.csr_matrix(loading, dtype=float)
    solver = (
        _factor_sparse_lu(
            sparse.csc_matrix(precision, dtype=float), "Sparse prior precision"
        )
        if solver is None
        else solver
    )
    if loading.shape[0] == 0:
        return np.empty(0, dtype=float)
    if np.all(np.diff(loading.indptr) <= 1):
        diagonal = _single_state_loading_diagonal(loading, solver)
    else:
        diagonal = _blocked_loading_diagonal(loading, solver)
    scale = max(1.0, float(np.max(np.abs(diagonal), initial=0.0)))
    tolerance = np.finfo(float).eps * scale * max(1, loading.shape[1]) * 100.0
    if np.any(diagonal < -tolerance):
        raise np.linalg.LinAlgError(
            "Sparse precision covariance has a negative marginal variance."
        )
    diagonal[diagonal < 0.0] = 0.0
    return diagonal


def _single_state_loading_diagonal(loading, solver):
    # Observations that load the same latent state need the same precision solve.
    states, inverse = np.unique(loading.indices, return_inverse=True)
    if len(states) == loading.nnz:
        return _blocked_loading_diagonal(loading, solver)
    selectors = sparse.csr_matrix(
        (np.ones(len(states)), (np.arange(len(states)), states)),
        shape=(len(states), loading.shape[1]),
    )
    state_variances = _blocked_loading_diagonal(selectors, solver)
    diagonal = np.zeros(loading.shape[0], dtype=float)
    # Apply each observation's own loading to the shared state variance.
    diagonal[np.diff(loading.indptr) == 1] = (
        loading.data * state_variances[inverse] * loading.data
    )
    return diagonal


def _blocked_loading_diagonal(loading, solver):
    n_rows = loading.shape[0]
    # A 100k-element dense RHS/output block is under 1 MiB in float64.  Sparse
    # direct solvers need additional work arrays, so this conservative block
    # size keeps 5,000-tip exact diagonals well below dense-covariance memory.
    target_entries = 100_000
    block_size = max(
        1,
        min(n_rows, target_entries // max(1, loading.shape[1])),
    )
    diagonal = np.empty(n_rows, dtype=float)
    for start in range(0, n_rows, block_size):
        stop = min(n_rows, start + block_size)
        block = loading[start:stop]
        solved = solver.solve(block.T.toarray())
        diagonal[start:stop] = np.asarray(
            block.multiply(np.asarray(solved).T).sum(axis=1)
        ).reshape(-1)
    return diagonal


def covariance_marginal_diagonal(covariance, *, precision_factor=None) -> np.ndarray:
    """Return marginal variances without materializing structured covariance."""
    if isinstance(covariance, DiagonalLowRankCovariance):
        loading = covariance.low_rank
        row_squares = (
            np.asarray(loading.multiply(loading).sum(axis=1)).reshape(-1)
            if sparse.issparse(loading)
            else np.einsum("ij,ij->i", loading, loading, optimize=True)
        )
        return np.asarray(covariance.diagonal, dtype=float) + row_squares
    if isinstance(covariance, DiagonalSparsePrecisionCovariance):
        if covariance.marginal_diagonal is not None:
            return np.asarray(covariance.marginal_diagonal, dtype=float)
        return np.asarray(
            covariance.diagonal, dtype=float
        ) + sparse_precision_update_diagonal(
            covariance.loading,
            covariance.precision,
            solver=(
                precision_factor.prior_factor
                if isinstance(precision_factor, DiagonalSparsePrecisionFactor)
                else None
            ),
        )
    covariance = np.asarray(covariance, dtype=float)
    return covariance if covariance.ndim == 1 else np.diag(covariance)


def _covariance_observation_count(covariance) -> int:
    if isinstance(
        covariance, (DiagonalLowRankCovariance, DiagonalSparsePrecisionCovariance)
    ):
        return len(covariance.diagonal)
    return len(np.asarray(covariance))


def _normalized_covariance_groups(groups, n_observations):
    groups = np.asarray(groups)
    if (
        groups.ndim != 1
        or len(groups) != n_observations
        or not np.issubdtype(groups.dtype, np.integer)
        or np.any(groups < 0)
    ):
        raise ValueError("Likelihood groups are malformed.")
    groups = groups.astype(int, copy=False)
    n_groups = int(groups.max()) + 1 if len(groups) else 0
    counts = np.bincount(groups, minlength=n_groups)
    if n_groups == 0 or np.any(counts == 0):
        raise ValueError("Likelihood groups must be non-empty and contiguous.")
    return groups, counts


def _grouped_dense_covariance_diagonal(covariance, groups, counts):
    if covariance.ndim == 1:
        row_weights = 1.0 / counts[groups].astype(float)
        return np.bincount(
            groups, weights=np.square(row_weights) * covariance, minlength=len(counts)
        )
    if covariance.shape != (len(groups), len(groups)):
        raise ValueError("Covariance has the wrong dimensions.")
    if len(counts) == len(groups):
        values = np.empty(len(counts), dtype=float)
        values[groups] = np.diag(covariance)
        return values

    result = np.empty(len(counts), dtype=float)
    singletons = counts[groups] == 1
    rows = np.flatnonzero(singletons)
    result[groups[rows]] = covariance[rows, rows]
    multiple = np.flatnonzero(~singletons)
    order = multiple[np.argsort(groups[multiple], kind="stable")]
    ends = np.cumsum(np.where(counts == 1, 0, counts))
    for group in np.flatnonzero(counts > 1):
        end = ends[group]
        count = counts[group]
        selected = order[end - count : end]
        result[group] = finite_mean(covariance[np.ix_(selected, selected)])
    return result


def grouped_mean_covariance_diagonal(
    covariance, groups, *, precision_factor=None
) -> np.ndarray:
    """Return marginal variances of equally weighted within-group means.

    The calculation preserves diagonal-plus-low-rank and sparse-precision
    representations, so event-level pseudo-likelihoods do not need to
    materialize an observation-by-observation covariance matrix.
    """
    n_observations = _covariance_observation_count(covariance)
    groups, counts = _normalized_covariance_groups(groups, n_observations)
    if not isinstance(
        covariance, (DiagonalLowRankCovariance, DiagonalSparsePrecisionCovariance)
    ):
        return _grouped_dense_covariance_diagonal(
            np.asarray(covariance, dtype=float), groups, counts
        )
    n_groups = len(counts)
    row_weights = 1.0 / counts[groups].astype(float)
    aggregation = sparse.csr_matrix(
        (row_weights, (groups, np.arange(n_observations))),
        shape=(n_groups, n_observations),
    )

    if isinstance(covariance, DiagonalLowRankCovariance):
        diagonal = np.asarray(covariance.diagonal, dtype=float)
        grouped_diagonal = np.bincount(
            groups,
            weights=np.square(row_weights) * diagonal,
            minlength=n_groups,
        )
        grouped_loading = aggregation @ covariance.low_rank
        return grouped_diagonal + np.asarray(
            grouped_loading.multiply(grouped_loading).sum(axis=1)
            if sparse.issparse(grouped_loading)
            else np.einsum("ij,ij->i", grouped_loading, grouped_loading, optimize=True)
        ).reshape(-1)

    if covariance.grouped_marginal_diagonal is not None:
        grouped = np.asarray(covariance.grouped_marginal_diagonal, dtype=float)
        if grouped.shape != (n_groups,):
            raise ValueError("Cached grouped covariance diagonal is malformed.")
        return grouped.copy()
    grouped_diagonal = np.bincount(
        groups,
        weights=np.square(row_weights) * covariance.diagonal,
        minlength=n_groups,
    )
    grouped_loading = sparse.csr_matrix(aggregation @ covariance.loading)
    return grouped_diagonal + sparse_precision_update_diagonal(
        grouped_loading,
        covariance.precision,
        solver=(
            precision_factor.prior_factor
            if isinstance(precision_factor, DiagonalSparsePrecisionFactor)
            else None
        ),
    )


def grouped_average_marginal_logdet(
    covariance, groups, *, precision_factor=None
) -> float:
    """Average marginal log variance within each group, removing row scaling."""
    marginal_variances = covariance_marginal_diagonal(
        covariance, precision_factor=precision_factor
    )
    groups, counts = _normalized_covariance_groups(groups, len(marginal_variances))
    if np.any(marginal_variances <= 0.0) or not np.isfinite(marginal_variances).all():
        raise np.linalg.LinAlgError("Covariance marginal variance is not positive.")
    row_weights = 1.0 / counts[groups].astype(float)
    return float(row_weights @ (np.log(marginal_variances) - np.log(counts[groups])))


def _materialize_sparse_precision_covariance(covariance):
    solver = _factor_sparse_lu(covariance.precision, "Sparse prior precision")
    solved = solver.solve(covariance.loading.T.toarray())
    update = np.asarray(covariance.loading @ solved)
    return np.diag(covariance.diagonal) + (update + update.T) / 2.0

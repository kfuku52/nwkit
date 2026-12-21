"""Independent binary logit tests sharing one cohort and Brownian null model."""

from dataclasses import dataclass
from functools import cached_property

import numpy as np
from scipy.special import expit
from scipy.stats import chi2, norm

from nwkit.binary_laplace import binary_state
from nwkit.ordinary_regression import (
    _validate_ordinary_tree,
    build_phylogenetic_covariance,
)
from nwkit.phylogenetic_glmm import (
    MAX_DENSE_GLMM_TIPS,
    PhylogeneticGlmmFit,
    _fit_dense_binary,
    _glmm_initial_parameters,
    _positive_definite_cholesky,
    _scale_covariance_by_mean_variance,
    summarize_glmm_coefficient,
)
from nwkit.regression_inference import bootstrap_statistic_test, objective_difference


@dataclass(frozen=True)
class BinaryTest:
    """One slope test. The score test reports the null fit, with no slope."""

    fit: PhylogeneticGlmmFit
    method: str
    status: str
    statistic: float | str = ""
    p_value: float | str = ""
    standard_error: float | str = ""
    lower: float | str = ""
    upper: float | str = ""


class BinaryScan:
    """Dense, unpenalized 0/1 models on a common set of tips in supplied order.

    Each column is tested separately, adjusting for an intercept and the same
    optional covariates. Make a separate instance for each missingness mask.
    """

    def __init__(self, tree, names, response, covariates=None):
        _validate_ordinary_tree(tree, "original")
        n = len(names)
        if n > MAX_DENSE_GLMM_TIPS:
            raise ValueError("Binary scan exceeds the dense GLMM tip limit.")
        if len(set(names)) != n or set(names) != {tip.name for tip in tree.leaves()}:
            raise ValueError("Names must match all tree tips exactly once.")
        self._design = np.ones((n, 1))
        if covariates is not None:
            z = np.asarray(covariates, dtype=float)
            if z.ndim != 2 or z.shape[0] != n or not np.isfinite(z).all():
                raise ValueError("Expected a finite tip by covariate matrix.")
            self._design = np.column_stack((self._design, z))
        if (
            n <= self._design.shape[1] + 1
            or np.linalg.matrix_rank(self._design) < self._design.shape[1]
        ):
            raise ValueError(
                "Rank-deficient covariates or no residual degrees of freedom."
            )
        y = np.asarray(response, dtype=float)
        if y.shape != (n,) or set(y) != {0, 1}:
            raise ValueError(
                "Response must contain both 0 and 1, with no missing tips."
            )
        self._counts = np.column_stack((y, 1 - y))
        matrix = build_phylogenetic_covariance(tree, names)
        self._root = _positive_definite_cholesky(
            _scale_covariance_by_mean_variance(matrix, n, "Phylogenetic")
        )

    def _fit(self, counts, design, inference="wald", null=None):
        initial, bounds = _glmm_initial_parameters(
            counts, design, "binomial", 1, None, None
        )
        # Include the embedded null among the starts. A binary likelihood
        # can have distinct modes at moderate and at very high variance.
        nested = None
        if null is not None:
            nested = np.r_[
                np.insert(null.coefficients[:, 0], 1, 0.0),
                np.log(null.component_variances["phylogenetic"]),
            ]
        return _fit_dense_binary(
            counts,
            design,
            self._root,
            ("1", "0"),
            "0",
            initial,
            bounds,
            None,
            inference,
            0.95,
            None,
            nested_start=nested,
        )

    @cached_property
    def null(self):
        return self._fit(self._counts, self._design)

    @cached_property
    def _efficient_score(self):
        # Differentiate in tip coordinates once, then eliminate intercept,
        # covariates and log variance jointly before projecting each predictor.
        if self.null.coefficient_covariance_status != "ok":
            return None
        beta = self.null.coefficients[:, 0]
        scale = np.sqrt(self.null.component_variances["phylogenetic"])
        state = binary_state(self._counts, self._design @ beta, scale * self._root)
        g, h = state.derivatives(np.eye(len(self._counts)), information=True)
        nuisance = np.zeros((len(g), len(beta) + 1))
        nuisance[:-1, :-1] = self._design
        nuisance[-1, -1] = 1
        cross = h[:-1] @ nuisance
        info = nuisance.T @ h @ nuisance
        adjusted = h[:-1, :-1] - cross @ np.linalg.solve(info, cross.T)
        return -g[:-1], (adjusted + adjusted.T) * 0.5

    def scores(self, predictors):
        """Signed efficient scores and observed information, one per column.

        No effect is estimated by this test. Missing or nonpositive information
        cannot support a chi-square reference test.
        """
        x = np.asarray(predictors, dtype=float)
        if x.ndim != 2 or x.shape[0] != len(self._counts) or not np.isfinite(x).all():
            raise ValueError("Expected a finite tip by predictor matrix.")
        if self._efficient_score is None:
            missing = np.full(x.shape[1], np.nan)
            return missing, missing.copy()
        gradient, info = self._efficient_score
        # Residualization avoids cancellation for nearly constant predictors.
        q = np.linalg.qr(self._design, mode="reduced")[0]
        residual = x - q @ (q.T @ x)
        curvature = np.sum(residual * (info @ residual), axis=0)
        scale = np.sum(x * x, axis=0)
        curvature[curvature <= np.finfo(float).eps * len(x) * scale] = np.nan
        return gradient @ residual, curvature

    def _null_datasets(self, replicates, seed):
        rng = np.random.default_rng(seed)
        mean = self._design @ self.null.coefficients[:, 0]
        sd = np.sqrt(self.null.component_variances["phylogenetic"])
        for _ in range(replicates):
            latent = sd * (self._root @ rng.standard_normal(len(mean)))
            y = rng.binomial(1, expit(mean + latent))
            counts = np.column_stack((y, 1 - y))
            # For a constant draw, the unpenalized intercept tends to +/-inf.
            # Both sup log likelihoods and the slope score tend to zero.
            # Keep this draw, including ties, without fitting a finite intercept.
            fit = None if np.ptp(y) == 0 else self._fit(counts, self._design, "none")
            yield counts, fit

    def _null_draws(self, design, replicates, seed):
        for counts, null in self._null_datasets(replicates, seed):
            if null is None:
                yield 0.0
                continue
            full = self._fit(counts, design, "none", null=null)
            yield objective_difference(-full.log_likelihood, -null.log_likelihood)

    def _tip_score(self, counts, fit):
        scale = np.sqrt(fit.component_variances["phylogenetic"])
        state = binary_state(
            counts, self._design @ fit.coefficients[:, 0], scale * self._root
        )
        g, _ = state.derivatives(np.eye(len(counts)))
        q = np.linalg.qr(self._design, mode="reduced")[0]
        score = -g[:-1]
        return score - q @ (q.T @ score)

    def bootstrap_scores(self, predictors, *, replicates, seed):
        """Compare absolute slope scores to refitted parametric nulls.

        Unlike the asymptotic score test this uses no observed-information
        denominator. All predictors share each generated response. No failed
        draw is removed or replaced. Memory scales with tips and columns,
        not the product of replicate count and column count.
        """
        x = np.asarray(predictors, dtype=float)
        if x.ndim != 2 or x.shape[0] != len(self._counts) or not np.isfinite(x).all():
            raise ValueError("Expected a finite tip by predictor matrix.")
        if replicates < 2:
            raise ValueError("At least two bootstrap replicates are required.")
        q = np.linalg.qr(self._design, mode="reduced")[0]
        residual = x - q @ (q.T @ x)
        valid = np.linalg.norm(residual, axis=0) > np.finfo(float).eps * len(
            x
        ) * np.linalg.norm(x, axis=0)
        observed = self._tip_score(self._counts, self.null) @ x
        exceedances = np.zeros(x.shape[1], dtype=np.int64)
        for counts, fit in self._null_datasets(replicates, seed):
            simulated = 0.0 if fit is None else self._tip_score(counts, fit) @ x
            if not np.isfinite(simulated).all():
                raise RuntimeError("Non-finite null score.")
            exceedances += np.abs(simulated) >= np.abs(observed)
        p = (exceedances + 1.0) / (replicates + 1)
        p[~valid] = np.nan
        observed[~valid] = np.nan
        return observed, p

    def test(self, predictor, *, method="wald", replicates=1000, seed=1):
        """Run one slope test. Reusing a seed pairs null datasets across tests."""
        x = np.asarray(predictor, dtype=float)
        if x.shape != (len(self._counts),) or not np.isfinite(x).all():
            raise ValueError("Expected one finite predictor per tip.")
        design = np.column_stack((self._design[:, 0], x, self._design[:, 1:]))
        if np.linalg.matrix_rank(design) != design.shape[1]:
            raise ValueError("Rank-deficient predictor.")
        if method == "score":
            score, info = self.scores(x[:, None])
            if not np.isfinite(info[0]):
                status = self.null.coefficient_covariance_status
                return BinaryTest(
                    self.null,
                    method,
                    status if status != "ok" else "nonpositive-score-information",
                )
            statistic = float(score[0] ** 2 / info[0])
            return BinaryTest(
                self.null, method, "ok", statistic, float(chi2.sf(statistic, 1))
            )
        if method not in {"wald", "likelihood-ratio", "null-bootstrap"}:
            raise ValueError("Unknown binary scan method.")
        fit = self._fit(
            self._counts,
            design,
            "wald" if method == "wald" else "none",
            null=None if method == "wald" else self.null,
        )
        if method == "wald":
            se, z, p, lower, upper, status = summarize_glmm_coefficient(
                fit, 1, fit.coefficients[1, 0], norm.ppf(0.975)
            )
            return BinaryTest(fit, method, status, z, p, se, lower, upper)
        statistic = objective_difference(-fit.log_likelihood, -self.null.log_likelihood)
        if method == "likelihood-ratio":
            return BinaryTest(
                fit, method, "ok", statistic, float(chi2.sf(statistic, 1))
            )
        result = bootstrap_statistic_test(
            statistic, self._null_draws(design, replicates, seed), replicates
        )
        return BinaryTest(fit, method, "null-bootstrap", statistic, result.p_value)

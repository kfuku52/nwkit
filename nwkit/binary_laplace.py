"""Laplace derivatives for a dense logit model with one variance component."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import cho_solve, solve_triangular
from scipy.special import expit


@dataclass
class BinaryState:
    value: float
    mode: np.ndarray
    prior_norm: float
    residual: np.ndarray
    weights: np.ndarray
    skew: np.ndarray
    fourth: np.ndarray
    posterior: np.ndarray

    def derivatives(self, design, *, information=False):
        """Differentiate the stationary mode, including the log determinant.

        V = (K^-1 + W)^-1, M = I - V W. For predictors X and log variance t,
        d eta / d (beta, t) = M [X, u] at the conditional mode u.
        """
        v, w, u = self.posterior, self.weights, self.mode
        diag = v.diagonal()
        c = 0.5 * diag * self.skew
        vc = v @ c
        jt = u - v @ (w * u)
        gradient = np.empty(design.shape[1] + 1)
        gradient[:-1] = design.T @ (self.residual + c - w * vc)
        gradient[-1] = 0.5 * (diag @ w - self.prior_norm) + c @ jt
        if not information:
            return gradient, None

        # Differentiate V: dV = -V dW V + (V - V W V) dt.
        directions = np.column_stack((design, u))
        j = directions - v @ (w[:, None] * directions)
        dw = self.skew[:, None] * j
        vsq = v * v
        diag_vpv = diag - vsq @ w
        d_diag = -(vsq @ dw)
        d_diag[:, -1] += diag_vpv
        dc = 0.5 * (self.skew[:, None] * d_diag + (diag * self.fourth)[:, None] * j)
        adjusted = dc - vc[:, None] * dw
        mixed = w[:, None] * j + adjusted - w[:, None] * (v @ adjusted)
        mixed[:, -1] -= w * (vc - v @ (w * vc))
        h = np.empty((len(gradient), len(gradient)))
        h[:-1] = design.T @ mixed
        h[-1, :-1] = h[:-1, -1]
        h[-1, -1] = (
            self.residual @ jt
            + 0.5 * self.prior_norm
            + 0.5 * diag_vpv @ (dw[:, -1] + w)
            + adjusted[:, -1] @ jt
            + c @ jt
            - 2 * vc @ (w * jt)
        )
        return gradient, (h + h.T) * 0.5


def binary_state(counts, linear, loading):
    """Solve for a standard normal latent vector instead of inverting K.

    With K = L L', the two Laplace determinants combine to |I + L' W L|.
    Counts are non-reference and reference totals, respectively.
    """
    successes, failures = counts.T
    totals = successes + failures
    z = np.zeros(len(linear))

    def loss(candidate, eta):
        return float(
            successes @ np.logaddexp(0.0, -eta)
            + failures @ np.logaddexp(0.0, eta)
            + 0.5 * (candidate @ candidate)
        )

    for _ in range(80):
        u = loading @ z
        eta = linear + u
        p, q = expit(eta), expit(-eta)
        residual = failures * p - successes * q
        w = totals * p * q
        gradient = z + loading.T @ residual
        value = loss(z, eta)
        h = loading.T @ (w[:, None] * loading)
        h.flat[:: len(h) + 1] += 1.0
        factor = np.linalg.cholesky(h)
        step = cho_solve((factor, True), gradient, check_finite=False)
        if np.max(np.abs(step)) <= 1e-11 * (1.0 + np.max(np.abs(z))):
            break
        # A near-stationary Newton step may be below the rounding error of
        # the objective. Do not let a line search freeze an inaccurate mode.
        decrease = float(gradient @ step)
        slack = 16 * np.finfo(float).eps * (1 + abs(value))
        scale = 1.0
        for _backtrack in range(40):
            trial = z - scale * step
            if (
                loss(trial, linear + loading @ trial)
                <= value - 1e-4 * scale * decrease + slack
            ):
                z = trial
                break
            scale *= 0.5
        else:
            raise RuntimeError("Binomial mode line search failed.")
    else:
        raise RuntimeError("Binomial mode did not converge.")
    if not np.isfinite(value) or not np.isfinite(gradient).all():
        raise RuntimeError("Non-finite binomial mode.")
    root = solve_triangular(factor, loading.T, lower=True, check_finite=False)
    return BinaryState(
        value + np.log(factor.diagonal()).sum(),
        u,
        float(z @ z),
        residual,
        w,
        w * (q - p),
        w * (1.0 - 6 * p * q),
        root.T @ root,
    )


def binary_covariance(hessian):
    """Require positive joint information before profiling the log variance."""
    p = len(hessian) - 1
    missing = np.full((p, p), np.nan)
    if not np.isfinite(hessian).all():
        return missing, "joint-information-non-finite"
    variance_information = hessian[-1, -1]
    if variance_information <= np.sqrt(np.finfo(float).eps):
        return missing, "variance-information-singular"
    cross = hessian[:-1, -1]
    fixed = hessian[:-1, :-1] - np.outer(cross, cross) / variance_information
    eigenvalues = np.linalg.eigvalsh(fixed)
    tolerance = np.finfo(float).eps * max(1.0, abs(eigenvalues[-1])) * p * 1000
    if eigenvalues[0] <= tolerance:
        return missing, "nuisance-information-singular"
    return np.linalg.inv(fixed), "ok"

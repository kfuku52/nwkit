"""Pairwise GY94 likelihood with per-pair F3x4 frequencies."""

from functools import lru_cache

import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize

from nwkit.mapdnds_codon import alphabet


@lru_cache(maxsize=32)
def geometry(code):
    codons, edges = alphabet(code)
    bases = np.array([["TCAG".index(c) for c in codon] for codon in codons])
    lookup = np.full(64, -1, dtype=int)
    lookup[bases @ [16, 4, 1]] = np.arange(len(codons))
    return bases, lookup, edges


_DIGITS = np.full(256, 4, dtype=np.uint8)
_DIGITS[list(b"TCAG")] = np.arange(4)


def encode(sequence, code):
    text = sequence.upper().replace("U", "T")
    if not text or len(text) % 3 or set(text) - set("ACGTRYSWKMBDHVN-?."):
        raise ValueError("Expected nonempty, in-frame aligned DNA.")
    raw = np.frombuffer(text.encode("ascii"), dtype=np.uint8).reshape(-1, 3)
    gaps = (raw == ord("-")).sum(axis=1)
    if ((gaps > 0) & (gaps < 3)).any():
        raise ValueError("Partial codon gap.")
    digits = _DIGITS[raw]
    valid = (digits < 4).all(axis=1)
    result = np.full(len(raw), -1, dtype=int)
    result[valid] = geometry(code)[1][digits[valid] @ [16, 4, 1]]
    return result


def _pair_data(left, right, code):
    bases, _, (src, dst, transition, nonsyn) = geometry(code)
    n = len(bases)
    counts = np.bincount(left * n + right, minlength=n * n).reshape(n, n)
    totals = counts.sum(axis=0) + counts.sum(axis=1)
    pi = np.ones(n)
    for col in bases.T:
        pi *= np.bincount(col, weights=totals)[col]
    pi /= pi.sum()
    # Restrict the chain to its positive-frequency states (including
    # unobserved intermediates). Keep the four exchangeability classes separate.
    active = np.flatnonzero(pi)
    rates = np.zeros((4, n, n))
    rates[2 * nonsyn.astype(int) + transition, src, dst] = pi[dst]
    rates = rates[:, active][:, :, active]
    flux = rates.sum(axis=2) @ pi[active]
    idx = np.arange(len(active))
    rates[:, idx, idx] = -rates.sum(axis=2)
    root = np.sqrt(pi[active])
    symmetric = rates * (root[:, None] / root)
    return counts[np.ix_(active, active)], symmetric, flux


def _likelihood(params, counts, rates, flux):
    """Log-scale gradient via the adjoint Frechet derivative of exp(tQ)."""
    t, kappa, omega = np.exp(params)
    multipliers = np.array([1.0, kappa, omega, kappa * omega])
    scale = t / (multipliers @ flux)
    coefficients = multipliers * scale
    generator = (coefficients @ rates.reshape(4, -1)).reshape(counts.shape)
    values, vectors = np.linalg.eigh(generator)
    exponential = np.exp(values)
    transition = (vectors * exponential) @ vectors.T
    observed = counts > 0
    probs = transition[observed]
    # The omitted stationary-frequency terms are constant for this pair.
    if probs.min() < 1e-5:
        # Spectral reconstruction loses relative precision on rare, multi-hit
        # changes. Direct scaling and squaring avoids subtracting large terms.
        probs = expm(generator)[observed]
    if (probs <= 0).any():
        return np.inf, np.zeros(3)
    score = -(counts[observed] @ np.log(probs))
    delta = values[:, None] - values
    divided = np.divide(
        exponential[:, None] - exponential,
        delta,
        out=(exponential[:, None] + exponential) * 0.5,
        where=np.abs(delta) > 1e-8,
    )
    adjoint = np.zeros_like(transition)
    adjoint[observed] = -counts[observed] / probs
    gradient = vectors @ (divided * (vectors.T @ adjoint @ vectors)) @ vectors.T
    products = coefficients * (rates.reshape(4, -1) @ gradient.ravel())
    slope = products.sum()
    products -= slope * coefficients * flux / t
    return score, np.array(
        [slope, products[1] + products[3], products[2] + products[3]]
    )


def fit_pair(left, right, code):
    keep = (left >= 0) & (right >= 0)
    n = int(keep.sum())
    if not n:
        return dict(status="no_aligned_codons", codons=0)
    left, right = left[keep], right[keep]
    counts, rates, flux = _pair_data(left, right, code)
    if flux[:2].sum() == 0:
        return dict(status="no_synonymous_sites", codons=n)
    if np.array_equal(left, right):
        return dict(status="identical", codons=n, Ks=0.0, Ka=0.0)
    if flux[2:].sum() == 0:
        return dict(status="no_nonsynonymous_sites", codons=n)
    initial = np.log([np.mean(left != right), 2.0, 0.4])
    bounds = np.log([[1e-5, 50.0], [0.4, 999.0], [0.001, 99.0]])
    result = minimize(
        _likelihood,
        initial,
        args=(counts, rates, flux),
        method="L-BFGS-B",
        jac=True,
        bounds=bounds,
        options={"ftol": 1e-11, "gtol": 1e-6},
    )
    projected = result.x - np.clip(result.x - result.jac, *bounds.T)
    if (
        not result.success
        or not np.isfinite(result.fun)
        or not (np.abs(projected) < 1e-3).all()
    ):
        return dict(status="fit_failed", codons=n)
    t, kappa, omega = np.exp(result.x)
    if t >= 50.0 - 1e-6:
        return dict(status="saturated", codons=n)
    syn, non = flux.reshape(2, 2) @ [1.0, kappa]
    ks = t * (syn + non) / (3 * (syn + omega * non))
    return dict(
        status="ok",
        codons=n,
        Ks=float(ks),
        Ka=float(ks * omega),
        Omega=float(omega),
        kappa=float(kappa),
    )

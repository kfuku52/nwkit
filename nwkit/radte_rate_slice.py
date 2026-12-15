"""One-age conditional support sets for an independent relaxed clock."""

import numpy as np
from scipy.stats import chi2

from nwkit._kernels import rate_slice_endpoints


def validate_rate_slice_model(rho, marginal):
    if rho or marginal:
        raise ValueError(
            "rate-slice requires independent rates and branch-only or joint-map inference. "
            "For sequences use --inference joint-map, or choose --uncertainty profile."
        )


def rate_slice_intervals(fit, problem, level=0.95):
    """Hold fitted substitution lengths, other ages and clock parameters fixed.

    Changing one age changes only incident log rates. Under an independent
    clock the log density differences are additive, even for shared groups.
    Each edge contributes to two *separate* one-dimensional slices.
    """
    if not 0 < level < 1:
        raise ValueError("Interval level must be between zero and one.")
    validate_rate_slice_model(problem.rho, getattr(problem, "marginal", False))
    c, free, ages = problem.chronology, problem.free, fit.ages
    fit.interval_lower = fit.interval_upper = None
    if not len(free):
        fit.interval_lower, fit.interval_upper = ages.copy(), ages.copy()
        fit.interval_status = "fixed-ages"
        return
    if fit.log_rate_sd == 0:
        fit.interval_status = "unavailable-strict-clock-limit"
        return
    lower, upper = c.lower.copy(), c.upper.copy()
    p, q = c.constraint_parent, c.constraint_child
    np.maximum.at(lower, p, ages[q] + c.min_duration)
    np.minimum.at(upper, q, ages[p] - c.min_duration)
    # CSR rows collect all incident edges, including those of repeated
    # gene copies sharing one species age. Fixed groups retain point ages.
    design = problem.age_gradient_design.tocsr()
    edges = design.indices
    neighbor = ages[np.where(design.data > 0, c.child[edges], c.parent[edges])]
    residual = np.log(fit.rates[edges]) - fit.log_rate_mean
    threshold = chi2.ppf(level, 1) * fit.log_rate_sd**2
    limited = rate_slice_endpoints(
        free,
        np.asarray(design.indptr, dtype=np.intp),
        neighbor,
        residual,
        ages,
        lower,
        upper,
        threshold,
    )
    fit.interval_lower, fit.interval_upper = lower, upper
    fit.interval_status = "conditional-rate-slice"
    if limited:
        fit.interval_status += "-domain-limited"
    fit.diagnostics.append("rate_slice_fixed_lengths_other_ages_and_clock_parameters")

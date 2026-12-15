"""One-age conditional support sets for an independent relaxed clock."""

import numpy as np
from scipy.stats import chi2


def _slice_end(ages, limit, difference):
    """Bracket outward from each estimate, then bisect all brackets together."""
    inner = ages.copy()
    outer = limit.copy()
    found = np.zeros(len(ages), dtype=bool)
    # A zero at the hard endpoint is also a valid crossing.
    for fraction in (
        1 / 32,
        1 / 16,
        1 / 8,
        1 / 4,
        1 / 2,
        3 / 4,
        7 / 8,
        15 / 16,
        31 / 32,
        1,
    ):
        trial = ages + fraction * (limit - ages) if fraction < 1 else limit
        crossed = ~found & (difference(trial) >= 0)
        outer[crossed] = trial[crossed]
        found |= crossed
        if found.all():
            break
        inner[~found] = trial[~found]
    if found.any():
        for _ in range(48):
            middle = inner + (outer - inner) * 0.5
            above = difference(middle) >= 0
            outer[above] = middle[above]
            inner[~above] = middle[~above]
    return outer, not found.all()


def rate_slice_intervals(fit, problem, level=0.95):
    """Hold fitted substitution lengths, other ages and clock parameters fixed.

    Changing one age changes only incident log rates. Under an independent
    clock the log density differences are additive, even for shared groups.
    Each edge contributes to two *separate* one-dimensional slices.
    """
    if not 0 < level < 1:
        raise ValueError("Interval level must be between zero and one.")
    if problem.rho or getattr(problem, "marginal", False):
        raise ValueError(
            "rate-slice requires independent rates and branch-only or joint-map inference."
        )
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
    if np.any(lower[free] > ages[free] + 1e-10) or np.any(
        upper[free] < ages[free] - 1e-10
    ):
        raise ValueError("Fitted ages violate rate-slice chronology bounds.")
    # CSR rows enumerate the branches incident on each free age.
    design = problem.age_gradient_design.tocsr()
    group = np.repeat(np.arange(len(free)), np.diff(design.indptr))
    edges = design.indices
    center = ages[free]
    neighbor = np.where(design.data > 0, ages[c.child[edges]], ages[c.parent[edges]])
    log_duration = np.log(c.durations(ages)[edges])
    residual = np.log(fit.rates[edges]) - fit.log_rate_mean
    threshold = chi2.ppf(level, 1) * fit.log_rate_sd**2

    def difference(trial):
        change = log_duration - np.log(design.data * (trial[group] - neighbor))
        return (
            np.bincount(
                group, weights=change * (2 * residual + change), minlength=len(free)
            )
            - threshold
        )

    left, left_limited = _slice_end(center, np.minimum(lower[free], center), difference)
    right, right_limited = _slice_end(
        center, np.maximum(upper[free], center), difference
    )
    fit.interval_lower, fit.interval_upper = ages.copy(), ages.copy()
    fit.interval_lower[free], fit.interval_upper[free] = left, right
    fit.interval_status = "conditional-rate-slice"
    if left_limited or right_limited:
        fit.interval_status += "-domain-limited"
    fit.diagnostics.append("rate_slice_fixed_lengths_other_ages_and_clock_parameters")

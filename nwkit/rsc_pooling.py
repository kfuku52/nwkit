"""Exploratory Gaussian pooling of RSC slopes with shared species-event shocks."""

import math
from collections.abc import Mapping

import numpy as np
import pandas as pd
from scipy import linalg
from scipy.stats import norm

from nwkit.rsc_inference import _Design, _finite, _label, _orientations, _probability


def family_event_loadings(families):
    """Return raw slopes and signed sum(L_i) by family and original event ID.

    Supply a mapping from family labels to single-trait design frames in common
    units with consistent signed daughters. Missing events have loading zero.
    """
    if (
        not isinstance(families, Mapping)
        or not families
        or not all(map(_label, families))
    ):
        raise ValueError("Supply a nonempty mapping from family labels to design rows.")
    slopes, loadings = {}, {}
    orientations: dict[str, tuple[str, str]] = {}
    parents: dict[str, str] = {}
    source = None
    for name, rows in families.items():
        design = _Design(rows)
        design.require_support()
        identity = tuple(
            rows[key].iat[0] if key in rows else None
            for key in ("predictor_tree_id", "predictor")
        )
        if source is not None and identity != source:
            raise ValueError(
                "Use the same predictor and predictor tree across families."
            )
        source = identity
        for event, sides in _orientations(rows).items():
            if orientations.setdefault(event, sides) != sides:
                raise ValueError(
                    "Inconsistent species event orientation across families."
                )
            for side in sides:
                if parents.setdefault(side, event) != event:
                    raise ValueError("Inconsistent parent event for a species clade.")
        slopes[name] = design.summary()["coefficient"]
        loadings[name] = {
            e: _finite(value / design.total, "event loading")
            for e, value in design.signed_x.items()
        }
    matrix = pd.DataFrame.from_dict(loadings, orient="index").fillna(0.0)
    return pd.Series(slopes, name="coefficient"), matrix.loc[list(slopes)]


def _conditional_moments(b, shocks, tau_squared, variances):
    # Combine u and residual error before conditioning. Given their sum,
    # E[u_f] is the fraction w_f of it, with variance w_f V_f. Compute
    # both weights directly so the smaller one survives extreme ratios.
    n = len(b)
    tau, residual_sd = math.sqrt(tau_squared), np.sqrt(variances)
    scale = np.hypot(tau, residual_sd)
    w, v = (tau / scale) ** 2, (residual_sd / scale) ** 2
    factor = np.column_stack((shocks, np.diag(scale)))
    # b = 1*mu + B h, h ~ N(0,I). Under a flat prior on mu, condition h on
    # F-1 differences from a precise reference. Then mu = b_ref - B_ref h.
    ref = int(np.argmin(scale))
    targets = v[:, None] * factor[ref]
    targets[:, : shocks.shape[1]] += w[:, None] * shocks
    targets = np.vstack((factor[ref], targets))
    means = np.r_[b[ref], v * b[ref] + w * b]
    if n > 1:
        others = np.arange(n) != ref
        basis, upper = linalg.qr((factor[others] - factor[ref]).T, mode="economic")
        scores = linalg.solve_triangular(upper, b[others] - b[ref], trans="T")
        projected = targets @ basis
        means -= projected @ scores
        targets -= projected @ basis.T
    sd = np.array([linalg.norm(row) for row in targets])
    sd[1:] = np.hypot(sd[1:], tau * (residual_sd / scale))
    event_sd = linalg.norm(targets[0, : shocks.shape[1]])
    return means, sd, event_sd


def pool_families(
    families, *, family_variances, tau_squared, shock_variance, confidence_level=0.95
):
    """Condition on known independent residual, family and event variances.

    family_variances maps every family to its positive slope-error variance
    excluding shared shocks. tau_squared and shock_variance may be zero.
    Returns the flat-prior GLS grand mean and marginal posterior summaries
    of mu + u_f, integrating uncertainty in mu. Families remain dependent.
    """
    level = _probability(confidence_level)
    tau_squared = _finite(tau_squared, "tau_squared")
    shock_variance = _finite(shock_variance, "shock_variance")
    if min(tau_squared, shock_variance) < 0:
        raise ValueError("Family and shock variance components must be nonnegative.")
    slopes, loadings = family_event_loadings(families)
    if not isinstance(family_variances, Mapping) or set(family_variances) != set(
        slopes.index
    ):
        raise ValueError("Supply a variance for exactly each family.")
    variances = np.array(
        [_finite(family_variances[f], "family variance") for f in slopes.index]
    )
    if np.any(variances <= 0):
        raise ValueError("Residual family variances must be positive.")
    a = loadings.to_numpy()
    means, sd, event_sd = _conditional_moments(
        slopes.to_numpy(), math.sqrt(shock_variance) * a, tau_squared, variances
    )
    margin = norm.isf((1 - level) / 2) * sd[1:]
    estimates = slopes.to_frame().assign(
        residual_variance=variances,
        pooled_mean=means[1:],
        conditional_sd=sd[1:],
        ci_lower=means[1:] - margin,
        ci_upper=means[1:] + margin,
    )
    counts = np.count_nonzero(a, axis=0)
    # A change of predictor units must not change the column-space diagnostic.
    sizes = np.max(np.abs(a), axis=0)
    scaled = a / np.where(sizes > 0, sizes, 1.0)
    return dict(
        grand_mean=means[0],
        grand_sd=sd[0],
        families=estimates,
        loadings=loadings,
        confidence_level=level,
        tau_squared=tau_squared,
        shock_variance=shock_variance,
        n_shared_events=int(np.count_nonzero(counts > 1)),
        n_distinct_loading_profiles=len(loadings.drop_duplicates()),
        grand_event_sd=event_sd,
        grand_mean_in_event_span=bool(
            np.linalg.matrix_rank(scaled)
            == np.linalg.matrix_rank(np.column_stack((scaled, np.ones(len(a)))))
        ),
    )

"""Mean-one site mixtures for discrete characters and sequence likelihoods."""

import numpy as np


def normalized_log_mixture(log_rates, logits):
    """Positive relative rates and weights, with no common length scale."""
    weights = np.exp(logits - float(np.max(logits)))
    weights /= float(weights.sum())
    rates = np.exp(log_rates - float(np.max(log_rates)))
    rates /= float(weights @ rates)
    return rates, weights


def fixed_mixture(rates, weights, categories):
    """Normalize matched pairs without overflowing either input sum."""
    rates, weights = (np.asarray(a, dtype=float) for a in (rates, weights))
    if rates.shape != (categories,) or weights.shape != rates.shape:
        raise ValueError("FreeRate requires one rate and weight per category.")
    if not np.isfinite(rates).all() or np.any(rates < 0) or not np.any(rates > 0):
        raise ValueError("FreeRate rates must be finite, nonnegative and not all zero.")
    if not np.isfinite(weights).all() or np.any(weights <= 0):
        raise ValueError("FreeRate weights must be finite and positive.")
    # In log space even inputs near DBL_MAX need no intermediate rate * weight.
    with np.errstate(divide="ignore", over="ignore", under="ignore", invalid="ignore"):
        normalized, probabilities = normalized_log_mixture(
            np.log(rates), np.log(weights)
        )
    if (
        not np.isfinite(normalized).all()
        or (probabilities == 0).any()
        or np.any((rates > 0) & (normalized == 0))
    ):
        raise ValueError("FreeRate mixture exceeds the supported numeric range.")
    return normalized, probabilities


def effective_mixture(rates, weights, invariant_fraction):
    """Include invariant sites while retaining the overall length unit."""
    if invariant_fraction is None or invariant_fraction == 0:
        return rates, weights
    if not 0 < invariant_fraction < 1:
        raise ValueError("Invariant fraction must be in [0, 1).")
    variable = 1 - invariant_fraction
    with np.errstate(over="ignore"):
        scaled = rates / variable
    if not np.isfinite(scaled).all() or (weights * variable == 0).any():
        raise ValueError("Invariant-site mixture exceeds the supported numeric range.")
    return np.r_[0.0, scaled], np.r_[invariant_fraction, weights * variable]


def mixture_gradient(mass, scores, rates, weights, invariant, *, free, fit_invariant):
    """Log likelihood derivatives for anchored log ratios and the +I logit.

    mass is posterior pattern count. scores is the category branch score
    dotted with the branch lengths, i.e. the derivative in log site rate.
    Changing weights also changes every rate via the mean-one constraint.
    """
    result = []
    scale_score = float(scores.sum())
    if fit_invariant:
        result.append(mass[0] - invariant * mass.sum() + invariant * scale_score)
    if free:
        offset = int(bool(invariant))
        rate_score = scores[offset:] - (weights * rates) * scale_score
        weight_score = mass[offset:] - weights * mass[offset:].sum()
        weight_score -= weights * (rates - 1.0) * scale_score
        result.extend(rate_score[:-1])
        result.extend(weight_score[:-1])
    return np.asarray(result)


class MixtureFit:
    """Parameters after branch lengths and any finite-differenced substitution axes."""

    def __init__(self, likelihood, fit_free, fit_invariant):
        self.likelihood = likelihood
        self.free = fit_free
        self.invariant = fit_invariant
        self.names: list[str] = []
        self.initial: list[float] = []
        self.bounds: list[tuple[float, float]] = []
        if fit_invariant:
            p = likelihood.invariant_fraction
            if p is None or not 0 < p < 1:
                raise ValueError("Fitting +I requires an interior starting fraction.")
            self.initial.append(float(np.log(p / (1 - p))))
            self.bounds.append((-18.0, float(np.log(99.0))))
            self.names.append("invariant_fraction")
        if fit_free:
            if likelihood.rate_mixture != "free" or np.any(
                likelihood.variable_rates <= 0
            ):
                raise ValueError("Fitting FreeRate requires positive starting rates.")
            for values, label in [
                (likelihood.variable_rates, "free_rate"),
                (likelihood.variable_weights, "free_weight"),
            ]:
                for i, ratio in enumerate(np.log(values[:-1]) - np.log(values[-1])):
                    self.initial.append(float(ratio))
                    self.bounds.append((-16.0, 16.0))
                    self.names.append(f"{label}_{i + 1}")

    def assign(self, x):
        likelihood = self.likelihood
        if self.invariant:
            likelihood.invariant_fraction = float(1 / (1 + np.exp(-x[0])))
        if self.free:
            rate, weight = np.split(x[int(self.invariant) :], 2)
            likelihood.variable_rates, likelihood.variable_weights = (
                normalized_log_mixture(np.append(rate, 0.0), np.append(weight, 0.0))
            )

    def gradient(self, mass, scores):
        likelihood = self.likelihood
        return mixture_gradient(
            mass,
            scores,
            likelihood.variable_rates,
            likelihood.variable_weights,
            likelihood.invariant_fraction,
            free=self.free,
            fit_invariant=self.invariant,
        )

    def starts(self, initial):
        yield initial
        if self.free:
            # A second, narrower spread with unequal weights avoids starting
            # both searches along the equal-probability gamma submodel.
            alternative = initial.copy()
            size = len(self.likelihood.variable_rates) - 1
            alternative[-2 * size : -size] = np.log(np.linspace(0.4, 1, size + 1)[:-1])
            alternative[-size:] = np.linspace(1, 0, size + 1)[:-1]
            yield alternative

"""Native RADTE substitution-model modifiers and reported site categories."""

import re

import numpy as np

from nwkit.radte_codon import CODON_MODELS


def _modifiers(base, tokens):
    frequency = None
    invariant = False
    rate = None
    for token in tokens:
        if token == "i" and not invariant:
            invariant = True
        elif token in {"f", "fq", "f1x4", "f3x4"} and frequency is None:
            frequency = token
        elif re.fullmatch("[rg]([1-9][0-9]*)?", token) and rate is None:
            rate = token
        else:
            raise ValueError(
                f"Unsupported or conflicting native model modifier '+{token}'."
            )
    if frequency == "f" and base == "lg":
        base, frequency = "lg-f", None
    if frequency and base not in CODON_MODELS:
        raise ValueError("Frequency modifiers require LG+F or a codon model.")
    return base, frequency, rate, invariant


def _vector(value):
    if value is None:
        return None
    try:
        return [float(x) for x in value.split(",")]
    except ValueError as exc:
        raise ValueError("FreeRate lists require comma-separated numbers.") from exc


def native_model_options(args, model):
    base, *tokens = model.lower().split("+")
    if (
        base
        not in {"hky", "jc69", "f81", "gtr", "lg", "lg-f", "poisson"} | CODON_MODELS
    ):
        raise ValueError(f"Unsupported native substitution model '{base}'.")
    base, frequency, rate, invariant = _modifiers(base, tokens)
    if frequency and args.codon_frequencies is not None:
        raise ValueError("Specify codon frequencies once.")
    free = rate is not None and rate.startswith("r")
    if rate or invariant:
        if args.gamma_categories is not None:
            raise ValueError("Omit --gamma-categories with a site-rate suffix.")
        if args.gamma_shape is not None and (not rate or free):
            raise ValueError("--gamma-shape requires gamma site rates.")
        categories = int(rate[1:] or "4") if rate else 1
        if rate and not 2 <= categories <= 1024:
            raise ValueError("Use 2 to 1024 categories for +Rk or +Gk.")
    else:
        categories = args.gamma_categories if args.gamma_categories is not None else 4
    rates = _vector(getattr(args, "free_rate_rates", None))
    weights = _vector(getattr(args, "free_rate_weights", None))
    if not free and (rates is not None or weights is not None):
        raise ValueError("FreeRate vectors require +Rk.")
    p = getattr(args, "invariant_fraction", None)
    if p is not None and not invariant:
        raise ValueError("--invariant-fraction requires +I.")
    return dict(
        model=base,
        sequence_threads=getattr(args, "sequence_threads", None)
        if getattr(args, "sequence_threads", None) is not None
        else 1,
        kappa=args.kappa if args.kappa is not None else 2.0,
        gamma_shape=args.gamma_shape if args.gamma_shape is not None else 1.0,
        gamma_categories=categories,
        rate_mixture="free" if free else "gamma",
        free_rates=rates,
        free_weights=weights,
        invariant_fraction=0.1 if invariant and p is None else p,
        codon_frequencies=frequency or args.codon_frequencies,
    )


def site_metadata(exact):
    order = np.argsort(exact.rates, kind="stable")
    result = dict(
        rate_mixture=exact.rate_mixture
        if len(exact.variable_rates) > 1
        else "constant",
        rate_categories=len(exact.variable_rates),
        category_rates=exact.rates[order].tolist(),
        category_weights=exact.weights[order].tolist(),
        invariant_fraction=exact.invariant_fraction,
        invariant_estimated=exact.fit_settings.get("fit_invariant", False),
    )
    if exact.rate_mixture == "free":
        order = np.argsort(exact.variable_rates, kind="stable")
        rates = exact.variable_rates[order]
        result.update(
            free_rates=rates.tolist(),
            free_weights=exact.variable_weights[order].tolist(),
            free_rate_estimated=exact.fit_settings.get("fit_free", False),
            indistinguishable_categories=bool(
                np.any(np.isclose(rates[:-1], rates[1:], rtol=1e-6, atol=1e-10))
                or (exact.invariant_fraction and rates[0] <= 1e-10)
            ),
        )
    else:
        result.update(
            gamma_shape=exact.gamma_shape,
            gamma_categories=exact.gamma_categories,
            gamma_rates=exact.variable_rates.tolist(),
        )
    return result

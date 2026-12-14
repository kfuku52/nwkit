"""Unclocked nuisance-model estimation before conditional sequence dating."""

import numpy as np
from scipy.optimize import minimize

from nwkit.fasta import iter_fasta
from nwkit.radte_sequence import DNA_CODES
from nwkit.site_rates import MixtureFit


def default_sequence_model(path):
    ignored = str.maketrans("", "", "".join(DNA_CODES) + " \t")
    protein = False
    with open(path, encoding="utf-8") as handle:
        for record in iter_fasta(handle):
            if not protein:
                sequence = "".join(record.raw.splitlines()[1:]).upper()
                protein = bool(sequence.translate(ignored))
    return "lg" if protein else "gtr"


def unrooted_lengths(likelihood, lengths):
    roots = {likelihood.edge_id[n] for n in likelihood.chronology.gene.children}
    mapping, next_id = [], 1
    for index in range(len(lengths)):
        if index in roots:
            mapping.append(0)
        else:
            mapping.append(next_id)
            next_id += 1
    mapping = np.asarray(mapping)
    combined = np.bincount(mapping, weights=lengths)
    fractions = lengths / combined[mapping]
    return mapping, combined, fractions


def fit_sequence_model(
    likelihood,
    lengths,
    *,
    fit_kappa=False,
    fit_omega=False,
    fit_gamma=False,
    fit_gtr=False,
    fit_free=False,
    fit_invariant=False,
    maxiter=1000,
):
    likelihood.fit_settings = dict(
        fit_kappa=fit_kappa,
        fit_omega=fit_omega,
        fit_gamma=fit_gamma,
        fit_gtr=fit_gtr,
        fit_free=fit_free,
        fit_invariant=fit_invariant,
    )
    settings: list[tuple[str, int | None, float, float, float]] = []
    if fit_kappa:
        settings.append(
            ("kappa", None, np.log(likelihood.kappa), np.log(0.05), np.log(100))
        )
    if fit_omega:
        settings.append(
            ("omega", None, np.log(likelihood.omega), np.log(0.001), np.log(100))
        )
    if fit_gtr:
        likelihood.exchangeabilities /= likelihood.exchangeabilities[-1]
        for j in range(5):
            settings.append(
                (
                    "exchangeabilities",
                    j,
                    np.log(likelihood.exchangeabilities[j]),
                    np.log(0.01),
                    np.log(100),
                )
            )
    if fit_gamma and likelihood.rate_mixture == "free":
        raise ValueError("Gamma and FreeRate cannot be fitted together.")
    if fit_gamma and likelihood.gamma_categories > 1:
        settings.append(
            (
                "gamma_shape",
                None,
                np.log(likelihood.gamma_shape),
                np.log(0.02),
                np.log(50),
            )
        )
    mapping, combined, fractions = unrooted_lengths(likelihood, np.asarray(lengths))
    count = len(combined)
    mixture = MixtureFit(likelihood, fit_free, fit_invariant)
    # With thousands of short branches the log-length score vanishes
    # prematurely near the lower bound. Square roots stabilize the local
    # information for rare changes. Keep the original physical bounds.
    large = count > 600
    initial = np.concatenate(
        [
            np.sqrt(combined) if large else np.log(combined),
            [s[2] for s in settings],
            mixture.initial,
        ]
    )
    # For a shared log parameter the information accumulates over the
    # total length. The factor four is from d log(t) / d sqrt(t).
    shared_scale = np.sqrt(max(1.0, combined.sum() / 4.0)) if large else 1.0
    shared_bounds = [(s[3], s[4]) for s in settings] + mixture.bounds
    branch_bounds = (np.exp(-9.0), np.exp(2.0)) if large else (-18.0, 4.0)
    bounds = [branch_bounds] * count + [
        (lo * shared_scale, hi * shared_scale) for lo, hi in shared_bounds
    ]

    def branch_values(x):
        return x[:count] ** 2 if large else np.exp(x[:count])

    def assign(parameters):
        mixture.assign(parameters[len(settings) :])
        for value, (attribute, index, _, _, _) in zip(
            parameters[: len(settings)], settings, strict=True
        ):
            if index is None:
                setattr(likelihood, attribute, float(np.exp(value)))
            else:
                getattr(likelihood, attribute)[index] = np.exp(value)
        likelihood.update_parameters()

    def objective(x):
        shared = x[count:] / shared_scale
        assign(shared)
        branch_lengths = branch_values(x)[mapping] * fractions
        nll, branch_gradient, mass, scores = likelihood._evaluate(branch_lengths, True)
        gradient = np.zeros(len(x))
        gradient[:count] = np.bincount(
            mapping, weights=branch_gradient * branch_lengths
        )
        if large:
            gradient[:count] *= 2 / x[:count]
        gradient[count + len(settings) :] = -mixture.gradient(mass, scores)
        for j in range(len(settings)):
            plus, minus = shared.copy(), shared.copy()
            plus[j] += 1e-4
            minus[j] -= 1e-4
            assign(plus)
            above = likelihood.negative_log_likelihood(branch_lengths)
            assign(minus)
            below = likelihood.negative_log_likelihood(branch_lengths)
            gradient[count + j] = (above - below) / 2e-4
        assign(shared)
        gradient[count:] /= shared_scale
        return nll, gradient

    def scaled_starts():
        for start in mixture.starts(initial):
            point = start.copy()
            point[count:] *= shared_scale
            yield point

    results = [
        minimize(
            objective,
            start,
            jac=True,
            method="L-BFGS-B",
            bounds=bounds,
            options={"maxiter": maxiter, "ftol": 1e-11, "gtol": 1e-4},
        )
        for start in scaled_starts()
    ]
    converged = [r for r in results if r.success and np.isfinite(r.fun)]
    if not converged:
        raise ValueError(
            "Unclocked sequence fit did not converge: " + str(results[0].message)
        )
    result = min(converged, key=lambda r: r.fun)
    shared = result.x[count:] / shared_scale
    assign(shared)
    unrooted = branch_values(result.x)
    likelihood.initial_lengths = unrooted[mapping] * fractions
    labels = [s[0] for s in settings] + mixture.names
    active = [
        label
        for label, value, (low, high) in zip(labels, shared, shared_bounds, strict=True)
        if min(abs(value - low), abs(value - high)) < 1e-4
    ]
    return dict(
        status="estimated-unclocked-conditional-model"
        if labels
        else "estimated-unclocked-lengths-fixed-substitution-model",
        objective=float(result.fun),
        starts=len(results),
        converged_starts=len(converged),
        iterations=int(result.nit),
        boundary_parameters=sorted(set(active)),
        boundary_unrooted_branches=[
            j
            for j, value in enumerate(np.log(unrooted) if large else result.x[:count])
            if min(abs(value + 18.0), abs(value - 4.0)) < 1e-4
        ],
    )

"""Unclocked nuisance-model estimation before conditional sequence dating."""

import numpy as np
from scipy.optimize import minimize

from nwkit.fasta import iter_fasta, open_fasta_text
from nwkit.radte_initial import parse_initial_model
from nwkit.radte_sequence import DNA_CODES
from nwkit.site_rates import MixtureFit, fixed_mixture


def default_sequence_model(path):
    ignored = str.maketrans("", "", "".join(DNA_CODES) + " \t")
    protein = False
    with open_fasta_text(path) as handle:
        for record in iter_fasta(handle):
            if not protein:
                sequence = "".join(record.raw.splitlines()[1:]).upper()
                protein = bool(sequence.translate(ignored))
    return "lg" if protein else "gtr"


def default_lg_freerate(args, base):
    """Only automatic protein detection without explicit gamma controls uses LG+R4."""
    return (
        base == "lg"
        and args.substitution_model is None
        and args.gamma_categories is None
        and args.gamma_shape is None
    )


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


def _initial_parameters(model, likelihood):
    categories = likelihood.gamma_categories
    exchanges, params = parse_initial_model(
        model, categories, base=likelihood.model, mixture=likelihood.rate_mixture
    )
    blocks = []
    if exchanges:
        blocks.append(np.asarray(exchanges))
    if likelihood.rate_mixture == "free":
        rates, weights = fixed_mixture(params[1::2], params[::2], categories)
        order = np.argsort(rates, kind="stable")
        blocks.extend([rates[order], weights[order]])
    # GTR and FreeRate use anchored ratios. Gamma shape is a single log parameter.
    with np.errstate(over="ignore", divide="ignore"):
        values = [a[:-1] / a[-1] for a in blocks]
        if likelihood.rate_mixture == "gamma":
            values.append(np.asarray(params))
        point = np.log(np.concatenate(values))
    if not np.isfinite(point).all():
        raise ValueError("--initial-model ratios exceed the supported numeric range.")
    return point


def _codon_coordinates(likelihood, bounds):
    from nwkit.mapdnds_pruning import use_tiles

    if not use_tiles(likelihood):
        return 1.0, bounds
    # In sqrt(length) coordinates the Poisson information per site is
    # four. Without scaling, the initial L-BFGS-B step can hit all shared
    # bounds and return to the start with spurious convergence.
    scale = 2.0 * np.sqrt(likelihood.counts.sum())
    return scale, [(lo * scale, hi * scale) for lo, hi in bounds]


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
    initial_model=None,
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
    first_shared = None
    if initial_model is not None:
        if (
            likelihood.model not in {"gtr", "lg"}
            or fit_gtr != (likelihood.model == "gtr")
            or not (fit_free or (fit_gamma and likelihood.gamma_categories > 1))
            or likelihood.invariant_fraction is not None
        ):
            raise ValueError(
                "--initial-model requires native GTR or LG with estimated +Rk or "
                "+Gk, no +I and no fixed GTR exchangeabilities."
            )
        first_shared = _initial_parameters(initial_model, likelihood)
    # Log lengths can suppress scores for short edges. Square-root
    # coordinates improve conditioning in codon mapping and large trees
    # without changing the bounds on the physical branch lengths.
    use_codon_scores = (
        likelihood.codon_profile is not None and not mixture.names and not fit_gtr
    )
    sqrt_lengths = count > 600 or use_codon_scores
    initial = np.concatenate(
        [
            np.sqrt(combined) if sqrt_lengths else np.log(combined),
            [s[2] for s in settings],
            mixture.initial,
        ]
    )
    # For a shared log parameter the information accumulates over the
    # total length. The factor four is from d log(t) / d sqrt(t).
    shared_scale = np.sqrt(max(1.0, combined.sum() / 4.0)) if sqrt_lengths else 1.0
    shared_bounds = [(s[3], s[4]) for s in settings] + mixture.bounds
    branch_bounds = (np.exp(-9.0), np.exp(2.0)) if sqrt_lengths else (-18.0, 4.0)
    bounds = [branch_bounds] * count + [
        (lo * shared_scale, hi * shared_scale) for lo, hi in shared_bounds
    ]

    def branch_values(x):
        return x[:count] ** 2 if sqrt_lengths else np.exp(x[:count])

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

    coordinate_scale = 1.0
    if use_codon_scores:
        from nwkit.mapdnds_pruning import fit_scores

        shared_names = [s[0] for s in settings]
        coordinate_scale, bounds = _codon_coordinates(likelihood, bounds)

    def objective(x):
        if coordinate_scale != 1.0:
            x = x / coordinate_scale
        shared = x[count:] / shared_scale
        assign(shared)
        branch_lengths = branch_values(x)[mapping] * fractions
        if use_codon_scores:
            nll, branch_gradient, shared_gradient = fit_scores(
                likelihood, branch_lengths, shared_names
            )
        else:
            nll, branch_gradient, mass, scores = likelihood._evaluate(
                branch_lengths, True
            )
        gradient = np.zeros(len(x))
        gradient[:count] = np.bincount(
            mapping, weights=branch_gradient * branch_lengths
        )
        if sqrt_lengths:
            gradient[:count] *= 2 / x[:count]
        if use_codon_scores:
            gradient[count:] = shared_gradient / shared_scale
            gradient /= coordinate_scale
            return nll, gradient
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
        for index, start in enumerate(mixture.starts(initial)):
            point = start.copy()
            if index == 0 and first_shared is not None:
                # Keep the independent second start and any bootstrap refits intact.
                point[count:] = first_shared
            point[count:] *= shared_scale
            point *= coordinate_scale
            yield point

    results = [
        minimize(
            objective,
            start,
            jac=True,
            method="L-BFGS-B",
            bounds=bounds,
            options={
                "maxiter": maxiter,
                "ftol": 1e-11,
                "gtol": 1e-4 / coordinate_scale,
            },
        )
        for start in scaled_starts()
    ]
    converged = [r for r in results if r.success and np.isfinite(r.fun)]
    if not converged:
        raise ValueError(
            "Unclocked sequence fit did not converge: " + str(results[0].message)
        )
    result = min(converged, key=lambda r: r.fun)
    optimum = result.x / coordinate_scale
    shared = optimum[count:] / shared_scale
    assign(shared)
    unrooted = branch_values(optimum)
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
            for j, value in enumerate(
                np.log(unrooted) if sqrt_lengths else optimum[:count]
            )
            if min(abs(value + 18.0), abs(value - 4.0)) < 1e-4
        ],
    )

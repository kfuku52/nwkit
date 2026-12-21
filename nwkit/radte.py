"""Native Reconciliation-Assisted Divergence Time Estimation entry point."""

import json
import sys
import time
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

from nwkit import __version__
from nwkit.clade_index import CladeIndex
from nwkit.file_paths import sha256_file
from nwkit.output_transaction import output_transaction, validate_output_targets
from nwkit.radte_codon import CODON_MODELS
from nwkit.radte_inputs import read_inputs
from nwkit.radte_model import fit_dates, laplace_intervals
from nwkit.radte_sequence import (
    QuadraticLikelihood,
    SequenceLikelihood,
    build_quadratic,
)
from nwkit.radte_sequence_fit import (
    default_lg_freerate,
    default_sequence_model,
    fit_sequence_model,
)
from nwkit.radte_site_model import native_model_options, resolve_model, site_metadata
from nwkit.radte_studentized import studentized_intervals
from nwkit.radte_uncertainty import (
    ProfileApproximationError,
    bootstrap_intervals,
    profile_intervals,
)
from nwkit.util import (
    _serialize_newick_node_name,
    copy_tree_iteratively,
    read_tree,
    validate_outputs_do_not_replace_inputs,
)

RADTE_SUFFIXES = {
    "tree": ".dated.nwk",
    "nodes": ".nodes.tsv",
    "species": ".species.tsv",
    "events": ".events.tsv",
    "groups": ".shared-ages.tsv",
    "samples": ".age-samples.tsv",
    "conditional_intervals": ".conditional-intervals.tsv",
    "uncertainty_components": ".uncertainty-components.tsv",
    "likelihood": ".likelihood.json",
    "paml_trace": ".mcmctree-trace.tsv",
    "manifest": ".manifest.json",
}
RADTE_INPUTS = (
    "gene_tree",
    "generax_nhx",
    "reconciliation_species_tree",
    "species_tree",
    "notung_parsable",
    "reconciliation",
    "species_node_bounds_tsv",
    "species_node_intervals_tsv",
    "species_map_tsv",
    "alignment",
    "gene_tree_ensemble",
    "species_tree_ensemble",
    "likelihood_summary",
)


def radte_paths(prefix):
    if not isinstance(prefix, str) or prefix.strip() in {"", "-"}:
        raise ValueError("--out-prefix must be a nonempty filesystem prefix.")
    return {name: str(prefix) + suffix for name, suffix in RADTE_SUFFIXES.items()}


def validate_options(args):
    if args.seed < 0 or args.starts < 1 or args.maxiter < 1:
        raise ValueError(
            "Seed must be nonnegative; starts and maxiter must be positive."
        )
    if not 0 <= args.rate_correlation < 1:
        raise ValueError("--rate-correlation must satisfy 0 <= rho < 1.")
    if not 0 < args.interval_level < 1:
        raise ValueError("--interval-level must be between zero and one.")
    if args.rate_sd is not None and args.rate_sd < 0:
        raise ValueError("--rate-sd must be nonnegative.")
    if args.max_age is not None and args.max_age <= 0:
        raise ValueError("--max-age must be positive.")
    validate_backend_options(args)
    ensemble = bool(args.gene_tree_ensemble or args.species_tree_ensemble)
    if ensemble != (args.uncertainty == "input-ensemble"):
        raise ValueError(
            "Tree ensembles require --uncertainty input-ensemble, and that method requires an ensemble input."
        )
    if getattr(args, "ensemble_within_uncertainty", "none") != "none" and not ensemble:
        raise ValueError("--ensemble-within-uncertainty requires an input ensemble.")
    if args.gene_tree_ensemble and args.likelihood_summary:
        raise ValueError(
            "Gene-tree ensembles cannot reuse a single-tree likelihood summary; supply the alignment instead."
        )
    if args.alignment and args.likelihood_summary:
        raise ValueError("Choose --alignment or --likelihood-summary, not both.")
    if args.inference != "auto" and not (args.alignment or args.likelihood_summary):
        raise ValueError(
            "--inference is a sequence option; tree-only inference already integrates branch rates."
        )
    if args.inference == "marginal" and args.likelihood == "exact":
        raise ValueError(
            "--inference marginal requires a quadratic likelihood; choose auto or quadratic."
        )
    if (
        any(
            getattr(args, key, None) is not None
            for key in (
                "iqtree_model",
                "iqtree_executable",
                "iqtree_threads",
                "iqtree_interface",
                "iqtree_worker",
            )
        )
        and getattr(args, "sequence_engine", None) != "iqtree"
    ):
        raise ValueError("IQ-TREE controls require --sequence-engine iqtree.")
    if getattr(args, "sequence_engine", None) and args.backend != "native":
        raise ValueError("--sequence-engine requires --backend native.")
    native_controls = (
        "free_rate_rates",
        "free_rate_weights",
        "invariant_fraction",
        "sequence_threads",
    )
    if args.backend != "native" or getattr(args, "sequence_engine", None) == "iqtree":
        if getattr(args, "initial_model", None) is not None:
            raise ValueError("--initial-model requires native sequence inference.")
        if "+" in (args.substitution_model or "") or any(
            getattr(args, name, None) is not None for name in native_controls
        ):
            raise ValueError(
                "Native site modifiers require native sequence inference. For IQ-TREE use --model or --iqtree-model."
            )
    sequence_options = [
        *native_controls,
        "initial_model",
        "sequence_engine",
        "iqtree_model",
        "iqtree_executable",
        "iqtree_threads",
        "iqtree_interface",
        "iqtree_worker",
        "substitution_model",
        "kappa",
        "omega",
        "codon_frequencies",
        "genetic_code",
        "gamma_shape",
        "gamma_categories",
        "likelihood",
        "gtr_exchangeabilities",
    ]
    if not args.alignment and any(
        getattr(args, name, None) is not None for name in sequence_options
    ):
        raise ValueError(
            "Sequence model/likelihood options require --alignment; a summary already specifies its likelihood."
        )
    for name in RADTE_INPUTS:
        if getattr(args, name, None) == "-":
            raise ValueError(
                f"--{name.replace('_', '-')} requires a file path for reproducible RADTE inputs."
            )


def validate_backend_options(args):
    paml_options = [
        key
        for key, value in vars(args).items()
        if key.startswith("mcmctree_") and value is not None
    ]
    if args.backend == "native" and paml_options:
        raise ValueError("MCMCTree controls require --backend mcmctree.")
    if args.backend != "mcmctree":
        if args.uncertainty == "rate-slice":
            from nwkit.radte_rate_slice import validate_rate_slice_model

            validate_rate_slice_model(
                args.rate_correlation, args.inference == "marginal"
            )
        return
    if not args.alignment or args.likelihood_summary:
        raise ValueError(
            "MCMCTree requires --alignment and cannot use a native likelihood summary."
        )
    if (
        args.uncertainty != "none"
        or args.rate_sd is not None
        or args.rate_correlation != 0
        or args.inference != "auto"
    ):
        raise ValueError(
            "MCMCTree supplies its own clock, inference and posterior intervals; native options cannot be combined."
        )
    if any(
        getattr(args, key) is not None
        for key in [
            "kappa",
            "omega",
            "codon_frequencies",
            "genetic_code",
            "gtr_exchangeabilities",
            "gamma_shape",
            "gamma_categories",
            "likelihood",
        ]
    ):
        raise ValueError(
            "Native sequence-model controls cannot be used with the MCMCTree reference."
        )
    for key in paml_options:
        value = getattr(args, key)
        if key.endswith("_prior"):
            numbers = [float(item) for item in value.split()]
            if len(numbers) != 3 or not np.isfinite(numbers).all() or min(numbers) <= 0:
                raise ValueError(
                    f"--{key.replace('_', '-')} requires three finite positive numbers."
                )
            setattr(args, key, " ".join(format(item, ".15g") for item in numbers))
        elif key not in {"mcmctree_bin", "mcmctree_clock", "mcmctree_likelihood"}:
            if value < (0 if key == "mcmctree_burnin" else 1):
                raise ValueError(f"Invalid positive MCMCTree control: {key}")


def _edge_ids(c):
    index = CladeIndex(c.gene)
    return [index.clade_id_for_node(n) for n in c.edges]


def read_likelihood_summary(path, c):
    with open(path, encoding="utf-8") as handle:
        data = json.load(handle)
    if data.get("schema") != "nwkit-radte-quadratic-v1":
        raise ValueError("Unsupported or unavailable likelihood summary.")
    edge_ids = data["edge_ids"]
    expected = _edge_ids(c)
    if len(edge_ids) != len(set(edge_ids)) or set(edge_ids) != set(expected):
        raise ValueError(
            "Likelihood summary must match the rooted gene topology and all tip labels."
        )
    mapping = np.asarray(data["mapping"], dtype=int)
    center = np.asarray(data["center"], dtype=float)
    gradient = np.asarray(data["gradient"], dtype=float)
    hessian = np.asarray(data["hessian"], dtype=float)
    nll = float(data["nll"])
    size = len(expected) - 1
    if (
        center.shape != (size,)
        or gradient.shape != (size,)
        or hessian.shape != (size, size)
        or mapping.shape != (len(expected),)
        or set(mapping) != set(range(size))
        or not all(
            np.isfinite(x).all() for x in [center, gradient, hessian, np.array(nll)]
        )
        or not np.allclose(hessian, hessian.T, atol=1e-9)
        or np.linalg.eigvalsh(hessian)[0] <= 0
    ):
        raise ValueError(
            "Invalid likelihood summary dimensions, values, or positive-definite Hessian."
        )
    lookup = {key: i for i, key in enumerate(edge_ids)}
    mapping = mapping[[lookup[key] for key in expected]]
    roots = [i for i, n in enumerate(c.edges) if n.up is c.gene]
    counts = np.bincount(mapping)
    if mapping[roots[0]] != mapping[roots[1]] or sorted(counts) != [1] * (size - 1) + [
        2
    ]:
        raise ValueError("Likelihood summary must combine exactly the two root edges.")
    return QuadraticLikelihood(center, gradient, hessian, nll, mapping), data


def _likelihood_data(likelihood, c, metadata):
    if not isinstance(likelihood, QuadraticLikelihood):
        return dict(
            schema="nwkit-radte-likelihood-unavailable-v1",
            reason="exact-or-tree-only-mode",
        )
    return dict(
        schema="nwkit-radte-quadratic-v1",
        edge_ids=_edge_ids(c),
        mapping=likelihood.mapping.tolist(),
        center=likelihood.center.tolist(),
        gradient=likelihood.gradient.tolist(),
        hessian=likelihood.hessian.tolist(),
        nll=likelihood.nll,
        metadata=metadata,
    )


def _fit(c, args, likelihood):
    return fit_dates(
        c,
        rho=args.rate_correlation,
        likelihood=likelihood,
        rate_sd=args.rate_sd,
        starts=args.starts,
        maxiter=args.maxiter,
        seed=args.seed,
        inference=args.inference,
    )


def prepare_sequence_likelihood(c, args):
    if getattr(args, "sequence_engine", None) == "iqtree":
        from nwkit.radte_iqtree import prepare_iqtree

        exact, metadata = prepare_iqtree(c, args)
        metadata["alignment_sha256"] = sha256_file(args.alignment)
        return exact, metadata
    model = args.substitution_model or default_sequence_model(args.alignment)
    options = native_model_options(
        args, "lg+r4" if default_lg_freerate(args, model) else model
    )
    metadata = dict(model=options["model"])
    if args.kappa is not None and metadata["model"] not in {"hky", "gy94"}:
        raise ValueError("--kappa applies only to HKY or GY94.")
    codon = metadata["model"] in CODON_MODELS
    if args.omega is not None and metadata["model"] != "gy94":
        raise ValueError("--omega requires GY94.")
    if not codon and (
        args.codon_frequencies is not None or args.genetic_code is not None
    ):
        raise ValueError("Codon controls require a codon substitution model.")
    if codon:
        options.update(
            omega=args.omega if args.omega is not None else 0.5,
            genetic_code=args.genetic_code if args.genetic_code is not None else 1,
        )
    exchange = None
    if args.gtr_exchangeabilities is not None:
        if metadata["model"] != "gtr":
            raise ValueError(
                "--gtr-exchangeabilities requires --substitution-model gtr."
            )
        exchange = np.array(
            [float(value) for value in args.gtr_exchangeabilities.split(",")]
        )
    exact = SequenceLikelihood(c, args.alignment, exchangeabilities=exchange, **options)
    initial_lengths = np.array([n.dist for n in c.edges])
    metadata["prefit"] = fit_sequence_model(
        exact,
        initial_lengths,
        fit_kappa=metadata["model"] in {"hky", "gy94"} and args.kappa is None,
        fit_omega=metadata["model"] == "gy94" and args.omega is None,
        fit_gtr=metadata["model"] == "gtr" and exchange is None,
        fit_gamma=exact.rate_mixture == "gamma" and args.gamma_shape is None,
        fit_free=exact.rate_mixture == "free" and options["free_rates"] is None,
        fit_invariant=exact.invariant_fraction is not None
        and getattr(args, "invariant_fraction", None) is None,
        initial_model=getattr(args, "initial_model", None),
        maxiter=args.maxiter,
    )
    metadata.update(
        kappa=exact.kappa,
        **site_metadata(exact),
        frequencies=exact.pi.tolist(),
        exchangeabilities=exact.exchangeabilities.tolist()
        if exact.model == "gtr"
        else None,
        alignment_sha256=sha256_file(args.alignment),
    )
    if codon:
        metadata.update(
            omega=exact.omega if exact.model == "gy94" else None,
            genetic_code=exact.genetic_code,
            codon_frequencies=exact.codon_frequencies,
            branch_length_unit="nucleotide_changes_per_codon",
            alignment_codon_sites=int(exact.raw_matrix.shape[1]),
            kappa=exact.kappa if exact.model == "gy94" else None,
            codon_order=list(exact.states),
        )
    metadata["engine"] = "native"
    return exact, metadata


def run_dating(c, args):
    likelihood = None
    metadata = {}
    diagnostics = []
    if args.likelihood_summary:
        likelihood, data = read_likelihood_summary(args.likelihood_summary, c)
        metadata = dict(data.get("metadata", {}))
    elif args.alignment:
        exact, metadata = prepare_sequence_likelihood(c, args)
        initial_lengths = exact.initial_lengths
        likelihood = exact
        if args.likelihood != "exact":
            try:
                likelihood = build_quadratic(exact, initial_lengths, args.maxiter)
            except ValueError as exc:
                if args.likelihood == "quadratic" or args.inference == "marginal":
                    raise
                diagnostics.append("quadratic_unavailable_using_exact: " + str(exc))
    fit, problem = _fit(c, args, likelihood)
    if isinstance(likelihood, QuadraticLikelihood):
        lengths = fit.rates * c.scale * c.durations(fit.ages)
        if likelihood.exact is None:
            combined = np.bincount(likelihood.mapping, weights=lengths)
            if np.max(abs(np.log(combined) - likelihood.center)) > 0.5:
                raise ValueError(
                    "Summary-only solution left the local log-length trust region; rerun with --alignment."
                )
            diagnostics.append("summary_only_approximation_not_independently_verified")
        else:
            checks = (
                problem.approximation_checks(fit.parameters)
                if getattr(problem, "marginal", False)
                else [likelihood.check(lengths)]
            )
            valid = all(check[0] for check in checks)
            error = max(check[1] for check in checks)
            gradient_error = max(check[2] for check in checks)
            metadata["approximation_nll_error"] = error
            metadata["approximation_standardized_score_error"] = gradient_error
            if not valid:
                if args.likelihood == "quadratic" or args.inference == "marginal":
                    raise ValueError(
                        "Quadratic likelihood failed exact-value/gradient validation; use --likelihood exact or auto."
                    )
                diagnostics.append("quadratic_failed_validation_refitted_exact")
                likelihood = likelihood.exact
                fit, problem = _fit(c, args, likelihood)
    fit.diagnostics.extend(diagnostics)
    if args.uncertainty == "laplace":
        laplace_intervals(fit, problem, args.interval_level)
    elif args.uncertainty == "studentized":
        studentized_intervals(fit, problem, args.interval_level)
    elif args.uncertainty == "rate-slice":
        from nwkit.radte_rate_slice import rate_slice_intervals

        rate_slice_intervals(fit, problem, args.interval_level)
    elif args.uncertainty == "profile":
        profile_options = dict(
            level=args.interval_level,
            starts=args.starts,
            maxiter=args.maxiter,
            seed=args.seed,
        )
        try:
            profile_intervals(fit, problem, **profile_options)
        except ProfileApproximationError:
            if (
                args.likelihood == "quadratic"
                or args.inference == "marginal"
                or not isinstance(likelihood, QuadraticLikelihood)
                or likelihood.exact is None
            ):
                raise
            previous_attempts = fit.attempts
            previous_diagnostics = fit.diagnostics
            likelihood = likelihood.exact
            fit, problem = _fit(c, args, likelihood)
            fit.attempts = previous_attempts + fit.attempts
            fit.diagnostics.append("profile_quadratic_failed_validation_refitted_exact")
            fit.diagnostics.extend(
                "prior_quadratic_fit: " + item for item in previous_diagnostics
            )
            profile_intervals(fit, problem, **profile_options)
    elif args.uncertainty == "exact-log-duration":
        from nwkit.radte_exact_interval import exact_log_duration_intervals

        if not exact_log_duration_intervals(fit, problem, args.interval_level):
            raise ValueError(
                "exact-log-duration requires branch-only input, one free age and a linear log-duration contrast; use a supported interval method for this chronology."
            )
    elif args.uncertainty == "bootstrap":
        bootstrap_intervals(
            fit,
            problem,
            replicates=args.bootstrap_replicates,
            level=args.interval_level,
            rho=args.rate_correlation,
            starts=args.starts,
            maxiter=args.maxiter,
            seed=args.seed,
            rate_sd=args.rate_sd,
            workers=getattr(args, "bootstrap_workers", 1),
        )
    elif args.uncertainty == "input-ensemble":
        from nwkit.radte_ensemble import ensemble_intervals

        fit.ensemble_metadata = ensemble_intervals(c, fit, args)
    return fit, problem, _likelihood_data(likelihood, c, metadata), metadata


def dated_newick(c, fit, args=None):
    from io import StringIO
    from types import SimpleNamespace

    from ete4.parser.newick import PARSERS

    from nwkit.rooting_state import rooting_output_options
    from nwkit.util import write_tree

    output = copy_tree_iteratively(c.gene)
    # The copy preserves child order. Match source nodes to their copies
    # directly instead of recomputing all descendant clade hashes.
    ages = dict(zip(c.nodes, fit.ages[c.group_by_node] * c.scale, strict=True))
    for source, node in zip(c.gene.traverse(), output.traverse(), strict=True):
        node.dist = 0.0 if source is c.gene else ages[source.up] - ages[source]
    # ETE's default six significant figures can destroy equality of shared
    # ages along paths. Preserve all double precision in time branch lengths.
    parser = {
        key: [dict(item) for item in fields] for key, fields in PARSERS[1].items()
    }
    for fields in parser.values():
        fields[1]["write"] = lambda value: format(float(value), ".17g")
    parser["leaf"][0]["write"] = lambda value: _serialize_newick_node_name(
        value, is_internal=False
    )
    parser["internal"][0]["write"] = lambda value: _serialize_newick_node_name(
        value, is_internal=True
    )
    handle = StringIO()
    write_tree(
        output,
        SimpleNamespace(outfile=handle, **rooting_output_options(args)),
        1,
        quiet=True,
        props=["support", "D", "S", "H"],
        parser=parser,
    )
    return handle.getvalue() + "\n"


def result_tables(c, fit, *, bound_policy="hard"):
    nodes = c.events.copy()
    nodes["estimated_age"] = fit.ages[c.group_by_node] * c.scale
    nodes["interval_lower"] = (
        np.nan
        if fit.interval_lower is None
        else fit.interval_lower[c.group_by_node] * c.scale
    )
    nodes["interval_upper"] = (
        np.nan
        if fit.interval_upper is None
        else fit.interval_upper[c.group_by_node] * c.scale
    )
    nodes["interval_status"] = fit.interval_status
    nodes["age_identifiability"] = (
        "absolute-scale-unidentified"
        if "absolute_age_scale_unidentified_within_hard_bounds" in fit.diagnostics
        else "nonunique-optimum"
        if "nonunique_age_optimum" in fit.diagnostics
        else "no-nonuniqueness-detected"
    )
    nodes["sample_event_presence"] = (
        np.nan if fit.sample_presence is None else fit.sample_presence[c.group_by_node]
    )
    nodes["sample_clade_presence"] = (
        np.nan if fit.sample_clade_presence is None else fit.sample_clade_presence
    )
    edge_by_node = {node: i for i, node in enumerate(c.edges)}
    nodes["estimated_rate"] = [
        np.nan if n is c.gene else fit.rates[edge_by_node[n]] for n in c.nodes
    ]
    nodes["bound_policy"] = bound_policy
    nodes["constraint_status"] = "retained"
    if bound_policy == "PAML-soft-prior":
        unselected = (nodes.event_type == "duplication") & (
            nodes.parent_gene_clade_id != ""
        )
        nodes.loc[unselected, "constraint_status"] = "not-selected"
    nodes["within_original_bounds"] = (
        nodes.estimated_age >= nodes.age_min - c.scale * 1e-8
    ) & (nodes.estimated_age <= nodes.age_max + c.scale * 1e-8)
    speciation = nodes[nodes.event_type == "speciation"]
    grouped = speciation.groupby("shared_age_id", sort=True)
    fields = [
        "species_name",
        "estimated_age",
        "interval_lower",
        "interval_upper",
        "interval_status",
    ]
    groups = grouped[fields].first()
    groups.insert(1, "member_count", grouped.size())
    ages = grouped["estimated_age"]
    groups.insert(3, "max_member_age_difference", ages.max() - ages.min())
    groups = groups.reset_index()
    species = c.species_table.copy()
    group_ids = {key: i for i, key in enumerate(c.groups)}
    species_indices = np.array(
        [group_ids["S:" + sid] for sid in species.species_event_id]
    )
    species["estimated_age"] = fit.ages[species_indices] * c.scale
    species["interval_lower"] = (
        np.nan
        if fit.interval_lower is None
        else fit.interval_lower[species_indices] * c.scale
    )
    species["interval_upper"] = (
        np.nan
        if fit.interval_upper is None
        else fit.interval_upper[species_indices] * c.scale
    )
    species["interval_status"] = fit.interval_status
    represented = set(groups["shared_age_id"])
    species["estimation_status"] = [
        "represented-gene-event" if "S:" + sid in represented else "calibration-only"
        for sid in species.species_event_id
    ]
    if fit.ensemble_metadata and fit.ensemble_metadata.get(
        "species_chronogram_samples"
    ):
        species.loc[
            species.estimation_status == "calibration-only", "estimation_status"
        ] = "input-chronogram-samples"
    species.loc[
        species.estimation_status == "calibration-only",
        ["interval_lower", "interval_upper"],
    ] = np.nan
    if bound_policy == "PAML-soft-prior":
        absent = species.estimation_status == "calibration-only"
        species.loc[absent, "estimated_age"] = np.nan
        species.loc[absent, "estimation_status"] = "not-sampled"
    samples = pd.DataFrame(columns=["replicate", "shared_age_id", "estimated_age"])
    if fit.samples is not None:
        rows, cols = np.nonzero(np.isfinite(fit.samples))
        if rows.size:
            sample_ids = (
                rows + 1 if fit.sample_ids is None else np.asarray(fit.sample_ids)[rows]
            )
            samples = pd.DataFrame(
                dict(
                    replicate=sample_ids,
                    shared_age_id=np.asarray(c.groups, dtype=object)[cols],
                    estimated_age=fit.samples[rows, cols] * c.scale,
                )
            )
    return dict(
        nodes=nodes, species=species, events=c.events, groups=groups, samples=samples
    )


def radte_main(args):
    from nwkit.bootstrap_workers import validate_bootstrap_workers

    validate_bootstrap_workers(getattr(args, "bootstrap_workers", 1))
    start = time.monotonic()
    args = resolve_model(args)
    validate_options(args)
    requested_options = {
        key: value
        for key, value in vars(args).items()
        if key != "handler" and not key.startswith("_")
    }
    paths = radte_paths(args.out_prefix)
    figure_out = getattr(args, "figure_out", None)
    if figure_out:
        from nwkit.result_plot import figure_format

        figure_format(figure_out)
        paths["figure"] = figure_out
    inputs = [
        ("--" + name.replace("_", "-"), getattr(args, name, None))
        for name in RADTE_INPUTS
    ]
    validate_outputs_do_not_replace_inputs(
        inputs, list(paths.items()), label="RADTE output"
    )
    validate_output_targets(paths.values(), follow_symlinks=False)
    hashes = {name: sha256_file(path) for name, path in inputs if path}
    c = read_inputs(args)
    paml_trace = pd.DataFrame(columns=["chain", "Gen"])
    problem = None
    if args.backend == "mcmctree":
        from nwkit.radte_paml import run_mcmctree

        fit, paml_trace, model_metadata = run_mcmctree(c, args)
        likelihood_data = dict(
            schema="nwkit-radte-likelihood-unavailable-v1", reason="external-backend"
        )
    else:
        fit, problem, likelihood_data, model_metadata = run_dating(c, args)
        if not problem.feasible(fit.parameters):
            raise ValueError("Dated output failed chronology validation.")
    tables = result_tables(
        c, fit, bound_policy="hard" if args.backend == "native" else "PAML-soft-prior"
    )
    from nwkit.radte_components import component_tables

    tables.update(component_tables(c, fit))
    tables["paml_trace"] = paml_trace
    if args.backend == "native" and not tables["nodes"].within_original_bounds.all():
        raise ValueError("Dated output failed calibration validation.")
    text = dated_newick(c, fit, args)
    model = "marginal-lognormal"
    if args.backend == "mcmctree":
        model = "mcmctree-posterior-mean"
    elif problem is not None and problem.likelihood is not None:
        model = (
            "sequence-marginal-quadratic"
            if getattr(problem, "marginal", False)
            else "sequence-empirical-bayes-map"
        )
    manifest = dict(
        schema="nwkit-radte-run-v1",
        status="complete",
        version=__version__,
        method=model,
        clock=("paml-" + str(args.mcmctree_clock or 2))
        if args.backend == "mcmctree"
        else ("independent" if args.rate_correlation == 0 else "lineage-ar1"),
        rate_correlation=args.rate_correlation,
        log_rate_sd=fit.log_rate_sd,
        log_rate_mean=fit.log_rate_mean,
        objective=fit.objective,
        shared_speciation_ages=True,
        experimental_native_estimator=args.backend == "native",
        calibration_policy="hard-all-events"
        if args.backend == "native"
        else "PAML-soft-root-and-speciation-priors",
        uncertainty=fit.interval_status,
        interval_level=args.interval_level,
        conditional_on="rooted reconciliation, species calibration domain, substitution model",
        diagnostics=fit.diagnostics,
        optimizer_attempts=fit.attempts,
        sequence_model=model_metadata,
        input_ensemble=fit.ensemble_metadata,
        seed=args.seed,
        input_sha256=hashes,
        elapsed_seconds=time.monotonic() - start,
        python=sys.version.split()[0],
        numpy=np.__version__,
        scipy=scipy.__version__,
        options=requested_options,
    )
    # One transaction publishes all artifacts, including empty optional outputs,
    # so reruns cannot leave stale intervals or a previous sequence summary.
    Path(args.out_prefix).absolute().parent.mkdir(parents=True, exist_ok=True)
    with output_transaction(list(paths.values()), follow_symlinks=False) as staged:
        staged.write_text(paths["tree"], lambda handle: handle.write(text))
        for key, frame in tables.items():
            staged.write_text(
                paths[key], partial(frame.to_csv, sep="\t", index=False, na_rep="NA")
            )
        staged.write_text(
            paths["likelihood"],
            lambda handle: json.dump(
                likelihood_data, handle, indent=2, allow_nan=False
            ),
        )
        if figure_out:
            from nwkit.result_plot import save_result_figure
            from nwkit.result_plot_cli import result_figure_options
            from nwkit.result_plot_data import dating_plot_data

            data = dating_plot_data(
                read_tree(text, "auto", True),
                c.species,
                tables["nodes"],
                tables["species"],
                manifest,
            )
            save_result_figure(
                data,
                staged[figure_out],
                image_format=figure_format(figure_out),
                **result_figure_options(args),
            )
        manifest["output_sha256"] = {
            key: sha256_file(staged[path])
            for key, path in paths.items()
            if key != "manifest"
        }
        staged.write_text(
            paths["manifest"],
            lambda handle: json.dump(manifest, handle, indent=2, allow_nan=False),
        )
    print(f"Dated tree: {Path(paths['tree']).resolve()}", file=sys.stderr)
    print(
        f"Shared speciation ages: enforced; interval status: {fit.interval_status}",
        file=sys.stderr,
    )
    print("Method: " + model, file=sys.stderr)
    for diagnostic in fit.diagnostics:
        print("Diagnostic: " + diagnostic, file=sys.stderr)

"""Validated count-model inputs and transactional WGM candidate outputs."""

import json
import math
import sys
from contextlib import nullcontext
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta

from nwkit import __version__
from nwkit.clade_index import CladeIndex
from nwkit.gene_family_input import open_gene_family_rows, read_gene_family_table
from nwkit.output_transaction import output_transaction, validate_output_targets
from nwkit.rooting_state import require_rooted
from nwkit.util import (
    assign_branch_ids,
    parse_table_missing_values,
    read_tree,
    validate_outputs_do_not_replace_inputs,
    validate_unique_named_leaves,
)
from nwkit.wgd_count_adequacy import count_background_adequacy
from nwkit.wgd_count_checkpoint import (
    checkpoint_companion_paths,
    checkpoint_identity,
    checkpoint_inputs,
    open_checkpoint,
    open_observed_checkpoint,
)
from nwkit.wgd_count_fit import (
    _burst_model,
    bootstrap_exceedances,
    calibrate_scan,
    fit_counts,
    initial_count_bound,
    scan_counts,
)
from nwkit.wgd_count_model import (
    CountLikelihood,
    CountTree,
    MultiplicationEvent,
    rate_categories,
)


def read_counts(path, names, missing_values):
    markers = (
        missing_values
        if isinstance(missing_values, set)
        else parse_table_missing_values(missing_values)
    )
    families = []
    seen: set[str] = set()
    blocks = []

    def convert(raw, family, name):
        if raw.strip() in markers:
            return np.nan
        try:
            number = float(raw)
        except ValueError as exc:
            raise ValueError(
                f"{family}/{name}: count must be a nonnegative integer or missing."
            ) from exc
        if not math.isfinite(number) or number < 0 or not number.is_integer():
            raise ValueError(
                f"{family}/{name}: count must be a nonnegative integer or missing."
            )
        return number

    with open_gene_family_rows(path, ["family_id", *names]) as (header, rows):
        if set(header) != {"family_id", *names}:
            raise ValueError(
                "Count columns must exactly match the species-tree tips plus family_id."
            )
        index_by_name = {name: index for index, name in enumerate(header)}
        family_column = index_by_name["family_id"]
        columns = [(name, index_by_name[name]) for name in names]
        size = max(1, 131072 // len(columns))
        block = np.empty((size, len(columns)))
        for i, row in enumerate(rows):
            family = row[family_column]
            if not family or family in seen:
                raise ValueError("family_id values must be nonempty and unique.")
            seen.add(family)
            families.append(family)
            for j, (name, column) in enumerate(columns):
                block[i % size, j] = convert(row[column], family, name)
            if i % size == size - 1:
                blocks.append(block)
                block = np.empty_like(block)
    if not families:
        raise ValueError(f"{path}: TSV needs at least one data row.")
    if remainder := len(families) % size:
        blocks.append(block[:remainder])
    return families, blocks[0] if len(blocks) == 1 else np.concatenate(blocks)


def _count_tree(tree):
    require_rooted(tree, "WGM count inference requires a rooted species tree.")
    validate_unique_named_leaves(tree, "--infile")
    nodes = tuple(tree.traverse("preorder"))
    if any(len(node.children) == 1 for node in nodes):
        raise ValueError(
            "WGM count inference does not accept unary species-tree nodes."
        )
    indices = {node: index for index, node in enumerate(nodes)}
    identifiers = assign_branch_ids(tree)
    clades = CladeIndex(tree)
    names = tuple(sorted(leaf.name for leaf in tree.leaves()))
    named = {node.name: node for node in tree.leaves()}
    if any(node.dist is None for node in nodes[1:]):
        raise ValueError("WGM count inference requires every non-root branch length.")
    design = CountTree(
        tuple(-1 if node.is_root else indices[node.up] for node in nodes),
        tuple(0.0 if node.is_root else float(node.dist) for node in nodes),
        tuple(indices[named[name]] for name in names),
        names,
        tuple(identifiers[node] for node in nodes),
        tuple(clades.clade_id_for_node(node) for node in nodes),
    )
    return design, nodes, clades


def _detection(path, names):
    if not path:
        return np.ones(len(names))
    _, rows = read_gene_family_table(path, ["leaf_name", "detection_probability"])
    keys = [row["leaf_name"] for row in rows]
    if len(set(keys)) != len(keys) or set(keys) != set(names):
        raise ValueError(
            "Detection TSV must exactly and uniquely cover species-tree tips."
        )
    by_name = {row["leaf_name"]: float(row["detection_probability"]) for row in rows}
    return np.array([by_name[name] for name in names])


def _groups(args, design):
    if args.rate_groups_tsv:
        _, rows = read_gene_family_table(args.rate_groups_tsv, ["branch_id", "regime"])
        mapping = {}
        for row in rows:
            branch = int(row["branch_id"])
            if branch in mapping or not row["regime"]:
                raise ValueError(
                    "Rate-group rows need unique branch IDs and nonempty regimes."
                )
            mapping[branch] = row["regime"]
        if set(mapping) != set(design.branch_ids[1:]):
            raise ValueError(
                "Rate-group TSV must exactly cover non-root input branch IDs."
            )
        labels = ["root"] + [mapping[branch] for branch in design.branch_ids[1:]]
    elif args.rate_model == "homogeneous":
        labels = ["root"] + ["background"] * (len(design.parents) - 1)
    else:
        tips = set(design.tip_nodes)
        labels = ["root"] + [
            "terminal" if node in tips else "internal"
            for node in range(1, len(design.parents))
        ]
    unique = sorted(set(labels[1:]))
    indices = {label: index for index, label in enumerate(unique)}
    return tuple(
        0 if node == 0 else indices[label] for node, label in enumerate(labels)
    ), unique


def _fixed_events(path, design):
    if not path:
        return ()
    fields = ["branch_id", "retention", "event_fraction", "multiplicity"]
    header, rows = read_gene_family_table(path, fields)
    if set(header) != set(fields) or not rows:
        raise ValueError(
            "Fixed events TSV needs exactly branch_id, retention, event_fraction and multiplicity, and at least one row."
        )
    nodes = {
        branch: node
        for node, branch in enumerate(design.branch_ids)
        if node and design.lengths[node] > 0
    }
    events = {}
    for row in rows:
        branch = int(row["branch_id"])
        if branch not in nodes or branch in events:
            raise ValueError(
                "Fixed events TSV requires distinct positive-length non-root branch IDs."
            )
        events[branch] = MultiplicationEvent(
            nodes[branch],
            float(row["retention"]),
            float(row["event_fraction"]),
            int(row["multiplicity"]),
        )
    return tuple(events[branch] for branch in sorted(events))


def _fit_json(fit):
    return {
        **(
            {
                "relaxed": {
                    key: value
                    for key, value in sorted(fit.relaxed.items())
                    if key != "joint_events"
                }
            }
            if fit.relaxed is not None
            else {}
        ),
        "rates": fit.rates.tolist(),
        "rate_column_order": ["duplication", "loss"],
        "root_mean": fit.root_mean,
        "log_likelihood": fit.log_likelihood,
        "num_parameters": fit.num_parameters,
        "aic": fit.aic
        if fit.relaxed is None
        else (2 * (fit.num_parameters - fit.relaxed["marginal_log_likelihood"])),
        "max_count": fit.max_count,
        "max_family_log_likelihood_change_on_doubling": fit.state_error,
        "state_converged": fit.converged,
        "nuisance_bound_reached": fit.boundary,
        "optimizer_message": fit.message,
        "event": None
        if fit.event is None
        else {
            "node": fit.event.node,
            "retention": fit.event.retention,
            "fraction": fit.event.fraction,
            "multiplicity": fit.event.multiplicity,
        },
    }


def bootstrap_tail_audit(result, design, alpha):
    """Monte Carlo uncertainty of the simulated tail, not model uncertainty."""
    if not result.bootstrap_statistics:
        return None
    draws = len(result.bootstrap_statistics)
    counts = bootstrap_exceedances(result.bootstrap_statistics, result.candidates)
    lower = np.zeros(len(counts))
    upper = np.ones(len(counts))
    has_exceedances = counts > 0
    has_misses = counts < draws
    lower_counts = counts[has_exceedances]
    upper_counts = counts[has_misses]
    lower[has_exceedances] = beta.ppf(0.025, lower_counts, draws - lower_counts + 1)
    upper[has_misses] = beta.ppf(0.975, upper_counts + 1, draws - upper_counts)
    details = []
    for candidate, count, low, high in zip(
        result.candidates, counts, lower, upper, strict=True
    ):
        details.append(
            {
                "branch_id": design.branch_ids[candidate.node],
                "num_exceedances": int(count),
                "tail_probability_lower": float(low),
                "tail_probability_upper": float(high),
                "alpha_resolution": "below"
                if high < alpha
                else "above"
                if low > alpha
                else "overlaps",
            }
        )
    return {
        "method": "pointwise-clopper-pearson",
        "level": 0.95,
        "num_draws": draws,
        "minimum_plus_one_p": 1 / (1 + draws),
        "candidates": details,
    }


def _paths(args):
    inputs = [
        ("--infile", args.infile),
        ("--counts", args.counts),
        ("--detection-tsv", args.detection_tsv),
        ("--rate-groups-tsv", args.rate_groups_tsv),
        ("--fixed-events-tsv", getattr(args, "fixed_events_tsv", None)),
    ]
    paths = {}
    for role in ("outfile", "model_out"):
        path = getattr(args, role)
        if path == "" or (path == "-" and role != "outfile"):
            raise ValueError(
                f"--{role.replace('_', '-')} requires a nonempty file path."
            )
        if path not in (None, "-"):
            paths[role] = path
    checkpoints = {
        option: getattr(args, option.replace("-", "_"), None)
        for option in ("bootstrap-checkpoint", "fit-checkpoint")
    }
    for option, path in checkpoints.items():
        if path in ("", "-"):
            raise ValueError(f"--{option} requires a nonempty file path.")
    extra_paths = [
        (option, path) for option, path in checkpoints.items() if path is not None
    ]
    extra_paths.extend(
        checkpoint_companion_paths(
            checkpoints["fit-checkpoint"], checkpoints["bootstrap-checkpoint"]
        )
    )
    validate_outputs_do_not_replace_inputs(inputs, [*paths.items(), *extra_paths])
    validate_output_targets([*paths.values(), *(path for _, path in extra_paths)])
    return paths


def _adequacy_draw_count(args, paths):
    adequacy_draws = getattr(args, "background_adequacy_draws", 0)
    if adequacy_draws != 0 and (adequacy_draws < 4 or "model_out" not in paths):
        raise ValueError(
            "--background-adequacy-draws requires at least four draws and --model-out."
        )
    return adequacy_draws


def _verify_fit_inputs(args, identity):
    if checkpoint_inputs(args) != identity:
        raise ValueError("WGD inputs changed during the observed fit.")


def _validate_count_run(args, paths, adequacy_draws):
    workers = getattr(args, "bootstrap_workers", 1)
    scan_workers = getattr(args, "scan_workers", 1)
    if workers < 1:
        raise ValueError("--bootstrap-workers must be positive.")
    if scan_workers < 1:
        raise ValueError("--scan-workers must be positive.")
    if (
        args.bootstrap < 0
        or args.seed < 0
        or args.max_iterations < 1
        or args.max_states < 16
    ):
        raise ValueError(
            "Bootstrap/seed must be nonnegative; iterations positive; max-states >= 16."
        )
    if not np.isfinite(args.alpha) or not 0 < args.alpha < 1:
        raise ValueError("--alpha must be in (0, 1).")
    if args.multiplicity < 2:
        raise ValueError("--multiplicity must be >= 2.")
    max_joint_events = getattr(args, "max_joint_events", 1)
    if max_joint_events < 1 or (max_joint_events > 1 and args.rate_model != "relaxed"):
        raise ValueError(
            "--max-joint-events must be positive and values above 1 require --rate-model relaxed."
        )
    draws = getattr(args, "joint_null_draws", 0)
    if (draws or getattr(args, "joint_refine", False)) and max_joint_events <= 1:
        raise ValueError(
            "Joint refinement and null draws require --max-joint-events above 1."
        )
    if draws < 0 or (draws and "model_out" not in paths):
        raise ValueError(
            "--joint-null-draws requires a nonnegative count and --model-out for draws."
        )
    _validate_relaxed_resources(args, max_joint_events)
    checkpoint_path = getattr(args, "bootstrap_checkpoint", None)
    if checkpoint_path is not None and not args.bootstrap:
        raise ValueError("--bootstrap-checkpoint requires positive --bootstrap.")
    fit_path = getattr(args, "fit_checkpoint", None)
    background_only = getattr(args, "background_only", False)
    if background_only and (
        fit_path is None or args.bootstrap or adequacy_draws or paths
    ):
        raise ValueError(
            "--background-only requires --fit-checkpoint and writes only that checkpoint."
        )
    return workers, scan_workers, checkpoint_path, fit_path, background_only


def _validate_relaxed_resources(args, max_joint_events):
    memory = getattr(args, "memory_gb", 0)
    batch = getattr(args, "family_batch_size", 0)
    screened = getattr(args, "joint_search", "exhaustive") == "screened"
    if not np.isfinite(memory) or memory < 0 or batch < 0:
        raise ValueError(
            "--memory-gb and --family-batch-size must be finite and nonnegative."
        )
    if (memory or batch) and args.rate_model != "relaxed":
        raise ValueError(
            "Relaxed fit memory and batching require --rate-model relaxed."
        )
    if getattr(args, "joint_screen_branches", 24) < 1 or (
        screened and max_joint_events <= 1
    ):
        raise ValueError(
            "Screened joint search requires joint fitting and a positive screen size."
        )


def _run_relaxed(args, model, shape, selected, fit_path, input_identity, options):
    from concurrent.futures import ThreadPoolExecutor

    from nwkit.wgd_count_relaxed import (
        branch_model,
        fit_relaxed_background,
        relaxed_resources,
        scan_relaxed,
    )

    options = options.copy()
    fractions = options.pop("fractions")
    multiplicity = options.pop("multiplicity")
    workers, batch, kernel_cache = relaxed_resources(
        model,
        options["max_states"],
        args.scan_workers,
        getattr(args, "memory_gb", 0),
        getattr(args, "family_batch_size", 0),
    )
    options["family_batch_size"] = batch
    options["kernel_cache_bytes"] = kernel_cache
    if workers != args.scan_workers or batch < len(model.counts):
        print(
            f"WGM count: {workers} fit workers, up to {batch} families per block",
            file=sys.stderr,
            flush=True,
        )
    branch_rates, _ = branch_model(model)
    context = (
        open_observed_checkpoint(fit_path, args, input_identity)
        if fit_path is not None
        else nullcontext()
    )
    with context as observed:
        background = observed.background if observed else None
        if background is None or "next_group_log_means" in background.relaxed:

            def save_background(fit):
                if observed is not None:
                    _verify_fit_inputs(args, input_identity)
                    observed.save(fit)

            def save_mode(progress):
                if observed is not None:
                    # Only the inputs loaded into memory at startup are used.
                    # Recheck their identity before committing a completed fit.
                    observed.save(observed.background, relaxed_progress=progress)

            # Two independent starts precede the per-category rate fit.
            background_workers = min(workers, max(2, len(model.rate_scales)))
            with (
                ThreadPoolExecutor(max_workers=background_workers)
                if background_workers > 1
                else nullcontext()
            ) as executor:
                background = fit_relaxed_background(
                    model,
                    shape,
                    options,
                    hyper_iterations=args.relaxed_hyper_iterations,
                    resume=background,
                    on_step=save_background,
                    progress=observed.relaxed_progress
                    if observed is not None
                    else None,
                    on_progress=save_mode if observed is not None else None,
                    executor=executor,
                )
            save_background(background)
        if getattr(args, "background_only", False):
            return None, branch_rates, shape, None
        result = observed.scan(fractions, multiplicity) if observed else None
        if result is None:
            result = scan_relaxed(
                model,
                background,
                selected,
                workers,
                observed,
                fractions=fractions,
                multiplicity=multiplicity,
                **options,
            )
            if observed is not None:
                _verify_fit_inputs(args, input_identity)
                observed.save(
                    background, result.candidates, complete=True, components={}
                )
        joint = None
        if getattr(args, "max_joint_events", 1) > 1:
            from nwkit.wgd_count_joint import select_joint

            joint = select_joint(
                model,
                result,
                workers,
                args.max_joint_events,
                options,
                checkpoint=observed,
                refine=getattr(args, "joint_refine", False),
                screen_branches=(
                    getattr(args, "joint_screen_branches", 24)
                    if getattr(args, "joint_search", "exhaustive") == "screened"
                    else None
                ),
                incremental=bool(getattr(args, "memory_gb", 0))
                or len(model.children) > 128,
                verify_inputs=lambda: _verify_fit_inputs(args, input_identity),
            )
    shape = background.relaxed["family_gamma_shape"]
    if shape is not None:
        branch_rates.rate_scales = rate_categories(shape, len(model.rate_scales))
    return result, branch_rates, shape, joint


def _run_shared(args, model, selected, fit_path, input_identity, options):
    if fit_path is None:
        return scan_counts(
            model, nodes=selected, workers=getattr(args, "scan_workers", 1), **options
        )
    with open_observed_checkpoint(fit_path, args, input_identity) as observed:
        if observed.background is None:
            print("WGM count: fitting background", file=sys.stderr, flush=True)
            background = fit_counts(
                model,
                max_states=args.max_states,
                state_tolerance=args.state_tolerance,
                max_iterations=args.max_iterations,
            )
            _verify_fit_inputs(args, input_identity)
            observed.save(background)
        if getattr(args, "background_only", False):
            return
        result = observed.scan(options["fractions"], args.multiplicity)
        if result is None:
            print("WGM count: scanning observed branches", file=sys.stderr, flush=True)
            fitted = sum(len(parts) for parts in observed.components.values())
            fitted += len(observed.candidates or ()) * (len(options["fractions"]) + 1)
            print(
                f"WGM count: {fitted} observed fits already saved",
                file=sys.stderr,
                flush=True,
            )

            def record_component(node, index, fit):
                nonlocal fitted
                observed.save_component(node, index, fit)
                fitted += 1
                if fitted % 8 == 0:
                    print(
                        f"WGM count: {fitted} observed fits saved",
                        file=sys.stderr,
                        flush=True,
                    )

            result = scan_counts(
                model,
                nodes=selected,
                workers=getattr(args, "scan_workers", 1),
                background=observed.background,
                completed=observed.candidates or (),
                on_candidate=observed.save_candidate,
                completed_components=observed.components,
                on_component=record_component,
                **options,
            )
            _verify_fit_inputs(args, input_identity)
            observed.save(
                result.background, result.candidates, complete=True, components={}
            )

    return result


def _candidate_table(args, design, nodes, clades, num_families, result, joint=None):
    rows = []
    selected = (
        {event.node: event for event in joint.events} if joint is not None else {}
    )
    for rank, candidate in enumerate(result.candidates, 1):
        fit = candidate.event_fit
        event = fit.event
        if event is None:
            raise ValueError("WGM scan returned a candidate without an event.")
        if candidate.p_value is None:
            status = "not_calibrated"
        elif candidate.p_value > args.alpha:
            status = "background_compatible"
        elif candidate.burst_aic_difference <= 0:
            status = "branch_burst_preferred"
        else:
            status = "count_supported_conditional"
        burst = candidate.burst_fit
        rows.append(
            {
                "rank": rank,
                "event_id": f"wgm:{design.clade_ids[candidate.node]}:m{args.multiplicity}",
                "branch_id": design.branch_ids[candidate.node],
                "species_event_id": design.clade_ids[candidate.node],
                "parent_species_event_id": design.clade_ids[
                    design.parents[candidate.node]
                ],
                "descendant_taxa": clades.csv_for_node(nodes[candidate.node]),
                "branch_length": design.lengths[candidate.node],
                "multiplicity": args.multiplicity,
                "retention": event.retention,
                "event_fraction": event.fraction,
                "log_likelihood": fit.log_likelihood,
                "background_log_likelihood": result.background.log_likelihood,
                "branch_burst_log_likelihood": burst.log_likelihood if burst else None,
                "likelihood_ratio_statistic": candidate.improvement,
                "burst_minus_event_aic": candidate.burst_aic_difference,
                "p_value": candidate.p_value,
                "p_value_mc_se": candidate.p_value_mc_se,
                "p_value_method": result.calibration,
                "num_bootstrap": args.bootstrap,
                "state_error": fit.state_error,
                "nuisance_bound_reached": fit.boundary,
                "background_nuisance_bound_reached": result.background.boundary,
                "branch_burst_nuisance_bound_reached": burst.boundary
                if burst
                else None,
                "num_families": num_families,
                "count_support": status,
            }
        )
        if fit.relaxed is not None:
            rows[-1]["comparison"] = "relaxed-background-vs-pulse"
            rows[-1]["marginal_log_likelihood"] = fit.relaxed["marginal_log_likelihood"]
            rows[-1]["background_marginal_log_likelihood"] = result.background.relaxed[
                "marginal_log_likelihood"
            ]
            rows[-1]["delta_marginal_aic"] = 2 - candidate.improvement
        if joint is not None:
            pulse = selected.get(candidate.node)
            rows[-1].update(
                joint_selected=pulse is not None,
                joint_retention=pulse.retention if pulse is not None else None,
                joint_event_fraction=pulse.fraction if pulse is not None else None,
                joint_removal_delta_marginal_aic=joint.removal_costs.get(
                    candidate.node
                ),
            )
    return pd.DataFrame(rows).to_csv(
        sep="\t", index=False, float_format="%.12g", na_rep="NA"
    )


def _record_joint(metadata, args, design, joint, max_joint_events):
    metadata["joint_selection"] = {
        "method": "stepwise-marginal-aic",
        "max_events": max_joint_events,
        "event_limit_reached": len(joint.events) == max_joint_events,
        "fit": _fit_json(joint.fit),
        "events": [
            {
                "branch_id": design.branch_ids[event.node],
                "species_event_id": design.clade_ids[event.node],
                "retention": event.retention,
                "event_fraction": event.fraction,
                "multiplicity": event.multiplicity,
                "removal_delta_marginal_aic": joint.removal_costs[event.node],
            }
            for event in joint.events
        ],
    }
    if getattr(args, "joint_search", "exhaustive") == "screened":
        metadata["joint_selection"]["search"] = "screened"
        metadata["joint_selection"]["screen_branches"] = args.joint_screen_branches
        metadata["limitations"].append(
            "Screened rounds can accept an addition before refitting all positions."
        )
    metadata["limitations"][1] = (
        "Joint pulse selection is a stepwise search. "
        + (
            "Local refinement does not guarantee a global optimum. "
            if getattr(args, "joint_refine", False)
            else "Accepted branch positions stay fixed during subsequent fits. "
        )
        + "Allopolyploid donor trees and gene-tree-node attribution are not inferred."
    )
    if getattr(args, "joint_refine", False):
        metadata["joint_selection"]["local_refinement"] = True


def _joint_null(args, shared, shape, selected, options, generator, background, joint):
    """Plug-in complete-null diagnostic. Never resume a fit on simulated counts."""
    scores = []
    for i, seed in enumerate(
        np.random.SeedSequence(args.seed).spawn(args.joint_null_draws)
    ):
        print(
            f"Joint WGD null search {i + 1}/{args.joint_null_draws}",
            file=sys.stderr,
            flush=True,
        )
        counts = generator.simulate(
            background.rates, background.root_mean, np.random.default_rng(seed)
        )
        replica = CountLikelihood(
            shared.tree,
            counts,
            detection=shared.detection,
            branch_groups=shared.branch_groups,
            rate_scales=shared.rate_scales.copy(),
            ascertainment=shared.ascertainment,
            fixed_events=shared.fixed_events,
            copy_number_cap=shared.copy_number_cap,
            copy_number_cap_mode=shared.copy_number_cap_mode,
        )
        _, _, _, fit = _run_relaxed(args, replica, shape, selected, None, None, options)
        scores.append(float(max(fit.removal_costs.values(), default=0.0)))
    tails = []
    for node, value in joint.removal_costs.items():
        hits = sum(s >= value for s in scores)
        tails.append(
            dict(
                species_event_id=shared.tree.clade_ids[node],
                branch_id=shared.tree.branch_ids[node],
                exceedances=hits,
                tail_probability=(hits + 1) / (len(scores) + 1),
            )
        )
    return dict(
        null="no additional pulses beyond fixed events",
        maximum_removal_delta_marginal_aic=scores,
        draws=len(scores),
        seed=args.seed,
        branches=tails,
        interpretation="Plug-in complete-null maximum over reselected pulses. Does not control false additions conditional on other inferred events.",
    )


def wgd_count_main(args):
    paths = _paths(args)
    adequacy_draws = _adequacy_draw_count(args, paths)
    workers, _, checkpoint_path, fit_path, _ = _validate_count_run(
        args, paths, adequacy_draws
    )
    input_identity = (
        checkpoint_inputs(args)
        if checkpoint_path is not None or fit_path is not None
        else None
    )
    fractions = tuple(float(value) for value in args.event_fractions.split(","))
    shape = (
        None if args.family_gamma_shape == "none" else float(args.family_gamma_shape)
    )
    scales = rate_categories(shape, args.family_rate_categories)
    tree = read_tree(
        args.infile, args.format, args.quoted_node_names, rooted=args.input_rooted
    )
    design, nodes, clades = _count_tree(tree)
    families, counts = read_counts(args.counts, design.tip_names, args.missing_values)
    copy_number_cap = getattr(args, "copy_number_cap", 0)
    groups, group_names = _groups(args, design)
    model = CountLikelihood(
        design,
        counts,
        detection=_detection(args.detection_tsv, design.tip_names),
        rate_scales=scales,
        branch_groups=groups,
        ascertainment=args.ascertainment,
        fixed_events=_fixed_events(getattr(args, "fixed_events_tsv", None), design),
        copy_number_cap=copy_number_cap,
        copy_number_cap_mode=getattr(args, "copy_number_cap_mode", "clip"),
    )
    maximum = np.nanmax(model.counts)
    bound = initial_count_bound(maximum)
    if 2 * bound > args.max_states:
        row, column = np.unravel_index(np.nanargmax(model.counts), model.counts.shape)
        raise ValueError(
            f"--max-states={args.max_states} must be at least {2 * bound} for the "
            f"state-doubling check; the largest observed count is {int(maximum)} "
            f"in family {families[row]!r}, tip {design.tip_names[column]!r}."
        )
    selected = None
    if args.candidate_branches:
        requested = [int(value) for value in args.candidate_branches.split(",")]
        if len(set(requested)) != len(requested) or any(
            branch not in design.branch_ids[1:] for branch in requested
        ):
            raise ValueError(
                "--candidate-branches needs unique non-root input branch IDs."
            )
        selected = tuple(design.branch_ids.index(branch) for branch in requested)
    options = dict(
        fractions=fractions,
        multiplicity=args.multiplicity,
        max_states=args.max_states,
        state_tolerance=args.state_tolerance,
        max_iterations=args.max_iterations,
    )
    relaxed = args.rate_model == "relaxed"
    max_joint_events = getattr(args, "max_joint_events", 1)
    joint = None
    if relaxed:
        if args.bootstrap or args.relaxed_hyper_iterations < 1:
            raise ValueError(
                "Relaxed WGD needs --bootstrap 0 and positive hyper-iterations."
            )
        shared_model, initial_shape = model, shape
        result, model, shape, joint = _run_relaxed(
            args, model, shape, selected, fit_path, input_identity, options
        )
        if result is None:
            return
        groups = model.branch_groups
        group_names = [
            "branch-" + str(branch)
            for branch, length in zip(design.branch_ids, design.lengths, strict=True)
            if length > 0
        ]
    else:
        result = _run_shared(args, model, selected, fit_path, input_identity, options)
        if result is None:
            return

    if args.bootstrap:

        def progress(done, total):
            print(f"WGM count bootstrap: {done}/{total}", file=sys.stderr)

        identity = (
            checkpoint_identity(args, result, input_identity)
            if checkpoint_path is not None
            else None
        )
        with open_checkpoint(checkpoint_path, identity, args.bootstrap) as checkpoint:
            result = calibrate_scan(
                model,
                result,
                args.bootstrap,
                args.seed,
                progress=progress,
                workers=workers,
                checkpoint=checkpoint,
                **options,
            )
        if input_identity is not None and checkpoint_inputs(args) != input_identity:
            raise ValueError("WGD bootstrap inputs changed during null calibration.")
    if fit_path is not None and not args.bootstrap:
        _verify_fit_inputs(args, input_identity)
    table = _candidate_table(args, design, nodes, clades, len(families), result, joint)
    metadata = {
        "schema_version": 1,
        "method": "native-linear-DL-retained-WGM-count-v1",
        "nwkit_version": __version__,
        "tip_names": list(design.tip_names),
        "num_families": len(families),
        "num_missing_cells": int(np.isnan(counts).sum()),
        "detection_probabilities": model.detection.tolist(),
        "family_rate_scales": model.rate_scales.tolist(),
        "family_gamma_shape": shape,
        "branch_rate_groups": list(groups),
        "branch_rate_group_names": group_names,
        "branch_ids": list(design.branch_ids),
        "species_event_ids": list(design.clade_ids),
        "species_tree": {
            "parents": list(design.parents),
            "lengths": list(design.lengths),
        },
        "event_fractions": list(fractions),
        "multiplicity": args.multiplicity,
        "background": _fit_json(result.background),
        "candidates": [
            {
                "branch_id": design.branch_ids[c.node],
                "event": _fit_json(c.event_fit),
                **(
                    {
                        "branch_burst": _fit_json(c.burst_fit),
                        "branch_burst_rate_groups": list(
                            _burst_model(model, c.node).branch_groups
                        ),
                    }
                    if c.burst_fit is not None
                    else {}
                ),
            }
            for c in result.candidates
        ],
        "calibration": result.calibration,
        "bootstrap_max_statistics": list(result.bootstrap_statistics),
        "bootstrap_tail_audit": bootstrap_tail_audit(result, design, args.alpha),
        "seed": args.seed,
        "alpha": args.alpha,
        "ascertainment": f"{args.ascertainment}; conditional on observation, separately for each missingness mask, after mixing family rate categories",
        "root_prior": "positive geometric with estimated mean; omitted tail is not renormalized",
        "uncertainty": "Search-wide plug-in bootstrap conditional on this species tree, observation process and finite candidate grid; not posterior probabilities or guaranteed composite-null error control.",
        "limitations": [
            "Families are present at the species root; later family origins and horizontal transfer are not modeled.",
            "One genome event is searched at a time; simultaneous events, allopolyploid donor trees, and gene-tree-node attribution are not inferred.",
            "Gamma quantile categories approximate family rate heterogeneity; gamma shape and detection probabilities are supplied, not estimated.",
            "Branch-burst AIC is a conditional diagnostic, not a calibrated test against arbitrary branch-specific SSD rates.",
            "Event fraction is selected on a grid, not a dated event estimate or confidence interval.",
            "Rates have numerical bounds exp(-16)..20 per median positive branch length; root mean upper bound is max(10, twice maximum observed count). Inspect nuisance_bound_reached.",
        ],
    }
    if relaxed:
        metadata["comparison"] = "relaxed-background-vs-pulse"
        metadata["limitations"][2:4] = [
            "Independent bivariate Gaussian branch effects are pooled within rate groups. "
            "Group means, covariance and gamma shape are estimated in the background and "
            "shared by candidate fits.",
            "Marginal scores use a Fisher-curvature Laplace approximation and background "
            "hyperparameter estimates. AIC differences are exploratory.",
        ]
    if joint is not None:
        _record_joint(metadata, args, design, joint, max_joint_events)
        if getattr(args, "joint_null_draws", 0):
            metadata["joint_selection"]["null_search"] = _joint_null(
                args,
                shared_model,
                initial_shape,
                selected,
                options,
                model,
                result.background,
                joint,
            )
    if model.fixed_events:
        metadata["fixed_background_events"] = [
            {
                "branch_id": design.branch_ids[event.node],
                "species_event_id": design.clade_ids[event.node],
                "retention": event.retention,
                "event_fraction": event.fraction,
                "multiplicity": event.multiplicity,
            }
            for event in model.fixed_events
        ]
        metadata["limitations"].append(
            "Supplied background events are treated as exact and retained in every fit and null draw; their selection and uncertainty are not calibrated."
        )
    if copy_number_cap:
        metadata["copy_number_cap"] = copy_number_cap
        metadata["num_clipped_cells"] = int(np.sum(counts > copy_number_cap))
        metadata["copy_number_cap_mode"] = model.copy_number_cap_mode
        if model.copy_number_cap_mode == "censored":
            metadata["num_censored_cells"] = int(np.sum(counts >= copy_number_cap))
            metadata["limitations"].append(
                "Counts at or above the cap are right-censored after detection. Null calibration and adequacy use the same observation rule."
            )
        else:
            metadata["limitations"].append(
                "Counts at the cap are fitted as exact counts. Null calibration and adequacy use the same clipping rule."
            )
    if adequacy_draws:
        metadata["background_adequacy"] = count_background_adequacy(
            model, result.background, adequacy_draws, args.seed
        )
    model_text = (
        json.dumps(metadata, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    )
    with output_transaction(paths.values()) as staged:
        for role, path in paths.items():
            Path(staged[path]).write_text(
                model_text if role == "model_out" else table, encoding="utf-8"
            )
    if args.outfile == "-":
        sys.stdout.write(table)
    print(
        f"WGM count: {len(families)} families, {len(result.candidates)} candidate branches; {result.calibration}.",
        file=sys.stderr,
    )

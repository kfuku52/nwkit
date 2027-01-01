"""Opt-in directional scans for a prespecified catalog of continuous responses."""

from collections.abc import Iterable
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from fractions import Fraction
from numbers import Real

import numpy as np
import pandas as pd
from scipy.special import digamma
from scipy.stats import t as student_t

from nwkit.regression_scan_model import BrownianScan, ForegroundTree
from nwkit.regression_scan_null import (
    bootstrap_calibrations,
    conditional_calibrations,
    lower_bound,
    reconciled_statistics,
    statistics,
    validate_workspace,
)


@dataclass(frozen=True)
class RegressionScanResult:
    """Global tests, sign-by-size components and descriptive clade estimates."""

    summary: pd.DataFrame
    components: pd.DataFrame
    clades: pd.DataFrame


def _integer(value, name, minimum):
    if (
        isinstance(value, bool)
        or not isinstance(value, (int, np.integer))
        or value < minimum
    ):
        raise ValueError(f"{name} must be an integer >= {minimum}.")
    return int(value)


def _sizes(value, minimum, count):
    minimum = _integer(minimum, "min_support", 1)
    if minimum > count:
        message = f"min_support exceeds the foreground clade count ({count})."
        if count == 1:
            message += (
                " Use min_support=1 (--min-support 1) for a single-clade diagnostic."
            )
        raise ValueError(message)
    if isinstance(value, str):
        if value == "auto":
            return np.arange(minimum, count + 1)
        fields = [s.strip() for s in value.split(",")]
        if not all(s.isdecimal() for s in fields):
            raise ValueError(
                "Expected support sizes 'auto' or comma-separated integers."
            )
        value = [int(s) for s in fields]
    if not isinstance(value, Iterable):
        raise ValueError("Expected 'auto' or a sequence of integer support sizes.")
    sizes = [_integer(k, "support size", minimum) for k in value]
    if not sizes or max(sizes) > count or len(sizes) != len(set(sizes)):
        raise ValueError(f"Expected distinct support sizes in [{minimum}, {count}].")
    return np.array(sorted(sizes))


def _names(value):
    if not isinstance(value, Iterable):
        raise ValueError("Expected a sequence of column names.")
    names = value.split(",") if isinstance(value, str) else value
    result = []
    for name in names:
        if not isinstance(name, str) or not name.strip():
            raise ValueError("Expected non-empty column names.")
        result.append(name.strip())
    return tuple(result)


def _binary(column, name):
    """Check exact values before converting to the sampler's floating labels."""
    message = f"Column {name!r} must be binary with both 0 and 1 represented."
    result = np.empty(len(column))
    for i, value in enumerate(column):
        if isinstance(value, (str, bytes)):
            try:
                value = Decimal(value.decode() if isinstance(value, bytes) else value)
            except (InvalidOperation, UnicodeDecodeError) as exc:
                raise ValueError(message) from exc
        if (
            not isinstance(value, (Real, np.bool_, Decimal))
            or (isinstance(value, Decimal) and not value.is_finite())
            or value not in (0, 1)
        ):
            raise ValueError(message)
        result[i] = value
    if not 0 < result.sum() < len(result):
        raise ValueError(message)
    return result


def _numeric(data, name, *, binary=False):
    if name not in data:
        raise ValueError(f"Missing required column {name!r}.")
    if binary:
        return _binary(data[name].array, name)
    column = data[name].to_numpy()
    message = f"Column {name!r} must contain complete finite numeric values."
    try:
        if np.iscomplexobj(column):
            raise ValueError(message)
        values = np.asarray(column, dtype=float)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(message) from exc
    if not np.isfinite(values).all():
        raise ValueError(message)
    return values


def _aligned(forest, data, responses, foreground, covariates, strata, *, reconciled):
    roles = (foreground, *covariates)
    if not reconciled:
        roles += responses
    if strata is not None:
        roles += (strata,)
    if (
        not responses
        or len(set(responses)) != len(responses)
        or len(set(("leaf_name", *roles))) != len(roles) + 1
    ):
        raise ValueError("Require responses and distinct column names for all roles.")
    if not isinstance(data, pd.DataFrame):
        raise ValueError("Expected a DataFrame with a leaf_name column.")
    if not data.columns.is_unique or "leaf_name" not in data:
        raise ValueError("Expected unique column headers including 'leaf_name'.")
    names = data["leaf_name"]
    if not names.is_unique or set(names) != set(forest.names):
        raise ValueError(
            "Expected exactly one leaf_name row for each tree tip and no extras."
        )
    data = data.set_index("leaf_name").loc[list(forest.names)]
    labels = _numeric(data, foreground, binary=True)
    groups = None if strata is None else _numeric(data, strata, binary=True)
    if reconciled:
        return labels, groups, None, None
    y = np.column_stack([_numeric(data, name) for name in responses])
    columns = [_numeric(data, name) for name in covariates]
    if groups is not None:
        columns.append(groups)
    x = np.column_stack(columns) if columns else np.empty((len(data), 0))
    return labels, groups, y, x


def _planned_count(requested, count):
    planned = (
        count if requested is None else _integer(requested, "planned_responses", count)
    )
    # M and M+1 must both be exactly representable for the harmonic sum.
    if planned > 2**53 - 1:
        raise ValueError("planned_responses must be at most 2^53 - 1.")
    return planned


def _adjusted(p, planned, pool_size=None):
    """BH and BY over the planned family, including any omitted P=1 entries."""
    # Keep integer ranks until the last division. Multiplying .05 by 3
    # and dividing by 3 can otherwise change an inclusive decision.
    order = np.argsort(p)
    if pool_size is None:
        # Analytic tails have no Monte Carlo grid. Preserve each float exactly.
        ratios = [float(value).as_integer_ratio() for value in p[order]]
    else:
        # Each conditioned pair has its own grid. The workspace bound keeps
        # every pool small enough to recover its integer rank exactly.
        sizes = np.broadcast_to(pool_size, p.shape)[order]
        counts = np.rint(p[order] * sizes).astype(int)
        ratios = list(zip(counts.tolist(), sizes.tolist(), strict=True))

    def step_up(factor):
        top = planned * factor.numerator
        scaled = [
            min(1.0, num * top / (rank * den * factor.denominator))
            for rank, (num, den) in enumerate(ratios, start=1)
        ]
        values = np.empty(len(p))
        values[order] = np.minimum.accumulate(scaled[::-1])[::-1]
        return values

    # Use exact small harmonic sums. Bound the size of their denominators
    # and avoid iterating over a potentially large omitted family.
    if planned <= 64:
        harmonic = sum(Fraction(1, j) for j in range(1, planned + 1))
    else:
        harmonic = Fraction(float(digamma(planned + 1) + np.euler_gamma))
    return step_up(1), step_up(harmonic), harmonic


def _catalog(p, planned, alpha, adjustment, pool_size):
    bh, by, harmonic = _adjusted(p, planned, pool_size)
    adjusted, factor = (by, harmonic) if adjustment == "by" else (bh, 1)
    passing = int(np.count_nonzero(adjusted <= alpha))
    cutoff = float(Fraction(str(float(alpha))) * passing / (planned * factor))
    if passing:
        # When alpha is itself a rounded adjusted P, converting back to
        # the unadjusted scale can miss the last accepted rank by one ulp.
        cutoff = max(cutoff, float(p[adjusted <= alpha].max()))
    return bh, by, cutoff


def _hybrid_variance_bound(weights, r):
    """Bound the variance of every r-subset sum before residual scaling."""
    unit = weights / np.linalg.norm(weights, axis=1, keepdims=True)
    correlation = unit @ unit.T
    np.fill_diagonal(correlation, 1.0)
    np.maximum(correlation, 0, out=correlation)
    # For each selected row, even the best r columns can only contribute
    # this much. Allow the r largest such sums to use different columns.
    correlation.partition(-r, axis=1)
    totals = correlation[:, -r:].sum(axis=1)
    totals.partition(-r)
    return max(r, totals[-r:].sum())


def _partial_conjunction(fit, weights, k, method, planned, alpha, adjustment):
    """Fixed-design directional partial conjunction and simultaneous counts."""
    m = len(fit.score)
    r = m - k + 1
    aggregate_scale = (
        np.sqrt(_hybrid_variance_bound(weights, r))
        if method == "hybrid" and r > 1
        else None
    )
    # Bonferroni across both signs and all planned responses. Within a sign,
    # Holm stops at the first failed comparison, even if a later one passes.
    limits = (alpha / (2 * planned)) / np.arange(m, 0, -1)

    def direction(scores):
        # Evaluate both survival functions directly, avoiding 1 - cdf.
        ordered = np.sort(student_t.sf(scores, fit.df), axis=0)
        p = np.minimum(1.0, r * ordered[k - 1])
        if aggregate_scale is not None:
            # Under this sign's null some r coefficients are nonpositive.
            # The r smallest scores sum to at most that subset's sum.
            total = np.sort(scores, axis=0)[:r].sum(axis=0)
            aggregate = np.where(
                total > 0, student_t.sf(total / aggregate_scale, fit.df), 1.0
            )
            p = np.minimum(1.0, 2 * np.minimum(p, aggregate))
        passed = np.logical_and.accumulate(ordered <= limits[:, None], axis=0)
        return p, passed.sum(axis=0)

    positive, lower_positive = direction(fit.score)
    negative, lower_negative = direction(-fit.score)
    p = np.minimum(1.0, 2 * np.minimum(positive, negative))
    bh, by, _ = _adjusted(p, planned)
    return dict(
        pc_k=k,
        pc_method=method,
        pc_p_positive=positive,
        pc_p_negative=negative,
        pc_p=p,
        pc_bh=bh,
        pc_by=by,
        pc_reject=(by if adjustment == "by" else bh) <= alpha,
        pc_positive_lower_bound=lower_positive,
        pc_negative_lower_bound=lower_negative,
    )


def _selection(
    observed, calibration, sizes, cutoff, scores, tolerance, *, relative=False
):
    """Use one catalog threshold for both signs and every prespecified size."""
    ks = np.tile(sizes, 2)
    passing = calibration.calibrated <= cutoff
    broadest = int(ks[passing].max()) if np.any(passing) else None
    selected = passing & (ks == broadest)
    membership = np.zeros((2, len(scores)), dtype=bool)
    boundary = np.zeros_like(membership)
    # A two-column matrix supplies independent support for the two signs.
    oriented = scores.T if scores.ndim == 2 else (scores, -scores)
    for i in np.flatnonzero(selected):
        direction = int(i >= len(sizes))
        signed = oriented[direction]
        threshold = observed[i]
        membership[direction] = signed >= lower_bound(
            threshold, tolerance, relative=relative
        )
        boundary[direction] = membership[direction] & (
            threshold >= lower_bound(signed, tolerance, relative=relative)
        )
    # Match the score shape so each directional record keeps its own boundary.
    by_edge = boundary.T if scores.ndim == 2 else boundary.any(axis=0)
    return broadest, passing, selected, membership, by_edge


def _tables(
    forest,
    edges,
    responses,
    sizes,
    observed,
    scores,
    calibrations,
    metadata,
    *,
    fit=None,
    pooled=None,
    partial=None,
    pairs=None,
    copy_conditioning=None,
):
    global_p = np.array([result.global_p for result in calibrations])
    bh, by, cutoff = _catalog(
        global_p,
        metadata["planned_responses"],
        metadata["alpha"],
        metadata["adjustment"],
        [result.pool_size for result in calibrations],
    )
    directions = ("positive", "negative")
    pooled_p = (
        None if pooled is None else 2 * student_t.sf(np.abs(pooled.score[0]), pooled.df)
    )
    index = forest.index
    nodes = [forest.nodes[i] for i in edges]
    ids = np.array([index.clade_id_for_node(node) for node in nodes])
    clade_info = [
        dict(
            branch_clade_id=clade_id,
            descendant_taxa=index.csv_for_node(node),
            num_descendant_taxa=index.count_for_node(node),
            stem_length=node.dist,
        )
        for node, clade_id in zip(nodes, ids, strict=True)
    ]
    summaries, components, clades = [], [], []
    for j, (response, result) in enumerate(zip(responses, calibrations, strict=True)):
        key = dict(response=response)
        coverage = {}
        pair = None if pairs is None else pairs[j]
        if pair is not None:
            key["tree_id"] = pair.tree_id
            if pair.aggregation != "extreme":
                key["copy_aggregation"] = pair.aggregation
            coverage["num_covered_clades"] = sum(edge in pair.peaks for edge in edges)
            if copy_conditioning is not None:
                key["copy_conditioning"] = copy_conditioning
                coverage["num_candidates"] = sum(
                    pair.peaks[edge].num_candidates
                    for edge in edges
                    if edge in pair.peaks
                )
                coverage["retained_replicates"] = result.pool_size - 1
            if metadata["null_model"] == "pic-sign":
                coverage["pic_sign_method"], _ = pair.panel(metadata["replicates"])
                coverage["num_signs"] = len(pair.values)
            if copy_conditioning is not None or metadata["null_model"] == "pic-sign":
                coverage["pool_size"] = result.pool_size
                coverage["p_resolution"] = 1 / result.pool_size
        minimum = result.raw.min()
        k, passing, chosen, members, boundary = _selection(
            observed[j],
            result,
            sizes,
            cutoff,
            scores[:, j],
            forest.tolerance,
            relative=pairs is not None,
        )
        summaries.append(
            dict(
                **key,
                **(metadata | coverage),
                pooled_coefficient=None if pooled is None else pooled.estimate[0, j],
                pooled_standard_error=None if pooled is None else pooled.scale[0, j],
                pooled_statistic=None if pooled is None else pooled.score[0, j],
                pooled_df=None if pooled is None else pooled.df,
                pooled_p_value=None if pooled_p is None else pooled_p[j],
                min_p=minimum,
                p_global=result.global_p,
                minimum_attainable_p=result.minimum_attainable,
                p_bh=bh[j],
                p_by=by[j],
                catalog_cutoff=cutoff,
                catalog_reject=result.global_p <= cutoff,
                selected_k=k,
                selected_directions=",".join(
                    directions[d] for d in range(2) if members[d].any()
                ),
                num_selected_clades=int(members.any(axis=0).sum()),
                selected_positive_ids=",".join(sorted(ids[members[0]])),
                selected_negative_ids=",".join(sorted(ids[members[1]])),
            )
        )
        for i, size in enumerate(np.tile(sizes, 2)):
            direction = i // len(sizes)
            copies = (
                {}
                if pair is None
                else pair.component_detail(
                    edges, ids, direction, members[direction], chosen[i]
                )
            )
            components.append(
                dict(
                    **key,
                    direction=directions[direction],
                    k=size,
                    statistic=observed[j, i],
                    raw_p=result.raw[i],
                    calibrated_p=result.calibrated[i],
                    is_min_p=result.raw[i] == minimum,
                    passes_cutoff=passing[i],
                    selected=chosen[i],
                    **copies,
                )
            )
        for i, info in enumerate(clade_info):
            detail = {}
            if pair is not None:
                detail = pair.detail(edges[i], members[:, i], boundary[i])
                detail["species_event_id"] = index.clade_id_for_node(nodes[i].up)
            clades.append(
                dict(
                    **key,
                    **info,
                    **detail,
                    estimate=None if fit is None else fit.estimate[i, j],
                    scale=None if fit is None else fit.scale[i, j],
                    df=None if fit is None else fit.df,
                    score=scores[i, j] if pair is None else pair.signed_score(edges[i]),
                    selected=bool(members[:, i].any()),
                    boundary=bool(np.any(boundary[i])),
                )
            )
    summary = pd.DataFrame(summaries)
    summary["selected_k"] = summary["selected_k"].astype("Int64")
    if partial is not None:
        summary = summary.assign(**partial)
    return RegressionScanResult(summary, pd.DataFrame(components), pd.DataFrame(clades))


def _validate_mode(
    mode,
    evolution_model,
    null_model,
    covariates,
    response_contrasts,
    copy_aggregation,
    copy_conditioning=None,
    strata=None,
    copy_targets=None,
):
    if evolution_model != "brownian" or mode not in (
        "clade-effect",
        "branch-change",
        "reconciled",
    ):
        raise ValueError(
            "Expected brownian evolution and mode clade-effect, branch-change or reconciled."
        )
    if null_model not in (
        "conditional-ctmc",
        "parametric-bootstrap",
        "pic-sign",
        "copy-match",
    ):
        raise ValueError(
            "Expected null_model conditional-ctmc, parametric-bootstrap, pic-sign or copy-match."
        )
    if null_model == "copy-match":
        if mode != "reconciled" or copy_targets is None:
            raise ValueError("copy-match requires mode reconciled and --copy-targets.")
        if any(x is not None for x in (strata, copy_conditioning, copy_aggregation)):
            raise ValueError(
                "copy-match fixes the clades and copies. Omit strata, copy_conditioning and copy_aggregation."
            )
    elif copy_targets is not None:
        raise ValueError("copy_targets (--copy-targets) requires copy-match.")
    if null_model == "pic-sign":
        if mode != "reconciled":
            raise ValueError("pic-sign requires mode reconciled.")
        if strata is not None:
            raise ValueError(
                "pic-sign fixes foreground labels and does not accept strata."
            )
        if copy_aggregation not in (None, "directional", "adaptive"):
            raise ValueError(
                "pic-sign requires copy_aggregation directional or adaptive."
            )
        if copy_conditioning is not None:
            raise ValueError(
                "pic-sign does not accept copy_conditioning (--copy-conditioning)."
            )
    if copy_aggregation is not None:
        if mode != "reconciled":
            raise ValueError(
                "copy_aggregation (--copy-aggregation) requires mode reconciled."
            )
        if not isinstance(copy_aggregation, str) or copy_aggregation not in (
            "extreme",
            "mean",
            "directional",
            "adaptive",
        ):
            raise ValueError(
                "Expected copy_aggregation extreme, mean, directional or adaptive."
            )
    if copy_conditioning is not None:
        if mode != "reconciled":
            raise ValueError(
                "copy_conditioning (--copy-conditioning) requires mode reconciled."
            )
        if not isinstance(copy_conditioning, str) or copy_conditioning not in (
            "covered",
            "copies",
        ):
            raise ValueError("Expected copy_conditioning covered or copies.")
    if mode == "reconciled":
        if response_contrasts is None:
            raise ValueError(
                "Reconciled mode requires response_contrasts (--response-contrasts)."
            )
        if covariates is not None:
            raise ValueError("Reconciled mode does not accept covariates.")
        if null_model == "parametric-bootstrap":
            raise ValueError(
                "Reconciled mode requires conditional-ctmc or pic-sign or copy-match."
            )
    elif response_contrasts is not None:
        raise ValueError(
            "response_contrasts (--response-contrasts) requires mode reconciled."
        )


def regress_scan(
    tree,
    data: pd.DataFrame,
    *,
    responses,
    foreground: str,
    covariates=None,
    strata: str | None = None,
    mode: str = "clade-effect",
    null_model: str = "conditional-ctmc",
    evolution_model: str = "brownian",
    support_sizes="auto",
    min_support: int = 2,
    replicates: int = 9999,
    seed: int = 1,
    alpha: float = 0.05,
    adjustment: str = "by",
    planned_responses: int | None = None,
    partial_conjunction: int | None = None,
    partial_method: str | None = None,
    response_contrasts: pd.DataFrame | None = None,
    copy_aggregation: str | None = None,
    copy_conditioning: str | None = None,
    copy_targets: pd.DataFrame | None = None,
) -> RegressionScanResult:
    """Test global directional association over unknown foreground subsets.

    Supply a rooted ETE tree and a complete leaf_name DataFrame. Responses
    and covariates accept sequences or comma-separated names. For reconciled
    mode, supply direct speciation PICs in response_contrasts for the default
    CTMC null. For null_model="pic-sign", supply all internal PICs instead.
    This fixes labels and randomizes independent PIC signs along retained
    duplication paths, using "directional" (default) or "adaptive" support.
    It enumerates all sign patterns within the replicates + 1 budget and
    otherwise pairs each sampled pattern with its global negative.
    For null_model="copy-match", provide all internal PICs and a copy_targets
    table of post-duplication terminals chosen independently of the tested
    contrasts. With a priority column, the largest value wins per clade. An analytic
    test compares their signed differences from immediate sisters across
    the fixed clades. It ignores replicates and seed.
    In reconciled mode responses selects traits and each tree_id/trait is tested
    separately. Binary strata only condition CTMC draws in reconciled mode.
    Only reconciled mode accepts copy_aggregation.
    The CTMC default "extreme" and the optional "mean" give one signed PIC score.
    "directional" maximizes each sign independently, and "adaptive" maximizes
    the top-m sum divided by sqrt(m) per direction and edge. The clade table
    pairs selected_positive and selected_negative with positive_score and
    negative_score. Copy membership is descriptive. For reconciled CTMC,
    copy_conditioning="covered" matches the observed number of covered
    foreground clades and "copies" also matches their total candidate PIC
    count. The default retains every CTMC draw.
    In tip models strata also enter the fit. The Gaussian
    bootstrap holds labels fixed. A single failed fit aborts the catalog.
    Selected sizes and clades are descriptive, without individual error control.
    For clade-effect only, partial_conjunction=K adds a separate fixed-design
    Gaussian test of at least K positive or at least K negative coefficients
    and simultaneous lower bounds to the summary. Prespecify K and the
    partial_method ("bonferroni" by default or "hybrid") independently of
    the scan. Neither result counts historical origins.
    See docs/guides/REGRESSION_SCAN.md for the null hypotheses and assumptions.
    """
    _validate_mode(
        mode,
        evolution_model,
        null_model,
        covariates,
        response_contrasts,
        copy_aggregation,
        copy_conditioning,
        strata,
        copy_targets,
    )
    if strata is not None and null_model != "conditional-ctmc":
        raise ValueError(
            "Binary strata require conditional-ctmc. Use a covariate for fixed labels."
        )
    if (
        adjustment not in ("bh", "by")
        or not isinstance(alpha, Real)
        or not 0 < alpha < 1
    ):
        raise ValueError("Expected adjustment bh or by and 0 < alpha < 1.")
    responses = _names(responses)
    covariates = () if covariates is None else _names(covariates)
    (foreground,) = _names([foreground])
    if strata is not None:
        (strata,) = _names([strata])
    replicates = _integer(replicates, "replicates", 1)
    seed = _integer(seed, "seed", 0)
    forest = ForegroundTree(tree)
    labels, groups, y, x = _aligned(
        forest,
        data,
        responses,
        foreground,
        covariates,
        strata,
        reconciled=mode == "reconciled",
    )
    edges = forest.maximal(labels[None, :])[0]
    if partial_method is not None:
        if partial_conjunction is None:
            raise ValueError("partial_method requires partial_conjunction K.")
        if partial_method not in ("bonferroni", "hybrid"):
            raise ValueError("Expected partial_method bonferroni or hybrid.")
    if partial_conjunction is not None:
        if mode != "clade-effect":
            raise ValueError("partial_conjunction requires mode clade-effect.")
        partial_conjunction = _integer(partial_conjunction, "partial_conjunction", 2)
        if partial_conjunction > len(edges):
            raise ValueError(
                f"partial_conjunction exceeds the foreground clade count ({len(edges)})."
            )
    if null_model == "copy-match":
        from nwkit.regression_scan_match import match_tables

        if (
            not isinstance(support_sizes, str)
            or support_sizes != "auto"
            or _integer(min_support, "min_support", 1) != 2
        ):
            raise ValueError(
                "copy-match requires default support_sizes and min_support."
            )
        summary, components, clades = match_tables(
            forest, edges, response_contrasts, responses, copy_targets
        )
        planned = _planned_count(planned_responses, len(summary))
        p = summary.p_global.to_numpy()
        bh, by, cutoff = _catalog(p, planned, alpha, adjustment, None)
        summary = summary.assign(
            foreground=foreground,
            mode=mode,
            evolution_model=evolution_model,
            null_model=null_model,
            num_tips=len(labels),
            num_positive_tips=int(labels.sum()),
            num_clades=len(edges),
            planned_responses=planned,
            alpha=alpha,
            adjustment=adjustment,
            p_bh=bh,
            p_by=by,
            catalog_cutoff=cutoff,
            catalog_reject=p <= cutoff,
        )
        return RegressionScanResult(summary, components, clades)
    sizes = _sizes(support_sizes, min_support, len(edges))
    validate_workspace(
        replicates,
        len(sizes),
        len(edges),
        len(labels),
        null_model == "conditional-ctmc",
    )
    pairs = None
    if null_model == "pic-sign":
        from nwkit.regression_scan_sign import prepare_sign, sign_calibrations

        pairs = prepare_sign(
            forest,
            edges,
            response_contrasts,
            responses,
            copy_aggregation or "directional",
        )
    elif mode == "reconciled":
        from nwkit.regression_scan_reconciled import (
            prepare_reconciled,
            reconciled_calibrations,
        )

        pairs = prepare_reconciled(
            forest, response_contrasts, responses, copy_aggregation or "extreme"
        )
    if pairs is not None:
        responses = tuple(pair.trait for pair in pairs)
    planned = _planned_count(planned_responses, len(responses))
    metadata = dict(
        foreground=foreground,
        covariates=",".join(covariates),
        strata=strata or "",
        mode=mode,
        evolution_model=evolution_model,
        null_model=null_model,
        num_tips=len(labels),
        num_positive_tips=int(labels.sum()),
        num_clades=len(edges),
        support_sizes=",".join(map(str, sizes)),
        replicates=replicates,
        seed=seed,
        pool_size=replicates + 1,
        p_resolution=1 / (replicates + 1),
        planned_responses=planned,
        alpha=alpha,
        adjustment=adjustment,
    )
    if pairs is not None:
        scores = np.stack([pair.scores(edges) for pair in pairs], axis=1)
        observed = np.stack(
            [reconciled_statistics(scores[:, j], sizes) for j in range(len(pairs))]
        )
        if null_model == "pic-sign":
            calibrations = sign_calibrations(
                forest, pairs, edges, observed, sizes, replicates, seed
            )
        else:
            calibrations = reconciled_calibrations(
                forest,
                pairs,
                labels,
                groups,
                len(edges),
                observed,
                sizes,
                replicates,
                seed,
                copy_conditioning=copy_conditioning,
            )
        return _tables(
            forest,
            edges,
            responses,
            sizes,
            observed,
            scores,
            list(calibrations),
            metadata,
            pairs=pairs,
            copy_conditioning=copy_conditioning,
        )
    model = BrownianScan(forest, responses, y, x)
    pooled = model.design("pooled", edges, "Pooled PGLS").fit(
        model.y, "Pooled PGLS", responses=responses
    )
    design = model.design(mode, edges, "Observed scan")
    fit = design.fit(model.y, "Observed scan", responses=responses)
    partial = None
    if partial_conjunction is not None:
        partial = _partial_conjunction(
            fit,
            design.weights,
            partial_conjunction,
            partial_method or "bonferroni",
            planned,
            alpha,
            adjustment,
        )
    observed = statistics(fit.score.T, sizes)
    if null_model == "parametric-bootstrap":
        calibrations = bootstrap_calibrations(
            model, design, observed, sizes, replicates, seed
        )
    else:
        calibrations = conditional_calibrations(
            forest,
            model,
            responses,
            labels,
            groups,
            mode,
            len(edges),
            observed,
            sizes,
            replicates,
            seed,
        )
    return _tables(
        forest,
        edges,
        responses,
        sizes,
        observed,
        fit.score,
        list(calibrations),
        metadata,
        fit=fit.original_units(model.units),
        pooled=pooled.original_units(model.units),
        partial=partial,
    )

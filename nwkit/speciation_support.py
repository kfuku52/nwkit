"""Design support for a single exact, through-origin event-average slope."""

from fractions import Fraction

import pandas as pd

from nwkit.regress import (
    _n_contributing_lineages,
    _predictor_by_event,
    _prepare_predictors,
    _prepare_responses,
    _validate_and_attach_predictors,
    _validate_rsc_coverage,
)
from nwkit.rsc_matched import MatchedPredictor


def _support_record(
    rows, predictor_tree_id, predictor, coverage_policy, *, include_details
):
    squares: dict[str, Fraction] = {}
    products: dict[str, Fraction] = {}
    # Exact sums of supplied floats preserve tiny squares and the remainder
    # after deleting a dominant event, even when its displayed share is 1.
    for event_id, copies in rows.groupby("species_event_id", sort=True):
        xx = xy = Fraction()
        for values, y in zip(
            copies["_predictor_values"], copies["raw_contrast"], strict=True
        ):
            x = Fraction(values[0])
            xx += x * x
            xy += x * Fraction(y)
        squares[event_id] = xx / len(copies)
        products[event_id] = xy / len(copies)

    # Sorted grouping breaks equal-share ties by species event ID.
    contributing = [key for key, value in squares.items() if value]
    top = max(contributing, key=squares.__getitem__, default=None)
    total = sum(squares.values(), Fraction())
    cross = sum(products.values(), Fraction())

    def omitted(key):
        if total == squares[key]:
            return None
        return (cross - products[key]) / (total - squares[key])

    share = effective = coefficient = without_max = change = None
    status = "no-variation"
    if top is not None:
        status = "single-contributing-event"
        share = float(squares[top] / total)
        effective = float(total**2 / sum(s * s for s in squares.values()))
        estimate = cross / total
        coefficient = float(estimate)
        reduced = omitted(top)
        if reduced is not None:
            status = "multiple-contributing-events"
            without_max = float(reduced)
            change = float(reduced - estimate)
    record = {
        "tree_id": rows["tree_id"].iat[0],
        "predictor_tree_id": predictor_tree_id,
        "response": rows["trait"].iat[0],
        "predictor": predictor,
        "coverage_policy": coverage_policy,
        "n_gene_contrasts": len(rows),
        "n_species_events": len(squares),
        "n_contributing_events": len(contributing),
        "status": status,
        "max_share_event_id": top,
        "max_design_share": share,
        "effective_design_events": effective,
        "coefficient": coefficient,
        "coefficient_without_max": without_max,
        "coefficient_change": change,
        "contributing_event_ids": contributing,
    }
    if include_details:
        warnings = []
        if len(contributing) < 2:
            warnings.append(status)
        elif top is not None and 2 * squares[top] > total:
            warnings.append("majority-design-share")
        record["n_contributing_lineages"] = _n_contributing_lineages(rows)
        if record["n_contributing_lineages"] == 1:
            warnings.append("single-contributing-lineage")
        record["support_warnings"] = warnings
        record["design_shares"] = {
            key: float(value / total) if total else None
            for key, value in squares.items()
        }
        record["leave_one_event_out"] = {
            key: None if (value := omitted(key)) is None else float(value)
            for key in squares
        }
    return record


def _designs(
    response_contrasts,
    predictor_contrasts,
    response,
    predictor,
    coverage_policy,
    matched_predictor,
    *,
    include_observed=False,
):
    _validate_rsc_coverage(coverage_policy, matched_predictor)
    for name, option in (
        (response, "--response-contrasts"),
        (predictor, "--predictor-contrasts"),
    ):
        if not isinstance(name, str) or not name.strip() or "," in name:
            raise ValueError(f"Select exactly one trait for {option}.")
    genes = _prepare_responses(
        response_contrasts, [response], coverage_policy, precise=True
    )
    species = _prepare_predictors(
        predictor_contrasts,
        [predictor],
        matched_predictor=matched_predictor,
        exact=True,
    )
    by_event = _predictor_by_event(species, [predictor])
    for tree_id, group in genes.groupby("tree_id", sort=True):
        rows = group[group["_eligible_for_model"] & group["_coverage_for_model"]]
        if rows.empty:
            raise ValueError(
                f"Tree '{tree_id}' has no rows after eligibility and coverage filtering."
            )
        yield (
            _validate_and_attach_predictors(
                rows,
                by_event,
                [predictor],
                matched_predictor=matched_predictor,
                include_observed=include_observed,
            ),
            species["tree_id"].iat[0],
        )


def diagnose_rsc_support(
    response_contrasts: pd.DataFrame,
    predictor_contrasts: pd.DataFrame,
    response: str,
    predictor: str,
    *,
    coverage_policy: str = "complete",
    matched_predictor: MatchedPredictor | None = None,
    include_details: bool = False,
) -> pd.DataFrame:
    """Summarize one exact event-average slope per tree, without fitting covariance.

    include_details adds a contributing lineage count, support warnings and
    dictionaries of design shares and deletion coefficients keyed by all
    original species event IDs.
    """
    return pd.DataFrame(
        _support_record(
            rows, tree_id, predictor, coverage_policy, include_details=include_details
        )
        for rows, tree_id in _designs(
            response_contrasts,
            predictor_contrasts,
            response,
            predictor,
            coverage_policy,
            matched_predictor,
        )
    )


def rsc_design_rows(
    response_contrasts: pd.DataFrame,
    predictor_contrasts: pd.DataFrame,
    response: str,
    predictor: str,
    *,
    coverage_policy: str = "complete",
    matched_predictor: MatchedPredictor | None = None,
) -> pd.DataFrame:
    """Return eligible raw x, y, gene contrast variance q, IDs and observed sets.

    Requires coverage evidence from reconciliation even for complete/any.
    Sampling covariance is separate from q and is not estimated here.
    """
    tables = []
    for rows, tree_id in _designs(
        response_contrasts,
        predictor_contrasts,
        response,
        predictor,
        coverage_policy,
        matched_predictor,
        include_observed=True,
    ):
        numerator, denominator = zip(*rows["_observed_sets"], strict=True)
        table = rows[
            [
                "tree_id",
                "gene_clade_id",
                "species_event_id",
                "lineage_clade_id",
                "species_numerator_event_id",
                "species_denominator_event_id",
                "coverage_status",
            ]
        ].copy()
        tables.append(
            table.assign(
                predictor_tree_id=tree_id,
                response=response,
                predictor=predictor,
                coverage_policy=coverage_policy,
                x=rows["_predictor_values"].str[0],
                y=rows["raw_contrast"],
                q=rows["contrast_variance"],
                numerator_observed_species_taxa=numerator,
                denominator_observed_species_taxa=denominator,
            )
        )
    return pd.concat(tables, ignore_index=True)

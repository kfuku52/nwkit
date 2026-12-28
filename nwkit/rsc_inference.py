"""Conditional small-sample inference for one fixed RSC predictor."""

import math
from collections import Counter, defaultdict
from collections.abc import Mapping
from fractions import Fraction
from numbers import Real

import numpy as np
import pandas as pd
from scipy import linalg
from scipy.stats import binom, t


def _finite(value, name):
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"{name} must be a finite number.")
    try:
        value = float(value)
    except OverflowError as exc:
        raise ValueError(f"{name} exceeds numerical range. Check units.") from exc
    if not math.isfinite(value):
        raise ValueError(f"{name} must be a finite number.")
    return value


def _probability(value, name="confidence_level"):
    value = _finite(value, name)
    if not 0 < value < 1:
        raise ValueError(f"{name} must be strictly between zero and one.")
    return value


def _label(value):
    return isinstance(value, str) and bool(value.strip())


def _orientations(rows):
    columns = [
        "species_event_id",
        "species_numerator_event_id",
        "species_denominator_event_id",
    ]
    if not set(columns) <= set(rows):
        raise ValueError("Supply original species event and oriented daughter IDs.")
    sides: dict[str, tuple[str, str]] = {}
    for event, left, right in rows[columns].itertuples(index=False, name=None):
        if not _label(left) or not _label(right) or len({event, left, right}) != 3:
            raise ValueError("Expected distinct event and daughter IDs.")
        if sides.setdefault(event, (left, right)) != (left, right):
            raise ValueError("Inconsistent species event orientation.")
    return sides


class _Design:
    """One family of rsc_design_rows, preserving row order and whole-event sums."""

    def __init__(self, rows):
        required = {"x", "y", "species_event_id", "lineage_clade_id"}
        if (
            not isinstance(rows, pd.DataFrame)
            or rows.empty
            or not rows.columns.is_unique
            or not required <= set(rows)
        ):
            raise ValueError(
                "Expected nonempty RSC rows with x, y, species_event_id and lineage_clade_id."
            )
        for key in (
            "tree_id",
            "predictor_tree_id",
            "response",
            "predictor",
            "coverage_policy",
        ):
            if key in rows and (
                not _label(rows[key].iat[0]) or rows[key].nunique(dropna=False) != 1
            ):
                raise ValueError(f"Expected one {key} per design.")
        if "gene_clade_id" in rows and not rows.gene_clade_id.is_unique:
            raise ValueError("Repeated gene_clade_id within one design.")
        self.events = rows.species_event_id.tolist()
        self.x = np.array([_finite(x, "x") for x in rows.x])
        self.y = np.array([_finite(y, "y") for y in rows.y])
        self.counts = Counter(self.events)
        self.lineages = defaultdict(set)
        # Use the same exact sums of supplied floats as speciation_support.
        # This also preserves small remaining events after a dominant deletion.
        self.xx: dict[str, Fraction] = defaultdict(Fraction)
        self.xy: dict[str, Fraction] = defaultdict(Fraction)
        self.signed_x: dict[str, Fraction] = defaultdict(Fraction)
        for event, lineage, x, y in zip(
            self.events, rows.lineage_clade_id, self.x, self.y, strict=True
        ):
            if not _label(event) or not _label(lineage):
                raise ValueError("Expected nonempty event and lineage IDs.")
            weight_x = Fraction(x) / self.counts[event]
            self.xx[event] += weight_x * Fraction(x)
            self.xy[event] += weight_x * Fraction(y)
            self.signed_x[event] += weight_x
            if x:
                self.lineages[event].add(lineage)
        self.total = sum(self.xx.values(), Fraction())

    def summary(self, events=None):
        selected = list(self.counts if events is None else events)
        support = [e for e in selected if self.xx[e]]
        total = sum((self.xx[e] for e in support), Fraction())
        lineages = set().union(*(self.lineages[e] for e in support))
        warnings = []
        coefficient = share = None
        if total:
            coefficient = _finite(
                sum(self.xy[e] for e in support) / total, "coefficient"
            )
            largest = max(self.xx[e] for e in support)
            share = float(largest / total)
            if len(support) == 1:
                warnings.append("single-contributing-event")
            elif 2 * largest > total:
                warnings.append("majority-design-share")
            if len(lineages) == 1:
                warnings.append("single-contributing-lineage")
            if len(support) < 20:
                warnings.append("few-contributing-events")
        else:
            warnings.append("no-variation" if selected else "no-events")
        return dict(
            coefficient=coefficient,
            n_gene_contrasts=sum(self.counts[e] for e in selected),
            n_species_events=len(selected),
            n_contributing_events=len(support),
            n_contributing_lineages=len(lineages),
            max_design_share=share,
            support_warnings=warnings,
            design_share_lost=float((self.total - total) / self.total)
            if self.total
            else None,
        )

    def require_support(self):
        if not self.total:
            raise ValueError("No nonzero predictor contrasts.")


def _whiten(design, covariance):
    c = np.asarray(covariance)
    n = len(design.x)
    if (
        c.shape not in {(n,), (n, n)}
        or c.dtype.kind not in "iuf"
        or not np.isfinite(c).all()
    ):
        raise ValueError(
            "Supply a finite relative covariance vector or square matrix in row order."
        )
    c = c.astype(float, copy=False)
    operator = np.array(
        [
            _finite(Fraction(x) / design.counts[e] / design.total, "slope loading")
            for e, x in zip(design.events, design.x, strict=True)
        ]
    )
    if c.ndim == 1:
        if np.any(c <= 0):
            raise ValueError("Relative covariance must be positive definite.")
        scale = np.sqrt(c)
        return design.x / scale, design.y / scale, scale * operator
    if not np.allclose(c, c.T, rtol=1e-12, atol=0):
        raise ValueError("Relative covariance must be symmetric.")
    try:
        factor = linalg.cholesky(c, lower=True)
    except linalg.LinAlgError as exc:
        raise ValueError("Relative covariance must be positive definite.") from exc
    x, y = linalg.solve_triangular(
        factor, np.column_stack((design.x, design.y)), lower=True
    ).T
    return x, y, factor.T @ operator


def gaussian_slope_test(rows, relative_covariance, *, null=0.0, confidence_level=0.95):
    """Exact t pivot for y ~ N(beta*x, scale*C), with fixed x and pre-specified C.

    C is a vector of relative variances or a dense covariance in design row
    order. No components are fitted. See support_warnings in the returned dict.
    """
    design = _Design(rows)
    design.require_support()
    level = _probability(confidence_level)
    null = _finite(null, "null")
    if len(rows) < 3:
        raise ValueError("Gaussian inference requires at least three rows.")
    x, y, direction = _whiten(design, relative_covariance)
    x_norm, slope_norm = linalg.norm(x), linalg.norm(direction)
    if not all(math.isfinite(v) and v > 0 for v in (x_norm, slope_norm)):
        raise ValueError(
            "Degenerate whitened direction. Check predictor and covariance units."
        )
    # With unit columns, |R22| is the sine of their angle. At collinearity
    # the second QR vector is arbitrary and must stay out of the projection.
    directions = np.column_stack((x / x_norm, direction / slope_norm))
    basis, upper = linalg.qr(directions, mode="economic")
    if abs(upper[1, 1]) <= np.finfo(float).eps * len(rows):
        basis = basis[:, :1]
    df = len(rows) - basis.shape[1]
    residual = y - basis @ (basis.T @ y)
    length = linalg.norm(residual)
    if length <= np.finfo(float).eps * len(rows) * linalg.norm(y):
        raise ValueError("Degenerate residual scale after projection.")
    se = slope_norm * (length / math.sqrt(df))
    if not math.isfinite(se) or se <= 0:
        raise ValueError(
            "Degenerate standard error. Check contrast and covariance units."
        )
    result = design.summary()
    beta = result["coefficient"]
    statistic = (beta - null) / se
    margin = t.isf((1 - level) / 2, df) * se
    return dict(
        **result,
        null=null,
        confidence_level=level,
        standard_error=se,
        degrees_of_freedom=df,
        statistic=statistic,
        p_value=2 * t.sf(abs(statistic), df),
        ci_lower=beta - margin,
        ci_upper=beta + margin,
    )


def block_sign_test(rows, *, blocks=None, null=0.0, confidence_level=0.95):
    """Invert a two-sided sign test of a common center of independent symmetric ratios.

    Map every event ID to a pre-specified block label, or use one block per
    event. Ties count against rejection in both tails. Inspect support_warnings
    and justify independence separately, especially across shared lineages.
    """
    design = _Design(rows)
    design.require_support()
    level = _probability(confidence_level)
    null = _finite(null, "null")
    if blocks is None:
        blocks = {e: e for e in design.counts}
    if not isinstance(blocks, Mapping) or set(blocks) != set(design.counts):
        raise ValueError("blocks must map every event ID to one block.")
    xx: dict[str | int, Fraction] = defaultdict(Fraction)
    xy: dict[str | int, Fraction] = defaultdict(Fraction)
    by_lineage = defaultdict(set)
    for event, block in blocks.items():
        if not (
            _label(block)
            or isinstance(block, (int, np.integer))
            and not isinstance(block, bool)
        ):
            raise ValueError("Each block needs a nonempty string or integer label.")
        xx[block] += design.xx[event]
        xy[block] += design.xy[event]
        for lineage in design.lineages[event]:
            by_lineage[lineage].add(block)
    ratios = {
        b: _finite(xy[b] / value, "block ratio") for b, value in xx.items() if value
    }
    ordered = sorted(ratios.values())
    n = len(ordered)
    above = sum(r > null for r in ordered)
    below = sum(r < null for r in ordered)
    p = min(1.0, 2 * binom.cdf(n - max(above, below), n, 0.5))
    # First sign count whose lower tail exceeds alpha/2. Equality rejects.
    tail = (1 - level) / 2
    k = int(binom.ppf(tail, n, 0.5))
    if binom.cdf(k, n, 0.5) <= tail:
        k += 1
    result = design.summary()
    warnings = result["support_warnings"]
    if any(len(group) > 1 for group in by_lineage.values()):
        warnings.append("lineage-spans-blocks")
    if k == 0:
        warnings.append("insufficient-sign-resolution")
    return dict(
        **result,
        null=null,
        confidence_level=level,
        n_blocks=n,
        n_zero_design_blocks=len(xx) - n,
        block_ratios=ratios,
        n_above=above,
        n_below=below,
        n_tied=n - above - below,
        p_value=p,
        minimum_p_value=math.ldexp(1.0, 1 - n),
        ci_lower=ordered[k - 1] if k else -math.inf,
        ci_upper=ordered[-k] if k else math.inf,
    )

"""Cross-fitted covariance ratios for one fixed, exact RSC predictor."""

import math
from collections.abc import Mapping

import numpy as np
import pandas as pd
from scipy import linalg, optimize
from scipy.stats import t

from nwkit.rsc_inference import (
    _Design,
    _finite,
    _label,
    _orientations,
    _probability,
    gaussian_slope_test,
)

_EPS = np.finfo(float).eps
_SOURCE = ("predictor_tree_id", "predictor", "coverage_policy")
_SIDES = {"species_numerator_event_id", "species_denominator_event_id"}
_COLUMNS = {
    *_SOURCE,
    *_SIDES,
    "tree_id",
    "gene_clade_id",
    "species_event_id",
    "lineage_clade_id",
    "coverage_status",
    "numerator_observed_species_taxa",
    "denominator_observed_species_taxa",
    "response",
    "x",
    "y",
    "q",
}


def _partition(families, folds, groups):
    if (
        not isinstance(families, Mapping)
        or not families
        or not all(map(_label, families))
    ):
        raise ValueError("Supply a nonempty mapping from family names to design rows.")
    for name, labels in (("folds", folds), ("groups", groups)):
        if name == "groups" and labels is None:
            continue
        if not isinstance(labels, Mapping) or set(labels) != set(families):
            raise ValueError(f"{name} must map exactly the supplied families.")
        if not all(
            _label(v) or isinstance(v, (int, np.integer)) and not isinstance(v, bool)
            for v in labels.values()
        ):
            raise ValueError(f"{name} must be nonempty string or integer labels.")
    if len(set(folds.values())) < 2:
        raise ValueError("Supply at least two nonempty folds.")
    if groups is not None:
        assigned: dict[str | int, str | int] = {}
        for name, group in groups.items():
            if assigned.setdefault(group, folds[name]) != folds[name]:
                raise ValueError("Keep related families in the same fold.")


def _check_panel(families):
    source = None
    trees: set[str] = set()
    orientations: dict[str, tuple[str, str]] = {}
    parents: dict[str, str] = {}
    if len({id(rows) for rows in families.values()}) != len(families):
        raise ValueError("Supply each family only once.")
    for rows in families.values():
        identity = tuple(rows[k].iat[0] if k in rows else None for k in _SOURCE)
        if source is not None and identity != source:
            raise ValueError(
                "Use the same predictor tree, predictor and coverage_policy."
            )
        source = identity
        if "coverage_policy" in rows and identity[2] not in (
            "matched",
            "complete",
            "any",
        ):
            raise ValueError("Invalid coverage_policy.")
        if "tree_id" in rows:
            key = rows.tree_id.iat[0]
            if key in trees:
                raise ValueError("Supply one family per tree_id.")
            trees.add(key)
        if _SIDES.intersection(rows):
            for event, sides in _orientations(rows).items():
                if orientations.setdefault(event, sides) != sides:
                    raise ValueError("Inconsistent species event orientation.")
                for side in sides:
                    if parents.setdefault(side, event) != event:
                        raise ValueError("Inconsistent parent of a species clade.")


def _relative_variances(rows):
    if "q" not in rows:
        raise ValueError("Supply positive evolutionary contrast variances q.")
    q = np.array([_finite(v, "q") for v in rows.q])
    ordered = np.sort(q)
    if ordered[0] <= 0 or ordered[0] / ordered[-1] <= len(q) * _EPS:
        raise ValueError("Expected positive, numerically well-conditioned q.")
    # Scale first so the median neither overflows nor rounds to a subnormal.
    lo, hi = ordered[(len(q) - 1) // 2], ordered[len(q) // 2]
    return (q / hi) / ((1 + lo / hi) / 2)


class _Family:
    """Retain raw rows for prediction, cache the residual experiment for training."""

    def __init__(self, rows):
        if isinstance(rows, pd.DataFrame) and (rows.attrs or set(rows) - _COLUMNS):
            raise ValueError(
                "Supply only rsc_design_rows fields, without measurement error, "
                "sampling covariance or replicate metadata."
            )
        if isinstance(rows, pd.DataFrame) and rows.columns.is_unique:
            for key in ("gene_clade_id", "species_event_id", "lineage_clade_id"):
                if key in rows and not all(map(_label, rows[key])):
                    raise ValueError(f"Expected nonempty labels in {key}.")
        design = _Design(rows)
        design.require_support()
        if len(rows) < 3:
            raise ValueError("Each family requires at least three rows.")
        self.design = design
        self.rows = rows
        self.diagonal = _relative_variances(rows)
        self.events = pd.get_dummies(rows.species_event_id, dtype=float).to_numpy()
        self.lineages = pd.get_dummies(rows.lineage_clade_id, dtype=float).to_numpy()
        self._project()
        self.components = self._rank_components()

    def _project(self):
        # Whiten the baseline *before* projecting. This is a fixed change of
        # residual coordinates, adding only a constant to the angular objective.
        weight = 1 / np.sqrt(self.diagonal)
        x, y = self.design.x, self.design.y
        x_scale, y_scale = np.max(np.abs(x)), np.max(np.abs(y))
        xw = weight * (x / x_scale)
        yw = weight * (y / (y_scale or 1.0))
        h = linalg.qr(xw[:, None])[0][:, 1:]
        r = h.T @ yw
        length = linalg.norm(r)
        if length <= _EPS * len(x) * linalg.norm(yw):
            raise ValueError("Degenerate residual scale after removing the slope.")

        # Diagonalize the event component once. Only the much smaller
        # lineage update needs a factorization at each trial point.
        e = weight[:, None] * self.events
        self.event_scale = np.max(np.sum(e**2, axis=0))
        u, s, _ = linalg.svd(h.T @ e, full_matrices=True)
        self.eigen = np.zeros(len(r))
        self.eigen[: len(s)] = s**2 / self.event_scale
        self.r = u.T @ (r / length)
        z = xw[:, None] * self.lineages
        z = z[:, np.any(self.lineages[x != 0], axis=0)]
        if z.shape[1] == 1:
            # The only column is the removed fixed effect, exactly.
            self.slope_scale = 0.0
            self.z = np.zeros((len(r), 1))
        else:
            norm = np.sqrt(np.max(np.sum(z**2, axis=0)))
            self.slope_scale = float(x_scale) * float(norm)
            if not 0 < self.slope_scale < math.inf:
                raise ValueError(
                    "Lineage scale outside numerical range. Check predictor units."
                )
            self.z = u.T @ (h.T @ (z / norm))

    def _rank_components(self):
        # Only ZZ' has off-diagonal entries. An orthogonal transformation
        # can collect them in one row, preserving the singular values of
        # [vec(I), vec(diag(eigen)), vec(ZZ')] without normal equations.
        zz = self.z @ self.z.T
        columns = np.zeros((len(self.r) + 1, 3))
        columns[:-1, 0] = 1
        columns[:-1, 1] = self.eigen
        columns[:-1, 2] = zz.diagonal()
        np.fill_diagonal(zz, 0)
        columns[-1, 2] = linalg.norm(zz.ravel())
        return np.linalg.qr(columns, mode="r")

    def covariance(self, a, b):
        # BLAS implementations differ in whether matmul signals overflow.
        with np.errstate(over="ignore", invalid="ignore"):
            z = (math.sqrt(b) * self.design.x)[:, None] * self.lineages
            c = np.diag(self.diagonal) + a * (self.events @ self.events.T) + z @ z.T
        if not np.isfinite(c).all():
            raise ValueError(
                "Predicted covariance outside numerical range. Check units."
            )
        eigen = linalg.eigvalsh(c)
        if eigen[0] <= len(c) * _EPS * eigen[-1]:
            raise ValueError("Ill-conditioned predicted covariance. Check units.")
        return c


class _Batch:
    """Pad similar residual experiments to their local maxima."""

    def __init__(self, training, indices, event, slope):
        self.indices = np.array(indices)
        self.df = np.array([len(training[i].r) for i in indices])
        width = max(training[i].z.shape[1] for i in indices)
        shape = (len(indices), max(self.df))
        self.r = np.zeros(shape)
        self.eigen = np.zeros(shape)
        self.z = np.zeros((*shape, width))
        for row, i in enumerate(indices):
            f = training[i]
            d = len(f.r)
            self.r[row, :d] = f.r
            self.eigen[row, :d] = f.eigen * event[i]
            self.z[row, :d, : f.z.shape[1]] = f.z * slope[i]

    def evaluate(self, a, b):
        diagonal = 1 + a * self.eigen
        w = 1 / diagonal
        wz = self.z * w[:, :, None]
        gram = self.z.transpose(0, 2, 1) @ wz
        kernel = np.eye(gram.shape[1]) + b * gram
        # Matrix determinant lemma and Woodbury for M = D + b Z Z'.
        logdet = np.log1p(a * self.eigen).sum(axis=1) + np.linalg.slogdet(kernel)[1]
        cross = wz.transpose(0, 2, 1) @ self.r[:, :, None]
        moment = wz.transpose(0, 2, 1) @ (self.eigen[:, :, None] * wz)
        solved = np.linalg.solve(kernel, np.concatenate((cross, gram, moment), axis=2))
        z_score = solved[:, :, :1]
        score = w * (self.r - b * (self.z @ z_score)[:, :, 0])
        # r'M^-1 r = score'M score, a sum of squares even near a perfect fit.
        squares = score**2
        zz = (z_score**2).sum(axis=(1, 2))
        quad = (diagonal * squares).sum(axis=1) + b * zz
        value = logdet + self.df * np.log(quad)
        # d logdet(M) = tr(M^-1 dM), d quad = -score' dM score.
        dg, dm = np.split(solved[:, :, 1:], 2, axis=2)
        da = (w * self.eigen).sum(axis=1) - b * np.trace(dm, axis1=1, axis2=2)
        da -= self.df * (squares * self.eigen).sum(axis=1) / quad
        db = np.trace(dg, axis1=1, axis2=2) - self.df * zz / quad
        return value, da, db


class _Training:
    """Batched residual likelihood in units determined only by training designs."""

    def __init__(self, training):
        self.event_scale = max(f.event_scale for f in training)
        self.slope_scale = max(f.slope_scale for f in training)
        if not self.slope_scale:
            raise ValueError(
                "Unidentifiable lineage ratio: single-lineage support throughout training."
            )
        event = np.array([f.event_scale / self.event_scale for f in training])
        slope = np.array([f.slope_scale / self.slope_scale for f in training])
        # Column scaling commutes with the family's orthogonal compression.
        self.components = np.stack([f.components for f in training])
        self.components[:, :, 1] *= event[:, None]
        self.components[:, :, 2] *= slope[:, None] ** 2
        self.df = np.array([len(f.r) for f in training])
        self.check_rank(0.0, 0.0)

        # Halve each axis from its training maximum. Padding stays below
        # a factor of two per axis and a uniform panel uses a single batch.
        height = max(len(f.r) for f in training)
        width = max(f.z.shape[1] for f in training)
        groups: dict[tuple[int, int], list[int]] = {}
        for i, f in enumerate(training):
            key = (
                (height // len(f.r)).bit_length(),
                (width // f.z.shape[1]).bit_length(),
            )
            groups.setdefault(key, []).append(i)
        self.batches = [
            _Batch(training, indices, event, slope) for indices in groups.values()
        ]

    def check_rank(self, a, b):
        shape = self.components @ np.array([1.0, a, b])
        unit = shape / np.linalg.norm(shape, axis=1, keepdims=True)
        changes = self.components[:, :, 1:]
        changes = changes - unit[:, :, None] * (unit[:, None, :] @ changes)
        singular = linalg.svdvals(changes.reshape(-1, 2))
        if singular[-1] <= math.sqrt(_EPS * self.df.sum()):
            raise ValueError(
                "Unidentifiable or numerically rank deficient training covariance shapes."
            )

    def objective(self, theta):
        """Mean angular deviance and gradient in log1p ratio coordinates."""
        a, b = np.expm1(theta)
        # Reduce in training order, giving every family the same weight.
        values = np.empty((3, len(self.df)))
        for batch in self.batches:
            values[:, batch.indices] = batch.evaluate(a, b)
        value, da, db = values
        return value.mean(), np.array([(1 + a) * da.mean(), (1 + b) * db.mean()])

    def fit(self):
        # A numerical guard, never a fitted upper boundary. The components
        # have spectral norm at most one after training-only rescaling.
        limit = math.log1p(1 / math.sqrt(_EPS))
        fits = []
        for start in ([0.0, 0.0], [2.0, 2.0]):
            fit = optimize.minimize(
                self.objective,
                start,
                jac=True,
                method="L-BFGS-B",
                bounds=[(0, limit)] * 2,
                options=dict(ftol=1e-14, gtol=1e-9, maxls=50),
            )
            if not fit.success or not math.isfinite(fit.fun):
                raise ValueError(f"Covariance optimization failed: {fit.message}")
            fits.append(fit)
        best = min(fits, key=lambda fit: fit.fun)
        edges = ([limit, 0], [0, limit], [limit, limit])
        if max(best.x) >= limit or any(self.objective(p)[0] <= best.fun for p in edges):
            raise ValueError("Unbounded or numerically unreliable covariance optimum.")
        gradient = np.where(best.x == 0, np.minimum(0, best.jac), best.jac)
        if not np.isfinite(gradient).all() or np.max(np.abs(gradient)) > 1e-5:
            raise ValueError("Covariance optimization failed the gradient check.")
        a, b = np.expm1(best.x)
        self.check_rank(a, b)
        # Even a positive subnormal can lose enough significant digits to
        # change the predicted covariance after conversion to raw units.
        raw_b = float(b) / self.slope_scale / self.slope_scale
        if not math.isclose(
            raw_b * self.slope_scale * self.slope_scale, b, rel_tol=math.sqrt(_EPS)
        ):
            raise ValueError(
                "Lineage ratio outside numerical range. Check predictor units."
            )
        return a / self.event_scale, raw_b


def _common_test(family, covariance, null, level):
    design = family.design
    x, y = design.x, design.y
    sx, sy = np.max(np.abs(x)), np.max(np.abs(y))
    xw, yw = linalg.solve_triangular(
        linalg.cholesky(covariance, lower=True),
        np.column_stack((x / sx, y / sy)),
        lower=True,
    ).T
    norm = linalg.norm(xw)
    direction = xw / norm
    fitted = direction @ yw
    length = linalg.norm(yw - fitted * direction)
    if length <= _EPS * len(y) * linalg.norm(yw):
        raise ValueError("Degenerate residual scale in common GLS fit.")
    df = len(y) - 1
    beta = (fitted / norm) * sy / sx
    se = (length / norm / math.sqrt(df)) * sy / sx
    if not math.isfinite(se) or se <= 0:
        raise ValueError("Degenerate standard error. Check contrast units.")
    statistic = (beta - null) / se
    margin = t.isf((1 - level) / 2, df) * se
    result = design.summary()
    result.update(
        coefficient=beta,
        standard_error=se,
        degrees_of_freedom=df,
        null=null,
        confidence_level=level,
        statistic=statistic,
        p_value=2 * t.sf(abs(statistic), df),
        ci_lower=beta - margin,
        ci_upper=beta + margin,
    )
    return result


def crossfit_rsc(
    families: Mapping[str, pd.DataFrame],
    folds: Mapping[str, str | int],
    *,
    estimand: str = "event-average",
    null: float = 0.0,
    confidence_level: float = 0.95,
    groups: Mapping[str, str | int] | None = None,
) -> pd.DataFrame:
    """Fit covariance ratios outside each fold and test each held-out slope.

    Supply one rsc_design_rows frame per family, with no measurement error.
    Preassign at least two folds. Optional group labels enforce keeping
    related families together. The event-average coefficient uses the raw
    event weights. "common" uses GLS. Both t references are approximate
    after covariance estimation. See docs/guides/RSC_CALIBRATION.md.
    """
    _partition(families, folds, groups)
    if estimand not in ("event-average", "common"):
        raise ValueError("estimand must be 'event-average' or 'common'.")
    null = _finite(null, "null")
    level = _probability(confidence_level)
    panel = {}
    for name, rows in families.items():
        try:
            panel[name] = _Family(rows)
        except ValueError as exc:
            raise ValueError(f"Family {name!r}: {exc}") from exc
    _check_panel(families)
    results = {}
    for fold in dict.fromkeys(folds.values()):
        training = [f for name, f in panel.items() if folds[name] != fold]
        try:
            a, b = _Training(training).fit()
        except ValueError as exc:
            raise ValueError(f"Training outside fold {fold!r}: {exc}") from exc
        for name, family in panel.items():
            if folds[name] != fold:
                continue
            try:
                c = family.covariance(a, b)
                if estimand == "common":
                    test = _common_test(family, c, null, level)
                else:
                    test = gaussian_slope_test(
                        family.rows, c, null=null, confidence_level=level
                    )
                if not all(
                    math.isfinite(test[key])
                    for key in (
                        "coefficient",
                        "standard_error",
                        "statistic",
                        "p_value",
                        "ci_lower",
                        "ci_upper",
                    )
                ):
                    raise ValueError(
                        "Nonfinite inference result. Check contrast units."
                    )
            except ValueError as exc:
                raise ValueError(f"Held-out family {name!r}: {exc}") from exc
            results[name] = dict(
                **test,
                estimand=estimand,
                fold=fold,
                n_training_families=len(training),
                event_ratio=a,
                lineage_ratio=b,
                event_boundary=a == 0,
                lineage_boundary=b == 0,
                few_training_families=len(training) < 20,
            )
    return (
        pd.DataFrame.from_dict(results, orient="index")
        .loc[list(families)]
        .rename_axis("family")
    )

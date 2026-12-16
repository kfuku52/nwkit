"""Estimate a common scale for per-tip detection errors from held-out zeros."""

from dataclasses import dataclass

import numpy as np
from scipy.special import softmax

from nwkit.copy_modules import (
    _HURDLE_RATES,
    _hurdle_emissions,
    _hurdle_grid,
    _hurdle_kernel,
    _inside,
    _outside,
    _topology,
    _validated_counts,
)


@dataclass(frozen=True)
class DetectionCalibration:
    """One training fit and an outer family-fold evaluation.

    fold is one-based and in input family order. Candidate metrics have
    shape (candidates, folds, tips), averaged over families within each fold.
    Every prediction conditions on all other tips of that same family.
    """

    alpha: float
    false_negative: dict[str, float]
    candidates: np.ndarray
    fold: np.ndarray
    fold_alpha: np.ndarray
    log_loss: np.ndarray
    brier: np.ndarray
    predicted_zero: np.ndarray

    @property
    def fold_sizes(self):
        return np.bincount(self.fold)[1:]

    def mean_loss(self):
        """Full-data objective for each candidate."""
        return np.average(self.log_loss.mean(axis=2), axis=1, weights=self.fold_sizes)

    def cross_fitted(self, values):
        """Select each fold's held-out metrics using its training-only alpha."""
        index = np.searchsorted(self.candidates, self.fold_alpha)
        return values[index, np.arange(len(index))]


def _alpha_grid(missing, alphas):
    if alphas is None:
        # Include the historical 0, 1/2 and 1 controls. Allow amplification
        # up to the probability constraint rather than assuming shrinkage.
        upper = 0.999 / missing.max()
        grid = np.arange(41) / 40
        if upper > 1:
            grid = np.r_[grid, np.geomspace(1, upper, 13)[1:]]
        alphas = grid[grid * missing.max() < 1]
    values = np.asarray(alphas, dtype=float)
    if (
        values.ndim != 1
        or len(values) < 2
        or not np.isfinite(values).all()
        or (values < 0).any()
        or (values * missing.max() >= 1).any()
        or len(np.unique(values)) != len(values)
    ):
        raise ValueError("Supply distinct nonnegative alphas with alpha * missing < 1.")
    return np.sort(values)


class _ZeroPredictor:
    """Use one inside/outside traversal per rate to leave every tip out."""

    def __init__(self, tree, names):
        self.nodes, self.children, _, height = _topology(tree, names)
        self.positions = {k: i for i, k in enumerate(names)}
        self.grid, self.prior = _hurdle_grid()
        self.models = [
            {
                v: _hurdle_kernel(rate, v.dist / height, self.grid)[0]
                for v in self.nodes[1:]
            }
            for rate in _HURDLE_RATES
        ]
        self.width = max(1, 2**20 // (len(self.nodes) * len(self.prior)))

    def _conditional(self, states, p, emissions, errors):
        ll, inside, message, prior = _inside(
            states,
            self.nodes,
            self.children,
            self.positions,
            p,
            len(self.prior),
            self.prior,
            emissions,
        )
        log_other = np.empty(states.shape)
        prob = np.empty(states.shape)
        for v, _, _, outside in _outside(
            self.nodes, self.children, p, message, prior, len(states)
        ):
            if not v.is_leaf:
                continue
            j = self.positions[v.name]
            # P(other tips | rate) = P(all | rate) / P(this count | others, rate).
            # Using the full likelihood as the mixture weight would leak the target.
            evidence = (outside * inside[v]).sum(axis=1)
            if (evidence <= 0).any():
                raise ArithmeticError(
                    "Zero predictive likelihood for an observed count."
                )
            log_other[:, j] = ll - np.log(evidence)
            prob[:, j] = outside[:, 0] + outside[:, 1:].sum(axis=1) * errors[v.name]
        return log_other, prob

    def predict(self, counts, errors):
        codes, emissions = _hurdle_emissions(counts, self.grid, errors)
        pred = np.empty(counts.shape)
        for start in range(0, len(counts), self.width):
            sl = slice(start, start + self.width)
            terms = [
                self._conditional(codes[sl], p, emissions, errors) for p in self.models
            ]
            weights = softmax(np.stack([ll for ll, _ in terms]), axis=0)
            pred[sl] = sum(w * term[1] for w, term in zip(weights, terms, strict=True))
        if not np.all((pred >= 0) & (pred <= 1)):
            raise ArithmeticError("Invalid held-tip zero probabilities.")
        return pred


def calibrate_detection(
    tree, names, family_ids, counts, busco_missing, *, folds=5, seed=0, alphas=None
):
    """Estimate alpha for P(nondetection | present) = alpha * BUSCO Missing fraction.

    Minimize mean binary log loss across held-out tips and families on a
    deterministic grid. Outer folds hold entire families out of scale
    selection. Use the full-catalog alpha for subsequent discovery.
    """
    counts = _validated_counts(names, family_ids, counts)
    if not isinstance(folds, (int, np.integer)) or not 2 <= folds <= len(counts):
        raise ValueError("Expected between two and the number of families for folds.")
    if not isinstance(seed, (int, np.integer)) or seed < 0:
        raise ValueError("Expected a nonnegative integer seed.")
    if set(busco_missing) != set(names):
        raise ValueError("Expected one BUSCO Missing fraction per tree tip.")
    missing = np.asarray([busco_missing[k] for k in names], dtype=float)
    if (
        missing.shape != (len(names),)
        or not np.all((missing >= 0) & (missing <= 1))
        or not missing.any()
    ):
        raise ValueError("Expected BUSCO Missing fractions in [0,1], not all zero.")
    candidates = _alpha_grid(missing, alphas)
    predictor = _ZeroPredictor(tree, names)
    # Sorting before shuffling makes fold assignments independent of input order.
    order = np.random.default_rng(seed).permutation(np.argsort(family_ids))
    parts = np.array_split(np.arange(len(counts)), folds)
    fold = np.empty(len(counts), dtype=int)
    for j, rows in enumerate(parts, 1):
        fold[order[rows]] = j
    ordered = counts[order]
    zeros = ordered == 0
    loss = np.empty((len(candidates), folds, len(names)))
    brier = np.empty_like(loss)
    predicted = np.empty_like(loss)
    for i, alpha in enumerate(candidates):
        errors = dict(zip(names, alpha * missing, strict=True))
        pred = predictor.predict(ordered, errors)
        for j, rows in enumerate(parts):
            actual = zeros[rows]
            p = pred[rows]
            observed = np.where(actual, p, 1 - p)
            if (observed <= 0).any():
                raise ArithmeticError("Impossible held-out outcome.")
            loss[i, j] = -np.log(observed).mean(axis=0)
            brier[i, j] = np.square(actual - p).mean(axis=0)
            predicted[i, j] = p.mean(axis=0)
    risk = loss.mean(axis=2) * np.bincount(fold)[1:]

    def choose(scores):
        return float(candidates[np.argmin(scores)])

    alpha = choose(risk.sum(axis=1))
    # Never inspect the held-out fold's risk, even to break a tie.
    training = np.array(
        [choose(risk[:, np.arange(folds) != j].sum(axis=1)) for j in range(folds)]
    )
    return DetectionCalibration(
        alpha,
        dict(zip(names, alpha * missing, strict=True)),
        candidates,
        fold,
        training,
        loss,
        brier,
        predicted,
    )

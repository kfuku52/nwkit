"""Conditional randomization of a binary tip trait under a two-state CTMC."""

from dataclasses import dataclass

import numpy as np

from nwkit.ordinary_regression import (
    _validate_ordinary_tree,
    build_phylogenetic_covariance,
)

# Equal prior mass on normalized rates and stationary frequencies. The
# conditioning event reweights these combinations before any predictor is seen.
DEFAULT_RATES = (0.25, 1.0, 4.0, 16.0)
DEFAULT_FREQUENCIES = (0.2, 0.5, 0.8)


@dataclass(frozen=True)
class ConditionalTest:
    """Per-predictor results. Component rows follow the order of the two weights."""

    positive_tips: int
    positive_clades: int
    correlations: np.ndarray
    component_p_values: np.ndarray
    statistic: np.ndarray
    p_value: np.ndarray
    effective_replicates: int


def _conditional_result(positive, clades, observed, individual, accepted):
    p_value = individual.max(axis=0)
    statistic = np.sign(observed[0]) * np.abs(observed).min(axis=0)
    discordant = observed[0] * observed[1] <= 0
    statistic[discordant] = 0.0
    p_value[discordant] = 1.0
    return ConditionalTest(
        positive, clades, observed, individual, statistic, p_value, accepted
    )


@dataclass(frozen=True)
class ConditionalHistories:
    """Tip states, ancestral root and number of 0-to-1 jumps below that root."""

    tips: np.ndarray
    root: np.ndarray
    gains: np.ndarray


def _bridge_gains(start, end, time, freq, rng):
    """Count actual gains, including multiple hits, on two-state CTMC bridges.

    In units of the total rate, a unit-rate Poisson clock redraws the state
    from the stationary distribution. Conditional on at least one redraw,
    only the last state is fixed by the endpoint.
    """
    redraw = -np.expm1(-time)
    hit = redraw * np.where(end == 1, freq, 1 - freq)
    # An endpoint change requires a redraw. With equal endpoints the
    # no-redraw path has probability exp(-time) before conditioning.
    active = (start != end) | (rng.random(len(end)) < hit / (hit + np.exp(-time)))
    gains = np.zeros(len(end), dtype=np.int64)
    idx = np.flatnonzero(active)
    # First event time on a nonempty interval, then an ordinary Poisson
    # process for the remaining events. The last event always gives 'end'.
    first = -np.log1p(-rng.random(len(idx)) * redraw[idx])
    remaining = rng.poisson(np.maximum(0.0, time[idx] - first))
    state = start[idx].copy()
    p = freq[idx]
    while np.any(remaining):
        active_rows = np.flatnonzero(remaining)
        new = rng.random(len(active_rows)) < p[active_rows]
        gains[idx[active_rows]] += (state[active_rows] == 0) & new
        state[active_rows] = new
        remaining[active_rows] -= 1
    gains[idx] += (state == 0) & (end[idx] == 1)
    return gains


def _projection(covariance):
    """GLS precision after projecting out the intercept."""
    precision = np.linalg.inv(covariance)
    direction = precision.sum(axis=0)
    return precision - np.outer(direction, direction) / direction.sum()


class ConditionalTestUnavailable(ValueError):
    """A valid cohort lacks information for a conditional association test."""


def _adjustment_basis(n, covariates, strata):
    z = np.empty((n, 0)) if covariates is None else np.asarray(covariates, dtype=float)
    if z.ndim != 2 or z.shape[0] != n or not np.isfinite(z).all():
        raise ValueError("Expected finite tip by covariate data without an intercept.")
    if strata is not None:
        if strata.shape != (n,) or set(strata) != {0, 1}:
            raise ValueError("Expected binary strata with both 0 and 1 represented.")
        z = np.column_stack((z, strata))
    if not z.shape[1]:
        return None
    if n <= z.shape[1] + 2:
        raise ConditionalTestUnavailable(
            "No residual degrees of freedom after adjustment."
        )
    z = z - z[0]
    z -= z.mean(axis=0)
    scale = np.linalg.norm(z, axis=0)
    if np.any(scale == 0) or np.linalg.matrix_rank(z / scale) != z.shape[1]:
        raise ConditionalTestUnavailable("Rank-deficient adjustment design.")
    return np.linalg.qr(z / scale, mode="reduced")[0]


def _residuals(values, basis):
    # Project out an ordinary basis first to avoid cancellation in GLS
    # lengths for predictors that nearly reproduce the covariates.
    residual = values - (values @ basis) @ basis.T
    tolerance = np.finfo(float).eps * values.shape[1] * np.linalg.norm(values, axis=1)
    valid = np.linalg.norm(residual, axis=1) > tolerance
    residual[~valid] = 0.0
    return residual, valid


def _adjusted_projection(projection, basis):
    z = projection @ basis
    adjusted = projection - z @ np.linalg.solve(basis.T @ z, z.T)
    return 0.5 * (adjusted + adjusted.T)


def _unit_length(values, projection):
    length = np.sqrt(np.sum(values * (values @ projection), axis=1))
    if not np.isfinite(length).all() or np.any(length <= 0):
        raise ArithmeticError("Invalid phylogenetic contrast length.")
    return values / length[:, None]


class _Branch:
    """Probability of each summary given the parent's state, for every model."""

    def __init__(self, transition, stride, duration, tip=None, children=None, weight=1):
        self.duration = duration
        self.tip = tip
        self.children = children
        self.stride = stride
        if tip is not None:
            self.size = weight
            self.codes = np.array([0, weight * stride + 1])
            self.mass = transition
            self.lookup = np.full(weight * stride + 2, -1, dtype=int)
            self.lookup[self.codes] = (0, 1)
            return

        left, right = children
        self.size = left.size + right.size
        # The summaries add except when both children are entirely positive.
        # Only then does their parent replace both maximal positive clades.
        # Reduce the child product in bounded blocks. Storing every pair
        # at a balanced root would require quartic space in the tip count.
        length = self.size * stride + 2
        raw = np.zeros((*transition.shape[:2], length))
        ways = np.zeros(length, dtype=np.int64)
        width = max(1, 262144 // len(right.codes))
        for start in range(0, len(left.codes), width):
            part = slice(start, start + width)
            pairs = (left.codes[part, None] + right.codes).ravel()
            if start + width >= len(left.codes):
                pairs[-1] = length - 1
            ways += np.bincount(pairs, minlength=length)
            for i in range(len(transition)):
                for state in range(2):
                    products = left.mass[i, state, part, None] * right.mass[i, state]
                    raw[i, state] += np.bincount(
                        pairs, weights=products.ravel(), minlength=length
                    )
        self.codes = np.flatnonzero(ways)
        self.multiple = ways[self.codes] > 1
        self.lookup = np.full(length, -1, dtype=int)
        self.lookup[self.codes] = np.arange(len(self.codes))
        inside = raw[:, :, self.codes]
        self.mass = transition @ inside
        # Conditional probability that this node is positive.
        self.one = np.divide(
            transition[:, :, 1, None] * inside[:, None, 1],
            self.mass,
            out=np.zeros_like(self.mass),
            where=self.mass > 0,
        )

    def summary(self, response):
        if self.tip is not None:
            return int(response[self.tip]) * (self.size * self.stride + 1)
        a, b = self.children
        code = a.summary(response) + b.summary(response)
        if code // self.stride == self.size:
            return self.size * self.stride + 1
        return code

    def draw(self, rng, model, parent, index, output, record):
        if self.tip is not None:
            if record is not None:
                record(self.duration, parent, index)
            output[:, self.tip] = index
            return
        left, right = self.children
        state = (rng.random(len(index)) < self.one[model, parent, index]).astype(int)
        if record is not None:
            record(self.duration, parent, state)
        # Sample only ambiguous splits. Grouping by summary avoids allocating
        # a draw-by-all-possible-splits matrix at the root.
        a = np.empty_like(index)
        b = np.empty_like(index)
        for code in np.unique(index):
            rows = np.flatnonzero(index == code)
            if code == len(self.codes) - 1:
                a[rows], b[rows] = len(left.codes) - 1, len(right.codes) - 1
                continue
            needed = self.codes[code] - left.codes
            first = np.flatnonzero((needed >= 0) & (needed < len(right.lookup)))
            second = right.lookup[needed[first]]
            valid = second >= 0
            first, second = first[valid], second[valid]
            if not self.multiple[code]:
                a[rows], b[rows] = first[0], second[0]
                continue
            probabilities = left.mass[:, :, first] * right.mass[:, :, second]
            cdf = probabilities.cumsum(axis=2)
            mass = cdf[:, :, -1:]
            if np.any(mass[model[rows], state[rows]] <= 0):
                raise ArithmeticError("Conditional clade split has zero probability.")
            np.divide(cdf, mass, out=cdf, where=mass > 0)
            # Each (model, state) has its own unit interval in the CDF.
            offsets = np.arange(2 * len(cdf)).reshape(-1, 2)
            cdf += offsets[:, :, None]
            target = offsets[model[rows], state[rows]]
            u = np.minimum(
                target + rng.random(len(rows)), np.nextafter(target + 1.0, target)
            )
            pick = np.searchsorted(cdf.ravel(), u, side="right") % len(first)
            a[rows], b[rows] = first[pick], second[pick]
        left.draw(rng, model, state, a, output, record)
        right.draw(rng, model, state, b, output, record)


class ConditionalBinaryNull:
    """Preserve positive tip and maximal all-positive clade counts exactly.

    Under the null, each rate/frequency pair has equal prior probability.
    A single model generates the entire tree. Root states are stationary.
    Rates are per mean root-to-tip distance. No latent gain count is assumed.
    Optional binary conditioning_strata fix positive counts in both groups
    during pruning and enter both GLS projections automatically.
    """

    def __init__(
        self,
        tree,
        names,
        *,
        rates=DEFAULT_RATES,
        frequencies=DEFAULT_FREQUENCIES,
        conditioning_strata=None,
    ):
        _validate_ordinary_tree(tree, "original", allow_unary_root=True)
        self.n = len(names)
        if len(set(names)) != self.n or set(names) != {
            tip.name for tip in tree.leaves()
        }:
            raise ValueError("Names must match all tree tips exactly once.")
        rates = np.asarray(rates, dtype=float)
        frequencies = np.asarray(frequencies, dtype=float)
        for values in (rates, frequencies):
            if (
                values.ndim != 1
                or not values.size
                or not np.isfinite(values).all()
                or (values <= 0).any()
            ):
                raise ValueError("Expected positive finite rates and frequencies.")
        if (frequencies >= 1).any():
            raise ValueError("Stationary frequencies must be below one.")
        rate = np.repeat(rates, len(frequencies))
        freq = np.tile(frequencies, len(rates))
        self.models = np.column_stack((rate, freq))
        # Encode G + (number of group-0 tips + 1) * T above the clade
        # digit. Subtree addition can never carry from G into T. "size"
        # is then the all-positive code above the clade digit.
        self._strata = None
        self._base = self.n + 1
        if conditioning_strata is not None:
            strata = np.array(conditioning_strata, dtype=float, copy=True)
            if strata.shape != (self.n,) or set(strata) != {0, 1}:
                raise ValueError(
                    "Expected binary strata with both 0 and 1 represented."
                )
            self._strata = strata
            self._base = 1 + int(np.count_nonzero(strata == 0))
            slots = self._base * (1 + int(strata.sum())) * (self.n + 1)
            if slots * 2 * len(rate) * 8 > 512 * 1024**2:
                raise ValueError(
                    "Stratified root table exceeds 512 MiB. Use test(strata=...) for rejection sampling."
                )
        positions = {name: i for i, name in enumerate(names)}
        nodes = list(tree.traverse("postorder"))
        if any(len(node.children) > 2 for node in nodes):
            raise ValueError("Conditional simulation requires a bifurcating tree.")
        height = np.mean([tree.get_distance(tree, tip) for tip in tree.leaves()])
        if not np.isfinite(height) or height <= 0:
            raise ValueError("Expected positive finite mean root-to-tip distance.")
        branches: dict[object, _Branch] = {}
        first_name: dict[object, str] = {}
        for node in nodes:
            # Missing-tip masks can retain unary paths, including a root
            # stem. Compose consecutive CTMC lengths without changing the
            # input tree, its Brownian covariance or the height denominator.
            if len(node.children) == 1:
                child = node.children[0]
                branches[node] = branches.pop(child)
                first_name[node] = first_name[child]
                continue
            tip = None
            children = None
            if node.is_leaf:
                tip = positions[node.name]
                first_name[node] = node.name
            else:
                a, b = sorted(node.children, key=first_name.__getitem__)
                first_name[node] = first_name[a]
                children = (branches.pop(a), branches.pop(b))
            parent = node.up
            distance = 0.0 if node.is_root else node.dist
            while parent is not None and len(parent.children) == 1:
                if not parent.is_root:
                    distance += parent.dist
                parent = parent.up
            # A stationary root stays stationary along a shared stem.
            change = 1.0 if parent is None else -np.expm1(-rate * (distance / height))
            gain = freq * change
            loss = (1 - freq) * change
            transition = np.stack((1 - gain, gain, loss, 1 - loss), axis=1).reshape(
                -1, 2, 2
            )
            duration = None if parent is None else distance / height
            weight = (
                self._base
                if tip is not None and self._strata is not None and self._strata[tip]
                else 1
            )
            branches[node] = _Branch(
                transition, self.n + 1, duration, tip, children, weight
            )
        self._root = branches[tree]
        # Only the statistic uses Brownian weights. The simulation law is
        # the conditioned CTMC above. Normalize to make branch units immaterial.
        shared = build_phylogenetic_covariance(tree, names) / height
        self._projections = tuple(
            _projection(shared + t * np.eye(self.n)) for t in (0.1, 1.0)
        )

    def _response_code(self, response):
        y = np.asarray(response, dtype=float)
        if y.shape != (self.n,) or set(y) != {0, 1}:
            raise ValueError("Expected a complete binary response with both states.")
        return self._root.summary(y)

    def summary(self, response):
        """Count positive tips and maximal all-positive subtrees, including singletons."""
        code, clades = divmod(self._response_code(response), self.n + 1)
        t, g = divmod(code, self._base)
        return g + t, clades

    def _condition(self, response):
        root = self._root
        index = root.lookup[self._response_code(response)]
        mass = root.mass[:, 0, index]
        total = mass.sum()
        if not np.isfinite(total) or total <= 0:
            raise ArithmeticError(
                "Conditioning event has zero or non-finite probability."
            )
        return index, mass / total

    def model_weights(self, response):
        """Probabilities in models order, conditional on all specified counts."""
        return self._condition(response)[1]

    def sample(self, response, *, replicates, seed):
        """One row per simulated trait, with columns in the supplied tip order."""
        return np.vstack(list(self._blocks(response, replicates, seed, False)))

    @staticmethod
    def _history_rng(seed):
        if not isinstance(seed, (int, np.integer)) or seed < 0:
            raise ValueError("History sampling requires a nonnegative integer seed.")
        return np.random.default_rng(np.random.SeedSequence(seed, spawn_key=(1,)))

    def sample_histories(self, response, *, replicates, seed):
        """Draw conditional null traits and count CTMC gains on each history.

        The auxiliary stream preserves the simulated tips for the same seed.
        These are null histories, not reconstructions of the observed pattern.
        """
        blocks = list(self._blocks(response, replicates, seed, True))
        return ConditionalHistories(
            np.vstack([z.tips for z in blocks]),
            np.concatenate([z.root for z in blocks]),
            np.concatenate([z.gains for z in blocks]),
        )

    def _blocks(self, response, replicates, seed, histories):
        if not isinstance(replicates, (int, np.integer)) or replicates < 1:
            raise ValueError("Expected a positive integer number of replicates.")
        index, weights = self._condition(response)
        rng = np.random.default_rng(seed)
        history_rng = self._history_rng(seed) if histories else None
        for start in range(0, replicates, 4096):
            yield self._sample(
                index, weights, min(4096, replicates - start), rng, history_rng
            )

    def _sample(self, index, weights, replicates, rng, history_rng):
        model = rng.choice(len(weights), replicates, p=weights)
        simulated = np.empty((replicates, self.n), dtype=np.int8)
        if history_rng is None:
            self._root.draw(rng, model, 0, np.full(replicates, index), simulated, None)
            return simulated
        root = np.empty(replicates, dtype=np.int8)
        gains = np.zeros(replicates, dtype=np.int64)
        rate, freq = self.models[model].T

        def record(duration, start, end):
            if duration is None:
                root[:] = end
            else:
                gains[:] += _bridge_gains(
                    start, end, rate * duration, freq, history_rng
                )

        self._root.draw(rng, model, 0, np.full(replicates, index), simulated, record)
        return ConditionalHistories(simulated, root, gains)

    def _design(self, response, predictors, covariates, strata):
        positive, clades = self.summary(response)
        x = np.asarray(predictors, dtype=float)
        if x.ndim != 2 or x.shape[0] != self.n or not np.isfinite(x).all():
            raise ValueError("Expected a finite tip by predictor matrix.")
        # Center before projecting so a large constant offset cancels.
        variable = x.max(axis=0) != x.min(axis=0)
        centered = x[:, variable].T
        centered = centered - centered.mean(axis=1, keepdims=True)
        y = np.asarray(response, dtype=float)[None, :] - positive / self.n
        strata = None if strata is None else np.asarray(strata, dtype=float)
        if self._strata is not None:
            if strata is not None and not np.array_equal(strata, self._strata):
                raise ValueError("Strata differ from the conditioned tree.")
            strata = self._strata
        basis = _adjustment_basis(self.n, covariates, strata)
        projections = self._projections
        if basis is not None:
            y, valid = _residuals(y, basis)
            if not valid[0]:
                raise ConditionalTestUnavailable(
                    "Response is explained by the adjustment design."
                )
            centered, valid = _residuals(centered, basis)
            centered = centered[valid]
            variable[variable] = valid
            projections = tuple(_adjusted_projection(p, basis) for p in projections)
        weights = [_unit_length(centered, p) @ p for p in projections]
        return positive, clades, variable, y, basis, projections, weights

    def test(
        self,
        response,
        predictors,
        *,
        replicates,
        seed,
        gain_count=None,
        covariates=None,
        strata=None,
    ):
        """Test each predictor with two fixed phylogenetic correlations.

        Require sign concordance. Take the larger two-sided Monte Carlo P
        across both weightings. The statistic is the weaker signed correlation,
        or zero if discordant. All predictors and weights share each draw.
        Optional gain_count conditions further on an independently specified
        count of branch gains. Binary strata preserve the positive count
        within each stratum and enter the GLS adjustment automatically.
        Continuous covariates enter the statistic only. Check
        effective_replicates for the actual Monte Carlo resolution.
        """
        if not isinstance(replicates, (int, np.integer)) or replicates < 2:
            raise ValueError("At least two replicates are required.")
        if gain_count is not None:
            if not isinstance(gain_count, (int, np.integer)) or gain_count < 0:
                raise ValueError("Expected a nonnegative integer gain count.")
        positive, clades, variable, y, basis, projections, weights = self._design(
            response, predictors, covariates, strata
        )
        strata = (
            None
            if self._strata is not None or strata is None
            else np.asarray(strata, dtype=float)
        )
        observed = np.full((2, len(variable)), np.nan)
        for i, p in enumerate(projections):
            observed[i, variable] = (_unit_length(y, p) @ weights[i].T)[0]
        # Ties can be displaced by equivalent floating-point dot products.
        threshold = np.abs(observed[:, variable]) - 64 * self.n * np.finfo(float).eps
        exceed = np.zeros(threshold.shape, dtype=np.int64)
        accepted = 0
        target = None if strata is None else np.asarray(response, dtype=float) @ strata
        for block in self._blocks(response, replicates, seed, gain_count is not None):
            if gain_count is None:
                draws = block
            else:
                draws = block.tips[block.gains == gain_count]
            if strata is not None:
                draws = draws[draws @ strata == target]
            accepted += len(draws)
            if not len(draws):
                continue
            centered_draws = draws - positive / self.n
            if basis is not None:
                # A simulated response entirely explained by adjustments
                # has zero residual association. Keep its ties in the test.
                centered_draws, valid = _residuals(centered_draws, basis)
                exceed += (~valid).sum() * (threshold <= 0)
                centered_draws = centered_draws[valid]
            for i, p in enumerate(projections):
                unit = _unit_length(centered_draws, p)
                for begin in range(0, weights[i].shape[0], 512):
                    part = slice(begin, begin + 512)
                    null = unit @ weights[i][part].T
                    exceed[i, part] += (np.abs(null) >= threshold[i, part]).sum(axis=0)
        if accepted < 2:
            raise ConditionalTestUnavailable(
                f"Only {accepted} histories matched the requested conditioning counts."
            )
        individual = np.full_like(observed, np.nan)
        individual[:, variable] = (exceed + 1.0) / (accepted + 1)
        return _conditional_result(positive, clades, observed, individual, accepted)

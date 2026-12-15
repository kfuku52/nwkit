"""Conditional randomization of a binary tip trait under a two-state CTMC."""

import numpy as np

from nwkit.ordinary_regression import _validate_ordinary_tree

# Equal prior mass on normalized rates and stationary frequencies. The
# conditioning event reweights these combinations before any predictor is seen.
DEFAULT_RATES = (0.25, 1.0, 4.0, 16.0)
DEFAULT_FREQUENCIES = (0.2, 0.5, 0.8)


class _Branch:
    """Probability of each summary given the parent's state, for every model."""

    def __init__(self, transition, stride, tip=None, children=None):
        self.tip = tip
        self.children = children
        self.stride = stride
        if tip is not None:
            self.size = 1
            self.codes = np.array([0, stride + 1])
            self.mass = transition
            self.lookup = np.full(stride + 2, -1, dtype=int)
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
            return int(response[self.tip]) * (self.stride + 1)
        a, b = self.children
        code = a.summary(response) + b.summary(response)
        if code // self.stride == self.size:
            return self.size * self.stride + 1
        return code

    def draw(self, rng, model, parent, index, output):
        if self.tip is not None:
            output[:, self.tip] = index
            return
        left, right = self.children
        state = (rng.random(len(index)) < self.one[model, parent, index]).astype(int)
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
        left.draw(rng, model, state, a, output)
        right.draw(rng, model, state, b, output)


class ConditionalBinaryNull:
    """Preserve positive tip and maximal all-positive clade counts exactly.

    Under the null, each rate/frequency pair has equal prior probability.
    A single model generates the entire tree. Root states are stationary.
    Rates are per mean root-to-tip distance. No latent gain count is assumed.
    """

    def __init__(
        self, tree, names, *, rates=DEFAULT_RATES, frequencies=DEFAULT_FREQUENCIES
    ):
        _validate_ordinary_tree(tree, "original")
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
        positions = {name: i for i, name in enumerate(names)}
        nodes = list(tree.traverse("postorder"))
        if any(len(node.children) != 2 for node in nodes if not node.is_leaf):
            raise ValueError("Conditional simulation requires a bifurcating tree.")
        height = np.mean([tree.get_distance(tree, tip) for tip in tree.leaves()])
        if not np.isfinite(height) or height <= 0:
            raise ValueError("Expected positive finite mean root-to-tip distance.")
        branches: dict[object, _Branch] = {}
        first_name = {}
        for node in nodes:
            tip = None
            children = None
            if node.is_leaf:
                tip = positions[node.name]
                first_name[node] = node.name
            else:
                a, b = sorted(node.children, key=first_name.__getitem__)
                first_name[node] = first_name[a]
                children = (branches.pop(a), branches.pop(b))
            # Root rows are identical, so parent state zero is a dummy.
            change = 1.0 if node.is_root else -np.expm1(-rate * (node.dist / height))
            gain = freq * change
            loss = (1 - freq) * change
            transition = np.stack((1 - gain, gain, loss, 1 - loss), axis=1).reshape(
                -1, 2, 2
            )
            branches[node] = _Branch(transition, self.n + 1, tip, children)
        self._root = branches[tree]

    def summary(self, response):
        """Count positive tips and maximal all-positive subtrees, including singletons."""
        y = np.asarray(response, dtype=float)
        if y.shape != (self.n,) or set(y) != {0, 1}:
            raise ValueError("Expected a complete binary response with both states.")
        return divmod(self._root.summary(y), self.n + 1)

    def _condition(self, response):
        n, k = self.summary(response)
        root = self._root
        index = np.searchsorted(root.codes, n * (self.n + 1) + k)
        mass = root.mass[:, 0, index]
        total = mass.sum()
        if not np.isfinite(total) or total <= 0:
            raise ArithmeticError(
                "Conditioning event has zero or non-finite probability."
            )
        return index, mass / total

    def model_weights(self, response):
        """Probabilities in models order, conditional only on the two counts."""
        return self._condition(response)[1]

    def sample(self, response, *, replicates, seed):
        """One row per simulated trait, with columns in the supplied tip order."""
        if not isinstance(replicates, (int, np.integer)) or replicates < 1:
            raise ValueError("Expected a positive integer number of replicates.")
        index, weights = self._condition(response)
        rng = np.random.default_rng(seed)
        model = rng.choice(len(weights), replicates, p=weights)
        simulated = np.empty((replicates, self.n), dtype=np.int8)
        self._root.draw(rng, model, 0, np.full(replicates, index), simulated)
        return simulated

"""Shared binary-trait randomizations and tests for fixed copy-number modules."""

import numpy as np
from scipy.special import softmax

from nwkit.conditional_binary import DEFAULT_FREQUENCIES, DEFAULT_RATES
from nwkit.copy_modules import _posterior, _topology


def _models(nodes, height):
    rate = np.repeat(DEFAULT_RATES, len(DEFAULT_FREQUENCIES))
    freq = np.tile(DEFAULT_FREQUENCIES, len(DEFAULT_RATES))
    prior = np.column_stack((1 - freq, freq))
    transitions = {}
    for node in nodes[1:]:
        change = -np.expm1(-rate * (node.dist / height))
        gain, loss = change * freq, change * (1 - freq)
        transitions[node] = np.column_stack((1 - gain, gain, loss, 1 - loss)).reshape(
            -1, 2, 2
        )
    return prior, transitions


def trait_changes(tree, names, responses):
    """Parent-child gain and loss probabilities, mixed by full tip likelihood."""
    y = np.asarray(responses)
    if y.ndim != 2 or y.shape[1] != len(names) or not np.isin(y, [0, 1]).all():
        raise ValueError("Expected binary responses with one column per tip.")
    nodes, children, edges, height = _topology(tree, names)
    prior, transitions = _models(nodes, height)
    positions = {name: i for i, name in enumerate(names)}
    out = np.empty((2, len(y), len(edges)))
    models = [{v: p[i] for v, p in transitions.items()} for i in range(len(prior))]
    width = max(1, 2**19 // len(nodes))
    for begin in range(0, len(y), width):
        sl = slice(begin, begin + width)
        states = y[sl].astype(int)
        terms = [
            _posterior(states, nodes, children, positions, p, 2, prior=root)
            for p, root in zip(models, prior, strict=True)
        ]
        weights = softmax(np.stack([v[0] for v in terms]), axis=0)
        out[:, sl] = sum(
            w[None, :, None] * pair[1] for w, pair in zip(weights, terms, strict=True)
        )
    return edges, out[0], out[1]


def clade_histograms(tree, names, responses):
    """Maximal all-positive subtree counts in bins 1, 2, 3-4, 5-8, ..."""
    y = np.asarray(responses)
    if y.ndim != 2 or y.shape[1] != len(names) or not np.isin(y, [0, 1]).all():
        raise ValueError("Expected binary responses with one column per tip.")
    nodes, children, _, _ = _topology(tree, names)
    positions = {k: i for i, k in enumerate(names)}
    result = np.zeros((len(y), 1 + (len(names) - 1).bit_length()), dtype=int)
    size = {}
    full = {}
    for v in reversed(nodes):
        if v.is_leaf:
            size[v] = 1
            full[v] = y[:, positions[v.name]].astype(bool)
        else:
            size[v] = sum(size[w] for w in children[v])
            full[v] = np.logical_and.reduce([full[w] for w in children[v]])
            for w in children[v]:
                result[:, (size[w] - 1).bit_length()] += full.pop(w) & ~full[v]
    result[:, (size[tree] - 1).bit_length()] += full[tree]
    return result


def _combine(a, b, target, root):
    # Columns 0-1 count positives by stratum. Other columns count maximal
    # clades. Retain a full subtree even if its own bin exceeds the target:
    # its parent may absorb it into a larger positive clade.
    left, right = a.codes, b.codes
    width = max(1, 65536 // len(right))
    pieces = []
    size = a.size + b.size
    for start in range(0, len(left), width):
        codes = (left[start : start + width, None] + right).reshape(-1, len(target))
        full = codes[:, 0] + codes[:, 1] == size
        codes[full, 2:] = 0
        codes[full, 2 + (size - 1).bit_length()] = 1
        if root:
            valid = (codes == target).all(axis=1)
        else:
            valid = (codes[:, :2] <= target[:2]).all(axis=1) & (
                full | (codes[:, 2:] <= target[2:]).all(axis=1)
            )
        rows = np.flatnonzero(valid)
        pieces.append((codes[rows], start + rows // len(right), rows % len(right)))
    codes, li, ri = (np.concatenate(items) for items in zip(*pieces, strict=True))
    unique, index = np.unique(codes, axis=0, return_inverse=True)
    index = index.ravel()
    order = np.argsort(index, kind="stable")
    offsets = np.r_[0, np.bincount(index).cumsum()]
    return unique, li[order], ri[order], offsets


class _Shape:
    """Sparse conditional likelihoods indexed by stratum counts and histogram."""

    def __init__(self, node, children, transition, target, positions, strata):
        self.children = children
        self.size = sum(c.size for c in children) if children else 1
        if not children:
            self.tip = positions[node.name]
            self.codes = np.zeros((2, len(target)), dtype=int)
            self.codes[1, strata[self.tip]] = 1
            self.codes[1, 2] = 1
            self.mass = transition
            return
        if len(children) == 1:
            self.codes = children[0].codes
            inside = children[0].mass
        else:
            a, b = children
            self.codes, self.li, self.ri, self.offsets = _combine(
                a, b, target, node.is_root
            )
            inside = np.empty((*transition.shape[:2], len(self.codes)))
            for m in range(len(transition)):
                for state in (0, 1):
                    product = a.mass[m, state, self.li] * b.mass[m, state, self.ri]
                    inside[m, state] = np.add.reduceat(product, self.offsets[:-1])
        self.mass = transition @ inside
        self.one = np.divide(
            transition[:, :, 1, None] * inside[:, None, 1],
            self.mass,
            out=np.zeros_like(self.mass),
            where=self.mass > 0,
        )

    def draw(self, rng, model, parent, index, out):
        if not self.children:
            out[:, self.tip] = index
            return
        state = (rng.random(len(index)) < self.one[model, parent, index]).astype(int)
        if len(self.children) == 1:
            self.children[0].draw(rng, model, state, index, out)
            return
        left, right = self.children
        split = np.empty_like(index)
        for k in np.unique(index):
            rows = np.flatnonzero(index == k)
            lo, hi = self.offsets[k : k + 2]
            if hi - lo == 1:
                split[rows] = lo
                continue
            # Sample child pairs given the chosen parent summary and CTMC.
            tag = 2 * model[rows] + state[rows]
            for key in np.unique(tag):
                m, s = divmod(key, 2)
                cdf = np.cumsum(
                    left.mass[m, s, self.li[lo:hi]] * right.mass[m, s, self.ri[lo:hi]]
                )
                if cdf[-1] <= 0:
                    raise ArithmeticError("Impossible conditional split.")
                group = rows[tag == key]
                split[group] = lo + np.searchsorted(
                    cdf / cdf[-1], rng.random(len(group)), side="right"
                )
        left.draw(rng, model, state, self.li[split], out)
        right.draw(rng, model, state, self.ri[split], out)


def sample_clade_sizes(tree, names, response, *, replicates, seed, strata=None):
    """Direct CTMC draws given the observed size histogram and positive margins."""
    y = np.asarray(response)
    if y.shape != (len(names),) or set(y) != {0, 1}:
        raise ValueError("Expected one binary trait with both states.")
    if not isinstance(replicates, (int, np.integer)) or replicates < 1:
        raise ValueError("Expected positive replicate count.")
    if strata is None:
        strata = np.zeros(len(names), dtype=int)
    strata = np.asarray(strata)
    if strata.shape != y.shape or not np.isin(strata, [0, 1]).all():
        raise ValueError("Expected one binary stratum per tip.")
    strata = strata.astype(int)
    target = np.r_[
        np.bincount(strata[y == 1], minlength=2),
        clade_histograms(tree, names, y[None])[0],
    ]
    nodes, children, _, height = _topology(tree, names)
    prior, transitions = _models(nodes, height)
    positions = {k: i for i, k in enumerate(names)}
    transitions[tree] = np.repeat(prior[:, None, :], 2, axis=1)
    branches: dict[object, _Shape] = {}
    for v in reversed(nodes):
        branches[v] = _Shape(
            v,
            [branches[w] for w in children.get(v, ())],
            transitions[v],
            target,
            positions,
            strata,
        )
    root = branches[tree]
    idx = np.flatnonzero((root.codes == target).all(axis=1)).item()
    weights = root.mass[:, 0, idx]
    if not np.isfinite(weights.sum()) or weights.sum() <= 0:
        raise ArithmeticError("No probability mass for this shape.")
    rng = np.random.default_rng(seed)
    model = rng.choice(len(prior), size=replicates, p=weights / weights.sum())
    out = np.empty((replicates, len(names)), dtype=np.int8)
    root.draw(rng, model, np.zeros_like(model), np.full_like(model, idx), out)
    return out


def _branch_design(tree, names, y, covariates, common):
    nodes, children, edges, height = _topology(tree, names)
    length = np.array([v.dist / height for v in nodes[1:]])
    terminal = np.array([v.is_leaf for v in nodes[1:]])
    columns = [np.ones(len(length)), terminal, np.log(length)]
    indices = {name: i for i, name in enumerate(names)}
    descendant = {tree: np.arange(len(names))}
    for v, e in zip(nodes[1:], edges, strict=True):
        descendant[v] = np.array([indices[t] for t in e])
    positive = {v: np.all(y[d]) for v, d in descendant.items()}
    origins = np.array([positive[v] and not positive[v.up] for v in nodes[1:]])
    if covariates is not None:
        means = {v: covariates[d].mean(axis=0) for v, d in descendant.items()}
        columns.extend(np.array([means[v] for v in nodes[1:]]).T)
        columns.extend(np.array([means[v] - means[v.up] for v in nodes[1:]]).T)
    if common is not None:
        columns.extend(common)
    x = np.column_stack(columns)
    norm = np.linalg.norm(x, axis=0)
    x = x[:, norm > 0] / norm[norm > 0]
    # Center the length-weighted midpoint states to remove the root offset.
    path = np.zeros((len(edges), len(edges)))
    index = {v: i for i, v in enumerate(nodes[1:])}
    for v, i in index.items():
        if v.up is not tree:
            path[i] = path[index[v.up]]
        path[i, i] = 1
    np.fill_diagonal(path, 0.5)
    path -= np.average(path, axis=0, weights=length)
    return x, path * np.sqrt(length[:, None]), origins


def _tip_statistic(model, draws, tip_scores, covariates):
    from nwkit.conditional_binary import _residuals, _unit_length

    pos, _, variable, _, basis, projections, weights = model._design(
        draws[0], tip_scores, covariates, None
    )
    y = draws - pos / model.n
    valid = np.ones(len(y), dtype=bool)
    if basis is not None:
        y, valid = _residuals(y, basis)
    units = [_unit_length(y[valid], p) for p in projections]

    def score(sl):
        result = np.zeros((len(draws), len(variable[sl])))
        selected = np.flatnonzero(variable[sl])
        lo = variable[: sl.start].sum()
        section = slice(lo, lo + len(selected))
        a, b = [u @ w[section].T for u, w in zip(units, weights, strict=True)]
        result[np.ix_(valid, selected)] = np.where(
            a * b > 0, np.sign(a) * np.minimum(abs(a), abs(b)), 0
        )
        return result

    return score


def _standardize(values):
    # Row zero participates identically in centering, scaling and ranking.
    centered = values - values.mean(axis=0)
    scale = centered.std(axis=0)
    informative = scale > 1e-12 * np.max(abs(values), axis=0)
    return np.divide(centered, scale, out=np.zeros_like(values), where=informative)


def _evaluate(
    tree,
    names,
    draws,
    gain,
    loss,
    profiles,
    *,
    model,
    tip_scores,
    covariates,
    strata,
    common,
):
    adjust = covariates
    if strata is not None:
        adjust = (
            strata[:, None] if adjust is None else np.column_stack((adjust, strata))
        )
    x, path, origins = _branch_design(tree, names, draws[0], adjust, common)
    residual = profiles.T - x @ np.linalg.lstsq(x, profiles.T, rcond=None)[0]
    change = gain - loss
    observed = change[0, :, None] * residual
    raw = change[0] @ profiles.T
    strongest = np.argmax(abs(observed), axis=0)
    top = observed[strongest, np.arange(len(profiles))]
    deleted = observed.sum(axis=0) - observed[origins]
    parts = dict(
        unadjusted=raw,
        gain=gain[0] @ residual,
        loss=-loss[0] @ residual,
        strongest_edge=strongest + 1,
        without_strongest=observed.sum(axis=0) - top,
        origin_min=deleted.min(axis=0),
        origin_max=deleted.max(axis=0),
    )
    tip = _tip_statistic(model, draws, tip_scores, covariates)
    extended = path.T @ (path @ residual)
    maximum = np.zeros(len(draws))
    results = {}
    for key, weights in (
        ("simultaneous", residual),
        ("sustained", extended),
        ("tip", None),
    ):
        scores = np.empty((3, len(profiles)))
        for begin in range(0, len(profiles), 128):
            sl = slice(begin, begin + 128)
            values = tip(sl) if weights is None else change @ weights[:, sl]
            z = _standardize(values)
            scores[0, sl] = values[0]
            scores[1, sl] = z[0]
            scores[2, sl] = (abs(z) >= abs(z[0]) - 1e-10).mean(axis=0)
            np.maximum(maximum, np.max(abs(z), axis=1), out=maximum)
        results[key] = dict(statistic=scores[0], z=scores[1], p=scores[2])
    sorted_max = np.sort(maximum)
    for row in results.values():
        row["maxT"] = (
            len(maximum) - np.searchsorted(sorted_max, abs(row["z"]) - 1e-10)
        ) / len(maximum)
    return results, parts


def module_branch_tests(
    tree,
    names,
    response,
    profiles,
    tip_scores,
    *,
    replicates,
    seed,
    strata=None,
    covariates=None,
    common=None,
    match_sizes=False,
):
    """Conditional, two-sided tests sharing draws across modules and statistics.

    Supply signed module-by-edge changes in trait_changes order and tip-by-module
    scores. Optional common rows are catalog-wide signed edge profiles. The
    maximum absolute standardized score includes the observed row and all
    tip, simultaneous and sustained comparisons in this call.
    """
    from nwkit.conditional_binary import ConditionalBinaryNull

    _, _, edges, _ = _topology(tree, names)
    profiles = np.asarray(profiles, dtype=float)
    tip_scores = np.asarray(tip_scores, dtype=float)
    if (
        profiles.ndim != 2
        or not len(profiles)
        or profiles.shape[1] != len(edges)
        or not np.isfinite(profiles).all()
    ):
        raise ValueError("Expected finite module-by-edge profiles.")
    if (
        tip_scores.shape != (len(names), len(profiles))
        or not np.isfinite(tip_scores).all()
    ):
        raise ValueError("Expected finite tip-by-module scores.")
    if common is not None:
        common = np.asarray(common, dtype=float)
        if (
            common.ndim != 2
            or common.shape[1] != len(edges)
            or not np.isfinite(common).all()
        ):
            raise ValueError("Expected finite catalog profiles in tree edge order.")
    if strata is not None:
        strata = np.asarray(strata)
    if covariates is not None:
        covariates = np.asarray(covariates, dtype=float)
        if (
            covariates.ndim != 2
            or len(covariates) != len(names)
            or not np.isfinite(covariates).all()
        ):
            raise ValueError("Expected finite tip-by-covariate values.")
    if not isinstance(replicates, (int, np.integer)) or replicates < 2:
        raise ValueError("Expected at least two replicates.")
    model = ConditionalBinaryNull(tree, names, conditioning_strata=strata)
    if match_sizes:
        sims = sample_clade_sizes(
            tree, names, response, replicates=replicates, seed=seed, strata=strata
        )
    else:
        sims = model.sample(response, replicates=replicates, seed=seed)
    draws = np.vstack((response, sims))
    bins = clade_histograms(tree, names, draws)
    _, gain, loss = trait_changes(tree, names, draws)
    results, parts = _evaluate(
        tree,
        names,
        draws,
        gain,
        loss,
        profiles,
        model=model,
        tip_scores=tip_scores,
        covariates=covariates,
        strata=strata,
        common=common,
    )
    diagnostics = dict(
        size_matches=int(np.all(bins[1:] == bins[0], axis=1).sum()),
        unique_draws=len(np.unique(np.packbits(sims.astype(bool), axis=1), axis=0)),
    )
    return results, parts, diagnostics

"""Independent checks for the codon adjoint and threaded reductions."""

import numpy as np
import pytest
from ete4 import Tree
from nwkit._sequence import SubtreeWorkers, codon_scores, double_transitions
from scipy.linalg import expm_frechet

from nwkit.mapdnds_codon import prepare_likelihood
from nwkit.mapdnds_mapping import Integrals, map_branches
from nwkit.mapdnds_pruning import fit_scores
from tests.test_mapdnds_mapping import reference_inputs


def test_reverse_doubling_matches_frechet_with_asymmetric_weights():
    q = np.array([[-2.0, 1.0, 1.0], [3.0, -3.0, 0.0], [0.0, 0.2, -0.2]])
    directions = np.array([np.triu(q, 1), np.diag([1.0, 0.3, 0.5])])
    times = np.array([0.0, 1e-12, 0.06, 1.2, 30.0, 200.0])
    adj = np.random.default_rng(34).uniform(size=(len(times), 3, 3))
    observed = Integrals(q, directions).contract(times, adj)
    for k, d in enumerate(directions):
        ref = [
            np.sum(g.T * expm_frechet(t * q, t * d, compute_expm=False))
            for t, g in zip(times, adj, strict=True)
        ]
        np.testing.assert_allclose(observed[k], ref, rtol=2e-12, atol=1e-25)


def test_parallel_doubling_with_unequal_depths():
    rng = np.random.default_rng(47)
    steps = np.array([0, 1, 2, 10, 4, 0, 1, 0, 6, 3, 19], dtype=np.intp)
    base = rng.random((len(steps), 6, 6))
    base /= base.sum(axis=1, keepdims=True)
    adjoints = rng.random(base.shape)
    team = SubtreeWorkers(3)
    for adj in (None, adjoints):
        expected = double_transitions(base, steps, adj)
        actual = double_transitions(base, steps, adj, team)
        np.testing.assert_array_equal(actual, expected)
        for i, depth in enumerate(steps):
            p = base[i].T
            stack = []
            for _ in range(depth):
                stack.append(p)
                p = p @ p
            if adj is not None:
                p = adj[i].T
                for prior in reversed(stack):
                    p = prior.T @ p + p @ prior.T
            np.testing.assert_allclose(actual[i].T, p, rtol=1e-10)
    with pytest.raises(ValueError, match="doubling count"):
        double_transitions(base, steps - 1)
    with pytest.raises(ValueError, match="adjoints"):
        double_transitions(base, steps, adjoints[:1])


def test_spectral_scores_at_repeated_eigenvalues():
    rng = np.random.default_rng(44)
    n = 61
    left, _ = np.linalg.qr(rng.normal(size=(n, n)))
    left = np.ascontiguousarray(left)
    right = left.T.copy()
    eigen = np.repeat([-1.0, -1.0 + 1e-10, 0.0], [30, 30, 1])
    lengths = np.array([1e-10, 0.05, 5.0])
    adj = rng.normal(size=(3, n, n))
    directions = rng.normal(size=(2, n, n))
    rate = 1.3
    observed = codon_scores(adj, lengths, rate, left, right, eigen, directions)
    q = left @ np.diag(eigen) @ right
    for j, t in enumerate(lengths):
        for k, d in enumerate(directions):
            grad = expm_frechet(
                q * rate * t, (left @ d @ right) * rate * t, compute_expm=False
            )
            np.testing.assert_allclose(
                observed[j, k + 1], np.sum(adj[j].T * grad), rtol=1e-11
            )
    with pytest.raises(ValueError, match="score buffers"):
        codon_scores(adj, lengths, rate, left, right, eigen, directions[:1])


@pytest.mark.parametrize("empirical,k", [(False, 1), (False, 4), (True, 4)])
def test_joint_scores_match_independent_likelihood_trials(tmp_path, empirical, k):
    tree, path = reference_inputs(tmp_path)
    model, _ = prepare_likelihood(
        tree,
        path,
        code=1,
        sites="complete",
        empirical=empirical,
        gamma_categories=k,
        gamma_shape=0.76,
        kappa=1.8,
        omega=0.34,
    )
    lengths = np.array([node.dist for node in model.edges])
    names = ["kappa", "omega"] + (["gamma_shape"] if k > 1 else [])
    value, branches, shared = fit_scores(model, lengths, names)
    reference, expected = model.value_gradient(lengths)
    assert value == pytest.approx(reference, abs=1e-10)
    np.testing.assert_allclose(branches, expected, rtol=1e-10, atol=1e-10)
    for j, name in enumerate(names):
        start = getattr(model, name)

        def trial(h, name=name, start=start):
            setattr(model, name, start * np.exp(h))
            model.update_parameters()
            return model.negative_log_likelihood(lengths)

        h = 1e-4
        diff = (trial(h) - trial(-h)) / (2 * h)
        trial(0)
        assert shared[j] == pytest.approx(diff, abs=1e-7, rel=1e-7)


def test_parallel_block_order_and_reuse(tmp_path, monkeypatch):
    # Multiple distinct site blocks, repeated edge lengths and masked tips.
    rng = np.random.default_rng(55)
    names = "abcdefghijklmnop"
    level = [c for c in names]
    while len(level) > 1:
        level = [
            f"({a}:0.1,{b}:0.15)" for a, b in zip(level[::2], level[1::2], strict=True)
        ]
    tree = Tree(level[0] + ";")
    path = tmp_path / "sites.fa"
    with path.open("w") as out:
        for name in names:
            row = rng.choice(
                ["TTT", "TTC", "TGC", "GCA", "ATG", "CTT", "---", "GYN"], 1081
            )
            out.write(f">{name}\n{''.join(row)}\n")
    model, _ = prepare_likelihood(
        tree, path, code=1, sites="all", empirical=False, sequence_threads=1
    )
    lengths = np.array([e.dist for e in model.edges])
    params = ["omega", "kappa", "gamma_shape"]
    assert len(model.blocks) > 1
    ref = fit_scores(model, lengths, params)
    mapped, mapping_ll = map_branches(model, lengths)
    monkeypatch.setattr("nwkit.radte_pruning._available_cpus", lambda: 8)
    monkeypatch.setattr(
        "nwkit.radte_pruning.multiprocessing.parent_process", lambda: None
    )
    model.sequence_threads = "auto"
    assert model.workers.categories == 4 and model.workers.lanes == 2
    for cached in (True, False):
        if not cached:
            monkeypatch.setattr("nwkit.mapdnds_pruning._TRANSITION_CACHE_BYTES", 0)
            monkeypatch.setattr("nwkit.mapdnds_mapping._TRANSITION_CACHE_BYTES", 0)
        now = fit_scores(model, lengths, params)
        for x, y in zip(now, ref, strict=True):
            np.testing.assert_allclose(x, y, atol=1e-10, rtol=1e-12)
        actual, ll = map_branches(model, lengths)
        assert ll == mapping_ll
        for key in (
            "count_n",
            "count_s",
            "neutral_n",
            "neutral_s",
            "dn",
            "ds",
            "omega",
        ):
            np.testing.assert_allclose(actual[key], mapped[key], rtol=1e-12)

"""Cross-check bounded tree traversals against the original codon kernels."""

import numpy as np
import pytest
from ete4 import Tree
from nwkit._sequence import PruningScratch, codon_sweep

from nwkit import mapdnds_pruning as pruning
from nwkit.mapdnds_codon import prepare_likelihood
from nwkit.mapdnds_mapping import map_branches
from nwkit.radte_sequence_fit import fit_sequence_model
from tests.test_mapdnds_mapping import reference_inputs


def _model(tmp_path, tips, sites, code, rates, ladder=False):
    rng = np.random.default_rng(376)
    names = [f"s{i}" for i in range(tips)]
    level = names.copy()
    while len(level) > 1:
        if ladder:
            level[:2] = [f"({level[0]}:0.1,{level[1]}:0.2)"]
        else:
            level = [
                f"({a}:0.2,{b}:0.1)"
                for a, b in zip(level[::2], level[1::2], strict=True)
            ]
    tree = Tree(level[0] + ";")
    path = tmp_path / "sites.fa"
    with path.open("w") as out:
        for name in names:
            row = rng.choice(["TTT", "TTC", "GCA", "ATG", "CTT", "---", "GYN"], sites)
            out.write(f">{name}\n{''.join(row)}\n")
    return prepare_likelihood(
        tree,
        path,
        code=code,
        sites="all",
        empirical=False,
        sequence_threads=1,
        kappa=1.3,
        omega=0.6,
        gamma_shape=0.7,
        gamma_categories=rates,
    )[0]


@pytest.mark.parametrize(
    "code,rates,ladder", [(1, 4, False), (2, 1, True), (4, 4, True), (6, 1, False)]
)
def test_tiles_match_whole_tree_and_reuse_checkpoints(
    tmp_path, monkeypatch, code, rates, ladder
):
    model = _model(tmp_path, 16, 523, code, rates, ladder)
    lengths = np.array([e.dist for e in model.edges])
    lengths[1:4] = [1e-5, 0.02, 15]
    names = ["kappa", "omega"] + (["gamma_shape"] if rates > 1 else [])
    reference = pruning.fit_scores(model, lengths, names)
    expected, ll = map_branches(model, lengths)
    monkeypatch.setattr(pruning, "_TILE_EDGES", 1)
    monkeypatch.setattr(pruning, "_TILE_ROWS", 660)
    monkeypatch.setattr("nwkit.radte_pruning._available_cpus", lambda: 8)
    for threads in (1, 8):
        model.sequence_threads = threads
        blocks, workers = pruning.tile_plan(model)
        assert len(blocks) == 2 and blocks[0][1].checkpoint_size > 0
        assert workers.categories * workers.lanes == threads
        actual = pruning.fit_scores(model, lengths, names)
        for x, y in zip(actual, reference, strict=True):
            np.testing.assert_allclose(x, y, rtol=1e-10, atol=1e-8)
        mapped, observed = map_branches(model, lengths)
        assert observed == pytest.approx(ll, rel=1e-12)
        for key, values in expected.items():
            if key == "status":
                np.testing.assert_array_equal(mapped[key], values)
            else:
                np.testing.assert_allclose(mapped[key], values, rtol=1e-11)
        again = pruning.fit_scores(model, lengths, names)
        for x, y in zip(again, actual, strict=True):
            np.testing.assert_array_equal(x, y)


def test_tile_buffer_checks(tmp_path, monkeypatch):
    tree, path = reference_inputs(tmp_path)
    model, _ = prepare_likelihood(tree, path, code=1, sites="all", empirical=False)
    monkeypatch.setattr(pruning, "_TILE_ROWS", 1)
    blocks, _ = pruning.tile_plan(model)
    block = blocks[0][1]
    inputs = dict(
        block=block,
        pi=model.pi,
        logp=np.empty(len(model.counts)),
        checkpoints=np.empty(block.checkpoint_size),
        scratch=PruningScratch(),
        workers=None,
        factors=np.ones((6, 19)),
        directions=np.zeros((76, 61**2)),
        steps=np.zeros(6, dtype=np.intp),
        powers=np.empty((19, 61**2)),
    )
    for name, value, message in [
        ("checkpoints", np.zeros(1), "workspace"),
        ("steps", np.full(6, 42, dtype=np.intp), "doubling"),
        ("powers", None, "integrals"),
        ("steps", None, "eigenbasis"),
        ("mass", np.ones(len(model.counts)), "result"),
    ]:
        with pytest.raises(ValueError, match=message):
            codon_sweep(**{**inputs, name: value})


def test_large_codon_first_step_and_reported_objective(tmp_path, monkeypatch):
    # Repeated sites increase the score without adding patterns. The
    # first L-BFGS-B step must respect the number of observations.
    tree, path = reference_inputs(tmp_path, repeats=64)
    model, _ = prepare_likelihood(tree, path, code=1, sites="all", empirical=False)
    lengths = np.array([e.dist for e in model.edges])
    start = model.negative_log_likelihood(lengths)
    steps = []
    original = pruning.fit_scores

    def record(model, lengths, names):
        steps.append((model.kappa, model.omega, model.gamma_shape))
        return original(model, lengths, names)

    monkeypatch.setattr(pruning, "_TILE_EDGES", 1)
    monkeypatch.setattr(pruning, "fit_scores", record)
    result = fit_sequence_model(
        model, lengths, fit_kappa=True, fit_omega=True, fit_gamma=True
    )
    kappa, omega, shape = steps[1]
    assert 0.05 < kappa < 100 and 0.001 < omega < 100 and 0.02 < shape < 50
    assert result["objective"] < start
    assert result["objective"] == pytest.approx(
        model.negative_log_likelihood(model.initial_lengths), rel=1e-10
    )
    assert model.initial_lengths[0] / model.initial_lengths[1] == pytest.approx(0.8)


@pytest.mark.slow
def test_ten_thousand_tip_map_without_whole_tree_tables(tmp_path):
    # A small, low-diversity alignment exercises the independent edge cap.
    n = 10000

    def topology(first, stop):
        if stop - first == 1:
            return f"s{first}"
        mid = (first + stop) // 2
        return f"({topology(first, mid)}:0.08,{topology(mid, stop)}:0.12)"

    tree = Tree(topology(0, n) + ";")
    path = tmp_path / "sites.fa"
    with path.open("w") as stream:
        for i in range(n):
            stream.write(f">s{i}\nGCTGCC{'TTC' if i % 3 else 'TTT'}GAA\n")
    model, _ = prepare_likelihood(
        tree,
        path,
        code=1,
        sites="all",
        empirical=False,
        gamma_categories=1,
        sequence_threads=4,
    )
    lengths = np.array([e.dist for e in model.edges])
    nll, gradient, shared = pruning.fit_scores(model, lengths, ["kappa", "omega"])
    values, ll = map_branches(model, lengths)
    assert -ll == pytest.approx(nll, rel=1e-10)
    assert np.isfinite(gradient).all() and np.isfinite(shared).all()
    assert len(values["dn"]) == 2 * n - 2
    assert (values["status"] == "ok").all()
    assert "blocks" not in model.__dict__

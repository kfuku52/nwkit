"""CPU budgets and exact replay of native parallel sequence traversals."""

import pickle
from types import SimpleNamespace

import numpy as np
import pytest
from ete4 import Tree
from nwkit._sequence import PatternBlock, SubtreeWorkers

from nwkit import radte_pruning
from nwkit.radte_sequence import SequenceLikelihood


def _tree_model(model, n, categories, threads):
    # Deliberately unequal subtrees, with six nested connecting nodes.
    gene = Tree("(((((((A,B),C),D),E),F),G),((H,I),(J,K)));")
    c = SimpleNamespace(gene=gene, edges=list(gene.traverse())[1:])
    rng = np.random.default_rng(97)
    states = rng.integers(n, size=(11, 101), dtype=np.uint64)
    matrix = np.left_shift(np.uint64(1), states)
    matrix[2, :11] = (1 << n) - 1
    matrix[6, 6:12] = 3
    return SequenceLikelihood(
        c,
        None,
        model=model,
        matrix=matrix,
        gamma_categories=categories,
        sequence_threads=threads,
        rate_mixture="free" if categories > 1 else "gamma",
        invariant_fraction=0.11 if categories > 1 else None,
    )


@pytest.mark.parametrize("model,n", [("gtr", 4), ("lg", 20), ("gy94", 61)])
@pytest.mark.parametrize("categories", [1, 2])
def test_subtree_workers_preserve_all_scores_and_reuse_pool(
    monkeypatch, model, n, categories
):
    monkeypatch.setattr(radte_pruning, "_available_cpus", lambda: 8)
    serial = _tree_model(model, n, categories, 1)
    parallel = _tree_model(model, n, categories, 8)
    pool = parallel.workers
    assert pool.lanes * pool.categories == 8
    for scale in (1, 0.01, 8, 1):
        x = np.linspace(0.06, 0.33, len(serial.edges)) * scale
        expected = serial._evaluate(x, True)
        actual = parallel._evaluate(x, True)
        for before, after in zip(expected, actual, strict=True):
            np.testing.assert_array_equal(before, after)
        assert parallel.negative_log_likelihood(x) == expected[0]
        assert parallel.workers is pool
    restored = pickle.loads(pickle.dumps(parallel))
    assert "workers" not in restored.__dict__ and "blocks" not in restored.__dict__
    np.testing.assert_array_equal(restored.value_gradient(x)[1], expected[1])
    parallel.sequence_threads = 1
    assert parallel.workers.pool is None and parallel.workers.team() is None
    np.testing.assert_array_equal(parallel.value_gradient(x)[1], expected[1])


def test_auto_budget_respects_available_cores_and_process_workers(monkeypatch):
    monkeypatch.setattr(radte_pruning, "_available_cpus", lambda: 5)
    monkeypatch.setattr(radte_pruning.multiprocessing, "parent_process", lambda: None)
    small = _tree_model("gtr", 4, 1, "auto")
    assert small.workers.lanes == 1
    job = SimpleNamespace(
        sequence_threads="auto", edges=range(256), counts=range(4000), pi=range(20)
    )
    assert radte_pruning._thread_limit(job, 1) == 5
    monkeypatch.setattr(radte_pruning, "_available_cpus", lambda: 64)
    assert radte_pruning._thread_limit(job, 1) == 8
    monkeypatch.setattr(
        radte_pruning.multiprocessing, "parent_process", lambda: object()
    )
    assert radte_pruning._thread_limit(job, 1) == 1
    job.sequence_threads = 6
    assert radte_pruning._thread_limit(job, 1) == 6
    for invalid in (0, -1, True, 1.5, "bad"):
        with pytest.raises(ValueError, match="sequence-threads"):
            small.sequence_threads = invalid


def test_subtree_exception_is_propagated_and_team_remains_usable():
    nodes = np.array(
        [
            [0, -1, 0],
            [1, -1, 1],
            [4, 0, 1],
            [2, -1, 2],
            [3, -1, 3],
            [5, 2, 3],
            [6, 4, 5],
        ],
        dtype=np.intp,
    )
    masks = np.array([[1], [2], [1], [1]], dtype=np.uint64)
    with pytest.raises(ValueError, match="postorder"):
        PatternBlock(nodes[[0, 1, 3, 2, 4, 5, 6]], masks, 4, 2)
    workers = SubtreeWorkers(2)
    block = PatternBlock(nodes, masks, 4, 2)
    slots = np.zeros(6, dtype=np.intp)
    pi = np.full(4, 0.25)
    logp = np.empty(1)
    for _ in range(3):
        # The left subtree runs in the background and is incompatible at t=0.
        with pytest.raises(ValueError, match="underflow"):
            block.evaluate(np.eye(4)[None], slots, pi, logp, workers=workers)
        block.evaluate(np.full((1, 4, 4), 0.25), slots, pi, logp, workers=workers)
        assert logp[0] == pytest.approx(4 * np.log(0.25))


def test_large_codon_tables_share_cores_across_subtrees(monkeypatch):
    monkeypatch.setattr(radte_pruning, "_available_cpus", lambda: 8)
    job = SimpleNamespace(
        sequence_threads="auto",
        edges=range(19998),
        names=range(10000),
        counts=range(128),
        rates=[0, 0.1, 0.5, 1, 2],
        pi=range(61),
    )
    monkeypatch.setattr(radte_pruning.multiprocessing, "parent_process", lambda: None)
    codons = radte_pruning.Workers(job)
    assert codons.categories == 1 and codons.lanes == 8
    job.pi = range(4)
    dna = radte_pruning.Workers(job)
    assert dna.categories == 4 and dna.lanes == 2


def test_discarded_forward_passes_reuse_only_storage(monkeypatch):
    likelihood = _tree_model("gtr", 4, 4, 1)
    x = np.linspace(0.06, 0.33, len(likelihood.edges))
    expected = [likelihood._evaluate(x * scale, True) for scale in (1, 0.01, 8)]
    monkeypatch.setattr(radte_pruning, "_FORWARD_CACHE_BYTES", 0)
    monkeypatch.setattr(radte_pruning, "_WORKSPACE_BYTES", 1)
    likelihood.__dict__.pop("blocks")
    workspace = likelihood.workers.scratch()
    for scale, reference in zip((1, 0.01, 8), expected, strict=True):
        assert likelihood.negative_log_likelihood(x * scale) == pytest.approx(
            reference[0]
        )
        actual = likelihood._evaluate(x * scale, True)
        assert likelihood.workers.scratch() is workspace
        for a, b in zip(actual, reference, strict=True):
            np.testing.assert_allclose(a, b, rtol=1e-12, atol=1e-12)

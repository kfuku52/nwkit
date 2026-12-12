"""Exercise native paths through their public consumers and independent oracles."""

import hashlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pytest
from ete4 import Tree

from nwkit import _kernels, gaussian_tree
from nwkit.clade_index import LcaIndex
from nwkit.disparity import _simulate_chunk, _simulate_one, make_design
from nwkit.evolution import build_evolutionary_process
from nwkit.shift_native_provenance import native_implementation
from nwkit.wgd_count_model import birth_death_transition


def test_broadcast_ancestors_include_internal_repeated_and_strided_nodes():
    index = LcaIndex(Tree("(((A,B),C),(D,E,F));", parser=1))
    lookup = index.indexed_ancestors()
    nodes = np.arange(len(index.nodes))
    left = nodes[::-2, None, None]
    right = nodes[None, :, None]
    actual = lookup(left, right)
    expected = [
        [index.common_ancestor_indices(i, j) for j in nodes] for i in nodes[::-2]
    ]
    np.testing.assert_array_equal(actual, np.asarray(expected)[:, :, None])
    np.testing.assert_array_equal(lookup(nodes, 0), np.zeros_like(nodes))
    assert lookup(2, 2).shape == ()
    assert lookup(nodes[:0], 0).shape == (0,)
    with pytest.raises(IndexError):
        lookup(len(nodes), 0)
    with pytest.raises(IndexError):
        lookup(1.5, 0)


def test_covariance_workers_preserve_exact_repeated_node_order(monkeypatch):
    tree = Tree("((a:1,b:2):3,(c:4,d:5):6);", parser=1)
    process = build_evolutionary_process(tree, model="brownian")
    nodes = list(tree.traverse())
    selected = np.random.default_rng(489).integers(0, len(nodes), 513)
    request = [nodes[i] for i in selected]
    expected = process.covariance(nodes)[np.ix_(selected, selected)]
    monkeypatch.setattr(gaussian_tree.os, "process_cpu_count", lambda: 8, raising=False)
    monkeypatch.setattr(gaussian_tree.multiprocessing, "parent_process", lambda: None)
    for count in (1, 3, 4):
        monkeypatch.setenv("NWKIT_COVARIANCE_THREADS", str(count))
        assert gaussian_tree._covariance_workers(513) == count
        assert process.covariance(request).tobytes() == expected.tobytes()
    with ThreadPoolExecutor(1) as pool:
        assert pool.submit(gaussian_tree._covariance_workers, 513).result() == 1
    assert gaussian_tree._covariance_workers(128) == 1
    monkeypatch.setenv("NWKIT_COVARIANCE_THREADS", "0")
    with pytest.raises(ValueError, match="NWKIT_COVARIANCE_THREADS"):
        process.covariance(request)


@pytest.mark.parametrize("traits", [1, 3])
def test_batched_brownian_replays_single_draws_across_batches(traits):
    tree = Tree("(((a:1,b:1,c:1):1):0,d:2,e:2);", parser=1)
    depths = {tree: 0.0}
    for node in tree.traverse("preorder"):
        if node is not tree:
            depths[node] = depths[node.up] + node.dist / 2
    design = make_design(tree, list("dcbae"), depths)
    factor = np.tril(np.full((traits, traits), 0.75))
    seeds = np.random.SeedSequence(491).spawn(35)
    expected = np.stack([_simulate_one(design, factor, seed) for seed in seeds])
    actual = _simulate_chunk((design, factor, seeds))
    assert actual.tobytes() == expected.tobytes()


def test_wide_transitions_preserve_parallel_category_results():
    rates = [0.0, 0.1, 0.2, 1.0]

    def matrix(rate):
        return birth_death_transition(rate, 0.2, 0.5, 256)

    expected = [matrix(rate) for rate in rates]
    with ThreadPoolExecutor(4) as pool:
        for actual, ref in zip(pool.map(matrix, rates), expected, strict=True):
            assert actual.tobytes() == ref.tobytes()


def test_fit_replay_fingerprints_compiled_extension():
    expected = hashlib.sha256(Path(_kernels.__file__).read_bytes()).hexdigest()
    assert native_implementation()["sources"]["_kernels"] == expected

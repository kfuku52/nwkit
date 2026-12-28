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
from nwkit.sparse_laplace import _propagate_sparse_tree_draw
from nwkit.tree_features import patristic_distances
from nwkit.wgd_count_model import birth_death_transition


def test_equal_daughter_estimates_bypass_tiny_weight():
    def unexpected_weight(*args):
        pytest.fail("Equal daughter estimates should not need weighting")

    children = np.array([[0, 1]], dtype=np.intp)
    parameters = _kernels.contrast_parameters(children, np.array([1e-310, 1.0, 0.0]))
    rows = _kernels.independent_contrasts(
        np.array([3.0, 3.0]), children, parameters, unexpected_weight
    )
    np.testing.assert_array_equal(rows, [[0.0, 1.0, 0.0, 3.0]])


def test_patristic_traversal_keeps_each_direction_and_row_order():
    tree = Tree("((A:1e16):1,B:1,C:0);", parser=1)
    distances = patristic_distances(tree)
    assert list(distances) == ["A", "B", "C"]
    assert list(distances["A"]) == ["A", "C", "B"]
    assert list(distances["B"]) == ["B", "C", "A"]
    # Rounding each addition from the source tip gives different final bits.
    assert distances["A"]["B"] == 1e16
    assert distances["B"]["A"] == 1e16 + 2
    assert patristic_distances(Tree("A;", parser=1)) == {"A": {"A": 0.0}}


def test_sparse_draw_preserves_strided_innovations_and_multiple_roots():
    parents = np.repeat([-1, 0, 1, -1, 3, 1], 2)[::2]
    slopes = np.linspace(-1, 1, 12)[::-2]
    values = np.random.default_rng(66).normal(size=(6, 2))
    before = values.copy()
    expected = []
    for parent, slope, noise in zip(parents, slopes, values[:, 1], strict=True):
        expected.append(slope * (0.0 if parent < 0 else expected[parent]) + noise)
    actual = _propagate_sparse_tree_draw(parents, slopes, values[:, 1])
    np.testing.assert_array_equal(actual, expected)
    np.testing.assert_array_equal(values, before)


@pytest.mark.parametrize("states", [2, 4, 16])
def test_batched_mk_parent_keeps_impossible_rows_and_child_order(states):
    rng = np.random.default_rng(83)
    expected = np.zeros((5, states))
    terms = []
    for _ in range(4):
        matrix = -rng.random((states, states)).T
        inside = -rng.random((5, states))[:, ::-1]
        inside[0] = -np.inf
        inside[1, 1:] = -np.inf
        matrix[0, 0] = -np.inf
        terms.append((matrix, inside))
        expected += np.logaddexp.reduce(matrix + inside[:, None, :], axis=-1)
    scales = expected.max(axis=1)
    expected[1:] -= scales[1:, None]
    actual, actual_scales = _kernels.mk_parent(iter(terms), 5, states)
    np.testing.assert_array_equal(actual, expected)
    np.testing.assert_array_equal(actual_scales, scales)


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
    for invalid in (-1, len(nodes)):
        with pytest.raises(IndexError):
            lookup(invalid, 0)
        with pytest.raises(IndexError):
            lookup(invalid, invalid)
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


@pytest.mark.parametrize("exact", [False, True])
def test_mad_pair_sums_match_explicit_ancestors_and_binary_ratios(exact):
    from nwkit.root import _mad_tree_index

    tree = Tree("((Z:0.25,B:0.1):0.7,A:0.4,((W:1,X:0.2):0.9,C:0.3):0.5);", parser=1)
    if exact:
        tree["Z"].dist = 5e-324
        tree["B"].dist = 1e-323
    nodes = list(tree.traverse("preorder"))
    index = {id(node): i for i, node in enumerate(nodes)}
    tree_index = _mad_tree_index(nodes, index, not exact)
    tips = sorted(tree.leaves(), key=lambda node: node.name)
    indices = np.array([index[id(tip)] for tip in tips], dtype=np.intp)
    levels = bytes(max(0, i.bit_length() - 1) for i in range(len(nodes)))
    args = indices, tree_index["parent_minima"], levels
    depths = tree_index["root_distances"]
    unit = tree_index["depth_denominator"]
    scale = 1e-161 if exact else 0.37
    if exact:
        shift = 1200
        actual = _kernels.mad_exact_pair_sums(*args, depths, scale, unit, shift)
    else:
        shift = None
        actual = _kernels.mad_pair_sums(*args, np.asarray(depths), scale)
    assert actual == _explicit_mad_sums(tree, tips, index, depths, scale, unit, shift)


@pytest.mark.parametrize("bits", [63, 64, 94, 95, 96])
@pytest.mark.parametrize("wide_ratio", [False, True])
def test_mad_word_carries_rounding_and_precision_limits(bits, wide_ratio):
    from nwkit.clade_index import preorder_lca_table

    # Straddle binary64 midpoints, including distances wider than 64 bits.
    unit = 1 << bits
    half_ulp = 1 << (bits - 53)
    tree = Tree()
    clade = tree.add_child()
    tips = [clade.add_child() for _ in range(16)]
    tips.extend(tree.add_child() for _ in range(16))
    index = {id(node): i for i, node in enumerate(tree.traverse("preorder"))}
    depths = [0, 2**32 - 1] + [unit // 2] * 16
    depths += [unit // 2 + half_ulp + delta for delta in (-1, 0, 1, 2)] * 4
    if wide_ratio:
        # Only the last pair exceeds the available weight precision.
        depths[-2:] = [1, 1]
    indices = np.array([index[id(t)] for t in tips], dtype=np.intp)
    minima, levels = preorder_lca_table([0, 0] + [1] * 16 + [0] * 16)
    shift = 126 if wide_ratio else 128
    actual = _kernels.mad_exact_pair_sums(
        indices, minima, levels, depths, 0.875, unit, shift
    )
    parallel = _kernels.mad_exact_pair_sums(
        indices, minima, levels, depths, 0.875, unit, shift, workers=3
    )
    assert (
        parallel
        == actual
        == _explicit_mad_sums(tree, tips, index, depths, 0.875, unit, shift)
    )


def _explicit_mad_sums(tree, tips, index, depths, scale, unit, shift):
    from itertools import combinations

    weights = [0] * len(depths)
    constants = [0] * len(depths)
    objective = 0
    for first, second in combinations(tips, 2):
        a, b = index[id(first)], index[id(second)]
        lca = index[id(tree.common_ancestor([first, second]))]
        distance = depths[a] + depths[b] - 2 * depths[lca]
        ratio = scale / (distance / unit)
        if shift is not None:
            num, den = ratio.as_integer_ratio()
            weight = (num**2 << shift) // den**2
        else:
            weight = ratio * ratio
        ca = weight * (distance - 2 * depths[a])
        cb = weight * (distance - 2 * depths[b])
        weights[a] += weight
        weights[b] += weight
        weights[lca] -= 2 * weight
        constants[a] += ca
        constants[b] += cb
        constants[lca] -= ca + cb
        delta = depths[a] - depths[b]
        objective += weight * delta * delta
    return weights, constants, objective


def test_mad_parallel_pipeline_preserves_order_across_reused_blocks():
    from nwkit.clade_index import preorder_lca_table

    n = 1300
    rng = np.random.default_rng(12)
    minima, levels = preorder_lca_table([0] * (1 + n))
    tips = rng.permutation(np.arange(1, n + 1, dtype=np.intp))
    depths = np.r_[0.0, rng.uniform(0.06, 1, n)]
    args = tips, minima, levels, depths, 0.3
    serial = _kernels.mad_pair_sums(*args)
    assert _kernels.mad_pair_sums(*args, workers=4) == serial
    assert _kernels.mad_pair_sums(*args, workers=2) == serial
    depths[tips[-2:]] = 0
    with pytest.raises(ValueError, match="effective leaves"):
        _kernels.mad_pair_sums(*args, workers=3)


def test_mad_thread_budget(monkeypatch):
    from nwkit import root

    monkeypatch.setenv("NWKIT_MAD_THREADS", "2")
    monkeypatch.setattr(root.os, "process_cpu_count", lambda: 4, raising=False)
    assert root._mad_workers(1024) == 1
    assert root._mad_workers(10000) == 2
    with ThreadPoolExecutor(2) as pool:
        assert pool.submit(root._mad_workers, 10000).result() == 1
    monkeypatch.setenv("NWKIT_MAD_THREADS", "0")
    with pytest.raises(ValueError, match="NWKIT_MAD_THREADS"):
        root._mad_workers(10000)

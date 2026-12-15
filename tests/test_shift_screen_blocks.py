"""Blocked screening retains the same geometry and branch ordering."""

import numpy as np
import pytest

from nwkit import shift_native_screen as screen
from nwkit.shift_native_fit import fit_native_layout
from nwkit.shift_native_model import ShiftLayout, ShiftTree
from nwkit.util import read_tree
from tests.test_shift_native_path import data_fixture


@pytest.mark.parametrize("alpha", [0.0, 0.7, 1000.0, np.inf])
@pytest.mark.parametrize("increments", [False, True])
def test_blocked_whitening_matches_whole_matrix(alpha, increments, monkeypatch):
    data = data_fixture()
    fit = fit_native_layout(
        data, ShiftLayout.build(data.tree), alpha_height=alpha, process_variance=1.0
    )
    monkeypatch.setattr(screen, "_screen_block_width", lambda factor: 100)
    expected_x, expected_y, expected_branches = screen._whitened_matrices(
        data, fit, 1024**2, optimum_increments=increments
    )
    for width in (1, 3):
        monkeypatch.setattr(
            screen, "_screen_block_width", lambda factor, width=width: width
        )
        actual_x, actual_y, branches = screen._whitened_matrices(
            data, fit, 1024**2, optimum_increments=increments
        )
        assert branches == expected_branches
        for actual, expected in zip(
            actual_x + actual_y, expected_x + expected_y, strict=True
        ):
            np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=1e-12)


def test_selected_descendant_columns_keep_requested_order():
    data = data_fixture()
    whole, branches = screen.descendant_design(data.tree)
    selected = branches[::-3]
    actual, order = screen.descendant_design(data.tree, selected)
    assert order == selected
    np.testing.assert_array_equal(
        actual, whole[:, [branches.index(b) for b in selected]]
    )


@pytest.mark.parametrize("alpha", [0.0, 0.75, 1000.0])
def test_rounded_times_keep_nested_branch_durations_across_blocks(alpha, monkeypatch):
    tree = ShiftTree.build(
        read_tree("(((a:1.000000001,b:1):1,c:2):1,d:3);", "auto", True, quiet=True)
    )
    assert not tree.exact_ultrametric
    branches = tuple(reversed(tree.branch_ids[1:]))
    design, _ = screen.descendant_design(tree, branches)
    expected = np.zeros_like(design)
    for column, branch in enumerate(branches):
        node = tree.indices_by_branch[branch]
        for row in np.flatnonzero(design[:, column]):
            child = tree.compiled.leaf_indices[row]
            path = []
            while child != node:
                path.append(child)
                child = tree.compiled.parents[child]
            duration = tree.times[node]
            for child in reversed(path):
                duration += tree.times[child]
            expected[row, column] = screen._normalized_ou_duration(
                alpha, np.array([duration])
            )[0]
    monkeypatch.setattr(screen, "_DURATION_BLOCK_ENTRIES", 8)
    actual = screen._effect_design(tree, design, alpha, iter(branches))
    np.testing.assert_array_equal(actual, expected)


def test_stream_screen_matches_dense_with_missing_observations(monkeypatch):
    data = data_fixture()
    fit = fit_native_layout(
        data,
        ShiftLayout.build(data.tree),
        alpha_height=[0.7, 1.3],
        process_variance=[1, 2],
    )
    matrices, responses, branches = screen._whitened_matrices(data, fit, 1024**2)
    expected = np.linalg.norm(
        np.column_stack([x.T @ y for x, y in zip(matrices, responses, strict=True)]),
        axis=1,
    )
    monkeypatch.setattr(screen, "_SCREEN_BLOCK_COLUMNS", 3)
    actual, ys, correlation, indices = screen._stream_candidates(
        data, fit, branches, 7, 1024**2
    )
    np.testing.assert_allclose(correlation, expected, rtol=1e-12, atol=1e-12)
    for x, selected in zip(matrices, actual, strict=True):
        np.testing.assert_allclose(x[:, indices], selected, rtol=1e-12, atol=1e-12)
    for y, other in zip(responses, ys, strict=True):
        np.testing.assert_allclose(y, other, rtol=1e-12, atol=1e-12)
    with pytest.raises(ValueError, match="search-memory-mb"):
        screen._stream_candidates(data, fit, branches, 7, 1)


def test_large_screen_does_not_allocate_all_columns(monkeypatch):
    from nwkit.shift_native_model import ShiftData

    names = [f"L{i}" for i in range(128)]
    while len(names) > 1:
        names = [f"({a}:1,{b}:1)" for a, b in zip(names[::2], names[1::2], strict=True)]
    tree = read_tree(names[0] + ";", "auto", True, quiet=True)
    data = ShiftData.build(tree, np.random.default_rng(1).normal(size=(128, 1)), ["x"])
    fit = fit_native_layout(
        data, ShiftLayout.build(data.tree), alpha_height=0.7, process_variance=1.0
    )
    expected, _ = screen.group_lasso_screen(data, fit, pool_size=12)

    def forbidden(*args, **kwargs):
        pytest.fail("allocated the full design")

    monkeypatch.setattr(screen, "_whitened_matrices", forbidden)
    pool, _ = screen.group_lasso_screen(
        data, fit, pool_size=12, memory_limit=160 * 1024
    )
    assert pool == expected

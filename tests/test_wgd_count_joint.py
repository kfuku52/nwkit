import json
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import pytest

from nwkit.cli import main
from nwkit.util import read_tree
from nwkit.wgd_count import _count_tree
from nwkit.wgd_count_model import CountLikelihood, MultiplicationEvent
from nwkit.wgd_count_relaxed import (
    BatchedRelaxedObjective,
    RelaxedObjective,
    branch_model,
)


@pytest.mark.parametrize("retentions", [[0.2, 0.35], [0, 1]])
def test_joint_scores_match_independent_stencils(tmp_path, retentions):
    tree = tmp_path / "tree.nwk"
    tree.write_text("(((A:0.4,B:0.3):0.5,C:0.7):0.8,D:0.5);\n")
    design, _, _ = _count_tree(read_tree(str(tree), "auto", True, rooted="auto"))
    model, groups = branch_model(
        CountLikelihood(
            design,
            np.array([[1, 1, 1, 1], [2, 0, 2, 1], [1, 4, 1, 2], [1, np.nan, 2, 1]]),
            detection=np.array([1.0, 0.85, 1.0, 1.0]),
            rate_scales=np.array([0.7, 1.3]),
            copy_number_cap=4,
            copy_number_cap_mode="censored",
            fixed_events=(MultiplicationEvent(design.tip_nodes[3], 0.1),),
        )
    )
    pulses = (
        MultiplicationEvent(1, 0.2, 0.25),
        MultiplicationEvent(design.tip_nodes[1], 0.35, 0.75),
    )
    objective = RelaxedObjective(
        model,
        groups,
        np.array([[-1.5, -1.8]]),
        np.eye(2),
        32,
        False,
        None,
        joint_events=pulses,
    )
    point = np.r_[np.tile([-1.5, -1.8], len(groups)), 0.09, retentions]
    reference, score = objective.score(point)
    numerical_reference, numerical_score = objective.numerical_score(point)
    last = pulses[-1].node
    assert objective.model._fixed_by_node[last].retention == point[-1]
    objective.confirm_coordinates(point, [len(point) - 1])
    assert objective.model._fixed_by_node[last].retention == point[-1]
    np.testing.assert_allclose(reference, numerical_reference, atol=1e-13)
    np.testing.assert_allclose(score, numerical_score, atol=2e-8)
    assert tuple(model._fixed_by_node) == (design.tip_nodes[3],)

    blocked = BatchedRelaxedObjective(
        model,
        groups,
        np.array([[-1.5, -1.8]]),
        np.eye(2),
        32,
        False,
        None,
        joint_events=pulses,
        batch_size=2,
    )
    with ThreadPoolExecutor(2) as executor:
        blocked.executor = executor
        for batched, full in zip(blocked(point), objective(point), strict=True):
            np.testing.assert_allclose(batched, full, rtol=0, atol=2e-12)
        numerical = blocked.confirmation_sum(point, 2e-5)
    blocked.executor = None
    np.testing.assert_allclose(
        blocked.fisher_diagonal(), objective.fisher_diagonal(), atol=1e-12
    )
    np.testing.assert_allclose(
        blocked.fisher_matrix(point, len(point)),
        objective.fisher_matrix(point, len(point)),
        atol=1e-12,
    )
    np.testing.assert_allclose(
        numerical,
        objective.confirmation_sum(point, 2e-5),
        atol=1e-9,
    )
    np.testing.assert_allclose(
        blocked.conditional_and_error(point, 0 in retentions),
        objective.conditional_and_error(point, 0 in retentions),
        atol=1e-12,
    )


@pytest.mark.parametrize(
    "retentions,root,bound",
    [
        ([0.2, 0.35], 0.09, 32),
        ([0, 1], 0.0, 32),
        ([0.2, 0.35], 0.09, 256),
        ([0, 1], 0.0, 256),
    ],
)
def test_edge_confirmation_matches_repeated_full_pruning(
    tmp_path, retentions, root, bound
):
    tree = tmp_path / "tree.nwk"
    tree.write_text("(((A:0.4,B:0.3):0.5,C:0.7):0.8,(D:0.5,E:0.4):0.3);\n")
    design, _, _ = _count_tree(read_tree(str(tree), "auto", True, rooted="auto"))
    counts = np.array(
        [
            [1, 2, 1, 0, 1],
            [0, 0, 3, 1, 2],
            [np.nan, np.nan, 2, 2, 3],
            [1, 2, 1, 2, 1],
        ]
    )
    model, groups = branch_model(
        CountLikelihood(
            design,
            counts,
            detection=np.array([1.0, 0.8, 1.0, 0.9, 1.0]),
            rate_scales=np.array([0.5, 1.5]),
            copy_number_cap=3,
            copy_number_cap_mode="censored",
            ascertainment="root-clades",
        )
    )
    pulses = (
        MultiplicationEvent(1, 0.2, 0.25),
        MultiplicationEvent(design.tip_nodes[1], 0.35, 0.75),
    )
    objective = RelaxedObjective(
        model,
        groups,
        np.array([[-1.5, -1.8]]),
        np.eye(2),
        bound,
        False,
        None,
        joint_events=pulses,
    )
    point = np.r_[np.tile([-1.5, -1.8], len(groups)), root, retentions]
    step = 2e-5
    expected = objective.numerical_score(point, step)[1]
    actual = objective.confirm_score(point, step)
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-9)
    np.testing.assert_allclose(objective.score(point)[1], expected, atol=1e-7)


@pytest.mark.parametrize("bound", [32, 256])
def test_repeated_outside_profiles_match_full_pruning(tmp_path, monkeypatch, bound):
    from nwkit import wgd_count_score

    path = tmp_path / "tree.nwk"
    path.write_text("(((A:0.4,B:0.3):0.5,C:0.7):0.8,(D:0.5,E:0.4):0.3);\n")
    design, _, _ = _count_tree(read_tree(str(path), "auto", True, rooted="auto"))
    # Both the ABC and AB edges have far fewer outside than inside profiles.
    grid = 1 + np.indices((9, 9, 2)).reshape(3, -1).T
    counts = np.column_stack((grid, np.ones((len(grid), 2))))
    counts[::7, 1] = np.nan
    counts[::5, 4] = np.nan
    counts[::11, 2] = np.nan
    counts = np.vstack((counts[::-1], counts[::3]))
    model, groups = branch_model(
        CountLikelihood(
            design,
            counts,
            detection=np.array([1.0, 0.8, 1.0, 0.9, 1.0]),
            copy_number_cap=9,
            copy_number_cap_mode="censored",
            ascertainment="root-clades",
        )
    )
    objective = RelaxedObjective(
        model,
        groups,
        np.array([[-1.5, -1.8]]),
        np.eye(2),
        bound,
        False,
        None,
        joint_events=(MultiplicationEvent(1, 0.2), MultiplicationEvent(2, 0.35)),
    )
    point = np.r_[np.tile([-1.5, -1.8], len(groups)), 0.09, 0.2, 0.35]
    partition = wgd_count_score._outside_partition
    compressed = set()

    def trace(model, node, *args):
        result = partition(model, node, *args)
        if result is not None:
            compressed.add(node)
        return result

    monkeypatch.setattr(wgd_count_score, "_outside_partition", trace)
    reference, numerical = objective.numerical_score(point, 2e-5)
    actual, score = objective.score(point)
    assert compressed == {1, 2}
    np.testing.assert_allclose(actual, reference, rtol=0, atol=1e-12)
    np.testing.assert_allclose(score, numerical, atol=1e-7)
    np.testing.assert_allclose(
        objective.confirm_score(point, 2e-5), numerical, rtol=0, atol=1e-9
    )


@pytest.mark.parametrize("split", [False, True])
def test_joint_doubling_reuses_only_ordinary_lower_bound(tmp_path, monkeypatch, split):
    path = tmp_path / "tree.nwk"
    path.write_text("((A:0.4,B:0.3):0.5,C:0.7);\n")
    design, _, _ = _count_tree(read_tree(str(path), "auto", True, rooted="auto"))
    model, groups = branch_model(
        CountLikelihood(design, np.array([[1, 1, 2], [1, 2, 1]]))
    )
    pulse = MultiplicationEvent(1, 0.0 if split else 0.2, 0.5)
    objective = RelaxedObjective(
        model,
        groups,
        np.array([[-1.5, -1.8]]),
        np.eye(2),
        16,
        False,
        None,
        joint_events=(pulse,),
    )
    point = np.r_[np.tile([-1.5, -1.8], len(groups)), 0.09, pulse.retention]
    rates, mean, event = objective.unpack(point)
    expected = (
        objective.model.log_likelihood(rates, mean, 16, event),
        objective.model.convergence(rates, mean, 16, event, split_zero_events=split),
    )
    evaluate = objective.model.family_log_likelihoods
    calls = []

    def traced(rates, mean, bound, event, **kwargs):
        calls.append((bound, kwargs.get("_split_zero_event", False)))
        return evaluate(rates, mean, bound, event, **kwargs)

    monkeypatch.setattr(objective.model, "family_log_likelihoods", traced)
    assert objective.conditional_and_error(point, split) == expected
    assert calls == [(16, False), (32, False)] + (
        [(16, True), (32, True)] if split else []
    )


def test_joint_scan_retains_two_distinct_pulses(tmp_path, monkeypatch):
    from nwkit import wgd_count_workers

    monkeypatch.setattr(wgd_count_workers, "_SHARE_THRESHOLD", 1)
    tree = tmp_path / "tree.nwk"
    tree.write_text("(((A:0.1,B:0.1):0.1,E:0.2):0.1,((C:0.1,D:0.1):0.1,F:0.2):0.1);\n")
    counts = tmp_path / "counts.tsv"
    design, _, _ = _count_tree(read_tree(str(tree), "auto", True, rooted="auto"))
    stems = tuple(
        i
        for i in range(1, len(design.parents))
        if design.lengths[i] == 0.1
        and design.parents[i] != 0
        and i not in design.tip_nodes
    )
    pulses = tuple(MultiplicationEvent(i, 0.90) for i in stems)
    simulator = CountLikelihood(
        design, np.ones((850, 6)), fixed_events=pulses, ascertainment="root-clades"
    )
    simulated = simulator.simulate(
        np.array([[0.07, 0.06]]), 1.0, np.random.default_rng(44)
    )
    df = pd.DataFrame(simulated.astype(int), columns=design.tip_names)
    df.insert(0, "family_id", [f"f{i}" for i in range(len(df))])
    df.to_csv(counts, sep="\t", index=False)
    checkpoint = tmp_path / "fit.json"
    table = tmp_path / "out.tsv"
    model = tmp_path / "model.json"
    args = [
        "wgd-count",
        "-i",
        str(tree),
        "--counts",
        str(counts),
        "--ascertainment",
        "root-clades",
        "--rate-model",
        "relaxed",
        "--family-gamma-shape",
        "none",
        "--event-fractions",
        ".5",
        "--bootstrap",
        "0",
        "--relaxed-hyper-iterations",
        "100",
        "--max-iterations",
        "400",
        "--fit-checkpoint",
        str(checkpoint),
        "--outfile",
        str(table),
        "--model-out",
        str(model),
    ]
    main(args)
    original = pd.read_csv(table, sep="\t")
    old_checkpoint = checkpoint.read_bytes()
    old = json.loads(old_checkpoint)["data"]
    joint_args = [*args, "--max-joint-events", "2", "--scan-workers", "2"]
    main(joint_args)
    saved = json.loads(checkpoint.read_text())["data"]
    assert {key: value for key, value in saved.items() if key != "joint_fits"} == old
    assert saved["joint_fits"]
    outputs = table.read_bytes(), model.read_bytes()
    main(joint_args)
    assert (table.read_bytes(), model.read_bytes()) == outputs
    rows = pd.read_csv(table, sep="\t")
    pd.testing.assert_frame_equal(rows[original.columns], original)
    joint = json.loads(model.read_text())["joint_selection"]
    assert joint["event_limit_reached"]
    selected = rows.loc[rows.joint_selected]
    assert set(selected.branch_id) == {design.branch_ids[i] for i in stems}
    assert all(selected.joint_removal_delta_marginal_aic > 0)
    assert joint["fit"]["num_parameters"] == 10
    assert all(0.75 < x < 0.99 for x in selected.joint_retention)

    screen_checkpoint = tmp_path / "screen.json"
    screen_checkpoint.write_bytes(old_checkpoint)
    screened = [
        *joint_args,
        "--fit-checkpoint",
        str(screen_checkpoint),
        "--family-batch-size",
        "128",
        "--memory-gb",
        "4",
        "--joint-search",
        "screened",
        "--joint-screen-branches",
        "1",
    ]
    main(screened)
    import sqlite3
    from contextlib import closing

    progress = screen_checkpoint.with_suffix(".json.joint.sqlite3")
    with closing(sqlite3.connect(progress)) as db:
        assert db.execute("SELECT COUNT(*) FROM trials").fetchone()[0] > 0
    fitted = json.loads(model.read_text())["joint_selection"]
    assert fitted["search"] == "screened"
    assert [event["branch_id"] for event in fitted["events"]] == [
        event["branch_id"] for event in joint["events"]
    ]
    np.testing.assert_allclose(
        [event["retention"] for event in fitted["events"]],
        [event["retention"] for event in joint["events"]],
        atol=5e-5,
    )
    outputs = table.read_bytes(), model.read_bytes()
    main(screened)
    assert (table.read_bytes(), model.read_bytes()) == outputs


def test_joint_selection_reconsiders_early_pulse(monkeypatch):
    from nwkit import wgd_count_joint as joint
    from nwkit.wgd_count_fit import CountFit, CountScan, ScanCandidate

    scores = {
        (): 0,
        (1,): -10,
        (2,): -8,
        (3,): -5,
        (1, 2): -15,
        (1, 3): -12,
        (2, 3): -25,
        (1, 2, 3): -20,
    }
    calls = []

    def fit_pulses(events):
        nodes = tuple(sorted(event.node for event in events))
        calls.append(nodes)
        k = 8 + len(nodes)
        return CountFit(
            np.ones((3, 2)),
            1.0,
            -100.0,
            k,
            8,
            0.0,
            True,
            False,
            "converged",
            event=events[0] if len(events) == 1 else None,
            relaxed={
                "marginal_log_likelihood": k - 0.5 * scores[nodes],
                "joint_events": [
                    {"node": event.node, "retention": 0.2, "fraction": 0.5}
                    for event in events
                ],
            },
        )

    background = fit_pulses(())
    candidates = tuple(
        ScanCandidate(
            i, fit_pulses((MultiplicationEvent(i, 0.2),)), None, 2 - scores[(i,)], None
        )
        for i in (1, 2, 3)
    )
    monkeypatch.setattr(joint, "_initialize", lambda *args: None)
    monkeypatch.setattr(joint, "_fit", lambda task: fit_pulses(task[0]))
    result = joint.select_joint(
        None, CountScan(background, candidates, fractions=(0.5,)), 1, 3, {}
    )
    assert [e.node for e in result.events] == [2, 3]
    assert result.removal_costs == {2: 20.0, 3: 17.0}
    assert calls.count((1, 2, 3)) == 1

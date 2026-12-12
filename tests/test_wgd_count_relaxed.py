import json

import numpy as np
import pandas as pd
import pytest

from nwkit.cli import main
from nwkit.util import read_tree
from nwkit.wgd_count import _count_tree
from nwkit.wgd_count_model import CountLikelihood, MultiplicationEvent
from nwkit.wgd_count_relaxed import RelaxedObjective, branch_model


@pytest.mark.parametrize("fraction", [None, 0.5])
def test_single_branch_scores_match_full_pruning(tmp_path, fraction):
    path = tmp_path / "tree.nwk"
    path.write_text("((A:0.4,B:0.3):0.5,C:0.7);\n")
    design, _, _ = _count_tree(read_tree(str(path), "auto", True, rooted="auto"))
    counts = np.array([[1, 1, 0], [2, 0, 2], [1, 3, 1], [1, np.nan, 2]])
    shared = CountLikelihood(design, counts, rate_scales=np.array([0.7, 1.3]))
    model, groups = branch_model(shared)
    event = None if fraction is None else MultiplicationEvent(1, 0, fraction)
    objective = RelaxedObjective(
        model, groups, np.array([[-1.5, -1.8]]), np.eye(2), 8, False, event
    )
    point = np.r_[np.tile([-1.5, -1.8], 4), 0.09]
    if event is not None:
        point = np.append(point, 0.3)
    _, score = objective.score(point)
    for axis in range(len(point)):
        offset = np.eye(len(point))[axis] * 1e-5
        full = (
            objective.likelihood(point + offset) - objective.likelihood(point - offset)
        ) / 2e-5
        np.testing.assert_allclose(score[:, axis], full, atol=1e-8)


@pytest.mark.parametrize("interrupt_background", [False, True])
def test_relaxed_run_can_resume_completed_fit(
    tmp_path, monkeypatch, interrupt_background
):
    from nwkit import wgd_count_relaxed

    fit_relaxed = wgd_count_relaxed.fit_relaxed
    tree = tmp_path / "tree.nwk"
    tree.write_text("((A:0.4,B:0.3):0.5,C:0.7);\n")
    counts = tmp_path / "counts.tsv"
    counts.write_text(
        "family_id\tA\tB\tC\n"
        + "".join(
            f"f{i}\t{a}\t{b}\t{c}\n"
            for i, (a, b, c) in enumerate(
                [[1, 1, 1]] * 20
                + [[2, 2, 1]] * 25
                + [[1, 0, 1], [1, 3, 1], [1, 1, 2], [2, 1, 0]] * 5
            )
        )
    )
    model = tmp_path / "model.json"
    table = tmp_path / "events.tsv"
    args = [
        "wgd-count",
        "-i",
        str(tree),
        "--counts",
        str(counts),
        "--rate-model",
        "relaxed",
        "--relaxed-hyper-iterations",
        "80",
        "--candidate-branches",
        "1",
        "--event-fractions",
        "0.5",
        "--fit-checkpoint",
        str(tmp_path / "checkpoint.json"),
        "--model-out",
        str(model),
        "-o",
        str(table),
    ]
    if interrupt_background:

        def interrupt_second_update(*args, **kwargs):
            if args[4].relaxed is not None:
                raise RuntimeError("interrupted background")
            return fit_relaxed(*args, **kwargs)

        with monkeypatch.context() as patch:
            patch.setattr(wgd_count_relaxed, "fit_relaxed", interrupt_second_update)
            with pytest.raises(RuntimeError, match="interrupted background"):
                main(args)
        checkpoint = json.loads((tmp_path / "checkpoint.json").read_bytes())
        assert checkpoint["data"]["background"]["relaxed"]["hyper_iterations"] == 1

        def reject_shared_refit(*args, **kwargs):
            pytest.fail("resuming should reuse the saved background update")

        monkeypatch.setattr(wgd_count_relaxed, "fit_counts", reject_shared_refit)
    main(args)
    meta = json.loads(model.read_bytes())
    row = pd.read_table(table).iloc[0]
    assert meta["background"]["relaxed"]["family_gamma_shape"] > 0
    assert len(meta["background"]["rates"]) == 4
    c = meta["candidates"][0]
    assert "branch_burst" not in c
    assert row.delta_marginal_aic == pytest.approx(
        c["event"]["aic"] - meta["background"]["aic"]
    )
    assert row.num_bootstrap == 0
    before = model.read_bytes(), table.read_bytes()
    main(args)
    assert (model.read_bytes(), table.read_bytes()) == before


@pytest.mark.parametrize("retention", [None, 0.0, 0.4, 1.0])
def test_edge_scores_at_bounds_and_with_rate_mixture(tmp_path, retention):
    from concurrent.futures import ThreadPoolExecutor

    path = tmp_path / "tree.nwk"
    path.write_text("((A:0.4,B:0.3):0.5,(C:0.7,D:0.2):0.3);\n")
    design, _, _ = _count_tree(read_tree(str(path), "auto", True, rooted="auto"))
    counts = np.array(
        [[1, 1, 0, 1], [2, 0, 2, 0], [1, 3, 1, 0], [1, np.nan, 2, np.nan]]
    )
    shared = CountLikelihood(
        design, counts, rate_scales=np.array([0.7, 1.3]), ascertainment="root-clades"
    )
    model, groups = branch_model(shared)
    event = None if retention is None else MultiplicationEvent(1, retention, 0.5, 3)
    logs = np.tile([-1.5, -1.5], 6)
    # Rates straddle equality at short relative distances and on both sides.
    logs[1::2] += np.array([-1e-7, 1e-7, 0, -0.7, 0.7, 0.3])
    point = np.r_[logs, 0.0, np.log(0.3)]
    if event is not None:
        point = np.append(point, retention)
    with ThreadPoolExecutor(2) as executor:
        objective = RelaxedObjective(
            model,
            groups,
            np.array([[-1.5, -1.5]]),
            np.eye(2),
            40,
            True,
            event,
            executor,
        )
        ref, gradient = objective.score(point)
        numeric_ref, numeric = objective.numerical_score(point, step=2e-5)
        np.testing.assert_allclose(ref, numeric_ref, rtol=0, atol=2e-12)
        np.testing.assert_allclose(gradient, numeric, atol=3e-7, rtol=2e-8)
        np.testing.assert_allclose(
            objective.confirm_score(point, 2e-5), numeric, atol=1e-9
        )


def test_only_state_converged_mode_is_confirmed(tmp_path, monkeypatch):
    from nwkit import wgd_count_relaxed
    from nwkit.wgd_count_fit import CountConvergenceError, CountFit

    path = tmp_path / "tree.nwk"
    path.write_text("((A:0.4,B:0.3):0.5,C:0.7);\n")
    design, _, _ = _count_tree(read_tree(str(path), "auto", True, rooted="auto"))
    counts = np.array([[1, 1, 1], [1, 2, 1], [2, 2, 1], [1, 0, 2]])
    model, groups = branch_model(CountLikelihood(design, counts))
    start = CountFit(
        np.full((len(groups), 2), 0.2), 1.2, 0.0, 0, 8, 0.0, True, False, ""
    )
    evaluate = RelaxedObjective.conditional_and_error
    confirm = wgd_count_relaxed._confirm_mode
    checks = []

    def reject_first(obj, point, split_zero):
        checks.append(("states", obj.bound))
        value, error = evaluate(obj, point, split_zero)
        return value, 1.0 if obj.bound == 8 else error

    def record(obj, *args):
        checks.append(("confirm", obj.bound))
        return confirm(obj, *args)

    monkeypatch.setattr(RelaxedObjective, "conditional_and_error", reject_first)
    monkeypatch.setattr(wgd_count_relaxed, "_confirm_mode", record)

    def run(initial, pulse):
        return wgd_count_relaxed.fit_relaxed(
            model,
            groups,
            np.array([[-1.5, -1.8]]),
            np.eye(2),
            initial,
            dict(max_iterations=200, state_tolerance=1e-7, max_states=256),
            joint_events=(pulse,),
        )[0]

    fit = run(start, MultiplicationEvent(1, 0.2))
    assert checks[0] == ("states", 8)
    assert checks[-2:] == [("states", fit.max_count), ("confirm", fit.max_count)]
    assert [key for key, _ in checks].count("confirm") == 1

    pulse = MultiplicationEvent(**fit.relaxed["joint_events"][0])
    resumed = run(fit, pulse)
    assert resumed.relaxed["optimizer_iterations"] == 0
    assert "converged at the initial point" in resumed.message

    def fail_confirmation(obj, point, gradient, size):
        return gradient, 2 * wgd_count_relaxed._MODE_TOLERANCE

    monkeypatch.setattr(wgd_count_relaxed, "_confirm_mode", fail_confirmation)
    with pytest.raises(CountConvergenceError, match="score validation failed"):
        run(fit, pulse)


def test_relaxed_resume_with_raised_iteration_limits(tmp_path, monkeypatch):
    from nwkit import wgd_count_relaxed
    from nwkit.wgd_count_fit import CountConvergenceError

    tree = tmp_path / "tree.nwk"
    tree.write_text("((A:0.4,B:0.3):0.5,C:0.7);\n")
    counts = tmp_path / "counts.tsv"
    counts.write_text(
        "family_id\tA\tB\tC\n"
        + "".join(
            f"f{i}\t{a}\t{b}\t{c}\n"
            for i, (a, b, c) in enumerate(
                [[1, 1, 1]] * 20
                + [[2, 2, 1]] * 25
                + [[1, 0, 1], [1, 3, 1], [1, 1, 2], [2, 1, 0]] * 5
            )
        )
    )
    checkpoint = tmp_path / "checkpoint.json"
    args = [
        "wgd-count",
        "-i",
        str(tree),
        "--counts",
        str(counts),
        "--rate-model",
        "relaxed",
        "--fit-checkpoint",
        str(checkpoint),
        "--background-only",
    ]
    fit_mode = wgd_count_relaxed._fit_mode

    def limit_first_mode(objective, point, limit, progress, report):
        return fit_mode(objective, point, 1, progress, report)

    with monkeypatch.context() as patch:
        patch.setattr(wgd_count_relaxed, "_fit_mode", limit_first_mode)
        with pytest.raises(CountConvergenceError, match="after 1 iterations"):
            main([*args, "--relaxed-hyper-iterations", "1"])
    saved = json.loads(checkpoint.read_bytes())["data"]
    assert saved["background"] is None
    assert saved["relaxed_progress"]["iterations"] == 1

    def reject_shared_refit(*args, **kwargs):
        pytest.fail("the initial fit should be recovered from mode progress")

    monkeypatch.setattr(wgd_count_relaxed, "fit_counts", reject_shared_refit)
    with pytest.raises(
        CountConvergenceError, match="no remaining hyperparameter updates"
    ):
        main([*args, "--relaxed-hyper-iterations", "1", "--max-iterations", "220"])
    saved = json.loads(checkpoint.read_bytes())["data"]
    assert saved["background"]["relaxed"]["hyper_iterations"] == 1
    assert "relaxed_progress" not in saved
    main([*args, "--relaxed-hyper-iterations", "80", "--max-iterations", "220"])
    saved = json.loads(checkpoint.read_bytes())["data"]
    assert saved["background"]["relaxed"]["hyper_converged"]


def test_score_confirmation_resolves_a_disputed_boundary_gradient(
    tmp_path, monkeypatch
):
    from nwkit.wgd_count_relaxed import _confirm_mode

    path = tmp_path / "tree.nwk"
    path.write_text("((A:0.4,B:0.3):0.5,C:0.7);\n")
    design, _, _ = _count_tree(read_tree(str(path), "auto", True, rooted="auto"))
    shared = CountLikelihood(design, np.array([[1, 1, 1], [3, 2, 1]]))
    model, groups = branch_model(shared)
    objective = RelaxedObjective(
        model,
        groups,
        np.array([[-1.5, -1.5]]),
        np.eye(2),
        20,
        False,
        MultiplicationEvent(1, 0, 0.5),
    )
    point = np.r_[np.tile([-1.5, -1.5], 4), 0.1, 0.0]
    objective(point)
    actual = objective.numerical_score(point, 1e-5)[1]
    from_confirmation = actual.copy()
    from_confirmation[:, -1] += 1e-5
    monkeypatch.setattr(
        objective, "confirm_score", lambda *_args, **_opts: from_confirmation
    )
    gradient = (actual - objective.cached[2]).mean(axis=0)
    corrected, residual = _confirm_mode(objective, point, gradient, len(actual))
    assert residual < 1e-7
    assert corrected[-1] == pytest.approx(0, abs=1e-7)
    # A real derivative outside the projected tolerance is still rejected.
    gradient[-1] -= 1e-4
    _, residual = _confirm_mode(objective, point, gradient, len(actual))
    assert residual > 5e-6


def test_checkpoint_host_portability_and_legacy_compatibility(tmp_path, monkeypatch):
    from nwkit import wgd_count_checkpoint as ckpt

    path = tmp_path / "observed.json"
    # Use real parsed settings to exercise every checkpoint setting.
    from nwkit.cli import parser

    args = parser.parse_args(
        ["wgd-count", "-i", "tree", "--counts", "counts", "--rate-model", "relaxed"]
    )
    inputs = {"infile": "tree-digest", "counts": "counts-digest"}
    native = ckpt.native_implementation()
    configuration = {
        "Build Dependencies": {"blas": "expected"},
        "SIMD Extensions": {
            "baseline": ["SSE2"],
            "found": ["AVX2"],
            "not found": ["AVX512F"],
        },
    }
    monkeypatch.setattr(ckpt, "native_implementation", lambda: native)
    monkeypatch.setattr(ckpt, "_numeric_configuration", lambda: configuration)
    current, previous = ckpt._observed_identities(args, inputs, include_legacy=True)
    legacy = {**previous, "numeric_configuration": configuration}
    ckpt.ObservedCheckpoint(path, legacy).save(None)
    with ckpt.open_observed_checkpoint(path, args, inputs) as opened:
        assert opened.identity == current
        opened.save(None)
    native["platform"] = "different kernel on the same architecture"
    configuration["SIMD Extensions"].update(
        found=["AVX2", "AVX512F"], **{"not found": []}
    )
    with ckpt.open_observed_checkpoint(path, args, inputs) as opened:
        assert opened.identity == current
    configuration["Build Dependencies"]["blas"] = "different"
    with pytest.raises(
        ValueError, match=r"numeric_configuration.Build Dependencies.blas"
    ):
        with ckpt.open_observed_checkpoint(path, args, inputs):
            pass
    configuration["Build Dependencies"]["blas"] = "expected"
    native["sources"]["wgd_count_model.py"] = "unexpected"
    path = tmp_path / "legacy.json"
    ckpt.ObservedCheckpoint(path, legacy).save(None)
    with pytest.raises(ValueError, match=r"relaxed_fit_sha256.wgd_count_model.py"):
        with ckpt.open_observed_checkpoint(path, args, inputs):
            pass


@pytest.mark.parametrize("p", [1.0, 0.6])
@pytest.mark.parametrize("fraction", [None, 0, 0.5, 1])
def test_censored_terminal_scores_match_independent_differences(tmp_path, p, fraction):
    path = tmp_path / "tree.nwk"
    path.write_text("((A:0.4,B:0.3):0.5,C:0.7);\n")
    design, _, _ = _count_tree(read_tree(str(path), "auto", True, rooted="auto"))
    shared = CountLikelihood(
        design,
        [[1, 3, 0], [8, 1, 2], [3, 0, 1], [np.nan, 1, 3]],
        detection=[p, 0.8, 1],
        rate_scales=[0.7, 1.3],
        copy_number_cap=3,
        copy_number_cap_mode="censored",
    )
    model, groups = branch_model(shared)
    event = (
        None
        if fraction is None
        else MultiplicationEvent(design.tip_nodes[0], 0, fraction)
    )
    objective = RelaxedObjective(
        model, groups, np.array([[-1.5, -1.8]]), np.eye(2), 16, False, event
    )
    point = np.r_[np.tile([-1.5, -1.8], 4), 0.09]
    if event is not None:
        point = np.append(point, 0.3)
    assert model.copy_number_cap_mode == "censored"
    _, score = objective.score(point)
    for axis in range(len(point)):
        offset = np.eye(len(point))[axis] * 1e-5
        full = (
            objective.likelihood(point + offset) - objective.likelihood(point - offset)
        ) / 2e-5
        np.testing.assert_allclose(score[:, axis], full, atol=1e-8)

import json
from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

from nwkit.cli import main
from nwkit.util import read_tree
from nwkit.wgd_count import _count_tree
from nwkit.wgd_count_joint import _key, _local_trials
from nwkit.wgd_count_model import CountLikelihood, MultiplicationEvent
from nwkit.wgd_count_profile import _post_loss, pulse_profile


@pytest.fixture
def design(tmp_path):
    path = tmp_path / "tree.nwk"
    path.write_text("((A:0.2,B:0.2):0.2,C:0.4);\n")
    return _count_tree(read_tree(str(path), "auto", True, rooted="auto"))[0]


def test_local_replacements_use_eligible_targets_only(design):
    i, j, k = design.tip_nodes
    stem = design.parents[i]
    present = (MultiplicationEvent(i, 0.2), MultiplicationEvent(j, 0.35))
    moves = [
        _key(s) for s in _local_trials(design, present, [i, j, k, stem], (0.25, 0.5))
    ]
    assert len(moves) == len(set(moves))
    assert ((stem, 0.25),) in moves
    assert ((i, 0.25), (j, 0.5)) in moves
    assert _key(present) not in moves
    assert all(k not in dict(s) for s in moves)
    only = list(_local_trials(design, present, [i, j], (0.5,)))
    assert len(only) == 2 and all(len(s) == 1 and s[0].node in (i, j) for s in only)


def test_profiles_ascertain_after_mix_and_keep_masks(design):
    a, b, c = design.tip_nodes
    counts = np.array([[1, 0, 1], [2, 1, 1], [2, np.nan, 2]])
    m = CountLikelihood(
        design,
        counts,
        detection=np.array([0.3, 0.4, 0.55]),
        ascertainment="root-clades",
        copy_number_cap=2,
        copy_number_cap_mode="censored",
        fixed_events=(MultiplicationEvent(c, 0.2),),
    )
    ev = MultiplicationEvent(design.parents[a], 0.7, 0.25)
    rates = np.array([[0.2, 0.3]])
    p = pulse_profile(m, rates, 1.2, 32, ev, active_fraction=0.35)
    logs = []
    weights = []
    for w, e in ((0.35, ev), (0.65, None)):
        s = m._selection_logs(rates, 1, 1.2, e)[m.pattern_index]
        weights.append(w * np.exp(s))
        logs.append(m.family_log_likelihoods(rates, 1.2, 32, e))
    expected = np.log(np.average(np.exp(logs), axis=0, weights=weights))
    np.testing.assert_allclose(p.family_log_likelihoods, expected, atol=1e-11)
    assert p.log_likelihood == pytest.approx(expected.sum())
    assert (
        np.max(abs(expected - np.log(0.35 * np.exp(logs[0]) + 0.65 * np.exp(logs[1]))))
        > 1e-4
    )
    for node in (a, ev.node):
        focal = replace(ev, node=node)
        split, new, shifted = _post_loss(m, rates, focal, 1)
        np.testing.assert_allclose(
            split.family_log_likelihoods(new, 1.2, 32, shifted),
            m.family_log_likelihoods(rates, 1.2, 32, focal),
            atol=1e-12,
        )
        loss = pulse_profile(m, rates, 1.2, 32, focal, post_loss_factor=2)
        assert loss.log_likelihood != pytest.approx(
            m.log_likelihood(rates, 1.2, 32, focal)
        )
    burst = pulse_profile(
        m, rates, 1.2, 32, replace(ev, retention=0), ssd_extra_rate=0.5
    )
    ref = CountLikelihood(
        design,
        counts,
        detection=m.detection,
        ascertainment=m.ascertainment,
        copy_number_cap=2,
        copy_number_cap_mode="censored",
        fixed_events=m.fixed_events,
        branch_groups=tuple(int(i == ev.node) for i in range(len(design.parents))),
    )
    assert burst.log_likelihood == pytest.approx(
        ref.log_likelihood(np.array([[0.2, 0.3], [0.7, 0.3]]), 1.2, 32)
    )
    assert m.num_groups == 1 and rates[0, 0] == 0.2
    with pytest.raises(ValueError, match="doubling"):
        pulse_profile(m, rates, 1.2, 3, ev)
    for options in (
        dict(active_fraction=0),
        dict(post_loss_factor=-1),
        dict(ssd_extra_rate=0.5),
    ):
        with pytest.raises(ValueError):
            pulse_profile(m, rates, 1.2, 32, ev, **options)


def test_repeat_joint_null_search(tmp_path, design):
    stem = design.parents[design.tip_nodes[0]]
    m = CountLikelihood(design, np.ones((450, 3)), ascertainment="root-clades")
    values = m.simulate(
        np.array([[0.16, 0.22]]),
        1.12,
        np.random.default_rng(627),
        MultiplicationEvent(stem, 0.7),
    )
    df = pd.DataFrame(values.astype(int), columns=design.tip_names)
    df.insert(0, "family_id", [f"g{i}" for i in df.index])
    df.to_csv(tmp_path / "counts.tsv", sep="\t", index=False)
    model = tmp_path / "model.json"
    args = [
        "wgd-count",
        "-i",
        str(tmp_path / "tree.nwk"),
        "--counts",
        str(tmp_path / "counts.tsv"),
        "--ascertainment",
        "root-clades",
        "--rate-model",
        "relaxed",
        "--family-gamma-shape",
        "none",
        "--event-fractions",
        ".5",
        "--max-joint-events",
        "2",
        "--joint-refine",
        "--joint-null-draws",
        "1",
        "--relaxed-hyper-iterations",
        "128",
        "--max-iterations",
        "500",
        "--model-out",
        str(model),
        "--seed",
        "18",
        "--outfile",
        str(tmp_path / "out.tsv"),
    ]
    main(args)
    selection = json.loads(model.read_text())["joint_selection"]
    assert selection["local_refinement"] and selection["events"]
    null = selection["null_search"]
    assert len(null["maximum_removal_delta_marginal_aic"]) == 1
    assert {x["branch_id"] for x in null["branches"]} == {
        x["branch_id"] for x in selection["events"]
    }
    assert all(x["tail_probability"] in (0.5, 1.0) for x in null["branches"])

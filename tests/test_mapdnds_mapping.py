"""Independent CTMC integrals and Bio++ MapNH reference branch trees."""

from itertools import product

import numpy as np
import pytest
from ete4 import Tree
from scipy.linalg import expm, expm_frechet

from nwkit.mapdnds_codon import alphabet, prepare_likelihood
from nwkit.mapdnds_mapping import Integrals, map_branches


def reference_inputs(tmp_path, repeats=1):
    tree = Tree("((a:0.09,b:0.12):0.04,(c:0.06,d:0.14):0.05);", parser=1)
    base = [
        s
        for s in map("".join, product("ACGT", repeat=3))
        if s not in ("TAA", "TGA", "TAG")
    ]
    changes = dict(
        a=[("GCT", "GCC"), ("CTA", "CTC")],
        b=[("GAA", "GAT"), ("CTG", "CTA")],
        c=[("ACC", "ACT"), ("GCA", "GGA")],
        d=[("GCA", "GGA"), ("TTT", "CTT"), ("CCA", "TCA")],
    )
    alignment = tmp_path / "codons.fa"
    with alignment.open("w") as stream:
        for name, pairs in changes.items():
            seq = base.copy()
            for src, dst in pairs:
                seq[base.index(src)] = dst
            stream.write(f">{name}\n{''.join(seq) * repeats}\n")
    return tree, alignment


def test_uniformization_matches_frechet():
    q = np.array([[-2.0, 1.0, 1.0], [0.0, -3.0, 3.0], [0.5, 0.0, -0.5]])
    events = np.triu(q, 1)
    rewards = np.diag([0.3, 0.2, 0.9])
    times = np.array([0, 1e-12, 0.04, 1.0, 30.0, 250.0])
    kernel = Integrals(q, np.array([events, rewards]))
    results = kernel.evaluate(times)
    transitions = kernel.evaluate(times, transitions_only=True)
    np.testing.assert_allclose(transitions, results[:, :1], rtol=1e-12)
    np.testing.assert_allclose(
        kernel.tables(times, transitions_only=True),
        transitions.transpose(1, 0, 3, 2),
        rtol=1e-12,
    )
    for (p, count, reward), t in zip(results, times, strict=True):
        np.testing.assert_allclose(p, expm(q * t), atol=1e-12, rtol=1e-12)
        for actual, d in [(count, events), (reward, rewards)]:
            expected = expm_frechet(q * t, d * t, compute_expm=False)
            np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=1e-12)
    # A rare two-step transition stays positive on a very short edge.
    assert results[1, 0, 1, 0] == pytest.approx(0.75e-24, abs=1e-34)


def test_mapnh_counts_and_neutral_rewards(tmp_path, monkeypatch):
    # GeneGalleon MapNH 1.1.1, YN98(initFreqs=observed), DnDs PerBranch.
    # Two runs, without and with nullModelParams=YN98.omega*=1.
    # Edge order ab, cd, a, b, c, d. Output precision is six significant digits.
    expected = dict(
        count_n=[0.457165, 0.566439, 0.023291, 1.02455, 0.0239707, 2.04345],
        count_s=[0.194069, 0.244405, 2.15185, 1.48849, 0.992114, 0.537423],
        dn=[0.0048761, 0.00607531, 0.000247197, 0.0109179, 0.000258403, 0.0222925],
        ds=[0.0053182, 0.00669342, 0.0598205, 0.0408466, 0.027289, 0.014494],
    )
    baseline = {}
    for repeat, threads in [(1, 1), (2, 4)]:
        if repeat == 2:
            monkeypatch.setattr("nwkit.mapdnds_mapping._TRANSITION_CACHE_BYTES", 0)
        tree, alignment = reference_inputs(tmp_path, repeat)
        model, total = prepare_likelihood(
            tree,
            alignment,
            code=1,
            sites="complete",
            empirical=True,
            kappa=2.0,
            omega=0.2,
            gamma_shape=0.5,
            sequence_threads=threads,
        )
        assert total == 61 * repeat
        lengths = np.array([n.dist for n in model.edges])
        result, ll = map_branches(model, lengths)
        assert -ll == pytest.approx(model.negative_log_likelihood(lengths), abs=1e-10)
        assert ll / repeat == pytest.approx(-310.512, abs=0.0005)
        for name, ref in expected.items():
            observed = result[name] / (repeat if name.startswith("count") else 1)
            np.testing.assert_allclose(observed, ref, rtol=5e-6)
            np.testing.assert_allclose(
                observed, baseline.setdefault(name, observed), rtol=1e-13
            )
        np.testing.assert_allclose(result["omega"], result["dn"] / result["ds"])


@pytest.mark.parametrize(
    "code,size,token", [(1, 61, "TGG"), (2, 60, "TGA"), (4, 62, "TGA"), (6, 63, "TAA")]
)
def test_code_and_missing_sites(tmp_path, code, size, token):
    path = tmp_path / "aln.fa"
    path.write_text(f">a\n{token}---GGC\n>b\nTGGNNAGGG\n>c\nTTTCCAGGA\n")
    tree = Tree("((a:0.3,b:0.4):0.2,c:0.51);", parser=1)
    for sites, used in [("complete", 2), ("all", 3)]:
        m, n = prepare_likelihood(tree, path, code=code, sites=sites, empirical=False)
        assert n == 3 and m.counts.sum() == used
        assert len(m.pi) == size
        lengths = np.array([e.dist for e in m.edges])
        r, ll = map_branches(m, lengths)
        assert -ll == pytest.approx(m.value_gradient(lengths)[0], abs=1e-9)
        assert np.all(r["dn"] >= 0)
        lengths[0] = 0
        result, _ = map_branches(m, lengths)
        assert result["status"][0] == "zero_length"
        assert np.isnan(result["omega"][0])
        assert result["dn"][0] == result["ds"][0] == 0


def test_code_specific_synonymy_and_rejection():
    states, edges = alphabet(2)
    assert "AGA" not in states
    i, j = states.index("TGA"), states.index("TGG")
    assert edges[3][(edges[0] == i) & (edges[1] == j)].tolist() == [False]
    with pytest.raises(ValueError, match="genetic code"):
        alphabet(28)


def test_undefined_synonymous_rate(tmp_path):
    tree = Tree("(a:0.1,b:0.2);", parser=1)
    path = tmp_path / "aln.fa"
    path.write_text(">a\nAAA\n>b\nAAC\n")
    m, _ = prepare_likelihood(tree, path, code=1, sites="complete", empirical=True)
    r, _ = map_branches(m, [0.1, 0.2])
    assert (r["status"] == "no_opportunity").all()
    assert np.isnan(r["ds"]).all() and np.isnan(r["omega"]).all()
    assert (r["dn"] > 0).all()

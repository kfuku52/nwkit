"""Oracles for normalized, unequal-rate sequence mixtures."""

import numpy as np
import pytest
from scipy.special import logsumexp

from nwkit.radte_pruning import _category_logsumexp
from nwkit.radte_sequence import SequenceLikelihood
from nwkit.radte_sequence_fit import fit_sequence_model
from nwkit.site_rates import MixtureFit
from tests.test_radte import small_chronology
from tests.test_radte_sequence import simulated_alignment, write_alignment


def test_category_logsumexp_preserves_ties_and_tiny_tail():
    x = np.array(
        [[0.0, -5000.0, -np.inf], [-45.0, -5000.0, -2.0], [-np.inf, -5030.0, -3.0]]
    )
    np.testing.assert_allclose(
        _category_logsumexp(x), logsumexp(x, axis=0), atol=1e-14, rtol=1e-15
    )
    assert _category_logsumexp(x)[0] == pytest.approx(np.log1p(np.exp(-45)), abs=1e-30)
    assert _category_logsumexp(np.full((2, 1), -np.inf))[0] == -np.inf


def example(tmp_path, model="jc69", **kwargs):
    c = small_chronology()
    path = write_alignment(tmp_path, simulated_alignment(c, sites=240))
    return SequenceLikelihood(c, path, model=model, **kwargs)


@pytest.mark.parametrize("model", ["jc69", "lg", "gy94"])
@pytest.mark.parametrize("free,invariant", [(True, True), (True, False), (False, True)])
def test_site_rate_derivatives_account_for_normalization(
    tmp_path, model, free, invariant
):
    c = small_chronology()
    rng = np.random.default_rng(343)
    states = {"jc69": 4, "lg": 20, "gy94": 61}[model]
    data = rng.integers(0, states, (4, 30))
    data[:, :8] = 1
    matrix = np.left_shift(np.uint64(1), data.astype(np.uint64))
    likelihood = SequenceLikelihood(
        c,
        None,
        model=model,
        matrix=matrix,
        rate_mixture="free" if free else "gamma",
        gamma_categories=3,
        invariant_fraction=0.14 if invariant else None,
    )
    lengths = np.linspace(0.1, 0.5, len(c.edges))
    axes = MixtureFit(likelihood, free, invariant)
    x = np.asarray(axes.initial) + rng.normal(size=len(axes.initial)) * 0.5

    def score(y):
        axes.assign(y)
        likelihood.update_parameters()
        return likelihood.negative_log_likelihood(lengths)

    expected = score(x)
    value, grad, mass, scores = likelihood._evaluate(lengths, True)
    assert value == pytest.approx(expected, abs=1e-10)
    assert likelihood.weights @ likelihood.rates == pytest.approx(1.0)
    assert mass.sum() == pytest.approx(30)
    np.testing.assert_allclose(grad @ lengths, -scores.sum(), atol=1e-10)
    analytic = -axes.gradient(mass, scores)
    numeric = [(score(x + d) - score(x - d)) / 2e-5 for d in np.eye(len(x)) * 1e-5]
    np.testing.assert_allclose(analytic, numeric, atol=2e-6, rtol=2e-6)


def test_fixed_rates_allow_zero_rate_and_preserve_ambiguity(tmp_path):
    c = small_chronology()
    path = write_alignment(
        tmp_path,
        dict(
            zip(("A_1", "A_2", "B_1", "B_2"), ["AGN", "AAN", "RAN", "AAN"], strict=True)
        ),
    )
    common = dict(model="jc69", gamma_categories=2, rate_mixture="free")
    likelihood = SequenceLikelihood(
        c, path, **common, free_rates=[0, 7], free_weights=[1, 3]
    )
    lengths = np.full(len(c.edges), 0.2)
    variable = SequenceLikelihood(c, path, model="jc69", gamma_categories=1)
    logs = []
    for column in variable.patterns.T:
        partials = {}
        for node in variable.postorder:
            if node.is_leaf:
                mask = column[variable.names.index(node.name)]
                partials[node] = (
                    (mask >> np.arange(4, dtype=column.dtype)) & 1
                ).astype(float)
            else:
                partials[node] = np.ones(4)
                for child in node.children:
                    transition, _ = variable.transition(
                        lengths[variable.edge_id[child]], 4 / 3
                    )
                    partials[node] *= transition @ partials[child]
        logs.append(np.log(variable.pi @ partials[c.gene]))
    logs = np.asarray(logs)
    shared = np.bitwise_and.reduce(likelihood.patterns, axis=0)
    with np.errstate(divide="ignore"):
        fixed = np.log([int(i).bit_count() / 4 for i in shared])
    expected = (
        -logsumexp([fixed + np.log(0.25), logs + np.log(0.75)], axis=0)
        @ likelihood.counts
    )
    assert likelihood.value_gradient(lengths)[0] == pytest.approx(expected, abs=1e-11)
    for rates, weights in [
        ([0, 0], [1, 2]),
        ([-1, 2], [1, 2]),
        ([1, 2], [1, 0]),
        ([1], [2]),
        ([np.nan, 2], [1, 2]),
    ]:
        with pytest.raises(ValueError, match="FreeRate"):
            SequenceLikelihood(
                c, path, **common, free_rates=rates, free_weights=weights
            )


def test_freerate_optimization_and_resampling(tmp_path):
    likelihood = example(
        tmp_path, rate_mixture="free", gamma_categories=2, invariant_fraction=0.1
    )
    lengths = np.full(len(likelihood.edges), 0.1)
    before = likelihood.negative_log_likelihood(lengths)
    result = fit_sequence_model(likelihood, lengths, fit_free=True, fit_invariant=True)
    assert result["objective"] < before
    assert result["starts"] == 2
    assert result["objective"] == pytest.approx(
        likelihood.negative_log_likelihood(likelihood.initial_lengths)
    )
    sample = likelihood.bootstrap(np.random.default_rng(31))
    np.testing.assert_allclose(sample.weights, likelihood.weights)
    np.testing.assert_allclose(sample.rates, likelihood.rates)
    assert sample.fit_settings["fit_free"] and sample.fit_settings["fit_invariant"]


def test_native_model_cli_roundtrip(tmp_path):
    import json

    from nwkit.cli import main
    from tests.test_radte import cli_inputs

    inputs = cli_inputs(tmp_path)
    alignment = write_alignment(
        tmp_path, simulated_alignment(small_chronology(), sites=5000)
    )
    common = ["radte", *inputs, "--reconcile", "lca", "--rate-sd", "0.4"]
    args = [
        *common,
        "--alignment",
        str(alignment),
        "--substitution-model",
        "JC69+I+R2",
        "--invariant-fraction",
        "0.1",
        "--free-rate-rates",
        "3,1",
        "--free-rate-weights",
        "2,1",
        "--out-prefix",
        str(tmp_path / "first"),
    ]
    main(args)
    manifest = json.loads((tmp_path / "first.manifest.json").read_text())
    model = manifest["sequence_model"]
    assert model["rate_mixture"] == "free" and not model["free_rate_estimated"]
    np.testing.assert_allclose(model["category_weights"], [0.1, 0.3, 0.6])
    assert np.dot(model["category_weights"], model["category_rates"]) == pytest.approx(
        1
    )
    summary = tmp_path / "first.likelihood.json"
    assert json.loads(summary.read_text())["metadata"] == model
    main(
        [
            *common,
            "--likelihood-summary",
            str(summary),
            "--out-prefix",
            str(tmp_path / "second"),
        ]
    )
    replay = json.loads((tmp_path / "second.manifest.json").read_text())
    assert replay["objective"] == pytest.approx(manifest["objective"], abs=1e-7)
    saved = summary.read_bytes()
    with pytest.raises(ValueError, match="--gamma-categories"):
        main([*args, "--gamma-categories", "4"])
    assert summary.read_bytes() == saved


@pytest.mark.parametrize(
    "model,base,k,frequency",
    [
        ("GTR+R4", "gtr", 4, None),
        ("LG+I+R6", "lg", 6, None),
        ("GY94+F3X4+R", "gy94", 4, "f3x4"),
        ("ECMK07+R10", "ecmk07", 10, None),
        ("LG+F+G2+I", "lg-f", 2, None),
        ("JC69+I", "jc69", 1, None),
    ],
)
def test_native_model_syntax(model, base, k, frequency):
    from argparse import Namespace

    from nwkit.radte_site_model import native_model_options

    args = Namespace(
        kappa=None, gamma_shape=None, gamma_categories=None, codon_frequencies=None
    )
    options = native_model_options(args, model)
    assert (
        options["model"],
        options["gamma_categories"],
        options["codon_frequencies"],
    ) == (base, k, frequency)
    assert (options["invariant_fraction"] is not None) == ("+I" in model)


def test_iqtree_accepts_multidigit_categories():
    from nwkit.radte_iqtree import model_tokens

    for tag in ["R10", "G12", "R100"]:
        assert model_tokens("GTR+" + tag)[-1][0] == tag
    for tag in ["R1", "G0", "R01", "R2+G3"]:
        with pytest.raises(ValueError):
            model_tokens("GTR+" + tag)


@pytest.mark.parametrize("model", ["gtr", "lg", "gy94"])
def test_parallel_and_recomputed_blocks_match_cached_pruning(monkeypatch, model):
    import pickle

    from nwkit import radte_pruning

    rng = np.random.default_rng(215)
    c = small_chronology()
    n = {"gtr": 4, "lg": 20, "gy94": 61}[model]
    matrix = np.left_shift(np.uint64(1), rng.integers(n, size=(4, 57), dtype=np.uint64))
    matrix[:, 5:10] = matrix[:, :5]
    matrix[0, 20:26] = 3
    matrix[3, 30:35] = (1 << n) - 1
    likelihood = SequenceLikelihood(
        c,
        None,
        model=model,
        matrix=matrix,
        rate_mixture="free",
        free_rates=[0, 0.8, 0.8, 2.0],
        free_weights=[0.1, 0.2, 0.4, 0.3],
        invariant_fraction=0.12,
    )
    lengths = np.array([e.dist for e in c.edges])
    expected = likelihood._evaluate(lengths, True)
    assert len(likelihood.blocks) == 1
    assert likelihood.blocks[0][1].classes < len(likelihood.counts) * 7
    parallel = pickle.loads(pickle.dumps(likelihood))
    parallel.sequence_threads = 3
    for before, after in zip(expected, parallel._evaluate(lengths, True), strict=True):
        np.testing.assert_array_equal(before, after)

    monkeypatch.setattr(radte_pruning, "_WORKSPACE_BYTES", 128)
    monkeypatch.setattr(radte_pruning, "_TRANSITION_CACHE_BYTES", 0)
    monkeypatch.setattr(radte_pruning, "_FORWARD_CACHE_BYTES", 0)
    blocked = pickle.loads(pickle.dumps(parallel))
    assert len(blocked.blocks) == len(likelihood.counts)
    for before, after in zip(expected, blocked._evaluate(lengths, True), strict=True):
        np.testing.assert_allclose(before, after, rtol=1e-11, atol=1e-11)
    assert blocked.bootstrap(rng).sequence_threads == 3


def test_native_buffer_guards_and_single_use_forward():
    from nwkit._sequence import PatternBlock

    nodes = np.array([[0, -1, 0], [1, -1, 1], [2, 0, 1]], dtype=np.intp)
    masks = np.array([[1, 2], [3, 3]], dtype=np.uint64)
    with pytest.raises(ValueError, match="mask"):
        PatternBlock(nodes, masks * 16, 4)
    with pytest.raises(ValueError, match="child"):
        PatternBlock(nodes[[0, 2, 1]] * 0, masks, 4)
    block = PatternBlock(nodes, masks, 4)
    matrices = np.ones((1, 4, 4)) / 4
    args = (np.zeros(2, dtype=np.intp), np.full(4, 0.25), np.empty(2))
    with pytest.raises(ValueError, match="slot"):
        block.evaluate(matrices, args[0] + 1, *args[1:])
    with pytest.raises(ValueError, match="inputs"):
        block.evaluate(matrices, *args[:2], np.empty(1))
    saved = block.evaluate(matrices, *args)
    derivatives = (matrices, np.ones(2), np.zeros(2))
    block.evaluate(matrices, *args, *derivatives, saved)
    with pytest.raises(ValueError, match="consumed"):
        block.evaluate(matrices, *args, *derivatives, saved)


def test_freerate_simulation_refit_and_duplication_age():
    from nwkit.radte_model import fit_dates
    from nwkit.radte_simulation import simulate_sequence_likelihood

    c = small_chronology(
        gene_text="((A_1:0.1,B_1:0.1)S1:0.1,(A_2:0.1,B_2:0.1)S2:0.1)D;"
    )
    # Speciations at age 10, a duplication at 20 and a clock of 0.01.
    lengths = np.array([n.dist for n in c.edges])
    options = dict(model="jc69", rate_mixture="free", gamma_categories=2)
    source = SequenceLikelihood(
        c,
        None,
        matrix=np.ones((4, 30000), np.uint32),
        **options,
        free_rates=[0.2, 1.8],
        free_weights=[1, 1],
    )
    sample = simulate_sequence_likelihood(source, lengths, np.random.default_rng(839))
    native = SequenceLikelihood(c, None, matrix=sample.raw_matrix, **options)
    fit_sequence_model(native, lengths, fit_free=True)
    fit, _ = fit_dates(c, likelihood=native, rate_sd=0.05)
    assert fit.ages[c.group_by_node[0]] * c.scale == pytest.approx(20, abs=1)
    np.testing.assert_allclose(np.sort(native.rates), [0.2, 1.8], atol=0.15)


def test_simulation_draws_unequal_rates_once_per_site():
    from nwkit.radte_simulation import simulate_sequence_likelihood

    c = small_chronology()
    exact = SequenceLikelihood(
        c,
        None,
        model="jc69",
        matrix=np.ones((4, 12000), np.uint32),
        gamma_categories=2,
        rate_mixture="free",
        free_rates=[0, 1],
        free_weights=[3, 1],
        invariant_fraction=0.2,
    )
    sim = simulate_sequence_likelihood(
        exact, np.full(6, 100.0), np.random.default_rng(22)
    )
    constant = np.all(sim.raw_matrix == sim.raw_matrix[0], axis=0)
    # With long branches each variable tip is an independent uniform draw.
    assert constant.mean() == pytest.approx(0.8 + 0.2 / 4**3, abs=0.015)
    np.testing.assert_allclose(exact.rates, sim.rates)
    np.testing.assert_allclose(exact.weights, sim.weights)


@pytest.mark.parametrize(
    "model, base, categories, mixture, frequency",
    [
        ("GY+F3X4+R4", "gy94", 4, "free", "f3x4"),
        ("GY+R4", "gy94", 4, "free", None),
        ("GTR+F+R4", "gtr", 4, "free", None),
        ("GTR", "gtr", 1, "gamma", None),
        ("JC+G4", "jc69", 4, "gamma", None),
        ("LG+F", "lg-f", 1, "gamma", None),
    ],
)
def test_complete_model_flag(model, base, categories, mixture, frequency):
    from nwkit.cli import parser
    from nwkit.radte_site_model import native_model_options, resolve_model

    args = parser.parse_args(
        ["radte", "--species-tree", "s", "--out-prefix", "p", "-m", model]
    )
    resolved = resolve_model(args)
    opts = native_model_options(resolved, resolved.substitution_model)
    assert (
        opts["model"],
        opts["gamma_categories"],
        opts["rate_mixture"],
        opts["codon_frequencies"],
    ) == (base, categories, mixture, frequency)
    assert args.substitution_model is None


def test_complete_and_legacy_model_dating_agree(tmp_path, capsys):
    import json

    from nwkit.cli import main, parser
    from nwkit.radte_site_model import resolve_model
    from tests.test_radte import cli_inputs

    alignment = write_alignment(
        tmp_path, simulated_alignment(small_chronology(), sites=1000)
    )
    common = [
        "radte",
        *cli_inputs(tmp_path),
        "--alignment",
        str(alignment),
        "--reconcile",
        "lca",
        "--rate-sd",
        "0.4",
        "--likelihood",
        "exact",
        "--starts",
        "1",
        "--out-prefix",
        str(tmp_path / "fit"),
    ]
    output = tmp_path / "fit.manifest.json"
    main([*common, "--substitution-model", "jc69"])
    old = json.loads(output.read_text())
    assert "deprecated" in capsys.readouterr().err
    main([*common, "--model", "JC+G4"])
    new = json.loads(output.read_text())
    assert "deprecated" not in capsys.readouterr().err
    assert new["objective"] == old["objective"]
    assert new["sequence_model"] == old["sequence_model"]
    external = resolve_model(
        parser.parse_args([*common, "--sequence-engine", "iqtree", "-m", "GY+F3X4+R4"])
    )
    assert external.iqtree_model == "GY+F3X4+R4"
    for extra in (
        ["--gamma-categories", "4"],
        ["--substitution-model", "GY94"],
        ["--iqtree-model", "JC"],
        ["--codon-frequencies", "f3x4"],
    ):
        with pytest.raises(ValueError, match="combine --model"):
            main([*common, "-m", "GY+R4", *extra])
    with pytest.raises(ValueError, match="gamma-shape"):
        main([*common, "-m", "GTR", "--gamma-shape", "1"])


@pytest.mark.parametrize("large", [False, True])
@pytest.mark.parametrize("model", ["gtr", "lg"])
@pytest.mark.parametrize("free", [True, False])
def test_initial_model_only_changes_first_shared_start(large, model, free, monkeypatch):
    from types import SimpleNamespace

    from nwkit import radte_sequence_fit
    from tests.test_radte_large import large_chronology

    c = large_chronology() if large else small_chronology()
    lengths = np.full(len(c.edges), 0.12)
    matrix = (
        1 << np.random.default_rng(88).integers(4, size=(len(c.edges) // 2 + 1, 12))
    ).astype(np.uint32)
    starts = []

    def inspect(fun, start, **kwargs):
        starts.append(start.copy())
        return SimpleNamespace(success=True, fun=fun(start)[0], x=start, nit=0)

    monkeypatch.setattr(radte_sequence_fit, "minimize", inspect)
    gtr = model == "gtr"
    prefix = "GTR{2,4,3,8,1,2}+F" if gtr else "LG"
    suffix = "+R2{0.8,4,0.2,1}" if free else "+G6{0.37}"
    nstarts = 2 if free else 1
    for initial in [None, prefix + suffix]:
        likelihood = SequenceLikelihood(
            c,
            None,
            model=model,
            matrix=matrix,
            rate_mixture="free" if free else "gamma",
            gamma_categories=2 if free else 6,
        )
        result = fit_sequence_model(
            likelihood,
            lengths,
            fit_gtr=gtr,
            fit_free=free,
            fit_gamma=not free,
            initial_model=initial,
        )
        assert result["starts"] == result["converged_starts"] == nstarts
        assert likelihood.fit_settings["fit_free"] == free
        assert likelihood.fit_settings["fit_gamma"] != free
        assert likelihood.fit_settings["fit_gtr"] == gtr
        assert "initial_model" not in likelihood.fit_settings
    if free:
        np.testing.assert_array_equal(starts[1], starts[3])
    expected = ([1, 2, 1.5, 4, 0.5] if gtr else []) + ([0.25, 0.25] if free else [0.37])
    n = len(expected)
    np.testing.assert_array_equal(starts[0][:-n], starts[nstarts][:-n])
    scale = np.sqrt(lengths.sum() / 4) if large else 1
    np.testing.assert_allclose(starts[nstarts][-n:], scale * np.log(expected))


def test_initial_model_cli_reestimates_rates_and_rejects_conflicts(tmp_path):
    import json

    from nwkit.cli import main
    from tests.test_radte import cli_inputs

    alignment = write_alignment(
        tmp_path, simulated_alignment(small_chronology(), sites=1200)
    )
    initial = "GTR{1.1,2,3,1,5}+F{0.7,0.1,0.1,0.1}+R2{0.2,0.4,0.8,1.15}"
    common = [
        "radte",
        *cli_inputs(tmp_path),
        "--reconcile",
        "lca",
        "--rate-sd",
        "0.4",
        "--starts",
        "1",
        "--out-prefix",
        str(tmp_path / "started"),
        "--initial-model",
        initial,
    ]
    options = ["--alignment", str(alignment), "--likelihood", "exact"]
    main([*common, *options, "-m", "GTR+R2"])
    path = tmp_path / "started.manifest.json"
    before = path.read_bytes()
    manifest = json.loads(before)
    assert manifest["options"]["initial_model"] == initial
    model = manifest["sequence_model"]
    assert model["prefit"]["starts"] == 2
    assert model["free_rate_estimated"]
    assert not np.allclose(model["exchangeabilities"], [1.1, 2, 3, 1, 5, 1])
    assert not np.allclose(model["frequencies"], [0.7, 0.1, 0.1, 0.1])
    assert not np.allclose(model["free_rates"], [0.4, 1.15])
    for extra in [
        ["-m", "GTR+G4"],
        ["-m", "GTR+I+R2"],
        ["-m", "LG+R2"],
        ["-m", "GTR+R4"],
        ["-m", "GTR+R2", "--gtr-exchangeabilities", "1,2,3,4,5,6"],
        ["-m", "GTR+R2", "--free-rate-rates", "1,2", "--free-rate-weights", "1,1"],
    ]:
        with pytest.raises(ValueError, match="--initial-model"):
            main([*common, *options, *extra])
    with pytest.raises(ValueError, match="native sequence"):
        main([*common, *options, "-m", "GTR+R2", "--sequence-engine", "iqtree"])
    with pytest.raises(ValueError, match="require --alignment"):
        main(common)
    assert path.read_bytes() == before
    gamma = "GTR{1.1,2,3,1,5}+F+G4{0.3}"
    common[-1] = gamma
    main([*common, *options, "-m", "GTR+G4"])
    model = json.loads(path.read_text())["sequence_model"]
    assert model["prefit"]["starts"] == 1
    assert model["gamma_shape"] != pytest.approx(0.3)
    assert not np.allclose(model["exchangeabilities"], [1.1, 2, 3, 1, 5, 1])
    for extra in [
        ["-m", "GTR+G5"],
        ["-m", "GTR+R4"],
        ["-m", "GTR+G4", "--gamma-shape", "0.4"],
        ["-m", "GTR+I+G4"],
    ]:
        with pytest.raises(ValueError, match="--initial-model"):
            main([*common, *options, *extra])


@pytest.mark.parametrize(
    "model",
    [
        "GTR{1,2,3,4,5}+R2{0.5,1,0.5}",
        "GTR{1,2,3,4,5}+R2{0,1,1,2}",
        "GTR{1,2,3,4,5}+R2{1,0,1,2}",
        "GTR{1,2,3,4,1e999}+R2{1,2,3,4}",
        "GTR{1,2,3,4,5}+F{1,2}+R2{1,2,3,4}",
        "GTR{1,2,3,4,-1}+R2{1,2,3,4}",
        "GTR{1,2,3,4,5}+R2{1,2,3,4}+I",
        "GTR{1,2,3,4,5}+R2{nan,2,3,4}",
    ],
)
def test_initial_model_validation(model):
    from nwkit.radte_initial import parse_initial_model

    with pytest.raises(ValueError, match="--initial-model"):
        parse_initial_model(model, 2)


def test_protein_defaults_and_freerate_initialization(tmp_path):
    import json

    from nwkit.cli import main, parser
    from nwkit.radte_iqtree import requested_model
    from tests.test_radte import cli_inputs

    rng = np.random.default_rng(18)
    alphabet = list("ARNDCQEGHILKMFPSTWYV")
    ancestor = rng.choice(alphabet, 240)
    sequences = {}
    for name in ["A_1", "A_2", "B_1", "B_2"]:
        seq = ancestor.copy()
        seq[rng.choice(240, 35, replace=False)] = rng.choice(alphabet, 35)
        sequences[name] = "".join(seq)
    path = write_alignment(tmp_path, sequences)
    common = [
        "radte",
        *cli_inputs(tmp_path),
        "--reconcile",
        "lca",
        "--alignment",
        str(path),
        "--out-prefix",
        str(tmp_path / "a"),
        "--likelihood",
        "exact",
        "--starts",
        "1",
        "--rate-sd",
        "0.4",
    ]

    def fit(*flags):
        main([*common, *flags])
        return json.loads((tmp_path / "a.manifest.json").read_text())["sequence_model"]

    auto = fit()
    assert auto == fit("-m", "LG+R4")
    assert (
        auto["model"] == "lg"
        and auto["rate_categories"] == 4
        and auto["free_rate_estimated"]
    )
    start = "LG+R4{0.1,0.25,0.2,0.75,0.3,1.25,0.4,1.5}"
    model = fit("--initial-model", start)
    assert model["prefit"]["starts"] == 2 and model["free_rate_estimated"]
    assert model["frequencies"] == auto["frequencies"]
    assert not np.allclose(model["free_weights"], [0.1, 0.2, 0.3, 0.4])
    assert fit("-m", "LG")["rate_mixture"] == "constant"
    assert fit("--gamma-shape", "0.8")["gamma_shape"] == 0.8
    assert fit("--substitution-model", "lg") == fit("-m", "LG+G4")
    gamma = fit("-m", "LG+G5", "--initial-model", "LG+G5{0.27}")
    assert gamma["gamma_shape"] != pytest.approx(0.27)
    assert gamma["rate_categories"] == 5
    for flags in [
        ["--initial-model", "GTR{1,1,1,1,1}+R4{1,2,3,4,5,6,7,8}"],
        ["-m", "LG+F+R4", "--initial-model", start],
        ["-m", "LG+R2", "--initial-model", start],
        ["-m", "LG+G4", "--initial-model", start],
        ["-m", "LG+G4", "--initial-model", "LG+G4{0}"],
        ["-m", "LG+G4", "--initial-model", "LG+G4{1,2}"],
    ]:
        with pytest.raises(ValueError, match="--initial-model"):
            fit(*flags)
    for extra, expected in [
        ([], "LG+R4"),
        (["--gamma-shape", "0.8"], "LG+G4{0.8}"),
        (["--substitution-model", "lg"], "LG+G4"),
    ]:
        args = parser.parse_args([*common, "--sequence-engine", "iqtree", *extra])
        assert requested_model(args) == expected

import hashlib
import json
from dataclasses import replace

import numpy as np
import pandas as pd
import pytest
from ete4 import Tree
from scipy.optimize import approx_fprime

from nwkit.cli import main, parser
from nwkit.radte import dated_newick, radte_paths, result_tables
from nwkit.radte_inputs import build_chronology, read_inputs
from nwkit.radte_model import (
    DatingOptimizationError,
    DatingProblem,
    fit_dates,
    laplace_intervals,
    rate_precision,
    solve_problem,
)
from nwkit.radte_uncertainty import bootstrap_intervals, profile_intervals
from nwkit.reconcile import build_reconciliation_table
from nwkit.util import read_tree


def small_chronology(bounds_path=None, gene_text=None, max_age=30):
    gene = Tree(
        gene_text or "((A_1:0.1,B_1:0.1)S1:0.1,(A_2:0.2,B_2:0.2)S2:0.2)D;", parser=1
    )
    species = Tree("(A:10,B:10)AB;", parser=1)
    table = build_reconciliation_table(
        gene, species, {n.name: n.name.split("_")[0] for n in gene.leaves()}
    )
    return build_chronology(gene, species, table, bounds_path, max_age)


def cli_inputs(tmp_path):
    gene = tmp_path / "gene.nwk"
    species = tmp_path / "species.nwk"
    mapping = tmp_path / "mapping.tsv"
    gene.write_text("((A_1:0.1,B_1:0.1)S1:0.1,(A_2:0.2,B_2:0.2)S2:0.2)D;")
    species.write_text("(A:10,B:10)AB;")
    mapping.write_text("leaf_name\tspecies_label\nA_1\tA\nA_2\tA\nB_1\tB\nB_2\tB\n")
    return [
        "--gene-tree",
        str(gene),
        "--species-tree",
        str(species),
        "--species-map-tsv",
        str(mapping),
        "--max-age",
        "30",
    ]


def test_known_duplication_age_and_exact_shared_speciation():
    c = small_chronology()
    fit, problem = fit_dates(c)
    tables = result_tables(c, fit)
    ages = tables["nodes"].set_index("gene_name").estimated_age
    # Six rate observations: three at .01 and three at .02, symmetric in
    # time above/below the shared species event. The optimum root is 20.
    assert ages["D"] == pytest.approx(20, abs=1e-5)
    assert ages["S1"] == ages["S2"] == 10
    assert fit.log_rate_sd == pytest.approx(np.log(2) / 2)
    assert problem.feasible(fit.parameters)
    assert tables["groups"].max_member_age_difference.max() == 0


def test_fixed_rate_variance_changes_profile_width_without_changing_age():
    c = small_chronology(max_age=100)
    small, small_problem = fit_dates(c, rate_sd=0.15)
    large, large_problem = fit_dates(c, rate_sd=0.4)
    np.testing.assert_allclose(small.ages, large.ages)
    assert small_problem.rate_sd == 0.15
    profile_intervals(small, small_problem)
    profile_intervals(large, large_problem)
    group = c.group_by_node[0]
    assert (
        large.interval_upper[group] - large.interval_lower[group]
        > small.interval_upper[group] - small.interval_lower[group]
    )


def test_zero_rate_variance_rejects_incompatible_tree():
    with pytest.raises(ValueError, match="no strict-clock fit"):
        fit_dates(small_chronology(), rate_sd=0)


@pytest.mark.parametrize("rate_sd", [None, 0])
def test_strict_clock_tree_has_no_degenerate_bootstrap_interval(rate_sd):
    c = small_chronology(
        gene_text="((A_1:0.1,B_1:0.1)S1:0.1,(A_2:0.1,B_2:0.1)S2:0.1)D;"
    )
    fit, problem = fit_dates(c, rate_sd=rate_sd)
    assert fit.log_rate_sd == 0
    np.testing.assert_allclose(fit.rates, 0.01, atol=1e-8)
    bootstrap_intervals(fit, problem, replicates=20, rate_sd=rate_sd)
    assert fit.interval_status == "unavailable-strict-clock-limit"
    assert fit.interval_lower is None and fit.interval_upper is None
    assert fit.samples is None


@pytest.mark.parametrize("rho", [0, 0.4, 0.8])
def test_clock_gradient_and_covariance_match_dense_gaussian(rho):
    c = small_chronology()
    problem = DatingProblem(c, rho=rho)
    x = problem.initial_parameters() * 1.1
    _, analytic = problem.value_gradient(x)
    numeric = approx_fprime(x, lambda z: problem.value_gradient(z)[0], 1e-7)
    np.testing.assert_allclose(analytic, numeric, atol=1e-6)
    precision, logdet = rate_precision(c, rho)
    covariance = np.linalg.inv(precision.toarray())
    np.testing.assert_allclose(np.diag(covariance), 1)
    assert np.linalg.slogdet(covariance)[1] == pytest.approx(logdet)
    for i, a in enumerate(c.edges):
        for j, b in enumerate(c.edges):
            ancestors = {a: 0}
            node = a
            while node.up is not None:
                ancestors[node.up] = ancestors[node] + 1
                node = node.up
            node, distance = b, 0
            while node not in ancestors:
                distance += 1
                node = node.up
            assert covariance[i, j] == pytest.approx(
                rho ** (distance + ancestors[node]), abs=1e-10
            )


@pytest.mark.parametrize("rho", [0, 0.4, 0.95])
def test_root_rate_marginalization_matches_dense_covariance(rho):
    c = small_chronology(gene_text="(A_1:0.1,(B_1:0.2,(B_2:0.3,B_3:0.4)D:0.1)S:0.1)R;")
    precision, _ = rate_precision(c, rho)
    problem = DatingProblem(c, rho=rho, omit_root_observations=True)
    observed = [i for i, edge in enumerate(c.edges) if edge.up is not c.gene]
    covariance = np.linalg.inv(precision.toarray())[np.ix_(observed, observed)]
    np.testing.assert_array_equal(problem.observation_indices, observed)
    np.testing.assert_allclose(
        problem.precision.toarray(), np.linalg.inv(covariance), atol=1e-12
    )
    assert problem.logdet == pytest.approx(np.linalg.slogdet(covariance)[1], abs=1e-12)
    x = problem.initial_parameters()
    _, analytic = problem.value_gradient(x)
    step = 1e-5 * np.eye(len(x))
    numeric = np.array(
        [(problem.value(x + dx) - problem.value(x - dx)) / 2e-5 for dx in step]
    )
    np.testing.assert_allclose(analytic, numeric, atol=1e-6)


def test_shared_interval_is_one_variable_and_duplications_track_species_age(tmp_path):
    bounds = tmp_path / "bounds.tsv"
    bounds.write_text("node\tage_min\tage_max\nAB\t8\t12\n")
    c = small_chronology(bounds)
    fit, problem = fit_dates(c)
    nodes = result_tables(c, fit)["nodes"].set_index("gene_name")
    assert nodes.loc["S1", "estimated_age"] == nodes.loc["S2", "estimated_age"]
    assert 8 <= nodes.loc["S1", "estimated_age"] <= 12
    assert nodes.loc["D", "estimated_age"] > nodes.loc["S1", "estimated_age"]
    assert problem.feasible(fit.parameters)
    laplace_intervals(fit, problem)
    # All calibrations are intervals: global time/rate scaling is unidentified.
    assert fit.interval_lower is None


def test_age_transfer_preserves_names_and_ultrametric_output(tmp_path):
    c = small_chronology()
    fit, problem = fit_dates(c)
    output = tmp_path / "dated.nwk"
    output.write_text(dated_newick(c, fit))
    dated = read_tree(str(output), "auto", True, quiet=True)
    assert {n.name for n in dated.traverse()} == {n.name for n in c.gene.traverse()}
    depths = {dated: 0}
    for n in dated.traverse():
        if n.up is not None:
            depths[n] = depths[n.up] + n.dist
    assert np.ptp([depths[n] for n in dated.leaves()]) < 1e-12
    assert dated["S1"].dist == pytest.approx(dated["S2"].dist, abs=1e-12)
    assert all(n.dist > 0 for n in dated.traverse() if n.up is not None)
    assert problem.feasible(fit.parameters)


def test_laplace_and_profile_are_conditional_and_shared():
    c = small_chronology(max_age=100)
    fit, problem = fit_dates(c)
    laplace_intervals(fit, problem)
    assert fit.interval_status == "conditional-profile-curvature"
    root_group = c.group_by_node[0]
    assert (
        fit.interval_lower[root_group]
        < fit.ages[root_group]
        < fit.interval_upper[root_group]
    )
    profile_intervals(fit, problem)
    assert fit.interval_status.startswith("conditional-profile")
    assert (
        fit.interval_lower[root_group]
        < fit.ages[root_group]
        < fit.interval_upper[root_group]
    )


def test_bootstrap_reproducible_and_does_not_change_inputs():
    c = small_chronology(max_age=100)
    original = [n.dist for n in c.edges]
    fit, problem = fit_dates(c)
    bootstrap_intervals(fit, problem, replicates=20, seed=6)
    first = fit.samples.copy()
    bootstrap_intervals(fit, problem, replicates=20, seed=6, workers=2)
    np.testing.assert_array_equal(first, fit.samples)
    assert [n.dist for n in c.edges] == original
    assert fit.interval_status == "conditional-parametric-rate-bootstrap"


def test_parallel_sequence_bootstrap_matches_serial():
    from nwkit.radte_sequence import SequenceLikelihood

    chronology = small_chronology(max_age=100)
    rng = np.random.default_rng(90)
    matrix = np.tile(rng.integers(0, 4, size=480), (4, 1))
    for row in matrix:
        changed = rng.choice(row.size, 68, replace=False)
        row[changed] = rng.integers(0, 4, size=len(changed))
    likelihood = SequenceLikelihood(
        chronology, None, model="hky", matrix=(1 << matrix).astype(np.uint32)
    )
    fit, problem = fit_dates(chronology, likelihood=likelihood, rate_sd=0.4, starts=1)
    bounds, _ = problem.bounds_and_constraint()
    assert bounds.lb[0] == chronology.lower[problem.free[0]] + chronology.min_duration
    assert np.min(chronology.durations(fit.ages)) >= chronology.min_duration
    options = dict(replicates=40, rate_sd=0.4, starts=2, seed=33)
    bootstrap_intervals(fit, problem, **options)
    samples = fit.samples.copy()
    bootstrap_intervals(fit, problem, workers=2, **options)
    np.testing.assert_array_equal(fit.samples, samples)
    assert fit.interval_status == "site-bootstrap"


@pytest.mark.parametrize(
    "invalid", ["negative", "zero", "missing", "nonultrametric", "polytomy"]
)
def test_invalid_tree_lengths_and_topologies_are_rejected(invalid):
    c = small_chronology()
    if invalid in {"negative", "zero", "missing"}:
        c.edges[0].dist = {"negative": -1, "zero": 0, "missing": None}[invalid]
    elif invalid == "nonultrametric":
        c.species["A"].dist = 11
    else:
        c.species.add_child(name="C", dist=10)
    with pytest.raises(ValueError):
        build_chronology(c.gene, c.species, c.events, max_age=30)


def test_shared_ancestor_descendant_cycle_is_rejected():
    c = small_chronology()
    events = c.events.copy()
    events.loc[events.gene_name == "D", "event_type"] = "speciation"
    with pytest.raises(ValueError, match="cycle|zero-duration"):
        build_chronology(c.gene, c.species, events)


@pytest.mark.parametrize(
    "kind", ["missing", "duplicate", "parent", "transfer", "unknown"]
)
def test_invalid_reconciliation_is_rejected(kind):
    c = small_chronology()
    events = c.events.copy()
    if kind == "missing":
        events = events.iloc[:-1]
    elif kind == "duplicate":
        events = pd.concat([events, events.iloc[:1]])
    elif kind == "parent":
        events.loc[1, "parent_gene_clade_id"] = "wrong"
    elif kind == "transfer":
        events.loc[1, "event_type"] = "transfer"
    else:
        events.loc[1, "species_event_id"] = "unknown"
    with pytest.raises(ValueError):
        build_chronology(c.gene, c.species, events, max_age=30)


def test_root_duplication_needs_explicit_max_age():
    with pytest.raises(ValueError, match="max-age"):
        small_chronology(max_age=None)


def test_absolute_scale_ridge_detected_with_only_one_optimizer_start(tmp_path):
    bounds = tmp_path / "bounds.tsv"
    bounds.write_text("node\tage_min\tage_max\nAB\t8\t12\n")
    c = small_chronology(bounds, max_age=100)
    fit, _ = fit_dates(c, starts=1)
    assert "absolute_age_scale_unidentified_within_hard_bounds" in fit.diagnostics
    assert (
        result_tables(c, fit)["nodes"]
        .age_identifiability.eq("absolute-scale-unidentified")
        .all()
    )


def test_infeasible_species_bounds_fail_before_optimization(tmp_path):
    bounds = tmp_path / "bounds.tsv"
    bounds.write_text("node\tage_min\tage_max\nAB\t50\t60\n")
    with pytest.raises(ValueError, match="max-age|Infeasible"):
        small_chronology(bounds)


@pytest.mark.parametrize("token", [False, True])
def test_cli_internal_and_precomputed_events_are_identical(tmp_path, token):
    inputs = cli_inputs(tmp_path)
    direct = str(tmp_path / "direct")
    cached = str(tmp_path / "cached")
    main(
        [
            "radte",
            *inputs,
            "--reconcile",
            "lca",
            "--out-prefix",
            direct,
            "--rooting-token",
            "yes" if token else "no",
        ]
    )
    main(
        [
            "radte",
            *inputs,
            "--reconciliation",
            direct + ".events.tsv",
            "--out-prefix",
            cached,
            "--rooting-token",
            "yes" if token else "no",
        ]
    )
    assert open(direct + ".dated.nwk").read() == open(cached + ".dated.nwk").read()
    assert open(direct + ".dated.nwk").read().startswith("[&R]") is token
    manifest = json.loads(open(direct + ".manifest.json").read())
    assert manifest["method"] == "marginal-lognormal"
    for key, digest in manifest["output_sha256"].items():
        assert (
            hashlib.sha256(open(radte_paths(direct)[key], "rb").read()).hexdigest()
            == digest
        )


def test_nwkit_reconcile_tsv_is_accepted(tmp_path):
    inputs = cli_inputs(tmp_path)
    table = tmp_path / "reconciliation.tsv"
    main(
        [
            "reconcile",
            "--infile",
            inputs[1],
            "--species-tree",
            inputs[3],
            "--species-map-tsv",
            inputs[5],
            "--outfile",
            str(table),
        ]
    )
    args = parser.parse_args(
        [
            "radte",
            *inputs,
            "--reconciliation",
            str(table),
            "--out-prefix",
            str(tmp_path / "dated"),
        ]
    )
    c = read_inputs(args)
    fit, _ = fit_dates(c)
    assert fit.ages[c.group_by_node[0]] * c.scale == pytest.approx(20, abs=1e-5)


def test_notung_and_lca_paths_agree(tmp_path):
    inputs = cli_inputs(tmp_path)
    parsable = tmp_path / "notung.txt"
    parsable.write_text("#D\tDuplication\tL.Bound\tU.Bound\n#D\tD\tAB\tNA\n")
    a = read_inputs(
        parser.parse_args(
            [
                "radte",
                *inputs,
                "--notung-parsable",
                str(parsable),
                "--out-prefix",
                str(tmp_path / "a"),
            ]
        )
    )
    b = read_inputs(
        parser.parse_args(
            [
                "radte",
                *inputs,
                "--reconcile",
                "lca",
                "--out-prefix",
                str(tmp_path / "b"),
            ]
        )
    )
    np.testing.assert_allclose(fit_dates(a)[0].ages, fit_dates(b)[0].ages)


def test_input_output_and_audit_collisions_are_rejected(tmp_path):
    inputs = cli_inputs(tmp_path)
    prefix = str(tmp_path / "run")
    output = tmp_path / "run.dated.nwk"
    output.write_text((tmp_path / "gene.nwk").read_text())
    inputs[1] = str(output)
    with pytest.raises(ValueError, match="overwrite|replace"):
        main(["radte", *inputs, "--reconcile", "lca", "--out-prefix", prefix])
    inputs[1] = str(tmp_path / "gene.nwk")
    with pytest.raises(ValueError):
        main(
            [
                "radte",
                *inputs,
                "--reconcile",
                "lca",
                "--out-prefix",
                prefix,
                "--audit",
                prefix + ".manifest.json",
            ]
        )


def test_transaction_preserves_previous_generation_on_failure(tmp_path, monkeypatch):
    inputs = cli_inputs(tmp_path)
    prefix = str(tmp_path / "run")
    argv = ["radte", *inputs, "--reconcile", "lca", "--out-prefix", prefix]
    audit = tmp_path / "audit.jsonl"
    main([*argv, "--audit", str(audit)])
    record = json.loads(audit.read_text())
    expected = set(radte_paths(prefix).values())
    assert {item["path"] for item in record["planned_outputs"]} == expected
    assert {item["path"] for item in record["outputs"]} == expected
    old = {key: open(path, "rb").read() for key, path in radte_paths(prefix).items()}
    import nwkit.output_transaction as transactions

    original = transactions.replace_output
    calls = 0

    def fail_once(source, target):
        nonlocal calls
        calls += 1
        if calls == 3:
            raise OSError("injected commit failure")
        return original(source, target)

    monkeypatch.setattr(transactions, "replace_output", fail_once)
    with pytest.raises(OSError, match="injected"):
        main(argv)
    assert old == {
        key: open(path, "rb").read() for key, path in radte_paths(prefix).items()
    }


def test_no_successful_optimizer_attempt_is_an_error(monkeypatch):
    from types import SimpleNamespace

    monkeypatch.setattr(
        "nwkit.radte_model.minimize",
        lambda *a, **kw: SimpleNamespace(
            success=False, x=a[1], fun=1, nit=1, message="test failure"
        ),
    )
    with pytest.raises(ValueError, match="no constraints were dropped"):
        fit_dates(small_chronology(), starts=1)


@pytest.mark.parametrize(
    ("objective", "reason"),
    [(1.0, "chronology constraints violated"), (np.inf, "non-finite objective")],
)
def test_successful_optimizer_reports_why_candidate_was_rejected(
    monkeypatch, objective, reason
):
    from scipy.optimize import OptimizeResult

    chronology = small_chronology()
    monkeypatch.setattr(
        "nwkit.radte_model.minimize",
        lambda *a, **kw: OptimizeResult(
            success=True,
            x=np.array([1.0]),
            fun=objective,
            nit=1,
            message="Optimization terminated successfully",
        ),
    )
    with pytest.raises(ValueError, match=reason):
        fit_dates(chronology, starts=1)


def test_duplication_fit_respects_duration_at_fixed_species_boundary():
    species = Tree("(((A:2,B:2)AB:2,C:4)ABC:4,(D:4,E:4)DE:4)ROOT;", parser=1)
    gene = Tree(
        "((((A_1:0.07732,A_2:0.00030)dupA:0.00276,C_1:0.01965)abc:0.00002,"
        "(B_1:2.0194,B_2:0.84652)dupB:0.00007)x:0.00023,"
        "((D_1:0.0181,D_2:0.01418)dupD:1.85745,E_1:0.54255)de:0.00055)g;",
        parser=1,
    )
    events = build_reconciliation_table(
        gene, species, {node.name: node.name.split("_")[0] for node in gene.leaves()}
    )
    chronology = build_chronology(gene, species, events)
    fit, problem = fit_dates(chronology, starts=1)
    durations = problem.constraints @ fit.ages
    assert durations.min() >= chronology.min_duration
    # The bounds already order the two free events on the same lineage.
    # Final validation still checks every parent-child pair.
    assert np.all(problem.free_constraints.getnnz(axis=1) <= 1)
    assert len(durations) == len(chronology.constraint_parent)
    ages = result_tables(chronology, fit)["nodes"].set_index("gene_name").estimated_age
    assert ages["dupB"] == pytest.approx(2 - chronology.scale * chronology.min_duration)
    assert fit.objective == pytest.approx(79.11029667)


def test_age_bounds_can_pin_the_last_free_coordinate():
    species = Tree("((A:2,B:2)AB:2,C:4)ABC;", parser=1)
    gene = Tree("((A_1:1,A_2:1)D:1,C_1:2)R;", parser=1)
    events = build_reconciliation_table(
        gene, species, {node.name: node.name.split("_")[0] for node in gene.leaves()}
    )
    chronology = build_chronology(gene, species, events)
    # The calibration upper limit coincides with the supplied lower limit.
    lower = chronology.lower.copy()
    lower[chronology.upper > lower] = 0.25
    chronology = replace(chronology, lower=lower, min_duration=0.25)
    fit, problem = fit_dates(chronology, starts=1)
    assert fit.ages[problem.free].tolist() == [0.25]
    assert (problem.constraints @ fit.ages).min() == chronology.min_duration


def test_fixed_age_fit_rejects_zero_duration():
    chronology = small_chronology()
    ages = chronology.lower.copy()
    problem = DatingProblem(replace(chronology, lower=ages, upper=ages))
    with pytest.raises(DatingOptimizationError, match="fixed ages violate chronology"):
        solve_problem(problem)


def test_scale_invariance_of_time_and_substitution_units():
    c = small_chronology()
    before, _ = fit_dates(c)
    time_scaled = replace(c, scale=c.scale * 100)
    after, _ = fit_dates(time_scaled)
    np.testing.assert_allclose(before.ages, after.ages)
    np.testing.assert_allclose(before.rates / 100, after.rates)
    for node in c.edges:
        node.dist *= 100
    after, _ = fit_dates(c)
    np.testing.assert_allclose(before.ages, after.ages, atol=1e-6)
    np.testing.assert_allclose(before.rates * 100, after.rates, rtol=1e-6)


def test_profile_endpoints_match_analytic_likelihood_ratio():
    from scipy.stats import chi2

    fit, problem = fit_dates(small_chronology(), rate_sd=0.3)
    original = fit.ages.copy()
    profile_intervals(fit, problem)
    np.testing.assert_array_equal(fit.ages, original)
    group = problem.free[0]
    baseline = problem.value_gradient(fit.parameters)[0]
    for endpoint in (fit.interval_lower[group], fit.interval_upper[group]):
        value = problem.value_gradient(np.array([endpoint]))[0]
        assert 2 * (value - baseline) / 0.3**2 == pytest.approx(
            chi2.ppf(0.95, 1), abs=1e-5
        )


def test_generax_profile_has_feasible_starts_and_verified_endpoints(monkeypatch):
    from pathlib import Path

    from scipy.stats import chi2

    import nwkit.radte_uncertainty as uncertainty

    root = Path(__file__).resolve().parents[1] / "examples/radte/visualization"
    args = parser.parse_args(
        [
            "radte",
            "--generax-nhx",
            str(root / "generax-gene.nhx"),
            "--species-tree",
            str(root / "generax-species.nwk"),
            "--max-age",
            "1000",
            "--out-prefix",
            "unused",
        ]
    )
    chronology = read_inputs(args)
    fit, problem = fit_dates(chronology)
    original = fit.ages.copy()
    baseline = problem.value_gradient(fit.parameters)[0]
    solve = uncertainty.solve_problem
    evaluated = []

    def checked(profile, **kwargs):
        assert kwargs["starts"] == 4
        assert profile.feasible(kwargs["initial_parameters"])
        x, attempts = solve(profile, **kwargs)
        evaluated.append((profile.unpack_ages(x), profile.value_gradient(x)[0]))
        return x, attempts

    monkeypatch.setattr(uncertainty, "solve_problem", checked)
    profile_intervals(fit, problem, starts=4)
    assert fit.interval_status == "conditional-profile"
    np.testing.assert_array_equal(fit.ages, original)
    for group in problem.free:
        assert fit.interval_lower[group] < original[group] < fit.interval_upper[group]
        for endpoint in (fit.interval_lower[group], fit.interval_upper[group]):
            ages, value = min(
                evaluated, key=lambda item: abs(item[0][group] - endpoint)
            )
            assert ages[group] == pytest.approx(endpoint, abs=1e-6)
            delta = len(chronology.edges) * np.log(value / baseline)
            assert delta == pytest.approx(chi2.ppf(0.95, 1), abs=1e-4)


def test_profile_retains_calibration_limited_endpoint():
    fit, problem = fit_dates(small_chronology(max_age=21), rate_sd=0.4)
    profile_intervals(fit, problem)
    group = problem.free[0]
    assert fit.interval_status == "conditional-profile-calibration-limited"
    assert fit.interval_upper[group] == problem.chronology.upper[group]
    assert fit.interval_lower[group] < fit.ages[group]


def test_profile_domain_retains_minimum_age_gap_at_calibration():
    species = Tree("((A:2,B:2)AB:2,C:4)ABC;", parser=1)
    gene = Tree("((A_1:1,A_2:1)D:0.01,C_1:2)R;", parser=1)
    events = build_reconciliation_table(
        gene, species, {node.name: node.name.split("_")[0] for node in gene.leaves()}
    )
    chronology = build_chronology(gene, species, events)
    fit, problem = fit_dates(chronology, rate_sd=0.4)
    profile_intervals(fit, problem)
    assert fit.interval_status == "conditional-profile-calibration-limited"
    assert fit.interval_upper[problem.free[0]] == 0.5 - chronology.min_duration


def test_scalar_restart_respects_updated_bounds_and_minimum_duration():
    from scipy.optimize import linprog

    from nwkit.radte_model import _age_start_vertex

    for max_age, gap in [(30, 1e-10), (35, 1e-10), (35, 0.01)]:
        chronology = replace(small_chronology(max_age=max_age), min_duration=gap)
        problem = DatingProblem(chronology)
        bounds, _ = problem.bounds_and_constraint()
        for direction in [0.5, -1.2, 2.0]:
            reference = linprog(
                [direction],
                A_ub=-problem.free_constraints,
                b_ub=-problem.constraint_lower,
                bounds=list(zip(bounds.lb, bounds.ub, strict=True)),
                method="highs",
            )
            assert reference.success
            actual = _age_start_vertex(problem, bounds, np.array([direction]))
            assert actual == reference.x[0]

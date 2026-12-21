import json
from dataclasses import replace

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import brentq
from scipy.stats import chi2, norm

from nwkit import _kernels
from nwkit.cli import main
from nwkit.radte_model import DatingProblem, fit_dates
from nwkit.radte_rate_slice import rate_slice_intervals
from nwkit.radte_sequence import SequenceLikelihood
from tests.test_radte import cli_inputs, small_chronology
from tests.test_radte_sequence import simulated_alignment, write_alignment


@pytest.mark.parametrize("sequence", [False, True])
def test_rate_slice_matches_full_fixed_length_penalty(sequence, tmp_path):
    c = small_chronology()
    likelihood = None
    if sequence:
        fasta = write_alignment(tmp_path, simulated_alignment(c, sites=1200))
        likelihood = SequenceLikelihood(c, fasta, model="jc69", gamma_categories=1)
    fit, problem = fit_dates(c, likelihood=likelihood, rate_sd=0.25)
    ages = fit.ages.copy()
    rates = fit.rates.copy()
    rate_slice_intervals(fit, problem, level=0.9)
    assert fit.interval_status == "conditional-rate-slice"
    np.testing.assert_array_equal(ages, fit.ages)
    np.testing.assert_array_equal(rates, fit.rates)
    start = np.log(rates) - fit.log_rate_mean
    for endpoint in (fit.interval_lower, fit.interval_upper):
        deviation = start + np.log(c.durations(ages) / c.durations(endpoint))
        assert (deviation @ deviation - start @ start) / 0.25**2 == pytest.approx(
            chi2.ppf(0.9, 1)
        )
        if sequence:
            x = fit.parameters.copy()
            x[0] = endpoint[problem.free[0]]
            x[2:] = deviation
            assert 2 * (problem.value_gradient(x)[0] - fit.objective) == pytest.approx(
                chi2.ppf(0.9, 1)
            )


def test_slices_with_shared_age_and_fixed_neighbors(tmp_path):
    bounds = tmp_path / "bounds.tsv"
    bounds.write_text("node\tage_min\tage_max\nAB\t9.99\t10.01\n")
    c = small_chronology(bounds)
    fit, problem = fit_dates(c, rate_sd=0.3)
    rate_slice_intervals(fit, problem)
    assert fit.interval_status.endswith("domain-limited")
    assert len(problem.free) == 2
    for j in problem.free:
        for endpoint in (fit.interval_lower, fit.interval_upper):
            trial = fit.ages.copy()
            trial[j] = endpoint[j]
            assert c.lower[j] <= trial[j] <= c.upper[j]
            assert (c.durations(trial) > 0).all()
    problem.rho = 0.3
    with pytest.raises(ValueError, match="independent"):
        rate_slice_intervals(fit, problem)
    problem.rho = 0
    fit.log_rate_sd = 0
    rate_slice_intervals(fit, problem)
    assert fit.interval_lower is None and fit.interval_status.startswith("unavailable")


@pytest.mark.parametrize("level", [0.001, 0.5, 0.95, 0.999999])
def test_root_slice_matches_log_duration_quadratic_with_wide_calibration(level):
    c = small_chronology()
    fit, problem = fit_dates(c, rate_sd=0.3)
    (j,) = problem.free
    # Changing an inactive calibration leaves the optimum unchanged. A
    # fixed number of bisections over the full domain fails at this scale.
    c.upper[j] = 1e80
    rate_slice_intervals(fit, problem, level)
    root = c.parent == j
    offset = fit.ages[c.child[root][0]]
    residual = (np.log(fit.rates[root]) - fit.log_rate_mean).mean()
    z = norm.isf((1 - level) / 2)
    width = np.hypot(residual, z * fit.log_rate_sd / np.sqrt(root.sum()))
    expected = offset + (fit.ages[j] - offset) * np.exp(
        residual + np.array([-width, width])
    )
    np.testing.assert_allclose(
        [fit.interval_lower[j], fit.interval_upper[j]], expected, rtol=3e-14
    )


def test_nonmonotone_slice_finds_first_of_three_crossings():
    # A short child edge, one long child edge, and a long incoming edge.
    # Both 1/4 and 1/2 of the way to the parent are inside the slice, but
    # the peak between them is outside.
    neighbors = np.array([1.0, 0.49, 0.0])
    residuals = np.array(
        [-3.1422826001551787, -0.16120454372082343, 4.9179445858859845]
    )
    center = 0.5
    threshold = 4.023

    def objective(x):
        r = residuals + np.log((center - neighbors) / (x - neighbors))
        return r @ r - residuals @ residuals - threshold

    assert objective(0.625) < 0 < objective(0.7)
    assert objective(0.75) < 0 < objective(1 - 1e-10)
    lo, hi = np.array([0.49 + 1e-10]), np.array([1 - 1e-10])
    _kernels.rate_slice_endpoints(
        np.array([0], dtype=np.intp),
        np.array([0, 3], dtype=np.intp),
        neighbors,
        residuals,
        np.array([center]),
        lo,
        hi,
        threshold,
    )
    assert hi[0] == pytest.approx(brentq(objective, 0.625, 0.7), abs=1e-12)


def test_fixed_unrepresented_and_unavailable_slices():
    c = small_chronology()
    fit, problem = fit_dates(c, rate_sd=0.3)
    fixed = replace(c, lower=fit.ages.copy(), upper=fit.ages.copy())
    rate_slice_intervals(fit, DatingProblem(fixed))
    assert fit.interval_status == "fixed-ages"
    np.testing.assert_array_equal(fit.interval_lower, fit.ages)
    np.testing.assert_array_equal(fit.interval_upper, fit.ages)
    # A free species calibration absent from the gene tree has no rate
    # information. Its support reaches both conditional chronology limits.
    extra = replace(
        c,
        groups=[*c.groups, "S:orphan"],
        lower=np.r_[c.lower, 0.4],
        upper=np.r_[c.upper, 2.5],
        constraint_parent=np.r_[c.constraint_parent, problem.free[0]],
        constraint_child=np.r_[c.constraint_child, len(c.groups)],
    )
    fit.ages = np.r_[fit.ages, 0.6]
    problem = DatingProblem(extra)
    rate_slice_intervals(fit, problem)
    assert fit.interval_lower[-1] == 0.4
    assert fit.interval_upper[-1] == fit.ages[problem.free[0]] - c.min_duration
    assert fit.interval_status.endswith("-domain-limited")
    with pytest.raises(ValueError, match="level"):
        rate_slice_intervals(fit, problem, level=1)
    problem.marginal = True
    with pytest.raises(ValueError, match="joint-map"):
        rate_slice_intervals(fit, problem)
    problem.marginal = False
    fit.ages[-1] = 3.0
    with pytest.raises(ValueError, match="chronology"):
        rate_slice_intervals(fit, problem)


@pytest.mark.parametrize("bounded", [False, True])
def test_rate_slice_cli_shared_speciation_duplication_and_tip_outputs(
    tmp_path, bounded
):
    prefix = str(tmp_path / "out")
    args = [
        "radte",
        *cli_inputs(tmp_path),
        "--reconcile",
        "lca",
        "--rate-sd",
        "0.3",
        "--uncertainty",
        "rate-slice",
        "--out-prefix",
        prefix,
    ]
    if bounded:
        path = tmp_path / "bounds.tsv"
        path.write_text("node\tage_min\tage_max\nAB\t9.99\t10.01\n")
        args.extend(["--species-node-bounds-tsv", str(path)])
    main(args)
    table = pd.read_csv(prefix + ".nodes.tsv", sep="\t")
    groups = pd.read_csv(prefix + ".shared-ages.tsv", sep="\t")
    species = pd.read_csv(prefix + ".species.tsv", sep="\t")
    fields = ["interval_lower", "estimated_age", "interval_upper"]
    spec = table[table.event_type == "speciation"]
    assert len(spec) == 2 and len(groups) == 1 and groups.member_count.item() == 2
    shared = spec.iloc[0][fields].astype(float)
    assert (spec[fields] == shared).all().all()
    assert (groups[fields] == shared).all().all()
    assert (species[species.node == "AB"][fields] == shared).all().all()
    if bounded:
        assert 9.99 <= shared.interval_lower < shared.interval_upper <= 10.01
    else:
        assert (shared == 10).all()
    assert (table[table.event_type == "leaf"][fields] == 0).all().all()
    root = table[table.event_type == "duplication"].iloc[0]
    assert root.interval_lower < root.estimated_age < root.interval_upper
    assert json.loads((tmp_path / "out.manifest.json").read_text())[
        "uncertainty"
    ].startswith("conditional-rate-slice")


@pytest.mark.parametrize(
    "option", [["--inference", "marginal"], ["--rate-correlation", "0.5"]]
)
def test_invalid_rate_slice_fails_before_reading_alignment(tmp_path, option):
    with pytest.raises(ValueError, match="requires independent"):
        main(
            [
                "radte",
                *cli_inputs(tmp_path),
                "--reconcile",
                "lca",
                "--uncertainty",
                "rate-slice",
                "--alignment",
                str(tmp_path / "missing.fa"),
                "--out-prefix",
                str(tmp_path / "out"),
                *option,
            ]
        )
    assert not list(tmp_path.glob("out.*"))

import numpy as np
import pytest
from scipy.stats import chi2

from nwkit.radte_model import fit_dates
from nwkit.radte_rate_slice import rate_slice_intervals
from nwkit.radte_sequence import SequenceLikelihood
from tests.test_radte import small_chronology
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

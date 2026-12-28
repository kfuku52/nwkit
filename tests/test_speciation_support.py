import io
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from nwkit.regress import fit_reconciled_pgls
from nwkit.speciation_support import diagnose_rsc_support
from tests.test_regress import _predictor_table, _response_row


def _genes(*values):
    return pd.DataFrame([_response_row(i, y) for i, y in enumerate(values, 1)])


def _support(genes, species, **kwargs):
    return diagnose_rsc_support(genes, species, "expression", "body_size", **kwargs)


def _fit(genes, species):
    return fit_reconciled_pgls(
        genes,
        species,
        ["expression"],
        ["body_size"],
        regression_estimand="event-average",
        model="replicate-reml",
    ).iloc[0]


def test_average_paralogs_and_omit_the_whole_split_matches_nwkit():
    species = _predictor_table([1, -3, 0, 2])
    base = _genes(5, 6, 99, 4)
    extra = pd.DataFrame(
        [_response_row(2, y, gene_index=i) for i, y in enumerate([3, 9, 6], 2)]
    )
    genes = pd.concat([base, extra], ignore_index=True)
    genes["contrast_variance"] = [2, 1, 9, 8, 3, 7, 5]
    result = _support(genes, species).iloc[0]
    assert result.n_gene_contrasts == 7
    assert result.n_species_events == 4
    assert result.n_contributing_events == 3
    assert result.contributing_event_ids == ["event1", "event2", "event4"]
    assert result.max_share_event_id == "event2"
    assert result.max_design_share == pytest.approx(9 / 14)
    assert result.effective_design_events == pytest.approx(14**2 / (1 + 81 + 16))
    assert result.coefficient == pytest.approx(-5 / 14)
    assert result.coefficient_without_max == pytest.approx(13 / 5)
    assert result.coefficient_change == pytest.approx(13 / 5 + 5 / 14)
    pd.testing.assert_series_equal(
        result.drop("n_gene_contrasts"),
        _support(base, species).iloc[0].drop("n_gene_contrasts"),
    )
    retained = genes[genes.species_event_id != "event2"]
    assert result.coefficient == pytest.approx(
        _fit(genes, species).coefficient, rel=1e-12
    )
    assert result.coefficient_without_max == pytest.approx(
        _fit(retained, species).coefficient, rel=1e-12
    )


def test_one_contributing_event_among_57_despite_no_small_sample_warning():
    genes = _genes(*range(1, 58))
    species = _predictor_table([0] * 56 + [-3])
    result = _support(genes, species).iloc[0]
    fit = _fit(genes, species)
    assert fit.small_sample_warning == "no"
    assert result.n_species_events == 57
    assert result.status == "single-contributing-event"
    assert result.n_contributing_events == 1
    assert result.max_share_event_id == "event57"
    assert result.max_design_share == result.effective_design_events == 1
    assert result.coefficient == -19
    assert result.coefficient == pytest.approx(fit.coefficient, rel=1e-12)
    assert pd.isna(result.coefficient_without_max)
    assert pd.isna(result.coefficient_change)


def test_all_zero_predictor_has_no_design_or_coefficient():
    result = _support(_genes(1, 2), _predictor_table([0, -0.0])).iloc[0]
    assert result.status == "no-variation"
    assert result.n_contributing_events == 0
    assert result.contributing_event_ids == []
    undefined = [
        "max_share_event_id",
        "max_design_share",
        "effective_design_events",
        "coefficient",
        "coefficient_without_max",
        "coefficient_change",
    ]
    assert result[undefined].isna().all()


def test_constant_nonzero_design_and_zero_response_still_have_support():
    result = _support(_genes(0, 0).iloc[::-1], _predictor_table([2, 2])).iloc[0]
    assert result.n_contributing_events == result.effective_design_events == 2
    assert result.max_share_event_id == "event1"
    assert result.max_design_share == 0.5
    assert (
        result.coefficient
        == result.coefficient_without_max
        == result.coefficient_change
        == 0
    )


@pytest.mark.parametrize("scale", [1e-200, -1e200])
def test_change_of_predictor_units_preserves_support(scale):
    result = _support(_genes(4, 7), _predictor_table([scale, -2 * scale])).iloc[0]
    assert result.n_contributing_events == 2
    assert result.max_design_share == pytest.approx(4 / 5)
    assert result.effective_design_events == pytest.approx(25 / 17)
    assert result.coefficient * scale == pytest.approx(-2)
    assert result.coefficient_without_max * scale == pytest.approx(4)
    assert result.coefficient_change * scale == pytest.approx(6)


def test_eligibility_coverage_and_tree_boundaries():
    genes = _genes(4, 7, 100)
    genes.loc[1, "coverage_status"] = "partial"
    genes.loc[2, ["eligible", "coverage_status"]] = ["no", "not-applicable"]
    species = _predictor_table([1, -2])
    both = pd.concat([genes, _genes(-3).assign(tree_id="OG2")])
    complete = _support(both, species)
    assert complete.tree_id.tolist() == ["OG1", "OG2"]
    assert complete.coverage_policy.tolist() == ["complete", "complete"]
    assert complete.coefficient.tolist() == [4, -3]
    any_coverage = _support(both, species, coverage_policy="any")
    assert any_coverage.coverage_policy.tolist() == ["any", "any"]
    assert any_coverage.coefficient.tolist() == [-2, -3]
    with pytest.raises(ValueError, match="no rows"):
        _support(genes.iloc[1:], species)
    with pytest.raises(ValueError, match="coverage_policy"):
        _support(genes, species, coverage_policy="unknown")


def test_paired_child_swap_and_unselected_traits_preserve_the_signed_fit():
    genes = _genes(4, 7)
    species = _predictor_table([1, -2])
    expected = _support(genes, species)
    genes.loc[1, "species_numerator_event_id"] = "den2"
    genes.loc[1, "species_denominator_event_id"] = "num2"
    genes.loc[1, "raw_contrast"] = -7
    species.loc[1, "numerator_clade_id"] = "den2"
    species.loc[1, "denominator_clade_id"] = "num2"
    species.loc[1, "raw_contrast"] = 2
    genes = pd.concat([genes, genes.assign(trait="other_y", raw_contrast=0)])
    species = pd.concat([species, species.assign(trait="other_x", raw_contrast=0)])
    pd.testing.assert_frame_equal(_support(genes, species), expected)


@pytest.mark.parametrize(
    "fault, message",
    [
        ("gene-copy", "duplicated"),
        ("predictor-copy", "duplicated"),
        ("missing", "lacks selected predictor"),
        ("taxa", "taxa disagree"),
        ("swapped", "orientation"),
        ("tree", "one tree_id"),
        ("nonfinite", "finite"),
        ("sampling", "exact predictors"),
    ],
)
def test_invalid_inputs_are_rejected(fault, message):
    genes = _genes(1, 2)
    species = _predictor_table([3, 0])
    if fault == "gene-copy":
        genes = pd.concat([genes, genes])
    elif fault == "predictor-copy":
        species = pd.concat([species, species])
    elif fault == "missing":
        species = species.iloc[:1]
    elif fault == "taxa":
        genes.loc[1, "species_event_taxa"] = "wrong"
    elif fault == "swapped":
        species.loc[1, ["numerator_clade_id", "denominator_clade_id"]] = [
            "den2",
            "num2",
        ]
    elif fault == "tree":
        species.loc[1, "tree_id"] = "other"
    elif fault == "nonfinite":
        species["raw_contrast"] = [3, float("inf")]
    elif fault == "sampling":
        species["sampling_variance"] = 0.1
    with pytest.raises(ValueError, match=message):
        _support(genes, species)


def test_offline_tool_preserves_tiny_decimal_when_max_share_rounds_to_one(tmp_path):
    genes = tmp_path / "gene.tsv"
    species = tmp_path / "species.tsv"
    _genes("2", "-0.00000000000000000003").to_csv(genes, sep="\t", index=False)
    _predictor_table(["1", "0.00000000000000000001"]).to_csv(
        species, sep="\t", index=False
    )
    command = [
        sys.executable,
        str(Path(__file__).parents[1] / "tools/diagnose_rsc_support.py"),
        "--response-contrasts",
        str(genes),
        "--predictor-contrasts",
        str(species),
        "--responses",
        "expression",
        "--predictors",
        "body_size",
    ]
    run = subprocess.run(
        command, cwd=tmp_path, text=True, capture_output=True, check=True
    )
    result = pd.read_csv(io.StringIO(run.stdout), sep="\t").iloc[0]
    assert result.status == "multiple-contributing-events"
    assert json.loads(result.contributing_event_ids) == ["event1", "event2"]
    assert result.max_design_share == 1
    assert result.coefficient_without_max == pytest.approx(-3)
    assert result.coefficient_change == pytest.approx(-5)
    command[-1] = "body_size,other"
    error = subprocess.run(command, cwd=tmp_path, text=True, capture_output=True)
    assert error.returncode == 2 and not error.stdout
    assert "exactly one" in error.stderr and "Traceback" not in error.stderr

"""Exercise matched coverage through the real regress parser, pipeline and bundle."""

import pandas as pd
import pytest

from nwkit.cli import main
from nwkit.regress import fit_reconciled_pgls
from nwkit.speciation_support import rsc_design_rows
from tests.test_rsc_matched import GENES, SPECIES, X, Y, _tables


def _raw(tmp_path, x=X, y=Y):
    expression = tmp_path / "y.tsv"
    traits = tmp_path / "x.tsv"
    pd.DataFrame({"leaf_name": list(y), "y": list(y.values())}).to_csv(
        expression, sep="\t", index=False
    )
    pd.DataFrame({"leaf_name": list(x), "x": list(x.values())}).to_csv(
        traits, sep="\t", index=False
    )
    return [
        "regress",
        "--gene-tree",
        GENES,
        "--species-tree",
        SPECIES,
        "--species-regex",
        "^([A-E])",
        "--tree-id",
        "family",
        "--expression",
        str(expression),
        "--species-traits",
        str(traits),
        "--responses",
        "y",
        "--predictors",
        "x",
        "--speciation-coverage",
        "matched",
    ]


def _read(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


@pytest.mark.parametrize("model", ["hierarchical", "replicate-reml"])
def test_cli_matches_python_and_keeps_full_species_table(tmp_path, model):
    args = _raw(tmp_path) + ["--reconciled-model", model]
    main(args + ["--out-prefix", str(tmp_path / "fit")])
    genes, species, options = _tables()
    expected = fit_reconciled_pgls(
        genes, species, ["y"], ["x"], model=model, **options
    ).iloc[0]
    actual = _read(tmp_path / "fit.regression.tsv").iloc[0]
    assert actual.coverage_policy == "matched"
    assert actual.estimand == "event-average"
    assert actual.n_gene_contrasts == "6" and actual.n_species_events == "3"
    for field in ("coefficient", "standard_error", "p_value", "evolutionary_rate"):
        assert float(actual[field]) == pytest.approx(expected[field])
    assert float(actual.coefficient) == pytest.approx(79 / 122.5)
    assert not (tmp_path / "fit.sensitivity.tsv").exists()
    gene_path = tmp_path / "fit.gene-contrasts.tsv"
    species_path = tmp_path / "fit.species-contrasts.tsv"
    full = _read(species_path)
    assert set(full.branch_clade_id) == set(species.branch_clade_id)
    rows = rsc_design_rows(_read(gene_path), full, "y", "x", **options)
    assert sorted(rows.x) == pytest.approx([-7, -4, 2, 4, 4, 12])
    with pytest.raises(ValueError, match="MatchedPredictor"):
        main(
            [
                "regress",
                "--response-contrasts",
                str(gene_path),
                "--predictor-contrasts",
                str(species_path),
                "--responses",
                "y",
                "--predictors",
                "x",
                "--speciation-coverage",
                "matched",
            ]
        )


def test_matched_cli_preserves_single_lineage_warning(tmp_path):
    args = _raw(tmp_path, dict(A=6, B=0, C=0, D=0, E=0))
    with pytest.warns(RuntimeWarning, match="one lineage.*REML.*unidentified"):
        main(args + ["--outfile", str(tmp_path / "fit.tsv")])
    assert _read(tmp_path / "fit.tsv").lineage_random_slope.iat[0] == "yes"


@pytest.mark.parametrize(
    "extra, message",
    [
        (["--predictors", "x,z"], "exact continuous"),
        (["--categorical-predictors", "x"], "exact continuous"),
        (["--ordered-predictors", "x=1|2"], "exact continuous"),
        (["--predictor-biological-id", "sample"], "exact continuous"),
        (["--predictor-within-variance", "known-se"], "exact continuous"),
        (["--response-family", "y=poisson"], "Gaussian"),
        (["--gene-evolution-model", "kappa"], "fixed gene"),
        (["--species-evolution-model", "kappa"], "Brownian"),
        (["--species-branch-length", "unit"], "original"),
        (["--regression-estimand", "common"], "event-average"),
        (["--reconciled-model", "cluster-hc1"], "event-average"),
        (["--lineage-leave-one-out", "yes"], "sensitivity"),
    ],
)
def test_unsupported_modes_fail_without_writing(tmp_path, extra, message):
    args = _raw(tmp_path, y={k: abs(v) for k, v in Y.items()})
    with pytest.raises(ValueError, match=message):
        main(args + extra + ["--out-prefix", str(tmp_path / "fit")])
    assert not list(tmp_path.glob("fit*.tsv"))


def test_matched_raw_known_response_se_replays_with_covariance(tmp_path):
    args = _raw(tmp_path)
    path = tmp_path / "y.tsv"
    _read(path).assign(y_se=0.25).to_csv(path, sep="\t", index=False)
    main(
        args
        + [
            "--response-within-variance",
            "known-se",
            "--reconciled-model",
            "replicate-reml",
            "--out-prefix",
            str(tmp_path / "known"),
        ]
    )
    genes = _read(tmp_path / "known.gene-contrasts.tsv")
    species = _read(tmp_path / "known.species-contrasts.tsv")
    covariance = _read(tmp_path / "known.response-sampling-covariance.tsv")
    _, _, options = _tables()
    replay = fit_reconciled_pgls(
        genes,
        species,
        ["y"],
        ["x"],
        model="replicate-reml",
        response_sampling_covariance=covariance,
        **options,
    ).iloc[0]
    actual = _read(tmp_path / "known.regression.tsv").iloc[0]
    assert float(actual.coefficient) == pytest.approx(79 / 122.5)
    assert float(actual.standard_error) == pytest.approx(replay.standard_error)


def test_matched_rejects_multivariate_tip_fit(tmp_path):
    args = _raw(tmp_path)
    path = tmp_path / "y.tsv"
    _read(path).assign(z=range(len(Y))).to_csv(path, sep="\t", index=False)
    with pytest.raises(ValueError, match="univariate Gaussian"):
        main(args + ["--responses", "y,z", "--multivariate-responses", "yes"])


def test_any_keeps_full_predictor_on_partial_rows(tmp_path):
    args = _raw(tmp_path)
    args[-1] = "any"
    main(args + ["--outfile", str(tmp_path / "fit.tsv")])
    genes, species, _ = _tables()
    expected = fit_reconciled_pgls(
        genes, species, ["y"], ["x"], coverage_policy="any"
    ).iloc[0]
    actual = _read(tmp_path / "fit.tsv").iloc[0]
    assert actual.coverage_policy == "any"
    assert float(actual.coefficient) == pytest.approx(expected.coefficient)
    assert float(actual.standard_error) == pytest.approx(expected.standard_error)
    assert float(actual.coefficient) != pytest.approx(79 / 122.5)

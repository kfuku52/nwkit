"""Validate reproducibility and contents of built NWKIT distributions."""

import hashlib
import subprocess
import sys
import sysconfig
import tarfile
import zipfile
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT))
from nwkit import __version__  # noqa: E402


def _wheel(directory: Path) -> Path:
    wheels = list(directory.glob(f"nwkit-{__version__}-*.whl"))
    if len(wheels) != 1 or wheels[0].name.endswith("-any.whl"):
        raise RuntimeError(f"Expected one platform wheel in {directory}, got {wheels}")
    return wheels[0]


def _same_contents(first: Path, second: Path) -> bool:
    with first.open("rb") as left, second.open("rb") as right:
        while chunk := left.read(1024 * 1024):
            if chunk != right.read(len(chunk)):
                return False
        return not right.read(1)


def _bioconda_recipe(sdist: Path) -> str:
    """Bind the recipe to the exact normalized release asset."""
    template = PROJECT_ROOT / "packaging" / "bioconda" / "meta.yaml.in"
    digest = hashlib.sha256()
    with sdist.open("rb") as source:
        while chunk := source.read(1024 * 1024):
            digest.update(chunk)
    return (
        template.read_text(encoding="utf-8")
        .replace("@VERSION@", __version__)
        .replace("@SHA256@", digest.hexdigest())
    )


def main() -> int:
    direct_wheel = _wheel(PROJECT_ROOT / "direct-dist")
    wheel = _wheel(PROJECT_ROOT / "dist")
    if direct_wheel.name != wheel.name:
        raise RuntimeError("Direct and sdist-built wheel tags differ.")
    direct_sdist = PROJECT_ROOT / "direct-dist" / f"nwkit-{__version__}.tar.gz"
    sdist = PROJECT_ROOT / "dist" / f"nwkit-{__version__}.tar.gz"
    for artifact in (direct_wheel, wheel, direct_sdist, sdist):
        if not artifact.is_file():
            raise FileNotFoundError(f"Expected distribution was not built: {artifact}")
    if not _same_contents(direct_wheel, wheel):
        raise RuntimeError("Direct and sdist-built wheels are not byte-for-byte equal.")
    if not _same_contents(direct_sdist, sdist):
        raise RuntimeError(
            "Independent source distributions are not byte-for-byte equal."
        )

    required_wheel = {
        "nwkit/__init__.py",
        "nwkit/contrast.py",
        "nwkit/evolution.py",
        "nwkit/gaussian.py",
        "nwkit/image_metadata.py",
        "nwkit/measurement_error.py",
        "nwkit/model_matrix.py",
        "nwkit/multivariate_pgls.py",
        "nwkit/ordinary_regression.py",
        "nwkit/regress.py",
        "nwkit/regression_pipeline.py",
        "nwkit/phylogenetic_glmm.py",
        "nwkit/reconcile.py",
        "nwkit/replicates.py",
        "nwkit/root.py",
        "nwkit/root_compare.py",
        "nwkit/root_evaluation.py",
        "nwkit/sparse_laplace.py",
        "nwkit/data_tree/apgiv.nwk",
        "nwkit/data_tree/apgv.nwk",
        "nwkit/data_model/lg.txt",
        "nwkit/data_iqtree/worker.cpp",
        "nwkit/data_angiocal/v1.0.tsv",
        "nwkit/data_angiocal/README.md",
        "nwkit/data_schema/reconciliation_document.schema.json",
        "nwkit/data_schema/reconciliation_view.schema.json",
        "nwkit/data_schema/reconciliation_comparison.schema.json",
    }
    required_wheel.update(
        path.relative_to(PROJECT_ROOT).as_posix()
        for path in (PROJECT_ROOT / "nwkit").glob("*.py")
    )
    forbidden_names = {
        "nwkit/_mad.py",
        "nwkit/ordinary_pgls.py",
        "nwkit/pgls.py",
        "nwkit/pgls_pipeline.py",
        "THIRD_PARTY_NOTICES",
    }
    with zipfile.ZipFile(wheel) as archive:
        members = set(archive.namelist())
    suffix = sysconfig.get_config_var("EXT_SUFFIX")
    extensions = {"nwkit/" + name + suffix for name in ("_kernels", "_sequence")}
    if not any(name.endswith(".dist-info/licenses/LICENSE.aioi") for name in members):
        raise RuntimeError("Wheel is missing the aioi license.")
    missing = (required_wheel | extensions) - members
    if missing:
        raise RuntimeError(f"Wheel is missing required members: {sorted(missing)}")
    if any(
        Path(member).name in {"iqtree3", "iqtree3.exe", "nwkit-iqtree-worker"}
        or Path(member).name.startswith("libiqtree.")
        for member in members
    ):
        raise RuntimeError(
            "NWKIT wheels must not bundle IQ-TREE binaries or libraries."
        )
    if any(
        member in forbidden_names or member.endswith("/THIRD_PARTY_NOTICES")
        for member in members
    ):
        raise RuntimeError(f"Wheel contains a forbidden member: {wheel}")

    with tarfile.open(sdist, "r:gz") as archive:
        sdist_members = set(archive.getnames())
    if any(
        name.endswith((".so", ".pyd", "/_kernels.c", "/_sequence.cpp"))
        for name in sdist_members
    ):
        raise RuntimeError(
            "Source distribution contains a compiled or generated extension."
        )
    if any(
        "__pycache__" in member.split("/") or member.endswith((".pyc", ".pyo"))
        for member in sdist_members
    ):
        raise RuntimeError(
            "Source distribution contains Python bytecode or cache directories."
        )
    required_docs = {
        "/" + path.relative_to(PROJECT_ROOT).as_posix()
        for path in (PROJECT_ROOT / "docs").rglob("*.md")
    }
    required_sdist = {"/" + member for member in required_wheel} | required_docs
    required_sdist.update(
        "/" + path.relative_to(PROJECT_ROOT).as_posix()
        for name in ("mul-locus", "mul-msc")
        for path in (PROJECT_ROOT / "examples" / name).rglob("*")
        if path.is_file() and path.suffix in {".py", ".md"}
    )
    required_sdist.update(
        {
            "/nwkit/_kernels.pyx",
            "/nwkit/_sequence.pyx",
            "/nwkit/site_pruning.hpp",
            "/nwkit/sequence_workers.hpp",
            "/LICENSE.aioi",
            "/packaging/bioconda/meta.yaml.in",
            "/docs/guides/BRANCH_GAUSSIAN.md",
            "/examples/reconciliation/toy.json",
            "/examples/reconciliation/toy.recphyloxml",
            "/examples/branch_gaussian/mixed_process.py",
            "/examples/branch_gaussian/README.md",
            "/examples/branch_gaussian/tree.nwk",
            "/examples/branch_gaussian/traits.tsv",
            "/examples/branch_gaussian/branch_models.tsv",
            "/examples/branch_gaussian/branch_regimes.tsv",
            "/examples/branch_gaussian/regime_models.tsv",
            "/examples/branch_gaussian/fit/README.md",
            "/examples/branch_gaussian/fit/render.py",
            "/examples/branch_gaussian/fit/fit.tsv",
            "/examples/branch_gaussian/fit/tree.nwk",
            "/examples/branch_gaussian/fit/traits.tsv",
            "/examples/branch_gaussian/fit/branch_regimes.tsv",
            "/examples/branch_gaussian/fit/regime_models.tsv",
            "/examples/branch_gaussian/fit/output/fitted.png",
            "/examples/branch_gaussian/plot/README.md",
            "/examples/branch_gaussian/plot/render.py",
            "/examples/branch_gaussian/plot/tree.nwk",
            "/examples/branch_gaussian/plot/traits.tsv",
            "/examples/branch_gaussian/plot/branch_regimes.tsv",
            "/examples/branch_gaussian/plot/regime_models.tsv",
            "/examples/branch_gaussian/plot/output/posterior.png",
            "/examples/branch_gaussian/plot/output/prior.png",
            "/docs/guides/DTT.md",
            "/examples/dtt/README.md",
            "/examples/dtt/tree.nwk",
            "/examples/dtt/traits.tsv",
            "/examples/dtt/reference.R",
            "/examples/dtt/dtt.png",
            "/examples/dtt/heatmap.png",
            "/docs/guides/ASR.md",
            "/docs/guides/ASR_INDIVIDUALS.md",
            "/docs/guides/STOCHASTIC_MAPS.md",
            "/examples/stochastic_maps/README.md",
            "/examples/stochastic_maps/tree.nwk",
            "/examples/stochastic_maps/traits.tsv",
            "/examples/stochastic_maps/probabilities.png",
            "/examples/individual_asr/README.md",
            "/examples/individual_asr/tree.nwk",
            "/examples/individual_asr/individuals.tsv",
            "/examples/individual_asr/reference.R",
            "/docs/guides/SHIFT.md",
            "/docs/guides/NATIVE_SHIFT.md",
            "/docs/validation/NATIVE_SHIFT_VALIDATION.md",
            "/docs/validation/NATIVE_SHIFT_SCALING.md",
            "/reviews/native-optimization-2026-09-11/REPORT.md",
            "/reviews/native-optimization-2026-09-11/run_benchmarks.py",
            "/reviews/native-optimization-2026-09-11/final-measurements/equivalence.json",
            "/reviews/native-optimization-2026-09-11/final-measurements/manifest.json",
            "/tools/benchmark_native_screen.py",
            "/docs/validation/SHIFT_VALIDATION.md",
            "/docs/validation/SHIFT_JOINT.md",
            "/docs/validation/SHIFT_PBIC.md",
            "/docs/validation/SHIFT_ALPHA.md",
            "/docs/validation/SHIFT_CALIBRATION.md",
            "/docs/validation/SHIFT_RESPONSE_VALIDATION.md",
            "/docs/validation/SHIFT_CALIBRATION_DECISION.md",
            "/reviews/shift-calibration-final-protocol.md",
            "/tools/shift_confidence_calibration.py",
            "/tools/verify_shift_confidence_calibration.py",
            "/tools/shift_continuous_reference.py",
            "/tools/verify_shift_null_contract.py",
            "/examples/shift/confidence-development/audit.json",
            "/examples/shift/confidence-development/records.jsonl.gz",
            "/examples/shift/null-contract-validation/records.jsonl.gz",
            "/examples/shift/null-contract-b999/records.jsonl.gz",
            "/reviews/shift-calibration-review.md",
            "/tools/shift_calibration_audit.py",
            "/tools/diagnose_shift_known_error.py",
            "/tools/verify_shift_known_error.py",
            "/tools/shift_known_error_envelope.py",
            "/tools/shift_variance_tail.py",
            "/examples/shift/known-error-diagnostic/protocol.json",
            "/examples/shift/known-error-diagnostic/summary.json",
            "/examples/shift/known-error-diagnostic/audit.json",
            "/examples/shift/known-error-diagnostic/records.jsonl.gz",
            "/tools/stress_shift_calibration.py",
            "/tools/verify_shift_stress.py",
            "/examples/shift/calibration-envelope-stress/audit.json",
            "/examples/shift/calibration-envelope/audit.json",
            "/examples/shift/calibration-envelope/records.jsonl.gz",
            "/examples/shift/calibration-envelope-stress/summary.json",
            "/examples/shift/calibration-weak-null/audit.json",
            "/examples/shift/calibration-weak-null/records.jsonl.gz",
            "/examples/shift/calibration-validation/protocol.json",
            "/examples/shift/calibration-validation/summary.json",
            "/examples/shift/calibration-validation/records.jsonl.gz",
            "/tools/validate_shift_calibration.py",
            "/tools/verify_shift_calibration.py",
            "/examples/shift/calibration-validation/audit.json",
            "/examples/shift/alpha-validation/protocol.json",
            "/examples/shift/alpha-validation/audit.json",
            "/examples/shift/alpha-validation/summary.json",
            "/examples/shift/alpha-validation/paired.json",
            "/examples/shift/alpha-validation/records.jsonl.gz",
            "/examples/shift/alpha-validation/candidate-ledger.jsonl.gz",
            "/examples/shift/alpha-validation/report.html",
            "/tools/validate_shift_alpha.py",
            "/tools/shift_alpha_backend.R",
            "/tools/shift_alpha_audit.py",
            "/tools/summarize_shift_alpha.py",
            "/examples/shift/pbic-correction/before.csv",
            "/examples/shift/pbic-correction/after.csv",
            "/examples/shift/pbic-correction/backend-provenance.json",
            "/examples/shift/joint-validation-pbic-fixed/records.json",
            "/examples/shift/joint-validation-pbic-fixed/candidates.json",
            "/examples/shift/joint-validation-pbic-fixed/backend-provenance.json",
            "/tools/shift_joint_candidates.py",
            "/tools/shift_joint_backend.py",
            "/tools/validate_shift_joint.py",
            "/tools/validate_shift_joint_pilot.py",
            "/tools/summarize_shift_joint.py",
            "/examples/shift/joint-validation/records.json",
            "/examples/shift/joint-validation/candidates.json",
            "/examples/shift/joint-validation/inputs.json",
            "/examples/shift/joint-validation/models.json",
            "/examples/shift/joint-validation/source-snapshot.json",
            "/tools/shift_simulation_audit.py",
            "/tools/shift_simulation_cases.py",
            "/tools/validate_shift_simulations.py",
            "/tools/summarize_shift_validation.py",
            "/examples/shift/validation/records.json",
            "/examples/shift/validation/inputs.json",
            "/examples/shift/validation/cell-summary.json",
            "/examples/shift/validation/source-snapshot.json",
            "/examples/shift/validation-16tip/records.json",
            "/examples/shift/validation-16tip/inputs.json",
            "/examples/shift/validation-16tip/cell-summary.json",
            "/docs/guides/SIGNAL.md",
            "/docs/guides/PCA.md",
            "/examples/pca/README.md",
            "/examples/pca/tree.nwk",
            "/examples/pca/traits.tsv",
            "/examples/pca/morphospace.png",
            "/examples/signal/tree.nwk",
            "/examples/signal/traits.tsv",
            "/examples/signal/README.md",
            "/examples/shift/tree.nwk",
            "/examples/shift/traits.tsv",
            "/examples/shift/traits-with-se.tsv",
            "/docs/guides/THRESHOLD_DIAGNOSTICS.md",
            "/examples/threshold/README.md",
            "/examples/threshold/diagnostic-pilot.json",
            "/examples/threshold/diagnostic-pilot-longer.json",
            "/tests/data/threshold_diagnostics.json",
            "/tests/data/threshold_diagnostic_draws.npz",
            "/tests/threshold_posterior_support.py",
            "/tools/validate_threshold_asr.py",
            "/tools/validate_threshold_diagnostics.py",
            "/docs/guides/RADTE.md",
            "/docs/guides/IQTREE_LIBRARY.md",
            "/docs/guides/RADTE_MATH.md",
            "/docs/validation/RADTE_VALIDATION.md",
            "/examples/radte/gene.nwk",
            "/examples/radte/species.nwk",
            "/examples/radte/species-map.tsv",
            "/examples/radte/README.md",
            "/docs/validation/ASR_PERFORMANCE.md",
            "/CHANGELOG.md",
            "/docs/guides/CLI_TSV_CONVENTIONS.md",
            "/DEVELOPMENT.md",
            "/docs/guides/PHYLOGENETIC_REGRESSION.md",
            "/docs/validation/REGRESSION_CALIBRATION.md",
            "/examples/regression_calibration/README.md",
            "/tools/validate_regression_calibration.py",
            "/tests/test_regression_calibration.py",
            "/docs/guides/REGRESSION_SELECTION.md",
            "/examples/regression_selection/data.tsv",
            "/examples/regression_selection/tree.nwk",
            "/examples/regression_selection/folds.tsv",
            "/examples/regression_selection/predictors.txt",
            "/docs/guides/RECONCILED_SPECIATION_CONTRAST_MATH.md",
            "/RELEASING.md",
            "/constraints-dev.txt",
            "/examples/asr_figure/tree.nwk",
            "/examples/asr_figure/traits.tsv",
            "/examples/asr_figure/regimes.tsv",
            "/examples/asr_figure/parameters.tsv",
            "/examples/asr_figure/README.md",
            "/setup.py",
            "/tests/test_properties.py",
            "/tests/test_measurement_error.py",
            "/tests/test_distribution_reproducibility.py",
            "/tests/test_cli_contracts.py",
            "/tests/test_numerical_invariance.py",
            "/tests/test_output_transaction.py",
            "/tools/check_dist.py",
            "/tools/normalize_sdist.py",
            "/tools/complexity_baseline.json",
            "/tools/benchmark.py",
        }
    )
    root = sdist.name.removesuffix(".tar.gz")
    missing = sorted(
        path for path in required_sdist if root + path not in sdist_members
    )
    if missing:
        raise RuntimeError(
            f"Source distribution is missing required members: {missing}"
        )
    forbidden_sdist_suffixes = tuple(
        "/{}".format(name) for name in sorted(forbidden_names)
    )
    if any(member.endswith(forbidden_sdist_suffixes) for member in sdist_members):
        raise RuntimeError("Source distribution contains a forbidden member.")

    subprocess.run(
        [sys.executable, "-m", "twine", "check", str(wheel), str(sdist)],
        check=True,
    )
    subprocess.run(["check-wheel-contents", str(wheel)], check=True)
    sdist.with_name("nwkit-bioconda.yaml").write_text(
        _bioconda_recipe(sdist), encoding="utf-8"
    )
    print("Distribution reproducibility and contents are valid.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

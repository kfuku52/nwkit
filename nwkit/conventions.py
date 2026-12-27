from typing import Any

DEFAULT_TABLE_MISSING_VALUES = ("", "NA", "NaN", "nan", "?", "missing", "unknown")
DEFAULT_TABLE_MISSING_VALUES_CSV = ",".join(DEFAULT_TABLE_MISSING_VALUES)

REGRESSION_BUNDLE_SUFFIXES = {
    "reconciliation_out": ".reconciliation.tsv",
    "gene_contrasts_out": ".gene-contrasts.tsv",
    "species_contrasts_out": ".species-contrasts.tsv",
    "response_sampling_covariance_out": ".response-sampling-covariance.tsv",
    "response_tip_summary_out": ".response-tip-summary.tsv",
    "predictor_sampling_covariance_out": ".predictor-sampling-covariance.tsv",
    "predictor_tip_summary_out": ".predictor-tip-summary.tsv",
    "random_effects_out": ".random-effects.tsv",
    "sensitivity_out": ".sensitivity.tsv",
    "trait_origins_out": ".trait-origins.tsv",
    "outfile": ".regression.tsv",
}
REGRESSION_BUNDLE_LOCK_SUFFIX = ".regression-bundle.lock"


def regression_bundle_paths(prefix: str) -> dict[str, str]:
    """Return deterministic output paths for an end-to-end regression bundle."""
    return {
        argument: "{}{}".format(prefix, suffix)
        for argument, suffix in REGRESSION_BUNDLE_SUFFIXES.items()
    }


def regression_bundle_lock_path(prefix: str) -> str:
    """Return the internal lock path protecting a regression bundle transaction."""
    return "{}{}".format(prefix, REGRESSION_BUNDLE_LOCK_SUFFIX)


ASR_OBSERVATION_INPUTS = (
    "tip_likelihoods",
    "misclassification_matrix",
    "measurement_covariance",
    "replicate_observations",
)

STDIN_INPUT_DESTS = (
    "constraint",
    "calibration_map_tsv",
    "branch_fit",
    "branch_models",
    "branch_regimes",
    "regime_models",
    "infile",
    "infile2",
    "keep_file",
    "data",
    "evolution_covariance",
    "tree",
    "seqin",
    "trait",
    *ASR_OBSERVATION_INPUTS,
    "counts",
    "count_model",
    "ks_tsv",
    "detection_tsv",
    "rate_groups_tsv",
    "fixed_events_tsv",
    "table",
    "taxid_tsv",
    "weight_tsv",
    "species_map_tsv",
    "species_name_tsv",
    "name_tsv",
    "species_list",
    "reference",
    "reconciliation",
    "response_contrasts",
    "predictor_contrasts",
    "expression",
    "gene_tree",
    "gene_tree_ensemble",
    "reconciliation_tree",
    "response_sampling_covariance",
    "predictor_sampling_covariance",
    "species_traits",
    "species_tree",
    "root_source",
    "name_source",
    "support_source",
    "length_source",
    "tip_image_manifest",
    "circular_annotations",
    "mcmctree_posterior",
    "densitree_trees",
    "posterior",
)


def uses_primary_infile(args: Any) -> bool:
    command = getattr(args, "command", None)
    if command == "mapdnds":
        return not getattr(args, "model_in", None)
    if command == "draw":
        return not any(
            getattr(args, name, None)
            for name in ("radte_prefix", "document", "comparison", "panel_table")
        )
    if command == "constrain":
        return getattr(args, "backbone", None) in {"user", "ncbi_user"}
    return True


def get_stdin_input_options(args: Any) -> list[tuple[str, str]]:
    options = [
        (dest, "--" + dest.replace("_", "-"))
        for dest in STDIN_INPUT_DESTS
        if getattr(args, dest, None) == "-"
        and (dest != "infile" or uses_primary_infile(args))
    ]
    options.extend(
        ("property_source", "--property-source")
        for value in (getattr(args, "property_source", None) or [])
        if str(value).rsplit("@", 1)[-1] == "-"
    )
    return options

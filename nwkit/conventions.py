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


INPUT_PATH_ARGUMENTS = frozenset(
    (
        "document",
        "comparison",
        "view_config",
        "angiocal_file",
        "calibration_map_tsv",
        "branch_fit",
        "parameters",
        "model_in",
        "locus_model",
        "branch_models",
        "branch_regimes",
        "regime_models",
        "counts",
        "detection_tsv",
        "rate_groups_tsv",
        "fixed_events_tsv",
        "count_model",
        "ks_tsv",
        "resume_model",
        "folds",
        "predictor_file",
        "infile",
        "infile2",
        "keep_file",
        "data",
        "expression",
        "evolution_covariance",
        "gene_tree",
        "generax_nhx",
        "reconciliation_species_tree",
        "notung_parsable",
        "species_node_bounds_tsv",
        "species_node_intervals_tsv",
        "species_tree_ensemble",
        "alignment",
        "genetic_code_tsv",
        "likelihood_summary",
        "latent_regime_config",
        "gene_tree_ensemble",
        "length_source",
        "manifest",
        "mcmctree_posterior",
        "name_source",
        "name_tsv",
        "measurement_covariance",
        "misclassification_matrix",
        "posterior",
        "property_source",
        "predictor_contrasts",
        "predictor_sampling_covariance",
        "rate_design",
        "rate_matrix",
        "replicate_observations",
        "reconciliation",
        "reconciliation_tree",
        "reference",
        "regime_map",
        "regime_parameters",
        "copy_targets",
        "response_contrasts",
        "response_sampling_covariance",
        "root_source",
        "seqin",
        "constraint",
        "species_list",
        "species_map_tsv",
        "species_name_tsv",
        "verified_images_tsv",
        "species_tree",
        "species_traits",
        "support_source",
        "table",
        "taxid_tsv",
        "tip_image_manifest",
        "circular_annotations",
        "panel_table",
        "tip_likelihoods",
        "trait",
        "transition_graph",
        "tree",
        "tree_ensemble",
        "vertlife_file",
        "weight_tsv",
        "densitree_trees",
    )
)

_IN_PLACE_TREE_COMMANDS = frozenset(
    (
        "annotate",
        "collapse",
        "compose",
        "constrain",
        "convert",
        "drop",
        "intersection",
        "label",
        "mark",
        "nhx2nwk",
        "prune",
        "rename",
        "rescale",
        "root",
        "sample",
        "sanitize",
        "shuffle",
        "skim",
        "subtree",
        "transfer",
    )
)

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
    "copy_targets",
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

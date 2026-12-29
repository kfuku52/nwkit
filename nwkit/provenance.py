import csv
import hashlib
import json
import os
import stat
import sys
import tempfile
import time
from contextlib import nullcontext
from datetime import datetime, timezone
from io import StringIO
from pathlib import Path
from typing import Any, Iterator

from nwkit import __version__
from nwkit.conventions import get_stdin_input_options, uses_primary_infile
from nwkit.output_transaction import _track_committed_targets
from nwkit.rooting_state import get_rooting_info
from nwkit.tsv_records import _decode_tsv_fields, _raw_tsv_records
from nwkit.util import (
    acquire_exclusive_lock,
    inspect_tree_text,
    is_rooted,
    normalize_phylogenetic_tree_text,
    normalized_missing_path_key,
    paths_identify_same_file,
    read_tree,
    split_newick_stream,
    validate_distinct_output_paths,
    validate_outputs_do_not_replace_inputs,
)

OUTPUT_ARGUMENTS = frozenset(
    (
        "document_out",
        "view_out",
        "branch_models_out",
        "bootstrap_intervals_out",
        "bootstrap_out",
        "bootstrap_checkpoint",
        "fit_checkpoint",
        "trios_out",
        "candidates_out",
        "covariance_out",
        "cross_validation_out",
        "check_out",
        "node_out",
        "locus_calibration_out",
        "msc_profile_out",
        "process_out",
        "outfile",
        "loadings_out",
        "eigenvalues_out",
        "ancestral_out",
        "individual_out",
        "summary_out",
        "clades_out",
        "components_out",
        "simulations_out",
        "map_history_out",
        "map_summary_out",
        "map_time_out",
        "map_probabilities_out",
        "map_figure_out",
        "report",
        "report_out",
        "counts_out",
        "panel_out",
        "sets_out",
        "tree_out",
        "dn_tree_out",
        "ds_tree_out",
        "model_out",
        "fit_out",
        "latent_history_out",
        "layout_report",
        "liability_diagnostics_out",
        "liability_out",
        "effects_out",
        "regime_parameters_out",
        "model_comparison_out",
        "model_average_out",
        "gene_contrasts_out",
        "random_effects_out",
        "reconciliation_out",
        "response_sampling_covariance_out",
        "response_tip_summary_out",
        "predictor_sampling_covariance_out",
        "predictor_tip_summary_out",
        "sampling_covariance_out",
        "species_contrasts_out",
        "stochastic_map_out",
        "tip_summary_out",
        "output_table",
        "posterior_predictive_out",
        "posterior_samples_out",
        "seqout",
        "out_dir",
        "manifest_out",
        "attribution_out",
        "group_table_prefix",
        "figure_out",
        "sensitivity_out",
        "audit",
        "truth_out",
        "latent_out",
        "trait_origins_out",
        "tree_ensemble_out",
    )
)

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

STDIN_SPOOL_MEMORY_BYTES = 8 * 1024 * 1024
INPUT_SUMMARY_MAX_CHARS = 4 * 1024 * 1024
STREAM_CHUNK_CHARS = 1024 * 1024


class _TeeTextWriter:
    def __init__(self, stream, capture=False, max_lines=500, max_line_chars=8192):
        self.stream = stream
        self.capture = capture
        self.max_lines = max_lines
        self.max_line_chars = max_line_chars
        self.hasher = hashlib.sha256()
        self.byte_count = 0
        self.lines = list()
        self.warning_lines = list()
        self._pending_line = ""
        self._pending_is_warning = False

    def _capture_complete_line(self, line, is_warning=False):
        line = line[: self.max_line_chars]
        if len(self.lines) < self.max_lines:
            self.lines.append(line)
        if is_warning and len(self.warning_lines) < self.max_lines:
            self.warning_lines.append(line)

    def _capture_text(self, text):
        segments = text.split("\n")
        for index, segment in enumerate(segments):
            if index == 0:
                self._pending_is_warning = (
                    self._pending_is_warning
                    or "warning" in (self._pending_line + segment).lower()
                )
                self._pending_line = (self._pending_line + segment)[
                    : self.max_line_chars
                ]
            else:
                self._capture_complete_line(
                    self._pending_line,
                    is_warning=self._pending_is_warning,
                )
                self._pending_line = segment[: self.max_line_chars]
                self._pending_is_warning = "warning" in segment.lower()

    def write(self, text):
        text = str(text)
        encoded = text.encode("utf-8")
        self.hasher.update(encoded)
        self.byte_count += len(encoded)
        if self.capture:
            self._capture_text(text)
        return self.stream.write(text)

    def flush(self):
        return self.stream.flush()

    def __getattr__(self, name):
        return getattr(self.stream, name)

    @property
    def sha256(self):
        return self.hasher.hexdigest()

    @property
    def captured_lines(self):
        lines = list(self.lines)
        if self._pending_line and len(lines) < self.max_lines:
            lines.append(self._pending_line)
        return lines

    @property
    def captured_warning_lines(self):
        lines = list(self.warning_lines)
        if (
            self._pending_line
            and self._pending_is_warning
            and len(lines) < self.max_lines
        ):
            lines.append(self._pending_line)
        return lines


def _sha256_file(path):
    hasher = hashlib.sha256()
    size = 0
    flags = os.O_RDONLY
    if hasattr(os, "O_NOFOLLOW"):
        flags |= os.O_NOFOLLOW
    if hasattr(os, "O_NONBLOCK"):
        flags |= os.O_NONBLOCK
    opened_fd = os.open(path, flags)
    fd: int | None = opened_fd
    try:
        file_stat = os.fstat(opened_fd)
        if not stat.S_ISREG(file_stat.st_mode):
            raise ValueError(
                "Audit hashing only supports regular files: '{}'.".format(path)
            )
        handle = os.fdopen(opened_fd, "rb")
        fd = None
        with handle:
            while True:
                chunk = handle.read(1024 * 1024)
                if not chunk:
                    break
                size += len(chunk)
                hasher.update(chunk)
    finally:
        if fd is not None:
            os.close(fd)
    return hasher.hexdigest(), size


def _sha256_directory(path):
    hasher = hashlib.sha256()
    total_size = 0
    file_count = 0
    for root, dirnames, filenames in os.walk(path):
        dirnames.sort()
        for dirname in dirnames:
            directory_path = os.path.join(root, dirname)
            directory_stat = os.lstat(directory_path)
            if stat.S_ISLNK(directory_stat.st_mode):
                raise ValueError(
                    "Audit directory hashing does not follow symbolic links: '{}'.".format(
                        directory_path
                    )
                )
            if not stat.S_ISDIR(directory_stat.st_mode):
                raise ValueError(
                    "Audit directory hashing encountered a special entry: '{}'.".format(
                        directory_path
                    )
                )
        for filename in sorted(filenames):
            filepath = os.path.join(root, filename)
            file_stat = os.lstat(filepath)
            if not stat.S_ISREG(file_stat.st_mode):
                raise ValueError(
                    "Audit directory hashing only supports regular files: '{}'.".format(
                        filepath
                    )
                )
            relative = os.path.relpath(filepath, path).replace(os.sep, "/")
            digest, size = _sha256_file(filepath)
            hasher.update(relative.encode("utf-8"))
            hasher.update(b"\0")
            hasher.update(digest.encode("ascii"))
            hasher.update(b"\n")
            total_size += size
            file_count += 1
    return hasher.hexdigest(), total_size, file_count


def _json_value(value):
    if isinstance(value, (str, int, float, bool, type(None))):
        return value
    if isinstance(value, (list, tuple)):
        return [_json_value(item) for item in value]
    if isinstance(value, dict):
        return {str(key): _json_value(item) for key, item in value.items()}
    return str(value)


def _argument_dict(args):
    original_paths = getattr(args, "_nwkit_original_output_paths", {})
    return {
        key: _json_value(original_paths.get(key, value))
        for key, value in vars(args).items()
        if key != "handler" and not key.startswith("_nwkit_")
    }


def _path_candidates_from_value(value):
    if isinstance(value, str):
        return [value]
    if isinstance(value, (list, tuple)):
        candidates: list[str] = []
        for item in value:
            candidates.extend(_path_candidates_from_value(item))
        return candidates
    return []


def _skip_declared_input_argument(args, argument):
    if argument == "comparison" and getattr(args, "command", None) != "draw":
        return True
    return (
        argument in ("manifest", "attribution")
        and getattr(args, "command", None) == "image"
    )


_TABLE_INPUT_COMMANDS = {"nj", "table2nwk"}
_TABLE_OUTPUT_COMMANDS = {"validate", "diff", "monophyly", "nwk2table", "cladefreq"}
_MCMCTREE_COMMANDS = {"mcmctree-tree", "mcmctree"}
_TREE_TABLE_COMMANDS = {"annotate", "sample", "skim", "compose", "transfer"}
_STAGED_TREE_COMMANDS = _TREE_TABLE_COMMANDS | _MCMCTREE_COMMANDS | {"regress-scan"}
_ATOMIC_OUTPUT_COMMANDS = {
    *_TABLE_OUTPUT_COMMANDS,
    *_STAGED_TREE_COMMANDS,
    "collapse",
    "consensus",
    "convert",
    "dist",
    "drop",
    "info",
    "label",
    "mark",
    "nhx2nwk",
    "nj",
    "printlabel",
    "prune",
    "rename",
    "rescale",
    "sanitize",
    "shuffle",
    "subtree",
    "table2nwk",
}


def _effective_path(args, argument, path):
    """Match file I/O without rewriting the original CLI arguments."""
    if not isinstance(path, str) or path in ("", "-"):
        return path
    command = getattr(args, "command", None)
    if (command, argument) in {
        ("table2nwk", "infile"),
        ("cladefreq", "weight_tsv"),
        ("consensus", "weight_tsv"),
    }:
        # These readers pass the filename directly to pandas.
        return os.path.expanduser(path)
    if argument == "outfile" and command in _TABLE_OUTPUT_COMMANDS:
        path = os.path.expanduser(path)
    if command == "regress-scan" and argument in {"components_out", "clades_out"}:
        return os.path.abspath(path)
    if command == "skim" and argument == "group_table_prefix":
        # The suffix is appended to the last component, even if it is "..".
        parent, name = os.path.split(path)
        return os.path.join(os.path.abspath(parent), name)
    if (argument == "outfile" and command in _ATOMIC_OUTPUT_COMMANDS) or (
        argument == "report" and command in _STAGED_TREE_COMMANDS
    ):
        # Staged writes normalize ".." before following symlinks.
        return os.path.abspath(path)
    return path


def _prepare_tree_table_handler_paths(args):
    # Handlers repeat alias checks, including annotate's input checks. Pass
    # them the staged destinations but keep the CLI spellings for the audit.
    for argument in ("outfile", "report", "group_table_prefix"):
        path = getattr(args, argument, None)
        if isinstance(path, str) and os.pardir in Path(path).parts:
            vars(args).setdefault("_nwkit_original_output_paths", {})[argument] = path
            setattr(args, argument, _effective_path(args, argument, path))


def _normalized_argument_path_values(args, argument):
    values = _path_candidates_from_value(getattr(args, argument))
    if argument == "property_source":
        return [value.rsplit("@", 1)[1] for value in values if "@" in value]
    if argument == "transition_graph":
        return [value for value in values if value not in ("complete", "ordered")]
    return values


def _declared_input_path_candidates(args):
    candidates: list[tuple[str, str]] = []
    for argument in sorted(INPUT_PATH_ARGUMENTS):
        if not hasattr(args, argument):
            continue
        if _skip_declared_input_argument(args, argument):
            continue
        values = _normalized_argument_path_values(args, argument)
        candidates.extend(
            (argument, _effective_path(args, argument, value)) for value in values
        )
    return candidates


def _verified_image_input_paths(args):
    path = getattr(args, "verified_images_tsv", None)
    if (
        getattr(args, "command", None) != "image"
        or not path
        or not os.path.isfile(path)
    ):
        return []
    from nwkit.image_workflow import read_verified_rows

    directory = os.path.dirname(os.path.realpath(path))
    return [
        ("verified_images_tsv:asset", os.path.join(directory, row["local_path"]))
        for row in read_verified_rows(path)
        if row.get("local_path")
    ]


def _input_path_candidates(args):
    candidates = _declared_input_path_candidates(args)
    candidates.extend(_verified_image_input_paths(args))
    if getattr(args, "command", None) == "draw" and getattr(args, "panel_table", None):
        from nwkit.draw_panels import read_panel_table

        candidates.extend(
            ("panel_table:infile", str(path))
            for _, path in read_panel_table(args.panel_table)
        )
    if getattr(args, "command", None) == "draw" and getattr(args, "comparison", None):
        from nwkit.reconciliation_view import read_comparison

        _, _, panel_paths = read_comparison(args.comparison)
        candidates.extend(
            (f"comparison_panel_{i}", path) for i, path in enumerate(panel_paths)
        )

    if (
        getattr(args, "command", None) in _MCMCTREE_COMMANDS
        and getattr(args, "angiocal", "no") == "v1.0"
        and not getattr(args, "angiocal_file", None)
    ):
        from nwkit.angiocal import angiocal_input_path

        candidates.append(("angiocal_cache", str(angiocal_input_path(args))))
    if getattr(args, "vertlife_dataset", None) is not None and not getattr(
        args, "vertlife_file", None
    ):
        from nwkit.vertlife import vertlife_input_path

        candidates.append(("vertlife_cache", str(vertlife_input_path(args))))
    if getattr(args, "radte_prefix", None):
        from nwkit.result_plot_data import radte_plot_protected_paths

        candidates.extend(
            ("radte:" + key, path)
            for key, path in radte_plot_protected_paths(args.radte_prefix).items()
        )
    if getattr(args, "command", None) == "radte-compare":
        from nwkit.result_plot_data import radte_plot_protected_paths

        for mode in ("fixed", "bounded", "ensemble"):
            candidates.extend(
                (mode + ":" + key, path)
                for key, path in radte_plot_protected_paths(
                    getattr(args, mode + "_prefix")
                ).items()
            )
    if getattr(args, "command", None) == "compose":
        manifest_path = getattr(args, "manifest", None)
        if manifest_path not in (None, "") and os.path.isfile(manifest_path):
            try:
                with open(manifest_path) as handle:
                    manifest = json.load(handle)
            except (OSError, ValueError, TypeError):
                manifest = None
            if isinstance(manifest, dict):
                base_dir = os.path.dirname(os.path.realpath(manifest_path))
                for key in ("root", "name", "support", "length"):
                    value = manifest.get(key)
                    if value not in (None, "", "-"):
                        candidate = (
                            value
                            if os.path.isabs(str(value))
                            else os.path.join(base_dir, str(value))
                        )
                        candidates.append(("manifest:{}".format(key), candidate))
                properties = manifest.get("properties", [])
                if isinstance(properties, list):
                    for index, entry in enumerate(properties):
                        if not isinstance(entry, dict) or entry.get("path") in (
                            None,
                            "",
                            "-",
                        ):
                            continue
                        value = entry["path"]
                        candidate = (
                            value
                            if os.path.isabs(str(value))
                            else os.path.join(base_dir, str(value))
                        )
                        candidates.append(
                            (
                                "manifest:properties[{}]".format(index),
                                candidate,
                            )
                        )
    if getattr(args, "command", None) == "draw":
        manifest_path = getattr(args, "tip_image_manifest", None)
        if manifest_path not in (None, "", "-") and os.path.isfile(manifest_path):
            tip_image_root = getattr(args, "tip_image_root", None)
            if tip_image_root in (None, ""):
                tip_image_root = os.path.dirname(os.path.realpath(manifest_path))
            try:
                with open(manifest_path, newline="") as handle:
                    for row in csv.DictReader(handle, delimiter="\t"):
                        value = row.get("local_path")
                        if value in (None, "", "-"):
                            continue
                        candidate = (
                            value
                            if os.path.isabs(value)
                            else os.path.join(tip_image_root, value)
                        )
                        candidates.append(("tip_image_manifest:asset", candidate))
            except (OSError, UnicodeError, csv.Error):
                pass
        for path in getattr(args, "_nwkit_tip_image_paths", ()):
            candidates.append(("tip_image_manifest:asset", path))
    return candidates


def _input_file_records(args, input_candidates=None):
    records_by_path: dict[str, dict[str, Any]] = {}
    if input_candidates is None:
        input_candidates = _input_path_candidates(args)
    for argument, candidate in input_candidates:
        if candidate in ("", "-"):
            continue
        try:
            candidate_exists = os.path.lexists(candidate)
        except (OSError, ValueError) as exc:
            raise ValueError(
                "Audit input path is invalid for '{}': {!r}.".format(
                    argument,
                    candidate,
                )
            ) from exc
        if not candidate_exists:
            continue
        try:
            candidate_stat = os.stat(candidate)
        except OSError as exc:
            raise ValueError(
                "Audit input path is unavailable for '{}': '{}'.".format(
                    argument,
                    candidate,
                )
            ) from exc
        if not stat.S_ISREG(candidate_stat.st_mode):
            raise ValueError(
                "Audit input paths must be regular files; use '-' for "
                "standard input ({}): '{}'.".format(argument, candidate)
            )
        realpath = os.path.realpath(candidate)
        record = records_by_path.get(realpath)
        if record is None:
            digest, size = _sha256_file(realpath)
            record = {
                "path": realpath,
                "sha256": digest,
                "bytes": size,
                "arguments": set(),
            }
            records_by_path[realpath] = record
        record["arguments"].add(argument)
    records = list()
    for record in records_by_path.values():
        arguments = sorted(record.pop("arguments"))
        record["argument"] = arguments[0]
        record["arguments"] = arguments
        records.append(record)
    return sorted(records, key=lambda record: (record["argument"], record["path"]))


def _prefix_output_values(args):
    prefix = getattr(args, "out_prefix", None)
    if not prefix:
        return {}
    if args.command == "regress-select":
        from nwkit.regression_selection_cli import selection_output_paths

        return selection_output_paths(prefix)
    if args.command == "radte":
        from nwkit.radte import radte_paths

        return radte_paths(prefix)
    if args.command == "radte-compare":
        from nwkit.radte_compare import comparison_paths

        return comparison_paths(prefix)
    return {}


def _declared_output_paths(args):
    if getattr(args, "command", None) == "asr":
        from nwkit.asr_output import effective_output_args

        args = effective_output_args(args)
    for argument in OUTPUT_ARGUMENTS - {"audit", "group_table_prefix"}:
        for path in _path_candidates_from_value(getattr(args, argument, None)):
            if path not in ("", "-"):
                yield argument, _effective_path(args, argument, path)
    if getattr(args, "command", None) == "skim":
        prefix = getattr(args, "group_table_prefix", None)
        if (
            not prefix
            and getattr(args, "output_groupfile", False)
            and args.outfile != "-"
        ):
            prefix = args.outfile.removesuffix(".nwk")
        if prefix:
            prefix = _effective_path(args, "group_table_prefix", prefix)
            for suffix in ("all", "sampled"):
                yield "group_table_prefix", f"{prefix}.{suffix}.tsv"
    for key, path in _prefix_output_values(args).items():
        yield "out_prefix:" + key, path
    if getattr(args, "command", None) == "image" and getattr(args, "out_dir", None):
        from nwkit.image import default_output_paths

        _, _, manifest, attribution, unmatched = default_output_paths(args)
        if not getattr(args, "manifest_out", None):
            yield "manifest_out", manifest
        if not getattr(args, "attribution_out", None):
            yield "attribution_out", attribution
        yield "unmatched", unmatched


def _planned_output_records(args):
    roles_by_path: dict[str, set[str]] = {}
    for argument, path in _declared_output_paths(args):
        roles_by_path.setdefault(os.path.realpath(path), set()).add(argument)
    records = []
    for path, roles in roles_by_path.items():
        arguments = sorted(roles)
        records.append({"path": path, "argument": arguments[0], "arguments": arguments})
    return sorted(records, key=lambda record: (record["argument"], record["path"]))


def _file_identity(path):
    try:
        info = os.stat(path)
    except OSError:
        return None
    return info.st_dev, info.st_ino


def _existing_outfile_identity(args):
    if args.command not in _ATOMIC_OUTPUT_COMMANDS:
        return None
    outfile = getattr(args, "outfile", None)
    if not isinstance(outfile, str) or outfile in ("", "-"):
        return None
    return _file_identity(_effective_path(args, "outfile", outfile))


def _output_file_records(
    planned, *, previous_outfile=None, committed_targets=None, uncommitted=frozenset()
):
    records = []
    for record in planned:
        if not uncommitted.isdisjoint(record["arguments"]):
            continue
        path = record["path"]
        if committed_targets is not None and path not in committed_targets:
            continue
        # Atomic replacement changes file identity even for identical bytes.
        if (
            previous_outfile is not None
            and "outfile" in record["arguments"]
            and _file_identity(path) == previous_outfile
        ):
            continue
        if os.path.isfile(path):
            digest, size = _sha256_file(path)
            records.append({**record, "type": "file", "sha256": digest, "bytes": size})
        elif os.path.isdir(path):
            digest, size, count = _sha256_directory(path)
            records.append(
                {
                    **record,
                    "type": "directory",
                    "sha256": digest,
                    "bytes": size,
                    "file_count": count,
                }
            )
    return records


def _table_input_prefix(path, command):
    if not isinstance(path, str) or not os.path.isfile(path):
        return None
    try:
        if command == "table2nwk":
            from pandas.io.common import get_handle

            with get_handle(path, "r", compression="infer") as handles:
                return handles.handle.read(INPUT_SUMMARY_MAX_CHARS + 1)
        with open(path, encoding="utf-8", newline="") as handle:
            return handle.read(INPUT_SUMMARY_MAX_CHARS + 1)
    except Exception:
        # Decoders and archive readers raise different errors. Let the command
        # report its own failure so the audit can still record it.
        return None


def _primary_input_text(args, stdin_text):
    primary_input = getattr(args, "infile", None) if uses_primary_infile(args) else None
    primary_input = _effective_path(args, "infile", primary_input)
    if args.command == "regress":
        for name in ("tree", "gene_tree", "gene_tree_ensemble", "response_contrasts"):
            value = getattr(args, name, None)
            if value:
                primary_input = value
                break
    elif args.command in {"regress-select", "regress-scan"}:
        primary_input = getattr(args, "tree", None) or primary_input
    if primary_input == "-":
        if stdin_text and args.command not in _TABLE_INPUT_COMMANDS:
            return stdin_text.removeprefix("\ufeff")
        return stdin_text
    if args.command in _TABLE_INPUT_COMMANDS:
        return _table_input_prefix(primary_input, args.command)
    if isinstance(primary_input, str) and os.path.isfile(primary_input):
        with open(primary_input, encoding="utf-8-sig", errors="replace") as handle:
            return handle.read(INPUT_SUMMARY_MAX_CHARS + 1)
    if isinstance(primary_input, str):
        return primary_input[: INPUT_SUMMARY_MAX_CHARS + 1]
    return None


def _table_input_summary(text, command, truncated):
    if truncated:
        # Discard a partial physical line. Both parsers also reject an open
        # record if the last line break was inside a quoted field.
        text = text[: max(text.rfind("\n"), text.rfind("\r")) + 1]
    text = text.removeprefix("\ufeff")
    columns: list[str] = []
    row_count = 0
    rows: Iterator[object]
    try:
        if command == "table2nwk":
            rows = _raw_tsv_records(text)
            _, header = next(rows, (0, []))
            columns = _decode_tsv_fields(header)
        else:
            rows = csv.reader(StringIO(text, newline=""), delimiter="\t", strict=True)
            columns = next(rows, [])
        for _ in rows:
            row_count += 1
    except (csv.Error, ValueError):
        # Keep records read before a malformed or unfinished quoted field.
        pass
    summary = {"kind": "table", "columns": columns, "row_count": row_count}
    if truncated:
        summary["truncated"] = True
    return summary


def _input_summary(text, args):
    if text in (None, ""):
        return {}
    truncated = len(text) > INPUT_SUMMARY_MAX_CHARS
    if truncated:
        text = text[:INPUT_SUMMARY_MAX_CHARS]
    if getattr(args, "command", None) in _TABLE_INPUT_COMMANDS:
        return _table_input_summary(text, args.command, truncated)
    try:
        tree_strings = split_newick_stream(
            normalize_phylogenetic_tree_text(text, collection=True)
        )
    except ValueError:
        first_line = text.splitlines()[0] if text.splitlines() else ""
        if "\t" in first_line:
            summary = {
                "kind": "table",
                "columns": first_line.split("\t"),
                "row_count": max(0, len(text.splitlines()) - 1),
            }
            if truncated:
                summary["truncated"] = True
            return summary
        summary = {"kind": "text"}
        if truncated:
            summary["truncated"] = True
        return summary
    if not tree_strings:
        summary = {"kind": "text"}
        if truncated:
            summary["truncated"] = True
        return summary
    input_format = getattr(args, "format", "auto")
    if getattr(args, "command", None) == "regress":
        if getattr(args, "tree", None) not in (None, ""):
            input_format = getattr(args, "tree_format", "auto") or "auto"
        elif getattr(args, "gene_tree", None) not in (None, ""):
            input_format = getattr(args, "gene_tree_format", "auto") or "auto"
        elif getattr(args, "gene_tree_ensemble", None) not in (None, ""):
            input_format = getattr(args, "gene_tree_format", "auto") or "auto"
    inspection = inspect_tree_text(
        tree_strings[0],
        format=input_format,
        quoted_node_names=getattr(args, "quoted_node_names", True),
    )
    summary = {
        "kind": "newick",
        "tree_count": len(tree_strings),
        "parse_ok": inspection["parse_ok"],
        "input_format": inspection["input_format"],
        "format_ambiguous": inspection["format_ambiguous"],
    }
    if truncated:
        summary["truncated"] = True
    if inspection["parse_ok"]:
        try:
            tree = read_tree(
                tree_strings[0],
                inspection["input_format"],
                getattr(args, "quoted_node_names", True),
                quiet=True,
                rooted=getattr(args, "input_rooted", "auto"),
                warn_rooting=False,
            )
            summary.update(
                {
                    "first_tree_tip_count": len(list(tree.leaves())),
                    "first_tree_rooted": is_rooted(tree),
                    "first_tree_rooting_state": get_rooting_info(tree).state,
                    "first_tree_rooting_source": get_rooting_info(tree).source,
                    "first_tree_rooting_declared": get_rooting_info(tree).declared,
                }
            )
        except Exception:
            pass
    return summary


def _seed_arguments(args):
    return {
        key: _json_value(value)
        for key, value in vars(args).items()
        if "seed" in key.lower() and value is not None
    }


def _external_context(args):
    keys = (
        "download_dir",
        "taxonomy_source",
        "rank",
        "species_parser",
        "species_regex",
        "species_map_tsv",
        "vertlife_dataset",
    )
    return {
        key: _json_value(getattr(args, key))
        for key in keys
        if hasattr(args, key) and getattr(args, key) is not None
    }


def _open_secure_audit(path):
    path = os.fspath(path)
    if os.path.lexists(path):
        path_stat = os.lstat(path)
        if stat.S_ISLNK(path_stat.st_mode):
            raise ValueError(
                "Audit path must not be a symbolic link: '{}'.".format(path)
            )
        if not stat.S_ISREG(path_stat.st_mode):
            raise ValueError("Audit path must be a regular file: '{}'.".format(path))
    flags = os.O_APPEND | os.O_CREAT | os.O_WRONLY
    if hasattr(os, "O_NOFOLLOW"):
        flags |= os.O_NOFOLLOW
    fd = os.open(path, flags, 0o600)
    try:
        file_stat = os.fstat(fd)
        if not stat.S_ISREG(file_stat.st_mode):
            raise ValueError("Audit path must be a regular file: '{}'.".format(path))
        if hasattr(os, "geteuid") and file_stat.st_uid != os.geteuid():
            raise PermissionError(
                "Audit file must be owned by the current user: '{}'.".format(path)
            )
        if file_stat.st_nlink != 1:
            raise ValueError(
                "Audit file must not have multiple hard links: '{}'.".format(path)
            )
        if hasattr(os, "fchmod"):
            os.fchmod(fd, 0o600)
    except Exception:
        os.close(fd)
        raise
    return fd


def _prepare_audit(path):
    parent = os.path.dirname(os.path.abspath(os.fspath(path)))
    if parent:
        os.makedirs(parent, exist_ok=True)
    fd = _open_secure_audit(path)
    os.close(fd)


def _write_audit(path, record):
    parent = os.path.dirname(os.path.abspath(os.fspath(path)))
    if parent:
        os.makedirs(parent, exist_ok=True)
    payload = (json.dumps(record, sort_keys=True, ensure_ascii=False) + "\n").encode(
        "utf-8"
    )
    lock_path = os.path.realpath(path) + ".lock"
    with acquire_exclusive_lock(lock_path, lock_label="audit log"):
        fd = _open_secure_audit(path)
        try:
            view = memoryview(payload)
            while view:
                written = os.write(fd, view)
                view = view[written:]
            os.fsync(fd)
        finally:
            os.close(fd)


def _audit_collision_candidates(args, audit_path):
    candidates = [("--audit", audit_path)]
    candidates.extend(
        ("--" + role.replace("_", "-"), path)
        for role, path in _declared_output_paths(args)
    )
    if getattr(args, "command", None) == "wgd-count":
        from nwkit.wgd_count_checkpoint import checkpoint_companion_paths

        candidates.extend(
            checkpoint_companion_paths(
                getattr(args, "fit_checkpoint", None),
                getattr(args, "bootstrap_checkpoint", None),
            )
        )
    if getattr(args, "command", None) == "regress" and getattr(
        args, "out_prefix", None
    ):
        from nwkit.conventions import (
            regression_bundle_lock_path,
            regression_bundle_paths,
        )

        candidates.extend(
            ("--out-prefix " + key, path)
            for key, path in regression_bundle_paths(args.out_prefix).items()
        )
        candidates.append(
            (
                "--out-prefix transaction lock",
                regression_bundle_lock_path(args.out_prefix),
            )
        )
    return candidates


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


def validate_command_path_roles(args):
    """Protect declared input files from outputs before a CLI handler runs.

    A tree editor may intentionally replace its primary tree. Its other inputs
    (and every companion output) still need independent paths.
    """
    if args.command == "regress":
        # Regression already validates its raw, precomputed and bundle paths.
        # Keep its established input-overwrite diagnostics at the CLI boundary.
        return
    if args.command in _MCMCTREE_COMMANDS and getattr(args, "angiocal", "no") == "v1.0":
        from nwkit.angiocal import angiocal_protected_paths

        validate_outputs_do_not_replace_inputs(
            angiocal_protected_paths(args),
            _audit_collision_candidates(args, getattr(args, "audit", None)),
        )
    if getattr(args, "vertlife_dataset", None) is not None and not getattr(
        args, "vertlife_file", None
    ):
        from nwkit.vertlife import vertlife_cache_lock_paths

        validate_outputs_do_not_replace_inputs(
            vertlife_cache_lock_paths(args),
            _audit_collision_candidates(args, getattr(args, "audit", None)),
        )
    inputs = _input_path_candidates(args)
    outputs = _audit_collision_candidates(args, None)
    allows_in_place_tree = args.command in _IN_PLACE_TREE_COMMANDS and not (
        args.command == "root" and getattr(args, "method", None) == "reconciliation"
    )
    for input_name, input_path in inputs:
        if input_path in (None, "", "-"):
            continue
        protected_outputs = outputs
        if allows_in_place_tree and input_name == "infile":
            protected_outputs = [
                (name, path)
                for name, path in outputs
                if not (
                    name == "--outfile"
                    and path not in (None, "", "-")
                    and paths_identify_same_file(input_path, path)
                )
            ]
        validate_outputs_do_not_replace_inputs(
            [("--" + input_name.replace("_", "-"), input_path)],
            protected_outputs,
        )
    if args.command in _TREE_TABLE_COMMANDS:
        _prepare_tree_table_handler_paths(args)


def _validate_audit_input_collision(audit_path, input_candidates):
    audit_realpath = os.path.realpath(audit_path)
    collision_arguments = set()
    for argument, candidate in input_candidates:
        if candidate in ("", "-"):
            continue
        if paths_identify_same_file(audit_realpath, candidate):
            collision_arguments.add(argument)
    if collision_arguments:
        raise ValueError(
            "Audit path must be distinct from input paths ({}): '{}'.".format(
                ", ".join(sorted(collision_arguments)),
                audit_realpath,
            )
        )


def _validate_audit_directory_collision(args, audit_path):
    role = "workdir" if args.command == "gene-tree-search" else "out_dir"
    out_dir = getattr(args, role, None)
    if out_dir in (None, "", "-"):
        return
    output_directory = normalized_missing_path_key(out_dir)
    try:
        nested = (
            os.path.commonpath(
                (normalized_missing_path_key(audit_path), output_directory)
            )
            == output_directory
        )
    except ValueError:
        nested = False
    if nested:
        raise ValueError(
            f"Audit path must not be inside output directory '--{role.replace('_', '-')}': '{out_dir}'."
        )


def _spool_stdin(stream):
    spool = tempfile.SpooledTemporaryFile(
        max_size=STDIN_SPOOL_MEMORY_BYTES,
        mode="w+t",
        encoding="utf-8",
        newline="",
    )
    hasher = hashlib.sha256()
    byte_count = 0
    summary_chunks = []
    summary_chars = 0
    # Allow for one leading BOM and one character to detect truncation.
    summary_limit = INPUT_SUMMARY_MAX_CHARS + 2
    try:
        while True:
            chunk = stream.read(STREAM_CHUNK_CHARS)
            if not chunk:
                break
            if not isinstance(chunk, str):
                raise TypeError("Standard input must be a text stream.")
            spool.write(chunk)
            encoded = chunk.encode("utf-8")
            hasher.update(encoded)
            byte_count += len(encoded)
            if summary_chars < summary_limit:
                captured = chunk[: summary_limit - summary_chars]
                summary_chunks.append(captured)
                summary_chars += len(captured)
    except Exception:
        spool.close()
        raise
    spool.seek(0)
    return spool, "".join(summary_chunks), hasher.hexdigest(), byte_count


def _runtime_input_file_records(args):
    angiocal_source = getattr(args, "_nwkit_angiocal_source", None)
    if angiocal_source:
        return _input_file_records(
            args, input_candidates=[("angiocal_cache", angiocal_source)]
        )
    vertlife_source = getattr(args, "_nwkit_vertlife_cache", None)
    if vertlife_source:
        return _input_file_records(
            args, input_candidates=[("vertlife_cache", vertlife_source)]
        )
    if getattr(args, "command", None) != "draw":
        return []
    records = []
    for path in getattr(args, "_nwkit_tip_image_paths", ()):
        if path in ("", "-") or not os.path.isfile(path):
            continue
        realpath = os.path.realpath(path)
        digest, size = _sha256_file(realpath)
        records.append(
            {
                "path": realpath,
                "sha256": digest,
                "bytes": size,
                "argument": "tip_image_manifest:asset",
                "arguments": ["tip_image_manifest:asset"],
            }
        )
    return sorted(records, key=lambda record: (record["argument"], record["path"]))


def _merge_input_records(snapshot_records, runtime_records):
    merged = {record["path"]: dict(record) for record in snapshot_records}
    for record in runtime_records:
        existing = merged.get(record["path"])
        if existing is None:
            merged[record["path"]] = dict(record)
            continue
        arguments = sorted(set(existing["arguments"]) | set(record["arguments"]))
        existing["argument"] = arguments[0]
        existing["arguments"] = arguments
    return sorted(
        merged.values(), key=lambda record: (record["argument"], record["path"])
    )


def run_with_audit(args, argv, handler):
    audit_path = getattr(args, "audit", None)
    if audit_path in (None, ""):
        return handler(args)
    if audit_path == "-":
        raise ValueError(
            "'--audit' requires a file path; stdout is reserved for primary output."
        )
    input_candidates = _input_path_candidates(args)
    input_records = _input_file_records(args, input_candidates=input_candidates)
    validate_distinct_output_paths(_audit_collision_candidates(args, audit_path))
    _validate_audit_input_collision(audit_path, input_candidates)
    _validate_audit_directory_collision(args, audit_path)
    _prepare_audit(audit_path)
    # Rollback can restore a backup with a new inode. For staged tree outputs
    # use the transaction outcome for each destination, including both skim tables.
    track_commits = args.command in _STAGED_TREE_COMMANDS
    tracker = _track_committed_targets() if track_commits else nullcontext()
    previous_outfile = None if track_commits else _existing_outfile_identity(args)
    original_stdin = sys.stdin
    original_stdout = sys.stdout
    original_stderr = sys.stderr
    stdin_text = None
    stdin_sha256 = None
    stdin_bytes = None
    stdin_spool = None
    stdin_options = get_stdin_input_options(args)
    stdin_argument = stdin_options[0][0] if stdin_options else None
    if stdin_argument is not None:
        stdin_spool, stdin_text, stdin_sha256, stdin_bytes = _spool_stdin(
            original_stdin
        )
    try:
        primary_input = _input_summary(_primary_input_text(args, stdin_text), args)
    except BaseException:
        if stdin_spool is not None:
            stdin_spool.close()
        raise
    stdout_tee = _TeeTextWriter(original_stdout, capture=False)
    stderr_tee = _TeeTextWriter(original_stderr, capture=True)
    if stdin_spool is not None:
        sys.stdin = stdin_spool
    sys.stdout = stdout_tee
    sys.stderr = stderr_tee
    start_time = time.monotonic()
    started_at = datetime.now(timezone.utc).isoformat()
    status = "ok"
    error = None
    handler_exception = None
    return_value = None
    committed_targets = None
    uncommitted: set[str] = set()
    try:
        try:
            if args.command == "asr":
                from nwkit.asr_output import pending_output_arguments

                # ASR makes shallow copies for fitting and staging.
                uncommitted = pending_output_arguments(args)
                args._nwkit_uncommitted_outputs = uncommitted
            with tracker as committed_targets:
                return_value = handler(args)
        except BaseException as exc:
            handler_exception = exc
            status = "error"
            error = {
                "type": type(exc).__name__,
                "message": str(exc),
            }
            raise
        finally:
            duration = time.monotonic() - start_time
            sys.stdin = original_stdin
            sys.stdout = original_stdout
            sys.stderr = original_stderr
            if args.command == "asr":
                vars(args).pop("_nwkit_uncommitted_outputs", None)
            try:
                stderr_lines = stderr_tee.captured_lines
                runtime_records = _runtime_input_file_records(args)
                planned_outputs = _planned_output_records(args)
                record = {
                    "schema": "nwkit-audit-v1",
                    "started_at_utc": started_at,
                    "duration_seconds": round(duration, 6),
                    "status": status,
                    "error": error,
                    "nwkit_version": __version__,
                    "command": args.command,
                    "argv": list(argv),
                    "arguments": _argument_dict(args),
                    "random_seeds": _seed_arguments(args),
                    "external_context": _external_context(args),
                    "inputs": _merge_input_records(input_records, runtime_records),
                    "primary_input": primary_input,
                    "stdin": None
                    if stdin_text is None
                    else {
                        "argument": stdin_argument,
                        "sha256": stdin_sha256,
                        "bytes": stdin_bytes,
                    },
                    "planned_outputs": planned_outputs,
                    "outputs": _output_file_records(
                        planned_outputs,
                        previous_outfile=previous_outfile if error else None,
                        committed_targets=committed_targets if error else None,
                        uncommitted=uncommitted,
                    ),
                    "stdout": {
                        "sha256": stdout_tee.sha256,
                        "bytes": stdout_tee.byte_count,
                    },
                    "warnings": stderr_tee.captured_warning_lines,
                    "messages": stderr_lines,
                }
                _write_audit(audit_path, record)
            except Exception as audit_exc:
                if handler_exception is None:
                    raise
                original_stderr.write(
                    "Warning: failed to finalize the audit record while "
                    "preserving the original command error: {}: {}\n".format(
                        type(audit_exc).__name__,
                        audit_exc,
                    )
                )
    finally:
        if stdin_spool is not None:
            stdin_spool.close()
    return return_value

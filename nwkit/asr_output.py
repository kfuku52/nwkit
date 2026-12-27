"""Publish related ASR outputs together, with stdout last."""

import os
import shutil
import sys
from contextlib import contextmanager, redirect_stdout
from copy import copy
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryFile

from nwkit.output_transaction import output_transaction


@dataclass(frozen=True)
class EnsembleTable:
    """Use the stage for file access and the requested name for compression."""

    stage: str
    requested: Path

    def __fspath__(self):
        return self.stage


def _file_outputs(args):
    return {
        name: path
        for name, path in vars(args).items()
        if (name == "outfile" or name.endswith("_out")) and path not in (None, "", "-")
    }


def _outputs_staged(args):
    return any(
        getattr(args, flag, False)
        for flag in (
            "_ensemble_output_staged",
            "_branch_output_staged",
            "_map_output_staged",
        )
    )


def _tree_bundle_paths(args):
    if not getattr(args, "tree_out", None) or _outputs_staged(args):
        return {}
    paths = _file_outputs(args)
    if paths.keys() - {"outfile", "model_out", "tree_out"}:
        return {}
    return paths


def pending_output_arguments(args):
    """Track candidate files before CLI format validation or model fitting."""
    if getattr(args, "tree_ensemble", None):
        return set(_file_outputs(args))
    return set(_tree_bundle_paths(args))


def effective_output_args(args):
    """Match transaction destinations for path checks and audit only."""
    from nwkit.stochastic_map_io import extended_maps_requested

    if _outputs_staged(args):
        return args
    model = getattr(args, "model", None)
    names = pending_output_arguments(args)
    if model == "BRANCH-GAUSSIAN" or extended_maps_requested(args):
        names = set(_file_outputs(args))
    elif getattr(args, "within_species_covariance", None) is not None:
        # run_individual_asr stages these tables and the optional tree.
        names = _file_outputs(args).keys() & {
            "outfile",
            "model_out",
            "individual_out",
            "covariance_out",
        }
    elif names and not getattr(args, "tree_ensemble", None):
        from nwkit.asr_latent import LATENT_MODELS

        # These writers bypass staged_tree_outputs even with just a tree and TSVs.
        if model in {
            *LATENT_MODELS,
            "MK-MIXTURE",
            "PAGEL-DEPENDENT",
            "PAGEL-INDEPENDENT",
            "THRESHOLD",
        }:
            names.clear()
    # write_tree stages the tree even when tables are written independently.
    if getattr(args, "tree_out", None) not in (None, "", "-"):
        names.add("tree_out")
    if not names:
        return args
    # output_transaction collapses ".." before following links. Keep the
    # requested names for serialization, compression and the recorded arguments.
    effective = copy(args)
    for name in names:
        setattr(effective, name, os.path.abspath(getattr(args, name)))
    return effective


def use_independent_outputs(args):
    """A separate writer can publish tables even if a later tree write fails."""
    if not getattr(args, "_ensemble_output_staged", False):
        getattr(args, "_nwkit_uncommitted_outputs", set()).clear()


@contextmanager
def _stage_outputs(staged_args, paths):
    # Keep large standard-output tables on disk until the entire fit succeeds.
    with TemporaryFile(mode="w+", encoding="utf-8") as captured:

        def publish_stdout():
            if not captured.tell():
                return
            captured.seek(0)
            shutil.copyfileobj(captured, sys.stdout)
            sys.stdout.flush()

        with output_transaction(paths.values(), after_install=publish_stdout) as staged:
            for name, path in paths.items():
                destination = staged[path]
                if name in ("outfile", "model_out", "tree_ensemble_out"):
                    destination = EnsembleTable(destination, Path(path))
                setattr(staged_args, name, destination)
            with redirect_stdout(captured):
                yield captured
        # Rollback can restore backups under new inodes. Only a successful
        # transaction exit (including stdout publication) confirms these outputs.
        pending = getattr(staged_args, "_nwkit_uncommitted_outputs", None)
        if pending is not None:
            pending.difference_update(paths)


def run_ensemble_transaction(args, handler):
    from nwkit.asr import _validate_asr_output_paths

    _validate_asr_output_paths(args)
    staged_args = copy(args)
    staged_args._ensemble_output_staged = True
    if getattr(args, "figure_out", None):
        # The figure writer already uses this override for staged ASR outputs.
        staged_args._branch_figure_format = Path(args.figure_out).suffix.lower()[1:]
    with _stage_outputs(staged_args, _file_outputs(args)):
        return handler(staged_args)


@contextmanager
def staged_tree_outputs(args):
    """Stage only the basic annotated-tree bundle, after validation and fitting."""
    paths = _tree_bundle_paths(args)
    if not paths:
        yield args
        return

    staged_args = copy(args)
    with _stage_outputs(staged_args, paths) as captured:
        yield staged_args
        # Stages start empty. Even a selection with no nodes writes a TSV header.
        for name in paths:
            if not Path(getattr(staged_args, name)).stat().st_size:
                raise RuntimeError(f"ASR did not generate --{name.replace('_', '-')}.")
        if args.outfile == "-" and not captured.tell():
            raise RuntimeError("ASR did not generate the primary table for stdout.")

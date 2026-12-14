"""Process workers that share large, read-only count observations on one node."""

from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from dataclasses import dataclass
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from nwkit.wgd_count_model import CountLikelihood

_SHARE_THRESHOLD = 8 * 1024**2


@dataclass
class MappedObservations:
    model: CountLikelihood
    counts: Path
    missing: Path

    def attach(self):
        self.model.counts = np.load(self.counts, mmap_mode="r")
        missing = np.load(self.missing, mmap_mode="r")
        self.model.subtree_missing = {node: row for node, row in enumerate(missing)}
        return self.model


@contextmanager
def _shared_observations(model):
    if model.counts.nbytes < _SHARE_THRESHOLD:
        yield model
        return
    with TemporaryDirectory(prefix="nwkit-count-workers-") as directory:
        counts_path = Path(directory) / "counts.npy"
        missing_path = Path(directory) / "missing.npy"
        np.save(counts_path, model.counts, allow_pickle=False)
        missing = np.lib.format.open_memmap(
            missing_path,
            mode="w+",
            dtype=bool,
            shape=(len(model.children), len(model.counts)),
        )
        for node, row in model.subtree_missing.items():
            missing[node] = row
        del missing
        worker = model._independent_transition_cache()
        worker.counts = np.empty((0, 0))
        worker.subtree_missing = {}
        worker._profile_counts = None
        worker._profile_layout = None
        worker._emission_cache = None
        yield MappedObservations(worker, counts_path, missing_path)


def _initialize(initializer, source, args):
    model = source.attach() if isinstance(source, MappedObservations) else source
    initializer(model, *args)


@contextmanager
def relaxed_pool(workers, initializer, model, *args):
    with (
        _shared_observations(model) as source,
        ProcessPoolExecutor(
            max_workers=workers,
            mp_context=get_context("spawn"),
            initializer=_initialize,
            initargs=(initializer, source, args),
        ) as executor,
    ):
        yield executor

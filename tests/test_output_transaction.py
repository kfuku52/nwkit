import gzip
import os
import stat
from pathlib import Path

import pytest

from nwkit import output_transaction as output_module
from nwkit.output_transaction import output_transaction


def test_tree_compression_does_not_wrap_other_staged_outputs(tmp_path):
    import pandas as pd

    from nwkit.table_output import write_table_output

    tree, binary, table = (
        tmp_path / name for name in ("tree.gz", "raw.gz", "table.tsv.gz")
    )
    raw = b"\x00\xff\x1f\x8b"
    with output_transaction([tree, binary, table]) as staged:
        output_module.write_tree_text(staged[tree], "(A,B);")
        staged.write_bytes(binary, raw)
        write_table_output(
            pd.DataFrame({"id": ["A"]}), staged[table], compression_path=table
        )
    assert gzip.decompress(tree.read_bytes()) == b"(A,B);"
    assert binary.read_bytes() == raw
    assert gzip.decompress(table.read_bytes()).splitlines() == [b"id", b"A"]


@pytest.mark.parametrize("as_path", [str, Path])
def test_tree_bundle_inside_transaction_reuses_verified_stages(tmp_path, as_path):
    import pandas as pd

    from nwkit.tree_outputs import write_tree_with_tables
    from nwkit.util import read_tree
    from tests.helpers import make_args

    tree, report = tmp_path / "out.nwk.gz", tmp_path / "report.tsv"
    with output_transaction([tree, report]) as staged:
        write_tree_with_tables(
            read_tree("(A,B);", 1, True),
            make_args(outfile=as_path(staged[tree])),
            format=1,
            tables=[(staged[report], pd.DataFrame({"id": [1]}))],
        )
        assert not tree.exists() and not report.exists()
    assert gzip.decompress(tree.read_bytes()) == b"(A,B);"
    assert report.read_text() == "id\n1\n"


@pytest.mark.skipif(os.name == "nt", reason="symlink creation may need privileges")
def test_nested_tree_protects_source_from_companion_stage(tmp_path):
    from nwkit.util import read_tree, write_tree
    from tests.helpers import make_args

    storage, link = tmp_path / "data", tmp_path / "input.gz"
    original = gzip.compress(b"(A,B);")
    storage.write_bytes(original)
    link.symlink_to(storage)
    out = tmp_path / "out"
    with pytest.raises(ValueError, match="overwrite"):
        with output_transaction([out, storage]) as staged:
            staged.write_text(storage, lambda h: h.write("report"))
            args = make_args(infile=link, outfile=staged[out])
            write_tree(read_tree(link, 1, True), args, format=1)
    assert storage.read_bytes() == original and not out.exists()
    assert set(tmp_path.iterdir()) == {storage, link}


@pytest.mark.skipif(os.name != "posix", reason="POSIX symlink traversal")
def test_missing_symlink_component_cannot_overwrite_file(tmp_path):
    storage = tmp_path / "data"
    storage.write_bytes(b"old")
    link = tmp_path / "tree.gz"
    link.symlink_to("missing/../data")
    with pytest.raises(FileNotFoundError):
        output_module.write_tree_text(link, "(A,B);")
    assert storage.read_bytes() == b"old"
    assert set(tmp_path.iterdir()) == {storage, link}


def test_gzip_output_checks_directory_before_dotdot(tmp_path, monkeypatch):
    marker = tmp_path / "marker"
    marker.write_bytes(b"regular")
    directory = tmp_path / "directory"
    directory.mkdir()
    tree = tmp_path / "tree.gz"
    tree.write_bytes(b"previous")
    invalid = marker / ".." / tree.name
    valid = directory / ".." / tree.name
    original_stat = os.stat

    def windows_stat(path, *args, **kwargs):
        # Windows can collapse ".." before checking the preceding component.
        if path in (str(invalid), str(valid)):
            path = os.path.normpath(path)
        return original_stat(path, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(os, "stat", windows_stat)
        with pytest.raises(NotADirectoryError, match="directory"):
            output_module.write_tree_text(invalid, "(A,B);")
        assert tree.read_bytes() == b"previous"
        output_module.write_tree_text(valid, "(A,B);")
    assert gzip.decompress(tree.read_bytes()) == b"(A,B);"


def test_committed_targets_are_scoped_to_each_audit(tmp_path):
    def publish(name):
        path = tmp_path / name
        output_module.write_text_output(path, lambda handle: handle.write(name))
        return str(path.resolve())

    with output_module._track_committed_targets() as outer:
        first = publish("first")
        with pytest.raises(ValueError, match="late error"):
            with output_module._track_committed_targets() as inner:
                diagnostic = publish("diagnostic")
                raise ValueError("late error")
        last = publish("last")
    publish("untracked")
    assert outer == {first, last}
    assert inner == {diagnostic}


@pytest.mark.parametrize("fail_after_replace", [False, True])
def test_commit_failure_recovers_existing_and_new_outputs(
    monkeypatch, tmp_path, fail_after_replace
):
    existing, new = tmp_path / "old.txt", tmp_path / "new.txt"
    existing.write_text("original")
    original_replace = output_module.replace_output
    calls = 0

    def fail_second(source, target):
        nonlocal calls
        calls += 1
        if calls == 2:
            if fail_after_replace:
                original_replace(source, target)
            raise OSError("injected commit failure")
        original_replace(source, target)

    monkeypatch.setattr(output_module, "replace_output", fail_second)
    with pytest.raises(OSError, match="injected commit failure"):
        with output_transaction([existing, new]) as staged:
            Path(staged[existing]).write_text("replacement")
            Path(staged[new]).write_text("new output")
    assert existing.read_text() == "original"
    assert not new.exists()
    assert set(tmp_path.iterdir()) == {existing}


def test_restore_failure_keeps_recovery_backups(monkeypatch, tmp_path):
    targets = [tmp_path / "first.txt", tmp_path / "second.txt"]
    for target in targets:
        target.write_text("original")
    original_replace = output_module.replace_output
    calls = 0

    def fail_commit_and_restore(source, target):
        nonlocal calls
        calls += 1
        if calls >= 2:
            raise OSError("injected failure")
        original_replace(source, target)

    monkeypatch.setattr(output_module, "replace_output", fail_commit_and_restore)
    with pytest.raises(RuntimeError, match="backup files were preserved"):
        with output_transaction(targets) as staged:
            for path in staged.values():
                Path(path).write_text("replacement")
    backups = list(tmp_path.glob(".*.backup.*"))
    assert len(backups) == 2
    assert all(path.read_text() == "original" for path in backups)
    assert not list(tmp_path.glob(".*.stage.*"))
    assert not list(tmp_path.glob("*.lock"))


def test_recovery_continues_when_one_target_cannot_be_restored(monkeypatch, tmp_path):
    first, second = tmp_path / "first", tmp_path / "second"
    for path in (first, second):
        path.write_text("original")
    original_replace = output_module.replace_output

    def fail_one_restore(source, target):
        if ".backup." in str(source) and str(target) == str(second):
            raise PermissionError("second target cannot be restored")
        original_replace(source, target)

    def fail_after_install():
        raise OSError("commit callback failed")

    monkeypatch.setattr(output_module, "replace_output", fail_one_restore)
    with pytest.raises(RuntimeError, match="backup files were preserved"):
        with output_transaction(
            [first, second], after_install=fail_after_install
        ) as staged:
            for path in staged.values():
                Path(path).write_text("new")
    assert first.read_text() == "original"
    assert second.read_text() == "new"
    backups = list(tmp_path.glob(".*.backup.*"))
    assert len(backups) == 1
    assert backups[0].read_text() == "original"


def test_staging_failure_does_not_change_either_target(tmp_path):
    paths = [tmp_path / "first", tmp_path / "second"]
    for path in paths:
        path.write_text("original")
    with pytest.raises(OSError, match="write failure"):
        with output_transaction(paths) as staged:
            Path(staged[paths[0]]).write_text("partial")
            raise OSError("write failure")
    assert all(path.read_text() == "original" for path in paths)
    assert set(tmp_path.iterdir()) == set(paths)


def test_all_destinations_are_validated_before_staging(tmp_path):
    original = tmp_path / "original"
    original.write_text("original")
    with pytest.raises(ValueError, match="regular file"):
        with output_transaction([original, tmp_path]):
            pytest.fail("invalid target was accepted")
    assert original.read_text() == "original"
    assert set(tmp_path.iterdir()) == {original}


@pytest.fixture
def linked_parent(tmp_path):
    nested = tmp_path / "other" / "nested"
    nested.mkdir(parents=True)
    link = tmp_path / "link"
    try:
        link.symlink_to(nested, target_is_directory=True)
    except OSError as exc:
        if os.name == "nt" and getattr(exc, "winerror", None) == 1314:
            pytest.skip("Windows requires a privilege to create directory symlinks")
        raise
    return link / ".."


@pytest.mark.parametrize("follow_symlinks", [True, False])
def test_validate_output_targets_rejects_same_staged_file(
    tmp_path, linked_parent, follow_symlinks
):
    direct = tmp_path / "result"
    indirect = linked_parent / "result"
    other = tmp_path / "other" / "result"
    direct.write_text("original")
    other.write_text("other")
    assert not direct.samefile(other)
    if os.name == "posix":
        assert indirect.samefile(other)

    with pytest.raises(ValueError, match="Output paths must be distinct") as error:
        output_module.validate_output_targets(
            [direct, indirect], follow_symlinks=follow_symlinks
        )
    assert str(indirect) in str(error.value)
    assert direct.read_text() == "original"
    assert other.read_text() == "other"


def test_staged_collision_precedes_parent_creation_and_locks(
    tmp_path, linked_parent, monkeypatch
):
    def unexpected(*args, **kwargs):
        pytest.fail("colliding outputs reached locking or staging")

    monkeypatch.setattr("nwkit.util.acquire_exclusive_lock", unexpected)
    monkeypatch.setattr(output_module, "_new_stage", unexpected)
    paths = [tmp_path / "new" / "result", linked_parent / "new" / "result"]
    with pytest.raises(ValueError, match="Output paths must be distinct"):
        with output_transaction(paths, create_parents=True):
            pytest.fail("colliding outputs were accepted")
    assert not (tmp_path / "new").exists()
    assert not (tmp_path / "other" / "new").exists()


@pytest.mark.skipif(os.name != "posix", reason="POSIX symlink traversal")
def test_gzip_companion_checked_before_staging(tmp_path, linked_parent, monkeypatch):
    import pandas as pd

    from nwkit.tree_outputs import write_tree_with_tables
    from nwkit.util import read_tree
    from tests.helpers import make_args

    def unexpected(*args, **kwargs):
        pytest.fail("ambiguous companion reached locking or staging")

    monkeypatch.setattr("nwkit.util.acquire_exclusive_lock", unexpected)
    monkeypatch.setattr(output_module, "_new_stage", unexpected)
    tree = tmp_path / "new" / "tree.gz"
    direct = tmp_path / "report.tsv"
    other = tmp_path / "other" / direct.name
    direct.write_bytes(b"previous")
    other.write_bytes(b"other")
    with pytest.raises(ValueError, match="ambiguous"):
        write_tree_with_tables(
            read_tree("(A,B);", 1, True),
            make_args(outfile=tree),
            format=1,
            tables=[(linked_parent / direct.name, pd.DataFrame({"x": [1]}))],
            create_table_parents=True,
        )
    assert direct.read_bytes() == b"previous" and other.read_bytes() == b"other"
    assert not tree.parent.exists()


def test_distinct_staged_outputs_keep_original_keys(tmp_path, linked_parent):
    indirect = linked_parent / "result"
    other = tmp_path / "other" / "result"
    other.write_text("original")
    if os.name == "posix":
        assert indirect.samefile(other)
    second = str(other)
    with output_transaction([indirect, second]) as staged:
        assert set(staged) == {indirect, second}
        staged.write_bytes(indirect, b"first")
        staged.write_bytes(second, b"second")
    assert (tmp_path / "result").read_bytes() == b"first"
    assert other.read_bytes() == b"second"


@pytest.mark.skipif(os.name == "nt", reason="POSIX permission bits")
def test_transaction_preserves_modes_and_obeys_umask(tmp_path):
    existing, new = tmp_path / "existing", tmp_path / "new"
    existing.write_text("old")
    existing.chmod(0o640)
    previous = os.umask(0o027)
    try:
        with output_transaction([existing, new]) as staged:
            for path in staged.values():
                Path(path).write_text("replacement")
    finally:
        os.umask(previous)
    assert stat.S_IMODE(existing.stat().st_mode) == 0o640
    assert stat.S_IMODE(new.stat().st_mode) == 0o640


@pytest.mark.skipif(os.name == "nt", reason="symlink creation may need privileges")
def test_transaction_preserves_output_symlink_and_detects_staging_alias(tmp_path):
    target, alias, victim = [tmp_path / name for name in ("target", "alias", "victim")]
    target.write_text("old")
    victim.write_text("untouched")
    alias.symlink_to(target)
    with output_transaction([alias]) as staged:
        Path(staged[alias]).write_text("updated")
    assert alias.is_symlink()
    assert target.read_text() == "updated"
    with pytest.raises((OSError, RuntimeError)):
        with output_transaction([target]) as staged:
            path = Path(staged[target])
            path.unlink()
            path.symlink_to(victim)
    assert victim.read_text() == "untouched"
    assert target.read_text() == "updated"


def test_stdout_failure_recovers_files(tmp_path):
    target = tmp_path / "output"
    target.write_text("original")

    def broken_stdout():
        raise BrokenPipeError("stdout closed")

    with pytest.raises(BrokenPipeError):
        with output_transaction([target], after_install=broken_stdout) as staged:
            Path(staged[target]).write_text("new")
    assert target.read_text() == "original"


def test_staging_flush_has_write_access_for_windows(monkeypatch, tmp_path):
    original_fsync = os.fsync

    def writable_fsync(descriptor):
        # FlushFileBuffers requires write access; exercise that contract on
        # POSIX too, without changing the staged bytes.
        os.write(descriptor, b"")
        original_fsync(descriptor)

    monkeypatch.setattr(os, "fsync", writable_fsync)
    destination = tmp_path / "result"
    with output_transaction([destination]) as staged:
        Path(staged[destination]).write_text("complete")
    assert destination.read_text() == "complete"


def test_regression_rejects_a_replaced_stage_before_writing_through_it(
    monkeypatch, tmp_path
):
    import pandas as pd

    from nwkit.regression_pipeline import _write_dataframes_transactionally

    first, second, victim = (tmp_path / name for name in ("first", "second", "victim"))
    for path in (first, second, victim):
        path.write_text("original")
    original_stage = output_module._new_stage

    def replace_stage(target):
        stage = original_stage(target)
        if os.path.basename(target) == second.name:
            os.remove(stage.path)
            os.link(victim, stage.path)
        return stage

    monkeypatch.setattr(output_module, "_new_stage", replace_stage)
    with pytest.raises(RuntimeError, match="staging file was replaced"):
        _write_dataframes_transactionally(
            [
                (str(first), pd.DataFrame({"value": [1]})),
                (str(second), pd.DataFrame({"value": [2]})),
            ]
        )
    assert all(path.read_text() == "original" for path in (first, second, victim))
    assert set(tmp_path.iterdir()) == {first, second, victim}

import copy
import os
import shutil
import stat
import sys
import tempfile
from bisect import bisect_left
from typing import Any

from nwkit.file_paths import validate_outputs_do_not_replace_inputs
from nwkit.output_transaction import (
    commit_outputs,
    new_output_mode,
    output_transaction,
    tree_output_stream,
    validate_gzip_tree_paths,
)
from nwkit.util import (
    copy_tree_iteratively,
    read_seqs,
    read_tree,
    remove_singleton,
    tree_output_files,
    validate_distinct_output_paths,
    validate_unique_named_leaves,
    write_seqs,
    write_tree,
)

TRIE_TERM = "__TERM__"


def get_leaf_names(tree, option_name="tree input"):
    validate_unique_named_leaves(
        tree,
        option_name=option_name,
        context=" for 'intersection'",
    )
    leaf_names = list(tree.leaf_names())
    return leaf_names


def get_seq_names(seqs):
    seq_names = [s.name for s in seqs]
    is_unique = len(seq_names) == len(set(seq_names))
    if not is_unique:
        raise ValueError("Sequence names are not unique.")
    return seq_names


def get_new_seqs(seqs, seqs_to_remove):
    seqs_to_remove = set(seqs_to_remove)
    return [seq for seq in seqs if seq.name not in seqs_to_remove]


def match_complete(a1, a2):
    return a1 == a2


def match_prefix(a1, a2):
    return a1.startswith(a2) or a2.startswith(a1)


def match_backward(a1, a2):
    return a1.endswith(a2) or a2.endswith(a1)


def build_prefix_trie(arr):
    trie: dict[str, Any] = {}
    for item in arr:
        node = trie
        for ch in item:
            node = node.setdefault(ch, dict())
        node[TRIE_TERM] = True
    return trie


def has_prefix_relation(item, trie):
    node = trie
    if TRIE_TERM in node:
        return True
    for ch in item:
        node = node.get(ch)
        if node is None:
            return False
        if TRIE_TERM in node:
            return True
    if TRIE_TERM in node:
        return len(node) > 1
    return len(node) > 0


def validate_labels_for_partial_match(arr, mode):
    has_missing = any(item is None for item in arr)
    if has_missing:
        raise ValueError(
            "Missing labels are not supported with '--match {}'.".format(mode)
        )
    return [str(item) for item in arr]


def _remove_names_without_prefix_match(
    names: list[str], candidates: list[str], *, reverse: bool
) -> list[str]:
    keys = (label[::-1] for label in candidates) if reverse else candidates
    prefixes: list[str] = []
    for label in sorted(keys):
        # A stored prefix covers all matches of its extensions.
        if not prefixes or not label.startswith(prefixes[-1]):
            prefixes.append(label)

    unmatched = []
    for name in names:
        label = name[::-1] if reverse else name
        index = bisect_left(prefixes, label)
        # After removing extensions, only the two neighbors can match.
        if (index and label.startswith(prefixes[index - 1])) or (
            index < len(prefixes) and prefixes[index].startswith(label)
        ):
            continue
        unmatched.append(name)
    return unmatched


def get_remove_names(arr1, arr2, match):
    if match == "complete":
        arr2_set = set(arr2)
        return [a1 for a1 in arr1 if a1 not in arr2_set]
    if match in ("prefix", "backward"):
        arr1 = validate_labels_for_partial_match(arr1, mode=match)
        arr2 = validate_labels_for_partial_match(arr2, mode=match)
        return _remove_names_without_prefix_match(
            arr1, arr2, reverse=match == "backward"
        )
    raise ValueError("Unsupported match mode: {}".format(match))


def _resolve_output_target(target):
    if target == "-":
        return target
    if os.path.islink(target):
        resolved = os.path.realpath(target)
        if os.path.islink(resolved):
            raise ValueError(
                "Output path contains an unresolved symbolic-link cycle: '{}'.".format(
                    target
                )
            )
        return resolved
    return target


def _regular_output_stat(target):
    try:
        target_stat = os.stat(target)
    except FileNotFoundError:
        return None
    if not stat.S_ISREG(target_stat.st_mode):
        raise ValueError(
            "Existing output target must be a regular file: '{}'.".format(target)
        )
    return target_stat


def _stage_file(target, writer):
    if target == "-":
        directory = None
        prefix = ".nwkit-intersection-stdout-"
    else:
        absolute_target = os.path.abspath(target)
        directory = os.path.dirname(absolute_target)
        os.makedirs(directory, exist_ok=True)
        prefix = ".{}.".format(os.path.basename(absolute_target))
    initial_fd, staged_path = tempfile.mkstemp(prefix=prefix, dir=directory)
    fd: int | None = initial_fd
    staged_stat = os.fstat(initial_fd)
    staged_read_fd = None
    output_mode = None
    try:
        with os.fdopen(initial_fd, "w+", encoding="utf-8", newline="") as staged_handle:
            fd = None
            writer(staged_handle)
            staged_handle.flush()
            os.fsync(staged_handle.fileno())
            if target != "-":
                target_stat = _regular_output_stat(target)
            else:
                target_stat = None
            if target_stat is not None:
                output_mode = stat.S_IMODE(target_stat.st_mode)
            elif target != "-":
                output_mode = new_output_mode(directory)
            else:
                output_mode = None
            if output_mode is not None and hasattr(os, "fchmod"):
                os.fchmod(staged_handle.fileno(), output_mode)
            if target == "-":
                # Keep an independent descriptor for the commit. Reopening the
                # pathname after validation would let a local attacker replace
                # it with a symlink and make us copy an unrelated file.
                staged_read_fd = os.dup(staged_handle.fileno())
        path_stat = os.lstat(staged_path)
        if (
            not stat.S_ISREG(path_stat.st_mode)
            or path_stat.st_dev != staged_stat.st_dev
            or path_stat.st_ino != staged_stat.st_ino
        ):
            raise RuntimeError("Intersection staging file was replaced before commit.")
        if output_mode is not None and not hasattr(os, "fchmod"):
            # POSIX mode bits have no exact Windows equivalent. Apply the best
            # available pathname operation only after verifying the random
            # staging name, then verify that it still names our file.
            os.chmod(staged_path, output_mode)
            path_stat = os.lstat(staged_path)
            if (
                not stat.S_ISREG(path_stat.st_mode)
                or path_stat.st_dev != staged_stat.st_dev
                or path_stat.st_ino != staged_stat.st_ino
            ):
                raise RuntimeError(
                    "Intersection staging file was replaced before commit."
                )
    except BaseException:
        if fd is not None:
            os.close(fd)
        if staged_read_fd is not None:
            os.close(staged_read_fd)
        if os.path.lexists(staged_path):
            os.remove(staged_path)
        raise
    return {
        "path": staged_path,
        "read_fd": staged_read_fd,
    }


def _commit_staged_outputs(staged_outputs):
    def write_stdout():
        for target, staged in staged_outputs:
            if target != "-":
                continue
            os.lseek(staged["read_fd"], 0, os.SEEK_SET)
            with os.fdopen(os.dup(staged["read_fd"]), encoding="utf-8") as handle:
                shutil.copyfileobj(handle, sys.stdout, length=1024 * 1024)
        sys.stdout.flush()

    try:
        commit_outputs(
            [
                (os.path.abspath(target), staged["path"])
                for target, staged in staged_outputs
                if target != "-"
            ],
            after_install=write_stdout,
        )
    finally:
        for _, staged in staged_outputs:
            if staged["read_fd"] is not None:
                os.close(staged["read_fd"])
                staged["read_fd"] = None
            if os.path.lexists(staged["path"]):
                os.remove(staged["path"])


def _write_fasta_stage(handle, seqout, records, seqformat):
    if str(seqout).lower().endswith(".gz"):
        import gzip
        import io

        with (
            gzip.GzipFile(
                fileobj=handle.buffer, mode="wb", mtime=0, filename="", compresslevel=1
            ) as gz,
            io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream,
        ):
            write_seqs(records, stream, seqformat)
    else:
        write_seqs(records=records, outfile=handle, seqformat=seqformat, quiet=False)


def _write_outputs_atomically(tree, args, new_seqs, seqout):
    validate_gzip_tree_paths(
        (args.infile, getattr(args, "infile2", None)),
        (seqout,) if new_seqs is not None and seqout != "-" else (),
        tree_output=args.outfile if args.outfile != "-" else None,
        file_inputs=tree_output_files(args),
    )
    staged_outputs = []
    try:
        tree_args = copy.copy(args)
        tree_target = _resolve_output_target(args.outfile)

        def write_staged_tree(handle):
            with tree_output_stream(handle, args.outfile) as stream:
                tree_args.outfile = stream
                write_tree(tree, tree_args, format=args.outformat)

        staged_tree = _stage_file(
            tree_target,
            write_staged_tree,
        )
        staged_outputs.append((tree_target, staged_tree))
        if new_seqs is not None:
            seq_target = _resolve_output_target(seqout)
            staged_seq = _stage_file(
                seq_target,
                lambda handle: _write_fasta_stage(
                    handle, seqout, new_seqs, args.seqformat
                ),
            )
            staged_outputs.append((seq_target, staged_seq))
        _commit_staged_outputs(staged_outputs)
    except BaseException:
        for _, staged in staged_outputs:
            staged_path = staged["path"]
            if staged["read_fd"] is not None:
                os.close(staged["read_fd"])
                staged["read_fd"] = None
            if os.path.lexists(staged_path):
                os.remove(staged_path)
        raise


def intersection_main(args):
    infile2 = getattr(args, "infile2", "")
    seqin = getattr(args, "seqin", "")
    has_infile2 = infile2 not in (None, "")
    has_seqin = seqin not in (None, "")
    if has_infile2 == has_seqin:
        raise ValueError("Specify exactly one of '--infile2' or '--seqin'.")
    seqout_path = args.seqout if args.seqout != "" else "-"
    validate_distinct_output_paths(
        [
            ("--outfile", getattr(args, "outfile", None)),
            ("--seqout", seqout_path if has_seqin else None),
        ]
    )
    if has_seqin and (args.outfile == "-") and (seqout_path == "-"):
        raise ValueError(
            "Tree and sequence outputs cannot both be written to stdout. "
            "Set '--outfile' or '--seqout' to a file path."
        )
    tree = read_tree(
        args.infile,
        args.format,
        args.quoted_node_names,
        rooted=getattr(args, "input_rooted", "auto"),
    )
    if getattr(args, "drop_internal_support", False):
        from nwkit.drop import clear_internal

        clear_internal(tree, names=False)
    leaf_names = get_leaf_names(tree, option_name="--infile")
    if has_infile2:
        tree2 = read_tree(
            infile2,
            args.format2,
            args.quoted_node_names,
            rooted=getattr(args, "infile2_rooted", "auto"),
        )
        leaf_names2 = get_leaf_names(tree2, option_name="--infile2")
        seq_names = []
        new_seqs = None
    else:
        leaf_names2 = []
        seqs = read_seqs(seqfile=seqin, seqformat=args.seqformat, quiet=False)
        seq_names = get_seq_names(seqs)
        if args.match == "complete":
            reference_names = set(leaf_names)
            reference_names.update(leaf_names2)
            seqs_to_remove = [name for name in seq_names if name not in reference_names]
        else:
            seqs_to_remove = get_remove_names(
                seq_names, leaf_names + leaf_names2, match=args.match
            )
        new_seqs = get_new_seqs(seqs, seqs_to_remove)
    if args.match == "complete":
        retained_names = set(seq_names)
        retained_names.update(leaf_names2)
        leaves_to_remove = {name for name in leaf_names if name not in retained_names}
    else:
        leaves_to_remove = set(
            get_remove_names(leaf_names, seq_names + leaf_names2, match=args.match)
        )
    tree = _restrict_tree(tree, leaf_names, leaves_to_remove)
    _write_outputs_atomically(tree, args, new_seqs, seqout_path)


def _restrict_tree(tree, leaf_names, leaves_to_remove):
    if len(leaves_to_remove) == len(leaf_names):
        raise ValueError(
            "No overlap was found. Check tree and sequence labels in the input files."
        )
    for leaf in tree.leaves():
        if leaf.name in leaves_to_remove:
            leaf.delete(preserve_branch_length=True)
    # Restricting tips can leave unary internal nodes, including a singleton
    # root. They do not represent splits in the restricted tree.
    return remove_singleton(tree, verbose=False, preserve_branch_length=True)


def write_subtree_bundle(selected, args):
    """Run two exact intersections without serializing the intermediate inputs."""
    outputs = [
        ("--outfile", args.outfile),
        ("--tree-out", args.tree_out),
        ("--seqout", args.seqout),
    ]
    validate_distinct_output_paths(outputs)
    validate_outputs_do_not_replace_inputs(
        [
            ("--infile", args.infile),
            ("--infile2", args.infile2),
            ("--seqin", args.seqin),
            ("--species-map-tsv", getattr(args, "species_map_tsv", None)),
        ],
        outputs,
    )
    # The MRCA may still be attached to a larger tree. Prune only its descendants.
    tree = copy_tree_iteratively(selected)
    companion = read_tree(args.infile2, "auto", args.quoted_node_names)
    records = read_seqs(seqfile=args.seqin, seqformat="fasta", quiet=False)
    names = set(get_seq_names(records))
    tips = set(get_leaf_names(tree, "--infile"))
    other = set(get_leaf_names(companion, "--infile2"))
    retained = tips & names
    tree = _restrict_tree(tree, tips, tips - retained)
    companion = _restrict_tree(companion, other, other - retained)
    final = get_new_seqs(records, names - (retained & other))
    with output_transaction([path for _, path in outputs]) as staged:
        for target, result in ((args.outfile, tree), (args.tree_out, companion)):
            tree_args = copy.copy(args)
            tree_args.outfile = staged[target]
            write_tree(result, tree_args, format=args.outformat)
        staged.write_text(
            args.seqout,
            lambda handle: _write_fasta_stage(handle, args.seqout, final, "fasta"),
        )

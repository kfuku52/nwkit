import re
import sys

from nwkit.reconciliation_properties import (
    preserve_collapsed_event_boundaries,
    preserve_pruning_event_boundaries,
)
from nwkit.util import get_tree_property_names, read_tree, remove_singleton, write_tree


def _output_properties(tree, args):
    if not getattr(args, "preserve_properties", False):
        return None
    return get_tree_property_names(tree)


def _prune_matcher(args):
    path = getattr(args, "keep_file", None)
    if not path:
        pattern = re.compile(args.pattern)
        return lambda name: (pattern.fullmatch(name) is not None) != args.invert_match
    if args.invert_match or args.pattern != ".*":
        raise ValueError(
            "--keep-file cannot be combined with --pattern or --invert-match."
        )
    from nwkit.file_paths import validate_outputs_do_not_replace_inputs

    if args.outfile != "-":
        validate_outputs_do_not_replace_inputs(
            [("--keep-file", path)], [("--outfile", args.outfile)]
        )
    with open(path, encoding="utf-8") as stream:
        ids = {line.strip() for line in stream if line.strip()}
    if not ids:
        raise ValueError("--keep-file must contain at least one leaf ID.")
    return lambda name: name not in ids


def prune_main(args):
    tree = read_tree(
        args.infile,
        args.format,
        args.quoted_node_names,
        rooted=getattr(args, "input_rooted", "auto"),
    )
    should_prune = _prune_matcher(args)
    clean_root = getattr(args, "clean_root", False)
    prune_flags = dict()
    leaf_nodes = list(tree.leaves())
    pruned_leaf_names = list()
    for leaf in leaf_nodes:
        flag_prune = should_prune(leaf.name or "")
        prune_flags[leaf] = flag_prune
        if flag_prune:
            pruned_leaf_names.append(leaf.name)
    if pruned_leaf_names:
        sys.stderr.write("".join(f"Pruning {name}\n" for name in pruned_leaf_names))
    if len(pruned_leaf_names) == len(leaf_nodes):
        raise ValueError(
            "All leaves would be pruned. Update --pattern/--invert-match to retain at least one leaf."
        )
    if len(pruned_leaf_names) == 0 and not clean_root:
        write_tree(
            tree,
            args,
            format=args.outformat,
            props=_output_properties(tree, args),
        )
        return
    for node in tree.traverse(strategy="postorder"):
        if node.is_leaf:
            continue
        prune_flags[node] = all(
            prune_flags.get(child, False) for child in node.get_children()
        )
    if pruned_leaf_names and getattr(args, "preserve_properties", False):
        preserve_pruning_event_boundaries(tree, prune_flags)
    for node in list(tree.traverse(strategy="postorder")):
        if node.is_root:
            continue
        if prune_flags.get(node, False):
            node.delete(preserve_branch_length=True)
    if getattr(args, "preserve_properties", False):
        preserve_collapsed_event_boundaries(tree)
    if clean_root and not pruned_leaf_names:
        tree.dist = None
    tree = remove_singleton(tree, verbose=False, preserve_branch_length=True)
    if clean_root and pruned_leaf_names:
        tree.dist = None
    write_tree(
        tree,
        args,
        format=args.outformat,
        props=_output_properties(tree, args),
    )

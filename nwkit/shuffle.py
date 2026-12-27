import random
import sys

import ete4

from nwkit.rf_distance import robinson_foulds
from nwkit.rooting_state import copy_rooting_info
from nwkit.util import (
    TREE_FORMAT_PROP,
    copy_tree_iteratively,
    is_rooted,
    read_tree,
    write_tree,
)


def get_shuffled_branch_lengths(nodes):
    branch_lengths = [n.dist for n in nodes]
    random.shuffle(branch_lengths)
    return branch_lengths


def _shuffle_topology(tree, shuffle_labels):
    names = list(tree.leaf_names())
    new_tree = ete4.Tree()
    new_tree.populate(size=len(names))
    new_tree.dist = 0
    branches = list(new_tree.descendants())

    # Keep the original draw sizes and discarded first draw for seeded results.
    # A placeholder distinguishes the stem from real missing or zero lengths.
    stem = object()
    pool = [stem, *(node.dist for node in tree.descendants())]
    random.shuffle(pool)
    lengths = random.sample(pool * 2, len(branches) + 1)[1:]
    random.shuffle(lengths)

    # Reserve the label permutation before any redraw so toggling --label
    # cannot change lengths, and a redraw cannot change seeded labels.
    random.shuffle(names)
    if stem in lengths:
        pool.remove(stem)
        lengths = random.sample(pool * 2, len(branches))

    for node, length in zip(branches, lengths, strict=True):
        node.dist = length
    for leaf, name in zip(
        new_tree.leaves(), names if shuffle_labels else tree.leaf_names(), strict=True
    ):
        leaf.name = name
    copy_rooting_info(tree, new_tree)
    # New internal nodes lack names and support, and resampling can move
    # lengths between leaves and internal nodes.
    fmt = tree.props[TREE_FORMAT_PROP]
    new_tree.props[TREE_FORMAT_PROP] = 0 if fmt in {2, 3, 4, 6, 7, 8} else fmt
    return new_tree


def print_rf_dist(tree1, tree2):
    leaf_names1 = list(tree1.leaf_names())
    leaf_names2 = list(tree2.leaf_names())
    all_leaf_names = leaf_names1 + leaf_names2
    if any((name is None) or (str(name).strip() == "") for name in all_leaf_names):
        sys.stderr.write(
            "Skipping RF distance: leaf names must be non-empty for RF calculation.\n"
        )
        return
    if (len(leaf_names1) != len(set(leaf_names1))) or (
        len(leaf_names2) != len(set(leaf_names2))
    ):
        sys.stderr.write(
            "Skipping RF distance: duplicated leaf names are not supported for RF calculation.\n"
        )
        return
    use_unrooted_rf = (not is_rooted(tree1)) or (not is_rooted(tree2))
    rf, rf_max = robinson_foulds(tree1, tree2, rooted=not use_unrooted_rf)
    sys.stderr.write(
        "Robinson-Foulds distance = {:,} (max = {:,})\n".format(rf, rf_max)
    )


def shuffle_main(args):
    seed = getattr(args, "seed", None)
    random_state = random.getstate() if seed is not None else None
    if seed is not None:
        random.seed(seed)
    try:
        tree = read_tree(
            args.infile,
            args.format,
            args.quoted_node_names,
            rooted=getattr(args, "input_rooted", "auto"),
        )
        tree_original = copy_tree_iteratively(tree)
        if args.topology:
            tree = _shuffle_topology(tree, args.label)
        else:
            if args.branch_length:
                nodes = list(tree.descendants())
                branch_lengths = get_shuffled_branch_lengths(nodes)
                for node, new_bl in zip(nodes, branch_lengths, strict=True):
                    node.dist = new_bl
            if args.label:
                leaf_nodes = list(tree.leaves())
                leaf_names = [leaf.name for leaf in leaf_nodes]
                random.shuffle(leaf_names)
                for leaf, new_name in zip(leaf_nodes, leaf_names, strict=True):
                    leaf.name = new_name
        print_rf_dist(tree1=tree_original, tree2=tree)
        write_tree(tree, args, format=args.outformat)
    finally:
        if random_state is not None:
            random.setstate(random_state)

from nwkit.util import (
    get_target_nodes,
    get_tree_property_names,
    read_tree,
    write_tree_with_roundtrip_lengths,
)


def clear_internal(tree, *, names=True):
    for node in get_target_nodes(tree, "intnode"):
        if names:
            node.name = None
        node.support = None


def drop_main(args):
    tree = read_tree(
        args.infile,
        args.format,
        args.quoted_node_names,
        rooted=getattr(args, "input_rooted", "auto"),
    )
    nodes = get_target_nodes(tree=tree, target=args.target)
    placeholder = None if args.fill is None else args.fill
    numeric_placeholder = None
    if args.fill is not None and (args.support or args.length):
        try:
            numeric_placeholder = float(args.fill)
        except ValueError as exc:
            raise ValueError(
                "'--fill' must be numeric when '--support' or '--length' is enabled."
            ) from exc
    for node in nodes:
        if args.name:
            node.name = placeholder
        if args.support:
            node.support = (
                numeric_placeholder
                if (numeric_placeholder is not None)
                else placeholder
            )
        if args.length:
            node.dist = (
                numeric_placeholder
                if (numeric_placeholder is not None)
                else placeholder
            )
    output_properties = (
        get_tree_property_names(tree)
        if getattr(args, "preserve_properties", False)
        else None
    )
    write_tree_with_roundtrip_lengths(tree, args, props=output_properties)

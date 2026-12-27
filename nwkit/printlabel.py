import os

from nwkit.output_transaction import write_text_output
from nwkit.util import compile_label_pattern, get_target_nodes, read_tree


def printlabel_main(args):
    tree = read_tree(
        args.infile,
        args.format,
        args.quoted_node_names,
        rooted=getattr(args, "input_rooted", "auto"),
    )
    pattern = compile_label_pattern(args.pattern)
    nodes = get_target_nodes(tree=tree, target=args.target)
    lines = list()
    for node in nodes:
        if pattern.fullmatch(node.name or ""):
            if args.sister:
                sister_names = [s.name for s in node.get_sisters() if s.name]
                lines.append(" ".join(sister_names))
            else:
                lines.append(node.name or "")
    text = "".join(f"{line}\n" for line in lines)
    outfile = getattr(args, "outfile", "-")
    if outfile == "-":
        print(text, end="")
        return
    write_text_output(
        outfile, lambda handle: handle.write(text.replace("\n", os.linesep))
    )

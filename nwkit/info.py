import math
import os
from fractions import Fraction

from nwkit.output_transaction import write_text_output
from nwkit.species_parser import DEFAULT_SPECIES_PARSER, DEFAULT_SPECIES_REGEX
from nwkit.util import extract_species_label, read_tree


def _input_description(infile):
    if infile == "-":
        return "Tree input: stdin"
    if os.path.isfile(infile):
        return f"Tree file PATH: {os.path.realpath(infile)}"
    return "Tree input: inline text"


def _tree_length(lengths):
    if not lengths:
        return 0  # Preserve "0" for missing lengths and "0.0" for a zero sum.
    try:
        return math.fsum(lengths)
    except OverflowError:
        # A partial sum can overflow before later branches cancel it.
        try:
            return float(sum(map(Fraction, lengths)))
        except OverflowError as exc:
            raise ValueError(
                "Tree length is too large to represent as a finite float."
            ) from exc


def info_main(args):
    tree = read_tree(
        args.infile,
        args.format,
        args.quoted_node_names,
        rooted=getattr(args, "input_rooted", "auto"),
    )
    branch_lengths = []
    num_leaves = 0
    num_nodes = 0
    num_singleton_node = 0
    num_multifurcation_node = 0
    num_zero_branch_nodes = 0
    num_negative_branch_nodes = 0
    species_name_set = set()
    for node in tree.traverse():
        num_nodes += 1
        if node.is_leaf:
            num_leaves += 1
            species_name = extract_species_label(node.name, args=args)
            if species_name is None:
                species_name = str(node.name or "").strip()
            if species_name not in ["", None]:
                species_name_set.add(species_name)
        else:
            num_children = len(node.get_children())
            if num_children == 1:
                num_singleton_node += 1
            elif num_children > 2:
                num_multifurcation_node += 1
        length = node.dist
        if length is None:
            continue
        if not node.is_root:
            branch_lengths.append(length)
            if length == 0:
                num_zero_branch_nodes += 1
        if length < 0:
            num_negative_branch_nodes += 1
    tree_length = _tree_length(branch_lengths)
    species_names = sorted(species_name_set)
    num_species = len(species_names)
    lines = [
        _input_description(args.infile),
        f"Tree length: {tree_length}",
        f"Number of leaves: {num_leaves}",
        f"Number of nodes: {num_nodes}",
        f"Number of singleton nodes: {num_singleton_node}",
        f"Number of multifurcation nodes: {num_multifurcation_node}",
        f"Number of nodes with zero branch length: {num_zero_branch_nodes}",
        f"Number of nodes with negative branch length: {num_negative_branch_nodes}",
    ]
    if (
        getattr(args, "species_parser", DEFAULT_SPECIES_PARSER)
        == DEFAULT_SPECIES_PARSER
        and getattr(args, "species_map_tsv", None) in ["", None]
        and args.species_regex == DEFAULT_SPECIES_REGEX
    ):
        lines.append(
            f"Number of species in the leaf name convention of GENUS_SPECIES_GENEID: {num_species}"
        )
    elif getattr(args, "species_map_tsv", None) not in ["", None]:
        lines.append(f"Number of species parsed by --species-map-tsv: {num_species}")
    elif (
        getattr(args, "species_parser", DEFAULT_SPECIES_PARSER)
        != DEFAULT_SPECIES_PARSER
    ):
        lines.append(f"Number of species parsed by --species-parser: {num_species}")
    else:
        lines.append(f"Number of species parsed by --species-regex: {num_species}")
    lines.append(f"Species names: {', '.join(species_names)}")
    text = "\n".join(lines) + "\n"
    outfile = getattr(args, "outfile", "-")
    if outfile == "-":
        print(text, end="")
        return
    write_text_output(
        outfile, lambda handle: handle.write(text.replace("\n", os.linesep))
    )

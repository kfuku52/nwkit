"""Parser registration without numerical imports."""

from nwkit.radte_cli import sequence_threads

MODELS = ("GY+F3X4+G4", "GY+F3X4", "YN98+F+G4", "YN98+F")


def register_mapdnds(
    subparsers, tree_input, table_output, species, boolean, finite_float
):
    parser = subparsers.add_parser(
        "mapdnds",
        parents=[tree_input, table_output, species],
        help="Map expected synonymous and nonsynonymous substitutions and normalized branch dN/dS.",
    )
    parser.add_argument(
        "--alignment",
        required=True,
        metavar="FASTA",
        help="In-frame CDS FASTA matching the rooted tree (plain or .gz).",
    )
    parser.add_argument(
        "-m",
        "--model",
        type=str.upper,
        choices=MODELS,
        help="Default GY+F3X4+G4. YN98+F uses unsmoothed observed codon frequencies.",
    )
    parser.add_argument(
        "--sites",
        choices=["all", "complete"],
        help="Integrate ambiguous observations (default) or remove incomplete and stop columns.",
    )
    parser.add_argument(
        "--genetic-code",
        "--genetic_code",
        type=int,
        help="NCBI translation table (default 1).",
    )
    parser.add_argument(
        "--genetic-code-tsv",
        "--genetic_code_tsv",
        metavar="PATH",
        help="TSV with species and genetic_code overrides. All tips must use one code.",
    )
    parser.add_argument(
        "--remove-singleton",
        "--remove_singleton",
        type=boolean,
        default=False,
        metavar="yes|no",
        help="Collapse single-child nodes before fitting, preserving path lengths (default no).",
    )
    for name, description in [
        ("kappa", "transition/transversion multiplier"),
        ("omega", "shared nonsynonymous multiplier"),
        ("gamma-shape", "shape for +G4"),
    ]:
        flags = ["--" + name]
        if "-" in name:
            flags.append("--" + name.replace("-", "_"))
        parser.add_argument(
            *flags,
            type=finite_float,
            help=f"Fix the {description}. Otherwise estimate by ML.",
        )
    parser.add_argument(
        "--fixed-branches",
        "--fixed_branches",
        type=boolean,
        metavar="yes|no",
        default=False,
        help="Keep input branch lengths and require all model parameters (default no).",
    )
    parser.add_argument(
        "--threads",
        type=sequence_threads,
        default="auto",
        metavar="N|auto",
        help="Maximum CPU workers. Default auto selects up to 8 based on input size.",
    )
    parser.add_argument(
        "--fit-only",
        "--fit_only",
        type=boolean,
        metavar="yes|no",
        default=False,
        help="Estimate and save --model-out without mapping (default no).",
    )
    for name, description in [
        (
            "model-in",
            "Replay a saved fit instead of supplying a tree and fitting options.",
        ),
        (
            "model-out",
            "Save the fitted tree, substitution model and diagnostics as JSON.",
        ),
        ("dn-tree-out", "Write the nonsynonymous branch tree."),
        ("ds-tree-out", "Write the synonymous branch tree."),
    ]:
        parser.add_argument(
            "--" + name, "--" + name.replace("-", "_"), metavar="PATH", help=description
        )
    parser.add_argument(
        "--tree-values",
        "--tree_values",
        choices=["normalized", "counts"],
        default="normalized",
        help="Use per-site distances (default) or historical raw counts in auxiliary trees only.",
    )
    parser.set_defaults(handler=_command)


def _command(args):
    from nwkit.mapdnds import mapdnds_main

    mapdnds_main(args)
    return 0

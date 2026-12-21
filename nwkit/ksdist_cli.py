"""CLI for pairwise paralog Ks estimation."""


def register_ksd(subparsers, audit, table_output):
    parser = subparsers.add_parser(
        "ksd",
        parents=[audit, table_output],
        help="Estimate pairwise Ks from a codon-aligned family and weight duplication nodes.",
    )
    parser.add_argument(
        "-i",
        "--infile",
        default="-",
        help="Codon-aligned FASTA, one family (default stdin).",
    )
    parser.add_argument(
        "--genetic-code",
        "--genetic_code",
        type=int,
        default=1,
        help="NCBI genetic code number (default 1).",
    )
    parser.add_argument(
        "--max-pairwise",
        "--max_pairwise",
        type=int,
        default=1000,
        help="Maximum number of unordered pairs (default 1000).",
    )
    parser.set_defaults(handler=_command_ksd)


def _command_ksd(args):
    from nwkit.ksdist import ksd_main

    ksd_main(args)

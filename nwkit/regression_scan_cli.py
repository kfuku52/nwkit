"""Lightweight command registration and staged TSV output for regress-scan."""

from argparse import SUPPRESS


def register_regression_scan(subparsers, audit, table_output, strtobool, finite_float):
    parser = subparsers.add_parser(
        "regress-scan",
        parents=[audit, table_output],
        help="Scan foreground clades for directional associations with continuous traits.",
        description=(
            "Test global association across signs and support sizes with Brownian PGLS or reconciled sister contrasts. "
            "Selected clades describe the signal. They do not establish independent changes."
        ),
    )
    parser.add_argument(
        "--tree",
        required=True,
        help="Rooted bifurcating tree with positive branch lengths.",
    )
    parser.add_argument(
        "-f",
        "--format",
        default="auto",
        help="ETE input parser number, auto (default) or auto-strict.",
    )
    parser.add_argument(
        "--quoted-node-names",
        "--quoted_node_names",
        type=strtobool,
        default="yes",
        metavar="yes|no",
        help="Allow quoted tree labels (default yes).",
    )
    parser.add_argument(
        "--data", required=True, help="Complete numeric TSV keyed by leaf_name."
    )
    parser.add_argument(
        "--responses",
        required=True,
        metavar="CSV",
        help="Continuous columns in --data or trait names in --response-contrasts.",
    )
    parser.add_argument(
        "--response-contrasts",
        "--response_contrasts",
        metavar="PATH",
        help=(
            "Reconciled mode requires direct NWKIT contrasts with tree_id, exact traits "
            "and original Brownian lengths. Supply complete eligible speciations for "
            "conditional-ctmc or all internal PICs (--event-type all --eligible-only no) for pic-sign or copy-match."
        ),
    )
    parser.add_argument(
        "--copy-targets",
        "--copy_targets",
        metavar="PATH",
        default=SUPPRESS,
        help=(
            "Required only for reconciled copy-match. TSV of independently chosen "
            "tree_id, trait, branch_clade_id, terminal_gene_clade_id. Optional priority ranks candidates (largest wins). One post-duplication "
            "terminal per targeted clade, at least two clades. Use default support settings."
        ),
    )
    parser.add_argument("--foreground", required=True, help="One binary 0/1 column.")
    parser.add_argument(
        "--covariates",
        metavar="CSV",
        help="Numeric nuisance columns, excluding the automatic intercept and strata.",
    )
    parser.add_argument(
        "--strata",
        help="Binary CTMC conditioning column. Also enters the fit in tip modes.",
    )
    parser.add_argument(
        "--evolution-model",
        "--evolution_model",
        choices=["brownian"],
        default="brownian",
        help="Brownian covariance from the supplied branch lengths.",
    )
    parser.add_argument(
        "--mode",
        choices=("clade-effect", "branch-change", "reconciled"),
        default="clade-effect",
        help="Joint foreground effects (default), reconstructed stem increments or reconciled contrasts (conditional-ctmc, pic-sign or copy-match, no covariates).",
    )
    parser.add_argument(
        "--copy-aggregation",
        "--copy_aggregation",
        choices=("extreme", "mean", "directional", "adaptive"),
        help=(
            "Reconciled mode only. Use the signed absolute extreme (CTMC default), "
            "signed mean, or search each direction separately for the strongest "
            "copy (directional) or best top-m sum divided by sqrt(m) (adaptive). "
            "pic-sign allows only directional (default) or adaptive."
        ),
    )
    parser.add_argument(
        "--copy-conditioning",
        "--copy_conditioning",
        choices=("covered", "copies"),
        default=SUPPRESS,
        help=(
            "Reconciled conditional-ctmc only. Retain draws matching the observed count "
            "of covered foreground clades (covered) or also the total candidate "
            "PIC count (copies). By default, keep all draws."
        ),
    )
    parser.add_argument(
        "--null-model",
        "--null_model",
        choices=("conditional-ctmc", "parametric-bootstrap", "pic-sign", "copy-match"),
        default="conditional-ctmc",
        help=(
            "Resample labels conditional on tip and clade counts (default), simulate "
            "Gaussian traits or randomize PIC signs on post-speciation duplication paths "
            "(pic-sign, reconciled only, fixed labels, no strata or copy conditioning). "
            "Analytic copy-match compares fixed sister differences across clades "
            "under independent centered Gaussian nulls. Ignores seed and replicates."
        ),
    )
    parser.add_argument(
        "--support-sizes",
        "--support_sizes",
        default="auto",
        metavar="auto|CSV",
        help="Distinct support sizes k. The default auto scans all allowed sizes.",
    )
    parser.add_argument(
        "--min-support",
        "--min_support",
        type=int,
        default=2,
        help="Smallest allowed k (default 2). Use 1 for single-clade diagnostics.",
    )
    parser.add_argument(
        "--partial-conjunction",
        "--partial_conjunction",
        type=int,
        metavar="K",
        help=(
            "Also test for at least K same-direction joint coefficients (clade-effect only, "
            "2 through the clade count). Separate Gaussian fixed-design test with "
            "simultaneous lower bounds on positive and negative counts."
        ),
    )
    parser.add_argument(
        "--partial-method",
        "--partial_method",
        choices=("bonferroni", "hybrid"),
        help="Prespecified test for --partial-conjunction K. Default bonferroni. Hybrid also tests the sum of the weakest signed scores.",
    )
    parser.add_argument(
        "--replicates",
        type=int,
        default=9999,
        help=(
            "Requested null draws (default 9999). With pic-sign the budget is draws "
            "plus one, including the observation. Enumerate all sign patterns if "
            "they fit. Otherwise use antipodal pairs. Finite resolution can limit "
            "catalog discoveries."
        ),
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=1,
        help="Nonnegative integer seed (default 1). Exact pic-sign enumeration ignores it.",
    )
    parser.add_argument(
        "--alpha",
        type=finite_float,
        default=0.05,
        help="Catalog FDR level and familywise error level for count bounds (default 0.05).",
    )
    parser.add_argument(
        "--adjustment",
        choices=("bh", "by"),
        default="by",
        help="Step-up rule for each catalog (default by). Both adjusted P-values are reported.",
    )
    parser.add_argument(
        "--planned-responses",
        "--planned_responses",
        type=int,
        help="Total planned responses or tree_id/trait pairs (at most 2^53 - 1). Omitted tests count as P=1.",
    )
    parser.add_argument(
        "--components-out",
        "--components_out",
        metavar="PATH",
        help="Optional TSV of observed sign-by-size statistics and calibrated P-values.",
    )
    parser.add_argument(
        "--clades-out",
        "--clades_out",
        metavar="PATH",
        help="Optional TSV of clade IDs, estimates, scores, descriptive membership and reconciled copy IDs.",
    )
    parser.set_defaults(handler=regression_scan_main)


def regression_scan_main(args):
    import sys

    from nwkit.output_transaction import output_transaction, validate_output_targets
    from nwkit.regress import _read_tsv
    from nwkit.regression_scan import _validate_mode, regress_scan
    from nwkit.util import read_input_text, read_tree, read_tsv_frame

    files = {
        "summary": args.outfile,
        "components": args.components_out,
        "clades": args.clades_out,
    }
    for name, path in files.items():
        if path == "" or (name != "summary" and path == "-"):
            option = "--outfile" if name == "summary" else f"--{name}-out"
            raise ValueError(f"{option} requires a nonempty file path.")
    paths = [path for path in files.values() if path not in (None, "-")]
    validate_output_targets(paths)
    copy_conditioning = getattr(args, "copy_conditioning", None)
    targets = getattr(args, "copy_targets", None)
    _validate_mode(
        args.mode,
        args.evolution_model,
        args.null_model,
        args.covariates,
        args.response_contrasts,
        args.copy_aggregation,
        copy_conditioning,
        args.strata,
        targets,
    )
    tree = read_tree(
        args.tree, args.format, args.quoted_node_names, rooted=args.input_rooted
    )
    data = read_tsv_frame(read_input_text(args.data), dtype=str, option_name="--data")
    result = regress_scan(
        tree,
        data,
        responses=args.responses,
        foreground=args.foreground,
        covariates=args.covariates,
        strata=args.strata,
        mode=args.mode,
        copy_aggregation=args.copy_aggregation,
        copy_conditioning=copy_conditioning,
        copy_targets=_read_tsv(targets, "--copy-targets")
        if targets is not None
        else None,
        null_model=args.null_model,
        evolution_model=args.evolution_model,
        support_sizes=args.support_sizes,
        min_support=args.min_support,
        partial_conjunction=args.partial_conjunction,
        partial_method=args.partial_method,
        response_contrasts=(
            _read_tsv(args.response_contrasts, "--response-contrasts")
            if args.response_contrasts is not None
            else None
        ),
        replicates=args.replicates,
        seed=args.seed,
        alpha=args.alpha,
        adjustment=args.adjustment,
        planned_responses=args.planned_responses,
    )
    options = dict(index=False, sep="\t", lineterminator="\n")
    stdout = args.outfile == "-"
    text = result.summary.to_csv(**options) if stdout else ""

    def publish_stdout():
        if sys.stdout.write(text) != len(text):
            raise OSError("Incomplete write of regress-scan summary to stdout.")
        sys.stdout.flush()

    with output_transaction(
        paths, after_install=publish_stdout if stdout else None
    ) as staged:
        for name, path in files.items():
            if path in (None, "-"):
                continue
            frame = getattr(result, name)
            staged.write_text(
                path, lambda stream, frame=frame: frame.to_csv(stream, **options)
            )
    return 0

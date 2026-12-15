"""CLI registration for native duplication/loss/genome-multiplication counts."""


def register_wgd_count(subparsers, tree_input, table_output, table_policy):
    parser = subparsers.add_parser(
        "wgd-count",
        parents=[tree_input, table_output, table_policy],
        help="Native gene-count DL/WGM candidate scan with search-wide null bootstrap.",
    )
    parser.add_argument(
        "--ascertainment",
        choices=["observed", "root-clades"],
        default="observed",
        help="Observation selection (default observed); root-clades requires copies in every root-child clade.",
    )
    parser.add_argument(
        "--counts",
        required=True,
        help="Wide TSV: family_id and exact species-tree tip columns; missing is not zero.",
    )
    parser.add_argument(
        "--joint-refine",
        "--joint_refine",
        action="store_true",
        help="Revisit positions, neighbouring branches and local two-to-one replacements in joint selection.",
    )
    parser.add_argument(
        "--joint-null-draws",
        "--joint_null_draws",
        type=int,
        default=0,
        help="Repeat the joint search under the fitted no-additional-pulse null and record maximum removal scores in --model-out.",
    )
    parser.add_argument(
        "--joint-search",
        "--joint_search",
        choices=("exhaustive", "screened"),
        default="exhaustive",
        help="Joint additions: fit every position or rank by the conditional q score before full refits.",
    )
    parser.add_argument(
        "--joint-screen-branches",
        "--joint_screen_branches",
        type=int,
        default=24,
        help="Branches per ranking (conditional score and single-pulse AIC) to refit at every position.",
    )
    parser.add_argument(
        "--memory-gb",
        "--memory_gb",
        type=float,
        default=0,
        help="Job-wide memory target in GiB for relaxed fit batching and worker selection (0 uses automatic batching).",
    )
    parser.add_argument(
        "--family-batch-size",
        "--family_batch_size",
        type=int,
        default=0,
        help="Maximum families per relaxed evaluation block (0 chooses automatically).",
    )
    for name, default, kind, help_text in (
        (
            "copy-number-cap",
            0,
            int,
            "Cap observed and simulated tip counts at this value (0 disables the cap).",
        ),
        (
            "detection-tsv",
            None,
            str,
            "Optional leaf_name,detection_probability TSV for known observation probabilities.",
        ),
        (
            "rate-groups-tsv",
            None,
            str,
            "Optional branch_id,regime TSV covering all non-root input branches.",
        ),
        (
            "fixed-events-tsv",
            None,
            str,
            "Condition on fixed branch_id,retention,event_fraction,multiplicity rows; scan other branches.",
        ),
        (
            "candidate-branches",
            None,
            str,
            "Comma-separated input branch IDs; default scans every positive-length non-root branch.",
        ),
        (
            "event-fractions",
            "0.25,0.5,0.75",
            str,
            "Finite candidate position grid measured from each branch's parent (default .25,.5,.75).",
        ),
        (
            "multiplicity",
            2,
            int,
            "Genome multiplication factor >=2 (default 2); factor is not estimated.",
        ),
        (
            "family-gamma-shape",
            "1",
            str,
            "Family-rate gamma shape (initial value in relaxed mode, default 1); 'none' for homogeneous families.",
        ),
        (
            "family-rate-categories",
            4,
            int,
            "Equal-weight gamma quantile categories (default 4).",
        ),
        (
            "bootstrap",
            0,
            int,
            "Null bootstrap datasets (default 0: exploratory scan with no p-values).",
        ),
        ("seed", 1, int, "Nonnegative seed for local simulation RNG (default 1)."),
        (
            "scan-workers",
            1,
            int,
            "Concurrent WGD-position and branch-burst fits. Also bounds parallel starts and gamma categories in the relaxed background; use one BLAS thread per worker (default 1).",
        ),
        (
            "bootstrap-workers",
            1,
            int,
            "Concurrent null refits; use one BLAS thread per worker (default 1).",
        ),
        (
            "fit-checkpoint",
            None,
            str,
            "Resume the converged background and completed position and burst fits.",
        ),
        (
            "bootstrap-checkpoint",
            None,
            str,
            "Save completed null refits and resume with identical settings except for an optional larger draw target.",
        ),
        (
            "background-adequacy-draws",
            0,
            int,
            "Optional fitted-background adequacy simulations (0 or at least 4); requires --model-out.",
        ),
        (
            "alpha",
            0.05,
            float,
            "Conditional bootstrap decision level (default .05); not posterior probability.",
        ),
        (
            "max-states",
            256,
            int,
            "Maximum count bound including the independent doubling check (default 256).",
        ),
        (
            "state-tolerance",
            1e-7,
            float,
            "Maximum per-family log-likelihood change on doubling the state bound.",
        ),
        (
            "relaxed-hyper-iterations",
            32,
            int,
            "Maximum empirical Bayes background updates in relaxed mode (default 32). Increase to resume an unfinished background fit.",
        ),
        (
            "max-joint-events",
            1,
            int,
            "Maximum inferred pulses in a joint relaxed-rate search (default 1 preserves the branchwise scan).",
        ),
        (
            "max-iterations",
            200,
            int,
            "Iterations per optimization start (default 200).",
        ),
        (
            "model-out",
            None,
            str,
            "Optional JSON containing fit, conditioning, state checks and calibration metadata.",
        ),
    ):
        flags = ["--" + name]
        if "-" in name:
            flags.append("--" + name.replace("-", "_"))
        parser.add_argument(*flags, default=default, type=kind, help=help_text)
    parser.add_argument(
        "--copy-number-cap-mode",
        "--copy_number_cap_mode",
        choices=["clip", "censored"],
        default="clip",
        help="Treat the cap as an exact count (clip, default) or a lower bound including equality (censored, requires a positive cap).",
    )
    parser.add_argument(
        "--rate-model",
        "--rate_model",
        choices=["homogeneous", "terminal-internal", "relaxed"],
        default="terminal-internal",
        help="Use relaxed to fit partially pooled branch rates and compare background with a WGD pulse.",
    )
    parser.add_argument(
        "--background-only",
        "--background_only",
        action="store_true",
        help="Fit only the background and save it to --fit-checkpoint.",
    )
    parser.set_defaults(handler=_command_wgd_count)


def _command_wgd_count(args):
    from nwkit.wgd_count import wgd_count_main

    wgd_count_main(args)


def register_wgd_detection(subparsers, audit, table_output):
    parser = subparsers.add_parser(
        "wgd-detection",
        parents=[audit, table_output],
        help="Estimate relative tip detection from held-out conserved orthogroups.",
    )
    parser.add_argument(
        "-i",
        "--infile",
        default="-",
        help="Unfiltered OrthoFinder GeneCount or family_id count TSV (default stdin).",
    )
    parser.add_argument(
        "--counts",
        help="Optional matching subset of eligible WGD families before holding out calibration rows.",
    )
    parser.add_argument(
        "--counts-out",
        "--counts_out",
        required=True,
        help="Remaining family_id count TSV for both fits.",
    )
    parser.add_argument(
        "--report-out",
        "--report_out",
        required=True,
        help="Per-tip panel sizes, coverage and relative detection TSV.",
    )
    parser.add_argument(
        "--panel-out",
        "--panel_out",
        help="Optional count TSV of all held-out calibration rows.",
    )
    parser.add_argument(
        "--panel-fraction",
        "--panel_fraction",
        type=float,
        default=0.2,
        help="Fraction reserved before filtering (default 0.2).",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=1,
        help="Nonnegative calibration split seed (default 1).",
    )
    parser.set_defaults(handler=_command_wgd_detection)


def _command_wgd_detection(args):
    from nwkit.wgd_detection import wgd_detection_main

    wgd_detection_main(args)

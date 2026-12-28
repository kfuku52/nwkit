"""Report species-split support for one through-origin Gaussian event-average
slope with a fixed, exact predictor. Write one TSV row per gene tree to stdout.
"""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from nwkit.regress import _read_tsv  # noqa: E402
from nwkit.speciation_support import diagnose_rsc_support  # noqa: E402


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument(
        "--response-contrasts",
        required=True,
        metavar="PATH",
        help="Reconciled gene TSV",
    )
    parser.add_argument(
        "--predictor-contrasts", required=True, metavar="PATH", help="Species TSV"
    )
    parser.add_argument(
        "--responses", required=True, metavar="TRAIT", help="One response"
    )
    parser.add_argument(
        "--predictors", required=True, metavar="TRAIT", help="One exact predictor"
    )
    parser.add_argument(
        "--speciation-coverage",
        choices=("complete", "any"),
        default="complete",
        help="Use complete splits (default) or include partially sampled splits",
    )
    args = parser.parse_args(argv)
    if args.response_contrasts == args.predictor_contrasts == "-":
        parser.error("Only one contrast table can use standard input.")
    try:
        result = diagnose_rsc_support(
            _read_tsv(args.response_contrasts, "--response-contrasts"),
            _read_tsv(args.predictor_contrasts, "--predictor-contrasts"),
            args.responses,
            args.predictors,
            coverage_policy=args.speciation_coverage,
        )
    except (ValueError, OSError, OverflowError) as exc:
        parser.error(str(exc))
    result["contributing_event_ids"] = result["contributing_event_ids"].map(json.dumps)
    result.to_csv(sys.stdout, sep="\t", index=False)


if __name__ == "__main__":
    main()

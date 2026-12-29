"""Paired 10-clade simulations of pooled PGLS and two directional scans."""

import argparse
import hashlib
import json
import math
import platform
import sys
from fractions import Fraction
from pathlib import Path

import ete4
import numpy as np
import pandas as pd
import scipy
from ete4 import Tree
from scipy.stats import t

ROOT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    sys.path.insert(0, str(ROOT))

from nwkit import __version__  # noqa: E402
from nwkit.conditional_binary import ConditionalBinaryNull  # noqa: E402
from nwkit.regression_scan import regress_scan  # noqa: E402

CASES = {
    "null": (0, 0),
    **{f"same_{k}": (k, 0) for k in (1, 3, 5, 6, 8, 10)},
    "opposed_6": (3, 3),
    "opposed_10": (5, 5),
}
MODES = ("clade-effect", "branch-change")
METHODS = ("pooled", *MODES)
NAMES = [f"s{i:02d}" for i in range(40)]
FIXED = np.tile([1, 1, 0, 0], 10)


def _newick(tips):
    if len(tips) == 4:
        a, b, c, d = tips
        return f"(({a}:0.5,{b}:0.5):1,({c}:0.5,{d}:0.5):1)"
    split = 4 * (len(tips) // 8)
    return f"({_newick(tips[:split])}:0.5,{_newick(tips[split:])}:0.5)"


def _geometry(tree):
    # Generate from independent increments on edges, without NWKIT covariance
    # or reconstruction code. The same loadings give the dense GLS reference.
    edges = list(tree.descendants())
    paths = np.array(
        [[name in set(node.leaf_names()) for node in edges] for name in NAMES]
    )
    return paths * np.sqrt([node.dist for node in edges])


def _groups(tree, foreground):
    positive = {s for s, state in zip(NAMES, foreground, strict=True) if state}
    groups = [
        tuple(sorted(node.leaf_names()))
        for node in tree.descendants()
        if set(node.leaf_names()) <= positive
        and not set(node.up.leaf_names()) <= positive
    ]
    if len(groups) != 10 or len(positive) != 20:
        raise AssertionError("Foreground failed the 20-tip, 10-clade constraint.")
    return sorted(groups)


def _seed(master, trial, stream):
    sequence = np.random.SeedSequence([master, trial, stream])
    return int(sequence.generate_state(1, dtype=np.uint64)[0])


def _data(tree, loadings, labels, cases, seed, trial, effect):
    groups = _groups(tree, labels)
    rng = np.random.default_rng(_seed(seed, trial, 1))
    x = rng.standard_normal(len(labels))
    frame = pd.DataFrame(dict(leaf_name=NAMES, x=x, foreground=labels))
    truth = {}
    for j, (case, (same, opposite)) in enumerate(cases.items()):
        rng = np.random.default_rng(_seed(seed, trial, 10 + j))
        y = 3 + 0.6 * x + loadings @ rng.standard_normal(loadings.shape[1])
        order = rng.permutation(10)
        direction = int(rng.choice([-1, 1]))
        truth[case] = {}
        for rank, index in enumerate(order[: same + opposite]):
            sign = direction if rank < same else -direction
            group = groups[index]
            y[frame.leaf_name.isin(group).to_numpy()] += effect * sign
            truth[case][",".join(group)] = sign
        frame[case] = y
    return frame, truth


def _pooled(frame, cases, precision):
    design = np.column_stack([np.ones(len(frame)), frame.x, frame.foreground])
    variance = np.linalg.inv(design.T @ precision @ design)
    y = frame[list(cases)].to_numpy()
    beta = variance @ design.T @ precision @ y
    residuals = y - design @ beta
    df = len(frame) - design.shape[1]
    rates = np.sum(residuals * (precision @ residuals), axis=0) / df
    return 2 * t.sf(np.abs(beta[-1]) / np.sqrt(variance[-1, -1] * rates), df)


def _cutoff(p, alpha, factor):
    # Direct step-up on the sorted P-values, independent of the scan's
    # reverse cumulative minima. Round each critical value only once.
    unit = Fraction(str(alpha)) / (len(p) * factor)
    cutoff = 0.0
    for rank, value in enumerate(sorted(p), 1):
        critical = float(rank * unit)
        if value <= critical:
            cutoff = critical
    return cutoff


def _members(components, clades, cutoff):
    # Reconstruct a single-response decision from the public tables. Also
    # verify the API's mixed-catalog decision at its actual BY threshold.
    k = max((c.k for c in components if c.calibrated_p <= cutoff), default=0)
    selected = {}
    for component in components:
        if component.k != k or component.calibrated_p > cutoff:
            continue
        sign = 1 if component.direction == "positive" else -1
        tol = 64 * len(NAMES) * np.finfo(float).eps * max(1, component.statistic)
        for node in clades:
            if sign * node.score >= component.statistic - tol:
                selected[node.descendant_taxa] = sign
    return k, selected


def _trial(args, tree, loadings, precision, cases, labels, trial):
    data, truth = _data(tree, loadings, labels, cases, args.seed, trial, args.effect)
    pooled = _pooled(data, cases, precision)
    record = {
        "trial": trial,
        "truth": truth,
        "foreground": labels.tolist(),
        "input_sha256": hashlib.sha256(
            data.to_numpy()[:, 1:].astype("<f8").tobytes()
        ).hexdigest(),
        "pooled": {
            case: {"p": float(p)} for case, p in zip(cases, pooled, strict=True)
        },
    }
    for mode in MODES:
        result = regress_scan(
            tree,
            data,
            responses=list(cases),
            foreground="foreground",
            covariates="x",
            mode=mode,
            null_model=args.null_model,
            support_sizes="auto",
            min_support=args.min_support,
            replicates=args.replicates,
            seed=_seed(args.seed, trial, 2),
            alpha=args.alpha,
            adjustment="by",
        )
        np.testing.assert_allclose(
            result.summary.pooled_p_value, pooled, rtol=1e-10, atol=1e-14
        )
        components = {case: [] for case in cases}
        clades = {case: [] for case in cases}
        for component in result.components.itertuples():
            components[component.response].append(component)
        for node in result.clades.itertuples():
            clades[node.response].append(node)
        record[mode] = {}
        for row in result.summary.itertuples():
            case = row.response
            k, selected = _members(components[case], clades[case], args.alpha)
            by_k, by_selected = _members(
                components[case], clades[case], row.catalog_cutoff
            )
            actual = {node.descendant_taxa for node in clades[case] if node.selected}
            if (
                actual != set(by_selected)
                or bool(by_k) != row.catalog_reject
                or (by_k and by_k != row.selected_k)
                or bool(k) != (row.p_global <= args.alpha)
            ):
                raise AssertionError("Global, component and clade decisions disagree.")
            record[mode][case] = {
                "p": row.p_global,
                "k": k,
                "selected": selected,
                "minimum": row.minimum_attainable_p,
                "by_k": by_k,
                "by_selected": by_selected,
            }
    harmonic = sum(Fraction(1, j) for j in range(1, len(cases) + 1))
    for method in METHODS:
        results = record[method]
        p = [row["p"] for row in results.values()]
        bh = _cutoff(p, args.alpha, 1)
        by = _cutoff(p, args.alpha, harmonic)
        for row in results.values():
            row.update(bh=row["p"] <= bh, by=row["p"] <= by)
            if method != "pooled" and row["by"] != bool(row["by_k"]):
                raise AssertionError("BY decision does not match independent step-up.")
    return record


def _wilson(hits, total):
    z = 1.959963984540054
    p = hits / total
    center = p + z**2 / (2 * total)
    radius = z * math.sqrt((p * (1 - p) + z**2 / (4 * total)) / total)
    return [
        (center - radius) / (1 + z**2 / total),
        (center + radius) / (1 + z**2 / total),
    ]


def _ratio(num, den):
    return num / den if den else None


def _localization(rows, truths, prefix):
    selected = [r[prefix + "selected"] for r in rows]
    count = sum(map(len, selected))
    size = sum(map(len, truths))
    hits = sum(bool(s) for s in selected)
    correct = sum(
        truth.get(group) == sign
        for prediction, truth in zip(selected, truths, strict=True)
        for group, sign in prediction.items()
    )
    return dict(
        selected=count,
        signed_true=correct,
        mean_k_on_rejection=_ratio(sum(r[prefix + "k"] for r in rows), hits),
        precision=_ratio(correct, count),
        recall=_ratio(correct, size),
        exact_on_rejection=_ratio(
            sum(
                bool(s) and s == truth
                for s, truth in zip(selected, truths, strict=True)
            ),
            hits,
        ),
    )


def _summarize(records, cases, alpha):
    total = len(records)
    result = {}
    for method in METHODS:
        results = {}
        for case in cases:
            rows = [r[method][case] for r in records]
            hits = sum(r["p"] <= alpha for r in rows)
            results[case] = dict(
                hits=hits,
                rate=hits / total,
                wilson95=_wilson(hits, total),
                bh_hits=sum(r["bh"] for r in rows),
                by_hits=sum(r["by"] for r in rows),
            )
            if method != "pooled":
                truths = [r["truth"][case] for r in records]
                results[case].update(
                    localization=_localization(rows, truths, ""),
                    by_localization=_localization(rows, truths, "by_"),
                    median_minimum=float(np.median([r["minimum"] for r in rows])),
                )
        result[method] = results
        for adjustment in ("bh", "by"):
            fractions = []
            for record in records:
                rejected = [c for c in cases if record[method][c][adjustment]]
                false = sum(not record["truth"][c] for c in rejected)
                fractions.append(false / max(1, len(rejected)))
            results[adjustment + "_fdr"] = sum(fractions) / total
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, required=True, help="New output directory."
    )
    parser.add_argument("--trials", type=int, default=1000)
    parser.add_argument("--replicates", type=int, default=1999)
    parser.add_argument(
        "--min-support",
        type=int,
        choices=range(1, 11),
        default=1,
        help="Scan k from this minimum through 10 (historical study default 1).",
    )
    parser.add_argument("--seed", type=int, default=20261227)
    parser.add_argument("--effect", type=float, default=4.0)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--catalog", choices=("mixed", "all-null"), default="mixed")
    parser.add_argument(
        "--null-model",
        choices=("parametric-bootstrap", "conditional-ctmc"),
        default="parametric-bootstrap",
    )
    args = parser.parse_args(argv)
    if min(args.trials, args.replicates) < 1 or args.seed < 0:
        parser.error("Positive trial and draw counts and nonnegative seed required.")
    if not 0 < args.alpha < 1 or not 0 < args.effect < math.inf:
        parser.error("Require 0 < alpha < 1 and positive finite effect.")
    cases = (
        CASES
        if args.catalog == "mixed"
        else {f"null_{j}": (0, 0) for j in range(len(CASES))}
    )
    newick = _newick(NAMES) + ";"
    tree = Tree(newick)
    loadings = _geometry(tree)
    precision = np.linalg.inv(loadings @ loadings.T)
    args.output.mkdir(parents=True, exist_ok=False)
    files = [
        Path(__file__).resolve(),
        ROOT / "nwkit/conditional_binary.py",
        *sorted((ROOT / "nwkit").glob("regression_scan*.py")),
    ]
    protocol = {
        **{k: v for k, v in vars(args).items() if k != "output"},
        "tree": newick,
        "cases": cases,
        "nwkit": __version__,
        "ete4": ete4.__version__,
        "system": platform.system(),
        "architecture": platform.machine(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "pandas": pd.__version__,
        "sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
        "resolution": 1 / (args.replicates + 1),
        "by_first_cutoff": args.alpha
        / (len(cases) * sum(1 / j for j in range(1, len(cases) + 1))),
    }
    (args.output / "protocol.json").write_text(
        json.dumps(protocol, indent=2) + "\n", encoding="utf-8"
    )
    labels = np.tile(FIXED, (args.trials, 1))
    if args.null_model == "conditional-ctmc":
        labels = ConditionalBinaryNull(tree, NAMES).sample(
            FIXED, replicates=args.trials, seed=_seed(args.seed, 0, 0)
        )
    records = []
    with (args.output / "trials.jsonl").open("x", encoding="utf-8") as handle:
        for i, pattern in enumerate(labels):
            try:
                record = _trial(args, tree, loadings, precision, cases, pattern, i)
                handle.write(json.dumps(record, allow_nan=False) + "\n")
            except Exception as exc:
                raise RuntimeError(f"Trial {i} failed. No complete summary.") from exc
            records.append(record)
            if (i + 1) % 100 == 0:
                handle.flush()
                print(f"Completed {i + 1}/{args.trials} trials", flush=True)
    summary = _summarize(records, cases, args.alpha)
    (args.output / "summary.json").write_text(
        json.dumps(summary, allow_nan=False, indent=2) + "\n", encoding="utf-8"
    )
    print(
        f"Completed all {len(records)} trials and {len(cases)} cases with {args.replicates} draws."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

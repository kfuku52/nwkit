"""Compare immediate sister contrasts of independently specified gene copies."""

import json
import math
import sys
from decimal import Decimal, InvalidOperation

import pandas as pd

from nwkit.regression_scan_paths import validated_paths

_TARGETS = ("tree_id", "trait", "branch_clade_id", "terminal_gene_clade_id")


def _target_map(frame):
    if (
        not isinstance(frame, pd.DataFrame)
        or frame.empty
        or not frame.columns.is_unique
        or set(frame) - {"priority"} != set(_TARGETS)
    ):
        raise ValueError("Expected --copy-targets with columns " + ", ".join(_TARGETS))
    ranked = "priority" in frame
    columns = [*_TARGETS, "priority"] if ranked else list(_TARGETS)
    targets: dict[tuple[str, str], dict[str, dict[str, Decimal]]] = {}
    for row in frame[columns].itertuples(index=False, name=None):
        if any(not isinstance(x, str) or not x or x != x.strip() for x in row[:4]):
            raise ValueError("Expected nonempty, unpadded strings in --copy-targets.")
        tree, trait, edge, gene = row[:4]
        group = targets.setdefault((tree, trait), {})
        if not ranked and edge in group:
            raise ValueError(
                "Duplicate clade in --copy-targets for one tree_id and trait."
            )
        candidates = group.setdefault(edge, {})
        if gene in candidates:
            raise ValueError("Duplicate terminal in --copy-targets.")
        try:
            priority = Decimal(str(row[4])) if ranked else Decimal(0)
        except InvalidOperation as exc:
            raise ValueError(
                "Expected finite numeric priority in --copy-targets."
            ) from exc
        if not priority.is_finite():
            raise ValueError("Expected finite numeric priority in --copy-targets.")
        candidates[gene] = priority
    if any(len(group) < 2 for group in targets.values()):
        raise ValueError(
            "copy-match requires at least two targeted foreground clades per pair."
        )
    return targets


def _match(scores):
    """Upper bound under at most one arbitrary clade, conditional on its value."""
    if min(scores) <= 0 <= max(scores):
        return "none", 0.0, 1.0
    direction = "positive" if scores[0] > 0 else "negative"
    magnitudes = list(map(abs, scores))
    r = min(magnitudes) / max(magnitudes)
    # A rounded tie must not produce a claim of perfect agreement.
    if 1 - r <= 1e-12:
        return direction, r, 1.0
    # For fixed x in the exceptional clade, each independent null must
    # have x's sign and magnitude in [r|x|, |x|/r]. Maximize the normal
    # mass Phi(h)-Phi(qh) over the unknown standardized upper endpoint h.
    q = r * r
    if q == 0:
        mass = 0.5
    else:
        log_q = 2 * math.log(r)
        h = math.sqrt(2 * log_q / math.expm1(2 * log_q))
        mass = (math.erf(h / math.sqrt(2)) - math.erf(q * h / math.sqrt(2))) / 2
    return direction, r, max(1e-12, mass ** (len(scores) - 1))


def _choose(anchors, candidates):
    # Check all IDs, including losing candidates. Use no response values.
    terminals = {}
    for anchor in anchors:
        for parent, daughters in anchor.splits.items():
            for i, daughter in enumerate(daughters):
                if daughter.gene not in anchor.splits:
                    terminals[daughter.gene] = (
                        anchor.gene,
                        parent,
                        daughter.taxa,
                        1 - 2 * i,
                    )
    if not terminals.keys() >= candidates.keys():
        raise ValueError(
            "Expected a retained post-duplication terminal in the specified clade."
        )
    best = max(candidates.values())
    target = min(g for g, value in candidates.items() if value == best)
    return target, terminals[target]


def match_tables(forest, edges, frame, responses, copy_targets):
    targets = _target_map(copy_targets)
    branches = {forest.index.clade_id_for_node(forest.nodes[e]): e for e in edges}
    summaries, components, clades = [], [], []
    for tree, trait, groups, _, rows in validated_paths(
        forest, edges, frame, responses
    ):
        selected = targets.pop((tree, trait), None)
        if selected is None:
            raise ValueError(
                f"Missing --copy-targets for tree_id {tree} and trait {trait}."
            )
        key = dict(tree_id=tree, response=trait)
        scores = []
        for branch, candidates in sorted(selected.items()):
            if branch not in branches:
                raise ValueError(
                    f"Unknown maximal foreground clade in --copy-targets: {branch}"
                )
            edge = branches[branch]
            target, (anchor, parent, taxa, sign) = _choose(
                groups.get(edge, ()), candidates
            )
            scale = math.sqrt(rows[anchor]["contrast_variance"])
            raw = sign * rows[parent]["raw_contrast"]
            score = raw / scale
            if not math.isfinite(score) or (raw and abs(score) < sys.float_info.min):
                raise ValueError("Unrepresentable copy-match score.")
            scores.append(score)
            clades.append(
                dict(
                    **key,
                    branch_clade_id=branch,
                    descendant_taxa=forest.index.csv_for_node(forest.nodes[edge]),
                    anchor_gene_clade_id=anchor,
                    duplication_gene_clade_id=parent,
                    num_candidates=len(candidates),
                    priority=str(candidates[target])
                    if "priority" in copy_targets
                    else "",
                    terminal_gene_clade_id=target,
                    terminal_gene_taxa=json.dumps(taxa, ensure_ascii=False),
                    oriented_raw_contrast=raw,
                    scale=scale,
                    score=score,
                )
            )
        direction, ratio, p = _match(scores)
        summaries.append(
            dict(
                **key,
                num_targets=len(scores),
                direction=direction,
                match_ratio=ratio,
                p_global=p,
            )
        )
        components.append(
            dict(
                **key,
                direction=direction,
                k=len(scores),
                statistic=ratio,
                calibrated_p=p,
            )
        )
    if targets:
        raise ValueError("Extra tree_id or trait in --copy-targets.")
    return pd.DataFrame(summaries), pd.DataFrame(components), pd.DataFrame(clades)

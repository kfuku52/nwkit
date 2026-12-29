"""Validate direct NWKIT speciation PICs and orient one score per species edge."""

import hashlib
import re
from dataclasses import dataclass, replace
from decimal import Decimal, InvalidOperation
from itertools import groupby

import numpy as np
import pandas as pd

from nwkit.clade_index import CLADE_ID_PREFIX
from nwkit.contrast import (
    BASE_CONTRAST_COLUMNS,
    COVERAGE_SIDES,
    RECONCILIATION_CONTEXT_COLUMNS,
    REPLICATE_CONTRAST_COLUMNS,
    _csv_items,
    _validate_reconciliation_domains,
)
from nwkit.regress import _prepare_responses, _require_columns
from nwkit.regression_scan_null import (
    _conditional_patterns,
    calibrate,
    lower_bound,
    statistics,
)

_COLUMNS = BASE_CONTRAST_COLUMNS + RECONCILIATION_CONTEXT_COLUMNS
_LOCAL_IDS = [c for c in _COLUMNS if c.endswith("branch_id") or c == "lineage_id"]
_VALUES = ["raw_contrast", "standardized_contrast", "ancestral_estimate"]
_STABLE_ID = re.compile(re.escape(CLADE_ID_PREFIX) + "[0-9a-f]{64}")


def _finite_column(rows, col):
    # Use round-trip conversion before the shared response validator. Small
    # fixed-point decimals and underflows must not silently become zero PICs.
    text = rows[col].astype(str)
    try:
        values = text.to_numpy(dtype=float)
        if any(Decimal(value) != 0 for value in text[values == 0]):
            raise ValueError("underflow")
    except (ValueError, InvalidOperation, OverflowError) as exc:
        raise ValueError(f"Expected representable numeric {col}.") from exc
    if not np.isfinite(values).all():
        raise ValueError(f"Expected finite {col}.")
    return values


def _selected_contrasts(frame, responses):
    if not isinstance(frame, pd.DataFrame) or not frame.columns.is_unique:
        raise ValueError("Expected response_contrasts DataFrame with unique headers.")
    _require_columns(frame, set(_COLUMNS), "--response-contrasts")
    if set(frame).intersection(REPLICATE_CONTRAST_COLUMNS):
        raise ValueError(
            "Reconciled scans require exact, unreplicated contrasts without measurement error."
        )
    if set(frame) != set(_COLUMNS):
        raise ValueError("Expected only direct NWKIT contrast columns.")
    if (
        frame.empty
        or frame.trait.isna().any()
        or frame.trait.astype(str).str.strip().eq("").any()
    ):
        raise ValueError("Expected contrast rows with nonempty trait names.")
    rows = frame.loc[frame.trait.isin(responses)].reset_index(drop=True)
    rows = rows.astype(object).where(rows.notna(), "")
    if any(
        not isinstance(s, str) or not s.strip() or s != s.strip() for s in rows.tree_id
    ):
        raise ValueError(
            "Every selected row needs a nonempty tree_id without surrounding whitespace."
        )
    for col in [*_VALUES, "contrast_variance"]:
        rows[col] = _finite_column(rows, col)
    rows = _prepare_responses(rows, responses, "complete")
    if not (rows._eligible_for_model & rows._coverage_for_model).all():
        raise ValueError("Every selected row must be eligible with complete coverage.")
    if not (
        rows.evolution_model.eq("brownian") & rows.branch_length_mode.eq("original")
    ).all():
        raise ValueError(
            "Reconciled contrasts require Brownian evolution and original lengths."
        )
    with np.errstate(over="ignore", under="ignore"):
        expected = rows.raw_contrast.to_numpy() / np.sqrt(
            rows.contrast_variance.to_numpy()
        )
    if np.any((expected == 0) & (rows.raw_contrast.to_numpy() != 0)) or not np.allclose(
        expected, rows.standardized_contrast, rtol=1e-12, atol=0
    ):
        raise ValueError(
            "Incoherent standardized_contrast, raw_contrast or contrast_variance."
        )
    for col in _LOCAL_IDS:
        if not rows[col].astype(str).str.fullmatch("[0-9]+").all():
            raise ValueError(f"Expected nonnegative local {col}.")
    _validate_reconciliation_domains(rows)
    if (
        not rows.reason.eq("").all()
        or not rows.node_class.isin(["intnode", "root"]).all()
    ):
        raise ValueError(
            "Expected resolved internal speciation rows without an exclusion reason."
        )
    return rows


def _gene_taxa(row, taxa_column, id_column):
    """Recompute CladeIndex's length-prefixed digest without a gene tree."""
    names = _csv_items(row[taxa_column])
    if not names or not all(names) or tuple(sorted(set(names))) != names:
        raise ValueError(f"Expected sorted unique gene names in {taxa_column}.")
    digest = hashlib.sha256(b"nwkit-clade-v1\0")
    for name in names:
        encoded = name.encode("utf-8")
        digest.update(len(encoded).to_bytes(8, "big"))
        digest.update(encoded)
    if row[id_column] != CLADE_ID_PREFIX + digest.hexdigest():
        raise ValueError(f"{id_column} does not match {taxa_column}.")
    return names


def _check_species_taxa(row, index, node, prefix):
    column = prefix + "_taxa"
    if row[column] != index.csv_for_node(node) or str(row["num_" + column]) != str(
        index.count_for_node(node)
    ):
        raise ValueError(f"Inconsistent species tree taxa or count for {column}.")


def _validate_split(row, index, parent, daughters):
    for prefix in ("species_event", "descendant_species"):
        _check_species_taxa(row, index, parent, prefix)
    names = _gene_taxa(row, "descendant_taxa", "gene_clade_id")
    if row["branch_clade_id"] != row["gene_clade_id"] or str(row["num_taxa"]) != str(
        len(names)
    ):
        raise ValueError("Inconsistent branch_clade_id, gene_clade_id or num_taxa.")
    children = []
    for side, node in zip(COVERAGE_SIDES, daughters, strict=True):
        if row[f"species_{side}_event_id"] != index.clade_id_for_node(node):
            raise ValueError(
                f"Noncanonical species {side} orientation at species_event_id."
            )
        for suffix in ("observed_species", "species_clade"):
            _check_species_taxa(row, index, node, f"{side}_{suffix}")
        try:
            complete = Decimal(str(row[f"{side}_species_coverage"])) == 1
        except InvalidOperation as exc:
            raise ValueError(f"Invalid {side} species coverage.") from exc
        if not complete:
            raise ValueError(f"Incomplete {side} species coverage.")
        child = _gene_taxa(row, side + "_taxa", side + "_clade_id")
        if len(child) < index.count_for_node(node):
            raise ValueError(f"Too few {side} genes for complete species coverage.")
        children.append(child)
    if tuple(sorted(children[0] + children[1])) != names:
        raise ValueError("Gene daughters must partition the parent gene taxa.")
    return names, children


def _validate_nesting(unique, index, splits):
    # Process enclosing gene sets first. Even when losses hide intervening
    # splits, a nested set cannot cross an already observed daughter.
    rows = unique.to_dict("records")
    rows.sort(key=lambda row: -int(row["num_taxa"]))
    owners: dict[str, tuple[str, int, str]] = {}
    root_size = None
    lineage_ids = set(unique.lineage_clade_id)
    known_lineages = {}
    for row in rows:
        event = row["species_event_id"]
        if event not in splits:
            raise ValueError("Unknown internal species_event_id for this species tree.")
        parent, daughters = splits[event]
        names, children = _validate_split(row, index, parent, daughters)
        lineage = row["lineage_clade_id"]
        gene = row["gene_clade_id"]
        is_root = row["node_class"] == "root"
        boundary = row["collapsed_event_boundary"] == "yes"
        if (is_root or boundary or gene in lineage_ids) and lineage != gene:
            raise ValueError("Inconsistent lineage_clade_id at a lineage root.")
        if is_root:
            root_size = len(names)
        if gene in lineage_ids:
            known_lineages[gene] = frozenset(names)
        enclosing = {owners.get(name) for name in names}
        if len(enclosing) != 1:
            raise ValueError("Inconsistent overlapping gene splits.")
        previous = enclosing.pop()
        if previous is not None:
            gene_id, species_mask, inherited = previous
            mask = index.mask_by_node[parent]
            if mask & ~species_mask or (gene_id == gene and mask != species_mask):
                raise ValueError("Inconsistent species mapping for nested gene split.")
            if gene_id == gene and not boundary and inherited != lineage:
                raise ValueError(
                    "Inconsistent lineage_clade_id at an immediate gene daughter."
                )
        for side, node, genes in zip(COVERAGE_SIDES, daughters, children, strict=True):
            child = row[side + "_clade_id"]
            if child in lineage_ids:
                known_lineages[child] = frozenset(genes)
            owners.update(
                dict.fromkeys(genes, (child, index.mask_by_node[node], lineage))
            )
    if root_size is not None and root_size != len(owners):
        raise ValueError("Gene root does not contain all splits for this tree_id.")
    # A missing lineage root (e.g. a partial speciation) has no taxon list.
    # For every exported root we can verify actual ancestor containment.
    for row in rows:
        ancestor = known_lineages.get(row["lineage_clade_id"])
        if ancestor is not None and not ancestor.issuperset(
            _csv_items(row["descendant_taxa"])
        ):
            raise ValueError("lineage_clade_id must identify an ancestor gene clade.")


def _validate_family(family, index, splits):
    # Every trait from one exact contrast run sees the same splits and
    # variances. Local branch numbers can change with Newick serialization.
    metadata = [c for c in _COLUMNS if c not in (*_VALUES, "trait", *_LOCAL_IDS)]
    unique = family[metadata].drop_duplicates()
    if len(unique) * family.trait.nunique() != len(family):
        raise ValueError(
            "Missing gene splits or inconsistent mappings or variances across traits."
        )
    if unique.event_source.nunique() != 1:
        raise ValueError("Mixed event_source metadata within tree_id.")
    if unique.duplicated(["lineage_clade_id", "species_event_id"]).any():
        raise ValueError("Repeated species event within a lineage.")
    if not unique.lineage_clade_id.str.fullmatch(_STABLE_ID).all():
        raise ValueError("Expected a stable lineage_clade_id.")
    _validate_nesting(unique, index, splits)


@dataclass(frozen=True)
class _Peak:
    score: float
    num_candidates: int
    opposite_sign_tie: bool
    winning_gene_clade_ids: str
    winning_lineage_clade_ids: str


def _family_peaks(family, tolerance):
    # Reduce only observed trait/event groups. Compare every candidate to
    # its group's actual maximum, never to another near-tied candidate.
    keys = ["trait", "species_event_id"]
    groups = family.groupby(keys, sort=False).ngroup().to_numpy()
    counts = np.bincount(groups)
    scores = family.standardized_contrast.to_numpy()
    magnitudes = np.abs(scores)
    maxima = np.zeros(len(counts))
    np.maximum.at(maxima, groups, magnitudes)
    bounds = lower_bound(maxima, tolerance, relative=True)
    winners = np.flatnonzero(magnitudes >= bounds[groups])

    # Sort once per family, keeping the two ID lists paired by row.
    genes = family.gene_clade_id.to_numpy()
    lineages = family.lineage_clade_id.to_numpy()
    traits = family.trait.to_numpy()
    events = family.species_event_id.to_numpy()
    order = np.lexsort((genes[winners], groups[winners]))
    for group, indices in groupby(winners[order], key=groups.__getitem__):
        tied = list(indices)
        positive = any(scores[i] > 0 for i in tied)
        negative = any(scores[i] < 0 for i in tied)
        conflict = positive and negative
        magnitude = maxima[group]
        peak = _Peak(
            0.0 if conflict else -magnitude if negative else magnitude,
            int(counts[group]),
            conflict,
            ",".join(genes[i] for i in tied),
            ",".join(lineages[i] for i in tied),
        )
        yield traits[tied[0]], events[tied[0]], peak


@dataclass(frozen=True)
class ReconciledResponse:
    tree_id: str
    trait: str
    peaks: dict[int, _Peak]

    def scores(self, edges):
        return np.array(
            [self.peaks[i].score if i in self.peaks else 0.0 for i in edges]
        )

    def detail(self, edge):
        peak = self.peaks.get(edge)
        return dict(
            covered=peak is not None,
            num_candidates=peak.num_candidates if peak else 0,
            opposite_sign_tie=peak.opposite_sign_tie if peak else False,
            winning_gene_clade_ids=peak.winning_gene_clade_ids if peak else "",
            winning_lineage_clade_ids=peak.winning_lineage_clade_ids if peak else "",
        )


def prepare_reconciled(forest, frame, responses):
    rows = _selected_contrasts(frame, responses)
    index = forest.index
    positions = {node: i for i, node in enumerate(forest.nodes)}
    splits = {
        index.clade_id_for_node(node): (
            node,
            sorted(node.children, key=index.names_for_node),
        )
        for node in forest.tree.traverse()
        if not node.is_leaf
    }
    pairs: list[ReconciledResponse] = []
    for tree_id, family in rows.groupby("tree_id", sort=True):
        _validate_family(family, index, splits)
        by_trait: dict[str, dict[int, _Peak]] = {}
        for trait, event, peak in _family_peaks(family, forest.tolerance):
            peaks = by_trait.setdefault(trait, {})
            numerator, denominator = splits[event][1]
            peaks[positions[numerator]] = peak
            peaks[positions[denominator]] = replace(
                peak, score=-peak.score if peak.score else 0.0
            )
        pairs.extend(
            ReconciledResponse(tree_id, trait, peaks)
            for trait, peaks in by_trait.items()
        )
    order = {name: i for i, name in enumerate(responses)}
    return sorted(pairs, key=lambda pair: (pair.tree_id, order[pair.trait]))


def reconciled_calibrations(
    forest, pairs, labels, groups, count, observed, sizes, replicates, seed
):
    patterns, _, inverse = _conditional_patterns(
        forest, labels, groups, count, replicates, seed
    )
    for pair, row in zip(pairs, observed, strict=True):
        # One lookup per species edge, including uncovered ones. Restore the
        # full draw multiplicities before computing any inclusive tail ranks.
        lookup = pair.scores(range(len(forest.nodes)))
        simulated = statistics(lookup[patterns], sizes)
        yield from calibrate(
            row[None, :], simulated[inverse], forest.tolerance, relative=True
        )

"""Validate direct NWKIT speciation PICs and orient support by species edge."""

import hashlib
import math
import re
from dataclasses import dataclass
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
    _validate_reconciliation_coverage,
    _validate_reconciliation_domains,
)
from nwkit.regress import _prepare_responses, _require_columns, _selected_traits
from nwkit.regression_scan_copies import CopySupport, Peak, family_copies
from nwkit.regression_scan_null import (
    _conditional_patterns,
    calibrate,
    lower_bound,
    reconciled_statistics,
)

_COLUMNS = BASE_CONTRAST_COLUMNS + RECONCILIATION_CONTEXT_COLUMNS
_LOCAL_IDS = [c for c in _COLUMNS if c.endswith("branch_id") or c == "lineage_id"]
_VALUES = ["raw_contrast", "standardized_contrast", "ancestral_estimate"]
_STABLE_ID = re.compile(re.escape(CLADE_ID_PREFIX) + "[0-9a-f]{64}")
_UNCOVERED = (CopySupport(), CopySupport())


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


def _input_contrasts(frame, responses):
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
    return rows


def _validate_pic_values(rows, *, exact=False):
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
    supplied = rows.standardized_contrast.to_numpy()
    matches = (
        np.array_equal(expected, supplied)
        if exact
        else np.allclose(expected, supplied, rtol=1e-12, atol=0)
    )
    if not matches or np.any((expected == 0) & (rows.raw_contrast.to_numpy() != 0)):
        raise ValueError(
            "Incoherent standardized_contrast, raw_contrast or contrast_variance."
        )


def _validate_anchors(rows, responses):
    rows = _prepare_responses(rows, responses, "complete")
    if not (rows._eligible_for_model & rows._coverage_for_model).all():
        raise ValueError("Every selected row must be eligible with complete coverage.")
    _validate_pic_values(rows)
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


def _full_contrasts(frame, responses):
    rows = _input_contrasts(frame, responses)
    _selected_traits(rows, responses, "--responses", "--response-contrasts")
    if rows.duplicated(["tree_id", "trait", "gene_clade_id"]).any():
        raise ValueError("Duplicated tree_id/trait/gene_clade_id PIC.")
    if (rows.contrast_variance < 2 * math.ulp(0.0)).any():
        raise ValueError(
            "contrast_variance must include two positive daughter lengths."
        )
    # The full export round-trips the kernel's double precision division.
    # A tolerance here can break tied PIC magnitudes before sign calibration.
    _validate_pic_values(rows, exact=True)
    if not (
        rows.evolution_parameter_name.eq("") & rows.evolution_parameter.eq("")
    ).all():
        raise ValueError("Brownian PICs require empty evolution parameter fields.")
    if (
        not rows.node_class.isin(["root", "intnode"]).all()
        or rows.event_type.eq("leaf").any()
    ):
        raise ValueError(
            "Expected only internal gene PICs and one root per tree and trait."
        )
    # Producer DataFrames have integer local IDs and counts, TSVs have strings.
    text = [c for c in _COLUMNS if c not in (*_VALUES, "contrast_variance")]
    rows[text] = rows[text].astype(str)
    _validate_reconciliation_domains(rows)
    _validate_reconciliation_coverage(rows)
    anchors = rows.loc[rows.coverage_status.eq("complete")]
    keys = ["tree_id", "trait"]
    if len(anchors[keys].drop_duplicates()) != len(rows[keys].drop_duplicates()):
        raise ValueError(
            "Full PIC scans require at least one eligible complete speciation anchor per tree_id and trait."
        )
    _validate_anchors(anchors, responses)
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


def _parent_genes(row):
    names = _gene_taxa(row, "descendant_taxa", "gene_clade_id")
    if row["branch_clade_id"] != row["gene_clade_id"] or str(row["num_taxa"]) != str(
        len(names)
    ):
        raise ValueError("Inconsistent branch_clade_id, gene_clade_id or num_taxa.")
    return names


def _check_partition(names, children):
    if tuple(sorted(children[0] + children[1])) != names:
        raise ValueError("Gene daughters must partition the parent gene taxa.")


def _validate_split(row, index, parent, daughters):
    for prefix in ("species_event", "descendant_species"):
        _check_species_taxa(row, index, parent, prefix)
    names = _parent_genes(row)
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
    _check_partition(names, children)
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
        peak = Peak(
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
    peaks: dict[int, Peak]
    aggregation: str = "extreme"

    def support(self, edge):
        peak = self.peaks.get(edge)
        return peak.support if peak else _UNCOVERED

    def scores(self, edges):
        """One signed column for the legacy scan, otherwise positive then negative."""
        if self.aggregation != "extreme":
            return np.array([(p.score, n.score) for p, n in map(self.support, edges)])
        return np.array([self.signed_score(i) for i in edges])

    def signed_score(self, edge):
        peak = self.peaks.get(edge)
        if peak:
            return peak.score
        return None if self.aggregation in ("directional", "adaptive") else 0.0

    def detail(self, edge, members=(False, False), boundary=(False, False)):
        peak = self.peaks.get(edge)
        result = dict(
            covered=peak is not None,
            num_candidates=peak.num_candidates if peak else 0,
            opposite_sign_tie=peak.opposite_sign_tie if peak else False,
            winning_gene_clade_ids=peak.winning_gene_clade_ids if peak else "",
            winning_lineage_clade_ids=peak.winning_lineage_clade_ids if peak else "",
        )
        if self.aggregation != "extreme":
            result["opposite_sign_tie"] = None
            directions = zip(("positive", "negative"), self.support(edge), strict=True)
            for d, (name, support) in enumerate(directions):
                result[f"{name}_score"] = support.score
                result[f"num_{name}_candidates"] = support.num_candidates
                result[f"num_{name}_copies"] = support.num_copies
                result[f"{name}_gene_clade_ids"] = support.gene_clade_ids
                result[f"{name}_lineage_clade_ids"] = support.lineage_clade_ids
                result[f"selected_{name}"] = members[d]
                result[f"{name}_boundary"] = boundary[d]
        return result

    def component_detail(self, edges, ids, direction, members, chosen):
        if self.aggregation == "extreme":
            return {}
        indices = sorted(np.flatnonzero(members), key=ids.__getitem__) if chosen else []
        support = [self.support(edges[i])[direction] for i in indices]
        return dict(
            selected_clade_ids=",".join(ids[indices]),
            selected_copy_counts=",".join(str(s.num_copies) for s in support),
            selected_gene_clade_ids=",".join(s.gene_clade_ids for s in support),
            selected_lineage_clade_ids=",".join(s.lineage_clade_ids for s in support),
        )


def _species_splits(forest):
    index = forest.index
    return {
        index.clade_id_for_node(node): (
            node,
            sorted(node.children, key=index.names_for_node),
        )
        for node in forest.tree.traverse()
        if not node.is_leaf
    }


def prepare_reconciled(forest, frame, responses, aggregation="extreme"):
    rows = _validate_anchors(_input_contrasts(frame, responses), responses)
    index = forest.index
    positions = {node: i for i, node in enumerate(forest.nodes)}
    splits = _species_splits(forest)
    pairs: list[ReconciledResponse] = []
    for tree_id, family in rows.groupby("tree_id", sort=True):
        _validate_family(family, index, splits)
        by_trait: dict[str, dict[int, Peak]] = {}
        reductions = (
            _family_peaks(family, forest.tolerance)
            if aggregation == "extreme"
            else family_copies(family, aggregation)
        )
        for trait, event, peak in reductions:
            peaks = by_trait.setdefault(trait, {})
            numerator, denominator = splits[event][1]
            peaks[positions[numerator]] = peak
            peaks[positions[denominator]] = peak.reverse()
        pairs.extend(
            ReconciledResponse(tree_id, trait, peaks, aggregation)
            for trait, peaks in by_trait.items()
        )
    order = {name: i for i, name in enumerate(responses)}
    return sorted(pairs, key=lambda pair: (pair.tree_id, order[pair.trait]))


def _matching_draws(pair, node_count, edges, patterns, inverse, conditioning):
    """Compare coverage before choosing any copies or inspecting their signs."""
    counts = np.zeros(node_count, dtype=np.int64)
    for edge, peak in pair.peaks.items():
        counts[edge] = peak.num_candidates
    observed = counts[edges]
    sampled = counts[patterns]
    keep = np.count_nonzero(sampled, axis=1) == np.count_nonzero(observed)
    if conditioning == "copies":
        keep &= sampled.sum(axis=1) == observed.sum()
    # Filter the draw indices, leaving every occurrence of each match intact.
    return inverse[keep[inverse]]


def reconciled_calibrations(
    forest,
    pairs,
    labels,
    groups,
    count,
    observed,
    sizes,
    replicates,
    seed,
    *,
    copy_conditioning=None,
):
    patterns, _, inverse = _conditional_patterns(
        forest, labels, groups, count, replicates, seed
    )
    if copy_conditioning is not None:
        edges = forest.maximal(labels[None, :])[0]
    for pair, row in zip(pairs, observed, strict=True):
        draws = inverse
        if copy_conditioning is not None:
            draws = _matching_draws(
                pair, len(forest.nodes), edges, patterns, inverse, copy_conditioning
            )
        # One lookup per species edge, including uncovered ones. Restore the
        # full draw multiplicities before computing any inclusive tail ranks.
        lookup = pair.scores(range(len(forest.nodes)))
        simulated = reconciled_statistics(lookup, sizes, patterns)
        yield from calibrate(
            row[None, :], simulated[draws], forest.tolerance, relative=True
        )
        # Release the unique-pattern matrix before gathering the next pair.
        del simulated

"""Validate unfiltered reconciled PIC trees and trace retained duplication paths."""

import math
from dataclasses import dataclass

from nwkit.contrast import COVERAGE_SIDES, _csv_items
from nwkit.regression_scan_reconciled import (
    _COLUMNS,
    _LOCAL_IDS,
    _VALUES,
    _check_partition,
    _check_species_taxa,
    _full_contrasts,
    _gene_taxa,
    _parent_genes,
    _species_splits,
    _validate_family,
)


@dataclass(frozen=True, slots=True)
class Daughter:
    gene: str
    taxa: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class Anchor:
    gene: str
    lineage: str
    orientation: int
    daughter: Daughter
    # Only the traversable subtree. Absent keys are terminal candidates.
    splits: dict[str, tuple[Daughter, Daughter]]


def _bind(ids, local, stable, column):
    """Check both directions of each local numbering, within one producer run."""
    if not local.isascii() or not local.isdecimal():
        raise ValueError(f"Expected nonnegative local {column}.")
    number = int(local)
    if (
        ids.setdefault(number, stable) != stable
        or ids.setdefault(stable, number) != number
    ):
        raise ValueError(f"Inconsistent local {column} and clade ID.")


def _validate_ids(rows, events):
    # Contrast and reconciliation can have different gene branch numberings.
    branches: dict = {}
    genes: dict = {}
    species: dict = {}
    # The i-th internal node in level order enqueues nodes 2i+1 and 2i+2.
    # PIC orientation is independent of which sister was serialized first.
    for i, row in enumerate(rows.values()):
        gene = row["gene_clade_id"]
        _bind(branches, row["branch_id"], gene, "branch_id")
        _bind(genes, row["gene_branch_id"], gene, "gene_branch_id")
        if row["node_class"] == "root" and genes[gene] != 0:
            raise ValueError("Expected gene_branch_id 0 at the gene root.")
        _bind(genes, row["lineage_id"], row["lineage_clade_id"], "lineage_id")
        for side in COVERAGE_SIDES:
            column = side + "_branch_id"
            _bind(branches, row[column], row[side + "_clade_id"], column)
        if (row["node_class"] == "root" and int(row["branch_id"]) != 0) or {
            int(row[side + "_branch_id"]) for side in COVERAGE_SIDES
        } != {2 * i + 1, 2 * i + 2}:
            raise ValueError("Expected zero-based level-order contrast branch_ids.")
        for prefix in ("species_", "species_numerator_", "species_denominator_"):
            event = row[prefix + "event_id"]
            if event:
                column = prefix + "branch_id"
                _bind(species, row[column], event, column)
                number = species[event]
                if (
                    event not in events
                    or number >= len(events)
                    or (number == 0) != events[event].is_root
                ):
                    raise ValueError(
                        f"Invalid reconciliation {column} or species root."
                    )

    # The PIC export has reconciliation IDs only for internal nodes. Recover
    # their queue order, allowing either sister in each pair of slots.
    for i, gene in enumerate(sorted(rows, key=genes.__getitem__)):
        row = rows[gene]
        for side in COVERAGE_SIDES:
            child = row[side + "_clade_id"]
            if child in rows and (genes[child] - 1) // 2 != i:
                raise ValueError("Expected level-order reconciliation gene_branch_id.")


def _constrain_weight(child, mean, raw, weights, *, terminal_sister):
    # x - mean equals the fraction of the total variance on x's own
    # edge times the raw PIC oriented toward x. Intersect across traits.
    x = child["ancestral_estimate"]
    if raw == 0:
        if x != mean:
            raise ValueError("Inconsistent ancestral estimate for zero raw_contrast.")
        return
    if terminal_sister:
        # Subtraction is monotone. Try the doubles bracketing the exact
        # inverse, including the finite neighbor if x - raw overflows.
        tip = x - raw
        if x - tip != raw:
            tip = math.nextafter(tip, math.inf if x - tip > raw else -math.inf)
            if x - tip != raw:
                raise ValueError("No finite terminal value can reproduce raw_contrast.")
    delta = x - mean if raw > 0 else mean - x
    # A very small positive weight can round the mean onto an endpoint.
    error = 8 * max(math.ulp(x), math.ulp(mean), math.ulp(delta))
    if not math.isfinite(delta) or abs(delta) - abs(raw) > error:
        raise ValueError("Inconsistent ancestral estimate and raw_contrast.")

    # Enclose the numerator first. Dividing the weight and its margin
    # separately can round a subnormal interval to a single wrong value.
    def bound(offset, toward):
        numerator = math.nextafter(delta + offset, toward)
        return math.nextafter(numerator / abs(raw), toward)

    gene = child["gene_clade_id"]
    low, high = weights.get(gene, (0.0, 1.0))
    low = max(low, bound(-error, -math.inf))
    high = min(high, bound(error, math.inf))
    if low > high:
        raise ValueError("Inconsistent ancestral weights for raw_contrast.")
    weights[gene] = low, high


def _validate_internal_contrasts(rows, weights):
    for row in rows.values():
        left = rows.get(row["numerator_clade_id"])
        right = rows.get(row["denominator_clade_id"])
        raw = row["raw_contrast"]
        if left is not None and right is not None:
            expected = left["ancestral_estimate"] - right["ancestral_estimate"]
            if expected != raw:
                raise ValueError(
                    "Incoherent raw_contrast and daughter ancestral estimates."
                )
        mean = row["ancestral_estimate"]
        if left is None and right is None:
            # Both tips are within |raw| of their weighted mean, allowing
            # for rounding of the weights, products and sum. Above this
            # magnitude both doubles lie on at least this coarse a grid.
            lower = abs(mean) - abs(raw) - 8 * math.ulp(mean)
            if lower > 0 and raw % math.ulp(lower):
                raise ValueError("Impossible raw_contrast between terminal values.")
        # Estimate both fractions directly when possible. Subtracting a
        # fraction near one from one can lose the entire smaller fraction.
        if left is not None:
            _constrain_weight(left, mean, raw, weights, terminal_sister=right is None)
        if right is not None:
            _constrain_weight(right, mean, -raw, weights, terminal_sister=left is None)


def _validate_variances(rows, children, weights):
    """Propagate lower bounds on Brownian variance in reverse level order."""
    inherited: dict[str, float] = {}
    for gene in reversed(rows):
        v = rows[gene]["contrast_variance"]
        left, right = children[gene]
        lo_a, hi_a = weights.get(left.gene, (0.0, 1.0))
        lo_b, hi_b = weights.get(right.gene, (0.0, 1.0))
        a = max(inherited.get(left.gene, 0.0), v * max(lo_a, 1 - hi_b))
        b = max(inherited.get(right.gene, 0.0), v * max(lo_b, 1 - hi_a))
        # Positive original edges add to the inherited terms. Allow rounding
        # when a very short edge disappears in the producer's addition.
        if (
            a / v > hi_a + 8 * math.ulp(hi_a)
            or b / v > hi_b + 8 * math.ulp(hi_b)
            or a - (v - b) > 8 * math.ulp(v)
        ):
            raise ValueError("Inconsistent Brownian contrast variance hierarchy.")
        # Over a <= t <= v-b the concave inherited variance t*(1-t/v)
        # is smallest at the endpoint nearest zero or v.
        small = min(a, b)
        bound = small * (1 - small / v)
        # The kernel uses small / (1 + small / large). Round the bound
        # down at every split so a long chain cannot accumulate upward
        # error. Since small/v <= 1/2, ulps of small cover the rounded
        # total and the three operations in each evaluation.
        inherited[gene] = max(0.0, bound - 8 * math.ulp(small))


def _topology(rows):
    """Every internal daughter must have its own row, and exactly one parent.

    Strictly decreasing hashed partitions rule out cycles. Therefore one
    parentless root also guarantees connectivity, without recursive traversal.
    """
    children = {}
    parents = {}
    for gene, row in rows.items():
        taxa = [
            _gene_taxa(row, side + "_taxa", side + "_clade_id")
            for side in COVERAGE_SIDES
        ]
        _check_partition(_parent_genes(row), taxa)
        if row["eligible"] == "no" and taxa[0] > taxa[1]:
            raise ValueError("Noncanonical gene PIC orientation.")
        left, right = (
            Daughter(row[side + "_clade_id"], names)
            for side, names in zip(COVERAGE_SIDES, taxa, strict=True)
        )
        children[gene] = left, right
        for child in (left, right):
            if child.gene in parents:
                raise ValueError("Shared gene daughter or duplicate PIC in tree.")
            parents[child.gene] = gene
            if len(child.taxa) > 1 and child.gene not in rows:
                raise ValueError(
                    "Missing internal gene PIC. Use --event-type all --eligible-only no."
                )
    roots = rows.keys() - parents.keys()
    if len(roots) != 1 or roots != {
        g for g, r in rows.items() if r["node_class"] == "root"
    }:
        raise ValueError(
            "Expected exactly one gene root containing all PICs per tree and trait."
        )
    for gene, row in rows.items():
        parent = rows.get(parents.get(gene))
        lineage = gene
        if (
            parent
            and parent["event_type"] == "speciation"
            and row["collapsed_event_boundary"] == "no"
        ):
            lineage = parent["lineage_clade_id"]
        if row["lineage_clade_id"] != lineage:
            raise ValueError("Inconsistent lineage_clade_id at gene split.")
    return children


def _species_sets(rows, forest, events):
    observed = {}
    tips = set(forest.names)
    for gene, row in rows.items():
        names = _csv_items(row["descendant_species_taxa"])
        species = frozenset(names)
        if (
            tuple(sorted(species)) != names
            or not species <= tips
            or len(names) > int(row["num_taxa"])
            or row["num_descendant_species_taxa"] != str(len(names))
        ):
            raise ValueError("Invalid descendant_species_taxa or count.")
        if row["mapping_status"] == "mapped":
            event = events.get(row["species_event_id"])
            if event is None:
                raise ValueError("Unknown mapped species_event_id.")
            _check_species_taxa(row, forest.index, event, "species_event")
            # An explicit NHX placement can differ from the descendant LCA.
            if row["event_source"] != "nhx":
                index = forest.index
                if (
                    not species
                    or not species.issubset(index.names_for_node(event))
                    or any(
                        species.issubset(index.names_for_node(c))
                        for c in event.children
                    )
                ):
                    raise ValueError("Species mapping disagrees with descendant LCA.")
        elif row["species_event_taxa"] or row["num_species_event_taxa"] not in (
            "",
            "0",
        ):
            raise ValueError("Unexpected species event taxa on unmapped PIC.")
        observed[gene] = species
    return observed


def _validate_automatic_event(row, daughters, rows, observed, spare_leaves):
    """Reconstruct the two automatic event calls from the exported mappings."""
    source = row["event_source"]
    internal = [rows[c.gene] for c in daughters if c.gene in rows]
    unmapped = any(c["mapping_status"] == "unmapped" for c in internal)
    species = observed[row["gene_clade_id"]]
    if row["mapping_status"] == "unmapped":
        if row["event_type"] != "unresolved" or (not unmapped and not spare_leaves):
            raise ValueError(f"Inconsistent unmapped {source} event.")
        return
    if unmapped:
        raise ValueError(f"Mapped {source} event has an unmapped daughter.")
    # A leaf maps to the parent LCA only for a singleton species set.
    same_lca = len(species) == 1 or any(
        c["species_event_id"] == row["species_event_id"] for c in internal
    )
    # Each unexported leaf of a mapped event contributes one species.
    total = sum(len(observed[c.gene]) if c.gene in observed else 1 for c in daughters)
    duplicate = same_lca if source == "lca" else total > len(species)
    expected = "duplication" if duplicate else "speciation"
    if row["event_type"] != expected or (row["eligible"] == "yes") != (not same_lca):
        raise ValueError(
            f"Inconsistent event_type or eligibility for {source} mapping."
        )


def _nhx_mapped_tips(rows, children):
    # NHX S can invalidate a tip without changing the species masks.
    # Reaching speciation orientation proves all tips mapped.
    proven: set[str] = set()
    for gene in reversed(rows):
        row = rows[gene]
        if row["transfer_source_species"] and (
            row["transfer_source_species"] == row["transfer_destination_species"]
        ):
            raise ValueError("Identical NHX transfer endpoints.")
        if all(c.gene in proven for c in children[gene]) or (
            row["mapping_status"] == "mapped"
            and row["event_type"] == "speciation"
            and row["reason"] != "descendant_mapping_unresolved"
        ):
            proven.add(gene)
    return proven


def _validate_reason(row, nhx):
    """Follow reconcile's precedence of mapping, event, then orientation."""
    reason = row["reason"]
    if row["mapping_status"] == "unmapped":
        valid = reason == "descendant_mapping_unresolved" or (
            nhx and reason in {"ambiguous_nhx_S", "nhx_S_not_in_species_tree"}
        )
    elif row["event_type"] == "unresolved":
        valid = nhx and reason in {
            "missing_nhx_D",
            "invalid_nhx_D",
            "invalid_nhx_H",
            "invalid_nhx_H_endpoints",
            "ambiguous_nhx_H_endpoint",
            "nhx_H_endpoint_not_in_species_tree",
            "nhx_H_source_conflicts_with_S",
        }
    elif row["event_type"] != "speciation":
        valid = reason == "event_not_speciation"
    elif row["eligible"] == "yes":
        valid = reason == ""
    else:
        # Mapped NHX exclusions depend on the observed daughter species.
        valid = nhx or reason == "children_do_not_match_distinct_species_clades"
    if not valid:
        raise ValueError("Inconsistent exclusion reason for event or mapping status.")


def _check_nhx_exclusion(row, sides, missing, index, splits):
    if (
        row["mapping_status"] != "mapped"
        or row["event_type"] != "speciation"
        or row["reason"] == "descendant_mapping_unresolved"
    ):
        return
    event = row["species_event_id"]
    reason = "mapped_to_species_leaf"
    if event in splits:
        reason = "children_do_not_match_distinct_species_clades"
        # Any species absent from internal daughters requires its own tip.
        # A spare tip can only repeat a species, precluding distinct sides.
        sides = sides + [{s} for s in missing]
        if len(sides) == 2 and all(sides):
            a, b = (set(index.names_for_node(n)) for n in splits[event][1])
            x, y = sides
            if (x <= a and y <= b) or (x <= b and y <= a):
                raise ValueError("Inconsistent NHX speciation eligibility.")
    if row["reason"] != reason:
        raise ValueError("Inconsistent NHX speciation exclusion reason.")


def _validate_species(rows, children, observed, index, splits):
    nhx = next(iter(rows.values()))["event_source"] == "nhx"
    mapped_tips_required = _nhx_mapped_tips(rows, children) if nhx else set()
    for gene, row in rows.items():
        _validate_reason(row, nhx)
        # Eligible sides export their observed species, even for tips.
        sides = []
        eligible = row["eligible"] == "yes"
        if eligible or gene in mapped_tips_required:
            if not observed[gene] or row["reason"] == "descendant_mapping_unresolved":
                source = row["event_source"].upper()
                raise ValueError(f"Inconsistent unmapped tips in {source} hierarchy.")
            mapped_tips_required.update(
                c.gene for c in children[gene] if c.gene in rows
            )
        if eligible and row["species_event_id"] not in splits:
            raise ValueError("Expected an internal species event for speciation.")
        for i, (side, child) in enumerate(
            zip(COVERAGE_SIDES, children[gene], strict=True)
        ):
            taxa = observed.get(child.gene)
            if eligible:
                node = splits[row["species_event_id"]][1][i]
                if row["species_" + side + "_event_id"] != index.clade_id_for_node(
                    node
                ):
                    raise ValueError("Inconsistent species daughter orientation.")
                _check_species_taxa(row, index, node, side + "_species_clade")
                side_species = frozenset(
                    _csv_items(row[side + "_observed_species_taxa"])
                )
                if len(side_species) > len(child.taxa) or (
                    taxa is not None and side_species != taxa
                ):
                    raise ValueError("Gene daughter disagrees with observed species.")
                taxa = side_species
            if taxa is not None:
                sides.append(taxa)
        known = set().union(*sides)
        missing = observed[gene] - known
        spare_leaves = 2 - len(sides) - len(missing)
        if not known <= observed[gene] or spare_leaves < 0:
            raise ValueError("Inconsistent descendant species at gene split.")
        if not nhx:
            _validate_automatic_event(row, children[gene], rows, observed, spare_leaves)
        elif not eligible:
            _check_nhx_exclusion(row, sides, missing, index, splits)


def _retained(gene, event, target, rows, children, observed):
    row = rows.get(gene)
    if not row or (
        row["event_type"] != "duplication"
        or row["event_status"] != "resolved"
        or row["mapping_status"] != "mapped"
        or row["species_event_id"] != event
        or row["collapsed_event_boundary"] != "no"
        or observed[gene] != target
    ):
        return False
    # A terminal gene cannot establish retention of a multispecies clade.
    return all(
        observed[c.gene] == target if c.gene in observed else len(target) == 1
        for c in children[gene]
    )


def _paths(rows, children, observed, foreground):
    groups: dict[int, list[Anchor]] = {}
    used: set[str] = set()
    for gene, row in sorted(rows.items()):
        if row["coverage_status"] != "complete":
            continue
        for i, side in enumerate(COVERAGE_SIDES):
            event = row["species_" + side + "_event_id"]
            if event not in foreground:
                continue
            edge, target = foreground[event]
            daughter = children[gene][i]
            splits = {}
            stack = [daughter.gene]
            while stack:
                node = stack.pop()
                if _retained(node, event, target, rows, children, observed):
                    splits[node] = children[node]
                    stack.extend(c.gene for c in children[node])
            if gene in used or not used.isdisjoint(splits):
                raise ValueError("A gene PIC cannot be shared between anchors.")
            used.add(gene)
            used.update(splits)
            anchor = Anchor(gene, row["lineage_clade_id"], 1 - 2 * i, daughter, splits)
            groups.setdefault(edge, []).append(anchor)
    return groups, sorted(used)


def validated_paths(forest, edges, frame, responses):
    """Share one validated path design across the exact traits of each family."""
    rows = _full_contrasts(frame, responses)
    index = forest.index
    events = {index.clade_id_for_node(n): n for n in forest.tree.traverse()}
    splits = _species_splits(forest)
    foreground = {
        index.clade_id_for_node(forest.nodes[i]): (
            i,
            frozenset(index.names_for_node(forest.nodes[i])),
        )
        for i in edges
    }
    metadata = [c for c in _COLUMNS if c not in (*_VALUES, "trait", *_LOCAL_IDS)]
    for tree_id, family in rows.groupby("tree_id", sort=True):
        # Duplicates were rejected above. Each distinct metadata record
        # therefore needs to occur once for every selected family trait.
        if len(family[metadata].drop_duplicates()) * family.trait.nunique() != len(
            family
        ):
            raise ValueError(
                "Missing splits or inconsistent mappings or variances across traits."
            )
        if family.event_source.nunique() != 1:
            raise ValueError("Mixed event_source metadata within tree_id.")
        _validate_family(family[family.coverage_status == "complete"], index, splits)
        by_trait = {}
        for trait, table in family.groupby("trait", sort=False):
            ordered = sorted(
                table.to_dict("records"), key=lambda r: int(r["branch_id"])
            )
            by_trait[trait] = {r["gene_clade_id"]: r for r in ordered}
        nodes = next(iter(by_trait.values()))
        children = _topology(nodes)
        for records in by_trait.values():
            _validate_ids(records, events)
        observed = _species_sets(nodes, forest, events)
        _validate_species(nodes, children, observed, index, splits)
        weights: dict[str, tuple[float, float]] = {}
        for records in by_trait.values():
            _validate_internal_contrasts(records, weights)
        _validate_variances(nodes, children, weights)
        groups, used = _paths(nodes, children, observed, foreground)
        for trait in responses:
            if trait in by_trait:
                yield tree_id, trait, groups, used, by_trait[trait]


def path_designs(forest, edges, frame, responses):
    for tree_id, trait, groups, used, records in validated_paths(
        forest, edges, frame, responses
    ):
        values = {g: records[g]["standardized_contrast"] for g in used}
        yield tree_id, trait, groups, values

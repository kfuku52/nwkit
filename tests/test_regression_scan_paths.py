"""Producer contracts and traversal boundaries for the fixed-label PIC scan."""

import json
import math

import numpy as np
import pandas as pd
import pytest
from ete4 import Tree

from nwkit.contrast import build_contrast_table
from nwkit.reconcile import build_reconciliation_table
from nwkit.reconciliation_properties import COLLAPSED_EVENT_BOUNDARY_PROP
from tests.test_regression_scan_reconciled import SPECIES, labels, scan

NESTED = "(((A1:1,A2:1):1,A3:1):1,(B1:1,(B2:1,B3:1):1):1)"
VALUES = dict(A1=10, A2=-10, A3=4, B1=-3, B2=-9, B3=7)
Z = "standardized_contrast"
MEAN = "ancestral_estimate"
SPECIES_FIELDS = ["descendant_species_taxa", "num_descendant_species_taxa"]


def full_table(
    newick=NESTED + ";",
    values=VALUES,
    *,
    family="001",
    reverse=False,
    multiple=False,
    source="lca",
    setup=None,
    species_tree=SPECIES,
):
    tree, species = Tree(newick), Tree(species_tree)
    if reverse:
        for root in (tree, species):
            for node in root.traverse():
                if not node.is_leaf:
                    node.swap_children()
    if setup:
        setup(tree)
    mapping = {name: name[0] for name in tree.leaf_names()}
    rec = build_reconciliation_table(
        tree, species, mapping, event_source=source, tree_id=family
    )
    traits = {"y": values}
    if multiple:
        traits["z"] = {name: 2 - v**2 for name, v in values.items()}
    return build_contrast_table(
        tree,
        traits,
        tree_id=family,
        event_type="all",
        eligible_only=False,
        reconciliation_by_id=rec.set_index("gene_clade_id", drop=False).to_dict(
            "index"
        ),
    )


def sign_scan(table, positive="ACE", **kwargs):
    options = dict(null_model="pic-sign", min_support=1, data=labels(positive))
    return scan(table, **(options | kwargs))


def reject_scan(match, *args, **kwargs):
    with pytest.raises(ValueError, match=match):
        sign_scan(*args, **kwargs)


def clade(result, taxa):
    return result.clades.set_index("descendant_taxa").loc[taxa]


def nested_paths(side, a, b, c):
    """Expected scores in tip order."""
    r2, r3 = math.sqrt(2), math.sqrt(3)
    if side == "A":
        return [(a + b + c) / r3, (a + b - c) / r3, (a - b) / r2]
    return [(-a + b) / r2, (-a - b + c) / r3, (-a - b - c) / r3]


def annotate_nhx(tree, nested=False):
    for node in tree.traverse():
        if not node.is_leaf:
            node.add_prop("D", "Y" if nested and not node.is_root else "N")


@pytest.mark.parametrize(
    "reason",
    ["children_do_not_match_distinct_species_clades", "descendant_mapping_unresolved"],
)
def test_nhx_cannot_hide_proven_anchor(reason):
    def annotate(tree):
        annotate_nhx(tree)
        tree.add_prop("D", "Y")

    values = dict(A=4, B=3, C=2, D=1, E=3, F=1)
    table = full_table(SPECIES, values, source="nhx", setup=annotate)
    row = sign_scan(table, "ABE").summary.iloc[0]
    assert row.pool_size == 4 and row.p_global == 0.5
    hidden = table.descendant_taxa == "A,B,C,D"
    fields = table.filter(
        regex="species_(numerator|denominator)|_species_(clade|coverage)|observed_species"
    ).columns
    table = table.astype(str)
    table.loc[hidden, fields] = ""
    status = ["eligible", "coverage_status", "reason"]
    table.loc[hidden, status] = ["no", "not-applicable", reason]
    reject_scan("NHX", table, "ABE")


def test_nhx_unmapped_tip_with_full_mask():
    def annotate(tree):
        annotate_nhx(tree)
        tree["A"].add_prop("S", "unknown")

    table = full_table(
        SPECIES, dict.fromkeys("ABCDEF", 0), source="nhx", setup=annotate
    )
    assert table.iloc[0].reason == "descendant_mapping_unresolved"
    assert sign_scan(table, "ABE").summary.num_signs.item() == 1


def test_nhx_excluded_speciation_cannot_expand_as_duplication():
    table = full_table(
        "((A1:1,A2:1):1,B1:1);",
        dict(A1=4, A2=-4, B1=0),
        source="nhx",
        setup=annotate_nhx,
    )
    excluded = table.reason == "mapped_to_species_leaf"
    assert excluded.sum() == 1 and sign_scan(table).summary.num_signs.item() == 1
    table.loc[excluded, "event_type"] = "duplication"
    reject_scan("reason", table)
    table.loc[excluded, "reason"] = "event_not_speciation"
    assert sign_scan(table).summary.num_signs.item() == 2


@pytest.mark.parametrize("side", ["A", "B"])
@pytest.mark.parametrize("aggregation", ["directional", "adaptive"])
def test_one_winner_per_sign_on_nested_paths(side, aggregation):
    table = full_table()
    root = table.iloc[0]
    z = table.set_index("descendant_taxa").standardized_contrast
    b, c = ("A1,A2,A3", "A1,A2") if side == "A" else ("B1,B2,B3", "B2,B3")
    candidates = nested_paths(side, root.standardized_contrast, z[b], z[c])
    row = clade(sign_scan(table, side, copy_aggregation=aggregation), side)
    assert row.num_candidates == row.num_expanded_anchors == 1
    assert row.num_path_candidates == 3
    for sign, name in [(1, "positive"), (-1, "negative")]:
        best = max(sign * v for v in candidates)
        assert best > 0
        assert row[name + "_score"] == pytest.approx(best)
        assert row["num_" + name + "_candidates"] == row["num_" + name + "_copies"] == 1
        assert row[name + "_gene_clade_ids"] == root.gene_clade_id
        assert row[name + "_lineage_clade_ids"] == root.lineage_clade_id
        tip = side + str(candidates.index(sign * best) + 1)
        assert json.loads(row[name + "_terminal_gene_taxa"]) == [[tip]]
        column = "numerator" if (table.numerator_taxa == tip).any() else "denominator"
        assert (
            row[name + "_terminal_gene_clade_ids"]
            == table.loc[table[column + "_taxa"] == tip, column + "_clade_id"].item()
        )


@pytest.mark.parametrize("lost", [False, True])
def test_multispecies_retention_boundary(lost):
    other = "A2:1" if lost else "(A2:1,B2:1):1"
    tree = f"(((A1:1,B1:1):1,{other}):1,(C1:1,D1:1):1);"
    values = dict.fromkeys(Tree(tree).leaf_names(), 0)
    values.update(A1=15, B1=-1, A2=-3)
    table = full_table(tree, values)
    root = table.iloc[0]
    dup = table[table.event_type == "duplication"].iloc[0]
    row = clade(sign_scan(table, "AB"), "A,B")
    if lost:
        assert row.num_path_candidates == 1 and row.num_expanded_anchors == 0
        assert row.positive_score == root.standardized_contrast
        assert row.positive_terminal_gene_clade_ids == dup.gene_clade_id
        assert json.loads(row.positive_terminal_gene_taxa) == [["A1", "A2", "B1"]]
    else:
        assert row.num_path_candidates == 2 and row.num_expanded_anchors == 1
        assert row.positive_score == pytest.approx(
            (root.standardized_contrast + dup.standardized_contrast) / math.sqrt(2)
        )
        assert row.positive_terminal_gene_clade_ids == dup.numerator_clade_id
        assert json.loads(row.positive_terminal_gene_taxa) == [["A1", "B1"]]
        assert json.loads(row.negative_terminal_gene_taxa) == [["A2", "B2"]]


@pytest.mark.parametrize(
    "stop", ["collapsed", "unmapped", "unresolved", "transfer", "speciation"]
)
def test_nhx_path_stops(stop):
    def annotate(tree):
        annotate_nhx(tree, nested=True)
        node = tree.children[0]
        if stop == "collapsed":
            node.add_prop(COLLAPSED_EVENT_BOUNDARY_PROP, "Y")
        elif stop == "unmapped":
            node.add_prop("S", "unknown")
        elif stop == "unresolved":
            node.del_prop("D")
        elif stop == "transfer":
            node.add_prop("H", "Y")
        else:
            node.add_prop("D", "N")

    table = full_table(source="nhx", setup=annotate)
    root = table.iloc[0]
    assert root.eligible == "yes"
    child = table[table.gene_clade_id == root.numerator_clade_id].iloc[0]
    assert child.eligible == "no"
    if stop == "unmapped":
        assert child.event_type == "duplication" and child.species_event_id == ""
    row = clade(sign_scan(table, "A"), "A")
    assert row.num_path_candidates == 1 and row.num_expanded_anchors == 0
    assert row.positive_score == root.standardized_contrast
    assert row.positive_terminal_gene_clade_ids == root.numerator_clade_id
    assert json.loads(row.positive_terminal_gene_taxa) == [["A1", "A2", "A3"]]
    if stop in ("unmapped", "unresolved"):
        table.loc[table.gene_clade_id == child.gene_clade_id, "reason"] = (
            "event_not_speciation"
        )
        reject_scan("reason", table)


@pytest.mark.parametrize("source", ["lca", "nhx"])
def test_exclude_partial_and_unmapped_ancestors(source):
    tree = "(((A1:1,B1:1):1,C1:1):1,X1:1);"
    table = full_table(
        tree, dict(A1=2, B1=1, C1=99, X1=4), source=source, setup=annotate_nhx
    )
    assert set(table.coverage_status) == {"complete", "partial", "not-applicable"}
    row = sign_scan(table, "CE").summary.iloc[0]
    assert row.num_covered_clades == 0 and row.p_global == 1
    assert sign_scan(table).summary.num_covered_clades.item() == 1
    table.loc[table.coverage_status == "partial", "reason"] = "mapped_to_species_leaf"
    reject_scan("reason", table)


@pytest.mark.parametrize("source", ["lca", "species-overlap"])
def test_unmapped_leaf_adds_no_species(source):
    tree = "(((A1:1,A2:1):1,B1:1):1,X1:1);"
    table = full_table(tree, dict(A1=1, A2=1, B1=0, X1=2), source=source)
    sign_scan(table)
    root = table.node_class == "root"
    table.loc[root, SPECIES_FIELDS] = ["A,B,C", 3]
    reject_scan("unmapped", table)


@pytest.mark.parametrize("unmapped", [False, True])
def test_eligible_nhx_ancestor_requires_mapped_tips(unmapped):
    def annotate(tree):
        annotate_nhx(tree, nested=True)
        if unmapped:
            tree.children[0].add_prop("S", "unknown")

    table = full_table(source="nhx", setup=annotate)
    sign_scan(table)
    pair = table.descendant_taxa == "A1,A2"
    bad = table.copy()
    bad.loc[pair, ["event_type", "reason"]] = [
        "speciation",
        "descendant_mapping_unresolved",
    ]
    reject_scan("unmapped", bad)
    table.loc[pair, SPECIES_FIELDS] = ["", 0]
    reject_scan("unmapped", table)


def test_reject_anchorless_pair():
    missing = full_table("(A1:1,A2:1);", dict(A1=1, A2=0), family="missing")
    reject_scan("anchor", pd.concat([full_table(), missing]))
    reject_scan("absent", full_table(), responses="y,absent")


def test_reject_filtered_or_duplicate_pics():
    table = full_table()
    reject_scan("Missing internal", table[table.eligible == "yes"])
    reject_scan("Missing internal", table[table.descendant_taxa != "B2,B3"])
    reject_scan("uplicat", pd.concat([table, table.iloc[[-1]]]))
    for kind in ("intnode", "root"):
        reject_scan("root", table.assign(node_class=kind))
    # A dropped duplication above two complete clades leaves a forest.
    joined = full_table(f"({NESTED}:1,(C1:1,D1:1):1);", VALUES | dict(C1=0, D1=1))
    reject_scan("root", joined[joined.node_class != "root"])


@pytest.mark.parametrize(
    "column,value",
    [
        ("branch_id", "0"),
        ("gene_branch_id", "-1"),
        ("gene_branch_id", "999"),
        ("gene_branch_id", "5"),
        ("denominator_branch_id", "0"),
        ("lineage_id", "99"),
        ("lineage_clade_id", "bogus"),
        ("gene_clade_id", "bogus"),
        ("branch_clade_id", "bad"),
        ("numerator_clade_id", "bad"),
        ("denominator_taxa", "B1"),
        ("num_taxa", "1"),
        ("event_type", "leaf"),
        ("event_status", "unresolved"),
        ("mapping_status", "unmapped"),
        ("species_event_id", "bad"),
        ("collapsed_event_boundary", "yes"),
        ("coverage_status", "complete"),
        ("eligible", "yes"),
        ("species_numerator_branch_id", "1"),
        ("num_descendant_species_taxa", "2"),
        ("descendant_species_taxa", "B"),
        ("species_event_taxa", "B"),
        ("denominator_species_coverage", "1"),
        ("branch_length_mode", "unit"),
        ("evolution_model", "ou"),
        ("evolution_parameter_name", "lambda"),
        ("evolution_parameter", "1"),
        ("raw_contrast", "1e-750"),
        ("contrast_variance", "0"),
        ("contrast_variance", "-1"),
        (Z, "0.123"),
        (MEAN, "inf"),
        (Z, "nan"),
    ],
)
def test_bad_background_nonanchor(column, value):
    table = full_table().astype(str)
    table.loc[table.descendant_taxa == "A1,A2,A3", column] = value
    reject_scan(None, table, "B")


def test_hashed_partition_and_canonical_orientation():
    table = full_table()
    idx = table.descendant_taxa == "A1,A2,A3"
    for suffix in ("clade_id", "taxa", "branch_id"):
        cols = ["numerator_" + suffix, "denominator_" + suffix]
        table.loc[idx, cols] = table.loc[idx, cols[::-1]].to_numpy()
    reject_scan("orientation", table)
    # Correct hashes, invalid partition.
    table = full_table()
    for col in ("denominator_taxa", "denominator_clade_id", "denominator_branch_id"):
        table.loc[idx, col] = table.loc[table.descendant_taxa == "B2,B3", col].item()
    reject_scan("partition", table)


def test_independent_level_order_ids():
    table = full_table(multiple=True)
    columns = ["branch_id", "numerator_branch_id", "denominator_branch_id"]
    # Reverse gene children for trait z alone.
    reverse = full_table(reverse=True).set_index("gene_clade_id")
    z = table.trait == "z"
    table.loc[z, columns] = reverse.loc[
        table.loc[z, "gene_clade_id"], columns
    ].to_numpy()
    sign_scan(table, responses="y,z")
    for swaps in ({0: 987}, {1: 2, 2: 1}, {7: 10, 10: 7}):
        bad = table.copy()
        bad.loc[z, columns] = bad.loc[z, columns].replace(swaps)
        reject_scan("level-order", bad, responses="y,z")


@pytest.mark.parametrize(
    "columns,old,new",
    [
        (["gene_branch_id", "lineage_id"], 0, 5),
        (["species_branch_id"], 3, 0),
        (["species_branch_id"], 3, 11),
        (["species_branch_id", "species_numerator_branch_id"], 7, 999),
    ],
)
def test_reconciliation_ids(columns, old, new):
    table = full_table().astype(str)
    table[columns] = table[columns].replace(str(old), str(new))
    reject_scan("branch_id", table)


def test_mapped_species_root_requires_zero_id():
    table = full_table("((A1:1,B1:1):1,E1:1);", dict(A1=2, B1=1, E1=0))
    sign_scan(table)
    table.loc[table.node_class == "root", "species_branch_id"] = 10
    reject_scan("species_branch_id", table)


def test_cross_trait_and_anchor_errors():
    table = full_table(multiple=True)
    idx = (table.trait == "z") & (table.descendant_taxa == "A1,A2")
    reject_scan("across traits", table[~idx], responses="y,z")
    bad = table.copy()
    bad.loc[idx, "contrast_variance"] *= 4
    bad.loc[idx, Z] /= 2
    reject_scan("across traits", bad, responses="y,z")
    reject_scan("unreplicated", table.assign(sampling_variance=0))
    bad = table.copy()
    bad.loc[bad.node_class == "root", "reason"] = "excluded"
    reject_scan("reason", bad)
    reject_scan("finite", table.assign(contrast_variance=np.inf))


def test_daughter_estimates_per_trait():
    table = full_table(multiple=True)
    child = (table.trait == "z") & (table.descendant_taxa == "B1,B2,B3")
    table.loc[child, MEAN] += 1
    reject_scan("raw_contrast", table, responses="y,z")


def test_one_ulp_pic_errors():
    table = full_table()
    table.at[1, Z] = math.nextafter(table.at[1, Z], 0)
    reject_scan(Z, table)

    table = full_table()
    raw = math.nextafter(table.at[0, "raw_contrast"], 0)
    table.at[0, "raw_contrast"] = raw
    table.at[0, Z] = raw / math.sqrt(table.at[0, "contrast_variance"])
    reject_scan("daughter", table)


def test_standardization_cannot_break_exact_panel_ties():
    tips = "ABCDEFGHIJKLMN"
    tree = "(A:0.5,B:0.5)"
    for a, b in zip(tips[2::2], tips[3::2], strict=True):
        tree = f"({tree}:1,({a}:0.5,{b}:0.5):1)"
    tree += ";"
    values = {s: 0.5 if s in "ACEGIKN" else -0.5 for s in tips}
    table = full_table(tree, values, species_tree=tree)
    data = pd.DataFrame(dict(leaf_name=list(tips), fg=[1, 0] * 7))
    options = dict(tree=Tree(tree), data=data, replicates=127)
    result = scan(table, null_model="pic-sign", **options)
    # At least six of seven unit PICs agree in 2 * (1 + 7) patterns.
    assert result.summary.p_global.item() == 16 / 128
    table.loc[table.raw_contrast == -1, Z] = -0.9999999999995
    with pytest.raises(ValueError, match=Z):
        scan(table, null_model="pic-sign", **options)
    assert clade(scan(table, **options), "M").score == -0.9999999999995


@pytest.mark.parametrize("sign", [1, -1])
def test_two_terminal_daughters(sign):
    # Adjacent doubles across a power of two use the smaller spacing.
    tip = math.nextafter(8, 0)
    table = full_table("(A1:0.5,B1:0.5);", dict(A1=sign * 8, B1=sign * tip))
    assert abs(table.ancestral_estimate.item()) == 8
    sign_scan(table)
    for raw in (1e-20, 1.5 * (8 - tip)):
        table[["raw_contrast", Z]] = sign * raw
        reject_scan("terminal", table)


@pytest.mark.parametrize("side,other", [("A", "B"), ("B", "A")])
def test_one_internal_daughter(side, other):
    def produce(x, tip):
        tree = f"(({side}1:1,{side}2:1):1,{other}:1);"
        return full_table(tree, {side + "1": x, side + "2": x, other: tip})

    # Inverting this genuine contrast rounds to infinity.
    sign_scan(produce(math.ldexp(3, 970), np.finfo(float).max))
    table = produce(1, 0)
    root = table.node_class == "root"
    assert table.loc[root, MEAN].item() == pytest.approx(0.4)
    sign_scan(table)
    # Reversal puts the parent below both daughters.
    table.loc[root, ["raw_contrast", Z]] *= -1
    reject_scan("ancestral", table)

    for x, raw, mean in [
        (1.5e308, -1e308, 1.6e308),
        (1.5e308, 1, 1.5e308),
        (1, math.nextafter(0.5, 0), 0.7),
    ]:
        table.loc[~root, MEAN] = x
        raw = raw if side == "A" else -raw
        table.loc[root, [MEAN, "raw_contrast", Z]] = [mean, raw, raw / math.sqrt(2.5)]
        reject_scan("terminal", table)


def test_mean_outside_daughters():
    table = full_table()
    table.loc[table.node_class == "root", MEAN] = 20
    reject_scan("ancestral", table)


def test_minimum_split_variance():
    u = math.ulp(0.0)
    table = full_table(f"(A1:{u},B1:{u});", dict(A1=1, B1=0))
    assert table.contrast_variance.item() == 2 * u
    sign_scan(table)
    bad = table.assign(contrast_variance=u, standardized_contrast=1 / math.sqrt(u))
    reject_scan("contrast_variance", bad)


def test_subnormal_shared_weight():
    t = 2.0**-512
    tree = f"((A1:{t},A2:{t}):{t / 2},B1:{2.0**563});"
    table = pd.concat(
        full_table(tree, dict(A1=0, A2=0, B1=b)).assign(trait=name)
        for name, b in [("y", 64), ("z", 67)]
    )
    roots = table[table.node_class == "root"]
    assert list(roots.ancestral_estimate / math.ulp(0.0)) == [32, 34]
    assert len(sign_scan(table, responses="y,z").summary) == 2


@pytest.mark.parametrize("variance,mean", [(0.1, 0.1), (3.2, 2.3), (3.2, -2.1)])
def test_both_parent_edge_bounds(variance, mean):
    table = full_table()
    root = table.node_class == "root"
    # Both edges inherit 2.5 * 0.6 * 0.4 before adding original lengths.
    table.loc[root, "contrast_variance"] = variance
    table.loc[root, MEAN] = mean
    table.loc[root, Z] = table.loc[root, "raw_contrast"] / math.sqrt(variance)
    reject_scan("variance", table)


def test_zero_pic_propagates_variance_bound():
    tree = f"({NESTED}:1,(C1:1,D1:1):1);"
    values = dict(A1=1, A2=1, A3=0, B1=0, B2=1, B3=1, C1=0.4, D1=0.4)
    table = full_table(tree, values)
    sign_scan(table)
    root = table.node_class == "root"
    assert table.loc[root, "raw_contrast"].item() == 0
    table.loc[root, "contrast_variance"] = 0.1
    reject_scan("variance", table)


@pytest.mark.parametrize("a4", [0, -1])
def test_deep_variance_rounding(a4):
    tree = "((A1:1,A2:1):0.5,A3:1)"
    values = dict(A1=1, A2=1, A3=-1, B1=1)
    for i in range(4, 28):
        tree = f"({tree}:1e-18,A{i}:540000000)"
        values[f"A{i}"] = a4 if i == 4 else 0
    table = full_table(f"({tree}:1e-18,B1:540000000);", values)
    assert sign_scan(table).summary.num_signs.item() == 27
    if a4:
        # A nonzero A4 constrains the weights all the way to the root.
        table.at[0, MEAN] -= 1e-14
        reject_scan("variance", table)


@pytest.mark.parametrize("reverse", [False, True])
def test_tiny_edge_variance_bound(reverse):
    values = dict(A1=1e20, A2=1e20, A3=1e20, B1=0, B2=1, B3=1)
    tree = "(((A1:1,A2:1):1,A3:1):1e20,(B1:1,(B2:1,B3:1):1):1e-20);"
    if reverse:
        swap = str.maketrans("AB", "BA")
        tree = tree.translate(swap)
        values = {k.translate(swap): v for k, v in values.items()}
    table = full_table(tree, values)
    sign_scan(table)
    # An edge of 0.5 - 0.4 falls below its inherited 0.6 even though
    # the opposite weight rounds to one.
    table.loc[table.node_class == "root", MEAN] = 0.5
    reject_scan("variance", table)


def test_shared_weights_and_equal_daughters():
    tree = "((A1:1,A2:1):1,B1:1);"
    table = full_table(tree, dict(A1=1, A2=1, B1=0), multiple=True)
    root = table.node_class == "root"
    sign_scan(table, responses="z,y")
    # Each mean is possible by itself, but implies different branch weights.
    table.loc[root & (table.trait == "z"), MEAN] = 1.5
    sign_scan(table, responses="z")
    reject_scan("ancestral", table, responses="y,z")
    equal = full_table(tree, dict(A1=1, A2=1, B1=1))
    equal.loc[equal.node_class == "root", MEAN] = 0
    reject_scan("ancestral", equal)


def test_disjoint_daughters_with_same_lca():
    tree = "(((A1:1,C1:1):1,(B1:1,D1:1):1):1,(A2:1,B2:1):1);"
    values = dict(A1=10, C1=4, B1=7, D1=0, A2=1, B2=-1)
    table = full_table(tree, values, source="species-overlap")
    event = table[table.descendant_taxa == "A1,B1,C1,D1"].iloc[0]
    assert event.event_type == "speciation" and event.eligible == "no"
    row = clade(sign_scan(table, "A"), "A")
    assert row.num_candidates == 1 and row.positive_score == 2 / math.sqrt(2)
    reject_scan("lca", table.assign(event_source="lca"))


@pytest.mark.parametrize("source", ["lca", "species-overlap"])
@pytest.mark.parametrize("event", ["transfer", "unresolved", "speciation"])
def test_mapped_duplication_cannot_be_relabelled(source, event):
    table = full_table(source=source)
    node = table.descendant_taxa == "A1,A2,A3"
    table.loc[node, "event_type"] = event
    if event == "unresolved":
        table.loc[node, "event_status"] = "unresolved"
    reject_scan(None, table)

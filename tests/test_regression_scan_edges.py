"""Boundary cases, null failures, reuse of draws and changes of units."""

from decimal import Decimal
from fractions import Fraction

import numpy as np
import pandas as pd
import pytest
from ete4 import Tree

from nwkit import regression_scan_model, regression_scan_null
from nwkit.conditional_binary import ConditionalBinaryNull
from nwkit.regression_scan import regress_scan
from nwkit.util import read_tree
from tests.test_regression_scan import MODES, NULLS, example, foreground_nodes


def scan(tree, data, **kwargs):
    options = dict(responses="y", foreground="fg", replicates=23, seed=901)
    return regress_scan(tree, data, **(options | kwargs))


@pytest.mark.parametrize(
    "newick",
    [
        "(((a:1,b:1):1,(c:1,d:1):1):1,(e:1,f:1):1);",
        "(a:1,(b:1,(c:1,(d:1,(e:1,f:1):1):1):1):1);",
    ],
)
def test_every_nonconstant_labeling_on_six_tips(newick):
    tree = Tree(newick)
    forest = regression_scan_model.ForegroundTree(tree)
    membership = forest.indicators()
    for pattern in range(1, 63):
        labels = np.array([(pattern >> j) & 1 for j in range(6)])
        selected = forest.maximal(labels[None, :])[0]
        expected = foreground_nodes(tree, forest.names, labels)
        assert set(expected) == {forest.nodes[i] for i in selected}
        np.testing.assert_array_equal(membership[:, selected].sum(axis=1), labels)


@pytest.mark.parametrize("mode", MODES)
def test_ctmc_sign_reversal_exchanges_components_and_leaves_global_p_unchanged(mode):
    tree, data = example()
    result = scan(
        tree, data.assign(neg=-data.y), responses="y,neg", mode=mode, replicates=179
    )
    first, second = np.split(result.clades.score.to_numpy(), 2)
    np.testing.assert_allclose(first, -second, atol=1e-13)
    for column in ("raw_p", "calibrated_p", "selected"):
        pos, neg, reversed_pos, reversed_neg = np.split(
            result.components[column].to_numpy(), 4
        )
        np.testing.assert_array_equal(pos, reversed_neg)
        np.testing.assert_array_equal(neg, reversed_pos)
    assert result.summary.p_global.nunique() == 1


@pytest.mark.parametrize("null", NULLS)
def test_minimum_of_five_recalibrates_only_the_restricted_search(null):
    tree, data = example()
    options = dict(
        foreground="stratum",
        responses="y,z",
        covariates="x",
        null_model=null,
        replicates=599,
        partial_conjunction=2,
    )
    all_sizes = scan(tree, data, **options, min_support=1)
    restricted = scan(tree, data, **options, min_support=5)
    assert restricted.components.k.tolist() == [5, 6] * 4
    common = all_sizes.components.query("k >= 5").reset_index(drop=True)
    for key in ("statistic", "raw_p"):
        np.testing.assert_array_equal(restricted.components[key], common[key])
    # Fewer competing components can only reduce each retained calibrated P.
    assert (restricted.components.calibrated_p <= common.calibrated_p).all()
    pd.testing.assert_frame_equal(
        all_sizes.summary.filter(regex="^pc_"),
        restricted.summary.filter(regex="^pc_"),
        check_exact=True,
    )


@pytest.mark.parametrize("null", NULLS)
@pytest.mark.parametrize("mode", MODES)
def test_tip_order_tree_units_nuisance_translation_and_response_units(null, mode):
    tree, data = example()
    original = data.copy()
    before = tree.write(parser=1, format_root_node=True)
    options = dict(
        responses="y,z", covariates="x", mode=mode, null_model=null, min_support=2
    )
    baseline = scan(tree, data, **options)
    pd.testing.assert_frame_equal(data, original)
    assert tree.write(parser=1, format_root_node=True) == before
    transformed = data.assign(
        y=(data.y + 5.1 * data.x - 2) * 1e-120,
        z=(data.z - 1.5 * data.x + 1) * 1e120,
        x=(data.x - 2) * 1e-90,
    ).iloc[::-1]
    for node in tree.traverse():
        if not node.is_root:
            node.dist *= 1e-8
        node.reverse_children()
    actual = scan(
        tree,
        transformed,
        **(options | {"responses": ["z", "y"], "support_sizes": [4, 3, 2]}),
    )
    for response, units in [("y", 1e-120), ("z", 1e120)]:
        expected = baseline.clades[baseline.clades.response == response]
        found = actual.clades[actual.clades.response == response]
        assert expected.branch_clade_id.tolist() == found.branch_clade_id.tolist()
        np.testing.assert_allclose(found.score, expected.score, rtol=1e-11)
        np.testing.assert_allclose(
            found.estimate / units, expected.estimate, rtol=1e-11
        )
        np.testing.assert_allclose(found.scale / units, expected.scale, rtol=1e-11)
        a = actual.summary.set_index("response").loc[response]
        b = baseline.summary.set_index("response").loc[response]
        assert a.support_sizes == "2,3,4"
        for key in (
            "p_global",
            "min_p",
            "p_bh",
            "p_by",
            "catalog_cutoff",
            "selected_directions",
        ):
            assert a[key] == b[key]
        for key in ("pooled_standard_error", "pooled_coefficient"):
            assert a[key] / units == pytest.approx(b[key], rel=1e-11)
        assert a.pooled_p_value == pytest.approx(b.pooled_p_value, rel=1e-11)
    pd.testing.assert_frame_equal(
        baseline.components.sort_values(["response", "k"], ignore_index=True),
        actual.components.sort_values(["response", "k"], ignore_index=True),
        check_exact=False,
        rtol=1e-11,
        atol=1e-12,
    )


def test_actual_opposing_signs_preserve_all_tied_ids_and_zero_components():
    names = list("abcdefghijklmnop")
    groups = [
        f"(({a}:1,{b}:1):1,({c}:1,{d}:1):1):1"
        for a, b, c, d in np.array(names).reshape(4, 4)
    ]
    tree = Tree(f"(({groups[0]},{groups[1]}):1,({groups[2]},{groups[3]}):1);")
    y = np.repeat([10, 0, 10, 0, -10, 0, -10, 0], 2) + np.tile([0.1, -0.1], 8)
    data = pd.DataFrame(dict(leaf_name=names, y=y, fg=[1, 1, 0, 0] * 4))
    options = dict(null_model="parametric-bootstrap", replicates=999, min_support=1)
    for sizes, expected in [("auto", 2), ("1", 1)]:
        result = scan(tree, data, support_sizes=sizes, **options)
        row = result.summary.iloc[0]
        assert row.catalog_reject and row.selected_k == expected
        assert row.selected_directions == "positive,negative"
        assert row.num_selected_clades == 4
        assert result.clades.boundary.all() and result.clades.selected.all()
        for direction, mask in [
            ("positive", result.clades.score > 0),
            ("negative", result.clades.score < 0),
        ]:
            assert row[f"selected_{direction}_ids"].split(",") == sorted(
                result.clades.loc[mask, "branch_clade_id"]
            )
        components = result.components
        assert (
            (components.loc[components.k > 2, ["raw_p", "calibrated_p"]] == 1)
            .all()
            .all()
        )
        np.testing.assert_array_equal(components.selected, components.k == expected)
    # Four strong coefficients split 2:2 support K=2 in each direction.
    # They cannot be pooled to infer three coefficients of a common sign.
    for k in (2, 3):
        row = scan(tree, data, partial_conjunction=k, **options).summary.iloc[0]
        assert row.pc_positive_lower_bound == row.pc_negative_lower_bound == 2
        assert row.pc_reject == (k == 2)
        if k == 3:
            assert row.pc_p_positive == row.pc_p_negative == row.pc_p == 1
        assert row.catalog_reject and row.selected_k == 2


def test_singleton_one_clade_and_coarse_grid_cannot_claim_support():
    tree, data = example()
    data["fg"] = (data.leaf_name == "c").astype(int)
    for mode in MODES:
        with pytest.raises(ValueError, match="min_support"):
            scan(tree, data, mode=mode)
        result = scan(
            tree, data, min_support=1, replicates=8, mode=mode, planned_responses=20
        )
        row = result.summary.iloc[0]
        assert row.num_clades == 1 and row.support_sizes == "1"
        assert row.p_resolution == 1 / 9
        assert row.p_global >= row.minimum_attainable_p >= row.p_resolution
        assert result.clades.descendant_taxa.tolist() == ["c"]
        assert row.catalog_cutoff == 0
        assert pd.isna(row.selected_k)
        assert row.selected_positive_ids == row.selected_negative_ids == ""
        assert not result.clades.selected.any()
        if mode == "clade-effect":
            assert row.pooled_statistic == pytest.approx(result.clades.score.iloc[0])


@pytest.mark.parametrize(
    "options, message",
    [
        (dict(responses=[]), "responses"),
        (dict(responses=None), "sequence"),
        (dict(responses="y,y"), "distinct"),
        (dict(responses="y,"), "non-empty"),
        (dict(responses="fg"), "distinct"),
        (dict(responses="leaf_name"), "distinct"),
        (dict(responses="absent"), "Missing required"),
        (dict(covariates="x,x"), "distinct"),
        (dict(covariates="x", strata="x"), "distinct"),
        (dict(strata="stratum", null_model="parametric-bootstrap"), "strata"),
        (dict(seed=-1), "seed"),
        (dict(seed=True), "seed"),
        (dict(replicates=0), "replicates"),
        (dict(replicates=1.5), "replicates"),
        (dict(replicates=10**9), "workspace"),
        (dict(replicates=10**9, null_model="parametric-bootstrap"), "workspace"),
        (dict(alpha=np.nan), "alpha"),
        (dict(alpha=1), "alpha"),
        (dict(adjustment="other"), "adjustment"),
        (dict(responses="y,z", planned_responses=1), "planned_responses"),
        (dict(planned_responses=2**53), "planned_responses"),
        (dict(planned_responses=10**500), "planned_responses"),
        (dict(planned_responses=True), "planned_responses"),
        (dict(planned_responses=1.5), "planned_responses"),
        (dict(partial_conjunction=1), "partial_conjunction"),
        (dict(partial_conjunction=5), "partial_conjunction"),
        (dict(partial_conjunction=2.0), "partial_conjunction"),
        (dict(partial_conjunction=True), "partial_conjunction"),
        (dict(partial_conjunction="2"), "partial_conjunction"),
        (dict(partial_conjunction=2, mode="branch-change"), "clade-effect"),
        (dict(partial_method="bonferroni"), "partial_conjunction"),
        (dict(partial_method="hybrid"), "partial_conjunction"),
        (dict(partial_conjunction=2, partial_method=""), "partial_method"),
        (dict(partial_conjunction=2, partial_method="other"), "partial_method"),
        (dict(evolution_model="lambda"), "brownian"),
        (dict(mode="pooled"), "mode"),
        (dict(null_model="shuffle"), "null_model"),
        (dict(min_support=0), "min_support"),
        (dict(min_support=5), "min_support"),
        (dict(support_sizes=[1]), "support size"),
        (dict(support_sizes="0,1"), "support size"),
        (dict(support_sizes="2,2"), "support size"),
        (dict(support_sizes="2,"), "support size"),
        (dict(support_sizes="2.5"), "support size"),
        (dict(support_sizes=2.5), "support size"),
        (dict(support_sizes=[5]), "support size"),
        (dict(support_sizes=[True]), "support size"),
        (dict(support_sizes=[1], min_support=2), "support size"),
        (dict(support_sizes=[]), "support size"),
    ],
)
def test_invalid_options(options, message):
    with pytest.raises(ValueError, match=message):
        scan(*example(), **options)


@pytest.mark.parametrize(
    "newick, message",
    [
        ("[&U]((a:1,b:1):1,c:1);", "rooted"),
        ("[&R](a:1,b:1,c:1);", "two root"),
        ("((a:1,b:1,c:1):1,d:1);", "bifurcating"),
        ("(((a:1):1,b:1):1,c:1);", "bifurcating"),
        ("((a:1,a:1):1,c:1);", "Duplicated"),
        ("((a:1,b:1):0,c:1);", "positive"),
        ("((a:1,b:-1):1,c:1);", "positive"),
        ("((a:1,b:1),c:1);", "numeric"),
    ],
)
def test_reject_invalid_tree(newick, message):
    tree = read_tree(newick, "auto", True, quiet=True)
    with pytest.raises(ValueError, match=message):
        scan(tree, example()[1])


@pytest.mark.parametrize(
    "column, value",
    [
        ("fg", 2),
        ("fg", 0.5),
        ("stratum", 3),
        ("y", np.nan),
        ("y", "NA"),
        ("x", np.inf),
        ("x", None),
    ],
)
def test_reject_invalid_observations(column, value):
    tree, data = example()
    data[column] = data[column].astype(object)
    data.at[0, column] = value
    with pytest.raises(ValueError, match=column):
        scan(tree, data, covariates="x", strata="stratum")


@pytest.mark.parametrize("column", ["fg", "stratum"])
@pytest.mark.parametrize(
    "value",
    [
        "1e-400",
        "-2e-400",
        "1.00000000000000000000000000001",
        "0.99999999999999999999999999999",
        "1e-999999999999999999999999999",
        Decimal("1e-500"),
        Decimal("1.0000000000000000000000000001"),
        Fraction(10**50 - 1, 10**50),
        b"1e-500",
        b"\xff",
        complex(1),
        pd.NA,
        "nonsense",
        "sNaN",
    ],
)
def test_binary_validation_precedes_conversion_to_double(column, value):
    tree, data = example()
    data[column] = data[column].astype(object)
    data.at[0, column] = value
    with pytest.raises(ValueError, match=column):
        scan(tree, data, strata="stratum")


def test_exact_binary_representations_and_large_planned_family():
    tree, data = example()
    opts = dict(strata="stratum", planned_responses=2**53 - 1, partial_conjunction=2)
    original = scan(tree, data, **opts)
    assert original.summary.planned_responses.item() == 2**53 - 1
    assert original.summary.p_bh.item() == original.summary.p_by.item() == 1
    row = original.summary.iloc[0]
    assert row.pc_bh == row.pc_by == 1 and not row.pc_reject
    assert row.pc_positive_lower_bound == row.pc_negative_lower_bound == 0
    strings = data.assign(
        fg=data.fg.map({0: " -0.000e-400 ", 1: " +1000e-3 "}),
        stratum=data.stratum.map({0: Decimal("0E-500"), 1: Decimal("1.00")}),
    )
    for converted in (strings, data.astype({"fg": bool, "stratum": "boolean"})):
        result = scan(tree, converted, **opts)
        pd.testing.assert_frame_equal(result.summary, original.summary)
        pd.testing.assert_frame_equal(result.components, original.components)
        pd.testing.assert_frame_equal(result.clades, original.clades)


def test_reject_incomplete_misaligned_or_duplicate_tips_and_degenerate_traits():
    tree, data = example()
    with pytest.raises(ValueError, match="DataFrame"):
        scan(tree, data.to_dict())
    with pytest.raises(ValueError, match="finite numeric"):
        scan(tree, data.assign(y=data.y + 1j))
    for bad in (
        data.iloc[:-1],
        data.assign(leaf_name="a"),
        data.rename(columns={"leaf_name": "tip"}),
        pd.concat([data, data.iloc[:1].assign(leaf_name="extra")]),
        data.replace({"leaf_name": {"a": "A"}}),
        pd.concat([data, data[["x"]]], axis=1),
    ):
        with pytest.raises(ValueError, match="leaf_name"):
            scan(tree, bad)
    for column in ("fg", "stratum"):
        with pytest.raises(ValueError, match="both 0 and 1"):
            scan(tree, data.assign(**{column: 1}), strata="stratum")


def test_resource_checks_precede_expensive_allocations(monkeypatch):
    with pytest.raises(ValueError, match="CTMC root table"):
        regression_scan_null.validate_workspace(9, 1, 1, 2000, True)
    regression_scan_null.validate_workspace(9, 1, 1, 2000, False)
    monkeypatch.setattr(regression_scan_model, "MAX_DENSE_GAUSSIAN_OBSERVATIONS", 10)
    with pytest.raises(ValueError, match="at most 10 tips"):
        scan(*example())


def test_unrepresentable_response_scale_cannot_be_reported_as_zero():
    tree, data = example()
    y = np.nextafter(0.0, 1.0) * (data.leaf_name == "l").to_numpy()
    with pytest.raises(ValueError, match="vanishing scale"):
        scan(tree, data.assign(y=y), null_model="parametric-bootstrap")


def test_nonfinite_covariance_cannot_enter_whitening(monkeypatch):
    def invalid(tree, names):
        c = np.eye(len(names))
        c[-1, -1] = np.inf
        return c

    monkeypatch.setattr(regression_scan_model, "build_phylogenetic_covariance", invalid)
    with pytest.raises(ValueError, match="finite positive Brownian tip variances"):
        scan(*example())


def test_failed_numerical_null_fit_cannot_enter_the_pool(monkeypatch):
    build = regression_scan_model.BrownianScan.design

    def invalid(self, mode, edges, context):
        design = build(self, mode, edges, context)
        if edges.ndim == 2:
            design.weights[0] = np.nan
        return design

    monkeypatch.setattr(regression_scan_model.BrownianScan, "design", invalid)
    with pytest.raises(ArithmeticError, match=r"Conditional draw \d+: non-finite"):
        scan(*example())


def test_insufficient_df_collinearity_and_perfect_fits_fail_closed():
    tree, data = example()
    with pytest.raises(ValueError, match="Rank-deficient"):
        scan(tree, data.assign(w=1 + 2 * data.x), covariates="x,w")
    with pytest.raises(ValueError, match="Pooled PGLS.*rank-deficient"):
        scan(tree, data.assign(w=data.fg), covariates="w")
    for mode in MODES:
        with pytest.raises(ValueError, match="Observed scan"):
            scan(
                tree,
                data.assign(w=(data.leaf_name == "c").astype(int)),
                covariates="w",
                mode=mode,
            )
    with pytest.raises(ValueError, match="'z'.*fully explained"):
        scan(tree, data.assign(z=1 + data.x), responses="y,z", covariates="x")
    with pytest.raises(ValueError, match="Pooled PGLS.*residual variance"):
        scan(tree, data.assign(y=data.fg))
    with pytest.raises(ValueError, match="Observed scan.*residual variance"):
        scan(tree, data.assign(y=(data.leaf_name == "c").astype(int)))
    small = Tree("((a:1,b:1):1,(c:1,d:1):1);")
    with pytest.raises(ValueError, match="degrees of freedom"):
        scan(small, data.iloc[:4].assign(fg=[1, 0, 1, 0]), covariates="x")
    with pytest.raises(ValueError, match="Pooled.*degrees of freedom"):
        scan(small, data.iloc[:4], covariates="x,z")


def test_failed_or_incomplete_draw_is_never_filtered(monkeypatch):
    tree, data = example()
    fg = data.fg.to_numpy()
    draws = np.stack([fg, 1 - fg])

    def blocks(*args):
        yield draws

    monkeypatch.setattr(ConditionalBinaryNull, "_blocks", blocks)
    singleton = (data.leaf_name == "d").astype(int)
    with pytest.raises(ValueError, match="Conditional draw 2.*rank-deficient"):
        scan(tree, data.assign(w=singleton), covariates="w", replicates=2)
    with pytest.raises(ValueError, match="Conditional draw 2.*residual variance"):
        scan(tree, data.assign(y=singleton), replicates=2)
    # Reusing the same design must still check the variance of a later batch.
    monkeypatch.setattr(regression_scan_null, "_BATCH_ELEMENTS", 1)
    with pytest.raises(ValueError, match="Conditional draw 2, response 'y'.*variance"):
        scan(tree, data.assign(y=singleton), responses="z,y", replicates=2)
    # Retain only the thin SVD factors of both designs. The expanded fit
    # must still name the original draw and the failing later response.
    monkeypatch.setattr(
        regression_scan_null, "_DESIGN_CACHE_ELEMENTS", 2 * (11 + 4 + 1) * 4
    )
    with pytest.raises(ValueError, match="Conditional draw 2, response 'y'.*variance"):
        scan(tree, data.assign(y=singleton), responses="z,y", replicates=2)
    with pytest.raises(ArithmeticError, match="received 2"):
        scan(tree, data, replicates=3)
    draws[1] = [1] * 6 + [0] * 6
    with pytest.raises(ArithmeticError, match="clade count"):
        scan(tree, data, replicates=2)
    draws[1, 0] = 0
    with pytest.raises(ArithmeticError, match="tip count"):
        scan(tree, data, replicates=2)
    draws[1] = fg
    repeated = scan(tree, data, replicates=2)
    assert repeated.summary.minimum_attainable_p.item() == 1
    assert (repeated.components.raw_p == 1).all()
    assert (repeated.components.calibrated_p == 1).all()


@pytest.mark.parametrize("null", NULLS)
def test_batch_boundaries_preserve_every_rank_and_id(monkeypatch, null):
    tree, data = example()
    options = dict(responses="y,z,x", null_model=null, replicates=69)
    full = scan(tree, data, **options)
    monkeypatch.setattr(regression_scan_null, "_BATCH_ELEMENTS", 40)
    batched = scan(tree, data, **options)
    for field in ("summary", "components", "clades"):
        pd.testing.assert_frame_equal(getattr(full, field), getattr(batched, field))


@pytest.mark.slow
def test_one_conditional_stream_for_multiple_response_batches(monkeypatch):
    tree, data = example()
    original = ConditionalBinaryNull._blocks
    sizes = []

    def track(*args):
        for block in original(*args):
            sizes.append(len(block))
            yield block

    monkeypatch.setattr(ConditionalBinaryNull, "_blocks", track)
    monkeypatch.setattr(regression_scan_null, "_BATCH_ELEMENTS", 2048)
    result = scan(
        tree,
        data.assign(duplicate=2 * data.y),
        responses="y,z,duplicate",
        replicates=4113,
    )
    assert sizes == [4096, 17]
    assert (result.summary.pool_size == 4114).all()
    for key in ("raw_p", "calibrated_p"):
        components = result.components
        np.testing.assert_array_equal(
            components[components.response == "y"][key],
            components[components.response == "duplicate"][key],
        )


@pytest.mark.parametrize("budget,responses", [(24, "y,z"), (36, "x,u,v,y,z")])
def test_compact_batch_preserves_first_failing_response(monkeypatch, budget, responses):
    tree, data = example()
    # The first draw fits z exactly, the second fits y exactly. The two
    # failures share a wider batch but belonged to separate batches of
    # one or two responses. The second case crosses a cached batch boundary.
    draws = np.array(
        [
            [name in fg for name in data.leaf_name]
            for fg in ("acdfgh", "dghjkl", "abcegh", "dghjkl")
        ],
        dtype=int,
    )
    data = data.assign(
        u=data.y,
        v=data.z,
        y=(data.leaf_name == "d").astype(int),
        z=(data.leaf_name == "f").astype(int),
    )
    stream = iter([draws])
    monkeypatch.setattr(ConditionalBinaryNull, "_blocks", lambda *args: stream)
    monkeypatch.setattr(regression_scan_null, "_BATCH_ELEMENTS", budget)
    with pytest.raises(ValueError, match="Conditional draw 2, response 'y'.*variance"):
        scan(tree, data, responses=responses, replicates=len(draws))


@pytest.fixture
def paired_draws(monkeypatch):
    # All 256 patterns choose one tip from each sister pair.
    names = list("abcdefghijklmnop")
    nodes = names
    while len(nodes) > 1:
        nodes = [f"({a}:1,{b}:1)" for a, b in zip(nodes[::2], nodes[1::2], strict=True)]
    tree = Tree(nodes[0] + ";")
    bits = np.unpackbits(np.arange(256, dtype=np.uint8)[:, None], axis=1)
    labels = np.stack((bits, 1 - bits), axis=-1).reshape(256, 16)
    responses = list("uvwxy")
    data = pd.DataFrame(
        np.random.default_rng(7).normal(size=(16, 5)), columns=responses
    ).assign(leaf_name=names, fg=labels[0])
    monkeypatch.setattr(ConditionalBinaryNull, "_blocks", lambda *args: [labels])
    monkeypatch.setattr(regression_scan_null, "_BATCH_ELEMENTS", 2 * len(labels) * 8)
    return tree, data, labels, responses


def test_compact_batch_preserves_design_error_before_fit_error(paired_draws):
    tree, data, labels, _ = paired_draws
    # Sorted patterns run from draw 256 to 1. The first pattern fits y
    # exactly. The design at index 215 is singular and was checked first
    # in a block of 227 designs. A wider response batch fits only 204.
    data["y"] = labels[255] * np.arange(1, 17)
    data["proxy"] = labels[40] * np.arange(1, 17)
    with pytest.raises(ValueError, match="Conditional draw 41: rank-deficient"):
        scan(tree, data, responses="y,u", covariates="proxy", replicates=len(labels))


@pytest.mark.parametrize("near_collinear", [False, True])
def test_bounded_design_cache_reuses_only_fitting_blocks(
    monkeypatch, near_collinear, paired_draws
):
    # Eight sorted scores suffice for fourteen directional components.
    # Force three batches, with the final one shorter than the first two.
    tree, data, labels, responses = paired_draws
    calls = []
    expansions = []
    design = regression_scan_model.BrownianScan.design
    expand = regression_scan_model.JointFactors.expand

    def counted(self, mode, edges, context):
        if edges.ndim == 2:
            calls.append(len(edges))
        return design(self, mode, edges, context)

    def count_weights(self, **kwargs):
        if self.basis.ndim == 3:
            expansions.append(len(self.basis))
        return expand(self, **kwargs)

    monkeypatch.setattr(regression_scan_model.BrownianScan, "design", counted)
    monkeypatch.setattr(regression_scan_model.JointFactors, "expand", count_weights)
    options = dict(responses=responses, replicates=len(labels), partial_conjunction=3)
    if near_collinear:
        # A nuisance column almost reproduces a singleton indicator for half
        # the designs. Keep enough independent variation to remain estimable.
        data["proxy"] = (data.leaf_name == "a").astype(float) + 1e-7 * np.arange(16)
        options["covariates"] = "proxy"
    full = scan(tree, data, **options)
    blocks = calls.copy()
    assert len(blocks) > 1 and sum(blocks) == len(labels)
    assert expansions == blocks
    # Replacing the expanded weights with an 8 x 8 factor makes room for
    # all the designs even just below the old full-cache requirement.
    residual_dim = 16 - 1 - int(near_collinear)
    expanded = (2 * residual_dim + 1) * 8
    compact = (residual_dim + 8 + 1) * 8
    for cap, refit in [
        ((len(labels) - 1) * expanded, []),
        (len(labels) * compact, []),
        (len(labels) * compact - 1, blocks[-1:]),
        (0, blocks),
    ]:
        calls.clear()
        expansions.clear()
        monkeypatch.setattr(regression_scan_null, "_DESIGN_CACHE_ELEMENTS", cap)
        other = scan(tree, data, **options)
        assert calls == blocks + refit * 2
        assert expansions == blocks * 3
        for field in ("summary", "components", "clades"):
            pd.testing.assert_frame_equal(
                getattr(full, field), getattr(other, field), check_exact=True
            )


@pytest.mark.parametrize("sizes", [[1, 3, 4], [3]])
def test_joint_batches_restore_duplicate_draws_and_ordered_tails(monkeypatch, sizes):
    tree, data = example()
    responses = ["x", "y", "z", "neg", "copy"]
    data = data.assign(neg=-data.y, copy=data.z)
    options = dict(
        responses=responses, min_support=1, support_sizes=sizes, replicates=1299
    )
    reference = scan(tree, data, **options)
    # Force separate responses, no design cache and direct shared ranks.
    monkeypatch.setattr(regression_scan_null, "_BATCH_ELEMENTS", 1)
    monkeypatch.setattr(regression_scan_null, "_DESIGN_CACHE_ELEMENTS", 0)
    individual = scan(tree, data, **options)
    for field in ("summary", "components", "clades"):
        pd.testing.assert_frame_equal(
            getattr(reference, field), getattr(individual, field), check_exact=True
        )


@pytest.mark.parametrize("relative", [False, True])
def test_minimum_rank_cdf_matches_inclusive_counts_with_tied_extremes(relative):
    rng = np.random.default_rng(13)
    n = 531
    tolerance = 64 * 101 * np.finfo(float).eps
    pool = rng.integers(0, 10, size=(n, 7)).astype(float)
    pool[:, 0] = 0
    pool[:, 1] *= 1e-150
    pool[:, 2] += tolerance * rng.choice([0, 0.75, 1.5], size=n)
    pool[0] = 0
    pool[-11:] = pool[1]
    for sample in (pool, pool[:, :1], pool[:, 1:2]):
        scale = sample if relative else np.maximum(1.0, sample)
        bounds = sample - tolerance * scale
        ranks = np.column_stack(
            [
                (column[:, None] >= thresholds).sum(axis=0)
                for column, thresholds in zip(sample.T, bounds.T, strict=True)
            ]
        )
        minimum = ranks.min(axis=1)
        for i in (0, 1, 77):
            (result,) = regression_scan_null.calibrate(
                sample[[i]], np.delete(sample, i, axis=0), tolerance, relative=relative
            )
            assert result.pool_size == n
            np.testing.assert_array_equal(result.raw, ranks[i] / n)
            np.testing.assert_array_equal(
                result.calibrated, (minimum[:, None] <= ranks[i]).mean(axis=0)
            )
            assert result.minimum_attainable == (minimum == minimum.min()).mean()

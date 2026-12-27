import pandas as pd
import pytest

from nwkit.cladefreq import _mask_to_leaf_set, cladefreq_main
from tests.helpers import make_args
from tests.helpers import write_tree_collection as _write_tree_collection


@pytest.mark.parametrize("selected", [[], [0, 31, 127, 511], list(range(512))])
def test_mask_taxa_preserve_index_order_for_sparse_and_dense_clades(selected):
    names = ["T{}".format(index) for index in range(512)]
    mask = sum(1 << index for index in selected)
    assert _mask_to_leaf_set(mask, names) == [names[index] for index in selected]


class TestCladefreqMain:
    @pytest.mark.parametrize("threads", [1, 2])
    def test_rejects_unrooted_input_in_every_execution_mode(self, tmp_path, threads):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,D:1):1);",
                "(A:1,B:1,(C:1,D:1):1);",
            ],
            name="contains-unrooted.nwk",
        )

        with pytest.raises(ValueError, match=r"Input tree 2 is not rooted"):
            cladefreq_main(
                make_args(
                    infile=infile,
                    outfile=str(tmp_path / "cladefreq.tsv"),
                    reference=None,
                    reference_format="auto",
                    weight_tsv=None,
                    support_scale="percent",
                    threads=threads,
                )
            )

    def test_threaded_cladefreq_matches_single_thread(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,C:1):1,(B:1,D:1):1);",
                "((A:1,D:1):1,(B:1,C:1):1);",
            ],
            name="threaded.nwk",
        )
        single_out = tmp_path / "single.tsv"
        threaded_out = tmp_path / "threaded.tsv"
        common = dict(
            infile=infile,
            reference=None,
            reference_format="auto",
            weight_tsv=None,
            support_scale="percent",
        )

        cladefreq_main(make_args(outfile=str(single_out), threads=1, **common))
        cladefreq_main(make_args(outfile=str(threaded_out), threads=2, **common))

        pd.testing.assert_frame_equal(
            pd.read_csv(single_out, sep="\t"),
            pd.read_csv(threaded_out, sep="\t"),
        )

    def test_reference_tree_flags_present_clades(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,C:1):1,(B:1,D:1):1);",
            ],
            name="with_reference.nwk",
        )
        reference = tmp_path / "reference.nwk"
        reference.write_text("((A:1,C:1)42:1,(B:1,D:1)84:1);")
        outfile = tmp_path / "cladefreq.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            reference=str(reference),
            reference_format="auto",
            weight_tsv=None,
            support_scale="percent",
        )
        cladefreq_main(args)
        table = pd.read_csv(outfile, sep="\t")
        ac_row = table.loc[table["descendant_taxa"] == "A,C"].iloc[0]
        ab_row = table.loc[table["descendant_taxa"] == "A,B"].iloc[0]
        assert bool(ac_row["in_reference"]) is True
        assert abs(ac_row["reference_support"] - 42.0) < 1e-6
        assert bool(ab_row["in_reference"]) is False
        assert ac_row["frequency"] == pytest.approx(100.0 / 3.0, abs=1e-4)
        assert ab_row["frequency"] == pytest.approx(200.0 / 3.0, abs=1e-4)

    def test_reference_tree_rejects_duplicate_leaf_labels(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            ["((A:1,B:1):1,(C:1,D:1):1);"],
        )
        reference = tmp_path / "duplicate-reference.nwk"
        reference.write_text("(((A:1,A:1):1,B:1):1,(C:1,D:1):1);")

        with pytest.raises(ValueError, match="Duplicated leaf labels"):
            cladefreq_main(
                make_args(
                    infile=infile,
                    outfile=str(tmp_path / "cladefreq.tsv"),
                    reference=str(reference),
                    reference_format="auto",
                    weight_tsv=None,
                    support_scale="percent",
                )
            )

    def test_reference_tree_rejects_unrooted_representation(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            ["((A:1,B:1):1,(C:1,D:1):1);"],
        )
        reference = tmp_path / "unrooted-reference.nwk"
        reference.write_text("(A:1,B:1,(C:1,D:1):1);")

        with pytest.raises(ValueError, match="reference.*must be rooted"):
            cladefreq_main(
                make_args(
                    infile=infile,
                    outfile=str(tmp_path / "cladefreq.tsv"),
                    reference=str(reference),
                    reference_format="auto",
                    weight_tsv=None,
                    support_scale="percent",
                )
            )

    @pytest.mark.parametrize(
        "indexed, lookalikes", [(False, False), (True, False), (True, True)]
    )
    def test_weighted_frequencies_use_tree_weights(self, tmp_path, indexed, lookalikes):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,C:1):1,(B:1,D:1):1);",
            ],
            name="weighted.nwk",
        )
        weight_tsv = tmp_path / ("weights.tsv.gz" if indexed else "weights.tsv")
        weights = pd.DataFrame({"weight": [3.0, 1.0]})
        if indexed:
            weights["tree_id"] = ["01.0", "20e-1"]
            weights["note"] = ["", "quoted\tfield"]
            weights = weights.iloc[::-1]
        if lookalikes:
            weights.insert(0, "weight\x00old", [8, 9])
            weights.insert(1, "tree_id\x00old", [1, 2])
        # Python 3.10's CSV writer treats NUL as the unset escape character.
        weights.to_csv(
            weight_tsv, sep="\t", index=False, encoding="utf-8-sig", escapechar="\\"
        )
        outfile = tmp_path / "cladefreq.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            reference=None,
            reference_format="auto",
            weight_tsv=str(weight_tsv),
            support_scale="proportion",
        )
        cladefreq_main(args)
        table = pd.read_csv(outfile, sep="\t")
        ab_row = table.loc[table["descendant_taxa"] == "A,B"].iloc[0]
        assert abs(ab_row["frequency"] - 0.75) < 1e-6
        assert abs(ab_row["weight_sum"] - 3.0) < 1e-6

    def test_unanimous_fractional_weights(self, tmp_path):
        weights = tmp_path / "weights.tsv"
        weights.write_text("weight\n" + "0.1\n" * 21)
        outfile = tmp_path / "cladefreq.tsv"
        cladefreq_main(
            make_args(
                infile=_write_tree_collection(tmp_path, ["((A,B),C);"] * 21),
                outfile=str(outfile),
                reference=None,
                weight_tsv=str(weights),
                support_scale="proportion",
            )
        )

        table = pd.read_csv(outfile, sep="\t", dtype=str)
        assert table["descendant_taxa"].tolist() == ["A,B"]
        assert float(table.at[0, "weight_sum"]) == 2.1
        assert float(table.at[0, "frequency"]) == 1.0

    @pytest.mark.parametrize("threads", [1, 2])
    def test_fractional_weights_across_chunks_with_reference(self, tmp_path, threads):
        # 0.2 is exactly twice 0.1. Dividing rounded weight sums would give
        # different frequencies for both clades.
        infile = _write_tree_collection(
            tmp_path, ["((A,B),C);"] * 21 + ["((A,C),B);"] * 45
        )
        weights = tmp_path / "weights.tsv"
        weights.write_text("weight\n" + "0.1\n" * 21 + "0.2\n" * 45)
        outfile = tmp_path / "cladefreq.tsv"
        cladefreq_main(
            make_args(
                infile=infile,
                outfile=str(outfile),
                reference="((A,B),C);",
                reference_format="auto",
                weight_tsv=str(weights),
                support_scale="proportion",
                threads=threads,
            )
        )

        table = pd.read_csv(outfile, sep="\t", dtype=str)
        assert table["descendant_taxa"].tolist() == ["A,C", "A,B"]
        assert table["weight_sum"].map(float).tolist() == [9.0, 2.1]
        assert table["frequency"].map(float).tolist() == [90 / 111, 21 / 111]
        assert table["in_reference"].tolist() == ["False", "True"]

    @pytest.mark.parametrize(
        "table, message",
        [
            ("", "empty"),
            ("weight\n", "empty"),
            ("tree_id\tweight\n", "empty"),
            ('weight\t"weight"\n1\t2\n', "duplicate.*weight"),
            ("tree_id\tweight\ttree_id\n1\t2\t3\n", "duplicate.*tree_id"),
            ("weight\n1\t2\n", "fields"),
            ("tree_id\tweight\tnote\n1\t2\n", "fields"),
            ('weight\tnote\n1\t"unfinished\n', "malformed"),
            ("tree_id\tweight\n1.00000000000000000001\t2\n", "tree_id"),
            ("weight\n2\x00bad\n", "'weight'"),
            ('tree_id\tweight\n"1\x00bad"\t2\n', "'tree_id'"),
            ("weight\x00old\n2\n", "'weight'"),
            ("weight\tnote\n\tleft\x00right\n", "missing.*'weight'"),
            (
                "tree_id\x00old\ttree_id\tweight\n1\t1.00000000000000000001\t2\n",
                "'tree_id'",
            ),
        ],
    )
    def test_invalid_weight_table_preserves_output(self, tmp_path, table, message):
        weight_tsv = tmp_path / "weights.tsv"
        weight_tsv.write_text(table)
        outfile = tmp_path / "cladefreq.tsv"
        outfile.write_text("original table\n")
        args = make_args(
            infile=_write_tree_collection(tmp_path, ["((A:1,B:1):1,C:1);"]),
            outfile=str(outfile),
            reference=None,
            weight_tsv=str(weight_tsv),
            support_scale="proportion",
        )
        with pytest.raises(ValueError, match=f"--weight-tsv.*{message}"):
            cladefreq_main(args)
        assert outfile.read_text() == "original table\n"

    def test_rejects_an_unrepresentable_total_weight(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,B:1):1,(C:1,D:1):1);",
            ],
            name="overflowing-weights.nwk",
        )
        weight_tsv = tmp_path / "weights.tsv"
        pd.DataFrame({"weight": [1e308, 1e308]}).to_csv(
            weight_tsv,
            sep="\t",
            index=False,
        )

        with pytest.raises(ValueError, match="sum of tree weights is too large"):
            cladefreq_main(
                make_args(
                    infile=infile,
                    outfile=str(tmp_path / "cladefreq.tsv"),
                    reference=None,
                    reference_format="auto",
                    weight_tsv=str(weight_tsv),
                    support_scale="proportion",
                )
            )

    def test_rejects_nan_weights(self, tmp_path):
        infile = _write_tree_collection(
            tmp_path,
            [
                "((A:1,B:1):1,(C:1,D:1):1);",
                "((A:1,C:1):1,(B:1,D:1):1);",
            ],
            name="weighted_nan.nwk",
        )
        weight_tsv = tmp_path / "weights.tsv"
        pd.DataFrame({"weight": [float("nan"), 1.0]}).to_csv(
            weight_tsv, sep="\t", index=False
        )
        outfile = tmp_path / "cladefreq.tsv"
        args = make_args(
            infile=infile,
            outfile=str(outfile),
            reference=None,
            reference_format="auto",
            weight_tsv=str(weight_tsv),
            support_scale="percent",
        )
        with pytest.raises(ValueError, match="weight"):
            cladefreq_main(args)

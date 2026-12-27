import io
import os
import tarfile
import zipfile

import pandas as pd
import pytest

from nwkit.nwk2table import nwk2table_main
from nwkit.table2nwk import table2nwk_main
from nwkit.util import read_tree
from tests.helpers import make_args


class TestNwk2TableMain:
    @pytest.mark.parametrize("existing", [True, False])
    @pytest.mark.parametrize("suffix", [".tsv", ".tsv.gz"])
    def test_partial_write_does_not_publish_output(
        self, tmp_path, monkeypatch, existing, suffix
    ):
        outfile = tmp_path / ("nodes" + suffix)
        if existing:
            outfile.write_bytes(b"previous output\n")
        to_csv = pd.DataFrame.to_csv

        def fail_after_first_row(frame, *args, **kwargs):
            to_csv(frame.iloc[:1], *args, **kwargs)
            raise OSError("injected partial write")

        monkeypatch.setattr(pd.DataFrame, "to_csv", fail_after_first_row)
        args = make_args(infile="(A:1,B:2);", outfile=outfile, age=False, sister=True)
        with pytest.raises(OSError, match="injected partial write"):
            nwk2table_main(args)
        if existing:
            assert outfile.read_bytes() == b"previous output\n"
        assert list(tmp_path.iterdir()) == ([outfile] if existing else [])

    @pytest.mark.parametrize(
        "suffix", ["", ".gz", ".bz2", ".xz", ".zip", ".tar", ".tar.gz"]
    )
    def test_pathlike_round_trip(self, tmp_path, suffix):
        table = tmp_path / ("nodes.tsv" + suffix)
        output = tmp_path / "roundtrip.nwk"
        nwk2table_main(
            make_args(
                infile="[&R](É:1,NA:1,001:1);", outfile=table, age=True, sister=True
            )
        )
        table2nwk_main(make_args(infile=table, outfile=output))
        tree = read_tree(str(output), "auto", True, quiet=True)
        assert list(tree.leaf_names()) == ["É", "NA", "001"]
        assert tree.props["nwkit_rooted"] == "yes"
        assert [leaf.dist for leaf in tree.leaves()] == [1.0, 1.0, 1.0]

    @pytest.mark.parametrize(
        "suffix", [".zip", ".ZIP", ".tar", ".tar.gz", ".tar.bz2", ".tar.xz"]
    )
    def test_archive_member_matches_pandas(self, tmp_path, suffix):
        outfile = tmp_path / ("nodes.tsv" + suffix)
        reference = tmp_path / "reference" / outfile.name
        reference.parent.mkdir()
        pd.DataFrame({"name": ["A"]}).to_csv(reference, sep="\t", index=False)
        nwk2table_main(
            make_args(infile="(A:1,B:2);", outfile=outfile, age=False, sister=False)
        )

        def members(path):
            if suffix.lower() == ".zip":
                with zipfile.ZipFile(path) as archive:
                    return archive.namelist()
            with tarfile.open(
                path, "r:" + suffix.removeprefix(".tar").lstrip(".")
            ) as archive:
                return archive.getnames()

        assert members(outfile) == members(reference)

    @pytest.mark.parametrize("linesep", ["\n", "\r\n"], ids=["LF", "CRLF"])
    def test_stdin_to_stdout(self, monkeypatch, capsys, linesep):
        monkeypatch.setattr(os, "linesep", linesep)
        monkeypatch.setattr("sys.stdin", io.StringIO("(É:1,NA:2);\n"))
        nwk2table_main(make_args(age=False, sister=False))
        assert capsys.readouterr().out == (
            f"branch_id\tparent\tname\tdist\tsupport{linesep}"
            f"0\t-1\t\t\t{linesep}"
            f"1\t0\tÉ\t1.0\t{linesep}"
            f"2\t0\tNA\t2.0\t{linesep}"
        )

    def test_writes_parent_child_table(self, tmp_nwk, tmp_path):
        path = tmp_nwk("((A:1,B:2)80:3,C:4);", "tree.nwk")
        outfile = tmp_path / "tree.tsv"
        args = make_args(
            infile=path,
            outfile=str(outfile),
            age=False,
            sister=True,
        )
        nwk2table_main(args)
        table = pd.read_csv(outfile, sep="\t")
        assert {"branch_id", "parent", "name", "dist", "support", "sister"}.issubset(
            table.columns
        )
        assert len(table.index) == 5
        assert len(table.loc[table["parent"] == -1].index) == 1
        a_row = table.loc[table["name"] == "A"].iloc[0]
        assert abs(a_row["dist"] - 1.0) < 1e-6
        support_values = table["support"].dropna().tolist()
        assert any(abs(value - 80.0) < 1e-6 for value in support_values)

    def test_adds_ages_for_ultrametric_tree(self, tmp_nwk, tmp_path):
        path = tmp_nwk("((A:1,B:1):1,(C:1,D:1):1);", "tree.nwk")
        outfile = tmp_path / "tree.tsv"
        args = make_args(
            infile=path,
            outfile=str(outfile),
            age=True,
            sister=False,
        )
        nwk2table_main(args)
        table = pd.read_csv(outfile, sep="\t")
        assert "age" in table.columns
        root_age = table.loc[table["parent"] == -1, "age"].iloc[0]
        assert abs(root_age - 2.0) < 1e-6

    def test_age_requires_ultrametric_tree(self, tmp_nwk, tmp_path):
        path = tmp_nwk("((A:1,B:1):1,C:1);", "tree.nwk")
        outfile = tmp_path / "tree.tsv"
        args = make_args(
            infile=path,
            outfile=str(outfile),
            age=True,
            sister=False,
        )
        with pytest.raises(ValueError, match="ultrametric"):
            nwk2table_main(args)

import io
import json
from argparse import Namespace
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from ete4 import Tree

from nwkit.constrain import (
    _read_apg_backbone,
    check_input_file,
    collapse_genes,
    constrain_main,
    get_lineages,
    get_lineages_from_taxid,
    get_max_ancestor_overlap_node,
    get_mrca_taxid,
    get_taxid_counts,
    initialize_tree,
    match_taxa,
    read_taxid_tsv,
    taxid2tree,
)
from tests.helpers import make_args


@pytest.fixture
def apgv_figure_clades():
    """Rooted clades from an independent transcription of APG V Figure 1."""
    reference = json.loads(
        (Path(__file__).parent / "data" / "apgv_figure1.json").read_text()
    )
    clades = Counter()

    def visit(name):
        children = reference["children"].get(name)
        leaves = (
            frozenset().union(*(visit(child) for child in children))
            if children is not None
            else frozenset([name])
        )
        clades[leaves] += 1
        return leaves

    leaves = visit(reference["root"])
    assert len(leaves) == 68
    assert len(reference["children"]) == 55
    assert sum(clades.values()) == 123
    return clades


class TestGetMaxAncestorOverlapNode:
    def test_returns_none_when_no_overlap(self):
        tree = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=1)
        for node in tree.traverse():
            node.add_props(ancestors=[1, 2])
        assert get_max_ancestor_overlap_node(tree, [9, 10]) is None

    def test_uses_node_level_ancestors_for_max_overlap(self):
        tree = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=1)
        for node in tree.traverse():
            node.add_props(ancestors=[])
        left = tree.common_ancestor(["A", "B"])
        right = tree.common_ancestor(["C", "D"])
        left.add_props(ancestors=[10, 11])
        right.add_props(ancestors=[10, 11, 12])
        result = get_max_ancestor_overlap_node(tree, [10, 12])
        assert result is right


class TestTaxid2Tree:
    def test_single_species_returns_single_leaf_tree(self):
        lineages = {"Homo_sapiens_gene1": [1, 2759, 7711]}
        taxid_counts = get_taxid_counts(lineages)
        tree = taxid2tree(lineages, taxid_counts)
        assert set(tree.leaf_names()) == {"Homo_sapiens_gene1"}

    def test_empty_lineages_raise(self):
        with pytest.raises(ValueError, match="No valid taxa"):
            taxid2tree({}, get_taxid_counts({}))


class TestCheckInputFile:
    def test_empty_species_list_raises(self, tmp_path):
        species_path = tmp_path / "species.txt"
        species_path.write_text("\n")
        args = Namespace(
            species_list=str(species_path), taxid_tsv=None, backbone="ncbi"
        )
        with pytest.raises(ValueError, match="species-list is empty"):
            check_input_file(args)

    def test_duplicate_species_list_entries_raise(self, tmp_path):
        species_path = tmp_path / "species.txt"
        species_path.write_text("A\nA\n")
        args = Namespace(
            species_list=str(species_path), taxid_tsv=None, backbone="ncbi"
        )
        with pytest.raises(ValueError, match="Duplicate entries"):
            check_input_file(args)

    def test_taxid_tsv_duplicate_leaf_name_raises(self, tmp_path):
        tsv_path = tmp_path / "taxid.tsv"
        pd.DataFrame({"leaf_name": ["A", "A"], "taxid": [9606, 9606]}).to_csv(
            tsv_path, sep="\t", index=False
        )
        args = Namespace(species_list=None, taxid_tsv=str(tsv_path), backbone="ncbi")
        with pytest.raises(ValueError, match="Duplicated 'leaf_name'"):
            check_input_file(args)

    def test_taxid_tsv_missing_taxid_raises(self, tmp_path):
        tsv_path = tmp_path / "taxid.tsv"
        pd.DataFrame({"leaf_name": ["A", "B"], "taxid": [9606, None]}).to_csv(
            tsv_path, sep="\t", index=False
        )
        args = Namespace(species_list=None, taxid_tsv=str(tsv_path), backbone="ncbi")
        with pytest.raises(ValueError, match="missing values"):
            check_input_file(args)

    def test_taxid_tsv_non_numeric_taxid_raises(self, tmp_path):
        tsv_path = tmp_path / "taxid.tsv"
        pd.DataFrame({"leaf_name": ["A", "B"], "taxid": ["9606", "abc"]}).to_csv(
            tsv_path, sep="\t", index=False
        )
        args = Namespace(species_list=None, taxid_tsv=str(tsv_path), backbone="ncbi")
        with pytest.raises(ValueError, match="non-numeric"):
            check_input_file(args)

    def test_taxid_tsv_non_integer_taxid_raises(self, tmp_path):
        tsv_path = tmp_path / "taxid.tsv"
        pd.DataFrame({"leaf_name": ["A", "B"], "taxid": [9606, 123.5]}).to_csv(
            tsv_path, sep="\t", index=False
        )
        args = Namespace(species_list=None, taxid_tsv=str(tsv_path), backbone="ncbi")
        with pytest.raises(ValueError, match="non-integer"):
            check_input_file(args)

    def test_read_taxid_tsv_mixed_notation_is_exact(self, monkeypatch):
        limits = np.iinfo(int)
        text = (
            "note\ttaxid\tleaf_name\n"
            f"plain\t{limits.max - 2}\t001\n"
            f"decimal\t{limits.max}.0\t002\n"
            f"exponent\t{limits.min}0e-1\t003\n"
            "padded\t +001.2E+1 \t004\n"
            "zero\t0\t005\n"
        )
        monkeypatch.setattr("sys.stdin", io.StringIO(text))
        table = read_taxid_tsv("-")
        assert table.columns.tolist() == ["note", "taxid", "leaf_name"]
        assert table["leaf_name"].tolist() == ["001", "002", "003", "004", "005"]
        assert table["taxid"].dtype == np.dtype(int)
        assert table["taxid"].tolist() == [
            limits.max - 2,
            limits.max,
            limits.min,
            12,
            0,
        ]

    @pytest.mark.parametrize(
        ("text", "reason"),
        [
            ("9605.9999999999999999", "non-integer"),
            ("9606.0000000000000001", "non-integer"),
            ("1e-400", "non-integer"),
            (str(np.iinfo(int).max + 1), "out of range"),
            (f"{np.iinfo(int).min - 1}.0", "out of range"),
            ("1e1000000", "out of range"),
            ("-Infinity", "non-integer"),
            ("sNaN", "non-numeric"),
            ("1_0", "non-numeric"),
            ("True", "non-numeric"),
        ],
    )
    def test_read_taxid_tsv_rejects_invalid_text(self, tmp_path, text, reason):
        tsv_path = tmp_path / "taxid.tsv"
        tsv_path.write_text(f"leaf_name\ttaxid\nA\t{text}\n")
        with pytest.raises(ValueError, match=f"--taxid-tsv.*{reason}"):
            read_taxid_tsv(str(tsv_path))

    def test_taxid_tsv_missing_leaf_name_raises(self, tmp_path):
        tsv_path = tmp_path / "taxid.tsv"
        pd.DataFrame({"leaf_name": ["A", None], "taxid": [9606, 10090]}).to_csv(
            tsv_path, sep="\t", index=False
        )
        args = Namespace(species_list=None, taxid_tsv=str(tsv_path), backbone="ncbi")
        with pytest.raises(ValueError, match="leaf_name"):
            check_input_file(args)

    def test_read_taxid_tsv_stringifies_numeric_leaf_names(self, tmp_path):
        tsv_path = tmp_path / "taxid.tsv"
        pd.DataFrame({"leaf_name": [1, 2], "taxid": [9606, 10090]}).to_csv(
            tsv_path, sep="\t", index=False
        )
        taxid_df = read_taxid_tsv(str(tsv_path))
        assert taxid_df["leaf_name"].tolist() == ["1", "2"]
        assert taxid_df["taxid"].tolist() == [9606, 10090]

    def test_read_taxid_tsv_preserves_leading_zero_leaf_names(self, tmp_path):
        tsv_path = tmp_path / "taxid.tsv"
        pd.DataFrame({"leaf_name": ["001", "002"], "taxid": [9606, 10090]}).to_csv(
            tsv_path, sep="\t", index=False
        )
        taxid_df = read_taxid_tsv(str(tsv_path))
        assert taxid_df["leaf_name"].tolist() == ["001", "002"]
        assert taxid_df["taxid"].tolist() == [9606, 10090]

    def test_read_taxid_tsv_preserves_na_literal_leaf_names(self, tmp_path):
        tsv_path = tmp_path / "taxid.tsv"
        pd.DataFrame({"leaf_name": ["NA", "B"], "taxid": [9606, 10090]}).to_csv(
            tsv_path, sep="\t", index=False
        )
        taxid_df = read_taxid_tsv(str(tsv_path))
        assert taxid_df["leaf_name"].tolist() == ["NA", "B"]
        assert taxid_df["taxid"].tolist() == [9606, 10090]


class TestCollapseGenes:
    def test_invalid_leaf_name_format_raises(self):
        tree = Tree("((A:1,Homo_sapiens_gene1:1):1,B:1);", parser=1)
        with pytest.raises(ValueError, match="GENUS_SPECIES"):
            collapse_genes(tree)

    def test_unnamed_leaf_raises_value_error(self):
        tree = Tree("((:1,Homo_sapiens_gene1:1):1,Mus_musculus_gene1:1);", parser=1)
        with pytest.raises(ValueError, match="GENUS_SPECIES"):
            collapse_genes(tree)


class TestMatchTaxa:
    def test_mixed_label_formats_do_not_depend_on_first_label(self):
        tree = Tree("(Homo sapiens:1,Mus musculus:1);", parser=1)
        tree = initialize_tree(tree)
        labels = ["UnknownLabel", "Homo_sapiens_gene1"]
        out = match_taxa(tree=tree, labels=labels, backbone_method="user")
        homo = [leaf for leaf in out.leaves() if leaf.name == "Homo sapiens"][0]
        mus = [leaf for leaf in out.leaves() if leaf.name == "Mus musculus"][0]
        assert homo.props.get("has_taxon") is True
        assert homo.props.get("taxon_names") == ["Homo_sapiens_gene1"]
        assert mus.props.get("has_taxon") is False


class TestNcbiDownloadDirRouting:
    def test_get_lineages_uses_args_for_ncbi_db(self, monkeypatch, tmp_path):
        observed = dict()

        class FakeNCBI:
            def __init__(self):
                self.db = None

            def get_name_translator(self, names):
                return {"Homo sapiens": [9606]}

            def get_lineage(self, taxid):
                return [1, 9606]

        def fake_get_ete_ncbitaxa(args=None):
            observed["download_dir"] = getattr(args, "download_dir", None)
            return FakeNCBI()

        monkeypatch.setattr("nwkit.constrain.get_ete_ncbitaxa", fake_get_ete_ncbitaxa)
        args = make_args(download_dir=str(tmp_path / "cache"))
        lineages = get_lineages(["Homo_sapiens_gene1"], rank="no", args=args)
        assert observed["download_dir"] == str(tmp_path / "cache")
        assert lineages == {"Homo_sapiens_gene1": [1, 9606]}

    def test_get_lineages_from_taxid_uses_args_for_ncbi_db(self, monkeypatch, tmp_path):
        observed = dict()

        class FakeNCBI:
            def __init__(self):
                self.db = None

            def get_lineage(self, taxid):
                return [1, int(taxid)]

            def get_rank(self, lineage):
                return {taxid: "no_rank" for taxid in lineage}

        def fake_get_ete_ncbitaxa(args=None):
            observed["download_dir"] = getattr(args, "download_dir", None)
            return FakeNCBI()

        monkeypatch.setattr("nwkit.constrain.get_ete_ncbitaxa", fake_get_ete_ncbitaxa)
        taxid_df = pd.DataFrame({"leaf_name": ["A"], "taxid": [9606]})
        args = make_args(download_dir=str(tmp_path / "cache"))
        lineages = get_lineages_from_taxid(taxid_df, rank="no", args=args)
        assert observed["download_dir"] == str(tmp_path / "cache")
        assert lineages == {"A": [1, 9606]}

    def test_match_taxa_ncbi_uses_args_for_ncbi_db(self, monkeypatch, tmp_path):
        observed = dict()

        class FakeNCBI:
            def __init__(self):
                self.db = None

            def get_name_translator(self, names):
                return {"Homo sapiens": [9606]}

            def get_lineage(self, taxid):
                return [1, 10, 9606]

            def get_taxid_translator(self, taxids):
                return {1: "root", 10: "Primates", 9606: "Homo sapiens"}

        def fake_get_ete_ncbitaxa(args=None):
            observed["download_dir"] = getattr(args, "download_dir", None)
            return FakeNCBI()

        monkeypatch.setattr("nwkit.constrain.get_ete_ncbitaxa", fake_get_ete_ncbitaxa)
        tree = initialize_tree(Tree("(Primates:1,Plants:1);", parser=1))
        args = make_args(download_dir=str(tmp_path / "cache"))
        out = match_taxa(
            tree=tree, labels=["Homo_sapiens"], backbone_method="ncbi_user", args=args
        )
        assert observed["download_dir"] == str(tmp_path / "cache")
        primates = [leaf for leaf in out.leaves() if leaf.name == "Primates"][0]
        assert primates.props.get("has_taxon") is True
        assert primates.props.get("taxon_names") == ["Homo_sapiens"]

    def test_taxid2tree_does_not_open_ncbi_db(self, monkeypatch):
        def fail_if_opened(args=None):
            pytest.fail("taxid2tree should only use the supplied lineages")

        monkeypatch.setattr("nwkit.constrain.get_ete_ncbitaxa", fail_if_opened)
        lineages = {"A": [1, 10], "B": [1, 10], "C": [1, 20], "D": [1, 20]}
        tree = taxid2tree(lineages, get_taxid_counts(lineages))
        assert set(tree.leaf_names()) == {"A", "B", "C", "D"}

    def test_taxid2tree_collapses_repeated_identical_taxonomic_clades(self):
        lineages = {
            "A": [1, 10, 100],
            "B": [1, 10, 100],
        }

        tree = taxid2tree(lineages, get_taxid_counts(lineages))

        assert len(list(tree.traverse())) == 3
        assert len([node for node in tree.traverse() if not node.is_leaf]) == 1
        assert tree.props["ancestors"] == [1]

    def test_get_mrca_taxid_uses_args_for_ncbi_db(self, monkeypatch, tmp_path):
        observed = dict()

        class FakeNCBI:
            def __init__(self):
                self.db = None

            def get_lineage(self, taxid):
                taxid = int(taxid)
                if taxid == 10:
                    return [1, 10]
                return [1, 10, taxid]

        def fake_get_ete_ncbitaxa(args=None):
            observed["download_dir"] = getattr(args, "download_dir", None)
            return FakeNCBI()

        monkeypatch.setattr("nwkit.constrain.get_ete_ncbitaxa", fake_get_ete_ncbitaxa)
        args = make_args(download_dir=str(tmp_path / "cache"))
        multi_counts = np.array([[10, 2], [9606, 2]])
        assert get_mrca_taxid(multi_counts, args=args) == 9606
        assert observed["download_dir"] == str(tmp_path / "cache")

    def test_get_lineages_supports_taxonomic_taxonomy_queries(self, monkeypatch):
        observed = dict(queries=[])

        class FakeNCBI:
            def __init__(self):
                self.db = None

            def get_name_translator(self, names):
                observed["queries"].extend(list(names))
                mapping = dict()
                for name in names:
                    if name == "Dictyostelium discoideum":
                        mapping[name] = [101]
                    elif name == "Amoeba":
                        mapping[name] = [102]
                return mapping

            def get_lineage(self, taxid):
                return [1, int(taxid)]

        monkeypatch.setattr(
            "nwkit.constrain.get_ete_ncbitaxa", lambda args=None: FakeNCBI()
        )
        args = make_args(species_parser="taxonomic")
        lineages = get_lineages(
            ["Dictyostelium_cf_discoideum", "Amoeba_sp_JDSRuffled"],
            rank="no",
            args=args,
        )
        assert lineages == {
            "Dictyostelium_cf_discoideum": [1, 101],
            "Amoeba_sp_JDSRuffled": [1, 102],
        }
        assert observed["queries"] == ["Dictyostelium discoideum", "Amoeba"]


class TestConstrainMain:
    @pytest.mark.parametrize(
        ("backbone", "expected_leaf_count"),
        [("ncbi_apgiv", 64), ("ncbi_apgv", 68)],
    )
    def test_apg_backbone_resources_have_expected_tips(
        self, backbone, expected_leaf_count
    ):
        tree = _read_apg_backbone(backbone)
        leaf_names = list(tree.leaf_names())
        leaves = set(leaf_names)

        assert len(leaf_names) == expected_leaf_count
        assert len(leaves) == expected_leaf_count
        if backbone == "ncbi_apgv":
            assert {"Oncothecales", "Metteniusales", "Cardiopteridales"} <= leaves
            assert {"Huaceae", "Columelliaceae"} <= leaves

    def test_apgv_all_rooted_clades_match_figure1(self, apgv_figure_clades):
        tree = _read_apg_backbone("ncbi_apgv")
        # Equality, rather than subset checks, also rejects invented resolutions
        # of polytomies. Counts detect redundant unary nodes and duplicate tips.
        actual = Counter(frozenset(node.leaf_names()) for node in tree.traverse())
        assert actual == apgv_figure_clades

    @pytest.mark.parametrize("collapse", [False, True])
    def test_apgv_full_constraint_preserves_figure1(
        self, monkeypatch, tmp_path, apgv_figure_clades, collapse
    ):
        taxa = sorted(next(iter(c)) for c in apgv_figure_clades if len(c) == 1)
        taxids = {name: i for i, name in enumerate(taxa, start=1)}
        names = {i: name for name, i in taxids.items()}

        class FakeNCBI:
            db = None

            def get_name_translator(self, queries):
                return {
                    q: [taxids[q.split()[0]]] for q in queries if q.split()[0] in taxids
                }

            def get_lineage(self, taxid):
                # Include the NCBI orders that otherwise compete with the two
                # family-level tips, while also retaining those order tips.
                order = {"Huaceae": "Oxalidales", "Columelliaceae": "Bruniales"}
                name = names[taxid]
                return [taxids[order[name]], taxid] if name in order else [taxid]

            def get_taxid_translator(self, lineage):
                return {taxid: names[taxid] for taxid in lineage}

        monkeypatch.setattr(
            "nwkit.constrain.get_ete_ncbitaxa", lambda args=None: FakeNCBI()
        )
        species_path = tmp_path / "species.txt"
        species_path.write_text("".join(f"{taxon}_example_gene\n" for taxon in taxa))
        outfile = tmp_path / "constraint.nwk"
        constrain_main(
            make_args(
                outfile=str(outfile),
                species_list=str(species_path),
                taxid_tsv=None,
                backbone="ncbi_apgv",
                rank="no",
                collapse=collapse,
            )
        )
        tree = Tree(outfile.read_text(), parser=9)
        for leaf in tree.leaves():
            expected_suffix = "_example" if collapse else "_example_gene"
            assert leaf.name.endswith(expected_suffix)
            leaf.name = leaf.name.removesuffix(expected_suffix)
        actual = Counter(frozenset(node.leaf_names()) for node in tree.traverse())
        assert actual == apgv_figure_clades

    def test_ncbi_apgv_backbone_matches_species_to_orders(self, monkeypatch, tmp_path):
        class FakeNCBI:
            db = None

            def get_name_translator(self, names):
                return {
                    name: [taxid]
                    for name, taxid in (
                        ("Oncotheca balansae", 1),
                        ("Cardiopteris moluccana", 2),
                    )
                    if name in names
                }

            def get_lineage(self, taxid):
                return [int(taxid)]

            def get_taxid_translator(self, lineage):
                return {
                    taxid: order
                    for taxid, order in (
                        (1, "Oncothecales"),
                        (2, "Cardiopteridales"),
                    )
                    if taxid in lineage
                }

        monkeypatch.setattr(
            "nwkit.constrain.get_ete_ncbitaxa", lambda args=None: FakeNCBI()
        )
        species_path = tmp_path / "species.txt"
        species_path.write_text("Oncotheca_balansae\nCardiopteris_moluccana\n")
        outfile = tmp_path / "constraint.nwk"

        constrain_main(
            make_args(
                outfile=str(outfile),
                species_list=str(species_path),
                taxid_tsv=None,
                backbone="ncbi_apgv",
                rank="no",
                collapse=False,
            )
        )

        assert set(Tree(outfile.read_text(), parser=9).leaf_names()) == {
            "Oncotheca_balansae",
            "Cardiopteris_moluccana",
        }

    def test_ncbi_apgv_backbone_prefers_unplaced_family_matches(
        self, monkeypatch, tmp_path
    ):
        class FakeNCBI:
            db = None

            def get_name_translator(self, names):
                return {
                    name: [taxid]
                    for name, taxid in (
                        ("Hua gabonii", 1),
                        ("Columellia oblonga", 2),
                    )
                    if name in names
                }

            def get_lineage(self, taxid):
                return {
                    1: [11, 12, 1],
                    2: [21, 22, 2],
                }[int(taxid)]

            def get_taxid_translator(self, lineage):
                names = {
                    1: "Hua gabonii",
                    2: "Columellia oblonga",
                    11: "Oxalidales",
                    12: "Huaceae",
                    21: "Bruniales",
                    22: "Columelliaceae",
                }
                return {taxid: names[taxid] for taxid in lineage}

        monkeypatch.setattr(
            "nwkit.constrain.get_ete_ncbitaxa", lambda args=None: FakeNCBI()
        )
        species_path = tmp_path / "species.txt"
        species_path.write_text("Hua_gabonii\nColumellia_oblonga\n")
        outfile = tmp_path / "constraint.nwk"

        constrain_main(
            make_args(
                outfile=str(outfile),
                species_list=str(species_path),
                taxid_tsv=None,
                backbone="ncbi_apgv",
                rank="no",
                collapse=False,
            )
        )

        assert set(Tree(outfile.read_text(), parser=9).leaf_names()) == {
            "Hua_gabonii",
            "Columellia_oblonga",
        }

    def test_user_backbone_single_match_outputs_a_direct_leaf(self, tmp_path):
        species_path = tmp_path / "species.txt"
        species_path.write_text("A_a_g1\n")
        tree_path = tmp_path / "tree.nwk"
        tree_path.write_text("(A_a:1,B_b:1,C_c:1);\n")
        outfile = tmp_path / "constraint.nwk"
        args = make_args(
            infile=str(tree_path),
            outfile=str(outfile),
            species_list=str(species_path),
            taxid_tsv=None,
            backbone="user",
            rank="no",
            collapse=False,
        )

        constrain_main(args)

        tree = Tree(outfile.read_text(), parser=9)
        assert tree.is_leaf
        assert tree.name == "A_a_g1"
        assert outfile.read_text() == "A_a_g1[&&NHX:nwkit_rooted=unknown];"

    def test_collapse_removes_singletons_created_by_duplicate_gene_removal(
        self, tmp_path
    ):
        species_path = tmp_path / "species.txt"
        species_path.write_text("A_a_g1\nA_a_g2\nB_b_g1\n")
        tree_path = tmp_path / "tree.nwk"
        tree_path.write_text("(A_a:1,B_b:1);\n")
        outfile = tmp_path / "constraint.nwk"
        args = make_args(
            infile=str(tree_path),
            outfile=str(outfile),
            species_list=str(species_path),
            taxid_tsv=None,
            backbone="user",
            rank="no",
            collapse=True,
        )

        constrain_main(args)

        tree = Tree(outfile.read_text(), parser=9)
        assert set(tree.leaf_names()) == {"A_a", "B_b"}
        assert all(
            node.is_leaf or len(node.get_children()) != 1 for node in tree.traverse()
        )

    def test_ncbi_backbone_reuses_one_database_handle(self, monkeypatch, tmp_path):
        observed = {"opens": 0, "closes": 0}

        class FakeDB:
            def close(self):
                observed["closes"] += 1

        class FakeNCBI:
            def __init__(self):
                self.db = FakeDB()

            def get_name_translator(self, names):
                return {
                    name: [taxid]
                    for name, taxid in (
                        ("Homo sapiens", 9606),
                        ("Mus musculus", 10090),
                    )
                    if name in names
                }

            def get_lineage(self, taxid):
                return [1, 10, int(taxid)]

        def open_ncbi(args=None):
            observed["opens"] += 1
            return FakeNCBI()

        monkeypatch.setattr("nwkit.constrain.get_ete_ncbitaxa", open_ncbi)
        species_path = tmp_path / "species.txt"
        species_path.write_text("Homo_sapiens\nMus_musculus\n")
        outfile = tmp_path / "constraint.nwk"

        constrain_main(
            make_args(
                outfile=str(outfile),
                species_list=str(species_path),
                taxid_tsv=None,
                backbone="ncbi",
                rank="no",
                collapse=False,
            )
        )

        assert observed == {"opens": 1, "closes": 1}
        assert set(Tree(outfile.read_text(), parser=9).leaf_names()) == {
            "Homo_sapiens",
            "Mus_musculus",
        }

    def test_user_backbone_no_match_raises_clear_error(self, tmp_path):
        species_path = tmp_path / "species.txt"
        species_path.write_text("Pan_troglodytes_gene1\n")
        tree_path = tmp_path / "tree.nwk"
        tree_path.write_text("(Homo_sapiens:1,Mus_musculus:1);\n")
        args = make_args(
            infile=str(tree_path),
            outfile="-",
            species_list=str(species_path),
            taxid_tsv=None,
            backbone="user",
            rank="no",
            collapse=False,
        )
        with pytest.raises(ValueError, match="No taxa from --species-list matched"):
            constrain_main(args)

    def test_user_backbone_duplicate_leaf_labels_raise_clear_error(self, tmp_path):
        species_path = tmp_path / "species.txt"
        species_path.write_text("A\n")
        tree_path = tmp_path / "tree.nwk"
        tree_path.write_text("((A:1,A:1):1,B:1);\n")
        args = make_args(
            infile=str(tree_path),
            outfile="-",
            species_list=str(species_path),
            taxid_tsv=None,
            backbone="user",
            rank="no",
            collapse=False,
        )
        with pytest.raises(ValueError, match="Duplicated leaf labels"):
            constrain_main(args)

    def test_user_backbone_empty_leaf_labels_raise_clear_error(self, tmp_path):
        species_path = tmp_path / "species.txt"
        species_path.write_text("A\n")
        tree_path = tmp_path / "tree.nwk"
        tree_path.write_text("(A:1,:1,B:1);\n")
        args = make_args(
            infile=str(tree_path),
            outfile="-",
            species_list=str(species_path),
            taxid_tsv=None,
            backbone="user",
            rank="no",
            collapse=False,
        )
        with pytest.raises(ValueError, match="Empty leaf labels"):
            constrain_main(args)

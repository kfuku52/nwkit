import gzip
import io
import os
import sys

import pytest
from ete4 import Tree

from nwkit import util as util_mod
from nwkit.rooting_state import get_rooting_info
from nwkit.util import (
    _compile_node_placeholder_pattern,
    iter_newick_stream,
    iter_tree_strings,
    read_tree,
    read_trees,
    split_newick_stream,
    write_tree,
)
from tests.helpers import make_args


class TestReadTree:
    @pytest.mark.parametrize("reader", [read_tree, read_trees, iter_tree_strings])
    def test_plain_tree_file_descriptor(self, reader, tmp_nwk):
        path = tmp_nwk("(A:1,B:1,C:1,D:1);")
        fd = os.open(path, os.O_RDONLY)
        if reader is iter_tree_strings:
            (record,) = reader(fd)
            tree = read_tree(record, 1, True)
        elif reader is read_trees:
            (tree,) = reader(fd, 1, True)
        else:
            tree = reader(fd, 1, True)
        assert list(tree.leaf_names()) == ["A", "B", "C", "D"]

    @pytest.mark.parametrize("fmt", ["auto", 1])
    def test_plain_inputs_keep_ete_filename_handling(self, tmp_path, monkeypatch, fmt):
        monkeypatch.chdir(tmp_path)
        name = "literal.nwk"
        (tmp_path / name).write_text("(A,B);")
        plain = tmp_path / "plain.nwk"
        plain.write_text(name)
        monkeypatch.setattr(sys, "stdin", io.StringIO(name))
        for source in (plain, "-", f" {name} "):
            tree = read_tree(source, fmt, True, quiet=True)
            assert list(tree.leaf_names()) == ["A", "B"]
        assert util_mod.inspect_tree_text(name, format=fmt)["parse_ok"]

    @pytest.mark.parametrize("fmt", ["auto", 1])
    def test_gzip_payload_cannot_open_a_filename(self, tmp_path, monkeypatch, fmt):
        monkeypatch.chdir(tmp_path)
        (tmp_path / "literal.nwk").write_text("(A,B);")
        source = tmp_path / "tree.gz"
        source.write_bytes(gzip.compress(b"  literal.nwk\n"))
        text = util_mod.read_input_text(source, tree=True)
        assert not util_mod.inspect_tree_text(text, format=fmt)["parse_ok"]
        for value in (source, text):
            with pytest.raises(Exception, match="Failed to parse|no .*;"):
                read_tree(value, fmt, True, quiet=True)

    @pytest.mark.parametrize(
        "mode", ["collection", "convert", "consensus", "subtree", "validate"]
    )
    def test_gzip_records_are_literal_newick(self, tmp_path, monkeypatch, mode):
        from nwkit.cli import main

        monkeypatch.chdir(tmp_path)
        text = "((A,B),C);"
        (tmp_path / text).write_text("((X,X),Z,T);")
        source = tmp_path / "trees.gz"
        source.write_bytes(gzip.compress(text.encode()))
        if mode == "collection":
            (tree,) = read_trees(source, "auto", True, quiet=True)
        elif mode == "validate":
            report = tmp_path / "report.tsv"
            main([mode, "-i", str(source), "-o", str(report)])
            fields, row = report.read_text().splitlines()
            assert row.split("\t")[fields.split("\t").index("num_leaves")] == "3"
            return
        else:
            result = tmp_path / "result.gz"
            extra = (
                ["--smallest", "yes", "--leaves", "A,B,C"] if mode == "subtree" else []
            )
            main([mode, "-i", str(source), "-o", str(result), *extra])
            tree = read_tree(result, "auto", True, quiet=True)
        assert set(tree.leaf_names()) == {"A", "B", "C"}

    def test_decoded_tree_stays_text_through_shared_helpers(
        self, tmp_path, monkeypatch
    ):
        from nwkit.convert import convert_tree_text

        monkeypatch.chdir(tmp_path)
        nwk = "(A,B);"
        (tmp_path / nwk).write_text("(X,X);")
        source = tmp_path / "tree.gz"
        source.write_bytes(gzip.compress((nwk + "\n").encode()))
        text = util_mod.read_input_text(source, tree=True)
        for record in (
            str(text.strip()),
            util_mod.normalize_phylogenetic_tree_text(text),
            util_mod.split_newick_stream(text)[0],
        ):
            assert list(read_tree(record, 1, True).leaf_names()) == ["A", "B"]
            assert convert_tree_text(record).strip() == nwk
        # Arbitrary edits can produce an ordinary string. The explicit parser
        # never performs filename lookup, even for ordinary strings.
        edited = text.replace("\n", "")
        assert list(util_mod.parse_tree_text(edited, 1, True).leaf_names()) == [
            "A",
            "B",
        ]
        assert list(read_tree(nwk, 1, True).leaf_names()) == ["X", "X"]

    def test_gzip_tree_input_uses_only_final_suffix(self, tmp_path):
        text = "[&U]('葉;A':1[&&NHX:note=ok],B:2);"
        source = tmp_path / "input.nhx.GZ"
        source.write_bytes(gzip.compress(text.encode("utf-8-sig")))
        assert util_mod.read_input_text(source, tree=True) == text
        tree = read_tree(str(source), "auto", True, quiet=True)
        assert get_rooting_info(tree).rooted is False
        assert [(tip.name, tip.dist) for tip in tree.leaves()] == [
            ("葉;A", 1),
            ("B", 2),
        ]
        assert tree.children[0].props["note"] == "ok"
        plain = tmp_path / "input.gz.nwk"
        plain.write_text(text, encoding="utf-8")
        assert util_mod.read_input_text(plain, tree=True) == text
        assert util_mod.read_input_text("literal.gz") == "literal.gz"
        source.write_text(text, encoding="utf-8")
        with pytest.raises(gzip.BadGzipFile):
            read_tree(source, "auto", True, quiet=True)

    def test_tree_gzip_does_not_change_trait_input(self, tmp_path):
        source = tmp_path / "traits.tsv.gz"
        source.write_text("leaf_name\tvalue\nA\t3\n", encoding="utf-8")
        assert (
            util_mod.read_tsv_preserving_leaf_name(source).iloc[0]["leaf_name"] == "A"
        )

    def test_gzip_collection_streams_plain_newick(self, tmp_path, monkeypatch):
        text = "('a;b',B);\r\n(C,\ufeffD);"
        source = tmp_path / "collection.gz"
        source.write_bytes(gzip.compress(text.encode("utf-8-sig")))
        trees = read_trees(source, "auto", True, quiet=True)
        assert [list(t.leaf_names()) for t in trees] == [["a;b", "B"], ["C", "\ufeffD"]]
        original_open = gzip.open

        def bounded_open(*args, **kwargs):
            handle = original_open(*args, **kwargs)
            read = handle.read

            def bounded_read(size=-1):
                assert size > 0
                return read(min(size, 4))

            handle.read = bounded_read
            return handle

        monkeypatch.setattr(gzip, "open", bounded_open)
        assert list(iter_tree_strings(source)) == ["('a;b',B);", "(C,\ufeffD);"]

    @pytest.mark.parametrize("name", ["葉", "\ufeff葉", "A\ufeffB"])
    def test_one_tip_bom_is_only_removed_at_input_start(
        self, tmp_path, monkeypatch, name
    ):
        text = f"{name}:1.25;"
        path = tmp_path / "tip.nwk"
        path.write_bytes(text.encode("utf-8-sig"))
        monkeypatch.setattr(sys, "stdin", io.StringIO("\ufeff" + text))
        for source in (text, path, "-"):
            tip = read_tree(source, "auto", True, quiet=True)
            assert (tip.name, tip.dist) == (name, 1.25)

    @pytest.mark.parametrize(
        "text",
        [
            "[&R](A,B,C);\n[&U](A,B);",
            "2 2\n(A,B);\n(C,D);\n//end of file\n",
            "UTREE t = [&U](A:1,B:2);",
            "Species tree for FigTree.\n(A:1,B:2)[&95%={1,2}];\n",
        ],
    )
    def test_bom_collection_matches_file(self, tmp_path, monkeypatch, text):
        path = tmp_path / "trees"
        path.write_bytes(text.encode("utf-8-sig"))
        expected = util_mod.read_tree_strings(path)
        compressed = tmp_path / "trees.gz"
        compressed.write_bytes(gzip.compress(path.read_bytes()))
        assert util_mod.read_tree_strings(compressed) == expected
        assert list(iter_tree_strings(compressed)) == expected
        monkeypatch.setattr(sys, "stdin", io.StringIO("\ufeff" + text))
        assert util_mod.read_tree_strings("-") == expected
        monkeypatch.setattr(sys, "stdin", io.StringIO("\ufeff" + text))
        assert list(iter_tree_strings("-")) == expected

    def test_bom_is_not_removed_per_record_or_chunk(self, tmp_path, monkeypatch):
        class ShortReader(io.StringIO):
            def read(self, size=-1):
                assert size > 0
                return super().read(min(size, 4))

        text = "\ufeff\ufeffA;\ufeffB;"
        path = tmp_path / "trees.nwk"
        path.write_bytes(text.encode("utf-8"))
        stream = ShortReader(text)
        monkeypatch.setattr(sys, "stdin", stream)
        expected = ["\ufeffA;", "\ufeffB;"]
        assert list(iter_tree_strings("-")) == list(iter_tree_strings(path)) == expected
        assert not stream.closed
        monkeypatch.setattr(sys, "stdin", io.StringIO(text))
        trees = read_trees("-", "auto", True, quiet=True)
        assert [tree.name for tree in trees] == ["\ufeffA", "\ufeffB"]

    @pytest.mark.parametrize(
        "tip, name",
        [
            ("'O''Brien;\n#NEXUS\nend'", "O'Brien;\n#NEXUS\nend"),
            ('"a""b\nTREE x =\nend"', 'a"b\nTREE x =\nend'),
            ("\n  #nexus.cz", "#nexus.cz"),
            ("B[outer [inner;]\n#NEXUS\nTREE fake = (X,Y);\n]", "B"),
            ("'a\nSpecies tree for FigTree.\nb'", "a\nSpecies tree for FigTree.\nb"),
        ],
    )
    def test_container_markers_inside_newick(self, tip, name):
        tree = read_tree(f"[&U]((A:1,{tip}:2)N:3,C:4);", "auto", True, quiet=True)
        assert get_rooting_info(tree).rooted is False
        clade, other = tree.children
        assert (clade.name, clade.dist, other.name, other.dist) == ("N", 3, "C", 4)
        assert [(leaf.name, leaf.dist) for leaf in clade.leaves()] == [
            ("A", 1),
            (name, 2),
        ]

    def test_container_markers_in_later_newick_records(self, tmp_path, monkeypatch):
        comment = "[note 'quoted; text'\n#NEXUS\n" + "x" * 4096 + "]"
        text = f"(A,B);\n('C\nUTREE x =\nD':1{comment},\n  #nexus.cz:2);"
        path = tmp_path / "trees.nwk"
        path.write_text(text)
        expected = [["A", "B"], ["C\nUTREE x =\nD", "#nexus.cz"]]
        trees = read_trees(path, "auto", True, quiet=True)
        assert [list(tree.leaf_names()) for tree in trees] == expected

        class BoundedReader(io.StringIO):
            def read(self, size=-1):
                assert size > 0
                return super().read(size)

        monkeypatch.setattr(sys, "stdin", BoundedReader(text))
        for source in (text, path, "-"):
            records = iter_tree_strings(source)
            assert [
                list(read_tree(record, "auto", True, quiet=True).leaf_names())
                for record in records
            ] == expected

    @pytest.mark.parametrize(
        "prefix",
        ["Author's report (summary)\n#NEXUS\nBEGIN TREES;\n", "BEGIN TREES; [note] "],
    )
    def test_streamed_nexus_prefix(self, tmp_path, prefix):
        path = tmp_path / "trees.nex"
        path.write_text(prefix + "UTREE * 'tree; one' = [&U](A,B);\nEND;")
        assert list(iter_tree_strings(path)) == ["[&U](A,B);"]

    @pytest.mark.parametrize(
        "heading", ["(1) Branch lengths", "(running)", "(Agreements and summaries)"]
    )
    def test_mcmctree_report_heading_before_species_tree(self, tmp_path, heading):
        path = tmp_path / "report.txt"
        path.write_text(
            f"MCMCtree report\n{heading}\nSpecies tree for FigTree.\n\n(A:1,B:1);\n"
        )
        assert list(iter_tree_strings(path)) == ["(A:1,B:1);"]
        tree = read_tree(path, "auto", True, quiet=True)
        assert [(leaf.name, leaf.dist) for leaf in tree.leaves()] == [
            ("A", 1),
            ("B", 1),
        ]

    def test_streamed_nexus_does_not_bypass_translate(self, tmp_path):
        path = tmp_path / "trees.nex"
        path.write_text(
            "Report\n#NEXUS\nBEGIN TREES; TRANSLATE 1 A, 2 B;\n"
            "TREE t = (1,2)[note\n#NEXUS\n]; END;"
        )
        with pytest.raises(ValueError, match="TRANSLATE"):
            list(iter_tree_strings(path))

    def test_read_paml_header_treefile_and_ignore_end_marker(self, tmp_path):
        path = tmp_path / "species.trees"
        path.write_text("4 1\n((A,B)'B(2,4,0.025,0.025)',(C,D));\n//end of file\n")

        tree = read_tree(path, format="auto", quoted_node_names=True, quiet=True)

        assert list(tree.leaf_names()) == ["A", "B", "C", "D"]
        assert tree.common_ancestor(["A", "B"]).name == "B(2,4,0.025,0.025)"

    def test_read_paml_header_tree_collection(self, tmp_path):
        path = tmp_path / "species.trees"
        path.write_text("2 2\n(A,B);\n(C,D);\n//end of file\n")

        trees = read_trees(path, format="auto", quoted_node_names=True, quiet=True)

        assert [list(tree.leaf_names()) for tree in trees] == [
            ["A", "B"],
            ["C", "D"],
        ]
        assert list(iter_tree_strings(path)) == ["(A,B);", "(C,D);"]

    def test_read_mcmctree_figtree_nexus_converts_hpd_to_nhx(self, tmp_path):
        path = tmp_path / "FigTree.tre"
        path.write_text(
            "#NEXUS\nBEGIN TREES;\nUTREE 1 = (A:2,B:2) [&95%HPD={1.5, 2.5}];\nEND;\n"
        )

        tree = read_tree(path, format="auto", quoted_node_names=True, quiet=True)

        assert list(tree.leaf_names()) == ["A", "B"]
        assert float(tree.props["age_ci_low"]) == pytest.approx(1.5)
        assert float(tree.props["age_ci_high"]) == pytest.approx(2.5)
        assert tree.props["age_ci_kind"] == "HPD"

    def test_read_mcmctree_main_output_prefers_annotated_tree(self, tmp_path):
        path = tmp_path / "out.txt"
        path.write_text(
            "unrelated output\nSpecies tree for FigTree.  "
            "Branch lengths = posterior mean times; 95% CIs = labels\n"
            "(1_A,2_B)3;\n(A:2,B:2);\n"
            "(A:2,B:2) [&95%={1.1,2.9}];\nPosterior mean table follows\n"
        )

        tree = read_tree(path, format="auto", quoted_node_names=True, quiet=True)

        assert list(tree.leaf_names()) == ["A", "B"]
        assert tree.props["age_ci_kind"] == "equal-tail"

    def test_nexus_translate_table_is_rejected_instead_of_mislabeling_tips(self):
        text = "#NEXUS\nBEGIN TREES;\nTRANSLATE\n1 A,\n2 B;\nTREE x = (1,2);\nEND;\n"

        with pytest.raises(ValueError, match="TRANSLATE"):
            read_tree(text, format="auto", quoted_node_names=True, quiet=True)

    @pytest.mark.parametrize(
        "text, name, rooted",
        [
            ("[&U]Old:1;", "Old", False),
            ("[&R]'A[&U]':1;", "A[&U]", True),
            ("[&u] #NEXUS:1;", "#NEXUS", False),
        ],
    )
    def test_read_single_tip_rooting_declaration(self, text, name, rooted):
        tree = read_tree(text, "1", True, quiet=True)
        assert tree.is_leaf and tree.name == name and tree.dist == 1
        info = get_rooting_info(tree)
        assert info.source == "marker" and info.rooted is rooted

    def test_nexus_preserves_each_single_tip_declaration(self):
        text = (
            "#NEXUS\nBEGIN TREES;\n"
            "TREE first = [&R](A,B);\n"
            "UTREE second = [&U]'#nexus.cz':2[&&NHX:nwkit_rooted=no:tag=kept];\n"
            "TREE third = [&R]A;\nEND;\n"
        )
        first, second, third = read_trees(text, "auto-strict", True, quiet=True)
        assert list(first.leaf_names()) == ["A", "B"]
        assert second.name == "#nexus.cz" and second.dist == 2
        assert second.props["tag"] == "kept"
        assert get_rooting_info(second).source == "marker"
        assert third.name == "A" and third.dist is None
        assert [get_rooting_info(t).state for t in (first, second, third)] == [
            "rooted",
            "unrooted",
            "rooted",
        ]

    @pytest.mark.parametrize(
        "text", ["[&R][&U]A:1;", "[&U]A:1[&&NHX:nwkit_rooted=yes];"]
    )
    def test_single_tip_rejects_conflicting_declarations(self, text):
        with pytest.raises(ValueError, match="Conflicting"):
            read_tree(text, "1", True, quiet=True)

    def test_streaming_newick_parser_handles_quote_boundaries(self):
        text = "('A''quoted':1,B:1);\n(C:1,D:1);\n"
        assert list(iter_newick_stream(io.StringIO(text), chunk_size=1)) == [
            "('A''quoted':1,B:1);",
            "(C:1,D:1);",
        ]

    def test_newick_collection_parsers_handle_double_quoted_semicolons(self):
        text = '("A;""quoted":1,B:1);\n(C:1,D:1);\n'
        expected = [
            '("A;""quoted":1,B:1);',
            "(C:1,D:1);",
        ]
        assert split_newick_stream(text) == expected
        assert list(iter_newick_stream(io.StringIO(text), chunk_size=1)) == expected

    def test_newick_collection_parsers_ignore_semicolons_in_nested_comments(self):
        text = "(A[outer;[inner;comment]]:1,B:1);\n(C:1,D:1);\n"
        expected = [
            "(A[outer;[inner;comment]]:1,B:1);",
            "(C:1,D:1);",
        ]
        assert split_newick_stream(text) == expected
        assert list(iter_newick_stream(io.StringIO(text), chunk_size=1)) == expected

    @pytest.mark.parametrize("streaming", [False, True])
    def test_newick_collection_parsers_reject_unterminated_comments(
        self,
        streaming,
    ):
        text = "(A[unterminated;comment"
        with pytest.raises(ValueError, match="unterminated Newick comment"):
            if streaming:
                list(iter_newick_stream(io.StringIO(text), chunk_size=1))
            else:
                split_newick_stream(text)

    def test_quoted_name_detection_ignores_quotes_inside_comments(self):
        text = "(A:1[comment 'text' \"double\"],B:1);"
        tree = read_tree(
            text,
            format="1",
            quoted_node_names=False,
            quiet=True,
        )
        assert set(tree.leaf_names()) == {"A", "B"}
        inspection = util_mod.inspect_tree_text(
            text,
            format="1",
            quoted_node_names=False,
        )
        assert inspection["parse_ok"] is True
        assert inspection["has_quoted_node_names"] is False
        assert inspection["has_quoted_internal_node_names"] is False

    def test_read_tree_with_internal_names(self, tmp_nwk):
        path = tmp_nwk("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root;")
        tree = read_tree(path, format="auto", quoted_node_names=True, quiet=True)
        leaf_names = set(tree.leaf_names())
        assert leaf_names == {"A", "B", "C", "D"}

    def test_read_tree_auto_format_detection(self, tmp_nwk):
        # Format 0: support values
        path = tmp_nwk("((A:1,B:1)90:1,(C:1,D:1)85:1);")
        tree = read_tree(path, format="auto", quoted_node_names=True, quiet=True)
        assert set(tree.leaf_names()) == {"A", "B", "C", "D"}
        assert abs(tree.children[0].support - 90.0) < 1e-9
        assert str(tree.children[0].name or "") == ""

    @pytest.mark.parametrize("comment", ["", "[ordinary[nested]]\u3000"])
    def test_read_tree_auto_prefers_quoted_numeric_internal_names(
        self, tmp_nwk, comment
    ):
        path = tmp_nwk(f"((A:1,B:1){comment}'42':1,C:1)'99':1;")
        tree = read_tree(path, format="auto", quoted_node_names=True, quiet=True)
        assert tree.name == "99"
        child_names = {str(child.name or "") for child in tree.children}
        assert "42" in child_names

    def test_read_tree_auto_warns_on_ambiguous_numeric_internal_labels(
        self, tmp_nwk, capsys
    ):
        path = tmp_nwk("((A:1,B:1)42:1,C:1)99:1;")
        tree = read_tree(path, format="auto", quoted_node_names=True, quiet=False)
        captured = capsys.readouterr()
        assert "Ambiguous tree format" in captured.err
        assert tree.name in ("", None)

    def test_read_tree_preserves_subunit_support_values_when_mixed_with_percent_support(
        self, tmp_nwk
    ):
        path = tmp_nwk("((A:1,B:1)0.95:1,(C:1,D:1)80:1);")
        tree = read_tree(path, format="0", quoted_node_names=True, quiet=True)
        assert abs(tree.common_ancestor(["A", "B"]).support - 0.95) < 1e-9
        assert abs(tree.common_ancestor(["C", "D"]).support - 80.0) < 1e-9

    def test_read_tree_preserves_explicit_one_percent_support(self, tmp_nwk):
        path = tmp_nwk("(((A:1,B:1)1:1,C:1)99:1,D:1);")
        tree = read_tree(path, format="0", quoted_node_names=True, quiet=True)
        assert tree.common_ancestor(["A", "B"]).support == pytest.approx(1.0)

    def test_read_tree_marks_missing_support_on_proportion_scale(self, tmp_nwk):
        path = tmp_nwk("(((A:1,B:1)0.8:1,C:1):1,D:1);")
        tree = read_tree(path, format="0", quoted_node_names=True, quiet=True)
        assert tree.common_ancestor(["A", "B"]).support == pytest.approx(0.8)
        assert tree.common_ancestor(["A", "B", "C"]).support == pytest.approx(-999999.0)

    def test_read_tree_auto_strict_raises_on_ambiguous_numeric_internal_labels(
        self, tmp_nwk
    ):
        path = tmp_nwk("((A:1,B:1)42:1,C:1)99:1;")
        with pytest.raises(ValueError, match="Ambiguous tree format"):
            read_tree(path, format="auto-strict", quoted_node_names=True, quiet=True)

    @pytest.mark.parametrize("value", [99, "0099", "autoo", "name"])
    def test_unsupported_input_format(self, value):
        with pytest.raises(ValueError) as error:
            read_tree("(A:1,B:2);", value, True, quiet=True)
        message = str(error.value)
        assert "--format" in message and repr(value) in message
        assert "auto" in message and "auto-strict" in message
        assert "0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 100" in message

    @pytest.mark.parametrize("value", [1, "01", "+1", " 1 "])
    def test_numeric_format_spellings_preserve_internal_names(self, value):
        tree = read_tree("(A:1,B:2)42;", value, True, quiet=True)
        assert tree.name == "42"
        assert tree.props[util_mod.TREE_FORMAT_PROP] == 1
        output = io.StringIO()
        write_tree(tree, make_args(outfile=output), value, quiet=True)
        assert output.getvalue() == "(A:1,B:2)'42';"

    def test_read_tree_rejects_quoted_names_when_flag_disabled(self, tmp_nwk):
        path = tmp_nwk("('A,B':1,C:2);")
        with pytest.raises(ValueError, match="--quoted-node-names yes"):
            read_tree(path, format="auto", quoted_node_names=False, quiet=True)

    def test_read_tree_rejects_double_quoted_names_when_flag_disabled(self, tmp_nwk):
        path = tmp_nwk('("A,B":1,C:2);')
        with pytest.raises(ValueError, match="--quoted-node-names yes"):
            read_tree(path, format="auto", quoted_node_names=False, quiet=True)

    def test_read_tree_invalid_raises(self, tmp_nwk):
        path = tmp_nwk("not_a_tree")
        with pytest.raises(Exception, match="Failed to parse"):
            read_tree(path, format="auto", quoted_node_names=True, quiet=True)

    def test_read_tree_rejects_non_finite_branch_lengths(self, tmp_nwk):
        path = tmp_nwk("(A:nan,B:1);")
        with pytest.raises(ValueError, match="branch lengths must be finite"):
            read_tree(path, format="auto", quoted_node_names=True, quiet=True)

    def test_read_tree_rejects_non_finite_root_support(self, tmp_nwk):
        path = tmp_nwk("(A:1,B:1)nan;")
        with pytest.raises(ValueError, match="support values must be finite"):
            read_tree(path, format=0, quoted_node_names=True, quiet=True)

    def test_read_from_stdin_multiline(self, monkeypatch):
        monkeypatch.setattr(sys, "stdin", io.StringIO("((A:1,B:1):1,\n(C:1,D:1):1);\n"))
        tree = read_tree("-", format="auto", quoted_node_names=True, quiet=True)
        assert set(tree.leaf_names()) == {"A", "B", "C", "D"}


class TestWriteTree:
    def test_placeholder_regex_size_is_independent_of_node_count(self):
        prefix = "NWKITNODE0123456789abcdef_"
        pattern = _compile_node_placeholder_pattern(prefix)

        assert pattern.fullmatch(prefix + "0000000042")
        assert not pattern.fullmatch(prefix + "0000000042extra")
        assert len(pattern.pattern) < 100

    def test_write_to_file(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("((A:1,B:1):1,(C:1,D:1):1);")
        tree = read_tree(path, format="1", quoted_node_names=True, quiet=True)
        args = make_args(outfile=tmp_outfile)
        write_tree(tree, args, format="1", quiet=True)
        assert os.path.exists(tmp_outfile)
        tree2 = read_tree(tmp_outfile, format="1", quoted_node_names=True, quiet=True)
        assert set(tree2.leaf_names()) == {"A", "B", "C", "D"}

    def test_write_to_stdout(self, tmp_nwk, capsys):
        path = tmp_nwk("((A:1,B:1):1,(C:1,D:1):1);")
        tree = read_tree(path, format="1", quoted_node_names=True, quiet=True)
        args = make_args(outfile="-")
        write_tree(tree, args, format="1", quiet=True)
        captured = capsys.readouterr()
        assert "A" in captured.out
        assert "B" in captured.out

    def test_write_preserves_node_names(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root;")
        tree = read_tree(path, format="1", quoted_node_names=True, quiet=True)
        args = make_args(outfile=tmp_outfile)
        write_tree(tree, args, format="1", quiet=True)
        with open(tmp_outfile) as f:
            content = f.read()
        assert "AB" in content
        assert "CD" in content

    def test_write_auto_no_subcommand_in_argv(self, tmp_nwk, tmp_outfile, monkeypatch):
        path = tmp_nwk("((A:1,B:1):1,(C:1,D:1):1);")
        tree = read_tree(path, format="auto", quoted_node_names=True, quiet=True)
        args = make_args(outfile=tmp_outfile)
        monkeypatch.setattr(sys, "argv", ["nwkit"])
        write_tree(tree, args, format="auto", quiet=True)
        tree2 = read_tree(
            tmp_outfile, format="auto", quoted_node_names=True, quiet=True
        )
        assert set(tree2.leaf_names()) == {"A", "B", "C", "D"}

    def test_write_auto_without_infile_format_global(self, tmp_outfile, monkeypatch):
        import nwkit.util as util_mod

        tree = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=1)
        args = make_args(outfile=tmp_outfile)
        monkeypatch.delattr(util_mod, "INFILE_FORMAT", raising=False)
        monkeypatch.setattr(sys, "argv", ["nwkit"])
        write_tree(tree, args, format="auto", quiet=True)
        tree2 = read_tree(
            tmp_outfile, format="auto", quoted_node_names=True, quiet=True
        )
        assert set(tree2.leaf_names()) == {"A", "B", "C", "D"}

    def test_write_auto_respects_explicit_input_format(
        self, tmp_nwk, tmp_outfile, monkeypatch
    ):
        path = tmp_nwk("((A:1,B:1)AB:1,(C:1,D:1)CD:1)ROOT;")
        tree = read_tree(path, format="1", quoted_node_names=True, quiet=True)
        args = make_args(outfile=tmp_outfile)
        monkeypatch.setattr(sys, "argv", ["nwkit"])
        write_tree(tree, args, format="auto", quiet=True)
        with open(tmp_outfile) as f:
            out = f.read()
        assert "AB" in out
        assert "CD" in out

    def test_write_auto_uses_tree_specific_format_after_multiple_reads(
        self, tmp_nwk, tmp_outfile, monkeypatch
    ):
        path1 = tmp_nwk("((A:1,B:1)AB:1,(C:1,D:1)CD:1)ROOT;", "tree1.nwk")
        path2 = tmp_nwk("((A:1,B:1)90:1,(C:1,D:1)80:1);", "tree2.nwk")
        tree1 = read_tree(path1, format="1", quoted_node_names=True, quiet=True)
        _ = read_tree(path2, format="auto", quoted_node_names=True, quiet=True)
        args = make_args(outfile=tmp_outfile)
        monkeypatch.setattr(sys, "argv", ["nwkit"])
        write_tree(tree1, args, format="auto", quiet=True)
        with open(tmp_outfile) as f:
            out = f.read()
        assert "AB" in out
        assert "CD" in out

    def test_write_preserves_quoted_leaf_names(self, tmp_nwk, tmp_outfile):
        path = tmp_nwk("('A,B':1,C:1);")
        tree = read_tree(path, format="1", quoted_node_names=True, quiet=True)
        args = make_args(outfile=tmp_outfile)
        write_tree(tree, args, format="1", quiet=True)
        with open(tmp_outfile) as f:
            out = f.read()
        assert "'A,B'" in out
        tree2 = read_tree(tmp_outfile, format="1", quoted_node_names=True, quiet=True)
        assert set(tree2.leaf_names()) == {"A,B", "C"}

    def test_write_auto_quotes_embedded_double_quote_for_round_trip(
        self,
        tmp_outfile,
    ):
        tree = Tree("(A:1,B:1);", parser=1)
        tree["A"].name = 'a"b'
        write_tree(
            tree,
            make_args(outfile=tmp_outfile),
            format="1",
            quiet=True,
            name_quote="auto",
        )
        with open(tmp_outfile) as handle:
            output = handle.read()
        assert "'a\"b'" in output
        round_tripped = read_tree(
            tmp_outfile,
            format="1",
            quoted_node_names=True,
            quiet=True,
        )
        assert set(round_tripped.leaf_names()) == {'a"b', "B"}

    @pytest.mark.parametrize(
        "name, style, outformat, expected",
        [
            ("#NEXUS", "auto", 0, "'#NEXUS':2;"),
            ("#nexus.cz", None, 1, "'#nexus.cz':2;"),
            ("#NeXuS-1", "auto", 3, "'#NeXuS-1':2;"),
            ("#nexus", "auto", 9, "'#nexus';"),
            ("#NEXUS", "single", 1, "'#NEXUS':2;"),
            ("#NEXUS", "double", 1, '"#NEXUS":2;'),
            ("#NEXUS2", "auto", 1, "#NEXUS2:2;"),
            ("#NEXUS_tip", "auto", 1, "#NEXUS_tip:2;"),
            ("A#NEXUS", "auto", 1, "A#NEXUS:2;"),
            ("A", "auto", 1, "A:2;"),
        ],
    )
    def test_write_single_tip_nexus_boundary(self, name, style, outformat, expected):
        tree = Tree("A:2;", parser=1)
        tree.name = name
        output = io.StringIO()
        args = make_args(outfile=output, name_quote=style)
        write_tree(tree, args, format=outformat, quiet=True)
        assert output.getvalue() == expected
        assert tree.name == name
        again = read_tree(output.getvalue(), "auto-strict", True, quiet=True)
        assert again.is_leaf and again.name == name
        assert again.dist == (None if outformat == 9 else 2)

    def test_write_single_tip_nexus_with_root_metadata(self):
        tree = read_tree("[&U]'#NeXuS':2[&&NHX:tag=kept];", "1", True, quiet=True)
        output = io.StringIO()
        write_tree(tree, make_args(outfile=output), "auto", quiet=True, props=["tag"])
        assert output.getvalue() == "'#NeXuS':2[&&NHX:nwkit_rooted=no:tag=kept];"
        again = read_tree(output.getvalue(), "auto-strict", True, quiet=True)
        assert again.name == "#NeXuS" and again.dist == 2
        assert again.props["nwkit_rooted"] == "no" and again.props["tag"] == "kept"

    def test_write_nexus_names_inside_tree_stay_bare(self):
        tree = read_tree("('#NEXUS':1,'#nexus.cz':2)'#NEXUS':3;", "1", True, quiet=True)
        output = io.StringIO()
        write_tree(tree, make_args(outfile=output), "auto", quiet=True)
        assert output.getvalue() == "(#NEXUS:1,#nexus.cz:2)#NEXUS:3;"

    def test_write_empty_tip_with_support_format(self):
        tree = read_tree("('':1,B:2)90:3;", "0", True, quiet=True)
        output = io.StringIO()
        args = make_args(outfile=output)
        write_tree(tree, args, format=0, quiet=True, name_quote="double")
        assert output.getvalue() == '("":1,"B":2)90:3;'
        assert tree.children[0].name == ""
        assert tree.support == 90

        # Other commands can use an empty string to clear a label.
        args.outfile = io.StringIO()
        write_tree(tree, args, format=0, quiet=True)
        assert args.outfile.getvalue() == "(:1,B:2)90:3;"

    def test_quoting_does_not_satisfy_required_name_with_empty_string(self, tmp_path):
        tree = read_tree("('':1,B:2)R:3;", "1", True, quiet=True)
        original = [node.props.copy() for node in tree.traverse()]
        path = tmp_path / "strict.nwk"
        path.write_text("previous output")
        with pytest.raises(AssertionError, match="--outformat 3.*missing name"):
            write_tree(
                tree, make_args(outfile=path), format=3, quiet=True, name_quote="single"
            )
        assert tree.children[0].name == ""
        assert [node.props for node in tree.traverse()] == original
        assert path.read_text() == "previous output"

    def test_write_preserves_unrelated_parser_assertion(self):
        tree = read_tree("(A:0,B:2)R:0;", "1", True, quiet=True)
        output = io.StringIO()
        failure = AssertionError("missing name in custom formatter")

        def fail(value):
            raise failure

        parser = dict(util_mod.PARSERS[3])
        name, dist = parser["leaf"]
        parser["leaf"] = [dict(name, write=fail), dist]
        with pytest.raises(AssertionError) as exc:
            write_tree(tree, make_args(outfile=output), 3, quiet=True, parser=parser)
        assert exc.value is failure
        assert output.getvalue() == ""
        write_tree(tree, make_args(outfile=output), 3, quiet=True)
        assert output.getvalue() == "(A:0,B:2)R:0;"

    def test_write_preserves_numeric_internal_names_with_quotes(
        self, tmp_nwk, tmp_outfile
    ):
        path = tmp_nwk("((A:1,B:1)'42':1,C:1)'99':1;")
        tree = read_tree(path, format="auto", quoted_node_names=True, quiet=True)
        args = make_args(outfile=tmp_outfile)
        write_tree(tree, args, format="1", quiet=True)
        with open(tmp_outfile) as f:
            out = f.read()
        assert "'42'" in out
        assert "'99'" in out
        tree2 = read_tree(
            tmp_outfile, format="auto", quoted_node_names=True, quiet=True
        )
        assert tree2.name == "99"
        child_names = {str(child.name or "") for child in tree2.children}
        assert "42" in child_names

    def test_write_does_not_replace_placeholder_like_property_values(self, tmp_outfile):
        tree = Tree("(A:1,B:1);", parser=1)
        marker = "NODENAME_PLACEHOLDER0000000000"
        tree["A"].props["tag"] = marker
        args = make_args(outfile=tmp_outfile)
        write_tree(tree, args, format="1", quiet=True, props=["tag"])
        output = read_tree(tmp_outfile, format="1", quoted_node_names=True, quiet=True)
        assert output["A"].props["tag"] == marker

    def test_write_leaves_unknown_placeholder_like_values_unchanged(self, tmp_outfile):
        tree = Tree("(A:1,B:1);", parser=1)
        marker = "NODENAME_PLACEHOLDER9999999999"
        tree["A"].props["tag"] = marker
        args = make_args(outfile=tmp_outfile)
        write_tree(tree, args, format="1", quiet=True, props=["tag"])
        with open(tmp_outfile) as handle:
            assert marker in handle.read()

    def test_write_restores_tree_when_name_serialization_fails(
        self,
        tmp_nwk,
        tmp_outfile,
        monkeypatch,
    ):
        tree = read_tree(
            tmp_nwk("((A:1,B:1)AB:1,C:1)ROOT;"),
            format="1",
            quoted_node_names=True,
            quiet=True,
        )
        original_values = [(node, node.name, node.support) for node in tree.traverse()]
        original_serializer = util_mod._serialize_newick_node_name
        calls = 0

        def fail_on_third_name(*args, **kwargs):
            nonlocal calls
            calls += 1
            if calls == 3:
                raise ValueError("injected name serialization failure")
            return original_serializer(*args, **kwargs)

        monkeypatch.setattr(
            util_mod,
            "_serialize_newick_node_name",
            fail_on_third_name,
        )

        with pytest.raises(ValueError, match="injected name serialization failure"):
            write_tree(tree, make_args(outfile=tmp_outfile), format="1", quiet=True)

        assert calls == 3
        assert [
            (node, node.name, node.support) for node in tree.traverse()
        ] == original_values
        assert not os.path.exists(tmp_outfile)

    @pytest.mark.parametrize(
        "attribute,value,error_match",
        [
            ("dist", float("inf"), "branch lengths must be finite"),
            ("support", float("nan"), "support values must be finite"),
        ],
    )
    def test_write_rejects_non_finite_tree_values_before_opening_output(
        self,
        tmp_outfile,
        attribute,
        value,
        error_match,
    ):
        tree = Tree("((A:1,B:1):1,C:1);", parser=1)
        target_node = (
            tree["A"] if attribute == "dist" else tree.common_ancestor(["A", "B"])
        )
        setattr(target_node, attribute, value)
        with open(tmp_outfile, "w") as handle:
            handle.write("existing output")

        with pytest.raises(ValueError, match=error_match):
            write_tree(tree, make_args(outfile=tmp_outfile), format="1", quiet=True)

        with open(tmp_outfile) as handle:
            assert handle.read() == "existing output"

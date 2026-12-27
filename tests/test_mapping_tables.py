import io

import pytest

from nwkit.cli import main
from nwkit.image import read_name_tsv as read_image_names
from nwkit.rename import read_name_tsv as read_rename_names
from nwkit.species_parser import ParsedSpecies, read_species_map_tsv

READERS = [
    (
        read_species_map_tsv,
        "leaf_name",
        "species_label",
        ParsedSpecies("Mapped_species"),
    ),
    (read_image_names, "leaf_name", "species_name", "Mapped species"),
    (read_rename_names, "old_name", "new_name", "Mapped_species"),
]


@pytest.mark.parametrize("reader,key,value,expected", READERS)
@pytest.mark.parametrize("source", ["file", "stdin"])
@pytest.mark.parametrize("malformation", ["duplicate", "empty", "extra", "short"])
def test_mapping_tables_reject_ambiguous_structure(
    reader, key, value, expected, source, malformation, tmp_path, monkeypatch
):
    header = [key, value, "note"]
    row = ["A", "Mapped_species", "annotation"]
    if malformation == "duplicate":
        header[2] = value
    elif malformation == "empty":
        header[2] = " "
    elif malformation == "extra":
        row.append("unexpected")
    else:
        row.pop()
    text = "\t".join(header) + "\n" + "\t".join(row) + "\n"
    stream = io.StringIO(text)
    if source == "stdin":
        monkeypatch.setattr("sys.stdin", stream)
        path = "-"
    else:
        path = tmp_path / "mapping.tsv"
        path.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError, match="headers|number of fields"):
        reader(path)
    assert not stream.closed


@pytest.mark.parametrize("reader,key,value,expected", READERS)
@pytest.mark.parametrize("encoding", ["utf-8", "utf-8-sig"])
def test_mapping_files_accept_utf8_and_preserve_literal_keys(
    reader, key, value, expected, encoding, tmp_path
):
    path = tmp_path / "mapping.tsv"
    labels = ["001", "NA", " sample ", "caf\u00e9"]
    path.write_text(
        f"{key}\t{value}\tnote\n"
        + "".join(f"{label}\tMapped_species\t\n" for label in labels),
        encoding=encoding,
    )
    assert reader(path) == dict.fromkeys(labels, expected)


@pytest.mark.parametrize(
    "command, option, prefix, value",
    [
        ("rename", "--name-tsv", "old", "new_name"),
        ("info", "--species-map-tsv", "leaf", "species_label"),
    ],
)
@pytest.mark.parametrize("source", ["file", "stdin"])
@pytest.mark.parametrize(
    "table",
    [
        '"{prefix}"_name\t{value}\nA\tAlpha\n',
        '{key}\t"{value}',
        '{key}\t{value}\t"note"x\nA\tAlpha\tok\n',
        '{key}\t{value}\t"note',
        '{key}\t{value}\n"A"x\tAlpha\n',
        '{key}\t{value}\nA\t"Alpha"x\n',
        '{key}\t{value}\nA\t"Alpha',
        '{key}\t{value}\tnote\nA\tAlpha\t"ok" \n',
        '{key}\t{value}\tnote\nA\tAlpha\t"open\nB\tBeta\tok\n',
    ],
)
def test_malformed_mapping_quotes_preserve_output(
    tmp_path, monkeypatch, capsys, command, option, prefix, value, source, table
):
    text = table.format(prefix=prefix, key=f"{prefix}_name", value=value)
    if source == "stdin":
        stream = io.StringIO("\ufeff" + text)
        monkeypatch.setattr("sys.stdin", stream)
        path = "-"
    else:
        path = tmp_path / "mapping.tsv"
        path.write_text(text, encoding="utf-8")
    output = tmp_path / "result"
    output.write_bytes(b"previous\n")
    with pytest.raises(ValueError, match=rf"{option}.*quot"):
        main([command, "-i", "(A:1,Ax:1,B:1);", option, str(path), "-o", str(output)])
    assert output.read_bytes() == b"previous\n"
    assert capsys.readouterr().out == ""
    if source == "stdin":
        assert not stream.closed


@pytest.mark.parametrize(
    "reader, header, expected",
    [
        (read_rename_names, '"old_name"\tnew_name', 'One\tTwo\n"Three"'),
        (
            read_species_map_tsv,
            '"leaf_name"\tspecies_label',
            ParsedSpecies('One_Two_"Three"'),
        ),
        (read_image_names, '"leaf_name"\tspecies_name', 'One Two "Three"'),
    ],
)
@pytest.mark.parametrize("source", ["file", "stdin"])
def test_mapping_bom_preserves_quoted_fields_and_literal_quotes(
    tmp_path, monkeypatch, reader, header, expected, source
):
    text = (
        f"\ufeff{header}\tnote\n\n"
        '" A\tB\n\nC""D "\t"One\tTwo\n""Three"""\t\n'
        '\nA"B\t"One\tTwo\n""Three"""\t"line\nbreak"'
    )
    if source == "stdin":
        stream = io.StringIO(text)
        monkeypatch.setattr("sys.stdin", stream)
        path = "-"
    else:
        path = tmp_path / "mapping.tsv"
        path.write_text(text, encoding="utf-8", newline="")
    assert reader(path) == {' A\tB\n\nC"D ': expected, 'A"B': expected}
    if source == "stdin":
        assert not stream.closed


@pytest.mark.parametrize(
    "reader, header",
    [
        (read_rename_names, "old_name\tnew_name"),
        (read_species_map_tsv, "leaf_name\tspecies_label"),
        (read_image_names, "leaf_name\tspecies_name"),
    ],
)
@pytest.mark.parametrize("record", ["   ", "\t", '""'])
def test_mapping_whitespace_records_are_not_blank_lines(
    monkeypatch, reader, header, record
):
    monkeypatch.setattr("sys.stdin", io.StringIO(f"{header}\nA\tAlpha\n{record}\n"))
    with pytest.raises(ValueError, match="number of fields|empty"):
        reader("-")

from io import StringIO

import pytest

from nwkit.consensus import _read_weight_table
from nwkit.provenance import _table_input_summary
from nwkit.table2nwk import _table_rows
from nwkit.tsv_records import _decode_tsv_fields, _raw_tsv_records


def test_only_unquoted_space_only_and_empty_lines_are_blank():
    text = '\r\n  \n""\r" "\r\n\t\n  \t  \r\n \nlast\t'
    assert list(_raw_tsv_records(text)) == [
        (3, ['""']),
        (4, ['" "']),
        (5, ["", ""]),
        (6, ["  ", "  "]),
        (8, ["last", ""]),
    ]


def test_multiline_tokens_keep_original_line_endings_and_last_physical_line():
    first = '"a\r\n\r  \nb"'
    second = '"c\td\r\n""e""\0"'
    rows = _raw_tsv_records(f"{first}\t{second}\r\nnext")
    line, fields = next(rows)
    assert (line, fields) == (5, [first, second])
    assert _decode_tsv_fields(fields) == ["a\r\n\r  \nb", 'c\td\r\n"e"\0']
    assert list(rows) == [(6, ["next"])]


def test_doubled_quotes_are_decoded_only_inside_quoted_fields():
    text = 'a""b\t "literal"\t"a""b"\t""""\t""'
    [(line, fields)] = _raw_tsv_records(text)
    assert (line, fields) == (1, text.split("\t"))
    assert _decode_tsv_fields(fields) == ['a""b', ' "literal"', 'a"b', '"', ""]


@pytest.mark.parametrize(
    "invalid",
    ['"', '"""', '"end""', '"a" ', '"1"0', '"x"""tail', '"x"\0', '"a\nb"extra\n'],
)
def test_malformed_field_reports_its_start_line_after_complete_records(invalid):
    rows = _raw_tsv_records('ok\r\n  \r"one\r\ntwo\rthree\nfour"\t' + invalid)
    assert next(rows) == (1, ["ok"])
    with pytest.raises(ValueError, match=r"^TSV is malformed at line 6\.$"):
        next(rows)


def test_long_fields_preserve_nuls_and_escaped_quotes():
    value = "x" * 150_000 + "\0"
    [(line, fields)] = _raw_tsv_records(f'{value}\t"{value}""end"')
    assert line == 1
    assert _decode_tsv_fields(fields) == [value, value + '"end']


def test_readers_report_physical_lines_or_logical_records_and_audit_keeps_prefix():
    text = '  \r\nweight\t"no""te"\n1\t"a\r\nb"\r\n\n2\t"unfinished\n'
    with pytest.raises(ValueError, match=r"^--weight-tsv is malformed at line 6\.$"):
        _read_weight_table(StringIO(text))
    with pytest.raises(
        ValueError, match=r"^TSV record 3 contains a malformed quoted field\.$"
    ):
        list(_table_rows(text))
    summary = {"kind": "table", "columns": ["weight", 'no"te'], "row_count": 1}
    assert _table_input_summary(text, "table2nwk", False) == summary
    assert _table_input_summary(text + 'end"', "table2nwk", True) == {
        **summary,
        "truncated": True,
    }

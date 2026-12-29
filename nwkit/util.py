import copy
import errno
import gzip
import hashlib
import math
import os
import pickle
import re
import secrets
import shutil
import sqlite3
import stat
import subprocess
import sys
import tarfile
import tempfile
import time
from collections import Counter, defaultdict
from collections.abc import Set
from contextlib import contextmanager, suppress
from io import StringIO
from typing import Any
from urllib.parse import quote, urljoin, urlparse

import ete4
from ete4 import Tree
from ete4.parser.newick import PARSERS
from ete4.parser.newick import loads as load_newick

from nwkit import __version__
from nwkit.conventions import (
    _IN_PLACE_TREE_COMMANDS,
    DEFAULT_TABLE_MISSING_VALUES,
    INPUT_PATH_ARGUMENTS,
    uses_primary_infile,
)
from nwkit.fasta import open_fasta_text, parse_fasta, write_fasta
from nwkit.file_paths import (
    normalized_missing_path_key as normalized_missing_path_key,
)
from nwkit.file_paths import (
    paths_identify_same_file as paths_identify_same_file,
)
from nwkit.file_paths import (
    validate_distinct_output_paths as validate_distinct_output_paths,
)
from nwkit.file_paths import (
    validate_outputs_do_not_replace_inputs as validate_outputs_do_not_replace_inputs,
)
from nwkit.output_transaction import has_gzip_suffix, write_tree_text
from nwkit.rooting_state import (
    ROOTED_PROP,
    ROOTING_INPUT_OPTIONS,
    ROOTING_PROPERTIES,
    apply_input_rooting,
    extract_rooting_token,
    get_rooting_info,
    inherit_subtree_rooting,
    rooting_output_options,
    rooting_output_policy,
    set_rooting_info,
)
from nwkit.rooting_state import is_rooted as is_rooted
from nwkit.species_parser import (
    extract_parsed_species,
    get_species_parser,
)

NUMERIC_NODE_NAME_PATTERN = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?")
_INTERNAL_LABEL_SCAN = re.compile(r"""['"\[)]""")
UNQUOTED_NODE_NAME_PATTERN = re.compile(r"""^[^\s\(\)\[\]'":;,]+$""")
TREE_FORMAT_PROP = "_nwkit_parser_format"
MISSING_SUPPORT_VALUE = -999999.0
DOWNLOAD_LOCK_POLL_SECONDS = 1
DOWNLOAD_LOCK_TIMEOUT_SECONDS = 3600
LOCK_METADATA_GRACE_SECONDS = 2
ETE_TAXDUMP_URL = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"
ETE_TAXDUMP_MAX_BYTES = 512 * 1024 * 1024
ETE_CHECKSUM_MAX_BYTES = 4096
ETE_DOWNLOAD_MAX_REDIRECTS = 5
ETE_DOWNLOAD_HEADERS = {
    "Accept": "*/*",
    "User-Agent": "nwkit/{} (+https://github.com/kfuku52/nwkit)".format(__version__),
}
ETE_TAXONOMY_DEFAULT_MAX_AGE_DAYS = 30.0

_PAML_TREEFILE_HEADER_PATTERN = re.compile(r"^\s*\d+\s+\d+\s*$")
COMMON_ETE_CACHE_DIRS = (
    os.path.join(os.path.expanduser("~"), ".local", "share", "ete"),
    os.path.join(os.path.expanduser("~"), ".etetoolkit"),
)
_IMMUTABLE_TREE_PROP_TYPES = frozenset(
    {str, int, float, bool, bytes, complex, type(None)}
)


def copy_tree_iteratively(tree, *, inherit_rooting=True):
    """Return a topology-and-properties copy without recursing over the tree."""
    copied_values: dict[int, Any] = {}

    def copy_node(source):
        target = Tree()
        target.props.clear()
        props = source.props
        # Once a compound value needs copying, keep its memo for later nodes.
        if (
            not copied_values
            and type(props) is dict
            and all(
                type(key) is str and type(value) in _IMMUTABLE_TREE_PROP_TYPES
                for key, value in props.items()
            )
        ):
            target.props.update(props)
        else:
            target.props.update(copy.deepcopy(props, copied_values))
        return target

    copied_root = copy_node(tree)
    stack = [(tree, copied_root)]
    while stack:
        source_parent, target_parent = stack.pop()
        child_pairs = []
        for source_child in source_parent.get_children():
            target_child = copy_node(source_child)
            target_parent.add_child(target_child)
            child_pairs.append((source_child, target_child))
        stack.extend(reversed(child_pairs))
    if inherit_rooting:
        return inherit_subtree_rooting(tree, copied_root)
    return copied_root


def _has_gzip_input_suffix(path):
    # isfile() and open() also accept integer descriptors, which have no suffix.
    return isinstance(path, (str, bytes, os.PathLike)) and has_gzip_suffix(path)


def _open_input_file(path, *, compressed):
    if compressed:
        return gzip.open(path, "rt", encoding="utf-8-sig")
    return open(path, encoding="utf-8-sig")


class DecodedNewick(str):
    """Literal tree content passed through a filename-or-text argument.

    Ensemble and streaming consumers pass individual strings back to read_tree,
    sometimes in another process. Keep the distinction from a filename there
    without changing file precedence for ordinary string arguments.
    """

    def __str__(self):
        return self

    def strip(self, chars=None):
        return DecodedNewick(super().strip(chars))


def read_input_text(infile, *, tree=False):
    """Read UTF-8 text or stdin, opting into suffix-based gzip for tree files."""
    if isinstance(infile, DecodedNewick):
        return infile
    if infile == "-":
        return sys.stdin.read().removeprefix("\ufeff")
    if os.path.isfile(infile):
        compressed = tree and _has_gzip_input_suffix(infile)
        with _open_input_file(infile, compressed=compressed) as handle:
            text = handle.read()
        return DecodedNewick(text) if compressed else text
    return str(infile)


def _convert_paml_figtree_intervals(text):
    """Normalize annotations through the same quote-aware syntax as convert."""
    from nwkit.tree_formats import transform_annotations

    return transform_annotations(str(text), parser=True)


def normalize_phylogenetic_tree_text(tree_text, collection=False):
    """Normalize PAML tree containers while leaving ordinary Newick unchanged.

    Accepted PAML variants are the ``nTips nTrees`` treefile header, the
    NEXUS ``FigTree.tre`` emitted by MCMCtree, and the species-tree block in
    MCMCtree's main text output.  FigTree age intervals become ordinary NHX
    properties, so downstream NWKIT commands do not need PAML-specific parsers.
    """

    from nwkit.tree_formats import (
        detect_container,
        read_container,
        select_mcmctree_tree,
    )

    text = str(tree_text).strip()
    if text == "":
        return text
    source = detect_container(text)
    if source == "mcmctree-output":
        _, statements = read_container(text, source)
        text = select_mcmctree_tree(statements)
    elif source == "figtree":
        _, statements = read_container(text, source)
        text = "\n".join(statements if collection else statements[:1])
    else:
        lines = text.splitlines()
        first_content_index = next(
            (index for index, line in enumerate(lines) if line.strip()),
            None,
        )
        if first_content_index is not None and _PAML_TREEFILE_HEADER_PATTERN.fullmatch(
            lines[first_content_index]
        ):
            header_fields = lines[first_content_index].split()
            expected_tree_count = int(header_fields[1])
            del lines[first_content_index]
            if expected_tree_count < 1:
                raise ValueError("PAML treefile header must declare at least one tree.")
            body = "\n".join(
                line for line in lines if not line.lstrip().startswith("//")
            ).strip()
            trees = split_newick_stream(body)
            if len(trees) < expected_tree_count:
                raise ValueError(
                    "PAML treefile header declares {} tree(s), but only {} were found.".format(
                        expected_tree_count,
                        len(trees),
                    )
                )
            text = "\n".join(trees[:expected_tree_count] if collection else trees[:1])
    normalized = _convert_paml_figtree_intervals(text)
    return (
        DecodedNewick(normalized)
        if isinstance(tree_text, DecodedNewick)
        else normalized
    )


def read_tsv_frame(text, *, dtype, option_name, allow_unnamed_duplicates=False):
    """Validate literal headers and row widths before accepting a TSV table."""
    import pandas as pd

    # Older pandas C parsers silently truncate a label at a NUL byte.
    engine = "python" if "\0" in text else "c"

    def read(source, **kwargs):
        try:
            return pd.read_csv(
                source,
                sep="\t",
                keep_default_na=False,
                # With False, pandas 2's Python engine drops excess fields.
                index_col=None if engine == "python" else False,
                engine=engine,
                **kwargs,
            )
        except pd.errors.ParserError as exc:
            if "fields in line" in str(exc):
                raise ValueError(
                    f"{option_name} contains more fields than column headers. {exc}"
                ) from exc
            raise ValueError(f"{option_name} is not a valid TSV table.") from exc

    with StringIO(text.removeprefix("\ufeff")) as source:
        # Reading the header as data preserves duplicates and fixes the width
        # before pandas can interpret a wider first record as an implicit index
        # or drop its last field. The full read checks subsequent records.
        header = read(source, header=None, nrows=2, dtype=str).iloc[0]
        duplicates = sorted(
            name
            for name, count in Counter(header).items()
            if count > 1 and (name or not allow_unnamed_duplicates)
        )
        if duplicates:
            raise ValueError(
                f"{option_name} contains duplicated column header(s): {', '.join(duplicates)}."
            )
        source.seek(0)
        frame = read(source, dtype=dtype)
        # The Python engine can use a short first row as index names for
        # a wider second row, even when the index values are 0, 1, ...
        if engine == "python" and frame.index.names != [None]:
            raise ValueError(f"{option_name} contains more fields than column headers.")
        return frame


def read_tsv_preserving_leaf_name(path, *, preserve_columns=()):
    return read_tsv_frame(
        read_input_text(path),
        dtype=dict.fromkeys(("leaf_name", *preserve_columns), str),
        option_name="TSV input",
        allow_unnamed_duplicates=True,
    )


def parse_table_missing_values(value=None):
    if value is None:
        return set(DEFAULT_TABLE_MISSING_VALUES)
    return {item.strip() for item in str(value).split(",")}


def is_missing_table_value(value, missing_values=None):
    if value is None:
        return True
    try:
        if bool(value != value):
            return True
    except (TypeError, ValueError):
        if type(value).__name__ in {"NAType", "NaTType"}:
            return True
    markers = (
        parse_table_missing_values(missing_values)
        if not isinstance(missing_values, set)
        else missing_values
    )
    return str(value).strip() in markers


def read_tip_table(
    path,
    option_name="--trait",
    tree_leaf_names=None,
    required_columns=(),
    unmatched="warn",
    missing_values=None,
    duplicate_leaf_names="error",
    *,
    preserve_columns=(),
):
    import pandas as pd

    dataframe = read_tsv_preserving_leaf_name(path, preserve_columns=preserve_columns)
    if "leaf_name" not in dataframe.columns:
        raise ValueError("Column 'leaf_name' is required in '{}'.".format(option_name))
    missing_columns = [
        column for column in required_columns if column not in dataframe.columns
    ]
    if missing_columns:
        raise ValueError(
            "Missing required column(s) in '{}': {}".format(
                option_name, ", ".join(missing_columns)
            )
        )
    leaf_names = [str(leaf_name) for leaf_name in dataframe["leaf_name"].tolist()]
    dataframe["leaf_name"] = leaf_names
    if any(leaf_name.strip() == "" for leaf_name in leaf_names):
        raise ValueError(
            "Column 'leaf_name' in '{}' must not contain empty values.".format(
                option_name
            )
        )
    duplicated = (
        dataframe.loc[dataframe["leaf_name"].duplicated(keep=False), "leaf_name"]
        .unique()
        .tolist()
    )
    if duplicate_leaf_names not in ("allow", "error", "first"):
        raise ValueError(
            "Unsupported duplicate leaf-name policy: {}".format(duplicate_leaf_names)
        )
    if duplicated and duplicate_leaf_names == "error":
        raise ValueError(
            "Duplicated 'leaf_name' entries in '{}': {}".format(
                option_name,
                ", ".join(sorted(str(name) for name in duplicated)),
            )
        )
    if duplicated and duplicate_leaf_names == "first":
        dataframe = dataframe.drop_duplicates(subset="leaf_name", keep="first").copy()
    table_only = list()
    tree_only = list()
    if tree_leaf_names is not None:
        tree_leaf_names = [str(name) for name in tree_leaf_names]
        tree_leaf_set = set(tree_leaf_names)
        table_leaf_set = set(leaf_names)
        table_only = sorted(table_leaf_set - tree_leaf_set)
        tree_only = sorted(tree_leaf_set - table_leaf_set)
        if unmatched not in ("warn", "error", "ignore"):
            raise ValueError("Unsupported '--unmatched' policy: {}".format(unmatched))
        if unmatched == "error" and (table_only or tree_only):
            raise ValueError(
                "{} and tree tips differ (table-only={}; tree-only={}).".format(
                    option_name,
                    ",".join(table_only),
                    ",".join(tree_only),
                )
            )
        if unmatched == "warn":
            if table_only:
                sys.stderr.write(
                    "Rows in {} not found in tree: {}\n".format(
                        option_name, " ".join(table_only)
                    )
                )
            if tree_only:
                sys.stderr.write(
                    "Tree tips not found in {}: {}\n".format(
                        option_name, " ".join(tree_only)
                    )
                )
    markers = parse_table_missing_values(missing_values)
    default_markers = markers == set(DEFAULT_TABLE_MISSING_VALUES)
    for column in dataframe.columns:
        if column == "leaf_name":
            continue
        values = dataframe[column]
        # A populated numeric column cannot match any default text marker.
        if (
            default_markers
            and pd.api.types.is_numeric_dtype(values)
            and not values.hasnans
        ):
            continue
        dataframe[column] = [
            pd.NA if is_missing_table_value(value, markers) else value
            for value in values.tolist()
        ]
    return dataframe, table_only, tree_only


def count_set_bits(value):
    return int(value).bit_count()


def get_process_pool_context():
    import multiprocessing

    try:
        return multiprocessing.get_context("forkserver")
    except ValueError:
        return None


def validate_threads(threads):
    try:
        threads = int(threads)
    except (TypeError, ValueError) as exc:
        raise ValueError("'--threads' must be an integer.") from exc
    if threads <= 0:
        raise ValueError("'--threads' must be positive.")
    return threads


def warn_cleanup_failure(resource_label, exc):
    sys.stderr.write("Warning: failed to clean up {}: {}\n".format(resource_label, exc))


def resolve_download_dir(args=None):
    raw_dir = getattr(args, "download_dir", "auto") if args is not None else "auto"
    if raw_dir is None:
        return None
    normalized = str(raw_dir).strip()
    if normalized.lower() in ["", "auto"]:
        return None
    if normalized.lower() == "inferred":
        outfile = getattr(args, "outfile", "-") if args is not None else "-"
        if outfile not in ["", None, "-"]:
            inferred_base = os.path.dirname(os.path.realpath(outfile))
        else:
            raw_out_dir = getattr(args, "out_dir", None) if args is not None else None
            inferred_base = os.path.realpath(
                raw_out_dir if raw_out_dir not in ["", None] else os.getcwd()
            )
        return os.path.join(inferred_base, "downloads")
    return os.path.realpath(normalized)


def resolve_ete_data_dir(args=None):
    download_dir = resolve_download_dir(args)
    if download_dir is None:
        return None
    return os.path.join(download_dir, "ete4")


def _find_existing_ete_taxonomy_assets(exclude_dbfile=None):
    excluded_realpath = os.path.realpath(exclude_dbfile) if exclude_dbfile else None
    for cache_dir in COMMON_ETE_CACHE_DIRS:
        dbfile = os.path.join(cache_dir, "taxa.sqlite")
        if not os.path.isfile(dbfile):
            continue
        if not _validate_ete_taxonomy_db(
            dbfile, require_traverse=True, full_check=True
        ):
            continue
        if (
            excluded_realpath is not None
            and os.path.realpath(dbfile) == excluded_realpath
        ):
            continue
        assets = {"dbfile": dbfile, "validated": True}
        traverse_file = dbfile + ".traverse.pkl"
        taxdump_file = os.path.join(cache_dir, "taxdump.tar.gz")
        if os.path.isfile(traverse_file):
            assets["traverse_file"] = traverse_file
        if os.path.isfile(taxdump_file):
            assets["taxdump_file"] = taxdump_file
        return assets
    return None


def _seed_ete_taxonomy_assets(target_dbfile, source_assets):
    target_dir = os.path.dirname(target_dbfile)
    os.makedirs(target_dir, exist_ok=True)
    source_traverse_file = source_assets.get("traverse_file")
    if source_traverse_file is not None:
        _atomic_copy_file(source_traverse_file, target_dbfile + ".traverse.pkl")
    source_taxdump_file = source_assets.get("taxdump_file")
    if source_taxdump_file is not None:
        if _validate_ete_taxdump(source_taxdump_file):
            _atomic_copy_file(
                source_taxdump_file, os.path.join(target_dir, "taxdump.tar.gz")
            )
    _atomic_copy_sqlite(source_assets["dbfile"], target_dbfile)


def _quoted_node_name_flags(newick_text):
    """Return quoted leaf/internal flags without treating comment text as names."""
    text = str(newick_text)
    has_quoted_leaf_name = False
    has_quoted_internal_name = False
    expected_name_kind: str | None = "leaf"
    comment_depth = 0
    i = 0
    while i < len(text):
        char = text[i]
        if comment_depth > 0:
            if char == "[":
                comment_depth += 1
            elif char == "]":
                comment_depth -= 1
            i += 1
            continue
        if char == "[":
            comment_depth = 1
            i += 1
            continue
        if char.isspace():
            i += 1
            continue
        if char == "(":
            expected_name_kind = "leaf"
            i += 1
            continue
        if char == ",":
            expected_name_kind = "leaf"
            i += 1
            continue
        if char == ")":
            expected_name_kind = "internal"
            i += 1
            continue
        if char in ("'", '"'):
            if expected_name_kind == "leaf":
                has_quoted_leaf_name = True
            elif expected_name_kind == "internal":
                has_quoted_internal_name = True
            expected_name_kind = None
            quote_char = char
            i += 1
            while i < len(text):
                char = text[i]
                if char == quote_char:
                    if i + 1 < len(text) and text[i + 1] == quote_char:
                        i += 2
                        continue
                    i += 1
                    break
                i += 1
            continue
        if char in (":", ";"):
            expected_name_kind = None
            i += 1
            continue
        if expected_name_kind is not None:
            expected_name_kind = None
        i += 1
    return has_quoted_leaf_name, has_quoted_internal_name


def _contains_quoted_node_names(newick_text):
    has_quoted_leaf_name, has_quoted_internal_name = _quoted_node_name_flags(
        newick_text
    )
    return has_quoted_leaf_name or has_quoted_internal_name


def _contains_quoted_internal_node_names(newick_text):
    _, has_quoted_internal_name = _quoted_node_name_flags(newick_text)
    return has_quoted_internal_name


def _internal_node_label_kinds(newick_text):
    """Return flags for quoted, numeric, and other internal labels."""
    text = str(newick_text)
    has_quoted = False
    has_numeric = False
    has_other = False
    i = 0
    while (match := _INTERNAL_LABEL_SCAN.search(text, i)) is not None:
        i = match.start()
        char = text[i]
        if char in ("'", '"'):
            quote_char = char
            i += 1
            while i < len(text):
                if text[i] == quote_char:
                    if i + 1 < len(text) and text[i + 1] == quote_char:
                        i += 2
                        continue
                    i += 1
                    break
                i += 1
            continue
        if char == "[":
            depth = 1
            i += 1
            while i < len(text) and depth > 0:
                if text[i] == "[":
                    depth += 1
                elif text[i] == "]":
                    depth -= 1
                i += 1
            continue
        j = i + 1
        while True:
            while j < len(text) and text[j].isspace():
                j += 1
            if j >= len(text) or text[j] != "[":
                break
            depth = 1
            j += 1
            while j < len(text) and depth > 0:
                if text[j] == "[":
                    depth += 1
                elif text[j] == "]":
                    depth -= 1
                j += 1
        if j >= len(text) or text[j] in ":,);":
            i += 1
            continue
        if text[j] in ("'", '"'):
            has_quoted = True
            i += 1
            continue
        end = j
        while (
            end < len(text) and not text[end].isspace() and text[end] not in ":,();[]"
        ):
            end += 1
        label = text[j:end]
        if label:
            if _is_numeric_node_name(label):
                has_numeric = True
            else:
                has_other = True
        i += 1
    return has_quoted, has_numeric, has_other


def _is_numeric_node_name(name):
    if name in (None, ""):
        return False
    return NUMERIC_NODE_NAME_PATTERN.fullmatch(str(name).strip()) is not None


def _should_quote_node_name(name, is_internal=False):
    if name in (None, ""):
        return False
    name_text = str(name)
    if UNQUOTED_NODE_NAME_PATTERN.fullmatch(name_text) is None:
        return True
    if is_internal and _is_numeric_node_name(name_text):
        return True
    return False


def _serialize_newick_node_name(name, is_internal=False, quote_style="auto"):
    name_text = str(name)
    if quote_style == "single" or (quote_style == "none" and name_text == ""):
        return "'{}'".format(name_text.replace("'", "''"))
    if quote_style == "double":
        return '"{}"'.format(name_text.replace('"', '""'))
    if quote_style not in ("auto", "none", None):
        raise ValueError("Unsupported node-name quote style: {}".format(quote_style))
    if _should_quote_node_name(name_text, is_internal=is_internal):
        return "'{}'".format(name_text.replace("'", "''"))
    return name_text


def _compile_node_placeholder_pattern(placeholder_prefix):
    return re.compile(re.escape(placeholder_prefix) + r"\d{10}")


def _is_missing_support_value(support):
    if support is None:
        return False
    try:
        return abs(float(support) - MISSING_SUPPORT_VALUE) < 10**-9
    except (TypeError, ValueError):
        return False


def _auto_format_ambiguity_message():
    return (
        "Ambiguous tree format: unquoted numeric internal labels can be interpreted as "
        "support values (format 0) or internal node names (format 1). "
        "Use --format 0, --format 1, or quote internal node names to disambiguate."
    )


def _unsupported_tree_format(value, option):
    modes = "auto, auto-strict," if option == "--format" else "auto"
    numbers = sorted(key for key in PARSERS if isinstance(key, int))
    choices = ", ".join(map(str, numbers))
    return ValueError(
        f"Unsupported {option} value {value!r}. "
        f"Use {modes} or an ETE parser number ({choices})."
    )


def _tree_format_number(value, option):
    try:
        return int(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise _unsupported_tree_format(value, option) from exc


def _explicit_tree_format(value, option):
    number = _tree_format_number(value, option)
    if number not in PARSERS:
        raise _unsupported_tree_format(value, option)
    return number


def _newick_parser(text):
    # ETE's Tree constructor can open a filename even after normalization.
    # Keep that behavior for plain inputs, but never dereference decoded data.
    return load_newick if isinstance(text, DecodedNewick) else Tree


def _read_tree_auto(infile, parse):
    quoted_internal_names, numeric_internal_names, other_internal_names = (
        _internal_node_label_kinds(infile)
    )
    preferred_formats = (
        (1, 0) if quoted_internal_names or other_internal_names else (0, 1)
    )
    for candidate_format in preferred_formats:
        try:
            tree = parse(infile, parser=candidate_format)
        except Exception:
            continue
        ambiguity_message = (
            _auto_format_ambiguity_message()
            if candidate_format == 0 and numeric_internal_names
            else None
        )
        return candidate_format, tree, ambiguity_message
    for candidate_format in [2, 3, 4, 5, 6, 7, 8, 9, 100]:
        try:
            return candidate_format, parse(infile, parser=candidate_format), None
        except Exception:
            pass
    raise Exception("Failed to parse the input tree.")


def _assert_lock_path_is_regular_file(lock_path, lock_label="Lock"):
    try:
        lock_stat = os.lstat(lock_path)
    except FileNotFoundError:
        return
    if not stat.S_ISREG(lock_stat.st_mode):
        raise IsADirectoryError(
            "{} path exists but is not a file: {}".format(lock_label, lock_path)
        )


def _lock_record_matches(lock_path, created, expected):
    try:
        current = os.lstat(lock_path)
        if not stat.S_ISREG(current.st_mode) or not os.path.samestat(current, created):
            return False
        flags = os.O_RDONLY | getattr(os, "O_BINARY", 0)
        flags |= getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
        fd = os.open(lock_path, flags)
        try:
            if not os.path.samestat(os.fstat(fd), created):
                return False
            if os.read(fd, len(expected) + 1) != expected:
                return False
        finally:
            os.close(fd)
        after = os.lstat(lock_path)
        return (
            os.path.samestat(after, created)
            and after.st_size == len(expected)
            and after.st_mtime_ns == current.st_mtime_ns
        )
    except FileNotFoundError:
        return False


def _remove_failed_lock(lock_path, created, expected):
    def unlink_if_unchanged():
        if _lock_record_matches(lock_path, created, expected):
            os.remove(lock_path)

    try:
        _retry_lock_removal(unlink_if_unchanged)
    except OSError as exc:
        # Keep the original initialization error visible to the caller.
        sys.stderr.write(f"Warning: failed to clean up lock {lock_path}: {exc}\n")


def _try_create_lock_file(lock_path):
    _assert_lock_path_is_regular_file(lock_path)
    flags = os.O_CREAT | os.O_EXCL | os.O_WRONLY | getattr(os, "O_BINARY", 0)
    if hasattr(os, "O_NOFOLLOW"):
        flags |= os.O_NOFOLLOW
    try:
        fd = os.open(lock_path, flags, 0o600)
    except FileExistsError:
        return None
    created = None
    record = b""
    written = 0
    try:
        try:
            created = os.fstat(fd)
            token = secrets.token_hex(16)
            record = "{} {}\n".format(os.getpid(), token).encode("ascii")
            while written < len(record):
                count = os.write(fd, record[written:])
                if count <= 0:
                    raise OSError(errno.EIO, "Lock write made no progress", lock_path)
                written += count
            os.fsync(fd)
        except BaseException:
            # An interruption can precede assignment of the identity or write
            # count. Only this descriptor's offset can confirm extra progress.
            with suppress(OSError):
                if created is None:
                    created = os.fstat(fd)
                written = max(written, os.lseek(fd, 0, os.SEEK_CUR))
            # A secondary close failure must not replace the write/sync error.
            with suppress(OSError):
                os.close(fd)
            raise
        os.close(fd)
        if not _lock_record_matches(lock_path, created, record):
            raise OSError(errno.EIO, "Lock changed during initialization", lock_path)
    except BaseException:
        # Close before unlinking on Windows. A short write may leave only a PID.
        if created is not None:
            _remove_failed_lock(lock_path, created, record[:written])
        raise
    return token, created.st_dev, created.st_ino


def _read_lock_owner_pid(lock_path):
    try:
        with open(lock_path) as lock_handle:
            first_line = lock_handle.readline().strip()
    except OSError:
        return None
    if first_line == "":
        return None
    try:
        pid = int(first_line.split()[0])
    except ValueError:
        return None
    if pid <= 0:
        return None
    return pid


def _is_process_alive(pid):
    if os.name == "nt":
        return _is_windows_process_alive(int(pid))
    try:
        os.kill(int(pid), 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    except OSError as exc:
        if getattr(exc, "errno", None) == errno.ESRCH:
            return False
        return True
    return True


def _is_windows_process_alive(pid):
    """Check a Windows PID without using os.kill(pid, 0).

    On Windows, ``os.kill`` is a terminating operation for most signal values,
    including zero. The native synchronization handle gives us a read-only
    liveness check. Unexpected access/API failures conservatively mean alive,
    so a lock owned by another process is never broken speculatively.
    """
    try:
        import ctypes
        from ctypes import wintypes

        kernel32 = ctypes.WinDLL(  # type: ignore[attr-defined]
            "kernel32", use_last_error=True
        )
        kernel32.OpenProcess.argtypes = (
            wintypes.DWORD,
            wintypes.BOOL,
            wintypes.DWORD,
        )
        kernel32.OpenProcess.restype = wintypes.HANDLE
        kernel32.WaitForSingleObject.argtypes = (
            wintypes.HANDLE,
            wintypes.DWORD,
        )
        kernel32.WaitForSingleObject.restype = wintypes.DWORD
        kernel32.CloseHandle.argtypes = (wintypes.HANDLE,)
        kernel32.CloseHandle.restype = wintypes.BOOL
        synchronize = 0x00100000
        wait_object_0 = 0x00000000
        error_invalid_parameter = 87
        handle = kernel32.OpenProcess(synchronize, False, int(pid))
        if not handle:
            return ctypes.get_last_error() != error_invalid_parameter  # type: ignore[attr-defined]
        try:
            # Only a signaled process handle proves that the process exited.
            # Timeouts and unexpected wait failures are conservatively alive.
            return kernel32.WaitForSingleObject(handle, 0) != wait_object_0
        finally:
            kernel32.CloseHandle(handle)
    except Exception:
        return True


def _break_stale_lock_if_needed(lock_path, lock_label="Lock"):
    if not os.path.lexists(lock_path):
        return False
    _assert_lock_path_is_regular_file(lock_path, lock_label=lock_label)
    try:
        stat_before = os.lstat(lock_path)
    except FileNotFoundError:
        return False
    owner_pid = _read_lock_owner_pid(lock_path)
    if owner_pid is None:
        age_seconds = max(0.0, time.time() - stat_before.st_mtime)
        if age_seconds < LOCK_METADATA_GRACE_SECONDS:
            return False
        stale_reason = "missing/invalid owner PID"
    elif _is_process_alive(owner_pid):
        return False
    else:
        stale_reason = "owner PID {} is not running".format(owner_pid)
    try:
        stat_now = os.lstat(lock_path)
    except FileNotFoundError:
        return False
    if (
        (stat_before.st_ino != stat_now.st_ino)
        or (stat_before.st_size != stat_now.st_size)
        or (stat_before.st_mtime_ns != stat_now.st_mtime_ns)
    ):
        return False
    try:
        os.remove(lock_path)
    except FileNotFoundError:
        return False
    except PermissionError as exc:
        if getattr(exc, "winerror", None) in (32, 33):
            # The next poll rechecks the stale owner's identity.
            return False
        raise
    sys.stderr.write(
        "Removed stale {} lock: {} ({})\n".format(lock_label, lock_path, stale_reason)
    )
    return True


def _remove_owned_lock(lock_path, owner_record, lock_label="Lock"):
    _retry_lock_removal(lambda: _unlink_owned_lock(lock_path, owner_record, lock_label))


def _retry_lock_removal(unlink):
    # Windows readers briefly deny deletion while checking the owner's PID.
    # Recheck ownership after each conflict so a replacement is preserved.
    for attempt in range(21):
        try:
            return unlink()
        except PermissionError as exc:
            if getattr(exc, "winerror", None) not in (32, 33) or attempt == 20:
                raise
            time.sleep(0.05)


def _unlink_owned_lock(lock_path, owner_record, lock_label):
    owner_token, owner_device, owner_inode = owner_record
    try:
        stat_before = os.lstat(lock_path)
        with open(lock_path) as lock_handle:
            fields = lock_handle.readline().strip().split()
    except FileNotFoundError:
        return
    _assert_lock_path_is_regular_file(lock_path, lock_label=lock_label)
    if (
        stat_before.st_dev != owner_device
        or stat_before.st_ino != owner_inode
        or len(fields) < 2
        or fields[1] != owner_token
    ):
        sys.stderr.write(
            "Warning: {} ownership changed before release; leaving lock in place: {}\n".format(
                lock_label, lock_path
            )
        )
        return
    os.remove(lock_path)


@contextmanager
def acquire_exclusive_lock(
    lock_path,
    lock_label="Lock",
    poll_seconds=DOWNLOAD_LOCK_POLL_SECONDS,
    timeout_seconds=DOWNLOAD_LOCK_TIMEOUT_SECONDS,
):
    poll_seconds = float(poll_seconds)
    timeout_seconds = int(timeout_seconds)
    if not math.isfinite(poll_seconds) or poll_seconds <= 0:
        raise ValueError("poll_seconds must be finite and > 0.")
    if timeout_seconds <= 0:
        raise ValueError("timeout_seconds must be > 0.")
    absolute_lock_path = os.path.abspath(os.fspath(lock_path))
    lock_dir = os.path.realpath(os.path.dirname(absolute_lock_path))
    lock_path = os.path.join(lock_dir, os.path.basename(absolute_lock_path))
    if lock_dir != "":
        if os.path.exists(lock_dir) and (not os.path.isdir(lock_dir)):
            raise NotADirectoryError(
                "Lock parent path exists but is not a directory: {}".format(lock_dir)
            )
        os.makedirs(lock_dir, exist_ok=True)
    wait_start = time.time()
    has_reported_wait = False
    while True:
        owner_record = _try_create_lock_file(lock_path)
        if owner_record is not None:
            try:
                yield
            finally:
                if os.path.lexists(lock_path):
                    _remove_owned_lock(
                        lock_path,
                        owner_record=owner_record,
                        lock_label=lock_label,
                    )
            return
        _assert_lock_path_is_regular_file(lock_path, lock_label=lock_label)
        if _break_stale_lock_if_needed(lock_path=lock_path, lock_label=lock_label):
            continue
        elapsed = time.time() - wait_start
        if not has_reported_wait:
            sys.stderr.write(
                "Another process holds {}. Waiting for lock release: {}\n".format(
                    lock_label, lock_path
                )
            )
            has_reported_wait = True
        if elapsed > timeout_seconds:
            raise TimeoutError(
                "Timed out after {:,} sec waiting for {} lock: {}".format(
                    timeout_seconds,
                    lock_label,
                    lock_path,
                )
            )
        time.sleep(poll_seconds)


def _validate_ete_taxdump(taxdump_file):
    if not os.path.isfile(taxdump_file):
        return False
    try:
        if (
            os.path.getsize(taxdump_file) <= 0
            or os.path.getsize(taxdump_file) > ETE_TAXDUMP_MAX_BYTES
        ):
            return False
        with tarfile.open(taxdump_file, mode="r:gz") as archive:
            members = {member.name: member for member in archive.getmembers()}
            for required_name in ("nodes.dmp", "names.dmp", "merged.dmp"):
                member = members.get(required_name)
                if member is None or not member.isfile() or member.size <= 0:
                    return False
    except (OSError, tarfile.TarError):
        return False
    return True


def _validate_ete_taxonomy_db(dbfile, require_traverse=False, full_check=False):
    if not os.path.isfile(dbfile) or os.path.getsize(dbfile) <= 0:
        return False
    try:
        uri = "file:{}?mode=ro".format(quote(os.path.abspath(dbfile), safe="/"))
        connection = sqlite3.connect(uri, uri=True)
        try:
            if full_check and connection.execute("PRAGMA quick_check").fetchone() != (
                "ok",
            ):
                return False
            table_names = {
                row[0]
                for row in connection.execute(
                    "SELECT name FROM sqlite_master WHERE type='table'"
                )
            }
            if not {"stats", "species", "synonym", "merged"}.issubset(table_names):
                return False
            if connection.execute("SELECT version FROM stats").fetchone() is None:
                return False
            if connection.execute("SELECT 1 FROM species LIMIT 1").fetchone() is None:
                return False
        finally:
            connection.close()
    except (OSError, sqlite3.DatabaseError):
        return False
    if require_traverse:
        traverse_file = dbfile + ".traverse.pkl"
        try:
            with open(traverse_file, "rb") as handle:
                traversal = _SafeTaxonomyTraversalUnpickler(handle).load()
            if (
                not isinstance(traversal, list)
                or not traversal
                or any(type(taxid) is not int for taxid in traversal)
            ):
                return False
        except (OSError, EOFError, pickle.PickleError, ValueError, TypeError):
            return False
    return True


class _SafeTaxonomyTraversalUnpickler(pickle.Unpickler):
    """Load ETE's list-of-int traversal cache without resolving globals."""

    def find_class(self, module, name):
        raise pickle.UnpicklingError(
            "Global objects are not allowed in an ETE taxonomy traversal cache."
        )


def _atomic_copy_file(source, target):
    target_dir = os.path.dirname(target)
    os.makedirs(target_dir, exist_ok=True)
    fd, temporary = tempfile.mkstemp(
        prefix=".{}.".format(os.path.basename(target)), dir=target_dir
    )
    os.close(fd)
    try:
        shutil.copy2(source, temporary)
        os.replace(temporary, target)
    finally:
        if os.path.exists(temporary):
            os.remove(temporary)


def _atomic_copy_sqlite(source, target):
    target_dir = os.path.dirname(target)
    os.makedirs(target_dir, exist_ok=True)
    fd, temporary = tempfile.mkstemp(
        prefix=".{}.".format(os.path.basename(target)), dir=target_dir
    )
    os.close(fd)
    source_uri = "file:{}?mode=ro".format(quote(os.path.abspath(source), safe="/"))
    try:
        source_connection = sqlite3.connect(source_uri, uri=True)
        target_connection = sqlite3.connect(temporary)
        try:
            source_connection.backup(target_connection)
        finally:
            target_connection.close()
            source_connection.close()
        os.replace(temporary, target)
    finally:
        if os.path.exists(temporary):
            os.remove(temporary)


def _validate_ete_download_url(url):
    parsed = urlparse(str(url))
    expected_host = urlparse(ETE_TAXDUMP_URL).hostname
    try:
        port = parsed.port
    except ValueError as exc:
        raise ValueError("NCBI taxonomy download URL has an invalid port.") from exc
    if (
        parsed.scheme.lower() != "https"
        or parsed.hostname is None
        or parsed.hostname.lower() != expected_host
        or parsed.username is not None
        or parsed.password is not None
        or port not in (None, 443)
    ):
        raise ValueError(
            "NCBI taxonomy downloads and redirects must use the expected HTTPS host."
        )
    return parsed.geturl()


def _open_ete_download_response(session, url, **kwargs):
    current_url = _validate_ete_download_url(url)
    for redirect_index in range(ETE_DOWNLOAD_MAX_REDIRECTS + 1):
        response = session.get(
            current_url,
            allow_redirects=False,
            headers=ETE_DOWNLOAD_HEADERS,
            **kwargs,
        )
        if response.status_code not in (301, 302, 303, 307, 308):
            try:
                response.raise_for_status()
            except BaseException:
                response.close()
                raise
            return response
        location = response.headers.get("Location")
        response.close()
        if not location:
            raise ValueError("NCBI taxonomy redirect did not include a location.")
        if redirect_index >= ETE_DOWNLOAD_MAX_REDIRECTS:
            raise ValueError("Too many redirects while downloading NCBI taxonomy data.")
        current_url = _validate_ete_download_url(urljoin(current_url, location))
    raise AssertionError("unreachable")


def _bounded_response_bytes(response, maximum_bytes, label):
    content_length = response.headers.get("Content-Length")
    if content_length is not None:
        try:
            declared_length = int(content_length)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                "{} response has an invalid Content-Length.".format(label)
            ) from exc
        if declared_length < 0 or declared_length > maximum_bytes:
            raise ValueError(
                "{} response exceeds the download size limit.".format(label)
            )
    chunks = list()
    downloaded = 0
    for chunk in response.iter_content(chunk_size=min(64 * 1024, maximum_bytes + 1)):
        if not chunk:
            continue
        downloaded += len(chunk)
        if downloaded > maximum_bytes:
            raise ValueError(
                "{} response exceeds the download size limit.".format(label)
            )
        chunks.append(chunk)
    return b"".join(chunks)


def _download_ete_taxdump(taxdump_file):
    import requests
    from requests.adapters import HTTPAdapter
    from urllib3.util.retry import Retry

    target_dir = os.path.dirname(taxdump_file)
    os.makedirs(target_dir, exist_ok=True)
    session = requests.Session()
    retry = Retry(
        total=3,
        connect=3,
        read=3,
        status=3,
        backoff_factor=0.5,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=frozenset(("GET",)),
    )
    adapter = HTTPAdapter(max_retries=retry)
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    try:
        checksum_response = _open_ete_download_response(
            session,
            ETE_TAXDUMP_URL + ".md5",
            stream=True,
            timeout=(10, 30),
        )
        try:
            checksum_bytes = _bounded_response_bytes(
                checksum_response,
                ETE_CHECKSUM_MAX_BYTES,
                "NCBI taxonomy checksum",
            )
        finally:
            checksum_response.close()
        try:
            checksum_text = checksum_bytes.decode("ascii")
        except UnicodeDecodeError as exc:
            raise ValueError("Unexpected NCBI taxonomy checksum response.") from exc
        checksum_tokens = checksum_text.split()
        if not checksum_tokens:
            raise ValueError("Unexpected NCBI taxonomy checksum response.")
        expected_md5 = checksum_tokens[0].lower()
        if re.fullmatch(r"[0-9a-f]{32}", expected_md5) is None:
            raise ValueError("Unexpected NCBI taxonomy checksum response.")
        if _validate_ete_taxdump(taxdump_file):
            # NCBI publishes MD5 for transfer-integrity checking.
            local_md5 = hashlib.md5(usedforsecurity=False)
            with open(taxdump_file, "rb") as handle:
                for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                    local_md5.update(chunk)
            if local_md5.hexdigest() == expected_md5:
                return False
        fd, temporary = tempfile.mkstemp(
            prefix=".taxdump.", suffix=".tar.gz", dir=target_dir
        )
        os.close(fd)
        try:
            downloaded = 0
            # This is a transfer-integrity check against NCBI's published digest.
            digest = hashlib.md5(usedforsecurity=False)
            response = _open_ete_download_response(
                session,
                ETE_TAXDUMP_URL,
                stream=True,
                timeout=(10, 120),
            )
            try:
                content_length = response.headers.get("Content-Length")
                if content_length is not None:
                    try:
                        declared_length = int(content_length)
                    except (TypeError, ValueError) as exc:
                        raise ValueError(
                            "NCBI taxonomy archive response has an invalid Content-Length."
                        ) from exc
                    if declared_length < 0 or declared_length > ETE_TAXDUMP_MAX_BYTES:
                        raise ValueError(
                            "NCBI taxonomy archive exceeds the download size limit."
                        )
                with open(temporary, "wb") as handle:
                    for chunk in response.iter_content(chunk_size=1024 * 1024):
                        if not chunk:
                            continue
                        downloaded += len(chunk)
                        if downloaded > ETE_TAXDUMP_MAX_BYTES:
                            raise ValueError(
                                "NCBI taxonomy archive exceeds the download size limit."
                            )
                        digest.update(chunk)
                        handle.write(chunk)
                    handle.flush()
                    os.fsync(handle.fileno())
            finally:
                response.close()
            if digest.hexdigest() != expected_md5:
                raise ValueError("NCBI taxonomy archive checksum verification failed.")
            if not _validate_ete_taxdump(temporary):
                raise ValueError("Downloaded NCBI taxonomy archive is invalid.")
            os.replace(temporary, taxdump_file)
        finally:
            if os.path.exists(temporary):
                os.remove(temporary)
    finally:
        session.close()
    return True


def _build_ete_taxonomy_database(dbfile, taxdump_file):
    target_dir = os.path.dirname(dbfile)
    with tempfile.TemporaryDirectory(
        prefix=".taxonomy-build-", dir=target_dir
    ) as work_dir:
        temporary_db = os.path.join(work_dir, "taxa.sqlite")
        script = (
            "import sys; "
            "from ete4.ncbi_taxonomy.ncbiquery import update_db; "
            "update_db(sys.argv[1], sys.argv[2])"
        )
        try:
            subprocess.run(
                [
                    sys.executable,
                    "-c",
                    script,
                    temporary_db,
                    os.path.realpath(taxdump_file),
                ],
                cwd=work_dir,
                check=True,
            )
        except subprocess.CalledProcessError as exc:
            raise RuntimeError("Failed to build the ETE4 taxonomy database.") from exc
        if not _validate_ete_taxonomy_db(
            temporary_db, require_traverse=True, full_check=True
        ):
            raise ValueError("ETE4 produced an invalid taxonomy database.")
        os.replace(temporary_db + ".traverse.pkl", dbfile + ".traverse.pkl")
        os.replace(temporary_db, dbfile)


def _taxonomy_cache_max_age_seconds(args):
    value = getattr(
        args, "taxonomy_cache_max_age_days", ETE_TAXONOMY_DEFAULT_MAX_AGE_DAYS
    )
    try:
        days = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError("'--taxonomy-cache-max-age-days' must be numeric.") from exc
    if not math.isfinite(days) or days < 0:
        raise ValueError("'--taxonomy-cache-max-age-days' must be finite and >= 0.")
    return days * 24 * 60 * 60


def _taxonomy_cache_is_stale(dbfile, args):
    if bool(getattr(args, "refresh_taxonomy_cache", False)):
        return True
    return time.time() - os.path.getmtime(dbfile) > _taxonomy_cache_max_age_seconds(
        args
    )


def close_ncbi_db(ncbi):
    db = getattr(ncbi, "db", None)
    if db is not None:
        try:
            db.close()
        except Exception as exc:
            warn_cleanup_failure("NCBI taxonomy database handle", exc)


def get_ete_ncbitaxa(args=None):
    ete_data_dir = resolve_ete_data_dir(args)
    if ete_data_dir is None:
        from ete4.ncbi_taxonomy.ncbiquery import DEFAULT_TAXADB

        dbfile = os.path.realpath(DEFAULT_TAXADB)
        ete_data_dir = os.path.dirname(dbfile)
    else:
        dbfile = os.path.join(ete_data_dir, "taxa.sqlite")
    os.makedirs(ete_data_dir, exist_ok=True)
    taxdump_file = os.path.join(ete_data_dir, "taxdump.tar.gz")
    lock_path = os.path.join(ete_data_dir, ".ete4_taxonomy.lock")
    with acquire_exclusive_lock(lock_path=lock_path, lock_label="ETE4 taxonomy DB"):
        os.makedirs(ete_data_dir, exist_ok=True)
        db_valid = _validate_ete_taxonomy_db(dbfile, require_traverse=True)
        if db_valid and not _taxonomy_cache_is_stale(dbfile, args):
            return ete4.NCBITaxa(dbfile=dbfile, update=False)
        existing_assets = _find_existing_ete_taxonomy_assets(exclude_dbfile=dbfile)
        if (
            not db_valid
            and existing_assets is not None
            and (
                existing_assets.get("validated")
                or _validate_ete_taxonomy_db(
                    existing_assets["dbfile"],
                    require_traverse=True,
                    full_check=True,
                )
            )
            and not _taxonomy_cache_is_stale(existing_assets["dbfile"], args)
        ):
            _seed_ete_taxonomy_assets(
                target_dbfile=dbfile, source_assets=existing_assets
            )
            return ete4.NCBITaxa(dbfile=dbfile, update=False)
        archive_changed = _download_ete_taxdump(taxdump_file)
        if db_valid and not archive_changed:
            os.utime(dbfile, None)
            return ete4.NCBITaxa(dbfile=dbfile, update=False)
        _build_ete_taxonomy_database(dbfile=dbfile, taxdump_file=taxdump_file)
        return ete4.NCBITaxa(dbfile=dbfile, update=False)


def parse_tree_text(
    text,
    format,
    quoted_node_names,
    quiet=False,
    allow_non_finite=False,
    *,
    rooted="auto",
    warn_rooting=True,
):
    """Parse a decoded tree without interpreting its contents as a path or stdin."""
    return read_tree(
        DecodedNewick(text),
        format,
        quoted_node_names,
        quiet,
        allow_non_finite,
        rooted=rooted,
        warn_rooting=warn_rooting,
    )


def read_tree(
    infile,
    format,
    quoted_node_names,
    quiet=False,
    allow_non_finite=False,
    *,
    rooted="auto",
    warn_rooting=True,
):
    text = read_input_text(infile, tree=True)
    parse = _newick_parser(text)
    # The ETE extension requires an exact str once file selection is complete.
    infile = str.strip(normalize_phylogenetic_tree_text(text, collection=False))
    infile, rooting_declaration = extract_rooting_token(infile)
    if infile == "":
        raise Exception("Failed to parse the input tree.")
    if (not quoted_node_names) and _contains_quoted_node_names(infile):
        raise ValueError(
            "Quoted node names were found in the input tree. Re-run with --quoted-node-names yes."
        )
    if format in ("auto", "auto-strict"):
        format_original = format
        format, tree, ambiguity_message = _read_tree_auto(infile, parse)
        if ambiguity_message is not None:
            if format_original == "auto-strict":
                raise ValueError(ambiguity_message)
            if not quiet:
                sys.stderr.write("Warning: {}\n".format(ambiguity_message))
    else:
        format = _explicit_tree_format(format, "--format")
        tree = parse(infile, parser=format)
    apply_input_rooting(tree, rooted, rooting_declaration, warn=warn_rooting)
    # Keep per-node format metadata so writing a subtree keeps the original parser.
    for node in tree.traverse():
        node.props[TREE_FORMAT_PROP] = format
    if format == 0:  # flexible with support values
        # ETE4 represents an omitted internal support as None.  Never infer
        # missingness from the numeric value: both 1% and a 1.0 proportion are
        # legitimate, explicit support values.
        for node in tree.traverse():
            if (not node.is_root) and (not node.is_leaf) and node.support is None:
                node.support = -999999
    if format == 1:  # flexible with internal node names
        for node in tree.traverse():
            if (not node.is_root) and (
                "support" not in node.props or node.support is None
            ):  # Don't set support on root (breaks ete4 set_outgroup)
                node.support = -999999
    if not allow_non_finite:
        for node in tree.traverse():
            if node.dist is not None and not math.isfinite(float(node.dist)):
                raise ValueError("Tree branch lengths must be finite.")
            if node.support is not None and not math.isfinite(float(node.support)):
                raise ValueError("Tree support values must be finite.")
    if not quiet:
        num_leaves = len(list(tree.leaves()))
        txt = "Number of leaves in input tree = {:,}, Input tree format = {}\n"
        sys.stderr.write(txt.format(num_leaves, format))
    return tree


def _validate_finite_tree_values(tree):
    for node in tree.traverse():
        if node.dist is not None:
            try:
                distance = float(node.dist)
            except (TypeError, ValueError, OverflowError) as exc:
                raise ValueError("Tree branch lengths must be finite numbers.") from exc
            if not math.isfinite(distance):
                raise ValueError("Tree branch lengths must be finite.")
        if node.support is not None:
            try:
                support = float(node.support)
            except (TypeError, ValueError, OverflowError) as exc:
                raise ValueError("Tree support values must be finite numbers.") from exc
            if not math.isfinite(support):
                raise ValueError("Tree support values must be finite.")


def _tree_output_properties(tree, args, props):
    if props is None:
        props = getattr(args, "output_properties", None)
    properties = (
        set(str(prop) for prop in (props or ()))
        - ROOTING_PROPERTIES
        - {TREE_FORMAT_PROP}
    )
    _, nhx = rooting_output_policy(tree, **rooting_output_options(args))
    if nhx:
        properties.add(ROOTED_PROP)
    return sorted(properties)


def tree_input_roles(args):
    """Options passed to the shared tree readers, which accept '-' as stdin."""
    roles = set(ROOTING_INPUT_OPTIONS)
    roles.update(("constraint", "tree_ensemble", "reconciliation_species_tree"))
    command = getattr(args, "command", None)
    if command in {
        "ksd",
        "nj",
        "table2nwk",
        "wgd-detection",
    } or not uses_primary_infile(args):
        roles.discard("infile")
    # root_main also accepts a namespace without a CLI command name.
    method = getattr(args, "method", None)
    if command == "root" or (command is None and method is not None):
        if method != "transfer":
            roles.discard("infile2")
        if method != "reconciliation":
            roles.discard("species_tree")
    return roles


def tree_output_inputs(args):
    """Keep the primary slot even when only a read-only reference is present."""
    roles = tree_input_roles(args)
    return tuple(
        getattr(args, role, None) if role in roles else None
        for role in ("infile", "infile2", "reference", "species_tree", "tree_ensemble")
    )


def tree_output_files(args):
    """Protect auxiliary files even when a caller invokes a handler directly."""
    from nwkit.conventions import get_stdin_input_options

    command = getattr(args, "command", None)
    stdin = {name for name, _ in get_stdin_input_options(args)}
    trees = tree_input_roles(args)
    # The primary tree has a separate same-encoding check for in-place edits.
    editable = command is None or command in _IN_PLACE_TREE_COMMANDS
    if command == "root" and getattr(args, "method", None) == "reconciliation":
        editable = False
    for role in INPUT_PATH_ARGUMENTS:
        if role == "infile" and editable:
            continue
        if role == "comparison" and command != "draw":
            continue
        path = getattr(args, role, None)
        if not isinstance(path, (str, bytes, os.PathLike)) or role in stdin:
            continue
        if path == "-" and role in trees:
            continue
        # Weight files are opened by pandas, unlike the shared tip-table reader.
        if role == "weight_tsv":
            path = os.path.expanduser(path)
        if path and os.path.isfile(path):
            yield path


def write_tree_with_roundtrip_lengths(
    tree, args, *, format=None, props=None, table_inputs=None
):
    """Write distances without ETE's six-digit rounding, which can break ultrametricity."""
    if format is None:
        format = args.outformat
    tree, prefix, fmt, option = _prepare_tree_output(tree, args, format)
    parser = {
        key: [dict(item) for item in fields] for key, fields in PARSERS[fmt].items()
    }
    for fields in parser.values():
        if fields[1]["pname"] == "dist":
            fields[1]["write"] = lambda x: repr(float(x)).removesuffix(".0")
    _write_tree(
        tree,
        args,
        fmt,
        prefix,
        option,
        props=props,
        parser=parser,
        table_inputs=table_inputs,
    )


def write_tree(
    tree, args, format, quiet=False, props=None, name_quote=None, parser=None
):
    tree, prefix, fmt, option = _prepare_tree_output(tree, args, format)
    _write_tree(tree, args, fmt, prefix, option, quiet, props, name_quote, parser)


def _prepare_tree_output(tree, args, format):
    # Writing a descendant subtree must retain the input tree's interpretation.
    if ROOTED_PROP not in tree.props and tree.up is not None:
        tree = copy_tree_iteratively(tree)
    option = "--outformat"
    if hasattr(args, "tree_outformat") and format == args.tree_outformat:
        option = "--tree-outformat"
    if format == "auto":
        format = tree.props.get(TREE_FORMAT_PROP, 0)
    number = _tree_format_number(format, option)
    prefix, nhx = rooting_output_policy(tree, **rooting_output_options(args))
    if nhx and ROOTED_PROP not in tree.props:
        info = get_rooting_info(tree)
        tree = copy_tree_iteratively(tree)
        set_rooting_info(tree, info.rooted, info.source, info.declared)
    _validate_finite_tree_values(tree)
    # Preserve tree validation precedence even when the parser number is unknown.
    if number not in PARSERS:
        raise _unsupported_tree_format(format, option)
    return tree, prefix, number, option


def _write_tree(
    tree,
    args,
    format,
    prefix,
    option,
    quiet=False,
    props=None,
    name_quote=None,
    parser=None,
    table_inputs=None,
):
    if not quiet:
        num_leaves = len(list(tree.leaves()))
        txt = "Number of leaves in output tree = {:,}, Output tree format = {}\n"
        sys.stderr.write(txt.format(num_leaves, format))
    if name_quote is None:
        name_quote = getattr(args, "name_quote", "auto")
    # Preserve explicit empty labels for sanitize. Other commands use "" to
    # clear labels, and strict formats must let ETE reject missing names.
    quote_empty = format in (0, 1) and name_quote in ("none", "single", "double")
    # A leading one-tip name can be mistaken for a NEXUS header. A rooting
    # token already protects automatic output. Keep sanitize's quoting policy.
    if (
        tree.is_leaf
        and (name_quote == "none" or (not prefix and name_quote in ("auto", None)))
        and re.match(r"(?i)#NEXUS\b", tree.name or "")
    ):
        name_quote = "single"
    node_name_dict = dict()
    original_node_names = list()
    original_support_values = list()
    serialized_values = [
        str(value)
        for node in tree.traverse()
        for value in (node.name, *node.props.values())
        if value is not None
    ]
    while True:
        placeholder_prefix = "NWKITNODE{}_".format(secrets.token_hex(16))
        if not any(placeholder_prefix in value for value in serialized_values):
            break
    i = 0
    try:
        for node in tree.traverse():
            original_node_names.append((node, node.name))
            if node.name is not None and (str(node.name) != "" or quote_empty):
                placeholder_name = "{}{}".format(
                    placeholder_prefix,
                    str(i).zfill(10),
                )
                node_name_dict[placeholder_name] = _serialize_newick_node_name(
                    node.name,
                    is_internal=(not node.is_leaf),
                    quote_style=name_quote,
                )
                node.name = placeholder_name
                i += 1
            if _is_missing_support_value(node.support):
                original_support_values.append((node, node.support))
                node.support = None
        props = _tree_output_properties(tree, args, props)
        write_kwargs = {
            "parser": format if parser is None else parser,
            "format_root_node": True,
        }
        if props:
            write_kwargs["props"] = props
        try:
            tree_str = tree.write(**write_kwargs)
        except AssertionError as exc:
            # ETE includes all node properties, including temporary names and NHX
            # values, in its required-field assertions. Leave other errors intact.
            missing = re.fullmatch(
                r"missing (name|support|dist) in node with: \{.*\}", str(exc), re.DOTALL
            )
            if not missing:
                raise
            field = "distance" if missing[1] == "dist" else missing[1]
            raise AssertionError(
                f"Cannot write Newick with {option} {format}. A node is missing {field}."
            ) from None
    finally:
        for node, node_name in original_node_names:
            node.name = node_name
        for node, support in original_support_values:
            node.support = support
    if tree_str.endswith(":;"):
        tree_str = tree_str[:-2] + ";"
    if node_name_dict:
        placeholder_pattern = _compile_node_placeholder_pattern(placeholder_prefix)
        tree_str = placeholder_pattern.sub(
            lambda match: str(node_name_dict[match.group(0)]),
            tree_str,
        )
    tree_str = prefix + tree_str
    if args.outfile == "-":
        print(tree_str)
    elif hasattr(args.outfile, "write"):
        args.outfile.write(tree_str)
    else:
        write_tree_text(
            args.outfile,
            tree_str,
            inputs=tree_output_inputs(args) if table_inputs is None else (),
            file_inputs=tree_output_files(args)
            if table_inputs is None
            else table_inputs,
        )


def split_newick_stream(newick_text):
    trees = list()
    buffer = list()
    quote_char = None
    comment_depth = 0
    text = str(newick_text)
    i = 0
    while i < len(text):
        char = text[i]
        buffer.append(char)
        if quote_char is not None:
            if char == quote_char and (i + 1 < len(text) and text[i + 1] == quote_char):
                buffer.append(text[i + 1])
                i += 1
            elif char == quote_char:
                quote_char = None
        elif comment_depth > 0:
            if char == "[":
                comment_depth += 1
            elif char == "]":
                comment_depth -= 1
        elif char in ("'", '"'):
            quote_char = char
        elif char == "[":
            comment_depth = 1
        elif char == ";":
            tree_text = "".join(buffer).strip()
            if tree_text != "":
                trees.append(tree_text)
            buffer = list()
        i += 1
    if comment_depth > 0:
        raise ValueError(
            "Input tree collection ended inside an unterminated Newick comment."
        )
    if quote_char is not None or "".join(buffer).strip() != "":
        raise ValueError("Input tree collection ended before a terminal semicolon.")
    if isinstance(newick_text, DecodedNewick):
        return list(map(DecodedNewick, trees))
    return trees


def iter_newick_stream(handle, chunk_size=1024 * 1024):
    """Yield semicolon-terminated Newick records without loading the stream at once."""
    buffer = list()
    quote_char = None
    possible_closing_quote = False
    comment_depth = 0
    while True:
        chunk = handle.read(chunk_size)
        if chunk == "":
            break
        for char in chunk:
            if possible_closing_quote:
                if char == quote_char:
                    buffer.append(char)
                    possible_closing_quote = False
                    continue
                quote_char = None
                possible_closing_quote = False
            buffer.append(char)
            if quote_char is not None:
                if char == quote_char:
                    possible_closing_quote = True
            elif comment_depth > 0:
                if char == "[":
                    comment_depth += 1
                elif char == "]":
                    comment_depth -= 1
            elif char in ("'", '"'):
                quote_char = char
            elif char == "[":
                comment_depth = 1
            elif char == ";":
                tree_text = "".join(buffer).strip()
                if tree_text:
                    yield tree_text
                buffer = list()
    if possible_closing_quote:
        quote_char = None
    if comment_depth > 0:
        raise ValueError(
            "Input tree collection ended inside an unterminated Newick comment."
        )
    if quote_char is not None or "".join(buffer).strip():
        raise ValueError("Input tree collection ended before a terminal semicolon.")


class _PrefixedTreeReader:
    def __init__(self, initial, remainder):
        self.initial = initial
        self.remainder = remainder

    def read(self, size=-1):
        if size is None or size < 0:
            value = self.initial + self.remainder.read()
            self.initial = ""
            return value
        value = self.initial[:size]
        self.initial = self.initial[len(value) :]
        if len(value) < size:
            value += self.remainder.read(size - len(value))
        return value


def _iter_tree_handle(handle, *, strip_bom=False):
    from nwkit.tree_formats import detect_container

    prefix = handle.read(4096)
    if strip_bom and prefix.startswith("\ufeff"):
        # Match the container detection window of a UTF-8-sig file.
        prefix = prefix[1:] + handle.read(1)
    first_content_line = next(
        (line.strip() for line in prefix.splitlines() if line.strip()), ""
    )
    wrapped = detect_container(prefix, partial=True) in {"figtree", "mcmctree-output"}
    if wrapped or _PAML_TREEFILE_HEADER_PATTERN.fullmatch(first_content_line):
        normalized = normalize_phylogenetic_tree_text(
            prefix + handle.read(), collection=True
        )
        yield from split_newick_stream(normalized)
    else:
        yield from iter_newick_stream(_PrefixedTreeReader(prefix, handle))


def iter_tree_strings(infile):
    if isinstance(infile, DecodedNewick):
        yield from read_tree_strings(infile)
    elif infile == "-":
        yield from _iter_tree_handle(sys.stdin, strip_bom=True)
    elif os.path.isfile(infile):
        compressed = _has_gzip_input_suffix(infile)
        with _open_input_file(infile, compressed=compressed) as handle:
            records = _iter_tree_handle(handle)
            yield from map(DecodedNewick, records) if compressed else records
    else:
        yield from split_newick_stream(
            normalize_phylogenetic_tree_text(str(infile), collection=True)
        )


def read_trees(
    infile, format, quoted_node_names, quiet=False, *, rooted="auto", retain=slice(None)
):
    """Parse every input tree and retain the requested slice."""
    tree_strings = read_tree_strings(infile)
    if len(tree_strings) == 0:
        raise Exception("Failed to parse the input trees.")
    selected = range(len(tree_strings))[retain]
    trees = []
    for index, tree_string in enumerate(tree_strings):
        tree = read_tree(
            tree_string, format, quoted_node_names, quiet=True, rooted=rooted
        )
        if index in selected:
            trees.append(tree)
        else:
            # Break parent-child cycles in trees that the caller will not use.
            for node in tree.traverse(strategy="preorder"):
                node.up = None
    if selected.step < 0:
        trees.reverse()
    if not quiet:
        sys.stderr.write("Number of input trees = {:,}\n".format(len(tree_strings)))
    return trees


def read_tree_strings(infile):
    text = read_input_text(infile, tree=True)
    return split_newick_stream(normalize_phylogenetic_tree_text(text, collection=True))


def inspect_tree_text(newick_text, format="auto", quoted_node_names=True):
    parse = _newick_parser(newick_text)
    text = str.strip(normalize_phylogenetic_tree_text(newick_text, collection=False))
    if text == "":
        return {
            "parse_ok": False,
            "parse_error": "Failed to parse the input tree.",
            "input_format": "",
            "format_ambiguous": False,
            "has_quoted_node_names": False,
            "has_quoted_internal_node_names": False,
        }
    has_quoted_node_names = _contains_quoted_node_names(text)
    has_quoted_internal_node_names = _contains_quoted_internal_node_names(text)
    if (not quoted_node_names) and has_quoted_node_names:
        return {
            "parse_ok": False,
            "parse_error": "Quoted node names were found in the input tree. Re-run with --quoted-node-names yes.",
            "input_format": "",
            "format_ambiguous": False,
            "has_quoted_node_names": has_quoted_node_names,
            "has_quoted_internal_node_names": has_quoted_internal_node_names,
        }
    try:
        text, rooting_declaration = extract_rooting_token(text)
        if format in ("auto", "auto-strict"):
            inferred_format, parsed_tree, ambiguity_message = _read_tree_auto(
                text, parse
            )
            input_format = inferred_format
            format_ambiguous = ambiguity_message is not None
            if format == "auto-strict" and format_ambiguous:
                return {
                    "parse_ok": False,
                    "parse_error": ambiguity_message,
                    "input_format": "",
                    "format_ambiguous": True,
                    "has_quoted_node_names": has_quoted_node_names,
                    "has_quoted_internal_node_names": has_quoted_internal_node_names,
                }
        else:
            input_format = _explicit_tree_format(format, "--format")
            parsed_tree = parse(text, parser=input_format)
            format_ambiguous = False
        apply_input_rooting(parsed_tree, declared=rooting_declaration, warn=False)
    except Exception as exc:
        return {
            "parse_ok": False,
            "parse_error": str(exc),
            "input_format": "",
            "format_ambiguous": False,
            "has_quoted_node_names": has_quoted_node_names,
            "has_quoted_internal_node_names": has_quoted_internal_node_names,
        }
    return {
        "parse_ok": True,
        "parse_error": "",
        "input_format": input_format,
        "format_ambiguous": format_ambiguous,
        "has_quoted_node_names": has_quoted_node_names,
        "has_quoted_internal_node_names": has_quoted_internal_node_names,
    }


def assign_branch_ids(tree, strategy="levelorder"):
    node_to_branch_id = dict()
    for branch_id, node in enumerate(tree.traverse(strategy=strategy)):
        node_to_branch_id[node] = branch_id
    return node_to_branch_id


def _crown_for_names(tree, names, retained):
    matched = set()
    first = last = None
    for node in tree.traverse("preorder"):
        name = node.name
        if name not in retained:
            continue
        if name in matched:
            # Keep ETE's ambiguity diagnostic, including its traversal order.
            return tree.common_ancestor(names)
        matched.add(name)
        if first is None:
            first = node
        last = node
    if first is None or matched != retained:
        return tree.common_ancestor(names)
    # The outermost matching nodes in preorder bound the selected crown.
    return tree.common_ancestor(first, last)


def copy_retained_crown(tree, names, branch_id_property):
    """Copy a trait sample's crown with branch IDs from the original tree."""
    identifiers = assign_branch_ids(tree)
    retained = set(names)
    crown = _crown_for_names(tree, names, retained)
    keep = set()
    for node in crown.traverse("postorder"):
        has_retained_tip = (
            node.name in retained
            if node.is_leaf
            else any(child in keep for child in node.children)
        )
        if has_retained_tip:
            keep.add(node)
    # ETE deepcopy recurses through child links, even on valid deep trees.
    copies = {}
    for node in crown.traverse("preorder"):
        if node not in keep:
            continue
        clone = type(tree)()
        clone.props.update(node.props)
        clone.add_prop(branch_id_property, identifiers[node])
        copies[node] = clone
        if node is not crown:
            copies[node.up].add_child(clone)
    root = copies[crown]
    set_rooting_info(root, True, source="operation")
    return root


def get_node_class(node):
    if node.is_root:
        return "root"
    if node.is_leaf:
        return "leaf"
    return "intnode"


def support_is_missing(support):
    if support is None:
        return True
    try:
        support_value = float(support)
    except (TypeError, ValueError):
        return False
    if math.isnan(support_value):
        return True
    return abs(support_value - MISSING_SUPPORT_VALUE) < 10**-9


def get_tree_property_names(tree):
    reserved = {TREE_FORMAT_PROP, "name", "dist", "support"} | ROOTING_PROPERTIES
    return {
        str(prop)
        for node in tree.traverse()
        for prop in node.props
        if str(prop) not in reserved
    }


def compute_node_ages(tree, tolerance=10**-9):
    age_by_node = dict()
    for node in tree.traverse(strategy="postorder"):
        if node.is_leaf:
            age_by_node[node] = 0.0
            continue
        child_ages = list()
        for child in node.get_children():
            if child.dist is None:
                raise ValueError(
                    "Tree must contain all branch lengths to test ultrametricity."
                )
            child_dist = float(child.dist)
            if not math.isfinite(child_dist):
                raise ValueError("Tree branch lengths must be finite.")
            child_ages.append(age_by_node[child] + child_dist)
        if len(child_ages) == 0:
            age_by_node[node] = 0.0
            continue
        if max(child_ages) - min(child_ages) > tolerance:
            raise ValueError("Tree must be ultrametric.")
        age_by_node[node] = child_ages[0]
    return age_by_node


def read_seqs(seqfile, seqformat, quiet):
    if str(seqformat).lower() != "fasta":
        raise ValueError(
            "Unsupported sequence format '{}'. Only 'fasta' is supported.".format(
                seqformat
            )
        )
    if seqfile == "-":
        records = parse_fasta(sys.stdin)
    else:
        with open_fasta_text(seqfile) as fh:
            records = parse_fasta(fh)
    if not quiet:
        sys.stderr.write("Number of input sequences: {:,}\n".format(len(records)))
    return records


def write_seqs(records, outfile, seqformat="fasta", quiet=False):
    if str(seqformat).lower() != "fasta":
        raise ValueError(
            "Unsupported sequence format '{}'. Only 'fasta' is supported.".format(
                seqformat
            )
        )
    if not quiet:
        sys.stderr.write("Number of output sequences: {:,}\n".format(len(records)))
    if outfile == "-":
        write_fasta(records, sys.stdout, normalize_newlines=True)
    elif hasattr(outfile, "write"):
        write_fasta(records, outfile)
    else:
        with open_fasta_text(outfile, "wt") as fh:
            write_fasta(records, fh)


def _sum_finite_singleton_branch_lengths(branch_lengths):
    branch_lengths = list(branch_lengths)
    try:
        values = [
            float(branch_length)
            for branch_length in branch_lengths
            if branch_length is not None
        ]
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(
            "Collapsing singleton nodes must produce a finite branch length."
        ) from exc
    if not all(math.isfinite(value) for value in values):
        raise ValueError(
            "Collapsing singleton nodes must produce a finite branch length."
        )
    if any(branch_length is None for branch_length in branch_lengths):
        return None
    try:
        combined = math.fsum(values)
    except OverflowError as exc:
        raise ValueError(
            "Collapsing singleton nodes must produce a finite branch length."
        ) from exc
    if not math.isfinite(combined):
        raise ValueError(
            "Collapsing singleton nodes must produce a finite branch length."
        )
    return combined


def _sum_finite_singleton_root_branch_lengths(branch_lengths):
    branch_lengths = list(branch_lengths)
    if len(branch_lengths) < 2:
        raise ValueError("A singleton root branch chain requires at least two nodes.")
    root_length, *descendant_lengths = branch_lengths
    if any(length is None for length in descendant_lengths):
        return _sum_finite_singleton_branch_lengths(branch_lengths)
    # A missing root stem means that no edge above the root was supplied.  It
    # is therefore the additive identity when the root child is promoted.
    normalized_root_length = 0.0 if root_length is None else root_length
    return _sum_finite_singleton_branch_lengths(
        (normalized_root_length, *descendant_lengths)
    )


def _validate_singleton_branch_length_sums(tree):
    if len(tree.get_children()) == 1:
        root_chain = [tree.dist]
        cursor = tree
        while len(cursor.get_children()) == 1:
            cursor = cursor.get_children()[0]
            root_chain.append(cursor.dist)
        _sum_finite_singleton_root_branch_lengths(root_chain)
    for node in tree.traverse():
        if node.is_root or node.is_leaf or len(node.get_children()) != 1:
            continue
        branch_chain = [node.dist]
        cursor = node.get_children()[0]
        while True:
            branch_chain.append(cursor.dist)
            if cursor.is_leaf or len(cursor.get_children()) != 1:
                break
            cursor = cursor.get_children()[0]
        _sum_finite_singleton_branch_lengths(branch_chain)


def remove_singleton(tree, verbose=False, preserve_branch_length=True):
    rooting = get_rooting_info(tree)
    if preserve_branch_length:
        _validate_singleton_branch_length_sums(tree)
    for node in list(tree.traverse(strategy="postorder")):
        if node.is_leaf or node.is_root:
            continue
        num_children = len(node.get_children())
        if num_children > 1:
            continue
        if preserve_branch_length:
            child = node.get_children()[0]
            _sum_finite_singleton_branch_lengths((node.dist, child.dist))
        if verbose:
            sys.stderr.write("Deleting a singleton node: {}\n".format(node.name))
        node.delete(
            prevent_nondicotomic=False, preserve_branch_length=preserve_branch_length
        )
    # ete4 does not always collapse a singleton root in-place.  Explicitly
    # promote its child, including when the result is a one-tip tree.
    while len(tree.get_children()) == 1:
        child = tree.get_children()[0]
        if verbose:
            sys.stderr.write("Deleting a singleton node: {}\n".format(tree.name))
        root_dist = tree.dist
        child_dist = child.dist
        if preserve_branch_length:
            promoted_dist = _sum_finite_singleton_root_branch_lengths(
                (root_dist, child_dist)
            )
        else:
            promoted_dist = root_dist
        child_props = {k: v for k, v in child.props.items() if k != "dist"}
        child_name = child.name
        tree.remove_child(child)
        for grandchild in list(child.get_children()):
            tree.add_child(grandchild)
        tree.props.clear()
        tree.props.update(child_props)
        tree.name = child_name
        tree.dist = promoted_dist
    set_rooting_info(tree, rooting.rooted, rooting.source, rooting.declared)
    return tree


def label2sciname(
    labels,
    in_delim="_",
    out_delim="_",
    args=None,
    species_parser=None,
    species_regex=None,
    species_map_tsv=None,
):
    if labels is None:
        return None
    is_str_input = isinstance(labels, str)
    if is_str_input:
        labels = [
            labels,
        ]
    scinames: list[Any | None] = []
    parser = None
    use_species_parser = any(
        [
            args is not None,
            species_parser is not None,
            species_regex is not None,
            species_map_tsv is not None,
            in_delim == "_",
        ]
    )
    for label in labels:
        if label is None:
            sciname = None
        elif use_species_parser:
            if parser is None:
                parser = get_species_parser(
                    args=args,
                    species_parser=species_parser,
                    species_regex=species_regex,
                    species_map_tsv=species_map_tsv,
                )
            sciname = parser.parse(label).species_label
            if (sciname is not None) and (out_delim != "_"):
                sciname = sciname.replace("_", out_delim)
        else:
            label_str = str(label)
            splitted = label_str.split(in_delim)
            if len(splitted) >= 2:
                sciname = splitted[0] + out_delim + splitted[1]
            else:
                sciname = None
        scinames.append(sciname)
    return scinames[0] if is_str_input else scinames


def extract_species_label(
    label,
    species_regex=None,
    out_delim="_",
    args=None,
    species_parser=None,
    species_map_tsv=None,
):
    parsed_species = extract_parsed_species(
        label,
        args=args,
        species_parser=species_parser,
        species_regex=species_regex,
        species_map_tsv=species_map_tsv,
    )
    species_label = parsed_species.species_label
    if (species_label is None) or (out_delim == "_"):
        return species_label
    return species_label.replace("_", out_delim)


def extract_taxonomy_query(
    label,
    out_delim=" ",
    args=None,
    species_parser=None,
    species_regex=None,
    species_map_tsv=None,
):
    parsed_species = extract_parsed_species(
        label,
        args=args,
        species_parser=species_parser,
        species_regex=species_regex,
        species_map_tsv=species_map_tsv,
    )
    taxonomy_query = parsed_species.taxonomy_query
    if taxonomy_query is None:
        return None
    if out_delim == " ":
        return taxonomy_query
    return taxonomy_query.replace(" ", out_delim)


def get_species_group_records(
    tree,
    option_name="--infile",
    context="",
    args=None,
    species_parser=None,
    species_regex=None,
    species_map_tsv=None,
    require_monophyly=True,
):
    leaf_name_to_species_label: dict[Any, str] = {}
    species_label_to_leaf_names: defaultdict[str, list[Any]] = defaultdict(list)
    species_label_to_leaves: defaultdict[str, list[Tree]] = defaultdict(list)
    species_label_to_taxonomy_query: dict[str, str | None] = {}
    unresolved_leaf_names: list[str] = []
    parser = get_species_parser(
        args=args,
        species_parser=species_parser,
        species_regex=species_regex,
        species_map_tsv=species_map_tsv,
    )
    for leaf in tree.leaves():
        parsed_species = parser.parse(leaf.name)
        species_label = parsed_species.species_label
        if species_label is None:
            unresolved_leaf_names.append(str(leaf.name))
            continue
        leaf_name_to_species_label[leaf.name] = species_label
        species_label_to_leaf_names[species_label].append(leaf.name)
        if require_monophyly:
            # A tip name can also belong to another tip or an internal node.
            species_label_to_leaves[species_label].append(leaf)
        taxonomy_query = parsed_species.taxonomy_query
        previous_query = species_label_to_taxonomy_query.get(species_label)
        if previous_query is None:
            species_label_to_taxonomy_query[species_label] = taxonomy_query
        elif (taxonomy_query is not None) and (previous_query != taxonomy_query):
            raise ValueError(
                "Parsed species label maps to multiple taxonomy queries in '{}'{}: {}".format(
                    option_name,
                    context,
                    species_label,
                )
            )
    if unresolved_leaf_names:
        raise ValueError(
            "Leaf labels could not be parsed as species labels in '{}'{}: {}".format(
                option_name,
                context,
                ", ".join(sorted(unresolved_leaf_names)),
            )
        )
    for species_label, leaves in species_label_to_leaves.items():
        if len(leaves) <= 1:
            continue
        mrca = tree.common_ancestor(leaves)
        if set(mrca.leaves()) != set(leaves):
            raise ValueError(
                "Leaf labels for the same species are not monophyletic in '{}'{}: {}".format(
                    option_name,
                    context,
                    species_label,
                )
            )
    for species_label in species_label_to_leaf_names.keys():
        if species_label_to_taxonomy_query.get(species_label) is None:
            species_label_to_taxonomy_query[species_label] = species_label.replace(
                "_", " "
            )
    return (
        leaf_name_to_species_label,
        dict(species_label_to_leaf_names),
        species_label_to_taxonomy_query,
    )


def get_monophyletic_species_groups(
    tree,
    option_name="--infile",
    context="",
    args=None,
    species_parser=None,
    species_regex=None,
    species_map_tsv=None,
):
    leaf_name_to_species_label, species_label_to_leaf_names, _ = (
        get_species_group_records(
            tree,
            option_name=option_name,
            context=context,
            args=args,
            species_parser=species_parser,
            species_regex=species_regex,
            species_map_tsv=species_map_tsv,
        )
    )
    return leaf_name_to_species_label, species_label_to_leaf_names


class _LeafIntervalSet(Set):
    """Read-only set view over a contiguous DFS leaf interval."""

    __slots__ = ("_leaf_names", "_name_to_index", "_start", "_end")

    def __init__(self, leaf_names, name_to_index, start, end):
        self._leaf_names = leaf_names
        self._name_to_index = name_to_index
        self._start = start
        self._end = end

    def __contains__(self, value):
        index = self._name_to_index.get(value)
        return index is not None and self._start <= index < self._end

    def __iter__(self):
        return map(self._leaf_names.__getitem__, range(self._start, self._end))

    def __len__(self):
        return self._end - self._start

    def __and__(self, other):
        return frozenset(value for value in self if value in other)

    def __rand__(self, other):
        return self.__and__(other)

    def __sub__(self, other):
        return frozenset(value for value in self if value not in other)

    def __repr__(self):
        return repr(set(self))


def get_subtree_leaf_name_sets(tree):
    leaf_nodes = list(tree.leaves())
    leaf_names = tuple(node.name for node in leaf_nodes)
    if len(set(leaf_names)) != len(leaf_names):
        subtree_leaf_name_sets = dict()
        for node in tree.traverse(strategy="postorder"):
            if node.is_leaf:
                subtree_leaf_name_sets[node] = {node.name}
            else:
                leaf_set = set()
                for child in node.get_children():
                    leaf_set.update(subtree_leaf_name_sets[child])
                subtree_leaf_name_sets[node] = leaf_set
        return subtree_leaf_name_sets
    name_to_index = {name: index for index, name in enumerate(leaf_names)}
    intervals = dict()
    for node in tree.traverse(strategy="postorder"):
        if node.is_leaf:
            index = name_to_index[node.name]
            intervals[node] = (index, index + 1)
        else:
            # DFS leaf order makes each child's interval contiguous and ordered.
            intervals[node] = (
                intervals[node.children[0]][0],
                intervals[node.children[-1]][1],
            )
    return {
        node: _LeafIntervalSet(leaf_names, name_to_index, start, end)
        for node, (start, end) in intervals.items()
    }


def get_subtree_leaf_bitmasks(tree, leaf_name_to_bit):
    subtree_leaf_bitmasks = dict()
    for node in tree.traverse(strategy="postorder"):
        if node.is_leaf:
            if node.name not in leaf_name_to_bit:
                raise ValueError(
                    "Leaf label not found in reference mapping: {}".format(node.name)
                )
            subtree_leaf_bitmasks[node] = 1 << leaf_name_to_bit[node.name]
            continue
        bitmask = 0
        for child in node.get_children():
            bitmask |= subtree_leaf_bitmasks[child]
        subtree_leaf_bitmasks[node] = bitmask
    return subtree_leaf_bitmasks


def get_subtree_leaf_index_extents(tree, tip_order):
    """Return inclusive index bounds and tip counts in the given leaf order."""
    extents = {}
    for node in tree.traverse(strategy="postorder"):
        if node.is_leaf:
            index = tip_order[node.name]
            extents[node] = (index, index, 1)
        else:
            children = iter(node.children)
            first, last, count = extents[next(children)]
            for child in children:
                child_first, child_last, child_count = extents[child]
                if child_first < first:
                    first = child_first
                if child_last > last:
                    last = child_last
                count += child_count
            extents[node] = (first, last, count)
    return extents


def validate_unique_named_leaves(tree, option_name, context=""):
    leaf_names = list(tree.leaf_names())
    if len(leaf_names) != len(set(leaf_names)):
        raise ValueError(
            "Duplicated leaf labels are not supported in '{}'{}.".format(
                option_name, context
            )
        )
    has_missing = any(
        (name is None) or (str(name).strip() == "") for name in leaf_names
    )
    if has_missing:
        raise ValueError(
            "Empty leaf labels are not supported in '{}'{}.".format(
                option_name, context
            )
        )


def read_item_per_line_file(file):
    if file == "-":
        out = sys.stdin.read().removeprefix("\ufeff").splitlines()
    else:
        with open(file, encoding="utf-8-sig") as f:
            out = f.read().splitlines()
    out = [o.strip() for o in out if o.strip() != ""]
    return out


def annotate_scientific_names(
    tree, species_regex=None, args=None, species_parser=None, species_map_tsv=None
):
    parser = get_species_parser(
        args=args,
        species_parser=species_parser,
        species_regex=species_regex,
        species_map_tsv=species_map_tsv,
    )
    for node in tree.leaves():
        parsed_species = parser.parse(node.name)
        node.add_props(
            species_label=parsed_species.species_label,
            taxonomy_query=parsed_species.taxonomy_query,
            sci_name=parsed_species.species_label,
        )
    return tree


def get_subtree_sci_name_sets(tree):
    subtree_sci_name_sets = dict()
    for node in tree.traverse(strategy="postorder"):
        if node.is_leaf:
            species_label = node.props.get("species_label", node.props.get("sci_name"))
            subtree_sci_name_sets[node] = {species_label}
            continue
        sci_names = set()
        for child in node.get_children():
            sci_names.update(subtree_sci_name_sets[child])
        subtree_sci_name_sets[node] = sci_names
    return subtree_sci_name_sets


def _duplication_confidence_score(first, second):
    overlap = len(first.intersection(second))
    union = len(first) + len(second) - overlap
    return overlap / union if union else 0.0


def annotate_duplication_confidence_and_count_species(tree):
    """Annotate internal nodes and return the species count of each subtree."""
    active: dict[Tree, set[Any]] = {}
    counts = {}
    for node in tree.traverse(strategy="postorder"):
        if node.is_leaf:
            names = {node.props.get("species_label", node.props.get("sci_name"))}
        else:
            groups = [active.pop(child) for child in node.get_children()]
            score = _duplication_confidence_score(*groups) if len(groups) == 2 else 0.0
            node.add_props(dup_conf_score=score)
            # Counts and scores are fixed below this node, so reuse the largest set.
            names = max(groups, key=len)
            for group in groups:
                if group is not names:
                    names.update(group)
        active[node] = names
        counts[node] = len(names)
    return counts


def annotate_duplication_confidence_scores(tree, subtree_sci_name_sets=None):
    if subtree_sci_name_sets is None:
        annotate_duplication_confidence_and_count_species(tree)
        return tree
    for node in tree.traverse():
        if node.is_leaf:
            continue
        children = node.get_children()
        if len(children) != 2:
            node.add_props(dup_conf_score=0.0)
            continue
        sp_child1 = subtree_sci_name_sets[children[0]]
        sp_child2 = subtree_sci_name_sets[children[1]]
        node.add_props(
            dup_conf_score=_duplication_confidence_score(sp_child1, sp_child2)
        )
    return tree


def is_all_leaf_names_identical(tree1, tree2, verbose=False):
    leaf_names1 = list(tree1.leaf_names())
    leaf_names2 = list(tree2.leaf_names())
    counts1 = Counter(leaf_names1)
    counts2 = Counter(leaf_names2)
    is_all_leaf_names_identical = counts1 == counts2
    if verbose:
        if not is_all_leaf_names_identical:
            all_names = set(counts1.keys()).union(set(counts2.keys()))
            unmatched_names = [
                str(name)
                for name in sorted(all_names, key=lambda x: str(x))
                if counts1.get(name, 0) != counts2.get(name, 0)
            ]
            sys.stderr.write(
                "Unmatched leaf labels: {}\n".format(" ".join(unmatched_names))
            )
    return is_all_leaf_names_identical


def compile_label_pattern(
    pattern: str, *, option_name: str = "--pattern (-p)"
) -> re.Pattern[str]:
    try:
        return re.compile(pattern)
    except (re.error, OverflowError, RecursionError, ValueError) as exc:
        raise ValueError(f"Invalid {option_name}: {exc}") from exc


def get_target_nodes(tree, target):
    if target == "all":
        nodes = list(tree.traverse())
    elif target == "root":
        nodes = [tree]
    elif target == "leaf":
        nodes = list(tree.leaves())
    elif target == "intnode":
        nodes = [node for node in tree.traverse() if not node.is_leaf]
    else:
        raise ValueError("Unknown target: {}".format(target))
    return nodes

"""Loss-aware tree container and annotation syntax shared by NWKIT readers.

The lexer keeps quoted names and comments distinct from branch lengths. ETE
remains the tree parser; this module translates container/annotation syntax.
"""

import re
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation, localcontext
from typing import Any

NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"
# After a tip named TREE, a length or comment can contain an equals sign.
# Neither ':' nor '[' starts an unquoted NEXUS tree identifier.
TREE_ASSIGNMENT = re.compile(
    r"""\s*(?:UTREE|TREE)\s+(?:\*\s+)?(?:'(?:[^']|'')*'|"(?:[^"]|"")*"|[^\s=:\[][^\s=]*)\s*=\s*""",
    re.IGNORECASE,
)
MCMCTREE_MARKER = re.compile(r"^\s*Species tree for FigTree\b[^\n]*$", re.MULTILINE)
_NEXUS_MARKER = re.compile(
    rf"^\s*(?P<header>#NEXUS\b)|(?:^|(?<=[;\]])){TREE_ASSIGNMENT.pattern}",
    re.IGNORECASE | re.MULTILINE,
)
_REPORT_SEPARATOR = re.compile(r"[;\n]")
# An apostrophe within a word in a report heading does not open a quoted name.
_GROUP_DELIMITER = re.compile(r"""[();"\[]|(?<!\w)'""")
CI_KEY = re.compile(rf"(?:height_)?({NUMBER})%(?:_?(HPD))?", re.IGNORECASE)
_UNQUOTED_CHARACTER = r"""[^\s(),'"\[\]:;]"""
_UNQUOTED_TOKEN_TAIL = re.compile(rf"{_UNQUOTED_CHARACTER}*")
_SINGLE_TIP = re.compile(rf"{_UNQUOTED_CHARACTER}*\s*(?::\s*{NUMBER}\s*)?[\[;]")
_ROOT_LABEL = re.compile(rf"(?:\s*{_UNQUOTED_CHARACTER}+)?\s*(?=[:;\[]|\Z)")
# Lookaheads make each token atomic on Python 3.10 as well.
_PLAIN_NAME = rf"(?=({_UNQUOTED_CHARACTER}+))\1"
_PLAIN_LENGTH = rf"(?=({_UNQUOTED_CHARACTER}+))\2"
_PLAIN_SUFFIX = rf"(?:{_PLAIN_NAME})?(?::{_PLAIN_LENGTH})?"
_COMPACT_PLAIN_SUFFIXES = re.compile(rf"(?:{_PLAIN_SUFFIX}(?:[(),;]|\Z))*")
_ROOTING_COMMENTS = {"[&R]", "[&U]"}
AGE_FIELDS = frozenset({"age", "age_mean", "age_median", "age_ci_low", "age_ci_high"})
CI_FIELDS = frozenset({"age_ci_low", "age_ci_high", "age_ci_kind", "age_ci_level"})
HEIGHT_FIELDS = {
    "height": "age",
    "height_mean": "age_mean",
    "height_median": "age_median",
}


@dataclass(frozen=True)
class Token:
    kind: str
    text: str


def tokens(text):
    """Tokenize punctuation only outside quoted names and nested comments."""
    return list(_iter_tokens(text))


def _iter_tokens(text):
    i = 0
    length = len(text)
    while i < length:
        char = text[i]
        if char.isspace():
            i += 1
            continue
        start = i
        if char in "'\"":
            i = _quote_end(text, i)
            kind = "name"
        elif char == "[":
            i = _comment_end(text, i)
            kind = "comment"
        elif char in "(),:;":
            i += 1
            kind = char
        else:
            tail = _UNQUOTED_TOKEN_TAIL.match(text, i + 1)
            assert tail is not None
            i = tail.end()
            kind = "name"
        yield Token(kind, text[start:i])


def _quote_end(text, start):
    quote = text[start]
    i = start + 1
    while i < len(text):
        if text[i] == quote:
            if i + 1 < len(text) and text[i + 1] == quote:
                i += 2
                continue
            return i + 1
        i += 1
    raise ValueError("Unterminated quoted tree label.")


def _comment_end(text, start):
    depth = 1
    for i in range(start + 1, len(text)):
        if text[i] == "[":
            depth += 1
        elif text[i] == "]":
            depth -= 1
            if depth == 0:
                return i + 1
    raise ValueError("Unterminated tree comment.")


def statement_spans(text, start=0):
    """Find semicolon-terminated records without splitting names/comments."""
    i = start
    while i < len(text):
        if text[i] in "'\"":
            i = _quote_end(text, i)
        elif text[i] == "[":
            i = _comment_end(text, i)
        elif text[i] == ";":
            yield start, i + 1
            i += 1
            start = i
        else:
            i += 1
    if text[start:].strip():
        raise ValueError("Input ended before a terminal semicolon.")


def _root_label_end(text, start):
    """Allow a multiline root name before a length, terminator or stream cutoff."""
    pos = start
    while label := _ROOT_LABEL.match(text, pos):
        pos = label.end()
        if pos == len(text) or text[pos] != "[":
            return pos
        pos = _comment_end(text, pos)
    return start


def _parenthesized_end(text, start):
    depth = 1
    pos = start + 1
    while match := _GROUP_DELIMITER.search(text, pos):
        char = match[0]
        if char in "'\"":
            pos = _quote_end(text, match.start())
        elif char == "[":
            pos = _comment_end(text, match.start())
        elif char == ";":
            return match.end()
        else:
            pos = match.end()
            depth += 1 if char == "(" else -1
            if depth == 0:
                return _root_label_end(text, pos)
    raise ValueError("Input ended before a terminal semicolon.")


def _find_marker(text, pattern, start=0):
    """Search report lines outside Newick groups, quoted names and comments."""
    marker = pattern.search(text, start)
    while marker and start < marker.start():
        char = text[start]
        if char.isspace():
            start += 1
        elif char == "(":
            # A balanced group can be a report heading such as "(1) Branch lengths".
            start = _parenthesized_end(text, start)
        elif char in "'\"":
            start = _quote_end(text, start)
        elif char == "[" and text[start : start + 4].upper() not in _ROOTING_COMMENTS:
            start = _comment_end(text, start)
        elif (
            char == "["
            or _SINGLE_TIP.match(text, start)
            or TREE_ASSIGNMENT.match(text, start)
        ):
            _, start = next(statement_spans(text, start))
        else:
            # Report prose (including apostrophes) is not Newick syntax.
            separator = _REPORT_SEPARATOR.search(text, start, marker.start())
            start = separator.end() if separator else marker.start()
        if start > marker.start():
            marker = pattern.search(text, start)
    return marker


def detect_container(text, *, partial=False):
    """Identify supported wrappers without interpreting lines inside Newick."""
    for source, pattern in (
        ("mcmctree-output", MCMCTREE_MARKER),
        ("figtree", _NEXUS_MARKER),
    ):
        try:
            if _find_marker(text, pattern):
                return source
        except ValueError:
            # A stream probe may stop inside a label or comment. Its bytes
            # are replayed and fully validated by the selected reader.
            if not partial:
                raise
    return "nhx" if "[&&NHX:" in text else "newick"


def _nexus_trees(text):
    marker = _find_marker(text, _NEXUS_MARKER)
    if marker and marker["header"]:
        text = text[marker.end() :]
    result = []
    for start, end in statement_spans(text):
        statement = text[start:end].strip()
        while statement.startswith("["):
            statement = statement[_comment_end(statement, 0) :].lstrip()
        if re.match(r"TRANSLATE\b", statement, re.IGNORECASE):
            raise ValueError(
                "NEXUS TRANSLATE tables are not supported; provide direct tip labels."
            )
        match = TREE_ASSIGNMENT.match(statement)
        if match:
            result.append(statement[match.end() :])
    if not result:
        raise ValueError(
            "NEXUS input did not contain a complete TREE or UTREE statement."
        )
    return result


def _mcmctree_trees(text):
    marker = _find_marker(text, MCMCTREE_MARKER)
    if marker is None:
        raise ValueError(
            "MCMCtree output did not contain its FigTree species-tree block."
        )
    if _find_marker(text, MCMCTREE_MARKER, marker.end()):
        raise ValueError(
            "Multiple MCMCtree FigTree blocks are ambiguous; provide one block."
        )
    result: list[str] = []
    pending: list[str] = []
    for line in text[marker.end() :].splitlines():
        if not pending and not line.strip():
            continue
        if not pending and not line.lstrip().startswith("("):
            break
        pending.append(line)
        statement = "\n".join(pending)
        try:
            spans = list(statement_spans(statement))
        except ValueError:
            continue
        if len(spans) != 1:
            raise ValueError("Expected one tree per MCMCtree FigTree statement.")
        result.append(statement.strip())
        pending = []
    if pending or not result:
        raise ValueError(
            "MCMCtree output did not contain a complete FigTree species tree."
        )
    return result


def read_container(text, source="auto"):
    """Return the detected format and every tree in its original input order."""
    if source not in {"auto", "newick", "nhx", "figtree", "mcmctree-output"}:
        raise ValueError(f"Unknown input format: {source}")
    text = str(text).strip()
    if source == "auto":
        source = detect_container(text)
    if source == "mcmctree-output":
        return source, _mcmctree_trees(text)
    if source == "figtree":
        return source, _nexus_trees(text)
    trees = [text[start:end].strip() for start, end in statement_spans(text)]
    if not trees:
        raise ValueError("No input tree was found.")
    return source, trees


def finite_decimal(value, *, positive=False):
    try:
        number = Decimal(str(value))
    except InvalidOperation as exc:
        raise ValueError(f"Invalid numeric time value: {value}") from exc
    if not number.is_finite() or (positive and number <= 0):
        raise ValueError(
            "Time factors must be finite and positive."
            if positive
            else "Time values must be finite."
        )
    return number


def decimal_text(number):
    if number == 0:
        return "0"
    return format(number.normalize(), "f")


def scaled_time(value, factor):
    number = finite_decimal(value)
    if number < 0:
        raise ValueError("Time values must be non-negative.")
    if factor == 1:
        return str(value)
    with localcontext() as context:
        context.prec = max(
            28, len(number.as_tuple().digits) + len(factor.as_tuple().digits)
        )
        return decimal_text(number * factor)


def _annotation_fields(body):
    """Split NEXUS attribute fields, respecting quoted values and intervals."""
    result = []
    start = i = depth = 0
    while i < len(body):
        if body[i] in "'\"":
            i = _quote_end(body, i)
            continue
        if body[i] == "{":
            depth += 1
        elif body[i] == "}":
            depth -= 1
            if depth < 0:
                raise ValueError("Malformed tree annotation interval.")
        elif body[i] == "," and depth == 0:
            result.append(body[start:i].strip())
            start = i + 1
        i += 1
    if depth:
        raise ValueError("Malformed tree annotation interval.")
    result.append(body[start:].strip())
    return result


def _add_attribute(attributes, key, value):
    if key in attributes:
        raise ValueError(f"Duplicate tree annotation: {key}")
    attributes[key] = value


def annotation_attributes(comment):
    """Return normalized attributes and any uninterpreted comment fields."""
    attributes: dict[str, str] = {}
    if comment.startswith("[&&NHX:"):
        for field in comment[7:-1].split(":"):
            if "=" not in field:
                raise ValueError("Malformed NHX property.")
            key, value = field.split("=", 1)
            _add_attribute(attributes, key, value)
        return attributes, []
    if comment.startswith("[") and not comment.startswith("[&"):
        from nwkit.astral import parse_annotation

        values = parse_annotation(comment[1:-1])
        if values and any(
            key in values for key in ("q1", "q2", "q3", "pp1", "pp2", "pp3")
        ):
            return values, []
    if not comment.startswith("[&") or comment.upper() in _ROOTING_COMMENTS:
        return attributes, [comment]
    other = []
    for field in _annotation_fields(comment[2:-1]):
        key, sep, value = field.partition("=")
        key, value = key.strip(), value.strip()
        ci = CI_KEY.fullmatch(key)
        if ci and sep:
            interval = re.fullmatch(r"\{\s*([^,{}]+)\s*,\s*([^,{}]+)\s*\}", value)
            if interval is None:
                raise ValueError("Malformed node-age credible interval.")
            fields = {
                "age_ci_low": interval[1].strip(),
                "age_ci_high": interval[2].strip(),
                "age_ci_kind": "HPD" if ci[2] else "equal-tail",
                "age_ci_level": decimal_text(finite_decimal(ci[1]) / 100),
            }
            for name, number in fields.items():
                _add_attribute(attributes, name, number)
        elif sep and (key in AGE_FIELDS or key in HEIGHT_FIELDS or key in CI_FIELDS):
            _add_attribute(attributes, HEIGHT_FIELDS.get(key, key), value)
        else:
            other.append(field)
    return attributes, (["[&" + ",".join(other) + "]"] if other else [])


def validate_age_attributes(attributes):
    for key in AGE_FIELDS & attributes.keys():
        if finite_decimal(attributes[key]) < 0:
            raise ValueError(f"Node-age annotation {key} must be non-negative.")
    present = CI_FIELDS & attributes.keys()
    if not present:
        return
    if present != CI_FIELDS:
        raise ValueError(
            "Node-age intervals require low, high, kind and level attributes."
        )
    if finite_decimal(attributes["age_ci_low"]) > finite_decimal(
        attributes["age_ci_high"]
    ):
        raise ValueError("Node-age interval lower bound exceeds its upper bound.")
    if not 0 < finite_decimal(attributes["age_ci_level"]) < 1:
        raise ValueError("Node-age interval level must be between zero and one.")
    if attributes["age_ci_kind"].lower() not in {"hpd", "equal-tail"}:
        raise ValueError("Node-age interval kind must be HPD or equal-tail.")


def _render_attributes(attributes, output):
    if not attributes:
        return ""
    if output == "newick":
        raise ValueError(
            "Plain Newick cannot retain these properties: "
            + ", ".join(sorted(attributes))
            + ". Use --to nhx/figtree to retain them, --properties drop to discard "
            "all properties, or --age-ci drop for age intervals only."
        )
    if output == "nhx":
        return (
            "[&&NHX:"
            + ":".join(f"{key}={value}" for key, value in attributes.items())
            + "]"
        )
    attributes = dict(attributes)
    comments = []
    if CI_FIELDS <= attributes.keys():
        level = decimal_text(finite_decimal(attributes.pop("age_ci_level")) * 100)
        kind = attributes.pop("age_ci_kind")
        key = level + ("%HPD" if kind.lower() == "hpd" else "%")
        low, high = attributes.pop("age_ci_low"), attributes.pop("age_ci_high")
        comments.append(f"[&{key}={{{low},{high}}}]")
    ages = [
        f"{key}={attributes.pop(key)}" for key in sorted(AGE_FIELDS & attributes.keys())
    ]
    if ages:
        comments.append("[&" + ",".join(ages) + "]")
    # NHX is itself a Newick comment and remains valid within NEXUS. Preserve
    # non-time attributes verbatim rather than guessing FigTree equivalents.
    comments.append(_render_attributes(attributes, "nhx"))
    return "".join(comments)


def _node_suffix(
    parts,
    output,
    factor,
    age_ci,
    parser,
    node_label="",
    properties="keep",
    internal=False,
):
    if not parts:
        return ""
    attributes: dict[str, str] = {}
    comments: list[str] = []
    fields: list[Token] = []
    for part in parts:
        if part.kind == "comment":
            values, other = annotation_attributes(part.text)
            for key, value in values.items():
                _add_attribute(attributes, key, value)
            comments.extend(other)
        else:
            fields.append(part)
    if internal and fields and fields[0].kind == "name":
        label_text = fields[0].text
        if label_text[:1] in {"'", '"'}:
            content = label_text[1:-1]
            if content.startswith("[") and content.endswith("]"):
                values, other = annotation_attributes(content)
                if values and not other and node_label in values:
                    for key, value in values.items():
                        _add_attribute(attributes, key, value)
                    fields.pop(0)
    kinds = [field.kind for field in fields]
    if kinds not in ([], ["name"], [":", "name"], ["name", ":", "name"]):
        raise ValueError("Malformed Newick node label or branch length.")
    if attributes:
        validate_age_attributes(attributes)
    if internal and node_label and node_label in attributes:
        value = attributes[node_label]
        label = Token("name", "'" + value.replace("'", "''") + "'")
        if fields and fields[0].kind == "name":
            fields[0] = label
        else:
            fields.insert(0, label)
    if age_ci == "drop":
        attributes = {
            key: value for key, value in attributes.items() if key not in CI_FIELDS
        }
    for key in AGE_FIELDS & attributes.keys():
        attributes[key] = scaled_time(attributes[key], factor)
    if properties == "drop":
        attributes = {}
    rendered = []
    for index, field in enumerate(fields):
        if index and fields[index - 1].kind == ":":
            # ETE verifies unscaled lengths, including read_tree's diagnostic
            # allow_non_finite mode. Scaling must always validate its operands.
            rendered.append(
                scaled_time(field.text, factor) if factor != 1 else field.text
            )
        else:
            rendered.append(field.text)
    if parser:
        comments = [
            comment for comment in comments if comment.upper() in _ROOTING_COMMENTS
        ]
    # ETE's NHX grammar requires annotations after the branch length.
    return (
        "".join(rendered) + _render_attributes(attributes, output) + "".join(comments)
    )


def _split_rooting_prefix(parts):
    """Keep consecutive leading declarations for extract_rooting_token."""
    prefix = []
    for part in parts:
        if part.kind != "comment" or part.text.upper() not in _ROOTING_COMMENTS:
            break
        prefix.append(part.text)
    return "".join(prefix), parts[len(prefix) :]


def transform_annotations(
    text,
    *,
    output="nhx",
    factor=Decimal(1),
    age_ci="keep",
    parser=False,
    node_label="",
    properties="keep",
):
    """Convert annotations without reserializing node names or support values."""
    factor = finite_decimal(factor, positive=True)
    if age_ci not in {"keep", "drop"}:
        raise ValueError("--age-ci must be keep or drop.")
    if properties not in {"keep", "drop"}:
        raise ValueError("--properties must be keep or drop.")
    if (
        parser
        and factor == 1
        and not node_label
        and "[" not in text
        and "]" not in text
    ):
        # Plain suffixes need validation but have no annotations to normalize.
        # A compact unquoted tree already has exactly the spelling produced by
        # the lexer; validate the same suffix grammar without token objects.
        if _COMPACT_PLAIN_SUFFIXES.fullmatch(text):
            return text
        return _normalize_plain_suffixes(text)
    result: list[str] = []
    suffix: list[Token] = []
    internal = False
    stream = _iter_tokens(text)
    try:
        for token in stream:
            if token.kind in {"(", ")", ",", ";"}:
                # If ';' is the first delimiter, the whole tree is one tip.
                # Keep its rooting prefix out of the tip's trailing annotations.
                if token.kind == ";" and (not result or result[-1] == ";"):
                    prefix, suffix = _split_rooting_prefix(suffix)
                    result.append(prefix)
                    # Conversion can remove the rooting token that protected
                    # a one-tip label from looking like a document header.
                    if (
                        not parser
                        and not prefix
                        and suffix
                        and re.match(r"(?i)#NEXUS\b", suffix[0].text)
                    ):
                        suffix[0] = Token("name", f"'{suffix[0].text}'")
                result.append(
                    _node_suffix(
                        suffix,
                        output,
                        factor,
                        age_ci,
                        parser,
                        node_label,
                        properties,
                        internal,
                    )
                )
                result.append(token.text)
                suffix = []
                internal = token.kind == ")"
            else:
                suffix.append(token)
    except (ValueError, ArithmeticError):
        # Report a lexical error anywhere in the input before semantic errors.
        for _ in stream:
            pass
        raise
    result.append(
        _node_suffix(
            suffix, output, factor, age_ci, parser, node_label, properties, internal
        )
    )
    return "".join(result)


def _normalize_plain_suffixes(text):
    result: list[str] = []
    kinds: list[str] = []
    stream = _iter_tokens(text)
    allowed: tuple[list[str], ...] = (
        [],
        ["name"],
        [":", "name"],
        ["name", ":", "name"],
    )
    try:
        for token in stream:
            if token.kind in {"(", ")", ",", ";"}:
                if kinds not in allowed:
                    raise ValueError("Malformed Newick node label or branch length.")
                kinds.clear()
            else:
                kinds.append(token.kind)
            result.append(token.text)
    except (ValueError, ArithmeticError):
        for _ in stream:
            pass
        raise
    if kinds not in allowed:
        raise ValueError("Malformed Newick node label or branch length.")
    return "".join(result)


def _dated_tree(statement):
    from ete4 import Tree

    from nwkit.rooting_state import extract_rooting_token

    text = transform_annotations(statement, parser=True)
    text, _ = extract_rooting_token(text)
    tree = Tree(text, parser=1)
    names = list(tree.leaf_names())
    if (
        len(names) < 2
        or any(not name for name in names)
        or len(names) != len(set(names))
    ):
        raise ValueError("Dated trees require at least two distinct, named tips.")
    distances = [node.dist for node in tree.traverse() if not node.is_root]
    if all(value is None for value in distances):
        return None
    if any(value is None or finite_decimal(value) < 0 for value in distances):
        raise ValueError(
            "Dated trees require complete non-negative finite branch lengths."
        )
    if tree.dist is not None and finite_decimal(tree.dist) < 0:
        raise ValueError("Dated-tree root length must be non-negative and finite.")
    return tree


def select_mcmctree_tree(statements):
    """Recognize PAML's topology/plain/annotated views of one dated tree."""
    import hashlib

    candidates = []
    for statement in statements:
        tree = _dated_tree(statement)
        if tree is None:
            continue
        signatures: dict[Any, str] = {}
        for node in tree.traverse("postorder"):
            identity = (
                node.name if node.is_leaf else "",
                node.dist,
                sorted(signatures[child] for child in node.children),
            )
            signatures[node] = hashlib.sha256(repr(identity).encode()).hexdigest()
        ci_count = sum("age_ci_low" in node.props for node in tree.traverse())
        candidates.append((statement, signatures[tree], ci_count))
    if len(candidates) == 1:
        return candidates[0][0]
    # A plain and a CI-annotated rendering of exactly the same branch lengths
    # are the documented paired PAML views, not two posterior tree samples.
    annotated = [entry for entry in candidates if entry[2]]
    if (
        len(candidates) == 2
        and len(annotated) == 1
        and len({entry[1] for entry in candidates}) == 1
    ):
        return annotated[0][0]
    if not candidates:
        raise ValueError("No valid dated tree was found in the MCMCtree FigTree block.")
    raise ValueError(
        "Multiple dated trees are ambiguous; select one with --tree-index."
    )

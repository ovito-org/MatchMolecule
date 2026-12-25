"""Parser for the query language."""

import re
from dataclasses import dataclass

TOKEN_PATTERN = re.compile(
    r"""
    (?P<space>\s+)
    | "(?P<double_quoted>[^"]*)"
    | '(?P<single_quoted>[^']*)'
    | (?P<atom>[A-Za-z][a-z]*)
    | (?P<wildcard>\?)
    | (?P<tag>[0-9])
    | (?P<open>\()
    | (?P<close>\))
    | (?P<bracket>\[)
    """,
    re.VERBOSE,
)

BRACKET_PATTERN = re.compile(
    r"""
    (?P<space>\s+)
    | "(?P<double_quoted>[^"]*)"
    | '(?P<single_quoted>[^']*)'
    | (?P<name>[A-Za-z][a-z]*)
    | (?P<wildcard>\?)
    | (?P<number>[0-9]+)
    | (?P<operator><=|>=|!=|=|<|>)
    | (?P<not>!)
    | (?P<or>,)
    | (?P<and>;)
    | (?P<end>\])
    """,
    re.VERBOSE,
)

PROPERTIES = ("type", "bonds")

SELECT = "select"

NEGATED = {"=": "!=", "!=": "=", "<": ">=", ">=": "<", ">": "<=", "<=": ">"}


@dataclass(frozen=True)
class Condition:
    """Comparison of an atom property ("name", "type", or "bonds") with a value."""

    property: str
    operator: str
    value: object


@dataclass(frozen=True)
class QueryAtom:
    """Atom that has to fulfill at least one condition from each group."""

    groups: tuple = ()
    select: bool = False


@dataclass(frozen=True)
class Query:
    """Atoms and the bonds between them, given as pairs of atom indices."""

    atoms: list
    bonds: list


def _next_token(pattern, query, pos):
    """Return (kind, value, end) of the token at the given position."""
    token = pattern.match(query, pos)
    if token is None:
        raise ValueError(
            f"Invalid query: unexpected character {query[pos]!r} at position {pos + 1}."
        )
    kind = token.lastgroup
    value = token[kind]
    if kind in ("double_quoted", "single_quoted"):
        kind = "quoted"
    return kind, value, token.end()


def _parse_condition(tokens):
    """Consume one condition. Returns None for the wildcard."""
    kind, value, pos = tokens.pop(0)
    negate = kind == "not"
    if negate:
        kind, value, pos = tokens.pop(0)
    if kind == "wildcard" and not negate:
        return None
    if kind not in ("name", "quoted"):
        raise ValueError(
            f"Invalid query: expected an atom name or property at position {pos}, "
            f"found {value!r}."
        )
    if kind == "name" and value == SELECT:
        raise ValueError(
            f"Invalid query: {SELECT!r} at position {pos} cannot be combined with '!', "
            "',', or a comparison. Separate it from other conditions using ';'."
        )
    if kind == "name" and (value in PROPERTIES or tokens[0][0] == "operator"):
        if value not in PROPERTIES:
            raise ValueError(
                f"Invalid query: unknown property {value!r} at position {pos}. "
                f"Available properties: {', '.join(PROPERTIES)}."
            )
        name = value
        kind, operator, pos = tokens.pop(0)
        if kind != "operator":
            raise ValueError(
                f"Invalid query: expected a comparison after {name!r} at position "
                f"{pos}, for example {name}=2."
            )
        kind, value, pos = tokens.pop(0)
        if kind != "number":
            raise ValueError(
                f"Invalid query: expected a number at position {pos}, found {value!r}."
            )
        value = int(value)
    else:
        name, operator = "name", "="
    return Condition(name, NEGATED[operator] if negate else operator, value)


def _parse_bracket(query, start):
    """Parse the bracket atom at the given position. Returns (atom, end)."""
    tokens = []
    pos = start + 1
    while not tokens or tokens[-1][0] != "end":
        if pos >= len(query):
            raise ValueError(
                f"Invalid query: '[' at position {start + 1} is never closed."
            )
        kind, value, end = _next_token(BRACKET_PATTERN, query, pos)
        if kind != "space":
            tokens.append((kind, value, pos + 1))
        pos = end

    groups = []
    select = False
    separator = "and"
    while separator != "end":
        if separator == "and":
            groups.append([])
        if (
            separator == "and"
            and tokens[0][:2] == ("name", SELECT)
            and tokens[1][0] in ("and", "end")
        ):
            tokens.pop(0)
            select = True
        else:
            groups[-1].append(_parse_condition(tokens))
        separator, value, value_pos = tokens.pop(0)
        if separator not in ("and", "or", "end"):
            raise ValueError(
                f"Invalid query: expected ',', ';', or ']' at position {value_pos}, "
                f"found {value!r}."
            )
    # A group that contains the wildcard is always fulfilled.
    groups = tuple(tuple(g) for g in groups if g and None not in g)
    return QueryAtom(groups, select), pos


def _tokenize(query):
    """Yield (kind, value, position) for each token in the query string."""
    pos = 0
    while pos < len(query):
        kind, value, end = _next_token(TOKEN_PATTERN, query, pos)
        if kind == "bracket":
            value, end = _parse_bracket(query, pos)
            kind = "atom"
        elif kind == "wildcard":
            value = QueryAtom()
            kind = "atom"
        elif kind in ("atom", "quoted"):
            value = QueryAtom(((Condition("name", "=", value),),))
            kind = "atom"
        if kind != "space":
            yield kind, value, pos + 1
        pos = end


def parse_query(query):
    """Convert the query string to a Query. Raises a ValueError if it is invalid."""
    atoms = []
    bonds = []
    current = None  # atom the next atom, branch, or ring tag is attached to
    branches = []  # (atom to return to, position) of each open parenthesis
    rings = {}  # ring tag -> (atom, position) of each ring still open
    previous = None
    for kind, value, pos in _tokenize(query):
        if kind == "atom":
            atoms.append(value)
            if current is not None:
                bonds.append((current, len(atoms) - 1))
            current = len(atoms) - 1
        elif kind == "close":
            if not branches:
                raise ValueError(f"Invalid query: unmatched ')' at position {pos}.")
            if previous == "open":
                raise ValueError(f"Invalid query: empty branch at position {pos}.")
            current, _ = branches.pop()
        elif current is None:
            raise ValueError(
                f"Invalid query: {value!r} at position {pos} must follow an atom."
            )
        elif kind == "open":
            branches.append((current, pos))
        elif value in rings:
            other, _ = rings.pop(value)
            bond = (min(other, current), max(other, current))
            if other == current or bond in bonds:
                raise ValueError(
                    f"Invalid query: ring tag {value} at position {pos} links an "
                    "atom to itself or to an atom it is already bonded to."
                )
            bonds.append(bond)
        else:
            rings[value] = (current, pos)
        previous = kind
    if branches:
        raise ValueError(
            f"Invalid query: '(' at position {branches[-1][1]} is never closed."
        )
    if rings:
        tag, (_, pos) = next(iter(rings.items()))
        raise ValueError(
            f"Invalid query: ring tag {tag} at position {pos} has no partner."
        )
    return Query(atoms, bonds)

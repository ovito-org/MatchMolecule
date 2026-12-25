import numpy as np
import pytest
from ovito.data import DataCollection, ParticleType
from ovito.pipeline import Pipeline, StaticSource

from MatchMolecule import MatchMolecule
from MatchMolecule.query import parse_query

WATER = (["H", "O", "H", "C"], [(0, 1), (1, 2)])  # plus an unbonded C
TRIANGLE = [(0, 1), (1, 2), (2, 0)]
TWO_TRIANGLES = TRIANGLE + [(2, 3), (3, 4), (4, 5), (5, 3)]


def make_data(types, bonds, selection=None):
    data = DataCollection()
    data.create_cell(np.eye(3) * 50, (False, False, False))
    particles = data.create_particles(count=len(types))
    particles.create_property("Position", data=np.zeros((len(types), 3)))
    names = sorted(set(types))
    prop = particles.create_property("Particle Type")
    for i, name in enumerate(names):
        prop.types.append(ParticleType(id=i + 1, name=name))
    prop[...] = [names.index(t) + 1 for t in types]
    if selection is not None:
        particles.create_property("Selection", data=selection)
    if bonds is not None:
        particles.create_bonds(count=len(bonds)).create_property(
            "Topology", data=np.array(bonds)
        )
    return data


def compute(data, query):
    pipeline = Pipeline(source=StaticSource(data=data))
    pipeline.modifiers.append(MatchMolecule(query=query))
    return pipeline.compute()


def match(data, query):
    result = compute(data, query)
    particles = np.flatnonzero(result.particles.selection).tolist()
    bonds = []
    if result.particles.bonds is not None:
        bonds = np.flatnonzero(result.particles.bonds.selection).tolist()
    attributes = result.attributes
    assert attributes["MatchMolecule.Particles.Selection.Count"] == len(particles)
    assert attributes["MatchMolecule.Bonds.Selection.Count"] == len(bonds)
    return particles, bonds


@pytest.mark.parametrize("query, expected", [("HOH", [0, 1, 2]), ("NN", [])])
def test_previous_selection_is_cleared(query, expected):
    assert match(make_data(*WATER, selection=[0, 0, 0, 1]), query)[0] == expected


def test_only_queried_bonds_are_selected():
    # Distinct types, so that the open query has only one possible match.
    data = make_data(["C", "N", "O"], TRIANGLE)
    assert match(data, "CNO") == ([0, 1, 2], [0, 1])
    assert match(data, "C1NO1") == ([0, 1, 2], [0, 1, 2])


@pytest.mark.parametrize("query", ["C1CC1C1CC1", "C1CC1C2CC2"])
def test_ring_tags(query):
    data = make_data(["C"] * 6, TWO_TRIANGLES)
    assert match(data, query) == ([0, 1, 2, 3, 4, 5], [0, 1, 2, 3, 4, 5, 6])


@pytest.mark.parametrize("query", [" HOH", "HOH ", "H O H", "HO(H)", "H?H"])
def test_equivalent_water_queries(query):
    assert match(make_data(*WATER), query) == ([0, 1, 2], [0, 1])


def test_unbonded_particle():
    assert match(make_data(*WATER), "C") == ([3], [])
    assert match(make_data(["C", "O"], None), "C") == ([0], [])


def test_quoted_names():
    assert match(make_data(["1", "2"], [(0, 1)]), "\"1\"'2'") == ([0, 1], [0])
    assert match(make_data(["C5'", "O"], [(0, 1)]), '"C5\'"O') == ([0, 1], [0])


def test_parallel_bonds():
    assert match(make_data(["C", "O"], [(0, 1), (1, 0)]), "CO") == ([0, 1], [0, 1])


@pytest.mark.parametrize(
    "query, message",
    [
        ("H(O", "never closed"),
        ("HO)H", "unmatched"),
        ("H()O", "empty branch"),
        ("1HO1", "must follow an atom"),
        ("(HO)H", "must follow an atom"),
        ("H1OH", "no partner"),
        ("H11O", "links an atom"),
        ("H1O1", "links an atom"),
        ("H-O", "unexpected character"),
        ('H"O', "unexpected character"),
        ("[]", "expected an atom name or property at position 2"),
        ("[N,]", "expected an atom name or property at position 4"),
        ("[!?]", "expected an atom name or property at position 3"),
        ("[!!H]", "expected an atom name or property at position 3"),
        ("H[O;bonds=2", "at position 2 is never closed"),
        ("[O;foo=2]", "unknown property 'foo' at position 4"),
        ("[bonds]", "expected a comparison after 'bonds'"),
        ("[bonds=]", "expected a number at position 8"),
        ("[bonds=H]", "expected a number at position 8"),
        ("[bonds=-1]", "unexpected character '-' at position 8"),
        ("[N O]", "expected ',', ';', or ']' at position 4"),
        ("[[N]]", "unexpected character"),
        ("[select,C]", "'select' at position 2 cannot be combined"),
        ("[C,select]", "'select' at position 4 cannot be combined"),
        ("[!select]", "'select' at position 3 cannot be combined"),
        ("[select=1]", "'select' at position 2 cannot be combined"),
        ("[select C]", "'select' at position 2 cannot be combined"),
        ("[C;select", "is never closed"),
        ("[select;]", "expected an atom name or property at position 9"),
        ("N]", "unexpected character"),
    ],
)
def test_invalid_query(query, message):
    with pytest.raises(ValueError, match=message):
        parse_query(query)


def test_missing_bonds():
    with pytest.raises(RuntimeError, match="requires bonds"):
        match(make_data(["H", "O"], None), "HO")


def test_undefined_particle_type():
    data = make_data(*WATER)
    data.particles_.particle_types_[3] = 99
    with pytest.raises(RuntimeError, match="Particle 3 has the numeric type ID 99"):
        match(data, "HOH")


@pytest.mark.parametrize(
    "types, bonds, query, expected",
    [
        (*WATER, "HOH", 1),  # symmetric query
        (*WATER, "HO", 2),  # overlapping matches
        (*WATER, "H", 2),
        (*WATER, "NN", 0),
        (["C"] * 3, TRIANGLE, "C1CC1", 1),
        (["C"] * 6, TWO_TRIANGLES, "C1CC1", 2),
    ],
)
def test_match_count(types, bonds, query, expected):
    result = compute(make_data(types, bonds), query)
    assert result.attributes["MatchMolecule.Match.Count"] == expected


# Water (0-2), H3O+ (3-6), and H-N-C (7-9)
MIXED = (
    ["H", "O", "H", "O", "H", "H", "H", "H", "N", "C"],
    [(0, 1), (1, 2), (3, 4), (3, 5), (3, 6), (7, 8), (8, 9)],
)


@pytest.mark.parametrize(
    "query, expected",
    [
        ("H[O;bonds=2]H", [0, 1, 2]),
        ("H[O;!bonds=2]H", [3, 4, 5, 6]),
        ("[N,O]", [1, 3, 8]),
        ("[!H]", [1, 3, 8, 9]),
        ("[!H;!O]", [8, 9]),
        ("[!H,!O]", list(range(10))),
        ("[N,O;bonds<=2]", [1, 8]),
        ("[O,bonds=2]", [1, 3, 8]),
        ("[bonds>2]", [3]),
        ("[bonds>=2]", [1, 3, 8]),
        ("[bonds<2]", [0, 2, 4, 5, 6, 7, 9]),
        ("[!H;bonds!=2]", [3, 9]),
        ("[?;bonds=3]", [3]),
        ("[?]", list(range(10))),
        ("[type=1]", [9]),  # types are numbered alphabetically
        ("[type=1,type=3]", [8, 9]),
        ("[type=99]", []),
        ("H[ 'N' , O ; bonds = 2 ]C", [7, 8, 9]),
    ],
)
def test_bracket_atoms(query, expected):
    assert match(make_data(*MIXED), query)[0] == expected


def test_bracket_atom_with_ring_tag_and_branch():
    data = make_data(["C"] * 6, TWO_TRIANGLES)
    assert match(data, "[C;bonds=3]1CC1")[0] == [0, 1, 2, 3, 4, 5]
    assert match(data, "[C;bonds=3]([C;bonds=3])C") == (
        [0, 1, 2, 3, 4, 5],
        [1, 2, 3, 4, 6],
    )


def test_quoted_names_in_brackets():
    data = make_data(["C5'", "a]b", "bonds"], [(0, 1), (1, 2)])
    assert match(data, "[\"C5'\",'a]b']")[0] == [0, 1]
    assert match(data, "['bonds']")[0] == [2]


def test_bonds_property_counts_parallel_bonds():
    data = make_data(["C", "O"], [(0, 1), (1, 0)])
    assert match(data, "[C;bonds=2]") == ([0], [])


def test_unnamed_types_by_id():
    data = make_data(["H", "O", "H"], [(0, 1), (1, 2)])
    types = data.particles_.particle_types_
    for i in range(len(types.types)):
        types.make_mutable(types.types[i]).name = ""
    assert match(data, "[type=2][type=1]")[0] == [0, 1, 2]


@pytest.mark.parametrize(
    "query, expected",
    [
        ("H[O;select]H", ([1, 3], [])),
        ("[H;select][O;bonds=2;select]H", ([0, 1, 2], [0, 1])),
        ("[H;select]O[H;select]", ([0, 2, 4, 5, 6], [])),
        ("H[select;N]C", ([8], [])),
        ("H[N;select][C;select]", ([8, 9], [6])),
        ("H[select]C", ([8], [])),
        ("[ H , C ; select ]N", ([7, 9], [])),
        ("C[O;select]", ([], [])),
        # Only one of two otherwise equivalent atoms is marked.
        ("O(H)[H;select]", ([0, 2, 4, 5, 6], [])),
    ],
)
def test_select(query, expected):
    assert match(make_data(*MIXED), query) == expected


def test_select_keeps_match_count():
    data = make_data(*MIXED)
    for query in ("HOH", "H[O;select]H"):
        result = compute(data, query)
        assert result.attributes["MatchMolecule.Match.Count"] == 4


def test_select_ring_bonds():
    data = make_data(["C", "N", "O"], TRIANGLE)
    # The bond between C and O is only selected if it is part of the query.
    assert match(data, "[C;select]N[O;select]") == ([0, 2], [])
    assert match(data, "[C;select]1N[O;select]1") == ([0, 2], [2])


def test_type_named_select():
    data = make_data(["select", "C"], [(0, 1)])
    assert match(data, "['select']") == ([0], [])

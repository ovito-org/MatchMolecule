import numpy as np
import pytest
from ovito.data import DataCollection, ParticleType
from ovito.pipeline import Pipeline, StaticSource

from MatchMolecule import MatchMolecule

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
    ],
)
def test_invalid_query(query, message):
    with pytest.raises(ValueError, match=message):
        MatchMolecule.parseQuery(query)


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

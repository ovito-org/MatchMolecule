from itertools import permutations

import numpy as np
import pytest

from MatchMolecule import matcher
from MatchMolecule.matcher import find_matches
from MatchMolecule.query import parse_query

NAMES = {1: "C", 2: "N", 3: "O"}


def run(query, types, topology):
    """Return the result of the search and the list of progress updates."""
    search = find_matches(parse_query(query), np.array(types), NAMES, topology)
    progress = []
    while True:
        try:
            progress.append(next(search))
        except StopIteration as stop:
            particles, bonds, count = stop.value
            return (particles.tolist(), bonds.tolist(), count), progress


def brute_force(names, query_bonds, types, topology):
    """Test all assignments of particles to query atoms. None is the wildcard."""
    bonds_of = {}
    for i, (a, b) in enumerate(topology):
        bonds_of.setdefault(frozenset((a, b)), set()).add(i)
    particles, bonds, groups = set(), set(), set()
    for match in permutations(range(len(types)), len(names)):
        if any(n and NAMES[types[p]] != n for n, p in zip(names, match)):
            continue
        pairs = [frozenset((match[i], match[j])) for i, j in query_bonds]
        if all(p in bonds_of for p in pairs):
            particles.update(match)
            groups.add(frozenset(match))
            bonds.update(*(bonds_of[p] for p in pairs))
    return sorted(particles), sorted(bonds), len(groups)


@pytest.mark.parametrize(
    "query, names, query_bonds",
    [
        ("C", "C", []),
        ("CC", "CC", [(0, 1)]),
        ("CNC", "CNC", [(0, 1), (1, 2)]),
        ("C(C)(C)N", "CCCN", [(0, 1), (0, 2), (0, 3)]),
        ("C(C)(C)C", "CCCC", [(0, 1), (0, 2), (0, 3)]),
        ("????", [None] * 4, [(0, 1), (1, 2), (2, 3)]),
        ("?1??1", [None] * 3, [(0, 1), (1, 2), (0, 2)]),
        ("C1C?C1", ["C", "C", None, "C"], [(0, 1), (1, 2), (2, 3), (0, 3)]),
        ("?12?C1?2", [None, None, "C", None], [(0, 1), (1, 2), (2, 3), (0, 2), (0, 3)]),
        ("N(C?)C", ["N", "C", None, "C"], [(0, 1), (1, 2), (0, 3)]),
    ],
)
def test_random_structures(query, names, query_bonds):
    rng = np.random.default_rng(1)
    num_matches = 0
    for _ in range(40):
        types = rng.choice([1, 1, 2, 3], size=7).tolist()
        # Includes bonds of particles to themselves and duplicate bonds.
        topology = rng.integers(0, 7, size=(rng.integers(0, 16), 2)).tolist()
        expected = brute_force(names, query_bonds, types, topology)
        assert run(query, types, topology)[0] == expected
        num_matches += expected[2]
    assert num_matches > 0


def test_progress(monkeypatch):
    monkeypatch.setattr(matcher, "STEPS_PER_UPDATE", 10)
    topology = [(i, i + 1) for i in range(0, 100, 2)]
    result, progress = run("CC", [1] * 100, topology)
    assert result == (list(range(100)), list(range(50)), 50)
    assert len(progress) > 5
    assert progress == sorted(progress)
    assert 0 <= progress[0] and progress[-1] <= 1


def test_long_query():
    n = 2000
    result, _ = run("C" * n, [1] * n, [(i, i + 1) for i in range(n - 1)])
    assert result == (list(range(n)), list(range(n - 1)), 1)


def test_no_particles():
    assert run("CC", np.empty(0, dtype=int), [])[0] == ([], [], 0)

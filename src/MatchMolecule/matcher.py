"""Search for the atoms and bonds of a query in a structure."""

import operator

import numpy as np

OPERATORS = {
    "=": operator.eq,
    "!=": operator.ne,
    "<": operator.lt,
    "<=": operator.le,
    ">": operator.gt,
    ">=": operator.ge,
}

# Number of search steps between two progress updates
STEPS_PER_UPDATE = 5000


def _candidate_mask(atom, types, type_names, bond_counts):
    """Return a boolean array marking the particles that can be the query atom."""
    mask = np.ones(len(types), dtype=bool)
    for group in atom.groups:
        fulfilled = np.zeros(len(types), dtype=bool)
        for condition in group:
            compare = OPERATORS[condition.operator]
            if condition.property == "name":
                ids = [i for i, n in type_names.items() if compare(n, condition.value)]
                fulfilled |= np.isin(types, ids)
            elif condition.property == "type":
                fulfilled |= compare(types, condition.value)
            else:
                fulfilled |= compare(bond_counts, condition.value)
        mask &= fulfilled
    return mask


def _search_order(neighbors, num_candidates):
    """Order the query atoms such that each one is bonded to a previous one.

    Starts at the atom with the fewest candidates. Atoms with many bonds to previous
    atoms come first, because they exclude the most candidates.
    """
    order = [min(range(len(neighbors)), key=num_candidates.__getitem__)]
    while len(order) < len(neighbors):
        frontier = {n for i in order for n in neighbors[i]}.difference(order)
        order.append(
            min(
                sorted(frontier),
                key=lambda i: (-len(neighbors[i].intersection(order)), num_candidates[i]),
            )
        )
    return order


def find_matches(query, types, type_names, topology):
    """Find all matches of the query.

    Generator that yields its progress and returns the matched particle indices, the
    matched bond indices, and the number of matches. Mappings of the query onto the
    same group of particles count as one match.
    """
    num_particles = len(types)
    topology = np.asarray(topology, dtype=np.int64).reshape(-1, 2)
    bond_counts = np.bincount(topology.ravel(), minlength=num_particles)

    # Neighbor list: The neighbors of particle i are stored in
    # neighbor_list[offsets[i]:offsets[i + 1]]. Periodic systems can have several bonds
    # between two particles or bonds from a particle to itself. Each neighbor is listed
    # once and particles are not their own neighbors.
    a, b = topology[topology[:, 0] != topology[:, 1]].T
    pairs = np.unique(np.concatenate((a * num_particles + b, b * num_particles + a)))
    neighbor_counts = np.bincount(pairs // num_particles, minlength=num_particles)
    offsets = np.concatenate(([0], np.cumsum(neighbor_counts))).tolist()
    neighbor_list = (pairs % num_particles).tolist()

    query_neighbors = [set() for _ in query.atoms]
    for i, j in query.bonds:
        query_neighbors[i].add(j)
        query_neighbors[j].add(i)
    masks = [
        _candidate_mask(atom, types, type_names, bond_counts)
        & (neighbor_counts >= len(neighbors))
        for atom, neighbors in zip(query.atoms, query_neighbors)
    ]
    order = _search_order(query_neighbors, [np.count_nonzero(m) for m in masks])

    # The following lists refer to the query atoms by their position in the order.
    position = {i: k for k, i in enumerate(order)}
    is_candidate = [masks[i].tobytes() for i in order]
    previous = [sorted(position[j] for j in query_neighbors[i]) for i in order]
    previous = [[j for j in p if j < k] for k, p in enumerate(previous)]
    # Swapping equivalent end atoms, like the H atoms in C(H)(H)H, gives the same match.
    # Requiring increasing particle indices finds each of these matches only once.
    lower_bound = []
    last_equivalent = {}
    for k, i in enumerate(order):
        key = k
        if len(query_neighbors[i]) == 1:
            key = (query.atoms[i], *query_neighbors[i])
        lower_bound.append(last_equivalent.get(key))
        last_equivalent[key] = k

    matched_particles = set()
    matched_pairs = set()
    groups = set()

    roots = np.flatnonzero(masks[order[0]]).tolist()
    match = [None] * len(order)  # particle assigned to each query atom
    used = set()
    num_roots = 0
    steps = 0
    # Depth-first search. The stack holds the untested particles for each query atom.
    stack = [iter(roots)]
    while stack:
        k = len(stack) - 1
        steps += 1
        if steps % STEPS_PER_UPDATE == 0:
            yield num_roots / len(roots)
        for particle in stack[-1]:
            if k == 0:
                num_roots += 1
            if not is_candidate[k][particle] or particle in used:
                continue
            if lower_bound[k] is not None and particle < match[lower_bound[k]]:
                continue
            neighbors = neighbor_list[offsets[particle] : offsets[particle + 1]]
            if any(match[j] not in neighbors for j in previous[k][1:]):
                continue
            match[k] = particle
            if k + 1 < len(order):
                used.add(particle)
                parent = match[previous[k + 1][0]]
                stack.append(
                    iter(neighbor_list[offsets[parent] : offsets[parent + 1]])
                )
                break
            matched_particles.update(match)
            groups.add(tuple(sorted(match)))
            for i, js in enumerate(previous):
                for j in js:
                    matched_pairs.add(match[i] * num_particles + match[j])
        else:
            stack.pop()
            if stack:
                used.discard(match[k - 1])

    matched_pairs = np.fromiter(matched_pairs, dtype=np.int64)
    a, b = topology.T
    bonds = np.flatnonzero(
        np.isin(a * num_particles + b, matched_pairs)
        | np.isin(b * num_particles + a, matched_pairs)
    )
    particles = np.array(sorted(matched_particles), dtype=np.int64)
    return particles, bonds, len(groups)

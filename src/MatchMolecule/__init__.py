#### Match Molecule ####
# Match parts of molecules using SMILES like query strings.

import re

import networkx as nx
import numpy as np
from ovito.data import DataCollection
from ovito.pipeline import ModifierInterface
from traits.api import Bool, Str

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
    """,
    re.VERBOSE,
)


class MatchMolecule(ModifierInterface):
    query = Str("", label="Query", ovito_invalidate_cache=False)
    selectParticles = Bool(True, label="Select particles", ovito_invalidate_cache=False)
    selectBonds = Bool(True, label="Select bonds", ovito_invalidate_cache=False)

    @staticmethod
    def tokenizer(query):
        """Yield (kind, value, position) for each token in the query string."""
        pos = 0
        while pos < len(query):
            token = TOKEN_PATTERN.match(query, pos)
            if token is None:
                raise ValueError(
                    f"Invalid query: unexpected character {query[pos]!r} at "
                    f"position {pos + 1}."
                )
            kind = token.lastgroup
            if kind in ("double_quoted", "single_quoted"):
                kind = "atom"
            if kind != "space":
                yield kind, token[token.lastgroup], pos + 1
            pos = token.end()

    @classmethod
    def parseQuery(cls, query):
        """Convert the query string to a graph. Wildcard nodes have the tag None."""
        G = nx.Graph()
        current = None  # atom the next atom, branch, or ring tag is attached to
        branches = []  # (atom to return to, position) of each open parenthesis
        rings = {}  # ring tag -> (atom, position) of each ring still open
        previous = None
        for kind, value, pos in cls.tokenizer(query):
            if kind in ("atom", "wildcard"):
                node = len(G)
                G.add_node(node, tag=value if kind == "atom" else None)
                if current is not None:
                    G.add_edge(current, node)
                current = node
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
                if other == current or G.has_edge(other, current):
                    raise ValueError(
                        f"Invalid query: ring tag {value} at position {pos} links an "
                        "atom to itself or to an atom it is already bonded to."
                    )
                G.add_edge(other, current)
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
        return G

    @staticmethod
    def parseStructure(data, data_cache, frame):
        cache_key = f"molecule_graph_{frame}"
        if cache_key not in data_cache.attributes:
            if "Particle Type" not in data.particles:
                raise RuntimeError("Match Molecule requires particle types.")
            particle_types = data.particles["Particle Type"]
            names = {t.id: t.name for t in particle_types.types}
            undefined = np.setdiff1d(particle_types[...], list(names))
            if len(undefined) > 0:
                type_id = undefined[0]
                index = np.flatnonzero(particle_types[...] == type_id)[0]
                raise RuntimeError(
                    f"Particle {index} has the numeric type ID {type_id}, which is not "
                    "defined in the particle type list. Check the modifiers or scripts "
                    "that assign particle types before Match Molecule."
                )
            G = nx.Graph()
            # Add all particles, so that particles without bonds can be matched too.
            G.add_nodes_from(
                (i, {"tag": names[type_id]})
                for i, type_id in enumerate(particle_types[...].tolist())
            )
            if data.particles.bonds is not None:
                topology = data.particles.bonds.topology[...].tolist()
                for i, (a, b) in enumerate(topology):
                    # Periodic systems can have several bonds between two particles.
                    if G.has_edge(a, b):
                        G.edges[a, b]["bonds"].append(i)
                    else:
                        G.add_edge(a, b, bonds=[i])
                    if i % 1000 == 0:
                        yield i / len(topology)
            data_cache.attributes[cache_key] = G
        return data_cache.attributes[cache_key]

    @staticmethod
    def node_matcher(structure_node, query_node):
        return query_node["tag"] is None or structure_node["tag"] == query_node["tag"]

    @classmethod
    def getMatches(cls, moleculeG, queryG, query, data_cache, frame):
        """Return the matched particle indices, bond indices, and number of matches.

        Mappings of the query onto the same group of particles count as one match.
        """
        cache_key = f"matches_{frame}"
        cached = data_cache.attributes.get(cache_key)
        if cached is None or cached[0] != query:
            matcher = nx.algorithms.isomorphism.GraphMatcher(
                moleculeG, queryG, node_match=cls.node_matcher
            )
            particles = set()
            bonds = set()
            groups = set()
            for match in matcher.subgraph_monomorphisms_iter():
                particles.update(match)
                groups.add(tuple(sorted(match)))
                particle_of = {q: p for p, q in match.items()}
                for a, b in queryG.edges:
                    edge = moleculeG.edges[particle_of[a], particle_of[b]]
                    bonds.update(edge["bonds"])
            cached = (query, sorted(particles), sorted(bonds), len(groups))
            data_cache.attributes[cache_key] = cached
        return cached[1:]

    def modify(
        self, data: DataCollection, frame: int, data_cache: DataCollection, **kwargs
    ):
        query = self.query.strip()
        if not query:
            return
        queryG = self.parseQuery(query)
        has_bonds = data.particles.bonds is not None
        if queryG.number_of_edges() > 0 and not has_bonds:
            raise RuntimeError(
                "Match Molecule requires bonds. Use the Create Bonds modifier to "
                "generate them."
            )
        moleculeG = yield from self.parseStructure(data, data_cache, frame)
        particles, bonds, match_count = self.getMatches(
            moleculeG, queryG, query, data_cache, frame
        )
        data.attributes["MatchMolecule.Match.Count"] = match_count

        if self.selectParticles:
            selection = data.particles_.create_property("Selection")
            selection[...] = 0
            selection[particles] = 1
            data.attributes["MatchMolecule.Particles.Selection.Count"] = len(particles)
        if self.selectBonds:
            if has_bonds:
                bond_selection = data.particles_.bonds_.create_property("Selection")
                bond_selection[...] = 0
                bond_selection[bonds] = 1
            data.attributes["MatchMolecule.Bonds.Selection.Count"] = len(bonds)

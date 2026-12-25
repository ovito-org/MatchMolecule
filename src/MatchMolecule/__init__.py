#### Match Molecule ####
# Match parts of molecules using SMILES like query strings.

import operator

import networkx as nx
import numpy as np
from ovito.data import DataCollection
from ovito.pipeline import ModifierInterface
from traits.api import Bool, Str

from .query import parse_query

OPERATORS = {
    "=": operator.eq,
    "!=": operator.ne,
    "<": operator.lt,
    "<=": operator.le,
    ">": operator.gt,
    ">=": operator.ge,
}


class MatchMolecule(ModifierInterface):
    query = Str("", label="Query", ovito_invalidate_cache=False)
    selectParticles = Bool(True, label="Select particles", ovito_invalidate_cache=False)
    selectBonds = Bool(True, label="Select bonds", ovito_invalidate_cache=False)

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
                (i, {"name": names[type_id], "type": type_id, "bonds": 0})
                for i, type_id in enumerate(particle_types[...].tolist())
            )
            if data.particles.bonds is not None:
                topology = data.particles.bonds.topology[...].tolist()
                for i, (a, b) in enumerate(topology):
                    G.nodes[a]["bonds"] += 1
                    G.nodes[b]["bonds"] += 1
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
        return all(
            any(OPERATORS[c.operator](structure_node[c.property], c.value) for c in g)
            for g in query_node["groups"]
        )

    @classmethod
    def getMatches(cls, moleculeG, parsed_query, query, data_cache, frame):
        """Return the matched particle indices, bond indices, and number of matches.

        Mappings of the query onto the same group of particles count as one match.
        """
        cache_key = f"matches_{frame}"
        cached = data_cache.attributes.get(cache_key)
        if cached is None or cached[0] != query:
            queryG = nx.Graph(parsed_query.bonds)
            for i, atom in enumerate(parsed_query.atoms):
                queryG.add_node(i, groups=atom.groups)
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
        parsed_query = parse_query(query)
        has_bonds = data.particles.bonds is not None
        if parsed_query.bonds and not has_bonds:
            raise RuntimeError(
                "Match Molecule requires bonds. Use the Create Bonds modifier to "
                "generate them."
            )
        moleculeG = yield from self.parseStructure(data, data_cache, frame)
        particles, bonds, match_count = self.getMatches(
            moleculeG, parsed_query, query, data_cache, frame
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

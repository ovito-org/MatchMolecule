#### Match Molecule ####
# Match parts of molecules using SMILES like query strings.

import numpy as np
from ovito.data import DataCollection
from ovito.pipeline import ModifierInterface
from traits.api import Bool, Str

from .matcher import find_matches
from .query import parse_query


class MatchMolecule(ModifierInterface):
    query = Str("", label="Query", ovito_invalidate_cache=False)
    selectParticles = Bool(True, label="Select particles", ovito_invalidate_cache=False)
    selectBonds = Bool(True, label="Select bonds", ovito_invalidate_cache=False)

    @staticmethod
    def getTypes(data):
        """Return the type ID of each particle and a dict of the type names."""
        if "Particle Type" not in data.particles:
            raise RuntimeError("Match Molecule requires particle types.")
        particle_types = data.particles["Particle Type"]
        types = np.array(particle_types)
        names = {t.id: t.name for t in particle_types.types}
        undefined = np.setdiff1d(types, list(names))
        if len(undefined) > 0:
            type_id = undefined[0]
            index = np.flatnonzero(types == type_id)[0]
            raise RuntimeError(
                f"Particle {index} has the numeric type ID {type_id}, which is not "
                "defined in the particle type list. Check the modifiers or scripts "
                "that assign particle types before Match Molecule."
            )
        return types, names

    @classmethod
    def getMatches(cls, data, query, data_cache, frame):
        """Return the matched particle indices, bond indices, and number of matches."""
        cache_key = f"matches_{frame}"
        cached = data_cache.attributes.get(cache_key)
        if cached is None or cached[0] != query:
            parsed_query = parse_query(query)
            topology = np.empty((0, 2), dtype=np.int64)
            if data.particles.bonds is not None:
                topology = np.array(data.particles.bonds.topology)
            elif parsed_query.bonds:
                raise RuntimeError(
                    "Match Molecule requires bonds. Use the Create Bonds modifier to "
                    "generate them."
                )
            types, names = cls.getTypes(data)
            matches = yield from find_matches(parsed_query, types, names, topology)
            cached = (query, *matches)
            data_cache.attributes[cache_key] = cached
        return cached[1:]

    def modify(
        self, data: DataCollection, frame: int, data_cache: DataCollection, **kwargs
    ):
        query = self.query.strip()
        if not query:
            return
        particles, bonds, match_count = yield from self.getMatches(
            data, query, data_cache, frame
        )
        data.attributes["MatchMolecule.Match.Count"] = match_count

        if self.selectParticles:
            selection = data.particles_.create_property("Selection")
            selection[...] = 0
            selection[particles] = 1
            data.attributes["MatchMolecule.Particles.Selection.Count"] = len(particles)
        if self.selectBonds:
            if data.particles.bonds is not None:
                bond_selection = data.particles_.bonds_.create_property("Selection")
                bond_selection[...] = 0
                bond_selection[bonds] = 1
            data.attributes["MatchMolecule.Bonds.Selection.Count"] = len(bonds)

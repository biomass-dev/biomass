import os
from dataclasses import dataclass
from typing import Literal

import numpy as np
from scipy.sparse import csr_matrix, lil_matrix

from .reaction_rules import ReactionRules
from .render import MatchTemplateRenderer


@dataclass
class MatchEngine(ReactionRules, MatchTemplateRenderer):
    """Standalone regex/fuzzy-matching engine.

    Reads a model description file (``create_ode``) and optionally renders it
    as a BioMASS model directory (``render``). This is the machinery formerly
    embedded in ``Text2Model(ReactionRules)``.
    """

    input_txt: str
    similarity_threshold: float = 0.7

    def __post_init__(self) -> None:
        super().__post_init__()  # validates similarity_threshold in (0, 1)
        self.name: str = os.path.splitext(os.path.basename(self.input_txt))[0]
        self.out_dir: str = ""  # set in render()

    def build(self) -> None:
        """Run the matcher: detect rules per line, then cyclic-restriction analysis."""
        self.create_ode()
        self.find_cyclic_reaction_routes()

    def render(
        self, model_dir: str, *, lang: Literal["python", "julia"], copy_template: bool = True
    ) -> None:
        """Write the model directory (template string surgery)."""
        self.lang = lang
        self.out_dir = model_dir
        if lang == "python" and copy_template:
            import shutil
            from pathlib import Path

            shutil.copytree(Path(__file__).parent / "template", model_dir)
        else:
            os.makedirs(os.path.join(model_dir, "name2idx"))

        self._update_parameters()
        self._update_species()
        self._update_diffeq()
        self._update_search_param()
        self._update_observable()
        if self.lang == "julia":
            self._update_problem()

    def adjacency_matrix(self, modifiers_as_edges: bool = True) -> np.ndarray:
        """Directed adjacency matrix (rows = destination, cols = source)."""
        num_species = len(self.species)
        adj_matrix = np.zeros((num_species, num_species))
        indx = {species: num for num, species in enumerate(self.species)}
        for reaction in self.kinetics:
            for product in reaction.products:
                for reactant in reaction.reactants:
                    adj_matrix[indx[product], indx[reactant]] = 1
                if modifiers_as_edges:
                    for modifier in reaction.modifiers:
                        adj_matrix[indx[product], indx[modifier]] = 1
        return adj_matrix

    def stoichiometry_matrix(self) -> csr_matrix:
        """Species x reactions stoichiometry matrix."""
        sm = lil_matrix((len(self.species), len(self.kinetics)), dtype="int")
        for i, reaction in enumerate(self.kinetics):
            for r in reaction.reactants:
                sm[self.species.index(r), i] -= 1
            for p in reaction.products:
                sm[self.species.index(p), i] += 1
        fixed = [self.species.index(fs) for fs in self.fixed_species]
        sm[fixed, :] = 0
        return sm.tocsr()

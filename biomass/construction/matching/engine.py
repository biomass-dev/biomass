import os
from dataclasses import dataclass
from typing import Literal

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
        self.name: str = os.path.splitext(self.input_txt)[0]

    def build(self) -> None:
        """Run the matcher: detect rules per line, then cyclic-restriction analysis."""
        self.create_ode()
        self.find_cyclic_reaction_routes()

    def render(
        self, model_dir: str, *, lang: Literal["python", "julia"], copy_template: bool = True
    ) -> None:
        """Write the model directory (template string surgery)."""
        self.lang = lang
        if lang == "python" and copy_template:
            import shutil
            from pathlib import Path

            shutil.copytree(Path(__file__).parent / "template", model_dir)
        else:
            os.makedirs(os.path.join(f"{self.name}_jl", "name2idx"))

        self._update_parameters()
        self._update_species()
        self._update_diffeq()
        self._update_search_param()
        self._update_observable()
        if self.lang == "julia":
            self._update_problem()

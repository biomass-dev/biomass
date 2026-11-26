"""The Text2Model language parsing pipeline.

The parsing pipeline is the new implementation behind
:meth:`Text2Model.convert<biomass.construction.text2model.Text2Model.convert>`
(``engine="parse"``). It converts a text description of a biochemical
system into an executable BioMASS model in three stages:

.. code-block:: text

   parse(text)          -> syntax.Program    (lexer + recursive-descent parser)
   analyze(program)     -> ir.Model          (the language-agnostic intermediate representation)
   render_model(model)  -> a BioMASS model directory (Jinja templates)

"""

from pathlib import Path

from .analyzer import analyze
from .ir import Model
from .parser import parse
from .reaction_types import (
    DEFAULT_REGISTRY,
    ReactionTypeRegistry,
    ReactionTypeSpec,
    register_word,
)
from .render import render_model

__all__ = [
    "DEFAULT_REGISTRY",
    "ReactionTypeRegistry",
    "ReactionTypeSpec",
    "analyze",
    "parse",
    "parse_and_analyze",
    "register_word",
    "render_model",
]


def parse_and_analyze(
    input_txt: str | Path, registry: ReactionTypeRegistry = DEFAULT_REGISTRY
) -> Model:
    """Parse a model text into an IR model.

    This is a convenience function that combines ``parse`` and ``analyze`` into
    a single step.

    Parameters
    ----------
    input_txt : str or Path
        The model text to parse, or a path to a file containing the model text.
    registry : ReactionTypeRegistry, optional
        The registry of reaction types to use for parsing. Defaults to the
        default registry.
    """
    if isinstance(input_txt, Path) or Path(input_txt).is_file():
        text = Path(input_txt).read_text("utf-8")
    else:
        text = input_txt

    return analyze(parse(text, registry=registry))

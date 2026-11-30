from collections.abc import Callable
from dataclasses import dataclass

from . import ir, syntax
from .rate_equations import hill_rate, mass_action_rate, michaelis_menten_rate


@dataclass
class EquationTypeSpec:
    name: str
    expected_params: set[str]
    rate_equation: Callable[[syntax.Reaction], ir.Reaction]  # names params "{base}{rxn.line}"


EQUATION_REGISTRY: dict[str, EquationTypeSpec] = {}


def register_equation_type(spec: EquationTypeSpec) -> None:
    EQUATION_REGISTRY[spec.name] = spec


register_equation_type(
    EquationTypeSpec(
        name="mass_action",
        expected_params={"kf", "kr"},
        rate_equation=mass_action_rate,
    )
)

register_equation_type(
    EquationTypeSpec(
        name="michaelis_menten",
        expected_params={"V", "K"},
        rate_equation=michaelis_menten_rate,
    )
)

register_equation_type(
    EquationTypeSpec(
        name="hill",
        expected_params={"V", "K", "n", "KF", "nF"},
        rate_equation=hill_rate,
    )
)

from __future__ import annotations

from typing import TYPE_CHECKING

from ..matching.thermodynamic_restrictions import (
    ComplexFormation,
    DuplicateError,
    ThermodynamicRestrictions,
)

if TYPE_CHECKING:
    from .ir import Model

_FORMATION_RULES = {"bind", "dimerize"}
_DISSOCIATION_RULES = {"dissociate"}


def detect_complex_formations(model: Model) -> list[ComplexFormation]:
    """Identify the complex formations (binding/dissociation) in a ``ir.Model``."""
    formations: list[ComplexFormation] = []
    for rxn in model.reactions:
        if rxn.rule in _FORMATION_RULES and len(rxn.products) == 1 and len(rxn.reactants) >= 2:
            formations.append(
                ComplexFormation(
                    rxn_no=rxn.line,
                    components=frozenset(rxn.reactants),
                    complex=rxn.products[0],
                    is_binding=True,
                )
            )
        elif (
            rxn.rule in _DISSOCIATION_RULES and len(rxn.reactants) == 1 and len(rxn.products) >= 2
        ):
            formations.append(
                ComplexFormation(
                    rxn_no=rxn.line,
                    components=frozenset(rxn.products),
                    complex=rxn.reactants[0],
                    is_binding=False,
                )
            )
    return formations


def check_duplicate_formations(model: Model) -> None:
    """Raise :class:`DuplicateError` if two reactions form/break the same complex."""
    seen: dict[tuple[frozenset[str], str], list[int]] = {}
    for formation in detect_complex_formations(model):
        seen.setdefault((formation.components, formation.complex), []).append(formation.rxn_no)
    for lines in seen.values():
        if len(lines) > 1:
            raise DuplicateError(
                "Duplicate binding-dissociation events are detected "
                f"in lines {lines[0]:d} and {lines[1]:d}."
            )


def find_cyclic_reaction_routes(model: Model) -> list[list[str]]:
    """Find reaction routes that form thermodynamic cycles.

    Identify complex formations in ``model`` and pass them to the
    thermodynamic-restriction algorithms in ``ThermodynamicRestrictions``. Each
    returned route lists reaction line numbers, as strings, whose equilibrium
    constants are constrained by detailed balance.

    Parameters
    ----------
    model : Model
        Parsed model to analyze.

    Returns
    -------
    list[list[str]]
        Cyclic routes represented by reaction line numbers; empty if no routes
        are found.

    Raises
    ------
    DuplicateError
        If multiple formations have the same complex and component set.
    """

    formations = [
        ComplexFormation(
            rxn_no=formation.rxn_no,
            components=set(formation.components),
            complex=formation.complex,
            is_binding=formation.is_binding,
        )
        for formation in detect_complex_formations(model)
    ]
    restrictions = ThermodynamicRestrictions()
    restrictions.complex_formations = formations
    restrictions.find_cyclic_reaction_routes()
    return restrictions.restrictions

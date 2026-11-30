from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING

from .syntax import Reaction

if TYPE_CHECKING:
    from .parser import Parser


# base parsing functions
def _parse_subjects_arrow_to_products(
    parser: Parser, subjects: list[str], line: int, reaction_type: str
) -> Reaction:
    """Parse `subjects <arrow> products`."""
    parser.advance()
    reversible = parser.consume_arrow()
    products = parser.parse_species_list()
    return Reaction(reaction_type, subjects, products, reversible=reversible, line=line)


def _parse_enzyme_substrates_arrow_to_products(
    parser: Parser, enzymes: list[str], line: int, reaction_type: str
) -> Reaction:
    """Parse `enzymes verb substrates <arrow> products`."""
    parser.advance()
    substrates = parser.parse_species_list()
    reversible = parser.consume_arrow()
    products = parser.parse_species_list()
    return Reaction(
        reaction_type,
        substrates,
        products,
        enzymes=enzymes,
        reversible=reversible,
        line=line,
    )


def _parse_binging_arrow(
    parser: Parser, subjects: list[str], line: int, reaction_type: str
) -> Reaction:
    """Parse `subjects bind partners <arrow> products`."""
    parser.advance()
    partners = parser.parse_species_list()
    reversible = parser.consume_arrow()
    products = parser.parse_species_list()
    return Reaction(
        reaction_type,
        subjects + partners,
        products,
        reversible=reversible,
        line=line,
    )


def _parse_dimerization_arrow(
    parser: Parser, subjects: list[str], line: int, reaction_type: str
) -> Reaction:
    """Parse `subjects dimerize <arrow> products`."""
    # a dimerization consumes two copies of the monomer: the verb implies the
    # stoichiometry, so the subject must be a single monomer.
    if len(subjects) != 1:
        raise parser._raise_parse_error(
            parser.peek(),
            f"a dimerization takes a single monomer, got {subjects!r}\n"
            "Example: `A dimerizes <--> A2` (not `2 * A dimerizes ...`).",
        )
    parser.advance()
    reversible = parser.consume_arrow()
    products = parser.parse_species_list()
    return Reaction(
        reaction_type,
        subjects * 2,
        products,
        reversible=reversible,
        line=line,
    )


def _parse_transcription(
    parser: Parser, subjects: list[str], line: int, reaction_type: str
) -> Reaction:
    """Parse `subjects transcribe, repressed by repressors <arrow> products`."""
    parser.advance()
    reversible = False  # no arrow
    products = parser.parse_species_list()
    repressors = []
    if parser.check("COMMA"):
        parser.advance()
        parser.expect_ident("repressed")
        parser.expect_ident("by")
        repressors = parser.parse_species_list()

    return Reaction(
        reaction_type,
        [],
        products,
        enzymes=subjects,
        repressors=repressors,
        reversible=reversible,
        line=line,
    )


def _parse_enzyme_targets_as_products(
    parser: Parser, subjects: list[str], line: int, reaction_type: str
) -> Reaction:
    """Parse `enzymes verb products`."""
    parser.advance()
    reversible = False
    products = parser.parse_species_list()

    return Reaction(
        reaction_type,
        [],
        products,
        enzymes=subjects,
        reversible=reversible,
        line=line,
    )


def _parse_enzyme_targets_as_reactants(
    parser: Parser, subjects: list[str], line: int, reaction_type: str
) -> Reaction:
    """Parse `enzymes verb reactants`."""
    parser.advance()
    reversible = False
    reactants = parser.parse_species_list()

    return Reaction(
        reaction_type,
        reactants,
        [],
        enzymes=subjects,
        reversible=reversible,
        line=line,
    )


def _parse_subjects_as_products(
    parser: Parser, subjects: list[str], line: int, reaction_type: str
) -> Reaction:
    """Parse `products verb.`"""
    parser.advance()
    reversible = False

    return Reaction(
        reaction_type,
        [],
        subjects,
        reversible=reversible,
        line=line,
    )


def _parse_subjects_as_reactants(
    parser: Parser, subjects: list[str], line: int, reaction_type: str
) -> Reaction:
    """Parse `reactants verb.`"""
    parser.advance()
    reversible = False

    return Reaction(
        reaction_type,
        subjects,
        [],
        reversible=reversible,
        line=line,
    )


def _parse_translocation(
    parser: Parser, subjects: list[str], line: int, reaction_type: str
) -> Reaction:
    """Parse `subjects translocate (V1, V2) <arrow> products`."""
    while not parser.check("LPAREN", "ARROW", "DOUBLE_ARROW", "NEWLINE", "EOF"):
        parser.advance()

    if parser.check("NEWLINE", "EOF"):
        raise parser._raise_parse_error(
            parser.peek(),
            "expected volume specification or arrow in translocate clause, got end of line\n"
            "Example: `Acyt translocates from cytoplasm to nucleus (Vcyt, Vnuc) <--> Anuc`.",
        )

    if parser.check("LPAREN"):
        parser.advance()
        v1 = float(parser.expect("NUMBER").value)
        parser.expect("COMMA")
        v2 = float(parser.expect("NUMBER").value)
        parser.expect("RPAREN")

        volumes = (v1, v2)
    else:
        volumes = None

    reversible = parser.consume_arrow()
    products = parser.parse_species_list()
    return Reaction(
        reaction_type,
        subjects,
        products,
        reversible=reversible,
        volumes=volumes,
        line=line,
    )


def _parse_enzyme_arrow_products(
    parser: Parser, subjects: list[str], line: int, reaction_type: str
) -> Reaction:
    """Parse `enzymes verb <arrow> products`."""
    parser.advance()
    reversible = parser.consume_arrow()
    products = parser.parse_species_list()

    return Reaction(
        reaction_type,
        [],
        products,
        enzymes=subjects,
        reversible=reversible,
        line=line,
    )


BUILTIN_REACTION_PARSERS: dict[str, Callable[[Parser, list[str], int], Reaction]] = {
    "subjects_arrow_products": _parse_subjects_arrow_to_products,
    "enzyme_substrates_arrow_products": _parse_enzyme_substrates_arrow_to_products,
    "binding_arrow": _parse_binging_arrow,
    "dimerization_arrow": _parse_dimerization_arrow,
    "transcription": _parse_transcription,
    "enzyme_targets_as_products": _parse_enzyme_targets_as_products,
    "enzyme_targets_as_reactants": _parse_enzyme_targets_as_reactants,
    "subjects_as_products": _parse_subjects_as_products,
    "subjects_as_reactants": _parse_subjects_as_reactants,
    "translocation": _parse_translocation,
    "enzyme_arrow_products": _parse_enzyme_arrow_products,
}

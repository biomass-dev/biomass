"""Render expression IR in debug, Python, Julia, or LaTeX notation.

Notations and infix algebra implementations preserve operator precedence
while converting expression trees into target-specific strings.
"""

from dataclasses import dataclass, replace

from . import ir
from .expr_algebra import fold


@dataclass(frozen=True)
class Notation:
    """How IR leaves and the power operator are spelled in generated code."""

    param: str = "p[{name}]"
    # optional alternative for parameters with suffixes
    param_with_suffix: str | None = None
    species: str = "u[{name}]"
    flux: str = "v[{reaction_id}]"
    init: str = "init[{name}]"
    dydt: str = "dydt[{name}]"
    pow_op: str = "**"

    def evolve(self, **changes) -> "Notation":
        return replace(self, **changes)


DEBUG_NOTATION = Notation()
PYTHON_NOTATION = Notation(
    param="x[C.{name}]",
    species="y[V.{name}]",
    init="y0[V.{name}]",
    dydt="dydt[V.{name}]",
    pow_op="**",
)
JULIA_NOTATION = Notation(
    param="p[C.{name}]",
    species="u[V.{name}]",
    init="u0[V.{name}]",
    dydt="du[V.{name}]",
    pow_op="^",
)
PYTHON_OBSERVABLE_NOTATION = PYTHON_NOTATION.evolve(species="sol.y[V.{name}]")
JULIA_OBSERVABLE_NOTATION = JULIA_NOTATION.evolve(species="sol.u[j][V.{name}]")

LATEX_NOTATION = Notation(
    param="{name}",
    param_with_suffix="{base_name}_{{{key}}}",
    species=r"[\mathrm{{{name}}}]",
    flux=r"v_{{{reaction_id}}}",
    init=r"\mathrm{{{name}}}_0",
    dydt=r"\frac{{d[\mathrm{{{name}}}]}}{{dt}}",
    pow_op="^",
)


def format_num(value) -> str:
    return repr(float(value))


Rendered = tuple[str, int]  # (text, precedence)


class InfixAlgebra:
    def __init__(self, notation: Notation = DEBUG_NOTATION):
        self.notation = notation

    @staticmethod
    def _wrap(rendered: Rendered, min_prec: int) -> str:
        text, prec = rendered
        return f"({text})" if prec < min_prec else text

    def num(self, value: float) -> Rendered:
        # a negative literal prints like a Neg, so it needs the same parens
        # (e.g. as a pow base)
        return format_num(value), (ir.NEG if value < 0 else ir.ATOM)

    def param(self, name: str, base_name: str | None = None) -> Rendered:
        if base_name is not None and self.notation.param_with_suffix is not None:
            key = name[len(base_name) :]
            return (
                self.notation.param_with_suffix.format(name=name, base_name=base_name, key=key),
                ir.ATOM,
            )
        return self.notation.param.format(name=name), ir.ATOM

    def species(self, name: str) -> Rendered:
        return self.notation.species.format(name=name), ir.ATOM

    def flux(self, reaction_id: int) -> Rendered:
        return self.notation.flux.format(reaction_id=reaction_id), ir.ATOM

    def neg(self, rendered: Rendered) -> Rendered:
        return f"-{self._wrap(rendered, ir.NEG + 1)}", ir.NEG

    def pow(self, base: Rendered, exponent: Rendered) -> Rendered:
        text = (
            f"{self._wrap(base, ir.POW + 1)} {self.notation.pow_op} {self._wrap(exponent, ir.NEG)}"
        )
        return text, ir.POW

    def binop(self, op: str, left: Rendered, right: Rendered) -> Rendered:
        prec = ir._BIN_PREC[op]
        text = f"{self._wrap(left, prec)} {op} {self._wrap(right, prec + 1)}"
        return text, prec


class LatexAlgebra(InfixAlgebra):
    def __init__(self, notation: Notation = LATEX_NOTATION):
        super().__init__(notation)

    def pow(self, base: Rendered, exponent: Rendered) -> Rendered:
        return f"{self._wrap(base, ir.POW + 1)}^{{{exponent[0]}}}", ir.POW

    def binop(self, op: str, left: Rendered, right: Rendered) -> Rendered:
        prec = ir._BIN_PREC[op]
        if op == "/":
            return rf"\frac{{{left[0]}}}{{{right[0]}}}", ir.ATOM
        if op == "*":
            return rf"{self._wrap(left, prec)} \cdot {self._wrap(right, prec + 1)}", prec
        return super().binop(op, left, right)


PYTHON_ALGEBRA = InfixAlgebra(PYTHON_NOTATION)
PYTHON_OBSERVABLE_ALGEBRA = InfixAlgebra(PYTHON_OBSERVABLE_NOTATION)
JULIA_ALGEBRA = InfixAlgebra(JULIA_NOTATION)
JULIA_OBSERVABLE_ALGEBRA = InfixAlgebra(JULIA_OBSERVABLE_NOTATION)
LATEX_ALGEBRA = LatexAlgebra(LATEX_NOTATION)


def print_expr(expr: ir.Expr, algebra: InfixAlgebra | None = None) -> str:
    if algebra is None:
        algebra = InfixAlgebra()
    return fold(expr, algebra)[0]

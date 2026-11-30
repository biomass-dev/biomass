"""Define a generic algebra and recursive fold for expression IR."""

from typing import Protocol, TypeVar

from . import ir

T = TypeVar("T")


class ExprAlgebra(Protocol[T]):
    def num(self, value: float) -> T:
        pass

    def param(self, name: str, base_name: str | None = None) -> T:
        pass

    def species(self, name: str) -> T:
        pass

    def flux(self, reaction_id: int) -> T:
        pass

    def neg(self, operand: T) -> T:
        pass

    def pow(self, base: T, exponent: T) -> T:
        pass

    def binop(self, op: str, left: T, right: T) -> T:
        pass


def fold(expr: ir.Expr, alg: ExprAlgebra[T]) -> T:
    match expr:
        case ir.Num(value):
            return alg.num(value)
        case ir.ParamRef(name, base_name):
            return alg.param(name, base_name)
        case ir.SpeciesRef(name):
            return alg.species(name)
        case ir.FluxRef(reaction_id):
            return alg.flux(reaction_id)
        case ir.Neg(operand):
            return alg.neg(fold(operand, alg))
        case ir.Pow(base, exponent):
            return alg.pow(fold(base, alg), fold(exponent, alg))
        case ir.BinOp(op, left, right):
            return alg.binop(op, fold(left, alg), fold(right, alg))
    raise TypeError(f"Unknown Expr type: {type(expr).__name__}")

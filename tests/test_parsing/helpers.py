import random

from biomass.construction.parsing import ir

CUSTOM_WORD = "releases"

uA, uB, uC = (ir.SpeciesRef(name=n) for n in "ABC")


def rand_expr(rng: random.Random, depth: int = 4) -> ir.Expr:
    if depth == 0 or rng.random() < 0.2:
        return rng.choice([uA, uB, uC, ir.Num(float(rng.randint(1, 4))), ir.Neg(ir.Num(1.0))])
    kind = rng.choice(["+", "-", "*", "/", "**", "neg"])
    if kind == "neg":
        return ir.Neg(rand_expr(rng, depth - 1))
    if kind == "**":
        return ir.Pow(rand_expr(rng, depth - 1), rand_expr(rng, depth - 1))
    return ir.BinOp(kind, rand_expr(rng, depth - 1), rand_expr(rng, depth - 1))


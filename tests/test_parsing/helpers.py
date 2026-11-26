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


def model_dirname(name: str, lang: str) -> str:
    suffix = "_jl" if lang == "julia" else ""

    return f"{name}{suffix}"


def evaluate(
    expr: ir.Expr,
    species: dict[str, float],
    params: dict[str, float],
    fluxes: dict[int, float] | None = None,
) -> float:
    match expr:
        case ir.Num(value):
            return value
        case ir.ParamRef(_, base_name):
            return params[base_name]
        case ir.SpeciesRef(name):
            return species[name]
        case ir.FluxRef(rid):
            if fluxes is None:
                raise ValueError("fluxes must be provided to evaluate flux references")
            return fluxes[rid]
        case ir.Neg(inner):
            return -evaluate(inner, species, params, fluxes)
        case ir.Pow(base, exp):
            return evaluate(base, species, params, fluxes) ** evaluate(
                exp, species, params, fluxes
            )
        case ir.BinOp(op, left, right):
            a, b = evaluate(left, species, params, fluxes), evaluate(
                right, species, params, fluxes
            )
            return {
                "+": a + b,
                "-": a - b,
                "*": a * b,
                "/": a / b,
            }[op]
        case _:
            raise TypeError(f"unsupported node {type(expr).__name__}")

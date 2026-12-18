"""Compile the IR into an in-memory ODE right-hand side."""

from collections.abc import Callable
from types import SimpleNamespace

from . import ir
from .printing import PYTHON_ALGEBRA, print_expr

__all__ = ["make_rate_callable"]


def make_rate_callable(model: ir.Model) -> Callable[..., list[float]]:
    """Return ``diffeq(t, y, *x)``, built from the same expressions that
    ``render_model`` writes into a Python model."""
    species = model.species_names()
    dydt = model.differential_equations()

    lines = ["def diffeq(t, y, *x):", "    v = {}"]
    lines += [
        f"    v[{r.id}] = {print_expr(r.rate_equation, PYTHON_ALGEBRA)}" for r in model.reactions
    ]
    lines.append(f"    dydt = [0.0] * {len(species)}")
    lines += [f"    dydt[V.{n}] = {print_expr(dydt[n], PYTHON_ALGEBRA)}" for n in species]
    lines.append("    return dydt")

    namespace = {
        "C": SimpleNamespace(**{n: i for i, n in enumerate(model.parameter_names())}),
        "V": SimpleNamespace(**{n: i for i, n in enumerate(species)}),
    }
    exec(compile("\n".join(lines), "<steady_state>", "exec"), namespace)
    return namespace["diffeq"]

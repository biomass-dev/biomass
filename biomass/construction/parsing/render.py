"""Render an analyzed model in a target-specific format.

The renderer converts an :class:`~biomass.construction.parsing.ir.Model` into
Python or Julia model directories, a Markdown model description, or SBML
documents. Target-specific syntax and templates are described by :class:`Target`;
the rendering pipeline itself operates on the language-agnostic IR.
"""

import shutil
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import jinja2

from . import ir
from .printing import (
    JULIA_ALGEBRA,
    JULIA_OBSERVABLE_ALGEBRA,
    LATEX_ALGEBRA,
    PYTHON_ALGEBRA,
    PYTHON_OBSERVABLE_ALGEBRA,
    InfixAlgebra,
    format_num,
    print_expr,
)
from .thermodynamics import check_duplicate_formations

__all__ = [
    "JULIA",
    "PYTHON",
    "TARGETS",
    "Target",
    "render_model",
]

_TEMPLATE_DIR = Path(__file__).parent / "templates"


@dataclass(frozen=True)
class Target:
    name: str  # also the template subdirectory name
    algebra: InfixAlgebra
    observable_algebra: InfixAlgebra
    noop: str  # empty-body statement for conditions
    templates: tuple[str, ...]
    static_files: tuple[Path, ...]
    # (model, target) -> {template name: jinja context}
    context: Callable[[ir.Model, "Target"], dict[str, dict]]
    output_suffix: str | None = None  # optional suffix for single-file targets (e.g. ".md")


def _assign(template: str, rhs: str, **fields) -> str:
    return f"{template.format(**fields)} = {rhs}"


def _condition_statements(
    values: list[tuple[ir.SpeciesRef | ir.ParamRef, ir.Expr]], target: Target
) -> list[str]:
    alg = target.algebra
    statements = []
    for ref, value in values:
        if isinstance(ref, ir.SpeciesRef):
            template = alg.notation.init
        elif isinstance(ref, ir.ParamRef):
            template = alg.notation.param
        else:
            raise TypeError(f"Unknown condition reference: {type(ref.__name__)}")
        statements.append(_assign(template, print_expr(value, alg), name=ref.name))
    return statements or [target.noop]


def constraint_source_params(model: ir.Model) -> dict[str, str]:
    """Map constrained parameter names to the source reaction parameter names."""

    line_of_reaction = {reaction_id: line for line, reaction_id in model.line_to_reaction.items()}
    sources: dict[str, str] = {}
    for param in model.parameters.values():
        target_id = param.constraint_reaction_id
        if target_id is None:
            continue
        # the constrained parameter must come from a built-in reaction
        if not any(
            reaction.rule != "user_defined" and param.name in reaction.parameters
            for reaction in model.reactions
        ):
            raise ValueError(
                f"Cannot find the source reaction of constrained parameter {param.name!r}"
            )
        sources[param.name] = f"{param.base_name}{line_of_reaction[target_id]}"
    return sources


def _constraint_lines(sources: dict[str, str], alg: InfixAlgebra) -> list[str]:
    return [
        _assign(alg.notation.param, alg.notation.param.format(name=src), name=name)
        for name, src in sources.items()
    ]


def _idx_param_lines(model: ir.Model) -> list[str]:
    return [
        (
            f"# C.{name},"
            if (
                param.excluded_from_fitting
                or param.value == 0.0
                or param.constraint_reaction_id is not None
            )
            else f"C.{name},"
        )
        for name, param in model.parameters.items()
    ]


def _shared(model: ir.Model, target: Target) -> dict[str, list[str]]:
    alg = target.algebra
    species_names = model.species_names()
    param_names = model.parameter_names()
    dydt = model.differential_equations()

    constraint_sources = constraint_source_params(model)

    # default to a 'control' condition when none was given to match the previous engine's behavior
    conditions = [
        {"name": name, "statements": _condition_statements(values, target)}
        for name, values in model.simulation.conditions.items()
    ] or [{"name": "control", "statements": [target.noop]}]

    unperturbed = model.simulation.unperturbed
    unperturbed_statements = _condition_statements(unperturbed, target) if unperturbed else []

    return {
        "species_names": species_names,
        "param_names": param_names,
        "flux_lines": [
            _assign(
                alg.notation.flux, print_expr(reaction.rate_equation, alg), reaction_id=reaction.id
            )
            for reaction in model.reactions
        ],
        "diffeq_lines": [
            _assign(alg.notation.dydt, print_expr(dydt[spec], alg), name=spec)
            for spec in species_names
        ],
        "param_lines": [
            _assign(
                alg.notation.param,
                format_num(model.parameters[(constraint_sources.get(param, param))].value),
                name=param,
            )
            + (
                f"  # constrained by {constraint_sources[param]}"
                if param in constraint_sources
                else ""
            )
            for param in param_names
        ],
        "initial_lines": [
            _assign(alg.notation.init, format_num(model.species[spec].initial_value), name=spec)
            for spec in species_names
        ],
        "idx_param_lines": _idx_param_lines(model),
        "constraint_lines": _constraint_lines(constraint_sources, alg),
        "unperturbed_statements": unperturbed_statements,
        "has_unperturbed": bool(unperturbed_statements),
        "conditions": conditions,
        "observables": [
            {"name": obs.name, "expression": print_expr(obs.expression, target.observable_algebra)}
            for obs in model.observables.values()
        ],
    }


def _python_context(model: ir.Model, target: Target) -> dict[str, dict]:
    context = _shared(model, target)
    tspan = model.simulation.tspan
    return {
        "name2idx/parameters.py.j2": {"names": context["param_names"]},
        "name2idx/species.py.j2": {"names": context["species_names"]},
        "reaction_network.py.j2": {"flux_lines": context["flux_lines"]},
        "ode.py.j2": {
            "diffeq_lines": context["diffeq_lines"],
            "param_lines": context["param_lines"],
            "initial_lines": context["initial_lines"],
        },
        "search_param.py.j2": {
            "idx_param_lines": context["idx_param_lines"],
            "constraint_lines": context["constraint_lines"],
        },
        "observable.py.j2": {
            "obs_names": list(model.observables),
            # tspan values are parsed as floats; the generated range() needs ints
            "tspan": (int(tspan[0]), int(tspan[1])),
            "unperturbed_statements": context["unperturbed_statements"],
            "has_unperturbed": context["has_unperturbed"],
            "conditions": context["conditions"],
            "observables": context["observables"],
        },
    }


def _julia_context(model: ir.Model, target: Target) -> dict[str, dict]:
    context = _shared(model, target)
    tspan = model.simulation.tspan
    return {
        "name2idx/parameters.jl.j2": {"names": context["param_names"]},
        "name2idx/species.jl.j2": {"names": context["species_names"]},
        "ode.jl.j2": {
            "flux_lines": context["flux_lines"],
            "diffeq_lines": context["diffeq_lines"],
            "param_lines": context["param_lines"],
            "initial_lines": context["initial_lines"],
        },
        "observable.jl.j2": {"observables": list(model.observables)},
        "simulation.jl.j2": {
            # no int coercion: collect(0.0:dt:120.0) is the previous engine's default
            "t_start": tspan[0],
            "t_end": tspan[1],
            "unperturbed_statements": context["unperturbed_statements"],
            "has_unperturbed": context["has_unperturbed"],
            "condition_names": [cond["name"] for cond in context["conditions"]],
            "conditions": context["conditions"],
            "observables": context["observables"],
        },
        "search_param.jl.j2": {
            "idx_param_lines": context["idx_param_lines"],
            "constraint_lines": context["constraint_lines"],
        },
    }


def _markdown_context(model: ir.Model, target: Target) -> dict[str, dict]:
    context = _shared(model, target)
    return {
        "model.md.j2": {
            "species_names": context["species_names"],
            "param_names": context["param_names"],
            "flux_lines": context["flux_lines"],
            "diffeq_lines": context["diffeq_lines"],
            "reaction_rules": [reaction.rule for reaction in model.reactions],
            "reactants": [", ".join(reaction.reactants) for reaction in model.reactions],
            "products": [", ".join(reaction.products) for reaction in model.reactions],
            "enzymes": [", ".join(reaction.enzymes) for reaction in model.reactions],
            "repressors": [", ".join(reaction.repressors) for reaction in model.reactions],
            "direction": [
                "<-->" if reaction.reversible else "-->" for reaction in model.reactions
            ],
        }
    }


PYTHON = Target(
    name="python",
    algebra=PYTHON_ALGEBRA,
    observable_algebra=PYTHON_OBSERVABLE_ALGEBRA,
    noop="pass",
    templates=(
        "name2idx/parameters.py.j2",
        "name2idx/species.py.j2",
        "reaction_network.py.j2",
        "ode.py.j2",
        "search_param.py.j2",
        "observable.py.j2",
    ),
    static_files=(
        Path("__init__.py"),
        Path("problem.py"),
        Path("README.md"),
        Path("viz.py"),
        Path("name2idx") / "__init__.py",
    ),
    context=_python_context,
)

JULIA = Target(
    name="julia",
    algebra=JULIA_ALGEBRA,
    observable_algebra=JULIA_OBSERVABLE_ALGEBRA,
    noop="# pass",
    templates=(
        "name2idx/parameters.jl.j2",
        "name2idx/species.jl.j2",
        "ode.jl.j2",
        "observable.jl.j2",
        "simulation.jl.j2",
        "search_param.jl.j2",
    ),
    static_files=(
        Path("experimental_data.jl"),
        Path("problem.jl"),
    ),
    context=_julia_context,
)

MARKDOWN = Target(
    name="markdown",
    algebra=LATEX_ALGEBRA,
    observable_algebra=LATEX_ALGEBRA,
    noop="",
    templates=("model.md.j2",),
    static_files=(),
    context=_markdown_context,
    output_suffix=".md",
)

TARGETS = {target.name: target for target in (PYTHON, JULIA, MARKDOWN)}


def _jinja_env(t: Target) -> jinja2.Environment:
    return jinja2.Environment(
        loader=jinja2.FileSystemLoader(_TEMPLATE_DIR / t.name),
        trim_blocks=True,
        lstrip_blocks=True,
        keep_trailing_newline=True,
    )


def _render_into(
    env: jinja2.Environment, template_name: str, dest: Path, single_file: bool, **context
) -> None:
    out_path = dest if single_file else dest / template_name.removesuffix(".j2")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(env.get_template(template_name).render(**context), encoding="utf-8")


def render_model(model: ir.Model, dest: str, lang: str = "python") -> None:
    """Render an analyzed model to Python, Julia, Markdown, or SBML.

    Parameters
    ----------
    model : ir.Model
        The analyzed model to render.
    dest : str
        Destination directory or file path. Parent directories are created as
        needed. Markdown output uses a ``.md`` suffix; all other targets use
        directories; for SBML, one XML file is created per condition.
    lang : {"python", "julia", "markdown", "sbml"}, optional
        Rendering target. The default is ``"python"``.

        * ``"python"``: An executable BioMASS model directory.
        * ``"julia"``: A model directory for BioMASS.jl.
        * ``"markdown"``: A Markdown file containing reactions and differential equations.
        * ``"sbml"``: A directory of SBML Level 3 Version 2 documents, one per condition.

    Raises
    ------
    ValueError
        If ``lang`` is not supported.

    Warnings
    --------
    The SBML rendering (``lang="sbml"``) is an experimental feature and may change in
    future releases. It requires the ``python-libsbml`` package to be installed, which
    is not a default dependency. To install it, run::

        pip install "biomass[sbml]"
    """
    supported = {*TARGETS, "sbml"}
    if lang not in supported:
        raise ValueError(f"lang must be one of {sorted(supported)}, got {lang!r}.")

    # duplicate binding-dissociation events violate the thermodynamic restriction
    check_duplicate_formations(model)

    dest_path = Path(dest)

    if lang == "sbml":
        from .render_sbml import emit_sbml

        dest_path.mkdir(parents=True, exist_ok=True)
        conditions = model.simulation.conditions

        for condition in conditions or [None]:
            stem = condition or "model"
            xml = emit_sbml(
                model,
                model_id=f"{model}_{stem}" if condition else "model",
                condition=condition,
            )
            (dest_path / f"{stem}.xml").write_text(xml, encoding="utf-8")
        return

    target = TARGETS[lang]

    single_file = target.output_suffix is not None
    if single_file:
        dest_path = dest_path.with_suffix(target.output_suffix)

    env = _jinja_env(target)
    contexts = target.context(model, target)
    for template_name in target.templates:
        _render_into(
            env, template_name, dest_path, single_file=single_file, **contexts[template_name]
        )
    for static_file in target.static_files:
        out_path = dest_path / static_file
        out_path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(_TEMPLATE_DIR / target.name / static_file, out_path)

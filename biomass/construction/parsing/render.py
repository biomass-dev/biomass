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

from ..io.fitting_data import FittingData, validate_error_columns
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
    # (model, target, fitting_data) -> {template name: jinja context}
    context: Callable[[ir.Model, "Target", FittingData | None], dict[str, dict]]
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


def _constraint_lines(model: ir.Model, alg: InfixAlgebra) -> list[str]:
    line_of_reaction = {reaction_id: line for line, reaction_id in model.line_to_reaction.items()}
    lines = []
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
        rhs = alg.notation.param.format(name=f"{param.base_name}{line_of_reaction[target_id]}")
        lines.append(_assign(alg.notation.param, rhs, name=param.name))
    return lines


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

    # default to a 'control' condition when none was given to match the previous engine's behavior
    conditions = [
        {"name": name, "statements": _condition_statements(values, target)}
        for name, values in model.simulation.conditions.items()
    ] or [{"name": "control", "statements": [target.noop]}]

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
            _assign(alg.notation.param, format_num(model.parameters[param].value), name=param)
            for param in param_names
        ],
        "initial_lines": [
            _assign(alg.notation.init, format_num(model.species[spec].initial_value), name=spec)
            for spec in species_names
        ],
        "idx_param_lines": _idx_param_lines(model),
        "constraint_lines": _constraint_lines(model, alg),
        "conditions": conditions,
        "observables": [
            {"name": obs.name, "expression": print_expr(obs.expression, target.observable_algebra)}
            for obs in model.observables.values()
        ],
    }


def _sorted_series(data: FittingData, obs_name: str) -> list[tuple[str, list]]:
    """(condition, points) pairs for one observable, sorted by condition name
    for deterministic output."""
    return sorted(
        ((cond, pts) for (obs, cond), pts in data.points.items() if obs == obs_name),
        key=lambda pair: pair[0],
    )


def _time_index(time: float, t0: int) -> int:
    """Convert a CSV time to a simulation-grid index, raising if the time is off-grid."""
    offset = time - t0
    if abs(offset - round(offset)) > 1e-9:
        raise ValueError(
            f"Fitting data time {time} is off the simulation grid "
            f"(tspan starts at {t0} with step 1)."
        )
    return int(round(offset))


def _python_data_blocks(model: ir.Model, data: FittingData | None) -> list[dict]:
    t0 = int(model.simulation.tspan[0])
    blocks = []
    for obs_name in model.observables:
        series = _sorted_series(data, obs_name) if data else []
        if not series:
            continue
        blocks.append(
            {
                "name": obs_name,
                "has_errors": all(p.error is not None for _, pts in series for p in pts),
                "series": [
                    {
                        "condition": cond,
                        "values": [format_num(p.value) for p in pts],
                        "errors": [
                            format_num(p.error if p.error is not None else 0.0) for p in pts
                        ],
                        "timepoints": [_time_index(p.time, t0) for p in pts],
                    }
                    for cond, pts in series
                ],
            }
        )
    return blocks


def _julia_data_blocks(model: ir.Model, data: FittingData | None) -> list[dict]:
    t_start = model.simulation.tspan[0]
    obs_names = list(model.observables)
    blocks = []
    for obs_name in obs_names:
        series = _sorted_series(data, obs_name) if data else []
        if not series:
            continue
        blocks.append(
            {
                "name": obs_name,
                "slot": obs_names.index(obs_name) + 1,
                "has_errors": all(p.error is not None for _, pts in series for p in pts),
                "series": [
                    {
                        "condition": cond,
                        "values": [format_num(p.value) for p in pts],
                        "errors": [
                            format_num(p.error if p.error is not None else 0.0) for p in pts
                        ],
                        "timepoints": [format_num(p.time - t_start) for p in pts],
                    }
                    for cond, pts in series
                ],
            }
        )
    return blocks


def _python_context(
    model: ir.Model, target: Target, fitting_data: FittingData | None = None
) -> dict[str, dict]:
    context = _shared(model, target)
    data_blocks = _python_data_blocks(model, fitting_data)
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
            "conditions": context["conditions"],
            "observables": context["observables"],
            "data_observables": data_blocks,
        },
    }


def _julia_context(
    model: ir.Model, target: Target, fitting_data: FittingData | None = None
) -> dict[str, dict]:
    context = _shared(model, target)
    data_blocks = _julia_data_blocks(model, fitting_data)
    tspan = model.simulation.tspan
    return {
        "experimental_data.jl.j2": {"data_observables": data_blocks},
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
            "condition_names": [cond["name"] for cond in context["conditions"]],
            "conditions": context["conditions"],
            "observables": context["observables"],
        },
        "search_param.jl.j2": {
            "idx_param_lines": context["idx_param_lines"],
            "constraint_lines": context["constraint_lines"],
        },
    }


def _markdown_context(
    model: ir.Model, target: Target, fitting_data: FittingData | None = None
) -> dict[str, dict]:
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
        "experimental_data.jl.j2",
        "name2idx/parameters.jl.j2",
        "name2idx/species.jl.j2",
        "ode.jl.j2",
        "observable.jl.j2",
        "simulation.jl.j2",
        "search_param.jl.j2",
    ),
    static_files=(Path("problem.jl"),),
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


def _validate_fitting_data(model: ir.Model, data: FittingData) -> None:
    validate_error_columns(data)
    t0, t1 = model.simulation.tspan
    conditions = set(model.simulation.conditions) or {"control"}
    for (obs_name, condition), points in data.points.items():
        if obs_name not in model.observables:
            raise ValueError(f"Unknown observable in fitting data: {obs_name!r}")
        if condition not in conditions:
            raise ValueError(f"Unknown condition in fitting data: {condition!r}")
        times = [p.time for p in points]
        if any(b <= a for a, b in zip(times, times[1:])):
            raise ValueError(
                f"Time points for ({obs_name!r}, {condition!r}) must be strictly increasing"
            )
        if not all(t0 <= t <= t1 for t in times):
            raise ValueError(
                f"Time points for ({obs_name!r}, {condition!r}) must lie within tspan ({t0}, {t1})"
            )
        if any(abs(t - round(t)) > 1e-9 for t in times):
            raise ValueError(
                f"Time points for ({obs_name!r}, {condition!r}) must lie on the "
                "simulation grid (integer offsets from tspan start)."
            )


def render_model(
    model: ir.Model, dest: str, lang: str = "python", fitting_data: FittingData | None = None
) -> None:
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
    fitting_data : FittingData, optional
        Experimental data to include in the rendered model. Only used for Python and Julia targets.

    Raises
    ------
    ValueError
        If ``lang`` is not supported, or if ``fitting_data`` is
        inconsistent with the model. The latter includes:

        - an unknown observable or condition
        - an observable that mixes rows with and without an error value
        - time points that are not strictly increasing, that lie outside
          ``tspan``, or that fall off the simulation grid (integer offsets
          from the ``tspan`` start)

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

        model_name = dest_path.name or "model"

        for condition in conditions or [None]:
            stem = condition or "model"
            xml = emit_sbml(
                model,
                model_id=f"{model_name}_{stem}" if condition else model_name,
                condition=condition,
            )
            (dest_path / f"{stem}.xml").write_text(xml, encoding="utf-8")
        return

    if fitting_data is not None and lang in ("python", "julia"):
        _validate_fitting_data(model, fitting_data)

    target = TARGETS[lang]

    single_file = target.output_suffix is not None
    if single_file:
        dest_path = dest_path.with_suffix(target.output_suffix)

    env = _jinja_env(target)
    contexts = target.context(model, target, fitting_data)
    for template_name in target.templates:
        _render_into(
            env, template_name, dest_path, single_file=single_file, **contexts[template_name]
        )
    for static_file in target.static_files:
        out_path = dest_path / static_file
        out_path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(_TEMPLATE_DIR / target.name / static_file, out_path)

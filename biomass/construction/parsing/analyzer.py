from . import ir, syntax
from .equation_types import EQUATION_REGISTRY
from .rate_equations import user_defined_rate
from .reaction_types import DEFAULT_REGISTRY, ReactionTypeRegistry


def _param_key(rxn: syntax.Reaction, param_name: str) -> str:
    """The key under which a reaction's `| ... |` section stores ``param_name``.

    Built-in reactions use base names (``kf``, ``kr``, ``V``, ...) in the
    section while the rate builders append the 1-based line number to get the
    global parameter name. User-defined reactions use the full user-chosen name
    in both.
    """
    if rxn.rule == "user_defined":
        return param_name
    return param_name[: -len(str(rxn.line))]


def _convert_reaction(rxn: syntax.Reaction, registry: ReactionTypeRegistry) -> ir.Reaction:
    reaction_type = registry.get_type(rxn.rule)

    if reaction_type is not None:
        equation_type_spec = EQUATION_REGISTRY.get(reaction_type.default_equation)

        if equation_type_spec is None:
            raise ValueError(
                f"Unknown rate equation type: {reaction_type.default_equation} "
                f"for {reaction_type.name} in line {rxn.line}"
            )

        return equation_type_spec.rate_equation(rxn)
    elif rxn.rule == "user_defined":
        return user_defined_rate(rxn)
    else:
        raise ValueError(f"Unknown reaction type: {rxn.rule} at line {rxn.line}")


def _merge_parameter(
    model: ir.Model,
    name: str,
    spec: syntax.Parameter | None,
    line: int,
    base_name: str,
    defined: set[str],
) -> None:
    """Merge a reaction's parameter into the model's global parameter namespace.

    Parameters are global variables: a name may be *defined* (given a value in
    a `| ... |` section) at most once. Defining it twice with the same value is
    a no-op; defining it twice with different values is an error.
    ``base_name`` is recorded from the reaction that first creates the
    parameter; the defining reaction's base name is authoritative.
    """
    if spec is None:
        if name not in model.parameters:
            model.parameters[name] = ir.Parameter(name=name, base_name=base_name)
        return

    if name in defined:
        if model.parameters[name].value != spec.value:
            raise ValueError(
                f"Line {line}: parameter '{name}' defined with value {spec.value}, "
                f"conflicting with its existing value {model.parameters[name].value}."
            )
        return  # same value: idempotent definition, keep the existing parameter

    # first definition of this name: may replace an earlier undefined reference;
    # the defining reaction's base name is authoritative
    model.parameters[name] = ir.Parameter(
        name=name,
        base_name=base_name,
        value=spec.value,
        excluded_from_fitting=spec.const,
    )
    defined.add(name)


def _add_reactions(
    program: syntax.Program, model: ir.Model, registry: ReactionTypeRegistry
) -> None:
    defined_params: set[str] = set()
    for rxn in program.reactions:
        ir_rxn = _convert_reaction(rxn, registry)
        rxn_id = model.add_reaction(ir_rxn)
        model.line_to_reaction[rxn.line] = rxn_id

        used_keys = set()
        for param_name in ir_rxn.parameters:
            # the section key and the parameter's base name are the same thing
            # (built-in sections store base names; user-defined store full names)
            base_name = _param_key(rxn, param_name)
            used_keys.add(base_name)
            spec = rxn.params.get(base_name)
            _merge_parameter(model, param_name, spec, rxn.line, base_name, defined_params)

        # every parameter defined in the section must be used by the reaction;
        # an unused one is almost always a typo (wrong base name, a param for the
        # wrong reaction, or an @rxn param defined but never referenced) and would
        # otherwise be silently ignored, producing a model with the wrong values
        unused = set(rxn.params) - used_keys
        if unused:
            raise ValueError(
                f"Line {rxn.line}: parameter(s) {', '.join(sorted(unused))} defined "
                f"in the section but not used by the reaction."
            )


def _param_bases(model: ir.Model, ir_rxn: ir.Reaction) -> list[str]:
    """Sorted base names of a reaction's parameters."""
    return sorted(model.parameters[name].base_name for name in ir_rxn.parameters)


def _resolve_constraints(program: syntax.Program, model: ir.Model) -> None:
    """Resolve `| N |` parameter constraints to internal reaction ids.

    ``N`` is a 1-based source line number (user-facing). Resolution happens
    after all reactions are processed so every line->id reference can be
    validated, including references to later lines.
    """
    for rxn in program.reactions:
        ref_line = rxn.param_constrain_line
        if ref_line is None:
            continue

        if rxn.rule == "user_defined":
            raise ValueError(
                f"Line {rxn.line}: parameter constraints are not supported on "
                "user-defined reactions; reference the constrained parameters "
                "directly in the rate expression instead."
            )

        target_id = model.line_to_reaction.get(ref_line)
        if target_id is None:
            raise ValueError(
                f"Line {rxn.line}: parameter constraint references line "
                f"{ref_line}, which does not define a reaction."
            )

        rxn_id = model.line_to_reaction[rxn.line]
        if _param_bases(model, model.reactions[rxn_id - 1]) != _param_bases(
            model, model.reactions[target_id - 1]
        ):
            raise ValueError(
                f"Line {rxn.line} and line {ref_line}: different reaction rules "
                "in parameter constraint."
            )

        for param_name in model.reactions[rxn_id - 1].parameters:
            model.parameters[param_name].constraint_reaction_id = target_id

    constrained_lines = {
        rxn.line for rxn in program.reactions if rxn.param_constrain_line is not None
    }
    for rxn in program.reactions:
        ref_line = rxn.param_constrain_line
        if ref_line is not None and ref_line in constrained_lines:
            if ref_line == rxn.line:
                raise ValueError(
                    f"Line {rxn.line}: reaction cannot be its own parameter constraint source."
                )
            raise ValueError(
                f"Line {rxn.line}: parameter constraints cannot be chained; "
                f"line {ref_line} is already constrained. Reference the root "
                f"reaction line directly instead."
            )


def _add_initial_conditions(program: syntax.Program, model: ir.Model) -> None:
    processed_init_conds = set()
    for init_cond in program.initial_conditions:
        if init_cond.name in processed_init_conds:
            raise ValueError(
                f"Duplicate initial condition for species {init_cond.name} at line {init_cond.line}"
            )

        species = model.get_or_create_species(init_cond.name)
        species.initial_value = init_cond.initial_value
        species.fixed = init_cond.fixed

        processed_init_conds.add(init_cond.name)


def _add_observables(program: syntax.Program, model: ir.Model) -> None:
    for obs in program.observables:
        if obs.name in model.observables:
            raise ValueError(f"Duplicate observable for species {obs.name} at line {obs.line}")

        expr = ir.expr_from_ast(obs.ast_expression)
        model.observables[obs.name] = ir.Observable(name=obs.name, expression=expr)


def _target_label(ref: ir.SpeciesRef | ir.ParamRef) -> str:
    """Return a string label for a target reference, used in cycle error messages."""
    if isinstance(ref, ir.SpeciesRef):
        return f"u[{ref.name}]"
    elif isinstance(ref, ir.ParamRef):
        return f"p[{ref.name}]"
    else:
        raise TypeError(f"Unexpected reference type: {type(ref)}")


def _check_condition_cycles(
    config: syntax.ConditionConfig,
    assignments: list[tuple[ir.SpeciesRef | ir.ParamRef, ir.Expr]],
) -> None:
    """Check for cyclic references in a condition's assignments.

    Raises a ValueError if any assignment references itself or if there is a
    cycle of assignments that reference each other.
    """
    # (kind, name) -> index of the assignment in the list
    assigned_at: dict[tuple[str, str], int] = {}
    for idx, (ref, _) in enumerate(assignments):
        kind = "species" if isinstance(ref, ir.SpeciesRef) else "parameter"
        assigned_at[(kind, ref.name)] = idx

    # dependencies: index -> set of indices of assignments it reads from
    deps = {idx: set() for idx in range(len(assignments))}
    for idx, (_, expr) in enumerate(assignments):
        refs = ir.collect_refs(expr)
        for kind, names in (("parameter", refs["parameters"]), ("species", refs["species"])):
            for name in names:
                dep_idx = assigned_at.get((kind, name))
                if dep_idx is not None:
                    deps[idx].add(dep_idx)

    UNVISITED, VISITING, DONE = 0, 1, 2
    state = [UNVISITED] * len(assignments)
    path = []

    def visit(node: int) -> None:
        if state[node] == DONE:
            return
        if state[node] == VISITING:
            cycle_path = path[path.index(node) :] + [node]

            if len(cycle_path) == 2:
                raise ValueError(
                    f"{_target_label(assignments[node][0])} references itself in "
                    f"simulation configuration {config.name} at line {config.line}"
                )
            else:
                labels = " -> ".join(_target_label(assignments[n][0]) for n in cycle_path)
                raise ValueError(
                    f"Cyclic reference in simulation configuration {config.name} "
                    f"at line {config.line}: {labels}"
                )

        state[node] = VISITING
        path.append(node)
        for dep in deps[node]:
            visit(dep)
        path.pop()
        state[node] = DONE

    for idx in range(len(assignments)):
        visit(idx)


def _condition_group(
    config: syntax.ConditionConfig, model: ir.Model
) -> list[tuple[ir.SpeciesRef | ir.ParamRef, ir.Expr]]:
    condition_config = []
    processed_refs = set()
    for value in config.values:
        ref = value.ref
        ref_kind = "species" if isinstance(ref, syntax.SpeciesRef) else "parameter"
        ref_id = (ref_kind, ref.name)
        if ref_id in processed_refs:
            raise ValueError(
                f"Duplicate reference {ref.name} in simulation configuration "
                f"{config.name} at line {config.line}"
            )

        value_expr = ir.expr_from_ast(value.ast_expression)

        if isinstance(ref, syntax.SpeciesRef):
            species = model.get_or_create_species(ref.name)
            condition_config.append((ir.SpeciesRef(name=species.name), value_expr))
        elif isinstance(ref, syntax.ParamRef):
            param = model.get_or_create_parameter(ref.name)
            condition_config.append(
                (ir.ParamRef(name=param.name, base_name=param.base_name), value_expr)
            )

        processed_refs.add(ref_id)

    # check for cyclic references in the assignments within this condition
    _check_condition_cycles(config, condition_config)

    return condition_config


def _add_sim_configs(program: syntax.Program, model: ir.Model) -> None:
    tspan_config = False
    processed_sim_configs = set()
    for sim in program.sim_configs:
        if isinstance(sim, syntax.TspanConfig):
            if tspan_config:
                raise ValueError(
                    f"Multiple tspan configurations found. Only one is allowed. "
                    f"Error at line {sim.line}"
                )
            tspan_config = True
            model.simulation.tspan = sim.values

        elif isinstance(sim, syntax.ConditionConfig):
            if sim.name in processed_sim_configs:
                raise ValueError(
                    f"Duplicate simulation configuration for {sim.name} at line {sim.line}"
                )

            group = _condition_group(sim, model)
            if sim.name == "unperturbed":
                model.simulation.unperturbed = group
            else:
                model.simulation.conditions[sim.name] = group
            processed_sim_configs.add(sim.name)


def _add_species_and_parameters(program: syntax.Program, model: ir.Model) -> None:
    # Only duplicates between @add lines are errors: species/parameters may also
    # appear in reactions, conditions, or initial conditions.
    added_species = set()
    added_params = set()
    for add in program.adds:
        if add.type == "species":
            if add.name in added_species:
                raise ValueError(f"Duplicate species addition for {add.name} at line {add.line}")
            added_species.add(add.name)
            model.get_or_create_species(add.name)

        elif add.type == "param":
            if add.name in added_params:
                raise ValueError(f"Duplicate parameter addition for {add.name} at line {add.line}")
            added_params.add(add.name)
            model.get_or_create_parameter(add.name)


def analyze(program: syntax.Program) -> ir.Model:
    """Analyze a ``syntax.Program`` into an ``ir.Model``.

    Resolves the reactions (building the rate equations), the parameter
    constraints, the initial conditions, the observables, and the simulation
    configuration into a language-agnostic intermediate representation.

    Parameters
    ----------
    program : syntax.Program
        The parsed program (from :func:`parse`).

    Returns
    -------
    ir.Model
        The analyzed model (species, parameters, reactions, observables, and
        the simulation specification).
    """
    registry = program.registry or DEFAULT_REGISTRY
    model = ir.Model()
    _add_reactions(program, model, registry)
    _resolve_constraints(program, model)
    _add_initial_conditions(program, model)
    _add_observables(program, model)
    _add_sim_configs(program, model)
    _add_species_and_parameters(program, model)
    return model

import re
from collections import Counter

from . import ir
from .expr_algebra import fold

try:
    import libsbml
except ImportError as e:
    raise ImportError(
        "SBML export requires the optional dependency `python-libsbml`. "
        "Install it with `pip install 'biomass[sbml]'`."
    ) from e

_OPS = {
    "+": libsbml.AST_PLUS,
    "-": libsbml.AST_MINUS,
    "*": libsbml.AST_TIMES,
    "/": libsbml.AST_DIVIDE,
}


class _SIds:
    """One SBML SId namespace shared by species, parameters, reactions, rules."""

    def __init__(self):
        self._ids: dict[tuple[str, str], str] = {}
        self._default_compartment_sid: str = "cell"
        self._used: set[str] = {self._default_compartment_sid}

    def get(self, kind: str, name: str) -> str:
        key = (kind, str(name))
        if key not in self._ids:
            base = re.sub(r"[^A-Za-z0-9_]", "_", str(name))
            if not re.match(r"[A-Za-z_]", base):
                base = "_" + base
            sid, i = base, 1
            while sid in self._used:
                i += 1
                sid = f"{base}_{i}"
            self._used.add(sid)
            self._ids[key] = sid
        return self._ids[key]

    def reaction(self, rid: int) -> str:
        return self.get("reaction", f"R{rid}")

    def compartment(self, volume: float) -> str:
        return self.get("compartment", f"V_{volume}")


class _SbmlAst:
    """Algebra: IR expression -> libsbml.ASTNode."""

    def __init__(self, sids: _SIds):
        self.sids = sids
        self.pre_comp: dict[int, str] = {}  # reaction id -> compartment sid

    def _name(self, sid: str) -> libsbml.ASTNode:
        n = libsbml.ASTNode(libsbml.AST_NAME)
        n.setName(sid)
        return n

    def _op(self, kind, *children) -> libsbml.ASTNode:
        n = libsbml.ASTNode(kind)
        for c in children:
            n.addChild(c)
        return n

    def num(self, value):
        n = libsbml.ASTNode(libsbml.AST_REAL)
        n.setValue(float(value))
        return n

    def param(self, name, base_name=None):
        return self._name(self.sids.get("param", name))

    def species(self, name):
        return self._name(self.sids.get("species", name))

    def flux(self, reaction_id):
        return self._op(
            libsbml.AST_DIVIDE,
            self._name(self.sids.reaction(reaction_id)),
            self._name(self.pre_comp[reaction_id]),
        )

    def neg(self, operand):
        return self._op(libsbml.AST_MINUS, operand)

    def pow(self, base, exponent):
        return self._op(libsbml.AST_POWER, base, exponent)

    def binop(self, op, left, right):
        return self._op(_OPS[op], left, right)

    def ref(self, sid):
        return self._name(sid)


class _FreeSpecies:
    """Algebra: IR expression -> set of species names it mentions."""

    def num(self, value):
        return frozenset()

    def param(self, name, base_name=None):
        return frozenset()

    def species(self, name):
        return frozenset({name})

    def flux(self, reaction_id):
        return frozenset()

    def neg(self, operand):
        return operand

    def pow(self, base, exponent):
        return base | exponent

    def binop(self, op, left, right):
        return left | right


def _assign_volumes(model: ir.Model) -> dict[str, float]:
    """species name -> volume of the compartment it lives in."""
    where: dict[str, float] = {}

    def bind(species: str, vol: float, rxn: ir.Reaction):
        if where.setdefault(species, vol) != vol:
            raise ValueError(
                f"Species {species!r} is in volume {where[species]} but reaction "
                f"{rxn.id} places it in volume {vol}"
            )

    bound_species = set()
    for rxn in model.reactions:
        if rxn.volumes is None:
            continue
        v_pre, v_post = rxn.volumes
        for s in rxn.reactants:
            bind(s, v_pre, rxn)
            bound_species.add(s)
        for s in rxn.products:
            bind(s, v_post, rxn)
            bound_species.add(s)

    # iterate again to catch enzymes & repressors that are not reactants or products
    for rxn in model.reactions:
        if rxn.volumes is None:
            continue
        v_pre, v_post = rxn.volumes
        for s in rxn.enzymes:
            if s not in bound_species:
                bind(s, v_pre, rxn)  # assume pre-compartment for enzymes/repressors
                bound_species.add(s)
        for s in rxn.repressors:
            if s not in bound_species:
                bind(s, v_pre, rxn)
                bound_species.add(s)

    return where


def _kinetic_law(
    rxn: ir.Reaction, to_ast: _SbmlAst, comp_pre: str, comp_post: str
) -> libsbml.ASTNode:
    """Amount rate: forward * V_pre - reverse * V_post."""
    law = to_ast.binop("*", fold(rxn.forward_rate_equation, to_ast), to_ast.ref(comp_pre))
    if rxn.reverse_rate_equation is not None:
        back = to_ast.binop("*", fold(rxn.reverse_rate_equation, to_ast), to_ast.ref(comp_post))
        law = to_ast.binop("-", law, back)
    return law


def _apply_condition(m, model, condition, sids, to_ast):
    for target, expr in model.simulation.conditions[condition]:
        kind = "species" if isinstance(target, ir.SpeciesRef) else "param"
        ia = m.createInitialAssignment()
        ia.setSymbol(sids.get(kind, target.name))
        ia.setMath(fold(expr, to_ast))


def emit_sbml(model: ir.Model, model_id: str = "model", condition: str | None = None) -> str:
    """Convert an analyzed model into SBML.

    Warnings
    --------
    This function is still considered experimental and may change in future releases.
    It requires the optional dependency ``python-libsbml`` to be installed::

        pip install "biomass[sbml]"


    Parameters
    ----------
    model : ir.Model
        The analyzed model to convert to SBML.
    model_id : str, optional
        The identifier for the SBML model. Defaults to "model".
    condition : str, optional
        The name of the simulation condition to apply. If provided, the initial
        assignments for species and parameters will be set according to this condition.

    Returns
    -------
    str
        A string representation of the generated SBML Level 3 Version 2 document.

    Raises
    ------
    ValueError
        If the generated SBML document is invalid or if the specified condition
        is not found in the model's simulation conditions.
    """
    doc = libsbml.SBMLDocument(3, 2)
    m = doc.createModel()
    m.setId(re.sub(r"\W", "_", model_id))

    sids = _SIds()
    to_ast = _SbmlAst(sids)

    default_compartment_sid = sids._default_compartment_sid
    comp = m.createCompartment()
    comp.setId(default_compartment_sid)
    comp.setConstant(True)
    comp.setSize(1.0)
    comp.setSpatialDimensions(3)

    where = _assign_volumes(model)
    compartment_sizes = {v for v in where.values()}
    for size in sorted(compartment_sizes):
        comp = m.createCompartment()
        comp.setId(sids.compartment(size))
        comp.setConstant(True)
        comp.setSize(float(size))
        comp.setSpatialDimensions(3)

    comp_of = {s: sids.compartment(v) for s, v in where.items()}
    for sp in model.species.values():
        s = m.createSpecies()
        s.setId(sids.get("species", sp.name))
        s.setName(sp.name)
        if sp.name in where:
            comp_id = comp_of[sp.name]
        else:
            comp_id = default_compartment_sid
            comp_of[sp.name] = default_compartment_sid
        s.setCompartment(comp_id)
        s.setInitialConcentration(float(sp.initial_value))
        s.setHasOnlySubstanceUnits(False)
        s.setBoundaryCondition(sp.fixed)
        s.setConstant(sp.fixed)

    for p in model.parameters.values():
        q = m.createParameter()
        q.setId(sids.get("param", p.name))
        q.setName(p.name)
        q.setValue(float(p.value))
        q.setConstant(True)

    for rxn in model.reactions:
        r = m.createReaction()
        r.setId(sids.reaction(rxn.id))
        if rxn.description:
            r.setName(rxn.description)
        r.setReversible(rxn.reversible)
        r.setFast(False)

        for name, n in Counter(rxn.reactants).items():
            ref = r.createReactant()
            ref.setSpecies(sids.get("species", name))
            ref.setStoichiometry(float(n))
            ref.setConstant(True)
        for name, n in Counter(rxn.products).items():
            ref = r.createProduct()
            ref.setSpecies(sids.get("species", name))
            ref.setStoichiometry(float(n))
            ref.setConstant(True)

        # modifiers: declared enzymes/repressors, plus any other species the
        # rate law reads
        in_rate = fold(rxn.rate_equation, _FreeSpecies())
        stoich = set(rxn.reactants) | set(rxn.products)
        modifiers = (set(rxn.enzymes) | set(rxn.repressors) | in_rate) - stoich
        for name in sorted(modifiers):
            r.createModifier().setSpecies(sids.get("species", name))

        kl = r.createKineticLaw()
        if rxn.volumes is not None:
            comp_pre, comp_post = (sids.compartment(v) for v in rxn.volumes)
        else:
            comp_pre = comp_post = default_compartment_sid
        to_ast.pre_comp[rxn.id] = comp_pre
        kl.setMath(_kinetic_law(rxn, to_ast, comp_pre, comp_post))

    for obs in model.observables.values():
        sid = sids.get("observable", obs.name)
        q = m.createParameter()
        q.setId(sid)
        q.setName(obs.name)
        q.setConstant(False)
        rule = m.createAssignmentRule()
        rule.setVariable(sid)
        rule.setMath(fold(obs.expression, to_ast))

    if condition is not None:
        assert condition in model.simulation.conditions, f"Condition {condition} not found"
        _apply_condition(m, model, condition, sids, to_ast)

    doc.setConsistencyChecks(libsbml.LIBSBML_CAT_UNITS_CONSISTENCY, False)
    doc.checkConsistency()
    errors = [
        doc.getError(i).getMessage()
        for i in range(doc.getNumErrors())
        if doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR
    ]
    if errors:
        raise ValueError("Generated invalid SBML:\n" + "\n".join(errors))

    return libsbml.writeSBMLToString(doc)

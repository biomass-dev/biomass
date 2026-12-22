import ast
import math
from collections import Counter
from collections.abc import Iterator
from dataclasses import dataclass, field, is_dataclass
from dataclasses import fields as dataclass_fields

import numpy as np
from scipy.sparse import csr_matrix, lil_matrix

ADD = 1
MUL = 2
NEG = 3
POW = 4
ATOM = 5

_BIN_PREC = {
    "+": ADD,
    "-": ADD,
    "*": MUL,
    "/": MUL,
}

_AST_OP = {
    "+": ast.Add,
    "-": ast.Sub,
    "*": ast.Mult,
    "/": ast.Div,
}


class Expr:
    @property
    def prec(self) -> int:
        return ATOM

    def __mul__(self, other: "Expr") -> "Expr":
        return BinOp("*", self, as_expr(other))

    def __rmul__(self, other: "Expr") -> "Expr":
        return BinOp("*", as_expr(other), self)

    def __add__(self, other: "Expr") -> "Expr":
        return BinOp("+", self, as_expr(other))

    def __radd__(self, other: "Expr") -> "Expr":
        return BinOp("+", as_expr(other), self)

    def __sub__(self, other: "Expr") -> "Expr":
        return BinOp("-", self, as_expr(other))

    def __rsub__(self, other: "Expr") -> "Expr":
        return BinOp("-", as_expr(other), self)

    def __pow__(self, other: "Expr") -> "Expr":
        return Pow(self, as_expr(other))

    def __rpow__(self, other: "Expr") -> "Expr":
        return Pow(as_expr(other), self)

    def __truediv__(self, other: "Expr") -> "Expr":
        return BinOp("/", self, as_expr(other))

    def __rtruediv__(self, other: "Expr") -> "Expr":
        return BinOp("/", as_expr(other), self)

    def __neg__(self) -> "Expr":
        return Neg(self)

    def __str__(self) -> str:
        from .printing import print_expr

        return print_expr(self)


def as_expr(value: Expr | float) -> Expr:
    if isinstance(value, Expr):
        return value
    if isinstance(value, (int, float)):
        if math.copysign(1, value) < 0:
            return Neg(Num(float(-value)))
        return Num(float(value))
    raise TypeError(f"Cannot convert {value!r} to Expr; expected Expr, int, or float.")


@dataclass(frozen=True)
class Num(Expr):
    value: float

    def __post_init__(self):
        if math.copysign(1, self.value) < 0:
            raise ValueError(
                f"Num must be non-negative, got {self.value}; use Neg(Num(...)) for negative numbers."
            )
        if not math.isfinite(self.value):
            raise ValueError(f"Num must be finite, got {self.value}")


@dataclass(frozen=True)
class ParamRef(Expr):
    name: str
    base_name: str | None = None  # for built-in parameters with line suffixes (e.g., kf25 -> kf)


@dataclass(frozen=True)
class SpeciesRef(Expr):
    name: str


@dataclass(frozen=True)
class FluxRef(Expr):
    reaction_id: int


@dataclass(frozen=True)
class BinOp(Expr):
    op: str
    left: Expr
    right: Expr

    @property
    def prec(self) -> int:
        return _BIN_PREC[self.op]


@dataclass(frozen=True)
class Neg(Expr):
    operand: Expr

    @property
    def prec(self) -> int:
        return NEG


@dataclass(frozen=True)
class Pow(Expr):
    base: Expr
    exponent: Expr

    @property
    def prec(self) -> int:
        return POW


def product(*factors: Expr | float) -> Expr:
    exprs = [as_expr(f) for f in factors]
    out = exprs[0]
    for e in exprs[1:]:
        out = out * e
    return out


def dump(expr: Expr, indent: int = 0) -> str:
    pad = "  " * indent
    if is_dataclass(expr):
        header = f"{pad}{type(expr).__name__}"
        child_exprs = [(f.name, getattr(expr, f.name)) for f in dataclass_fields(expr)]
        # leaf-like fields (str, float) print inline; Expr fields recurse
        inline = [
            f"{name}={value!r}" for name, value in child_exprs if not isinstance(value, Expr)
        ]
        lines = [f"{header}({', '.join(inline)})" if inline else header]
        for name, value in child_exprs:
            if isinstance(value, Expr):
                lines.append(f"{pad}  {name}:")
                lines.append(dump(value, indent + 2))
        return "\n".join(lines)
    return f"{pad}{expr!r}"


def walk(expr: Expr) -> Iterator[Expr]:
    yield expr
    if is_dataclass(expr):
        for dc_field in dataclass_fields(expr):
            value = getattr(expr, dc_field.name)
            if isinstance(value, Expr):
                yield from walk(value)


def collect_refs(expr: Expr) -> dict[str, set[str]]:
    refs = {"parameters": set(), "species": set(), "fluxes": set()}
    for node in walk(expr):
        if isinstance(node, ParamRef):
            refs["parameters"].add(node.name)
        elif isinstance(node, SpeciesRef):
            refs["species"].add(node.name)
        elif isinstance(node, FluxRef):
            refs["fluxes"].add(str(node.reaction_id))
    return refs


def expr_from_ast(node: ast.AST) -> Expr:
    match node:
        case ast.Expression(body=body):
            return expr_from_ast(body)

        case ast.Constant(value=value) if isinstance(value, (int, float)) and not isinstance(
            value, bool
        ):
            return Num(float(value))

        case ast.Subscript(value=ast.Name(id=container), slice=key_node):
            key = _subscript_key(key_node)
            if container == "p":
                return ParamRef(key)
            if container == "u":
                return SpeciesRef(key)
            raise ValueError(f"Unknown subscript target {container!r}; expected 'p' or 'u'")

        case ast.Subscript():
            raise ValueError(f"Malformed subscript in expression: {ast.dump(node)}")

        case ast.BinOp(left=left, op=op, right=right):
            l_exp, r_exp = expr_from_ast(left), expr_from_ast(right)
            match op:
                case ast.Add():
                    return l_exp + r_exp
                case ast.Sub():
                    return l_exp - r_exp
                case ast.Mult():
                    return l_exp * r_exp
                case ast.Div():
                    return l_exp / r_exp
                case ast.Pow():
                    return l_exp**r_exp
                case _:
                    raise ValueError(f"Unsupported operator: {type(op).__name__}")

        case ast.UnaryOp(op=ast.USub(), operand=operand):
            return -expr_from_ast(operand)

        case ast.UnaryOp(op=ast.UAdd(), operand=operand):
            return expr_from_ast(operand)

        case _:
            raise ValueError(f"Unsupported expression node: {ast.dump(node)}")


def ast_from_expr(expr: Expr) -> ast.AST:
    match expr:
        case Num(value):
            return ast.Constant(value)
        case ParamRef(name):
            return ast.Subscript(
                ast.Name("p", ctx=ast.Load()), ast.Name(name, ctx=ast.Load()), ctx=ast.Load()
            )
        case SpeciesRef(name):
            return ast.Subscript(
                ast.Name("u", ctx=ast.Load()), ast.Name(name, ctx=ast.Load()), ctx=ast.Load()
            )
        case FluxRef(reaction_id):
            return ast.Subscript(
                ast.Name("v", ctx=ast.Load()),
                ast.Constant(reaction_id, ctx=ast.Load()),
                ctx=ast.Load(),
            )
        case BinOp(op, left, right):
            return ast.BinOp(ast_from_expr(left), _AST_OP[op](), ast_from_expr(right))
        case Neg(operand):
            return ast.UnaryOp(ast.USub(), ast_from_expr(operand))
        case Pow(base, exponent):
            return ast.BinOp(ast_from_expr(base), ast.Pow(), ast_from_expr(exponent))
        case _:
            raise ValueError(f"Unsupported expression type: {type(expr).__name__}")


def _subscript_key(key_node: ast.AST) -> str:
    match key_node:
        case ast.Name(id=key):
            return key
        case _:
            raise ValueError(f"Subscript key must be a bare name, got: {ast.dump(key_node)}")


@dataclass
class Species:
    name: str
    initial_value: float = 0.0
    fixed: bool = False


@dataclass
class Parameter:
    name: str
    # the name without the 1-based line suffix for built-in parameters
    # (``kf25`` -> ``kf``); equal to ``name`` for user-defined parameters.
    # Recorded by the analyzer so consumers (constraint logic, renderers)
    # don't have to reverse-engineer it from the name.
    base_name: str = ""
    value: float = 1.0
    excluded_from_fitting: bool = False
    constraint_reaction_id: int | None = None


@dataclass
class Reaction:
    id: int = -1  # assigned by Model.add_reaction
    reactants: tuple[str, ...] = ()
    products: tuple[str, ...] = ()
    enzymes: tuple[str, ...] = ()
    repressors: tuple[str, ...] = ()
    parameters: tuple[str, ...] = ()
    volumes: tuple[float, float] | None = None
    forward_rate_equation: Expr | None = None
    reverse_rate_equation: Expr | None = None
    line: int = -1  # source line of reaction; currently not used but retained
    reversible: bool = False
    rule: str = ""
    description: str = ""

    @property
    def rate_equation(self) -> Expr | None:
        forward_eq = self.forward_rate_equation
        reverse_eq = self.reverse_rate_equation
        if forward_eq is None:
            raise ValueError(f"Reaction {self.id} has no forward rate equation")
        if reverse_eq is None:
            return forward_eq
        if self.volumes is not None:
            pre_vol, post_vol = self.volumes
            reverse_eq = reverse_eq * (as_expr(post_vol) / as_expr(pre_vol))
        return forward_eq - reverse_eq


@dataclass
class Observable:
    name: str
    expression: Expr


@dataclass
class SimulationSpec:
    tspan: tuple[int, int] = (0, 100)
    conditions: dict[str, list[tuple[SpeciesRef | ParamRef, Expr]]] = field(default_factory=dict)


@dataclass
class Model:
    """Intermediate representation of a biological signaling model.

    Stores the model's species, parameters, reactios, observables, and
    simulation settings.

    Attributes
    ----------
    species : dict[str, Species]
        Species keyed by name.
    parameters : dict[str, Parameter]
        Parameters keyed by name.
    reactions : list[Reaction]
        Reactions in the model. Reactions added with ``add_reaction`` receive
        1-based IDs.
    observables : dict[str, Observable]
        Observables keyed by name.
    simulation : SimulationSpec
        Simulation settings, including the time span and conditions.
    line_to_reaction : dict[int, int]
        Mapping from source line numbers to reaction IDs.
    """

    species: dict[str, Species] = field(default_factory=dict)
    parameters: dict[str, Parameter] = field(default_factory=dict)
    reactions: list[Reaction] = field(default_factory=list)
    observables: dict[str, Observable] = field(default_factory=dict)
    simulation: SimulationSpec = field(default_factory=SimulationSpec)
    line_to_reaction: dict[int, int] = field(default_factory=dict)

    def get_or_create_species(self, name: str) -> Species:
        if name not in self.species:
            self.species[name] = Species(name=name)
        return self.species[name]

    def get_or_create_parameter(self, name: str) -> Parameter:
        if name not in self.parameters:
            # a parameter not yet created by a reaction or `@add` is treated as
            # user-defined (base == name)
            self.parameters[name] = Parameter(name=name, base_name=name)
        return self.parameters[name]

    def add_reaction(self, reaction: Reaction) -> int:
        for species in (
            *reaction.reactants,
            *reaction.products,
            *reaction.enzymes,
            *reaction.repressors,
        ):
            _ = self.get_or_create_species(species)
        self.reactions.append(reaction)
        reaction.id = len(self.reactions)

        return reaction.id

    def add_parameter(self, parameter: Parameter) -> None:
        self.parameters[parameter.name] = parameter

    def species_names(self) -> list[str]:
        return list(self.species.keys())

    def parameter_names(self) -> list[str]:
        return list(self.parameters.keys())

    def adjacency_matrix(self, modifiers_as_edges: bool = True) -> np.ndarray:
        """Compute the network adjacency matrix.

        ``adj_matrix[i, j] = 1`` if species ``j`` feeds species ``i`` (an edge
        ``species[j] -> species[i]``). Reactants always count as inputs to each
        product; modifiers (enzymes/repressors) count as well when
        ``modifiers_as_edges`` is :obj:`True` (the default).
        """
        names = self.species_names()
        num_species = len(names)
        adj_matrix = np.zeros((num_species, num_species))
        indx = {species: num for num, species in enumerate(names)}
        for reaction in self.reactions:
            for product in reaction.products:
                for reactant in reaction.reactants:
                    adj_matrix[indx[product], indx[reactant]] = 1
                if modifiers_as_edges:
                    for modifier in (*reaction.enzymes, *reaction.repressors):
                        adj_matrix[indx[product], indx[modifier]] = 1
            # a reversible reaction also runs in reverse (products -> reactants)
            if reaction.reversible:
                for reactant in reaction.reactants:
                    for product in reaction.products:
                        adj_matrix[indx[reactant], indx[product]] = 1
                    if modifiers_as_edges:
                        for modifier in (*reaction.enzymes, *reaction.repressors):
                            adj_matrix[indx[reactant], indx[modifier]] = 1
        return adj_matrix

    def stoichiometry_matrix(self) -> csr_matrix:
        """Build the stoichiometry matrix (species x reactions).

        Entries are ``+1``/``-1`` per product/reactant occurrence (multiplicities
        repeat in ``reactants``/``products`` tuples), rows of fixed species are
        zeroed, and ``reversible`` reactions still contribute one column.
        """
        names = self.species_names()
        index = {name: i for i, name in enumerate(names)}
        sm = lil_matrix((len(names), len(self.reactions)), dtype="int")
        for j, rxn in enumerate(self.reactions):
            for r in rxn.reactants:
                sm[index[r], j] -= 1
            for p in rxn.products:
                sm[index[p], j] += 1
        for name in names:
            if self.species[name].fixed:
                sm[index[name], :] = 0
        return sm.tocsr()

    def differential_equations(self) -> dict[str, Expr]:
        """Build symbolic time derivatives for the model's species.

        Each derivative is assembled from reaction flux references, weighted by
        the species' net stoichiometric coefficient. Fixed species and species
        with no net reaction contribution have a zero derivative. For
        translocation reactions, product terms account for the compartment
        volume ratio.

        Returns
        -------
        dict[str, Expr]
            Mapping from each species name to its symbolic time derivative.
        """
        dydt: dict[str, Expr | None] = {name: None for name in self.species}
        for r in self.reactions:
            flux = FluxRef(r.id)
            net = Counter(r.reactants)
            net.subtract(Counter(r.products))
            for name, net_coeff in net.items():
                if net_coeff == 0:
                    continue
                if self.species[name].fixed:
                    continue
                magnitude = abs(net_coeff)
                term = flux if magnitude == 1 else product(magnitude, flux)
                # scale the post-compartment species flux by the
                # compartment-volume ratio (translocation)
                if net_coeff < 0 and r.volumes is not None:
                    pre_vol, post_vol = r.volumes
                    term = term * (as_expr(pre_vol) / as_expr(post_vol))
                if dydt[name] is None:
                    dydt[name] = -term if net_coeff > 0 else term
                elif net_coeff > 0:
                    dydt[name] -= term
                else:
                    dydt[name] += term
        return {
            name: (Num(0.0) if self.species[name].fixed or expr is None else expr)
            for name, expr in dydt.items()
        }

import ast
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .reaction_types import ReactionTypeRegistry


@dataclass
class Observable:
    name: str
    raw_expression: str
    ast_expression: ast.AST
    line: int = -1


@dataclass
class Species:
    name: str
    initial_value: float = 0.0
    fixed: bool = False
    line: int = -1


@dataclass
class Parameter:
    name: str
    value: float
    const: bool = False


@dataclass
class SpeciesRef:
    name: str


@dataclass
class ParamRef:
    name: str


@dataclass
class TspanConfig:
    values: tuple[int, int]
    line: int = -1


@dataclass
class ConditionValue:
    ref: SpeciesRef | ParamRef
    raw_expression: str
    ast_expression: ast.AST


@dataclass
class ConditionConfig:
    name: str
    values: list[ConditionValue]
    line: int = -1


@dataclass
class Add:
    type: str
    name: str
    line: int = -1


@dataclass
class Reaction:
    rule: str
    reactants: list[str]
    products: list[str]
    enzymes: list[str] | None = None
    repressors: list[str] | None = None
    reversible: bool = False
    volumes: tuple[float, float] | None = None
    raw_expression: str | None = None  # for user-defined reactions
    ast_expression: ast.Expression | None = None  # for user-defined reactions
    params: dict[str, Parameter] = field(default_factory=dict)
    param_constrain_line: int | None = None
    line: int = -1


@dataclass
class Program:
    reactions: list[Reaction] = field(default_factory=list)
    initial_conditions: list[Species] = field(default_factory=list)
    observables: list[Observable] = field(default_factory=list)
    sim_configs: list[TspanConfig | ConditionConfig] = field(default_factory=list)
    adds: list[Add] = field(default_factory=list)
    # the registry this program was parsed with (set by `parse()`); None means
    # the process-wide DEFAULT_REGISTRY
    registry: "ReactionTypeRegistry | None" = field(default=None, repr=False)

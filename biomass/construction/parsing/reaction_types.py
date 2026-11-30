from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import TYPE_CHECKING

from .reaction_parsers import BUILTIN_REACTION_PARSERS

if TYPE_CHECKING:
    from .parser import Parser
    from .syntax import Reaction


@dataclass
class ReactionTypeSpec:
    name: str
    trigger_tokens: tuple[str]  # primary word first; order is used by the docs
    parse_fn_key: str
    default_equation: str = "mass_action"
    requires_is: bool = False
    has_arrow: bool = True


_BUILTIN_SPECS: list[ReactionTypeSpec] = [
    ReactionTypeSpec(
        name="catalytic",
        trigger_tokens=(),
        parse_fn_key="enzyme_substrates_arrow_products",
        default_equation="michaelis_menten",
    ),
    ReactionTypeSpec(
        name="state_transition",
        trigger_tokens=(),
        parse_fn_key="subjects_arrow_products",
        default_equation="mass_action",
    ),
    ReactionTypeSpec(
        name="dimerize",
        trigger_tokens=("dimerizes", "dimerize", "homodimerizes", "homodimerize"),
        parse_fn_key="dimerization_arrow",
        default_equation="mass_action",
    ),
    ReactionTypeSpec(
        name="bind",
        trigger_tokens=("binds", "bind"),
        parse_fn_key="binding_arrow",
        default_equation="mass_action",
    ),
    ReactionTypeSpec(
        name="dissociate",
        trigger_tokens=("dissociates", "dissociate", "dissociated"),
        parse_fn_key="subjects_arrow_products",
        default_equation="mass_action",
    ),
    ReactionTypeSpec(
        name="is_phosphorylated",
        trigger_tokens=("phosphorylated",),
        parse_fn_key="subjects_arrow_products",
        default_equation="mass_action",
        requires_is=True,
    ),
    ReactionTypeSpec(
        name="is_dephosphorylated",
        trigger_tokens=("dephosphorylated",),
        parse_fn_key="subjects_arrow_products",
        default_equation="michaelis_menten",
        requires_is=True,
    ),
    ReactionTypeSpec(
        name="phosphorylate",
        trigger_tokens=("phosphorylates", "phosphorylate"),
        parse_fn_key="enzyme_substrates_arrow_products",
        default_equation="michaelis_menten",
    ),
    ReactionTypeSpec(
        name="dephosphorylate",
        trigger_tokens=("dephosphorylates", "dephosphorylate"),
        parse_fn_key="enzyme_substrates_arrow_products",
        default_equation="michaelis_menten",
    ),
    ReactionTypeSpec(
        name="transcribe",
        trigger_tokens=("transcribes", "transcribe"),
        parse_fn_key="transcription",
        default_equation="hill",
        has_arrow=False,
    ),
    ReactionTypeSpec(
        name="synthesize",
        trigger_tokens=(
            "synthesizes",
            "synthesize",
            "produces",
            "produce",
            "increases",
            "increase",
        ),
        parse_fn_key="enzyme_targets_as_products",
        default_equation="mass_action",
        has_arrow=False,
    ),
    ReactionTypeSpec(
        name="is_synthesized",
        trigger_tokens=("synthesized", "produced", "increased"),
        parse_fn_key="subjects_as_products",
        default_equation="mass_action",
        requires_is=True,
        has_arrow=False,
    ),
    ReactionTypeSpec(
        name="degrade",
        trigger_tokens=("degrades", "degrade", "consumes", "consume", "decreases", "decrease"),
        parse_fn_key="enzyme_targets_as_reactants",
        default_equation="mass_action",
        has_arrow=False,
    ),
    ReactionTypeSpec(
        name="is_degraded",
        trigger_tokens=("degraded", "decayed", "consumed", "decreased"),
        parse_fn_key="subjects_as_reactants",
        default_equation="mass_action",
        requires_is=True,
        has_arrow=False,
    ),
    ReactionTypeSpec(
        name="translocate",
        trigger_tokens=("translocates", "translocate", "translocated"),
        parse_fn_key="translocation",
        default_equation="mass_action",
    ),
    ReactionTypeSpec(
        name="is_translated",
        trigger_tokens=("translated",),
        parse_fn_key="enzyme_arrow_products",
        default_equation="mass_action",
        requires_is=True,
    ),
]


class ReactionTypeRegistry:
    """Store reaction type specs, trigger-word mappings, and parser functions.

    The registry supports two lookups used by the parsing pipeline: trigger
    words map to reaction type specs for parsing, and type names map to specs
    for analysis. Each spec is registered under its name and each of its
    trigger words.

    Built-in reaction types and parser functions are registered by default.
    Pass ``builtins=False`` to create an empty registry.
    """

    def __init__(self, builtins: bool = True):
        self._word_to_spec: dict[str, str] = {}
        self._name_to_spec: dict[str, ReactionTypeSpec] = {}
        self._parse_fns: dict[str, Callable[[Parser, list[str], int, str], Reaction]] = {}
        if builtins:
            self._parse_fns = dict(BUILTIN_REACTION_PARSERS)
            for spec in _BUILTIN_SPECS:
                self.register(spec)

    def register(self, spec: ReactionTypeSpec) -> None:
        """Register a reaction type spec under its name and trigger words.

        The spec's ``parse_fn_key`` must refer to a registered parser function.
        Registration fails without changing the registry if the type name or any
        trigger word is already registered, or if the parser key is unknown.

        For additional trigger words for an existing type, use
        :meth:`register_word`.

        Raises:
            ValueError: If the name or a trigger word is already registered, or
                if the parser key is unknown.
        """
        if spec.name in self._name_to_spec:
            raise ValueError(f"Reaction type '{spec.name}' is already registered.")
        for tok in spec.trigger_tokens:
            if tok in self._word_to_spec:
                raise ValueError(f"Reaction word '{tok}' is already registered.")
        if spec.parse_fn_key not in self._parse_fns:
            raise ValueError(
                f"Unknown parse function '{spec.parse_fn_key}'. "
                "Register it first with register_parser()."
            )

        self._name_to_spec[spec.name] = spec
        for tok in spec.trigger_tokens:
            self._word_to_spec[tok] = spec.name

    def unregister(self, name: str) -> None:
        """Remove a reaction type and all trigger words mapped to it.

        Raises:
            ValueError: If no reaction type is registered under ``name``.
        """
        spec = self._name_to_spec.pop(name, None)
        if spec is None:
            raise ValueError(f"Unknown reaction type '{name}'.")
        self._word_to_spec = {word: s for word, s in self._word_to_spec.items() if s != spec.name}

    def unregister_word(self, word: str) -> None:
        """Remove one trigger word without unregistering its reaction type.

        Raises:
            ValueError: If ``word`` is not registered.
        """
        if word not in self._word_to_spec:
            raise ValueError(f"Unknown reaction word '{word}'.")
        del self._word_to_spec[word]

    def register_word(self, mapping: dict[str, list[str]]) -> None:
        """Map additional trigger words to registered reaction types.

        ``mapping`` associates each reaction type name with words to add. For
        example::

            registry.register_word({"dissociate": ["releases"]})

        Raises:
            ValueError: If a type name is unknown or a word is already registered.
        """
        to_add: list[tuple[str, str]] = []
        for name, words in mapping.items():
            spec = self._name_to_spec.get(name)
            if spec is None:
                raise ValueError(f"Unknown reaction type '{name}'.")
            for word in words:  # check everything first: no partial registration
                if word in self._word_to_spec:
                    raise ValueError(f"Reaction word '{word}' is already registered.")
            for word in words:
                to_add.append((word, spec.name))
        for word, spec_name in to_add:
            self._word_to_spec[word] = spec_name

    def register_parse_fn(
        self, parse_fn_key: str, parse_fn: Callable[[Parser, list[str], int, str], Reaction]
    ) -> None:
        """Register a parser function under a key used by reaction type specs.

        The parser calls the function with ``parser``, ``subjects``, ``line``,
        and ``reaction_type`` arguments, and expects a :class:`Reaction` result::

            (parser: Parser, subjects: list[str], line: int, reaction_type: str) -> Reaction

        The key must be unique.

        Raises:
            ValueError: If ``parse_fn_key`` is already registered.
        """
        if parse_fn_key in self._parse_fns:
            raise ValueError(f"Parse function '{parse_fn_key}' is already registered.")
        self._parse_fns[parse_fn_key] = parse_fn

    def restore(self, other: ReactionTypeRegistry) -> None:
        """Replace this registry's mappings with copies of another registry's.

        The lookup dictionaries are copied; the registered specs and parser
        functions themselves are not deep-copied.
        """
        self._word_to_spec = dict(other._word_to_spec)
        self._name_to_spec = dict(other._name_to_spec)
        self._parse_fns = dict(other._parse_fns)

    def get(self, word: str) -> ReactionTypeSpec | None:
        """Return the spec mapped to a trigger word, or ``None`` if unregistered."""
        spec_name = self._word_to_spec.get(word)
        return self._name_to_spec.get(spec_name)

    def get_type(self, name: str) -> ReactionTypeSpec | None:
        """Return the spec registered under a type name, or ``None`` if unknown."""
        return self._name_to_spec.get(name)

    def get_parse_fn(
        self, parse_fn_key: str
    ) -> Callable[[Parser, list[str], int, str], Reaction] | None:
        """Return the parser function for a key, or ``None`` if it is unregistered."""
        return self._parse_fns.get(parse_fn_key)

    def copy(self) -> ReactionTypeRegistry:
        """Return a registry with independent lookup dictionaries and the same entries.

        The registered specs and parser functions are shared with this registry.
        """
        clone = ReactionTypeRegistry(builtins=False)
        clone._word_to_spec = dict(self._word_to_spec)
        clone._name_to_spec = dict(self._name_to_spec)
        clone._parse_fns = dict(self._parse_fns)
        return clone

    def __contains__(self, word: str) -> bool:
        return word in self._word_to_spec


DEFAULT_REGISTRY = ReactionTypeRegistry()


def register_word(mapping: dict[str, list[str]]) -> None:
    """Register trigger words in the process-wide reaction type registry.

    Parameters
    ----------
    mapping : dict[str, list[str]]
        Mapping from registered reaction type names to trigger words to add.

    Raises
    ------
    ValueError
        If a reaction type is unknown or a trigger word is already registered.
        Validation occurs before any words are added.

    This is a convenience wrapper around ``DEFAULT_REGISTRY.register_word`` and
    preserves the existing ``Text2Model.register_word`` call shape.
    """
    DEFAULT_REGISTRY.register_word(mapping)

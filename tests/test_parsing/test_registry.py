import pytest

from biomass.construction.parsing.parser import parse
from biomass.construction.parsing.reaction_parsers import (
    _parse_subjects_arrow_to_products,
)
from biomass.construction.parsing.reaction_types import (
    DEFAULT_REGISTRY,
    ReactionTypeRegistry,
    ReactionTypeSpec,
    register_word,
)

from .helpers import CUSTOM_WORD


class TestRegistry:
    def test_builtin_word_and_type_lookup(self):
        assert DEFAULT_REGISTRY.get("binds") is not None
        assert DEFAULT_REGISTRY.get_type("bind") is not None
        assert "binds" in DEFAULT_REGISTRY
        assert "not_a_word" not in DEFAULT_REGISTRY

    def test_register_word_old_api_shape(self, registry):
        registry.register_word({"dissociate": [CUSTOM_WORD]})
        spec = registry.get(CUSTOM_WORD)
        assert spec is not None
        assert spec.name == "dissociate"
        assert spec is DEFAULT_REGISTRY.get_type("dissociate")

    def test_register_word_unknown_type_raises(self, registry):
        with pytest.raises(ValueError, match="Unknown reaction type"):
            registry.register_word({"nonexistent": ["foo"]})

    def test_register_word_collision_raises(self, registry):
        with pytest.raises(ValueError, match="already registered"):
            registry.register_word({"dissociate": ["binds"]})

    def test_register_word_collision_no_partial_state(self, registry):
        with pytest.raises(ValueError, match="already registered"):
            registry.register_word({"dissociate": ["freshword", "binds"]})
        assert registry.get("freshword") is None

    def test_register_spec_word_collision_raises(self, registry):
        with pytest.raises(ValueError, match="already registered"):
            registry.register(
                ReactionTypeSpec(
                    name="custom_rule", trigger_tokens={"binds"}, parse_fn_key="dissociate"
                )
            )

    def test_register_spec_name_collision_raises(self, registry):
        with pytest.raises(ValueError, match="already registered"):
            registry.register(
                ReactionTypeSpec(
                    name="dissociate", trigger_tokens=set(), parse_fn_key="dissociate"
                )
            )

    def test_unregister_removes_name_and_words(self, registry):
        registry.register_word({"dissociate": [CUSTOM_WORD]})
        registry.unregister("dissociate")
        assert registry.get_type("dissociate") is None
        assert registry.get(CUSTOM_WORD) is None
        assert registry.get("dissociates") is None

    def test_unregister_unknown_raises(self, registry):
        with pytest.raises(ValueError, match="Unknown reaction type"):
            registry.unregister("nonexistent")

    def test_unregister_word(self, registry):
        registry.register_word({"dissociate": [CUSTOM_WORD]})
        registry.unregister_word(CUSTOM_WORD)
        assert registry.get(CUSTOM_WORD) is None
        assert registry.get_type("dissociate") is not None  # the type stays

    def test_unregister_word_unknown_raises(self, registry):
        with pytest.raises(ValueError, match="Unknown reaction word"):
            registry.unregister_word("nonexistent")

    def test_copy_is_isolated(self, registry_with_custom_word):
        assert CUSTOM_WORD in registry_with_custom_word
        assert CUSTOM_WORD not in DEFAULT_REGISTRY

    def test_empty_registry(self):
        registry = ReactionTypeRegistry(builtins=False)
        assert registry.get("binds") is None
        assert registry.get_type("bind") is None


class TestCustomWords:
    def test_registered_word_is_parsed(self, registry_with_custom_word):
        rxn = parse(
            f"ES {CUSTOM_WORD} <--> E and P", registry=registry_with_custom_word
        ).reactions[0]
        assert rxn.rule == "dissociate"
        assert rxn.reactants == ["ES"]
        assert rxn.products == ["E", "P"]

    def test_registered_word_flows_to_analyzer(self, registry_with_custom_word, build_model):
        model = build_model(
            f"E binds S <--> ES | kf=1, kr=2\nES {CUSTOM_WORD} <--> E and P | kf=3, kr=0",
            registry=registry_with_custom_word,
        )
        assert [r.rule for r in model.reactions] == ["bind", "dissociate"]
        assert model.parameters["kf2"].value == 3.0

    def test_custom_spec_with_new_name_flows_to_analyzer(self, registry, build_model):
        # a brand-new reaction type (not just a new word on an existing type)
        # must be resolvable by the analyzer as well as the parser: the
        # custom parse_fn builds reactions carrying the custom rule name
        def _parse_custom_rule(parser, subjects, line, reaction_type):
            return _parse_subjects_arrow_to_products(parser, subjects, line, reaction_type)

        registry.register_parse_fn("custom_rule", _parse_custom_rule)
        registry.register(
            ReactionTypeSpec(
                name="custom_rule", trigger_tokens={"customizes"}, parse_fn_key="custom_rule"
            )
        )
        model = build_model("A customizes <--> B and C", registry=registry)
        assert model.reactions[0].rule == "custom_rule"
        assert model.reactions[0].parameters == ("kf1", "kr1")

    def test_module_register_word_uses_default_registry(self, restore_default_registry):
        word = "reverses"
        register_word({"dissociate": [word]})
        rxn = parse(f"ES {word} <--> E and P").reactions[0]
        assert rxn.rule == "dissociate"

import ast

import pytest

from biomass.construction.parsing.parser import ParseError, parse
from biomass.construction.parsing.reaction_types import (
    DEFAULT_REGISTRY,
    ReactionTypeRegistry,
)
from biomass.construction.parsing.syntax import (
    ConditionConfig,
    ConditionValue,
    ParamRef,
    SpeciesRef,
    TspanConfig,
)


def rxn(text: str):
    return parse(text).reactions[0]


class TestArrowClassification:
    def test_many_to_one_is_bind(self):
        r = rxn("A + B <--> AB")
        assert (r.rule, r.reactants, r.products) == ("bind", ["A", "B"], ["AB"])

    def test_one_to_many_is_dissociate(self):
        r = rxn("AB <--> A + B")
        assert (r.rule, r.reactants, r.products) == ("dissociate", ["AB"], ["A", "B"])

    def test_other_shapes_are_state_transition(self):
        r = rxn("A + B <--> C + D")
        assert (r.rule, r.reactants, r.products) == ("state_transition", ["A", "B"], ["C", "D"])

    def test_zero_as_empty_species_list(self):
        assert rxn("0 --> A").reactants == []
        assert rxn("A --> 0").products == []


class TestFallbacks:
    def test_unknown_verb_falls_back_to_catalytic(self):
        with pytest.warns(UserWarning, match="unrecognized reaction verb"):
            r = rxn("A foo B --> C")
        assert (r.rule, r.enzymes, r.reactants, r.products) == ("catalytic", ["A"], ["B"], ["C"])

    def test_unknown_is_verb_falls_back_to_state_transition(self):
        with pytest.warns(UserWarning, match="unrecognized 'is' clause verb"):
            r = rxn("A is foobar --> B")
        assert (r.rule, r.reactants, r.products) == ("state_transition", ["A"], ["B"])


class TestNameableKeywords:
    def test_u_p_init_as_species_names(self):
        for name in ("u", "p", "init"):
            r = rxn(f"{name} + B <--> {name}B")
            assert r.reactants == [name, "B"]
            assert r.products == [f"{name}B"]

    def test_u_p_init_as_species_with_and_conjunction(self):
        r = rxn("u and B <--> uB")
        assert (r.reactants, r.products) == (["u", "B"], ["uB"])

    def test_u_p_init_as_param_name(self):
        # p[u] is a parameter named 'u'; u[A] is species A; the section defines u
        r = rxn("@rxn A --> B: p[u] * u[A] | u=2")
        assert "u" in r.params and r.params["u"].value == 2.0

    def test_u_p_init_as_initial_condition_name(self):
        # second pipe section: initial value for the species named 'u'
        prog = parse("u + B <--> uB | kf=2 | u=5")
        init = {s.name: s.initial_value for s in prog.initial_conditions}
        assert init == {"u": 5.0}

    def test_u_p_init_as_annotation_names(self):
        prog = parse("A <--> B\n@obs u: u[A]\n@add species p\n@add param init")
        assert [o.name for o in prog.observables] == ["u"]
        assert [(a.type, a.name) for a in prog.adds] == [("species", "p"), ("param", "init")]

    def test_u_p_init_as_sim_condition_refs(self):
        prog = parse("u + B <--> uB\n@sim condition c: init[u] = 3; p[kf1] = 0.1")
        config = prog.sim_configs[0]
        refs = [value.ref.name for value in config.values]
        assert "u" in refs

    def test_other_keywords_stay_reserved(self):
        for name in ("is", "and", "to", "sim", "obs", "const"):
            with pytest.raises(ParseError):
                rxn(f"{name} + B <--> {name}B")


class TestPipeSections:
    def test_param_values(self):
        r = rxn("A <--> B | kf=1.5, kr=0.25")
        assert set(r.params) == {"kf", "kr"}
        assert r.params["kf"].value == 1.5
        assert r.params["kr"].value == 0.25
        assert not r.params["kf"].const

    def test_const_param(self):
        r = rxn("A <--> B | const kf=1.5")
        assert r.params["kf"].const is True

    def test_param_constraint_reference(self):
        r = rxn("A <--> B | 5")
        assert r.param_constrain_line == 5
        assert r.params == {}

    def test_initial_condition_section(self):
        prog = parse("A <--> B | kf=1 | fixed A=1.0, B=2.0\nC <--> D | kr=2 | C=3.0")
        ics = prog.initial_conditions
        assert [(s.name, s.initial_value, s.fixed) for s in ics] == [
            ("A", 1.0, True),
            ("B", 2.0, False),
            ("C", 3.0, False),
        ]
        assert "kf" in prog.reactions[0].params


class TestAnnotations:
    def test_obs(self):
        prog = parse("@obs X: u[A] + u[B]")
        obs = prog.observables[0]
        assert obs.name == "X"
        assert obs.raw_expression == "u[A] + u[B]"

    def test_obs_invalid_expression_node(self):
        with pytest.raises(ParseError, match="invalid node Call"):
            parse("@obs X: f(u[A])")

    def test_obs_invalid_syntax(self):
        with pytest.raises(ParseError, match="invalid node Compare"):
            parse("@obs X: u[A] < u[B]")

    def test_rxn_user_defined(self):
        prog = parse("@rxn A --> B: p[k] * u[A]")
        rxn_ = prog.reactions[0]
        assert rxn_.rule == "user_defined"
        assert rxn_.reactants == ["A"]
        assert rxn_.products == ["B"]
        assert rxn_.raw_expression == "p[k] * u[A]"

    def test_rxn_requires_colon(self):
        with pytest.raises(ParseError, match="expected COLON"):
            parse("@rxn A --> B u[A]")

    def test_sim_tspan(self):
        prog = parse("@sim tspan: [0, 100]")
        (config,) = prog.sim_configs
        assert isinstance(config, TspanConfig)
        assert list(config.values) == [0.0, 100.0]

    def test_sim_tspan_requires_two_values(self):
        with pytest.raises(ParseError, match="expected COMMA"):
            parse("@sim tspan: [0]")

    def test_sim_condition(self):
        prog = parse("@sim condition C: init[A]=1.0; p[kf]=0.1")
        (config,) = prog.sim_configs
        assert isinstance(config, ConditionConfig)
        assert config.name == "C"
        assert len(config.values) == 2

    def test_sim_condition_requires_bracketed_reference(self):
        with pytest.raises(ParseError, match="expected LBRACKET"):
            parse("@sim condition C: init A = 1")

    def test_sim_condition_unknown_reference(self):
        with pytest.raises(ParseError, match="invalid reference"):
            parse("@sim condition C: foo[A]=1")

    def test_sim_unperturbed(self):
        prog = parse("@sim unperturbed: p[Ligand]=0")
        (config,) = prog.sim_configs
        assert config.name == "unperturbed"

    def test_sim_unknown_kind(self):
        with pytest.raises(ParseError, match="expected 'tspan', 'unperturbed', or 'condition'"):
            parse("@sim foo: [0, 1]")

    def test_add_species_and_param(self):
        prog = parse("@add species A\n@add param k")
        assert [(a.type, a.name) for a in prog.adds] == [("species", "A"), ("param", "k")]

    def test_add_unknown_type(self):
        with pytest.raises(ParseError, match="unknown add type"):
            parse("@add foo A")

    def test_unknown_annotation(self):
        with pytest.raises(ParseError, match="unknown annotation '@foo'"):
            parse("@foo bar")


class TestSynDirective:
    def test_basic_registration(self):
        prog = parse("@syn releases: dissociate\nES releases <--> E and P")
        assert "releases" in prog.registry
        assert prog.reactions[0].rule == "dissociate"

    def test_multiple_words_one_line(self):
        prog = parse(
            "@syn releases, frees: dissociate\n"
            "ES releases <--> E and P\n"
            "ES2 frees <--> E2 and P2"
        )
        assert "releases" in prog.registry
        assert "frees" in prog.registry
        assert prog.reactions[0].rule == "dissociate"
        assert prog.reactions[1].rule == "dissociate"

    def test_no_leak_into_default_registry(self):
        assert "releases" not in DEFAULT_REGISTRY
        parse("@syn releases: dissociate\nES releases <--> E and P")
        assert "releases" not in DEFAULT_REGISTRY

    def test_no_leak_into_custom_registry(self):
        custom = ReactionTypeRegistry()
        assert "releases" not in custom
        prog = parse("@syn releases: dissociate\nES releases <--> E and P", registry=custom)
        assert "releases" not in custom
        assert "releases" in prog.registry

    def test_registry_not_copied_without_syn(self):
        prog = parse("A + B <--> AB")
        assert prog.registry is DEFAULT_REGISTRY

    def test_unknown_type_raises(self):
        with pytest.raises(ParseError, match="Unknown reaction type 'not_a_type'"):
            parse("@syn releases: not_a_type\nES releases <--> E and P")

    def test_word_collision_raises(self):
        # 'binds' is already registered for 'bind'
        with pytest.raises(ParseError, match="already registered"):
            parse("@syn binds: dissociate\nA binds B <--> AB")

    def test_requires_colon(self):
        with pytest.raises(ParseError):
            parse("@syn releases dissociate\nES releases <--> E and P")

    @pytest.mark.filterwarnings("ignore:.*unrecognized.*:UserWarning")
    def test_define_before_use(self):
        # a @syn after the reaction line that uses the word is too late: the
        # verb is unregistered at parse time and the line falls back to catalytic
        # and fails to parse
        with pytest.raises(ParseError):
            parse("ES releases <--> E and P\n@syn releases: dissociate")


class TestProgram:
    def test_comments_are_ignored(self):
        prog = parse("# a comment\nA + B <--> AB\n# another\nAB <--> A + B")
        assert len(prog.reactions) == 2

    def test_line_numbers_are_stored(self):
        prog = parse("# comment\nA + B <--> AB\n\nAB <--> A + B")
        assert [r.line for r in prog.reactions] == [2, 4]

    @pytest.mark.filterwarnings("ignore:.*unrecognized.*:UserWarning")
    def test_missing_arrow_raises(self):
        with pytest.raises(ParseError, match="expected a name"):
            parse("A foo")

    def test_incomplete_param_section_raises(self):
        with pytest.raises(ParseError, match="expected EQUALS"):
            parse("A <--> B | kf")

    def test_empty_program(self):
        prog = parse("")
        assert prog.reactions == []


class TestStoichiometry:
    def test_coefficient_reactant(self):
        prog = parse("2 * A + B --> C")
        assert prog.reactions[0].reactants == ["A", "A", "B"]
        assert prog.reactions[0].products == ["C"]

    def test_coefficient_product(self):
        prog = parse("A --> 2 * B")
        assert prog.reactions[0].reactants == ["A"]
        assert prog.reactions[0].products == ["B", "B"]

    def test_coefficient_both_sides(self):
        prog = parse("3 * A --> 2 * B")
        assert prog.reactions[0].reactants == ["A", "A", "A"]
        assert prog.reactions[0].products == ["B", "B"]

    def test_unit_coefficient(self):
        prog = parse("1 * A + B --> C")
        assert prog.reactions[0].reactants == ["A", "B"]

    def test_empty_list_sentinel_regression(self):
        prog = parse("A --> 0")
        assert prog.reactions[0].reactants == ["A"]
        assert prog.reactions[0].products == []

    @pytest.mark.parametrize("text", ["A + 0 * B --> C", "-1 * A --> B", "A --> 2.5 * B"])
    def test_non_positive_integer_coefficient_raises(self, text):
        with pytest.raises(ParseError, match="a species coefficient must be a positive integer"):
            parse(text)

    def test_number_without_star_raises(self):
        with pytest.raises(ParseError, match="expected STAR"):
            parse("2 A --> B")

    def test_stray_star_after_empty_list_raises(self):
        # the `0` sentinel consumes the leading number; the stray `*` is then an
        # unexpected token
        with pytest.raises(ParseError, match="expected a reaction verb or arrow"):
            parse("0 * A --> B")


class TestConditionValues:
    def test_bare_number_stored_as_ast(self):
        prog = parse("@sim condition c: p[kf] = 0.1")
        config = prog.sim_configs[0]
        value = config.values[0]
        assert isinstance(value, ConditionValue)
        assert isinstance(value.ref, ParamRef)
        assert value.ref.name == "kf"
        assert value.raw_expression == "0.1"

        assert isinstance(value.ast_expression.body, ast.Constant)

    def test_init_ref_stored_as_ast(self):
        prog = parse("@sim condition c: init[A] = 100")
        config = prog.sim_configs[0]
        value = config.values[0]
        assert isinstance(value.ref, SpeciesRef)
        assert value.ref.name == "A"

    def test_arithmetic_expression_stored_as_ast(self):
        prog = parse("@sim condition c: p[kf] = 2 * p[kj]")
        config = prog.sim_configs[0]
        value = config.values[0]
        assert value.raw_expression == "2 * p[kj]"

        assert isinstance(value.ast_expression.body, ast.BinOp)

    def test_multiple_groups_semicolon_separated(self):
        prog = parse("@sim condition c: init[A] = 1; p[kf] = 2; p[kj] = 3")
        config = prog.sim_configs[0]
        assert len(config.values) == 3
        assert [v.raw_expression for v in config.values] == ["1", "2", "3"]

    def test_missing_value_raises(self):
        with pytest.raises(ParseError, match="expected a value after '='"):
            parse("@sim condition c: p[kf] =")

    def test_invalid_expression_raises(self):
        with pytest.raises(SyntaxError, match="invalid raw expression"):
            parse("@sim condition c: p[kf] = @bad")

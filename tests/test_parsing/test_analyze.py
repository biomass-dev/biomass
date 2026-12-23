import pytest

from biomass.construction.parsing import ir, syntax
from biomass.construction.parsing.analyzer import analyze
from biomass.construction.parsing.reaction_types import ReactionTypeSpec


class TestReactionConversion:
    def test_ids_are_assigned(self, build_model):
        model = build_model("A + B <--> AB\nAB <--> A + B")
        assert [r.id for r in model.reactions] == [1, 2]

    @pytest.mark.filterwarnings("ignore:.*unrecognized.*:UserWarning")
    def test_unrecognized_is_verb_falls_back_to_state_transition(self, build_model):
        model = build_model("A is banged --> B")
        assert model.reactions[0].rule == "state_transition"
        assert set(model.parameters) == {"kf1"}

    @pytest.mark.parametrize(
        "text",
        [
            "Kin phosphorylates Sub <--> pSub | V=2, K=3",
            "TF hills Gene <--> mRNA | V=2, K=3, n=2",
            "@rxn A <--> B: p[k1] * u[A] | k1=2",
        ],
    )
    def test_reversible_irreversible_warns(self, text, build_model, registry):
        if "hills" in text:
            # no built-in rules map to Hill and use an arrow, so we register one for this test
            registry.register(
                ReactionTypeSpec(
                    name="hill_test",
                    trigger_tokens=("hills",),
                    parse_fn_key="enzyme_substrates_arrow_products",
                    default_equation="hill",
                )
            )

        with pytest.warns(UserWarning, match="reversible"):
            model = build_model(text, registry=registry)
        r = model.reactions[0]
        assert r.reverse_rate_equation is None
        assert r.reversible is False


class TestParameterCreation:
    def test_param_value_from_section(self, build_model):
        model = build_model("A + B <--> AB | kf=2, kr=3")
        assert model.parameters["kf1"].value == 2.0
        assert model.parameters["kr1"].value == 3.0

    def test_param_names_use_line_number(self, build_model):
        model = build_model("# comment\nA + B <--> AB | kf=2\nC <--> D | kf=3")
        assert model.parameters["kf2"].value == 2.0
        assert model.parameters["kf3"].value == 3.0
        assert "kf1" not in model.parameters
        assert model.parameters["kf2"].base_name == "kf"
        assert model.parameters["kr2"].base_name == "kr"
        assert model.parameters["kf3"].base_name == "kf"

    def test_base_name_for_condition_created_param(self, build_model):
        model = build_model("A + B <--> AB\n@sim condition c: p[kf1] = 5")
        assert model.parameters["kf1"].base_name == "kf"
        model2 = build_model("A + B <--> AB\n@sim condition c: p[extra] = 5")
        assert model2.parameters["extra"].base_name == "extra"

    def test_const_excluded_from_fitting(self, build_model):
        model = build_model("A + B <--> AB | const kf=2")
        assert model.parameters["kf1"].excluded_from_fitting is True
        assert model.parameters["kr1"].excluded_from_fitting is False

    def test_user_defined_params_are_global_variables(self, build_model):
        model = build_model("@rxn A --> B: p[k1] * u[A]\n@rxn C --> D: p[k1] * u[C] | k1=2.5")
        assert model.parameters["k1"].value == 2.5

    def test_user_defined_param_values_and_const(self, build_model):
        model = build_model("@rxn A --> B: p[V1] * u[A] / (p[K1] + u[A]) | const V1=2.2, K1=0.5")
        assert model.parameters["V1"].value == 2.2
        assert model.parameters["V1"].excluded_from_fitting is True
        assert model.parameters["K1"].value == 0.5
        assert model.parameters["K1"].excluded_from_fitting is False
        assert model.parameters["V1"].base_name == "V1"
        assert model.parameters["K1"].base_name == "K1"

    def test_parameter_redefinition_conflict_raises(self, build_model):
        with pytest.raises(ValueError, match="conflicting"):
            build_model("@rxn A --> B: p[k1] * u[A] | k1=1.0\n@rxn C --> D: p[k1] * u[C] | k1=2.0")

    def test_parameter_redefinition_same_value_allowed(self, build_model):
        model = build_model(
            "@rxn A --> B: p[k1] * u[A] | k1=1.0\n@rxn C --> D: p[k1] * u[C] | k1=1.0"
        )
        assert model.parameters["k1"].value == 1.0

    def test_unused_section_param_raises(self, build_model):
        with pytest.raises(ValueError, match="not used by the reaction"):
            build_model("A + B <--> AB | kf=2, foo=3")

    def test_unused_section_param_user_defined_raises(self, build_model):
        with pytest.raises(ValueError, match="not used by the reaction"):
            build_model("@rxn A --> B: p[V1] * u[A] | V1=2.2, K1=0.5")


class TestSpecies:
    def test_species_created_from_reactions(self, build_model):
        model = build_model("A + B <--> AB")
        assert set(model.species) == {"A", "B", "AB"}

    def test_initial_condition_sets_value_and_fixed(self, build_model):
        model = build_model("A + B <--> AB | kf=1 | fixed A=5, B=7")
        assert model.species["A"].initial_value == 5.0
        assert model.species["A"].fixed is True
        assert model.species["B"].initial_value == 7.0
        assert model.species["B"].fixed is False

    def test_duplicate_initial_condition_raises(self, build_model):
        with pytest.raises(ValueError, match="Duplicate initial condition"):
            build_model("A <--> B | kf=1 | A=1\nC <--> D | kf=2 | A=2")


class TestObservables:
    def test_observable_expression(self, build_model):
        model = build_model("A + B <--> AB\n@obs total: u[A] + u[B]")
        assert "total" in model.observables
        assert model.observables["total"].expression == ir.BinOp(
            "+", ir.SpeciesRef("A"), ir.SpeciesRef("B")
        )

    def test_observable_with_param(self, build_model):
        model = build_model("A + B <--> AB\n@obs scaled: u[A] * p[kf1]")
        assert model.observables["scaled"].expression == ir.BinOp(
            "*", ir.SpeciesRef("A"), ir.ParamRef("kf1")
        )

    def test_observable_duplicate_raises(self, build_model):
        with pytest.raises(ValueError, match="Duplicate observable"):
            build_model("A <--> B\n@obs X: u[A]\n@obs X: u[B]")

    def test_observable_bad_subscript_target_raises(self, build_model):
        with pytest.raises(ValueError, match="Unknown subscript target"):
            build_model("A <--> B\n@obs X: q[A]")

    def test_observable_bad_subscript_key_raises(self, build_model):
        with pytest.raises(ValueError, match="Malformed subscript"):
            build_model("A <--> B\n@obs X: u[A][1]")


class TestSimulationConfigs:
    def test_tspan(self, build_model):
        model = build_model("A <--> B\n@sim tspan: [0, 100]")
        assert list(model.simulation.tspan) == [0.0, 100.0]

    def test_multiple_tspan_raises(self, build_model):
        with pytest.raises(ValueError, match="Multiple tspan"):
            build_model("A <--> B\n@sim tspan: [0, 1]\n@sim tspan: [0, 2]")

    def test_condition_with_species_and_param(self, build_model):
        model = build_model("A <--> B | kf=1\n@sim condition C: init[A]=1.0; p[kf1]=0.1")
        cond = model.simulation.conditions["C"]
        refs = [ref.name for ref, _ in cond]
        assert "A" in refs
        assert "kf1" in refs

    def test_unperturbed_condition(self, build_model):
        model = build_model("A <--> B\n@sim unperturbed: p[Ligand]=1")
        unperturbed = model.simulation.unperturbed
        assert len(unperturbed) == 1
        assert unperturbed[0][0].name == "Ligand"
        assert unperturbed[0][1].value == 1.0
        assert "unperturbed" not in model.simulation.conditions

    def test_duplicate_unperturbed_condition_raises(self, build_model):
        with pytest.raises(ValueError, match="Duplicate simulation configuration"):
            build_model("A <--> B\n@sim unperturbed: p[Ligand]=1\n@sim unperturbed: p[Ligand]=2")

    def test_cyclic_unperturbed_condition_raises(self, build_model):
        with pytest.raises(ValueError, match="Cyclic reference"):
            build_model("A <--> B\n@sim unperturbed: p[kf] = 2 * p[kr]; p[kr] = 3 * p[kf]")

        with pytest.raises(ValueError, match="Cyclic reference"):
            build_model("A <--> B\n@sim unperturbed: init[A] = 2 * u[B]; init[B] = 3 * u[A]")

        with pytest.raises(ValueError, match="Cyclic reference"):
            build_model(
                "A <--> B\n@sim unperturbed: p[kf] = 2 * p[kr]; p[kr] = 3 * p[kj]; p[kj] = 4 * p[kf]"
            )

    def test_duplicate_condition_raises(self, build_model):
        with pytest.raises(ValueError, match="Duplicate simulation configuration"):
            build_model("A <--> B\n@sim condition C: init[A]=1\n@sim condition C: init[A]=2")

    def test_duplicate_reference_in_condition_raises(self, build_model):
        with pytest.raises(ValueError, match="Duplicate reference"):
            build_model("A <--> B\n@sim condition C: init[A]=1; init[A]=2")

    def test_unknown_reference_in_condition_does_not_raise(self, build_model):
        model = build_model("A <--> B\n@sim condition C: init[C]=1; p[X]=0.1")
        assert "C" in model.simulation.conditions
        assert "C" in model.species
        assert "X" in model.parameters

    def test_value_converted_to_ir_expr(self, build_model):
        model = build_model("@sim condition c: p[kf] = 2 * p[kj]; init[A] = 3.0")
        conds = model.simulation.conditions["c"]
        by_ref = {ref.name: val for ref, val in conds}

        assert by_ref["kf"] == ir.BinOp("*", ir.Num(2.0), ir.ParamRef("kj"))
        assert by_ref["A"] == ir.Num(3.0)

    def test_condition_with_init_in_rhs_raises(self, build_model):
        with pytest.raises(ValueError, match="Unknown subscript target 'init'"):
            build_model("@sim condition c: p[kf] = init[A]")

    def test_self_referential_condition_raises(self, build_model):
        with pytest.raises(ValueError, match="references itself"):
            build_model("@sim condition c: p[kf] = 2 * p[kf]")

        with pytest.raises(ValueError, match="references itself"):
            build_model("@sim condition c: init[A] = u[A] + 1")

    def test_cyclic_condition_raises(self, build_model):
        with pytest.raises(ValueError, match="Cyclic reference"):
            build_model("@sim condition c: p[kf] = 2 * p[kr]; p[kr] = 3 * p[kf]")

        with pytest.raises(ValueError, match="Cyclic reference"):
            build_model("@sim condition c: init[A] = 2 * u[B]; init[B] = 3 * u[A]")

        with pytest.raises(ValueError, match="Cyclic reference"):
            build_model(
                "@sim condition c: p[kf] = 2 * p[kr]; p[kr] = 3 * p[kj]; p[kj] = 4 * p[kf]"
            )

    def test_acyclic_condition_within_group_does_not_raise(self, build_model):
        model = build_model("@sim condition c: init[A] = 1; init[B] = u[A]")
        assert "c" in model.simulation.conditions

    def test_cyclic_condition_across_conditions_does_not_raise(self, build_model):
        model = build_model(
            "@sim condition c1: p[kf] = 2 * p[kr]\n@sim condition c2: p[kr] = 4 * p[kf]"
        )
        assert "c1" in model.simulation.conditions
        assert "c2" in model.simulation.conditions

    def test_cycle_detection_differentiates_between_init_and_param(self, build_model):
        model = build_model("@sim condition c1: p[kf] = 2 * p[kr]; init[kr] = 2 * p[kf]")
        assert "c1" in model.simulation.conditions


class TestAdds:
    def test_add_species(self, build_model):
        model = build_model("A <--> B\n@add species Z")
        assert "Z" in model.species

    def test_add_param(self, build_model):
        model = build_model("A <--> B\n@add param Z")
        assert "Z" in model.parameters

    def test_add_existing_species_raises(self, build_model):
        with pytest.raises(ValueError, match="Duplicate species addition"):
            build_model("A <--> B\n@add species Z\n@add species Z")

    def test_duplicate_add_param_raises(self, build_model):
        model = build_model("A <--> B\n@add param kf1")
        assert "kf1" in model.parameters
        model = build_model("A <--> B\n@add param P1\n@add param P2")
        assert "P1" in model.parameters
        assert "P2" in model.parameters
        with pytest.raises(ValueError, match="Duplicate parameter addition"):
            build_model("A <--> B\n@add param Z\n@add param Z")

    def test_add_existing_param_does_not_raise(self, build_model):
        model = build_model("A <--> B | kf=1\n@add param kf1")
        assert "kf1" in model.parameters


class TestUnknownReactionType:
    def test_unknown_rule_raises(self, build_model):
        prog = syntax.Program(reactions=[syntax.Reaction("nonexistent", ["A"], ["B"])])
        with pytest.raises(ValueError, match="Unknown reaction type"):
            analyze(prog)


class TestLineToReaction:
    def test_line_maps_to_id(self, build_model):
        model = build_model("A + B <--> AB\n# comment\nAB <--> A + B")
        assert model.line_to_reaction == {1: 1, 3: 2}

    def test_constraint_references_line_not_id(self, build_model):
        model = build_model("A <--> B | kf=1\n# comment\nC <--> D | 1")
        assert model.line_to_reaction == {1: 1, 3: 2}
        assert model.parameters["kf3"].constraint_reaction_id == 1
        assert model.parameters["kr3"].constraint_reaction_id == 1
        assert model.parameters["kf1"].constraint_reaction_id is None


class TestParameterConstraints:
    def test_constraint_resolves_to_reaction_id(self, build_model):
        model = build_model("A <--> B | kf=1\nC <--> D | 1 | C=0")
        assert model.parameters["kf2"].constraint_reaction_id == 1
        assert model.parameters["kr2"].constraint_reaction_id == 1
        assert model.parameters["kf2"].excluded_from_fitting is False

    def test_constraint_invalid_line_raises(self, build_model):
        with pytest.raises(ValueError, match="does not define a reaction"):
            build_model("A <--> B\nC <--> D | 99")

    def test_constraint_rule_mismatch_raises(self, build_model):
        with pytest.raises(ValueError, match="different reaction rules"):
            build_model("A <--> B | kf=1\nKin phosphorylates C --> D | 1")

    def test_user_defined_constraint_raises(self, build_model):
        with pytest.raises(ValueError, match="user-defined"):
            build_model("A <--> B\n@rxn C --> D: p[k1] * u[C] | 1")

    def test_self_constraint_source_raises(self, build_model):
        with pytest.raises(ValueError, match="cannot be its own parameter constraint source"):
            build_model("A <--> B | 1")

    def test_chained_constraints_backward_reference_raises(self, build_model):
        with pytest.raises(ValueError, match="cannot be chained"):
            build_model("A <--> B\nC <--> D | 1\nE <--> F | 2")

    def test_chained_constraints_forward_reference_raises(self, build_model):
        with pytest.raises(ValueError, match="cannot be chained"):
            build_model("A <--> B | 2\nC <--> D | 3\nE <--> F")

    def test_constraint_to_unconstrained_line_accepted(self, build_model):
        model = build_model("A <--> B | kf=1, kr=2\nC <--> D | 1")
        assert model.parameters["kf2"].constraint_reaction_id == 1


class TestDifferentialEquations:
    def test_fixed_species_held_constant(self, build_model):
        model = build_model("A + B <--> AB | kf=1 | fixed A=1")
        dydt = model.differential_equations()
        assert dydt["A"] == ir.Num(0.0)
        assert dydt["B"] == ir.Neg(ir.FluxRef(1))

    def test_coefficients_in_dydt(self, build_model):
        model = build_model("2 * A + B --> 3 * C")
        dydt = model.differential_equations()
        assert dydt["A"] == ir.Neg(ir.BinOp("*", ir.Num(2.0), ir.FluxRef(1)))
        assert dydt["B"] == ir.Neg(ir.FluxRef(1))
        assert dydt["C"] == ir.BinOp("*", ir.Num(3.0), ir.FluxRef(1))

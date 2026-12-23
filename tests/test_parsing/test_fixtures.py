import pytest

from biomass.construction.parsing.parser import parse

FIXTURE_REACTION_COUNTS = [
    ("abc.txt", 4),
    ("duplicate_binding.txt", 2),
    ("fos_model.txt", 63),
    ("Kholodenko1999.txt", 25),
    ("Kholodenko1999_2.txt", 25),
    ("michaelis_menten.txt", 2),
    ("typo_1.txt", 1),
    ("typo_2.txt", 1),
    ("unregistered_rule.txt", 1),
]


class TestFixturesParse:
    @pytest.mark.parametrize("name, num_reactions", FIXTURE_REACTION_COUNTS)
    @pytest.mark.filterwarnings("ignore:.*unrecognized.*:UserWarning")
    def test_fixture(self, name, num_reactions, fixture_text, registry_with_custom_word):
        if name == "michaelis_menten.txt":
            prog = parse(fixture_text(name), registry=registry_with_custom_word)
        else:
            prog = parse(fixture_text(name))
        assert len(prog.reactions) == num_reactions

    def test_all_fixtures_are_covered(self, fixtures_dir):
        assert {p.name for p in fixtures_dir.glob("*.txt")} == {
            name for name, _ in FIXTURE_REACTION_COUNTS
        }


class TestFixtures:
    def test_kholodenko(self, load_fixture_model):
        model = load_fixture_model("Kholodenko1999.txt")
        assert len(model.reactions) == 25
        assert len(model.species) == 23
        assert len(model.parameters) == 50
        assert model.parameters["kf1"].value == 0.003
        assert model.parameters["kr1"].value == 0.06
        assert model.parameters["V4"].value == 450.0
        assert model.parameters["K4"].value == 50.0
        assert model.parameters["kf25"].value == 1.0
        assert model.parameters["kr25"].value == 0.03
        assert model.species["EGFR"].initial_value == 100.0
        assert model.species["PLCg"].initial_value == 105.0
        assert list(model.simulation.tspan) == [0.0, 120.0]
        assert set(model.simulation.conditions) == {"EGF20nM", "EGF2nM", "Absence_PLCgP_transloc"}
        assert len(model.observables) == 7

    def test_kholodenko_stoichiometry_form(self, load_fixture_model):
        verb_model = load_fixture_model("Kholodenko1999.txt")
        stoich_model = load_fixture_model("Kholodenko1999_2.txt")
        assert len(stoich_model.reactions) == len(verb_model.reactions)
        assert len(stoich_model.species) == len(verb_model.species)

        for rxn1, rxn2 in zip(stoich_model.reactions, verb_model.reactions):
            assert rxn1.reactants == rxn2.reactants
            assert rxn1.products == rxn2.products
        for sp1, sp2 in zip(stoich_model.species.values(), verb_model.species.values()):
            assert sp1.name == sp2.name
            assert sp1.initial_value == sp2.initial_value
        for param1, param2 in zip(
            stoich_model.parameters.values(), verb_model.parameters.values()
        ):
            assert param1.name == param2.name
            assert param1.value == param2.value

        assert list(stoich_model.simulation.tspan) == list(verb_model.simulation.tspan)
        assert set(stoich_model.simulation.conditions) == set(verb_model.simulation.conditions)
        assert set(stoich_model.observables) == set(verb_model.observables)

    def test_fos_model(self, load_fixture_model):
        model = load_fixture_model("fos_model.txt")
        assert len(model.reactions) == 63
        assert len(model.parameters) == 108
        assert "ppMEKc" in model.species
        assert "Ligand" in model.parameters
        assert model.reactions[0].rule == "user_defined"

        translocates = [r for r in model.reactions if r.rule == "translocate"]
        assert all(r.volumes is not None for r in translocates[:3])

        excluded = {p.name for p in model.parameters.values() if p.excluded_from_fitting}
        assert {"kf7", "kr7", "kf8", "kr8", "kf9", "kr9", "kf16", "kf17", "V2", "K3"} <= excluded

        assert model.parameters["kf19"].constraint_reaction_id == model.line_to_reaction[18]
        assert model.parameters["kr19"].constraint_reaction_id == model.line_to_reaction[18]
        assert model.parameters["kf18"].constraint_reaction_id is None

        assert set(model.simulation.conditions) == {"EGF", "HRG"}
        assert list(model.simulation.tspan) == [0.0, 5400.0]

    def test_abc(self, load_fixture_model):
        model = load_fixture_model("abc.txt")
        assert [r.rule for r in model.reactions] == ["bind", "bind", "dissociate", "dissociate"]

        assert len(model.parameters) == 8
        assert model.parameters["kf1"].value == 1.0

    def test_duplicate_binding(self, load_fixture_model):
        model = load_fixture_model("duplicate_binding.txt")
        assert [r.rule for r in model.reactions] == ["bind", "dissociate"]

    @pytest.mark.filterwarnings("ignore:.*unrecognized.*:UserWarning")
    @pytest.mark.parametrize("name", ["unregistered_rule.txt", "typo_1.txt", "typo_2.txt"])
    def test_unrecognized_rule_falls_back_to_catalytic(self, load_fixture_model, name):
        model = load_fixture_model(name)
        assert model.reactions[0].rule == "catalytic"
        assert set(model.parameters) == {"V1", "K1"}

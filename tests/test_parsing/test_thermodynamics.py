import pytest

from biomass.construction.parsing.thermodynamics import (
    ComplexFormation,
    DuplicateError,
    check_duplicate_formations,
    detect_complex_formations,
    find_cyclic_reaction_routes,
)


class TestDetectComplexFormations:
    def test_binding_and_dissociation(self, build_model):
        model = build_model("A + B <--> AB\nAB <--> A + B")
        formations = detect_complex_formations(model)
        assert formations == [
            ComplexFormation(
                rxn_no=1, components=frozenset({"A", "B"}), complex="AB", is_binding=True
            ),
            ComplexFormation(
                rxn_no=2, components=frozenset({"A", "B"}), complex="AB", is_binding=False
            ),
        ]

    def test_dimerization_components_are_a_set(self, build_model):
        model = build_model("A + A <--> A2")
        formations = detect_complex_formations(model)
        assert formations == [
            ComplexFormation(rxn_no=1, components=frozenset({"A"}), complex="A2", is_binding=True)
        ]

    def test_state_transition_is_not_a_formation(self, build_model):
        model = build_model("A <--> B")
        assert detect_complex_formations(model) == []

    def test_two_to_one_is_a_formation(self, build_model):
        model = build_model("E + S --> P")
        formations = detect_complex_formations(model)
        assert formations == [
            ComplexFormation(
                rxn_no=1, components=frozenset({"E", "S"}), complex="P", is_binding=True
            )
        ]

    def test_kholodenko_formations_are_not_duplicates(self, load_fixture_model):
        kholodenko2_model = load_fixture_model("Kholodenko1999_2.txt")
        formations = detect_complex_formations(kholodenko2_model)
        assert len(formations) > 0
        check_duplicate_formations(kholodenko2_model)


class TestCheckDuplicateFormations:
    def test_duplicate_binding_dissociation_raises(self, build_model):
        model = build_model("A + B <--> AB\nAB <--> A + B")
        with pytest.raises(DuplicateError, match="lines 1 and 2"):
            check_duplicate_formations(model)

    def test_duplicate_dimerization_raises(self, build_model):
        model = build_model("A + A <--> A2\nA + A <--> A2")
        with pytest.raises(DuplicateError, match="lines 1 and 2"):
            check_duplicate_formations(model)

    def test_single_formation_does_not_raise(self, build_model):
        check_duplicate_formations(build_model("A + B <--> AB"))

    def test_different_complexes_do_not_raise(self, build_model):
        check_duplicate_formations(build_model("A + B <--> AB\nA + B <--> CD"))

    def test_different_components_do_not_raise(self, build_model):
        check_duplicate_formations(build_model("A + B <--> AB\nA + C <--> AC"))

    def test_duplicate_binding_fixture_raises(self, build_model, fixture_text):
        model = build_model(fixture_text("duplicate_binding.txt"))
        with pytest.raises(DuplicateError, match="Duplicate binding-dissociation"):
            check_duplicate_formations(model)


class TestFindCyclicReactionRoutes:
    def test_no_formations_no_routes(self, build_model):
        model = build_model("A <--> B")
        assert find_cyclic_reaction_routes(model) == []

    def test_single_formation_no_routes(self, build_model):
        model = build_model("A + B <--> AB")
        assert find_cyclic_reaction_routes(model) == []

    def test_abc_fixture_one_route(self, build_model, fixture_text):
        model = build_model(fixture_text("abc.txt"))
        routes = find_cyclic_reaction_routes(model)
        assert len(routes) == 1
        assert set(routes[0]) == {"1", "2", "3", "4"}

    def test_kholodenko_fixture_routes(self, load_fixture_model):
        # NOTE: the cycle detection algorithm iterates over a set of
        # components, so the number of routes it reports is not fully
        # deterministic (it can vary with the hash seed). Specifically, the
        # number of routes can be 6 or 7, with one of the routes being a
        # duplicate of another. We assert that all unique routes are present.
        expected_routes = [
            {"10", "11", "12", "9"},
            {"12", "17", "19", "24"},
            {"12", "21", "22", "23"},
            {"15", "17", "18", "21"},
            {"15", "20", "23", "24"},
            {"18", "19", "20", "22"},
        ]

        kholodenko2_model = load_fixture_model("Kholodenko1999_2.txt")
        routes = find_cyclic_reaction_routes(kholodenko2_model)
        route_sets = [set(route) for route in routes]
        for expected_route in expected_routes:
            assert expected_route in route_sets
        for route in route_sets:
            assert route in expected_routes

    def test_matches_prev_on_kholodenko(self, load_fixture_model):
        from biomass.construction.matching.thermodynamic_restrictions import (
            ComplexFormation as PrevComplexFormation,
        )
        from biomass.construction.matching.thermodynamic_restrictions import (
            ThermodynamicRestrictions,
        )

        kholodenko2_model = load_fixture_model("Kholodenko1999_2.txt")
        bridge = find_cyclic_reaction_routes(kholodenko2_model)
        prev = ThermodynamicRestrictions()
        prev.complex_formations = [
            PrevComplexFormation(
                rxn_no=f.rxn_no,
                components=set(f.components),
                complex=f.complex,
                is_binding=f.is_binding,
            )
            for f in detect_complex_formations(kholodenko2_model)
        ]
        prev.find_cyclic_reaction_routes()
        assert sorted(map(frozenset, bridge)) == sorted(map(frozenset, prev.restrictions))

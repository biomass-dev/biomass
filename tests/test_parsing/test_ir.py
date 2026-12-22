import ast as pyast
from functools import partial

import numpy as np
import pytest
from scipy.sparse import issparse

from biomass.construction.parsing import ir

# Build nodes explicitly (bypassing operator overloads) so each layer is tested in isolation.
A, B, C = (ir.SpeciesRef(name=n) for n in "ABC")
add, sub, mul, div = (partial(ir.BinOp, op) for op in "+-*/")
V1, V2, V3 = (ir.FluxRef(i) for i in (1, 2, 3))
N1, N2, N3 = ir.Num(1.0), ir.Num(2.0), ir.Num(3.0)


def expr(source: str) -> ir.Expr:
    return ir.expr_from_ast(pyast.parse(source, mode="eval"))


def reaction(reactants: tuple[str, ...], products: tuple[str, ...], **kwargs) -> ir.Reaction:
    return ir.Reaction(id=0, reactants=reactants, products=products, **kwargs)


def model_with(*reactions: ir.Reaction) -> ir.Model:
    model = ir.Model()
    for r in reactions:
        model.add_reaction(r)
    return model


class TestExprAlgebra:
    def test_as_expr_wraps_numbers(self):
        assert ir.as_expr(3) == ir.Num(3.0)
        assert ir.as_expr(2.5) == ir.Num(2.5)

    def test_as_expr_passes_exprs_through(self):
        e = ir.SpeciesRef("A")
        assert ir.as_expr(e) is e

    def test_negative_num_is_rejected(self):
        with pytest.raises(ValueError):
            ir.Num(-1.0)

    @pytest.mark.parametrize(
        "built, expected",
        [
            (N2 * A, mul(N2, A)),
            (N1 + N2 * N3, add(N1, mul(N2, N3))),
            (N1 - N2, sub(N1, N2)),
            (5.0 - N1, sub(ir.Num(5.0), N1)),  # __rsub__ + as_expr
            (N1 / N2, div(N1, N2)),
            (A**N2, ir.Pow(A, N2)),
            (-N1, ir.Neg(N1)),
            (ir.product(N2, A, B), mul(mul(N2, A), B)),  # left fold
        ],
    )
    def test_operators_build_expected_tree(self, built, expected):
        assert built == expected


class TestExprIntrospection:
    def test_walk_yields_all_nodes_in_preorder(self):
        e = expr("u[A] * p[k] + u[A]")
        expected = ir.BinOp(
            "+",
            ir.BinOp("*", ir.SpeciesRef("A"), ir.ParamRef("k")),
            ir.SpeciesRef("A"),
        )

        assert list(ir.walk(e)) == [
            expected,
            expected.left,
            expected.left.left,
            expected.left.right,
            expected.right,
        ]

    def test_collect_refs(self):
        refs = ir.collect_refs(expr("u[A] + p[k] * u[B]"))
        assert refs["species"] == {"A", "B"}
        assert refs["parameters"] == {"k"}
        assert refs["fluxes"] == set()

    def test_dump_is_readable_tree(self):
        out = ir.dump(expr("u[A] * p[k]"))
        assert "BinOp(op='*')" in out
        assert "SpeciesRef(name='A')" in out
        assert "ParamRef(name='k', base_name=None)" in out


# shapes where a converter is most likely to lose or misplace a node
TRICKY_TREES = {
    "sub_right_nested": sub(A, sub(B, C)),
    "neg_of_pow": ir.Neg(ir.Pow(A, N2)),
    "pow_of_neg": ir.Pow(ir.Neg(A), N2),
    "pow_right_assoc": ir.Pow(A, ir.Pow(B, C)),
    "pow_left_nested": ir.Pow(ir.Pow(A, B), C),
    "double_neg": ir.Neg(ir.Neg(A)),
    "neg_exponent": ir.Pow(A, ir.Neg(B)),
    "neg_literal": ir.Neg(N2),
    "realistic_rate_law": div(mul(ir.Neg(ir.ParamRef("V1")), A), add(ir.ParamRef("K1"), A)),
}


def assert_ast_roundtrip(e: ir.Expr) -> None:
    assert ir.expr_from_ast(ir.ast_from_expr(e)) == e, ir.dump(e)


class TestAstRoundtrip:
    @pytest.mark.parametrize("tree", TRICKY_TREES.values(), ids=TRICKY_TREES.keys())
    def test_tricky_trees(self, tree):
        assert_ast_roundtrip(tree)

    def test_random_trees(self, random_exprs):
        for e in random_exprs:
            assert_ast_roundtrip(e)


class TestExprFromAst:
    def test_species_and_param_refs(self):
        assert expr("u[A]") == ir.SpeciesRef("A")
        assert expr("p[k]") == ir.ParamRef("k")

    @pytest.mark.parametrize(
        "source, expected",
        [
            ("u[B] ** 2", ir.Pow(B, N2)),
            ("-u[A]", ir.Neg(A)),
            ("--u[A]", ir.Neg(ir.Neg(A))),
            ("-u[A] ** 2", ir.Neg(ir.Pow(A, N2))),  # python precedence: -(A**2)
            ("u[A] - u[B] - u[C]", sub(sub(A, B), C)),
            ("u[A] ** u[B] ** u[C]", ir.Pow(A, ir.Pow(B, C))),
            ("((u[A])) + (u[B] * u[C])", add(A, mul(B, C))),
            ("(u[A] * u[B]) / u[C]", div(mul(A, B), C)),
            (
                "- p[V1] * u[A] / (p[K1] + u[A])",
                div(mul(ir.Neg(ir.ParamRef("V1")), A), add(ir.ParamRef("K1"), A)),
            ),
        ],
    )
    def test_parses_to_expected_tree(self, source, expected):
        assert expr(source) == expected

    def test_unknown_subscript_target_raises(self):
        with pytest.raises(ValueError, match="Unknown subscript target"):
            expr("q[A]")

    def test_malformed_subscript_raises(self):
        with pytest.raises(ValueError, match="Malformed subscript"):
            expr("u[A][1]")

    def test_unsupported_operator_raises(self):
        with pytest.raises(ValueError, match="Unsupported operator"):
            expr("u[A] // p[k]")


class TestModel:
    def test_add_reaction_assigns_ids(self):
        model = ir.Model()
        id1 = model.add_reaction(ir.Reaction(id=-1, reactants=("A",), products=("B",)))
        id2 = model.add_reaction(ir.Reaction(id=-1, reactants=("B",), products=("C",)))
        assert (id1, id2) == (1, 2)
        assert [r.id for r in model.reactions] == [1, 2]

    def test_add_reaction_creates_species(self):
        model = model_with(reaction(("A", "B"), ("C",)))
        assert set(model.species) == {"A", "B", "C"}

    def test_get_or_create_species(self):
        model = ir.Model()
        a = model.get_or_create_species("A")
        assert model.species["A"] is a
        assert a.initial_value == 0.0
        assert model.species_names() == ["A"]

    def test_get_or_create_parameter(self):
        model = ir.Model()
        k = model.get_or_create_parameter("k")
        assert model.parameters["k"] is k
        assert k.value == 1.0
        assert model.parameter_names() == ["k"]


class TestDifferentialEquations:
    def test_single_reaction(self):
        dydt = model_with(reaction(("A",), ("B",))).differential_equations()
        assert dydt["A"] == -V1
        assert dydt["B"] == V1

    def test_species_without_reactions_is_zero(self):
        model = ir.Model()
        model.get_or_create_species("Z")
        assert model.differential_equations()["Z"] == ir.Num(0.0)

    def test_fixed_species_is_zero(self):
        model = model_with(reaction(("A",), ("B",)))
        model.species["A"].fixed = True
        assert model.differential_equations()["A"] == ir.Num(0.0)

    def test_stoichiometric_coefficients(self):
        dydt = model_with(reaction(("A", "A"), ("B",))).differential_equations()
        assert dydt["A"] == -(N2 * V1)
        assert dydt["B"] == V1

    def test_stoichiometric_coefficients_with_multiple_fluxes(self):
        dydt = model_with(
            reaction(("A", "A"), ("B",)),
            reaction(("B",), ("C",)),
            reaction(("C",), ("B",)),
        ).differential_equations()
        assert dydt["A"] == -(N2 * V1)
        assert dydt["B"] == V1 - V2 + V3
        assert dydt["C"] == V2 - V3

    def test_consumed_then_produced(self):
        dydt = model_with(
            reaction(("A", "B"), ("AB",), reversible=True),
            reaction(("C",), ("B",), reversible=True),
        ).differential_equations()
        assert dydt["A"] == -V1
        assert dydt["B"] == -V1 + V2
        assert dydt["C"] == -V2

    def test_translocate_volume_scales_product_contribution(self):
        # old semantics: dydt[pre] -= v; dydt[post] += v * (pre_vol / post_vol);
        # the inverse ratio lives on the flux's reverse term
        model = model_with(
            ir.Reaction(
                id=0,
                reactants=("Ac",),
                products=("An",),
                reversible=True,
                volumes=(0.9, 0.1),
                forward_rate_equation=ir.ParamRef(name="kf1") * ir.SpeciesRef(name="Ac"),
                reverse_rate_equation=ir.ParamRef(name="kr1") * ir.SpeciesRef(name="An"),
            )
        )
        dydt = model.differential_equations()
        assert dydt["Ac"] == -V1
        assert dydt["An"] == V1 * (ir.Num(0.9) / ir.Num(0.1))

    def test_translocate_without_volumes_is_unscaled(self):
        dydt = model_with(reaction(("Ac",), ("An",), reversible=True)).differential_equations()
        assert dydt["An"] == V1


class TestAdjacencyMatrix:
    @staticmethod
    def adjacency(model: ir.Model, **kwargs):
        index = {name: i for i, name in enumerate(model.species_names())}
        return model.adjacency_matrix(**kwargs), index

    def test_binding_edges(self):
        model = model_with(reaction(("A", "B"), ("AB",), reversible=True))
        m, i = self.adjacency(model)
        assert m[i["AB"], i["A"]] == 1
        assert m[i["AB"], i["B"]] == 1
        assert m[i["A"], i["AB"]] == 1
        assert m[i["B"], i["AB"]] == 1
        assert m.sum() == 4

    def test_irreversible_has_forward_edges_only(self):
        model = model_with(reaction(("A", "B"), ("AB",), reversible=False))
        m, i = self.adjacency(model)
        assert m[i["AB"], i["A"]] == 1
        assert m[i["AB"], i["B"]] == 1
        assert m[i["A"], i["AB"]] == 0
        assert m[i["B"], i["AB"]] == 0
        assert m.sum() == 2

    def test_enzyme_is_modifier_edge(self):
        model = model_with(reaction(("S",), ("PS",), enzymes=("E",)))
        m, i = self.adjacency(model)
        assert m[i["PS"], i["S"]] == 1
        assert m[i["PS"], i["E"]] == 1

    def test_modifiers_as_edges_false_excludes_enzyme(self):
        model = model_with(reaction(("S",), ("PS",), enzymes=("E",)))
        m, i = self.adjacency(model, modifiers_as_edges=False)
        assert m[i["PS"], i["S"]] == 1
        assert m[i["PS"], i["E"]] == 0

    def test_repressor_is_modifier_edge(self):
        model = model_with(reaction(("S",), ("PS",), repressors=("R",)))
        m, i = self.adjacency(model)
        assert m[i["PS"], i["R"]] == 1

    def test_returns_numpy_array(self):
        m, _ = self.adjacency(model_with(reaction(("A",), ("B",))))
        assert isinstance(m, np.ndarray)
        assert m.shape == (2, 2)


class TestStoichiometryMatrix:
    @staticmethod
    def to_dense(model: ir.Model) -> tuple[list[list[int]], dict[str, int]]:
        index = {name: i for i, name in enumerate(model.species_names())}
        return model.stoichiometry_matrix().todense().tolist(), index

    def test_product_minus_reactant(self):
        model = model_with(reaction(("A",), ("B",)))
        m, i = self.to_dense(model)
        assert m[i["A"]] == [-1]
        assert m[i["B"]] == [1]

    def test_multiplicities_repeat_in_tuples(self):
        model = model_with(reaction(("A", "A", "C"), ("B", "B")))
        m, i = self.to_dense(model)
        assert m[i["A"]] == [-2]
        assert m[i["B"]] == [2]
        assert m[i["C"]] == [-1]

    def test_fixed_species_row_is_zeroed(self):
        model = model_with(reaction(("A",), ("B",)))
        model.species["A"].fixed = True
        m, i = self.to_dense(model)
        assert m[i["A"]] == [0]
        assert m[i["B"]] == [1]

    def test_reversible_reaction_contributes_one_column(self):
        model = model_with(reaction(("A", "B"), ("AB",), reversible=True))
        m, i = self.to_dense(model)
        assert model.stoichiometry_matrix().shape == (3, 1)
        assert m[i["A"]] == [-1]
        assert m[i["B"]] == [-1]
        assert m[i["AB"]] == [1]

    def test_returns_csr_matrix(self):
        assert issparse(model_with(reaction(("A",), ("B",))).stoichiometry_matrix())

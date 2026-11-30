import ast as pyast
import re
from functools import partial

import pytest

from biomass.construction.parsing import ir
from biomass.construction.parsing.printing import (
    JULIA_ALGEBRA,
    PYTHON_ALGEBRA,
    print_expr,
)

# Build nodes explicitly (bypassing operator overloads) so the printer is tested in isolation.
A, B, C = (ir.SpeciesRef(name=n) for n in "ABC")
add, sub, mul, div = (partial(ir.BinOp, op) for op in "+-*/")


def num(value: float) -> ir.Expr:
    return ir.Neg(ir.Num(-value)) if value < 0 else ir.Num(value)


class TestNotations:
    @pytest.mark.parametrize(
        "node, default, python, julia",
        [
            (ir.SpeciesRef("A"), "u[A]", "y[V.A]", "u[V.A]"),
            (ir.ParamRef("k"), "p[k]", "x[C.k]", "p[C.k]"),
            (ir.FluxRef(3), "v[3]", "v[3]", "v[3]"),
            (ir.Num(2.0), "2.0", "2.0", "2.0"),
            (ir.Pow(A, B), "u[A] ** u[B]", "y[V.A] ** y[V.B]", "u[V.A] ^ u[V.B]"),
        ],
        ids=["species", "parameter", "flux", "number", "power"],
    )
    def test_node_in_each_notation(self, node, default, python, julia):
        assert print_expr(node) == default
        assert print_expr(node, PYTHON_ALGEBRA) == python
        assert print_expr(node, JULIA_ALGEBRA) == julia

    @pytest.mark.parametrize("algebra", [PYTHON_ALGEBRA, JULIA_ALGEBRA])
    def test_volume_ratio_grouping_is_preserved(self, algebra):
        e = ir.FluxRef(1) * (ir.Num(0.9) / ir.Num(0.1))
        assert print_expr(e, algebra) == "v[1] * (0.9 / 0.1)"

    @pytest.mark.parametrize(
        "value, text",
        [(2, "2.0"), (0.1, "0.1"), (1e-05, "1e-05"), (0.0, "0.0")],
    )
    def test_num_formatting(self, value, text):
        assert print_expr(ir.Num(value)) == text

    def test_unknown_expr_type_raises(self):
        class NotAnExpr:
            pass

        with pytest.raises(TypeError, match="Unknown Expr type"):
            print_expr(NotAnExpr())  # type: ignore[arg-type]


CASES = [
    (sub(sub(A, B), C), "u[A] - u[B] - u[C]"),
    (sub(add(A, B), C), "u[A] + u[B] - u[C]"),
    (add(sub(A, B), C), "u[A] - u[B] + u[C]"),
    (mul(mul(A, B), C), "u[A] * u[B] * u[C]"),
    (mul(div(A, B), C), "u[A] / u[B] * u[C]"),
    (div(div(A, B), C), "u[A] / u[B] / u[C]"),
    (div(mul(A, B), C), "u[A] * u[B] / u[C]"),
    (sub(A, sub(B, C)), "u[A] - (u[B] - u[C])"),
    (sub(A, add(B, C)), "u[A] - (u[B] + u[C])"),
    (div(A, div(B, C)), "u[A] / (u[B] / u[C])"),
    (mul(A, div(B, C)), "u[A] * (u[B] / u[C])"),
    (div(A, mul(B, C)), "u[A] / (u[B] * u[C])"),
    (mul(add(A, B), C), "(u[A] + u[B]) * u[C]"),
    (mul(A, add(B, C)), "u[A] * (u[B] + u[C])"),
    (div(sub(A, B), C), "(u[A] - u[B]) / u[C]"),
    (div(add(A, B), C), "(u[A] + u[B]) / u[C]"),
    (add(A, mul(B, C)), "u[A] + u[B] * u[C]"),
    (sub(A, mul(B, C)), "u[A] - u[B] * u[C]"),
    (ir.Pow(A, ir.Pow(B, C)), "u[A] ** u[B] ** u[C]"),
    (ir.Pow(ir.Pow(A, B), C), "(u[A] ** u[B]) ** u[C]"),
    (ir.Pow(add(A, B), num(2.0)), "(u[A] + u[B]) ** 2.0"),
    (ir.Pow(A, add(B, C)), "u[A] ** (u[B] + u[C])"),
    (ir.Pow(mul(A, B), C), "(u[A] * u[B]) ** u[C]"),
    (mul(A, ir.Pow(B, C)), "u[A] * u[B] ** u[C]"),
    (mul(ir.Pow(A, B), C), "u[A] ** u[B] * u[C]"),
    (mul(A, ir.Pow(B, num(2.0))), "u[A] * u[B] ** 2.0"),
    (ir.Neg(ir.Pow(A, num(2.0))), "-u[A] ** 2.0"),
    (ir.Pow(ir.Neg(A), num(2.0)), "(-u[A]) ** 2.0"),
    (ir.Pow(num(-2.0), num(2.0)), "(-2.0) ** 2.0"),
    (ir.Neg(mul(A, B)), "-(u[A] * u[B])"),
    (ir.Neg(div(A, B)), "-(u[A] / u[B])"),
    (ir.Neg(add(A, B)), "-(u[A] + u[B])"),
    (ir.Neg(sub(A, B)), "-(u[A] - u[B])"),
    (mul(ir.Neg(A), B), "-u[A] * u[B]"),
    (add(ir.Neg(A), B), "-u[A] + u[B]"),
    (ir.Neg(ir.Neg(A)), "-(-u[A])"),
    (ir.Neg(num(2.0)), "-2.0"),
    (ir.Neg(num(-2.0)), "-(-2.0)"),
    (sub(A, ir.Neg(B)), "u[A] - -u[B]"),
    (add(A, ir.Neg(B)), "u[A] + -u[B]"),
    (mul(A, ir.Neg(B)), "u[A] * -u[B]"),
    (div(A, ir.Neg(B)), "u[A] / -u[B]"),
    (ir.Pow(A, ir.Neg(B)), "u[A] ** -u[B]"),
    (sub(num(1.0), num(-2.0)), "1.0 - -2.0"),
    (sub(A, ir.Neg(mul(B, C))), "u[A] - -(u[B] * u[C])"),
    (ir.Pow(A, ir.Neg(ir.Pow(B, C))), "u[A] ** -u[B] ** u[C]"),
    (ir.Pow(A, ir.Pow(ir.Neg(B), C)), "u[A] ** (-u[B]) ** u[C]"),
    (
        div(mul(ir.Neg(ir.ParamRef("V1")), A), add(ir.ParamRef("K1"), A)),
        "-p[V1] * u[A] / (p[K1] + u[A])",
    ),
]
CASE_TREES = [tree for tree, _ in CASES]
CASE_IDS = [text for _, text in CASES]


def reparse(text: str) -> pyast.expr:
    return pyast.parse(text, mode="eval").body


def assert_print_preserves_structure(e: ir.Expr) -> None:
    printed = print_expr(e)
    assert pyast.dump(reparse(printed)) == pyast.dump(ir.ast_from_expr(e)), printed


_LEAF = re.compile(r"[A-Za-z_]+\[(?:[CV]\.)?\w+\]")


def skeleton(text: str) -> str:
    return _LEAF.sub("L", text.replace("^", "**"))


class TestParenthesization:
    @pytest.mark.parametrize("tree, expected", CASES, ids=CASE_IDS)
    def test_table(self, tree, expected):
        assert print_expr(tree) == expected
        assert str(tree) == print_expr(tree)

    @pytest.mark.parametrize("tree", CASE_TREES, ids=CASE_IDS)
    def test_table_preserves_structure(self, tree):
        assert_print_preserves_structure(tree)

    def test_random_trees_preserve_structure(self, random_exprs):
        for e in random_exprs:
            assert_print_preserves_structure(e)

    def test_notation_only_changes_leaves_and_pow_operator(self, random_exprs):
        for e in CASE_TREES + random_exprs:
            expected = skeleton(print_expr(e))
            assert skeleton(print_expr(e, PYTHON_ALGEBRA)) == expected, ir.dump(e)
            assert skeleton(print_expr(e, JULIA_ALGEBRA)) == expected, ir.dump(e)

    @pytest.mark.parametrize(
        "source, canonical",
        [
            ("((u[A])) + (u[B] * u[C])", "u[A] + u[B] * u[C]"),
            ("(u[A] * u[B]) / u[C]", "u[A] * u[B] / u[C]"),
            ("- p[V1] * u[A] / (p[K1] + u[A])", "-p[V1] * u[A] / (p[K1] + u[A])"),
        ],
    )
    def test_user_source_is_canonicalized(self, source, canonical):
        tree = ir.expr_from_ast(pyast.parse(source, mode="eval"))
        assert print_expr(tree) == canonical


RATE_LAWS = [
    pytest.param(
        "A + B <--> AB | kf=2, kr=3",
        "x[C.kf1] * y[V.A] * y[V.B] - x[C.kr1] * y[V.AB]",
        "p[C.kf1] * u[V.A] * u[V.B] - p[C.kr1] * u[V.AB]",
        id="mass_action_reversible",
    ),
    pytest.param(
        "A + B --> AB",
        "x[C.kf1] * y[V.A] * y[V.B]",
        "p[C.kf1] * u[V.A] * u[V.B]",
        id="mass_action_unidirectional",
    ),
    pytest.param(
        "Kin phosphorylates Sub --> pSub | V=2, K=3",
        "x[C.V1] * y[V.Kin] * y[V.Sub] / (x[C.K1] + y[V.Sub])",
        "p[C.V1] * u[V.Kin] * u[V.Sub] / (p[C.K1] + u[V.Sub])",
        id="michaelis_menten",
    ),
    pytest.param(
        "Gene transcribes mRNA | V=1, K=2, n=3",
        "x[C.V1] * y[V.Gene] ** x[C.n1] / (x[C.K1] ** x[C.n1] + y[V.Gene] ** x[C.n1])",
        "p[C.V1] * u[V.Gene] ^ p[C.n1] / (p[C.K1] ^ p[C.n1] + u[V.Gene] ^ p[C.n1])",
        id="hill",
    ),
    pytest.param(
        "Gene transcribes mRNA, repressed by R | V=1, K=2, n=3, KF=4, nF=5",
        "x[C.V1] * y[V.Gene] ** x[C.n1] / "
        "(x[C.K1] ** x[C.n1] + y[V.Gene] ** x[C.n1] + (y[V.R] / x[C.KF1]) ** x[C.nF1])",
        "p[C.V1] * u[V.Gene] ^ p[C.n1] / "
        "(p[C.K1] ^ p[C.n1] + u[V.Gene] ^ p[C.n1] + (u[V.R] / p[C.KF1]) ^ p[C.nF1])",
        id="hill_with_repressor",
    ),
    pytest.param(
        "@rxn A --> B: p[foo] * u[A] / (p[bar] + u[A]) | foo=2, bar=3",
        "x[C.foo] * y[V.A] / (x[C.bar] + y[V.A])",
        "p[C.foo] * u[V.A] / (p[C.bar] + u[V.A])",
        id="user_defined",
    ),
    pytest.param(
        "Ac translocates to N (0.9, 0.1) <--> An | kf=2, kr=3",
        "x[C.kf1] * y[V.Ac] - x[C.kr1] * y[V.An] * (0.1 / 0.9)",
        "p[C.kf1] * u[V.Ac] - p[C.kr1] * u[V.An] * (0.1 / 0.9)",
        id="translocate",
    ),
]


@pytest.mark.parametrize("text, python, julia", RATE_LAWS)
def test_rate_equation_notation(text, python, julia, build_model):
    rate = build_model(text).reactions[0].rate_equation
    assert print_expr(rate, PYTHON_ALGEBRA) == python
    assert print_expr(rate, JULIA_ALGEBRA) == julia

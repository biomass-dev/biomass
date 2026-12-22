import re
from functools import partial
from pathlib import Path
from types import SimpleNamespace

import pytest

from biomass.construction.parsing.render import render_model

_NAME = r"[A-Za-z_][A-Za-z0-9_]*"


@pytest.fixture(scope="module")
def lang():
    return "julia"


def _read(directory: Path, name: str) -> str:
    return (directory / name).read_text()


def _string_list(text: str, header: str) -> list[str]:
    block = re.search(re.escape(header) + r"\s*=\s*\[(.*?)\]", text, re.DOTALL).group(1)
    return re.findall(r'"([^"]+)"', block)


def _flux_lines(text: str) -> dict[int, str]:
    fluxes = {}
    for line in text.splitlines():
        match = re.match(rf"\s*v\[(\d+)\] = ({_NAME}.*\S)$", line)
        if match:
            fluxes[int(match.group(1))] = match.group(2)
    return fluxes


def _diffeq_lines(text: str) -> dict[str, str]:
    dydt = {}
    for line in text.splitlines():
        match = re.match(rf"\s*du\[V\.({_NAME})\] = (.+)$", line)
        if match:
            dydt[match.group(1)] = match.group(2)
    return dydt


def _assigned_values(text: str, *, array: str, kind: str) -> dict[str, float]:
    values = {}
    for line in text.splitlines():
        match = re.match(rf"\s*{array}\[{kind}\.({_NAME})\] = (\S+)$", line)
        if match:
            values[match.group(1)] = float(match.group(2))
    return values


_param_lines = partial(_assigned_values, array="p", kind="C")
_initial_lines = partial(_assigned_values, array="u0", kind="V")


def _observable_expressions(text: str) -> dict[str, str]:
    expressions = {}
    pending = None
    for line in text.splitlines():
        match = re.match(rf'\s*simulations\[observables_index\("({_NAME})"\), i, j\] = \($', line)
        if match:
            pending = match.group(1)
            continue
        if pending is not None:
            if line.strip() == ")":
                pending = None
                continue
            expressions[pending] = line.strip()
    return expressions


def _condition_blocks(text: str) -> dict[str, list[str]]:
    statements: dict[str, list[str]] = {}
    current = None
    for line in text.splitlines():
        match = re.match(rf"\s*(?:if|elseif) condition == \"({_NAME})\"$", line)
        if match:
            current = match.group(1)
            statements[current] = []
            continue
        if current is not None:
            stripped = line.strip()
            if stripped in ("end", ""):
                if stripped == "end":
                    current = None
                continue
            if line.startswith("        sol = solveode"):
                current = None
                continue
            statements[current].append(stripped)
    return statements


def _eval_julia_expr(expr: str, params: dict, species: dict, fluxes: dict) -> float:
    text = expr.replace("^", "**").replace("p[C.", "x[C.").replace("u[V.", "y[V.")
    env = {
        "x": params,
        "y": species,
        "v": fluxes,
        "C": SimpleNamespace(**{name: name for name in params}),
        "V": SimpleNamespace(**{name: name for name in species}),
    }
    return eval(compile(text, "<expr>", "eval"), env)


class TestJuliaParity:
    def test_name2idx_lists(self, matcher_dir, parser_dir):
        for name in ("name2idx/parameters.jl", "name2idx/species.jl"):
            matcher_names = set(_string_list(_read(matcher_dir, name), "const NAMES"))
            parser_names = set(_string_list(_read(parser_dir, name), "const NAMES"))
            assert parser_names
            assert matcher_names == parser_names

    def test_flux_lines_byte_identical(self, ir_model, matcher_dir, parser_dir):
        matcher_fluxes = _flux_lines(_read(matcher_dir, "ode.jl"))
        parser_fluxes = _flux_lines(_read(parser_dir, "ode.jl"))
        # exisiting engine's flux ids are source lines; map through the IR
        for line, reaction_id in ir_model.line_to_reaction.items():
            assert parser_fluxes[reaction_id] == matcher_fluxes[line], f"flux of line {line}"

    def test_diffeq_values(self, ir_model, matcher_dir, parser_dir):
        matcher_diffeq = _diffeq_lines(_read(matcher_dir, "ode.jl"))
        parser_diffeq = _diffeq_lines(_read(parser_dir, "ode.jl"))
        assert set(matcher_diffeq) == set(parser_diffeq)
        params = _param_lines(_read(parser_dir, "ode.jl"))
        species = _initial_lines(_read(parser_dir, "ode.jl"))
        parser_fluxes = _flux_lines(_read(parser_dir, "ode.jl"))
        # numeric flux values at the initial conditions (the flux expressions
        # are byte-identical, so one evaluation serves both engines)
        parser_flux_values = {
            reaction_id: _eval_julia_expr(expr, params, species, {})
            for reaction_id, expr in parser_fluxes.items()
        }
        # existing engine index v by source line, not reaction id
        matcher_flux_values = {
            line: parser_flux_values[reaction_id]
            for line, reaction_id in ir_model.line_to_reaction.items()
        }
        for name, expr in matcher_diffeq.items():
            assert _eval_julia_expr(expr, params, species, matcher_flux_values) == pytest.approx(
                _eval_julia_expr(parser_diffeq[name], params, species, parser_flux_values),
                rel=1e-9,
                abs=1e-12,
            ), name

    def test_param_values(self, matcher_dir, parser_dir):
        matcher_params = _param_lines(_read(matcher_dir, "ode.jl"))
        parser_params = _param_lines(_read(parser_dir, "ode.jl"))
        assert set(matcher_params) == set(parser_params)
        for name in matcher_params:
            assert matcher_params[name] == pytest.approx(parser_params[name], rel=1e-9), name

    def test_initial_values(self, matcher_dir, parser_dir):
        # the existing engine only writes the given initial values; unspecified
        # species stay at the zeros(V.NUM) default, so compare effective
        # values (line if present, 0.0 otherwise) over the full species set
        species_names = set(_string_list(_read(parser_dir, "name2idx/species.jl"), "const NAMES"))
        matcher_eff = {name: 0.0 for name in species_names}
        matcher_eff.update(_initial_lines(_read(matcher_dir, "ode.jl")))
        parser_eff = {name: 0.0 for name in species_names}
        parser_eff.update(_initial_lines(_read(parser_dir, "ode.jl")))
        for name in species_names:
            assert matcher_eff[name] == pytest.approx(parser_eff[name], rel=1e-9, abs=1e-12), name

    def test_observables(self, matcher_dir, parser_dir):
        # _string_list only matches non-empty names, so the existing engine's
        # phantom '' default observable (models with no @obs) is invisible here
        matcher_obs = _string_list(_read(matcher_dir, "observable.jl"), "const observables")
        parser_obs = _string_list(_read(parser_dir, "observable.jl"), "const observables")
        assert matcher_obs == parser_obs

    def test_observable_expressions(self, matcher_dir, parser_dir):
        matcher_exprs = _observable_expressions(_read(matcher_dir, "simulation.jl"))
        parser_exprs = _observable_expressions(_read(parser_dir, "simulation.jl"))
        assert matcher_exprs == parser_exprs

    @pytest.mark.usefixtures("primary_anchor_only")
    def test_conditions_and_tspan(self, ir_model, matcher_dir, parser_dir):
        matcher_text = _read(matcher_dir, "simulation.jl")
        parser_text = _read(parser_dir, "simulation.jl")
        assert _string_list(matcher_text, "const conditions") == _string_list(
            parser_text, "const conditions"
        )
        tspan = r"const t = collect\((\S+):dt:(\S+)\)"
        matcher_t = re.search(tspan, matcher_text)
        parser_t = re.search(tspan, parser_text)
        assert float(matcher_t.group(1)) == ir_model.simulation.tspan[0]
        assert float(matcher_t.group(2)) == ir_model.simulation.tspan[1]
        assert float(parser_t.group(1)) == float(matcher_t.group(1))
        assert float(parser_t.group(2)) == float(matcher_t.group(2))

    @pytest.mark.usefixtures("primary_anchor_only")
    def test_condition_statements(self, matcher_dir, parser_dir):
        matcher_stmts = _condition_blocks(_read(matcher_dir, "simulation.jl"))
        parser_stmts = _condition_blocks(_read(parser_dir, "simulation.jl"))
        assert set(matcher_stmts) == set(parser_stmts)
        for condition in parser_stmts:
            assert len(matcher_stmts[condition]) == len(parser_stmts[condition])
            for matcher_stmt, parser_stmt in zip(
                matcher_stmts[condition], parser_stmts[condition]
            ):
                # same assignment, possibly different number formatting (680 vs 680.0)
                matcher_target, matcher_value = matcher_stmt.split(" = ", 1)
                parser_target, parser_value = parser_stmt.split(" = ", 1)
                assert matcher_target == parser_target
                assert float(matcher_value) == pytest.approx(float(parser_value), rel=1e-9)

    def test_search_param_entries(self, matcher_dir, parser_dir):
        def entries(text):
            block = re.search(
                r"search_idx_params::Vector\{Int\} = \[(.*?)\n    \]", text, re.DOTALL
            ).group(1)
            return {line.strip() for line in block.splitlines() if line.strip()}

        assert entries(_read(matcher_dir, "search_param.jl")) == entries(
            _read(parser_dir, "search_param.jl")
        )


class TestJuliaSynthetic:
    @pytest.fixture
    def rendered(self, tmp_path, synthetic_model, lang):
        dest = tmp_path / "model_jl"
        render_model(synthetic_model, dest, lang=lang)
        return dest

    def test_constraint_lines_use_julia_notation(self, rendered):
        text = _read(rendered, "search_param.jl")
        assert "p[C.kf2] = p[C.kf1]" in text
        assert "p[C.kr2] = p[C.kr1]" in text
        assert "# C.kf2," in text
        assert "# C.kr2," in text
        assert "C.kf1," in text

    def test_flux_and_diffeq_notation(self, rendered):
        text = _read(rendered, "ode.jl")
        assert "v[1] = p[C.kf1] * u[V.A] - p[C.kr1] * u[V.B] * (0.1 / 0.9)" in text
        assert "du[V.B] = v[1] * (0.9 / 0.1)" in text
        assert "u0[V.A] = 0.0" in text

    def test_observable_expression_notation(self, rendered):
        text = _read(rendered, "simulation.jl")
        assert 'simulations[observables_index("Total"), i, j] = (' in text
        assert "sol.u[j][V.A] + sol.u[j][V.B]" in text

    def test_single_condition_block_is_valid(self, rendered):
        text = _read(rendered, "simulation.jl")
        block = text.split("for (i, condition) in enumerate(conditions)")[1]
        branch = block.split("sol = solveode")[0]
        assert 'if condition == "c1"' in branch
        assert "u0[V.A] = 1.5" in branch
        assert "p[C.kf1] = 2.5" in branch


TWO_OBS_TEXT = """\
A translocates to C (0.9, 0.1) <--> B | kf=1, kr=2
@obs First: u[A]
@obs Second: u[B]
@sim tspan: [0, 50]
@sim condition c1: init[A] = 1.5; p[kf1] = 2.5
"""


class TestFittingDataRendering:
    @pytest.fixture
    def rendered(self, tmp_path, build_model):
        from biomass.construction.io.fitting_data import read_fitting_data

        from .conftest import SYNTHETIC_TEXT

        model = build_model(SYNTHETIC_TEXT)  # observables: Total; tspan [0, 50]
        csv_path = tmp_path / "data.csv"
        csv_path.write_text(
            "condition,observable,time,value\n" "c1,Total,0,1.0\n" "c1,Total,10,2.5\n",
            encoding="utf-8",
        )
        dest = tmp_path / "model"
        render_model(model, dest, lang="julia", fitting_data=read_fitting_data(str(csv_path)))
        return dest

    def test_experiments_slot(self, rendered):
        text = _read(rendered, "experimental_data.jl")
        assert re.search(r"experiments\[1\] = Dict\(", text)
        assert '"c1" => [1.0, 2.5]' in text

    def test_timepoints_relative_to_tstart(self, rendered):
        text = _read(rendered, "experimental_data.jl")
        # timepoints are grid time values (time - t_start), since problem.jl
        # converts them to 1-based sim_matrix columns via Int.(... .+ 1)
        assert re.search(r'"c1" => \[0\.0, 10\.0\]', text)

    def test_unassigned_slots_stay_undefined(self, tmp_path, build_model):
        from biomass.construction.io.fitting_data import read_fitting_data

        model = build_model(TWO_OBS_TEXT)
        csv_path = tmp_path / "data.csv"
        csv_path.write_text(
            "condition,observable,time,value\n" "c1,Second,0,1.0\n" "c1,Second,10,2.5\n",
            encoding="utf-8",
        )
        dest = tmp_path / "model"
        render_model(model, dest, lang="julia", fitting_data=read_fitting_data(str(csv_path)))
        text = _read(dest, "experimental_data.jl")

        # Second is observables[2] (1-based) even though it's the only data block
        assert "experiments[2] = Dict(" in text
        assert '"c1" => [1.0, 2.5]' in text
        # First has no data: its slot must stay unassigned so problem.jl's
        # isassigned(Exp.experiments, i) guard skips it
        assert "experiments[1]" not in text
        assert "error_bars[1]" not in text

    def test_error_bars_assigned_when_errors_present(self, tmp_path, build_model):
        from biomass.construction.io.fitting_data import read_fitting_data

        model = build_model(TWO_OBS_TEXT)
        csv_path = tmp_path / "data.csv"
        csv_path.write_text(
            "condition,observable,time,value,error\n"
            "c1,Second,0,1.0,0.1\n"
            "c1,Second,10,2.5,0.2\n",
            encoding="utf-8",
        )
        dest = tmp_path / "model"
        render_model(model, dest, lang="julia", fitting_data=read_fitting_data(str(csv_path)))
        text = _read(dest, "experimental_data.jl")

        assert "error_bars[2] = Dict(" in text
        assert '"c1" => [0.1, 0.2]' in text
        assert "error_bars[1]" not in text

    def test_nonzero_tspan_start(self, tmp_path, build_model):
        from biomass.construction.io.fitting_data import read_fitting_data

        model = build_model(
            "A translocates to C (0.9, 0.1) <--> B | kf=1, kr=2\n"
            "@obs Total: u[A] + u[B]\n"
            "@sim tspan: [10, 60]\n"
            "@sim condition c1: init[A] = 1.5; p[kf1] = 2.5\n"
        )
        csv_path = tmp_path / "data.csv"
        csv_path.write_text(
            "condition,observable,time,value\n" "c1,Total,10,1.0\n" "c1,Total,20,2.5\n",
            encoding="utf-8",
        )
        dest = tmp_path / "model"
        render_model(model, dest, lang="julia", fitting_data=read_fitting_data(str(csv_path)))
        text = _read(dest, "experimental_data.jl")
        assert '"c1" => [0.0, 10.0]' in text

    def test_conditions_sorted_by_name(self, tmp_path, build_model):
        from biomass.construction.io.fitting_data import read_fitting_data

        model = build_model(
            "A translocates to C (0.9, 0.1) <--> B | kf=1, kr=2\n"
            "@obs Total: u[A] + u[B]\n"
            "@sim tspan: [0, 50]\n"
            "@sim condition c2: init[A] = 1.5; p[kf1] = 2.5\n"
            "@sim condition c1: init[A] = 0.5; p[kf1] = 1.5\n"
        )
        csv_path = tmp_path / "data.csv"
        csv_path.write_text(
            "condition,observable,time,value\n" "c2,Total,0,2.0\n" "c1,Total,0,1.0\n",
            encoding="utf-8",
        )
        dest = tmp_path / "model"
        render_model(model, dest, lang="julia", fitting_data=read_fitting_data(str(csv_path)))
        text = (dest / "experimental_data.jl").read_text()
        block = text.split("experiments[1] = Dict(")[1].split(")")[0]
        assert block.index('"c1"') < block.index('"c2"')

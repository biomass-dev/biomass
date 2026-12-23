import importlib
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from biomass.construction.parsing.render import render_model


class Engine:
    def __init__(self, package_dir: Path):
        parent = str(package_dir.parent)
        if parent not in sys.path:
            sys.path.insert(0, parent)
        self.name = package_dir.name
        self.ode = importlib.import_module(f"{self.name}.ode")
        self.network = importlib.import_module(f"{self.name}.reaction_network")
        self._observable = importlib.import_module(f"{self.name}.observable")

    @property
    def params(self) -> dict[str, float]:
        return dict(zip(self.ode.C.NAMES, self.ode.param_values()))

    @property
    def initial(self) -> dict:
        return dict(zip(self.ode.V.NAMES, self.ode.initial_values()))

    def fluxes(self) -> dict:
        flux = self.network.ReactionNetwork.flux
        return dict(flux(0, self.ode.initial_values(), self.ode.param_values()))

    def dydt(self) -> dict:
        de = self.ode.DifferentialEquation({})
        values = de.diffeq(0, self.ode.initial_values(), *self.ode.param_values())
        return dict(zip(self.ode.V.NAMES, values))

    def new_observable(self):
        return self._observable.Observable()

    def simulate(self) -> np.ndarray:
        problem = self.new_observable()
        problem.simulate(self.ode.param_values(), self.ode.initial_values())
        return problem.simulations


def assert_same_values(matcher: dict, parser: dict) -> None:
    assert matcher
    assert set(matcher) == set(parser)
    for name, value in matcher.items():
        assert value == pytest.approx(parser[name], rel=1e-9, abs=1e-12), name


@pytest.fixture(scope="module")
def matcher(matcher_dir):
    return Engine(matcher_dir)


@pytest.fixture(scope="module")
def parser(parser_dir):
    return Engine(parser_dir)


@pytest.fixture
def import_rendered(monkeypatch):
    def _import(package_dir: Path, module: str):
        monkeypatch.syspath_prepend(str(package_dir.parent))
        # package names repeat across tests (tmp dirs differ): never reuse a stale import
        for key in [k for k in sys.modules if k.split(".")[0] == package_dir.name]:
            monkeypatch.delitem(sys.modules, key)
        return importlib.import_module(f"{package_dir.name}.{module}")

    return _import


class TestParityWithMatchEngine:
    def test_parameters(self, matcher, parser):
        assert_same_values(matcher.params, parser.params)

    def test_initial_values(self, matcher, parser):
        assert_same_values(matcher.initial, parser.initial)

    def test_fluxes(self, ir_model, matcher, parser):
        # each engine is fed its own x/y0 (consistent with its own C/V index order);
        # matcher keys fluxes by source line, the renderer by reaction id
        matcher_fluxes, parser_fluxes = matcher.fluxes(), parser.fluxes()
        assert set(matcher_fluxes) == set(ir_model.line_to_reaction)
        assert set(parser_fluxes) == set(ir_model.line_to_reaction.values())
        parser_by_line = {
            line: parser_fluxes[reaction_id]
            for line, reaction_id in ir_model.line_to_reaction.items()
        }
        assert_same_values(matcher_fluxes, parser_by_line)

    def test_diffeq(self, matcher, parser):
        assert_same_values(matcher.dydt(), parser.dydt())

    def test_observables_and_conditions(self, matcher, parser):
        matcher_obs, parser_obs = matcher.new_observable(), parser.new_observable()
        # the matcher engine emits a phantom '' observable when none are given;
        # compare the meaningful (named) observables
        assert [o for o in matcher_obs.obs_names if o] == [o for o in parser_obs.obs_names if o]
        assert matcher_obs.conditions == parser_obs.conditions
        assert list(matcher_obs.t) == list(parser_obs.t)

    @pytest.mark.usefixtures("primary_anchor_only")
    def test_full_simulation(self, matcher, parser):
        # solve_ivp may report failure for this stiff system; the trajectories
        # it produces must still agree between the engines
        np.testing.assert_allclose(matcher.simulate(), parser.simulate(), rtol=1e-9, atol=1e-12)


class TestCoreIntegration:
    def test_core_model_accepts_rendered_dir(
        self, parser_dir, parser, ir_model, anchor, monkeypatch
    ):
        # `parser` puts the package on sys.path; create_model imports it by name and
        # runs the C/V index checks on the relative path derived from the package name
        monkeypatch.chdir(parser_dir.parent)
        from biomass.core import create_model

        model_object = create_model(f"parser_{anchor}")
        assert len(model_object.parameters) == len(ir_model.parameters)
        assert len(model_object.species) == len(ir_model.species)
        assert len(model_object.observables) == len(ir_model.observables)


class TestSyntheticModel:
    @pytest.fixture
    def rendered(self, tmp_path, synthetic_model, lang):
        dest = tmp_path / "model"
        render_model(synthetic_model, dest, lang=lang)
        return dest

    def test_flux_lines(self, rendered):
        text = (rendered / "reaction_network.py").read_text()
        assert "v[1] = x[C.kf1] * y[V.A] - x[C.kr1] * y[V.B] * (0.1 / 0.9)" in text
        assert "v[2] = x[C.kf2] * y[V.C2] - x[C.kr2] * y[V.B2] * (0.1 / 0.9)" in text

    def test_diffeq_lines(self, rendered):
        text = (rendered / "ode.py").read_text()
        assert "dydt[V.A] = -v[1]" in text
        assert "dydt[V.C2] = -v[2]" in text

        assert "dydt[V.B] = v[1] * (0.9 / 0.1)" in text
        assert "x[C.kf1] = 1.0" in text
        assert "x[C.kr1] = 2.0" in text

        assert "x[C.kr2] = 2.0" in text
        assert "y0[V.A] = 0.0" in text

    def test_param_and_species_lists(self, rendered):
        params = (rendered / "name2idx" / "parameters.py").read_text()
        for name in ("kf1", "kr1", "kf2", "kr2"):
            assert f'"{name}",' in params
        species = (rendered / "name2idx" / "species.py").read_text()
        for name in ("A", "B", "C2", "B2"):
            assert f'"{name}",' in species

    def test_search_param_constraints(self, rendered):
        text = (rendered / "search_param.py").read_text()
        assert "C.kf1," in text
        assert "# C.kf2," in text
        assert "# C.kr2," in text
        assert "x[C.kf2] = x[C.kf1]" in text
        assert "x[C.kr2] = x[C.kr1]" in text

    def test_observable(self, rendered):
        text = (rendered / "observable.py").read_text()
        assert "self.t: range = range(0, 50+1)" in text
        assert "'Total'," in text
        assert "'c1'," in text
        assert "if condition == 'c1':" in text
        assert "y0[V.A] = 1.5" in text
        assert "x[C.kf1] = 2.5" in text
        assert "self.simulations[self.obs_names.index('Total'), i] = (" in text
        assert "sol.y[V.A] + sol.y[V.B]" in text

    def test_default_condition_when_none_given(self, tmp_path, build_model, lang):
        dest = tmp_path / "model"
        render_model(build_model("A <--> B"), dest, lang=lang)
        text = (dest / "observable.py").read_text()
        assert "'control'," in text
        assert "if condition == 'control':\n                pass" in text
        assert "else:\n                pass" in text

    def test_rendered_model_runs(self, rendered, import_rendered):
        ode = import_rendered(rendered, "ode")
        problem = import_rendered(rendered, "problem").OptimizationProblem()
        x, y0 = ode.param_values(), ode.initial_values()
        y0[ode.V.A] = 1.5
        assert all(np.isfinite(problem.diffeq(0, y0, *x)))
        problem.simulate(x, y0)


class TestFosModel:
    @pytest.fixture
    def rendered(self, tmp_path, build_model, lang):
        text = (Path(__file__).parent / "fixtures" / "fos_model.txt").read_text()
        dest = tmp_path / "fos"
        render_model(build_model(text), dest, lang=lang)
        return dest

    def test_renders_and_runs(self, rendered, import_rendered):
        ode = import_rendered(rendered, "ode")
        problem = import_rendered(rendered, "problem").OptimizationProblem()
        x, y0 = ode.param_values(), ode.initial_values()
        assert all(np.isfinite(problem.diffeq(0, y0, *x)))
        assert len(problem.obs_names) == 8
        assert problem.conditions == ["EGF", "HRG"]

    def test_constraint_lines(self, rendered):
        text = (rendered / "search_param.py").read_text()
        assert "x[C.kf19] = x[C.kf18]" in text
        assert "x[C.kr19] = x[C.kr18]" in text

        assert "x[C.kf41] = x[C.kf40]" in text
        assert "x[C.kr41] = x[C.kr40]" in text

        assert "x[C.kf53] = x[C.kf48]" in text
        assert "x[C.kr53] = x[C.kr48]" not in text


class TestTransientConditions:
    @pytest.fixture
    def rendered(self, tmp_path, transient_model, lang):
        dest = tmp_path / "model"
        render_model(transient_model, dest, lang=lang)
        return dest

    def test_copy_lines_and_ordering(self, rendered):
        text = (rendered / "observable.py").read_text()
        simulate = text.index("def simulate(")
        # working copies come before the unperturbed prologue
        copy_x = text.index("x = x.copy()", simulate)
        copy_y0 = text.index("y0 = y0.copy()", simulate)
        prologue = text.index("# unperturbed steady state")
        statements = text.index("y0[V.A] = 10.0", prologue)
        relax = text.index("get_steady_state(", prologue)
        guard = text.index("return False", relax)
        base_x = text.index("x_base = x.copy()", prologue)
        base_y0 = text.index("y0_base = y0.copy()", prologue)
        loop = text.index("for i, condition in enumerate(self.conditions):")
        # per-iteration forks come before the first condition branch
        fork_x = text.index("x = x_base.copy()", loop)
        fork_y0 = text.index("y0 = y0_base.copy()", loop)
        high_kf = text.index("if condition == 'high_kf':", loop)
        high_init = text.index("if condition == 'high_init':", loop)
        assert copy_x < copy_y0 < prologue < statements < relax < guard < base_x < base_y0 < loop
        assert loop < fork_x < fork_y0 < high_kf < high_init

    def test_condition_assignments_do_not_leak(self, rendered, import_rendered, monkeypatch):
        ode = import_rendered(rendered, "ode")
        obs_module = import_rendered(rendered, "observable")
        seen = []

        def fake_solve(diffeq, y0, t, x):
            seen.append((list(x), list(y0)))
            return SimpleNamespace(y=np.zeros(len(ode.V.NAMES)))

        monkeypatch.setattr(obs_module, "solve_ode", fake_solve)
        problem = obs_module.Observable()
        assert problem.simulate(ode.param_values(), ode.initial_values()) is not False
        assert len(seen) == len(problem.conditions) == 2

        kf1, kr1 = ode.C.NAMES.index("kf1"), ode.C.NAMES.index("kr1")
        A, B = ode.V.NAMES.index("A"), ode.V.NAMES.index("B")
        c1 = problem.conditions.index("high_kf")
        c2 = problem.conditions.index("high_init")

        high_kf = seen[c1]
        assert high_kf[0][kf1] == 2.5
        assert high_kf[0][kr1] == 2.0
        assert high_kf[1][A] == 10.0
        assert high_kf[1][B] == 5.0

        high_init = seen[c2]
        assert high_init[0][kf1] == 1.0
        assert high_init[0][kr1] == 2.0
        assert high_init[1][A] == 3.0
        assert high_init[1][B] == 5.0

    def test_simulate_does_not_mutate_inputs(self, rendered, import_rendered, monkeypatch):
        ode = import_rendered(rendered, "ode")
        obs_module = import_rendered(rendered, "observable")
        monkeypatch.setattr(
            obs_module,
            "solve_ode",
            lambda diffeq, y0, t, x: SimpleNamespace(y=np.zeros(len(ode.V.NAMES))),
        )
        x = ode.param_values()
        y0 = ode.initial_values()
        x_ref, y0_ref = list(x), list(y0)
        problem = obs_module.Observable()
        assert problem.simulate(x, y0) is not False
        assert x == x_ref
        assert y0 == y0_ref


class TestTransientConditionsMatchEngine:
    def test_condition_assignments_do_not_leak(
        self, transient_matcher_dir, import_rendered, monkeypatch
    ):
        ode = import_rendered(transient_matcher_dir, "ode")
        obs_module = import_rendered(transient_matcher_dir, "observable")
        seen = []

        def fake_solve(diffeq, y0, t, x):
            seen.append((list(x), list(y0)))
            return SimpleNamespace(y=np.zeros(len(ode.V.NAMES)))

        monkeypatch.setattr(obs_module, "solve_ode", fake_solve)
        problem = obs_module.Observable()
        assert problem.simulate(ode.param_values(), ode.initial_values()) is not False
        assert len(seen) == len(problem.conditions) == 2

        kf1, kr1 = ode.C.NAMES.index("kf1"), ode.C.NAMES.index("kr1")
        A, B = ode.V.NAMES.index("A"), ode.V.NAMES.index("B")
        c1 = problem.conditions.index("high_kf")
        c2 = problem.conditions.index("high_init")

        high_kf = seen[c1]
        assert high_kf[0][kf1] == 2.5
        assert high_kf[0][kr1] == 2.0
        assert high_kf[1][A] == 10.0
        assert high_kf[1][B] == 5.0

        high_init = seen[c2]
        assert high_init[0][kf1] == 1.0
        assert high_init[0][kr1] == 2.0
        assert high_init[1][A] == 3.0
        assert high_init[1][B] == 5.0

    def test_simulate_does_not_mutate_inputs(
        self, transient_matcher_dir, import_rendered, monkeypatch
    ):
        ode = import_rendered(transient_matcher_dir, "ode")
        obs_module = import_rendered(transient_matcher_dir, "observable")
        monkeypatch.setattr(
            obs_module,
            "solve_ode",
            lambda diffeq, y0, t, x: SimpleNamespace(y=np.zeros(len(ode.V.NAMES))),
        )
        x = ode.param_values()
        y0 = ode.initial_values()
        x_ref, y0_ref = list(x), list(y0)
        problem = obs_module.Observable()
        assert problem.simulate(x, y0) is not False
        assert x == x_ref
        assert y0 == y0_ref


class TestConstrainedParamDefaults:
    TEXT = "A <--> B | kf=2.5, kr=3\nC <--> D | 1\n"

    @pytest.fixture
    def rendered(self, tmp_path, build_model, lang):
        dest = tmp_path / "model"
        render_model(build_model(self.TEXT), dest, lang=lang)
        return dest

    def test_param_values_use_source_value(self, rendered, import_rendered):
        ode = import_rendered(rendered, "ode")
        params = dict(zip(ode.C.NAMES, ode.param_values()))
        assert params["kf1"] == 2.5
        assert params["kr1"] == 3.0
        assert params["kf2"] == 2.5
        assert params["kr2"] == 3.0

    def test_ode_carries_constraint_comment(self, rendered):
        text = (rendered / "ode.py").read_text()
        assert "x[C.kf2] = 2.5  # constrained by kf1" in text
        assert "x[C.kr2] = 3.0  # constrained by kr1" in text

    def test_search_param_constraints_unchanged(self, rendered):
        text = (rendered / "search_param.py").read_text()
        assert "x[C.kf2] = x[C.kf1]" in text
        assert "x[C.kr2] = x[C.kr1]" in text

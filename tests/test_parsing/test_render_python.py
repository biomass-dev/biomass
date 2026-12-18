import importlib
import sys
from pathlib import Path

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

        assert "x[C.kr2] = 1.0" in text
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
        assert problem.conditions == ["unperturbed", "EGF", "HRG"]

    def test_constraint_lines(self, rendered):
        text = (rendered / "search_param.py").read_text()
        assert "x[C.kf19] = x[C.kf18]" in text
        assert "x[C.kr19] = x[C.kr18]" in text

        assert "x[C.kf41] = x[C.kf40]" in text
        assert "x[C.kr41] = x[C.kr40]" in text

        assert "x[C.kf53] = x[C.kf48]" in text
        assert "x[C.kr53] = x[C.kr48]" not in text


class TestFittingDataRendering:
    @pytest.fixture
    def rendered(self, tmp_path, synthetic_model):
        from biomass.construction.io.fitting_data import read_fitting_data

        csv_path = tmp_path / "data.csv"
        csv_path.write_text(
            "condition,observable,time,value,error\n"
            "c1,Total,0,1.0,0.1\n"
            "c1,Total,10,2.5,0.2\n"
            "c1,Total,30,0.5,0.05\n",
            encoding="utf-8",
        )
        dest = tmp_path / "model"
        render_model(
            synthetic_model,
            dest,
            lang="python",
            fitting_data=read_fitting_data(str(csv_path)),
        )
        return dest

    def test_set_data_literals(self, rendered):
        text = (rendered / "observable.py").read_text()
        assert "self.experiments[self.obs_names.index('Total')] = {" in text
        assert "'c1': [1.0, 2.5, 0.5]" in text
        assert "self.error_bars[self.obs_names.index('Total')] = {" in text
        assert "'c1': [0.1, 0.2, 0.05]" in text

    def test_grid_index_timepoints(self, rendered):
        # timepoints are simulation-grid indices (time - tspan[0]), as ints
        text = (rendered / "observable.py").read_text()
        assert "'c1': [0, 10, 30]" in text

    def test_get_timepoint_executes(self, rendered, import_rendered):
        mod = import_rendered(rendered, "observable")
        obs = mod.Observable()
        obs.set_data()
        assert obs.experiments[obs.obs_names.index("Total")] == {"c1": [1.0, 2.5, 0.5]}
        assert obs.error_bars[obs.obs_names.index("Total")] == {"c1": [0.1, 0.2, 0.05]}
        assert obs.get_timepoint("Total") == {"c1": [0, 10, 30]}

    def test_unknown_observable_falls_back(self, rendered, import_rendered):
        mod = import_rendered(rendered, "observable")
        obs = mod.Observable()
        with pytest.raises(AssertionError):
            obs.get_timepoint("NotAnObservable")

    def test_no_data_renders_stub(self, tmp_path, synthetic_model, lang):
        dest = tmp_path / "model"
        render_model(synthetic_model, dest, lang=lang)
        text = (dest / "observable.py").read_text()
        assert "def set_data(self) -> None:\n        pass" in text

    def test_partial_errors_rejected(self, tmp_path, synthetic_model):
        from biomass.construction.io.fitting_data import FittingData, FittingDataPoint

        data = FittingData(
            columns=(),
            points={
                ("Total", "c1"): [
                    FittingDataPoint(0.0, 1.0, 0.1),
                    FittingDataPoint(10.0, 2.5),
                ]
            },
        )
        with pytest.raises(ValueError, match="mixes rows with and without"):
            render_model(synthetic_model, tmp_path / "model", lang="python", fitting_data=data)

    def test_nonzero_tspan_start(self, tmp_path, build_model):
        from biomass.construction.io.fitting_data import read_fitting_data

        model = build_model(
            "A translocates to C (0.9, 0.1) <--> B | kf=1, kr=2\n"
            "@obs Total: u[A] + u[B]\n"
            "@sim tspan: [10, 60]\n"
            "@sim condition c1: init[A] = 1.5; p[kf1] = 2.5\n"
        )
        csv_path = tmp_path / "data.csv"
        # t=10 is tspan start; t=20 is grid index 10
        csv_path.write_text(
            "condition,observable,time,value\n" "c1,Total,10,1.0\n" "c1,Total,20,2.5\n",
            encoding="utf-8",
        )
        dest = tmp_path / "model"
        render_model(model, dest, lang="python", fitting_data=read_fitting_data(str(csv_path)))
        text = (dest / "observable.py").read_text()
        # grid indices are relative to tspan[0], not absolute times
        assert "'c1': [0, 10]" in text
        assert "'c1': [1.0, 2.5]" in text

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
        render_model(model, dest, lang="python", fitting_data=read_fitting_data(str(csv_path)))
        text = (dest / "observable.py").read_text()
        block = text.split("self.experiments[self.obs_names.index('Total')] = {")[1].split("}")[0]
        assert block.index("'c1'") < block.index("'c2'")

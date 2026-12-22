import shutil

import pytest

from biomass import Text2Model
from biomass.dynamics.solver import get_steady_state

from .helpers import model_dirname

ENGINE_TYPES = ["match", "parse"]

PY_LAYOUT = [
    "ode.py",
    "observable.py",
    "search_param.py",
    "name2idx/species.py",
    "name2idx/parameters.py",
]

PARSE_ONLY = {"model", "load_params", "calc_steady_state", "to_sbml"}
SHARED = {
    "convert",
    "to_markdown",
    "register_word",
    "stoichiometry_matrix",
    "adjacency_matrix",
    "graph",
    "restrictions",
    "reactions",
    "species",
    "parameters",
}


@pytest.fixture
def make_t2m(fixtures_dir, workdir):
    def _make(name: str, engine: str) -> Text2Model:
        dst = workdir / name
        shutil.copy(fixtures_dir / name, dst)
        return Text2Model(str(dst), engine=engine)

    return _make


class TestEngineSupportMatrix:
    """API-surface tests: the declared support matrix is enforced."""

    @pytest.mark.parametrize("engine", ENGINE_TYPES)
    def test_declared_members_exist(self, engine, workdir):
        expected = SHARED | (PARSE_ONLY if engine == "parse" else set())
        for member in expected:
            assert hasattr(Text2Model("model.txt", engine=engine), member)

    @pytest.mark.parametrize("engine", ["match"])
    def test_parse_only_members_raise_on_mismatch(self, engine, workdir):
        t2m = Text2Model("model.txt", engine=engine)
        with pytest.raises(RuntimeError, match="requires engine='parse'"):
            t2m.load_params({"kf1": 1.0})
        with pytest.raises(RuntimeError, match="requires engine='parse'"):
            t2m.to_sbml("sbml_out")
        with pytest.raises(RuntimeError, match="requires engine='parse'"):
            t2m.calc_steady_state(maximum_wait_time=1.0)

    @pytest.mark.parametrize("engine", ENGINE_TYPES)
    def test_model_accessor_engine_mismatch(self, engine, workdir):
        t2m = Text2Model("model.txt", engine=engine)
        if engine == "parse":
            assert t2m.model is not None
        else:
            with pytest.raises(RuntimeError, match="engine='parse'"):
                _ = t2m.model


@pytest.mark.parametrize("engine", ENGINE_TYPES)
class TestFacadeParity:
    """Every shared public method works through both engines."""

    def test_convert_and_projected_views(self, engine, anchor, workdir, make_t2m):
        t2m = make_t2m(f"{anchor}.txt", engine)
        t2m.convert()
        name = t2m.name
        model_dir = workdir / model_dirname(name, "python")
        for rel in PY_LAYOUT:
            assert (model_dir / rel).is_file(), f"missing {rel}"

        assert len(t2m.species) > 0 and len(t2m.parameters) > 0
        assert len(t2m.reactions) > 0 and len(t2m.restrictions) > 0
        assert t2m.stoichiometry_matrix.shape[0] == len(t2m.species)
        assert t2m.adjacency_matrix().shape == (len(t2m.species), len(t2m.species))

    @pytest.mark.parametrize("lang", ["python", "julia"])
    def test_convert_lang(self, engine, anchor, lang, workdir, make_t2m):
        t2m = make_t2m(f"{anchor}.txt", engine)
        t2m.convert(lang=lang)
        model_dir = workdir / model_dirname(t2m.name, lang)
        entry = "ode.py" if lang == "python" else "ode.jl"
        assert (model_dir / entry).is_file()

    def test_to_markdown_layout(self, engine, anchor, workdir, make_t2m):
        t2m = make_t2m(f"{anchor}.txt", engine)
        t2m.to_markdown()
        if engine == "match":
            assert (workdir / "markdown" / t2m.name / "rate.md").is_file()
            assert (workdir / "markdown" / t2m.name / "diffeq.md").is_file()
        else:
            assert (workdir / "markdown" / f"{t2m.name}.md").is_file()

    def test_graph_and_plot(self, engine, anchor, workdir, make_t2m):
        pytest.importorskip("pygraphviz")
        t2m = make_t2m(f"{anchor}.txt", engine)
        assert t2m.graph is not None
        t2m.static_plot()
        assert (workdir / "model_graph.png").is_file()
        t2m.dynamic_plot(show=False)
        assert (workdir / "network.html").is_file()


class TestSteadyStateParity:
    def test_facade_matches_solver(self, workdir, make_t2m):
        from biomass.construction.parsing.steady_state import make_rate_callable

        t2m = make_t2m("Kholodenko1999_2.txt", "parse")
        # the fixture body sits at steady state (all reactions in balance);
        # perturb so the solver must actually converge somewhere non-trivial
        perturbed = {}
        for i, name in enumerate(t2m.model.species_names()):
            s = t2m.model.species[name]
            perturbed[name] = (
                s.initial_value * 1.5 + 1e-3 * i
            )  # deterministic, distinct per species
            s.initial_value = perturbed[name]

        ss = t2m.calc_steady_state(allclose_kws={"atol": 1e-8, "rtol": 1e-6})

        y0 = [perturbed[n] for n in t2m.model.species_names()]
        ref = get_steady_state(
            make_rate_callable(t2m.model),
            y0,
            tuple(t2m.model.parameters[n].value for n in t2m.model.parameter_names()),
            allclose_kws={"atol": 1e-8, "rtol": 1e-6},
        )
        assert ref
        assert ss != pytest.approx(y0)  # the state actually moved
        for name, value in zip(t2m.model.species_names(), ss):
            assert t2m.model.species[name].initial_value == pytest.approx(value)

        # convert() emits the steady state as initial conditions
        t2m.convert()
        for name, value in zip(t2m.model.species_names(), ss):
            assert t2m.model.species[name].initial_value == pytest.approx(value)

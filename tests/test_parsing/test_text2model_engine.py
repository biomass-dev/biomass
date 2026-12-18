import importlib
import re
import shutil
import sys

import numpy as np
import pytest

from biomass.construction import Text2Model
from biomass.construction.io import export_fitted_params, read_params
from biomass.construction.parsing.parser import ParseError
from biomass.construction.parsing.reaction_types import DEFAULT_REGISTRY

from .helpers import CUSTOM_WORD


@pytest.fixture
def _import_ode(workdir, monkeypatch):
    def _purge():
        for name in [m for m in sys.modules if m == "model" or m.startswith("model.")]:
            del sys.modules[name]

    def _import():
        monkeypatch.syspath_prepend(str(workdir))
        _purge()
        return importlib.import_module("model.ode")

    yield _import
    _purge()


def _dydt_by_name(ode_module) -> dict[str, float]:
    return dict(
        zip(
            ode_module.V.NAMES,
            ode_module.DifferentialEquation({}).diffeq(
                0, ode_module.initial_values(), *ode_module.param_values()
            ),
        )
    )


def _printed_routes(output):
    return {
        frozenset(line.split(", ")) for line in re.findall(r"^\{([^{}]+)\}$", output, re.MULTILINE)
    }


class TestEngineSelection:
    def test_default_engine_is_match(self, workdir):
        Text2Model("model.txt").convert()
        ode = (workdir / "model" / "ode.py").read_text()
        # previous formatting: unary minus with space
        assert "dydt[V.A] = - v[1]" in ode

    def test_parser_engine(self, workdir):
        Text2Model("model.txt", engine="parse").convert()
        ode = (workdir / "model" / "ode.py").read_text()
        assert "dydt[V.A] = -v[1]" in ode
        assert "x[C.kf1] = 2.0" in ode
        assert (workdir / "model" / "search_param.py").is_file()

    def test_engines_agree_numerically(self, workdir, _import_ode):
        # the same text through both engines (sequentially into the same
        # directory) must produce equivalent models
        Text2Model("model.txt").convert()
        match_dydt = _dydt_by_name(_import_ode())
        Text2Model("model.txt", engine="parse").convert(overwrite=True)
        parser_dydt = _dydt_by_name(_import_ode())
        for name, value in match_dydt.items():
            assert parser_dydt[name] == pytest.approx(value, rel=1e-9, abs=1e-12)
        # the shared flux line format appears in both outputs
        flux_line = "x[C.kf1] * y[V.A] * y[V.B] - x[C.kr1] * y[V.AB]"
        assert flux_line in (workdir / "model" / "reaction_network.py").read_text()

    def test_engine_validation(self, workdir):
        with pytest.raises(ValueError, match="engine must be either"):
            Text2Model("model.txt", engine="other").convert()

    def test_show_restrictions_both_engines(self, workdir, capsys):
        # show_restrictions works with both engines
        Text2Model("model.txt", engine="parse").convert(show_restrictions=True)
        out = capsys.readouterr().out
        assert "No cyclic reaction routes." in out

        Text2Model("model.txt").convert(show_restrictions=True, overwrite=True)
        out = capsys.readouterr().out
        assert "No cyclic reaction routes." in out

    def test_show_restrictions_prints_routes(self, workdir, fixtures_dir, capsys):
        # a model with cyclic pathways: the parser engine prints the
        # restrictions (via the bridge). The existing algorithm iterates over a
        # set of components, so the exact number of routes is not deterministic;
        # we assert that all unique routes are present in the output.
        expected_routes = {
            frozenset(route)
            for route in [
                {"10", "11", "12", "9"},
                {"12", "17", "19", "24"},
                {"12", "21", "22", "23"},
                {"15", "17", "18", "21"},
                {"15", "20", "23", "24"},
                {"18", "19", "20", "22"},
            ]
        }

        shutil.copy(fixtures_dir / "Kholodenko1999_2.txt", workdir / "model.txt")
        Text2Model("model.txt", engine="parse").convert(show_restrictions=True)
        out = capsys.readouterr().out
        assert "Thermodynamic restrictions" in out
        assert _printed_routes(out) == expected_routes

        capsys.readouterr()
        Text2Model("model.txt").convert(show_restrictions=True, overwrite=True)
        out = capsys.readouterr().out
        assert "Thermodynamic restrictions" in out
        assert _printed_routes(out) == expected_routes

    def test_model_info_printing(self, workdir, capsys):
        Text2Model("model.txt", engine="parse").convert()
        out = capsys.readouterr().out
        assert "1 reactions" in out
        assert "3 species" in out
        assert "2 parameters" in out

    def test_engine_validated_at_construction(self, workdir):
        with pytest.raises(
            ValueError, match="engine must be either 'match' or 'parse', got 'other'."
        ):
            Text2Model("model.txt", engine="other")

    def test_engine_kwargs_land_correctly(self, workdir):
        with pytest.warns(UserWarning, match="similarity_threshold is ignored"):
            # engine='parse' ignores similarity_threshold with a warning
            model = Text2Model("model.txt", similarity_threshold=0.5, engine="parse")
        assert (model.engine, model.similarity_threshold) == ("parse", 0.5)
        model.convert()
        assert (workdir / "model" / "ode.py").is_file()

    def test_optional_args_are_keyword_only(self, workdir):
        # only input_txt is positional; passing similarity_threshold/lang/engine
        # positionally is a TypeError
        with pytest.raises(TypeError):
            Text2Model("model.txt", 0.5)
        with pytest.raises(TypeError):
            Text2Model("model.txt", "julia")
        with pytest.raises(TypeError):
            Text2Model("model.txt", "julia", "parse")

    def test_convert_rejects_engine_kwarg(self, workdir):
        # engine is no longer a convert() parameter
        with pytest.raises(TypeError):
            Text2Model("model.txt").convert(engine="parse")

    def test_constructor_lang_deprecated_but_works(self, workdir):
        with pytest.warns(DeprecationWarning, match=r"convert\(lang=\.\.\.\)"):
            model = Text2Model("model.txt", lang="julia")
        assert model.lang == "julia"  # alias still lands
        model.convert()  # falls back to self.lang
        assert (workdir / "model_jl" / "ode.jl").is_file()

    def test_convert_lang_precedence_over_constructor(self, workdir):
        with pytest.warns(DeprecationWarning, match=r"convert\(lang=\.\.\.\)"):
            model = Text2Model("model.txt", lang="julia")
        assert model.lang == "julia"
        model.convert(lang="python")  # convert() kwarg takes precedence
        assert (workdir / "model" / "ode.py").is_file()

    def test_similarity_threshold_is_validated(self, workdir):
        for value in (-0.1, 0.0, 1.0, 1.5):
            with pytest.raises(ValueError, match="similarity_threshold must lie within"):
                Text2Model("model.txt", similarity_threshold=value)

        for value in (0.01, 0.5, 0.99):
            Text2Model("model.txt", similarity_threshold=value)

    def test_parse_engine_default_does_not_warn(self, workdir):
        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("error", UserWarning)
            Text2Model("model.txt", engine="parse")

        # passing None is equivalent to _UNSET: no warning even with engine='parse'
        with warnings.catch_warnings():
            warnings.simplefilter("error", UserWarning)
            model = Text2Model("model.txt", engine="parse", similarity_threshold=None)
        assert model.similarity_threshold == 0.7


class TestEngineJulia:
    def test_parser_engine_julia_layout(self, workdir):
        Text2Model("model.txt", engine="parse").convert(lang="julia")
        jl_dir = workdir / "model_jl"
        for name in (
            "ode.jl",
            "observable.jl",
            "simulation.jl",
            "search_param.jl",
            "experimental_data.jl",
            "problem.jl",
            "name2idx/parameters.jl",
            "name2idx/species.jl",
        ):
            assert (jl_dir / name).is_file(), f"missing {name}"
        assert not (jl_dir / "ode.py").exists()

    def test_julia_flux_lines_match(self, workdir):
        Text2Model("model.txt").convert(lang="julia")
        match_ode = (workdir / "model_jl" / "ode.jl").read_text()
        Text2Model("model.txt", engine="parse").convert(lang="julia", overwrite=True)
        parser_ode = (workdir / "model_jl" / "ode.jl").read_text()
        flux_line = "v[1] = p[C.kf1] * u[V.A] * u[V.B] - p[C.kr1] * u[V.AB]"
        assert flux_line in match_ode
        assert flux_line in parser_ode


class TestRegisterWordBridge:
    def test_register_word_feeds_parser_engine(
        self, workdir, fixtures_dir, restore_default_registry
    ):
        # the same API call also registers on the parsing
        # registry, so `engine="parse"` understands the word
        shutil.copy(fixtures_dir / "michaelis_menten.txt", workdir / "model.txt")
        model = Text2Model("model.txt", engine="parse")
        model.register_word({"dissociate": [CUSTOM_WORD]})
        model.convert()
        fluxes = (workdir / "model" / "reaction_network.py").read_text()
        # line 2: ES releases <--> E and P (mass action)
        assert "v[2] = x[C.kf2] * y[V.ES] - x[C.kr2] * y[V.E] * y[V.P]" in fluxes

    def test_parse_word_double_registration_is_idempotent(
        self, workdir, fixtures_dir, restore_default_registry
    ):
        shutil.copy(fixtures_dir / "michaelis_menten.txt", workdir / "model.txt")
        model = Text2Model("model.txt", engine="parse")
        model.register_word({"dissociate": [CUSTOM_WORD]})
        model.register_word({"dissociate": [CUSTOM_WORD]})
        model.convert()
        assert model._registry.get(CUSTOM_WORD).name == "dissociate"

    def test_parse_word_conflict_reports_conflicting_rule(
        self, workdir, fixtures_dir, restore_default_registry
    ):
        shutil.copy(fixtures_dir / "michaelis_menten.txt", workdir / "model.txt")
        model = Text2Model("model.txt", engine="parse")
        model.register_word({"dissociate": [CUSTOM_WORD]})
        with pytest.raises(ValueError, match="already registered for the rule 'dissociate'"):
            model.register_word({"bind": [CUSTOM_WORD]})

    def test_match_registration_does_not_leak_into_parse(
        self, workdir, fixtures_dir, restore_default_registry
    ):
        shutil.copy(fixtures_dir / "michaelis_menten.txt", workdir / "model.txt")
        m = Text2Model("model.txt")
        m.register_word({"dissociate": ["releases"]})
        p = Text2Model("model.txt", engine="parse")
        with (
            pytest.raises(ParseError),
            pytest.warns(UserWarning, match="unrecognized reaction verb 'releases'"),
        ):
            p.convert()

    def test_match_only_rule_does_not_break_bridge(self, workdir):
        model = Text2Model("model.txt", engine="parse")
        model.register_word({"_bind_and_dissociate": ["my_custom_word"]})
        model.convert()
        assert (workdir / "model" / "ode.py").is_file()


class TestSynDirectiveEndToEnd:
    def test_syn_directive_makes_text_self_contained(self, write_model):
        text = "@syn releases: dissociate\nES releases <--> E and P\n"
        workdir = write_model(text)
        Text2Model("model.txt", engine="parse").convert()
        fluxes = (workdir / "model" / "reaction_network.py").read_text()
        assert "v[1] = x[C.kf2] * y[V.ES] - x[C.kr2] * y[V.E] * y[V.P]" in fluxes
        assert CUSTOM_WORD not in DEFAULT_REGISTRY


class TestDialectGaps:
    def test_old_dialect_file_raises_parse_error(self, workdir, old_fixtures_dir):
        # verb forms ("RPLP is dissociated into RP and PLCgP") are not in
        # the parser grammar
        shutil.copy(old_fixtures_dir / "Kholodenko1999.txt", workdir / "model.txt")
        with pytest.raises(ParseError, match="Line 7"):
            Text2Model("model.txt", engine="parse").convert()

        Text2Model("model.txt").convert(overwrite=True)
        assert (workdir / "model" / "ode.py").is_file()


class TestToMarkdownDelegation:
    def test_parse_engine_writes_single_markdown_file(self, workdir):
        (workdir / "model.txt").write_text("@rxn A --> B: p[k1] * u[A] | k1=2\n")
        Text2Model("model.txt", engine="parse").to_markdown()
        assert (workdir / "markdown" / "model.md").is_file()
        assert not (workdir / "markdown" / "model").is_dir()


class TestReactionView:
    def test_view_renders_flux_lines(self, workdir):
        t2m = Text2Model("model.txt", engine="parse")
        rxns = t2m.reactions
        assert len(rxns) == 1
        assert rxns[0] == "v[1] = x[C.kf1] * y[V.A] * y[V.B] - x[C.kr1] * y[V.AB]"
        assert rxns[0:1] == [rxns[0]]
        assert list(rxns) == [rxns[0]]
        assert rxns.index(rxns[0]) == 0

    def test_view_exposes_structured_reaction(self, workdir):
        rxns = Text2Model("model.txt", engine="parse").reactions
        ir_rxn = rxns.reaction(0)
        assert ir_rxn.rule == "bind"
        assert ir_rxn.parameters == ("kf1", "kr1")


def _make_paramset(dir_path, generation, values, fitness):
    """Fabricate out/<id>/{generation,fit_param<gen>,best_fitness}.npy."""
    dir_path.mkdir(parents=True, exist_ok=True)
    np.save(dir_path / "generation.npy", generation)
    np.save(dir_path / f"fit_param{generation}.npy", np.asarray(values, dtype=float))
    np.save(dir_path / "best_fitness.npy", np.asarray(fitness))


class TestLoadParams:
    def test_match_engine_raises(self, workdir):
        with pytest.raises(RuntimeError, match="requires engine='parse'"):
            Text2Model("model.txt").load_params({"kf1": 3.5})

    def test_csv_source(self, workdir):
        (workdir / "p.csv").write_text("parameter,value\nkf1,3.5\n")
        t2m = Text2Model("model.txt", engine="parse")
        t2m.load_params("p.csv")
        assert t2m.model.parameters["kf1"].value == 3.5
        t2m.convert()
        assert "x[C.kf1] = 3.5" in (workdir / "model" / "ode.py").read_text()

    def test_pathlike_source(self, workdir):
        (workdir / "p.csv").write_text("parameter,value\nkf1,1.5\n")
        t2m = Text2Model("model.txt", engine="parse")
        t2m.load_params(workdir / "p.csv")
        assert t2m.model.parameters["kf1"].value == 1.5

    def test_mapping_source(self, workdir):
        t2m = Text2Model("model.txt", engine="parse")
        t2m.load_params({"kf1": 2.5})
        assert t2m.model.parameters["kf1"].value == 2.5

    def test_bare_sequence_warns_and_assigns(self, workdir):
        t2m = Text2Model("model.txt", engine="parse")
        names = t2m.model.parameter_names()
        with pytest.warns(
            UserWarning, match="Passing a bare array of parameter values is ambiguous"
        ):
            t2m.load_params([7.0, 8.0])
        assert dict(zip(names, [7.0, 8.0])) == {n: t2m.model.parameters[n].value for n in names}

    def test_numpy_array_warns_and_assigns(self, workdir):
        t2m = Text2Model("model.txt", engine="parse")
        names = t2m.model.parameter_names()
        with pytest.warns(
            UserWarning, match="Passing a bare array of parameter values is ambiguous"
        ):
            t2m.load_params(np.array([7.0, 8.0]))
        assert dict(zip(names, [7.0, 8.0])) == {n: t2m.model.parameters[n].value for n in names}

    def test_bare_sequence_length_mismatch(self, workdir):
        t2m = Text2Model("model.txt", engine="parse")
        with (
            pytest.warns(UserWarning),
            pytest.raises(ValueError, match="Expected 2 parameter values"),
        ):
            t2m.load_params([1.0])

    def test_unknown_name_raises_and_ir_unchanged(self, workdir):
        t2m = Text2Model("model.txt", engine="parse")
        before = t2m.model.parameters["kf1"].value
        with pytest.raises(ValueError, match="Unknown parameter name"):
            t2m.load_params({"nope": 1.0})
        assert t2m.model.parameters["kf1"].value == before  # no partial mutation

    def test_wrong_type_raises_typeerror(self, workdir):
        with pytest.raises(TypeError, match="source must be a path"):
            Text2Model("model.txt", engine="parse").load_params(123)

    def test_directory_best_and_index(self, workdir):
        t2m = Text2Model("model.txt", engine="parse")
        t2m.convert()
        model_dir = workdir / "model"
        names = list(t2m.model.parameter_names())
        _make_paramset(model_dir / "out" / "0", 3, [1.0] * len(names), 5.0)
        _make_paramset(model_dir / "out" / "1", 5, [2.0] * len(names), 1.0)

        t2m.load_params(str(model_dir), nth_paramset="best")
        assert all(t2m.model.parameters[n].value == 2.0 for n in names)

        t2m.load_params(str(model_dir), nth_paramset=0)
        assert all(t2m.model.parameters[n].value == 1.0 for n in names)

    def test_pathlike_directory_source(self, workdir):
        t2m = Text2Model("model.txt", engine="parse")
        t2m.convert()
        names = list(t2m.model.parameter_names())
        _make_paramset(workdir / "model" / "out" / "0", 1, [1.0] * len(names), 0.1)
        t2m.load_params(workdir / "model", nth_paramset=0)
        assert all(t2m.model.parameters[n].value == 1.0 for n in names)

    def test_directory_no_fitness_raises(self, workdir):
        (workdir / "model" / "out" / "0").mkdir(parents=True)
        with pytest.raises(FileNotFoundError, match="No best_fitness.npy"):
            Text2Model("model.txt", engine="parse").load_params(str(workdir / "model"))

    def test_short_fit_param_raises(self, workdir):
        t2m = Text2Model("model.txt", engine="parse")
        t2m.convert()
        model_dir = workdir / "model"
        _make_paramset(model_dir / "out" / "0", 1, [1.0], 0.1)
        with pytest.raises(ValueError, match="expects 2 estimated parameters"):
            t2m.load_params(str(model_dir))

    def test_directory_without_estimated_params_raises(self, workdir):
        t2m = Text2Model("model.txt", engine="parse")
        # zero-valued parameters are rendered as commented-out idx_params entries
        for param in t2m.model.parameters.values():
            param.value = 0.0
        t2m.convert()
        _make_paramset(workdir / "model" / "out" / "0", 1, [], 0.0)
        with pytest.raises(ValueError, match="no estimated parameters"):
            t2m.load_params(str(workdir / "model"))

    def test_directory_name_mismatch_raises(self, workdir):
        (workdir / "other.txt").write_text("X phosphorylates Y --> pY | V=1, K=2\n")
        Text2Model("other.txt", engine="parse").convert()
        other_dir = workdir / "other"
        _make_paramset(other_dir / "out" / "0", 1, [1.0, 2.0], 0.5)
        with pytest.raises(ValueError, match="Unknown parameter name"):
            Text2Model("model.txt", engine="parse").load_params(str(other_dir))

    def test_export_fitted_params_roundtrip(self, workdir):
        t2m = Text2Model("model.txt", engine="parse")
        t2m.convert()
        model_dir = workdir / "model"
        names = list(t2m.model.parameter_names())
        _make_paramset(model_dir / "out" / "0", 1, [3.0, 4.0], 0.1)
        path = export_fitted_params(str(model_dir), savedir=str(workdir))
        assert read_params(path) == dict(zip(names, [3.0, 4.0]))
        t2m.load_params(path)
        assert t2m.model.parameters[names[0]].value == 3.0


class TestFittingData:
    @pytest.fixture
    def model_with_obs(self, workdir, write_model):
        write_model(
            "A translocates to C (0.9, 0.1) <--> B | kf=1, kr=2\n"
            "@obs Total: u[A] + u[B]\n"
            "@sim tspan: [0, 50]\n"
            "@sim condition c1: init[A] = 1.5; p[kf1] = 2.5\n"
        )
        return workdir

    def test_accepts_path_like(self, model_with_obs):
        (model_with_obs / "data.csv").write_text(
            "condition,observable,time,value\nc1,Total,0,1.0\n"
        )
        Text2Model("model.txt", engine="parse").convert(fitting_data=model_with_obs / "data.csv")
        text = (model_with_obs / "model" / "observable.py").read_text()
        assert "'c1': [0]" in text

    def test_missing_file_rejected(self, model_with_obs):
        with pytest.raises(FileNotFoundError, match="does not exist"):
            Text2Model("model.txt", engine="parse").convert(fitting_data="foo.csv")

    def test_convert_injects_data(self, model_with_obs):
        (model_with_obs / "data.csv").write_text(
            "condition,observable,time,value\n" "c1,Total,0,1.0\n" "c1,Total,10,2.5\n"
        )
        Text2Model("model.txt", engine="parse").convert(fitting_data="data.csv")
        text = (model_with_obs / "model" / "observable.py").read_text()
        assert "'c1': [0, 10]" in text

    def test_unknown_observable_rejected(self, model_with_obs):
        (model_with_obs / "bad.csv").write_text("condition,observable,time,value\nc1,Nope,0,1.0\n")
        with pytest.raises(ValueError, match="Unknown observable"):
            Text2Model("model.txt", engine="parse").convert(fitting_data="bad.csv")

    def test_match_engine_rejects_data(self, workdir):
        (workdir / "data.csv").write_text("condition,observable,time,value\nc1,Total,0,1.0\n")
        with pytest.raises(RuntimeError, match="engine='parse'"):
            Text2Model("model.txt").convert(fitting_data="data.csv")

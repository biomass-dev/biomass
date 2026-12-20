import os
import sys

import numpy as np
import pytest

from biomass import Model, Text2Model, run_simulation
from biomass.construction.matching.thermodynamic_restrictions import DuplicateError


def test_text2model(sandbox):
    for model in ["michaelis_menten", "Kholodenko1999"]:
        for lang in ["python", "julia"]:
            t2m = Text2Model(sandbox(f"{model}.txt"))
            if model == "michaelis_menten":
                t2m.register_word({"dissociate": ["releases"]})
            t2m.convert(lang=lang)

            if model == "Kholodenko1999":
                # test thermodynamic restrictions
                desired = [
                    {"10", "11", "12", "9"},
                    {"15", "17", "18", "21"},
                    {"18", "19", "20", "22"},
                    {"18", "19", "20", "22"},
                    {"12", "17", "19", "24"},
                    {"15", "20", "23", "24"},
                    {"12", "21", "22", "23"},
                ]
                actual = [set(restriction) for restriction in t2m.restrictions]
                for l1 in actual:
                    assert l1 in desired
                for l2 in desired:
                    assert l2 in actual

    with pytest.raises(DuplicateError):
        Text2Model(sandbox("duplicate_binding.txt")).convert()
    # a failed conversion must not leave a model directory behind
    assert not os.path.isdir("duplicate_binding")


@pytest.mark.parametrize("as_path", [False, True])
def test_convert_accepts_pathlike_savedir(sandbox, tmp_path, as_path):
    sandbox("abc.txt")
    savedir = tmp_path if as_path else str(tmp_path)
    Text2Model(os.path.join(str(tmp_path), "abc.txt")).convert(savedir=savedir)
    assert (tmp_path / "abc").is_dir()


def test_run_simulation(sandbox, monkeypatch):
    for model_name in ["Kholodenko1999", "michaelis_menten"]:
        t2m = Text2Model(sandbox(f"{model_name}.txt"))
        if model_name == "michaelis_menten":
            t2m.register_word({"dissociate": ["releases"]})
        t2m.convert()

        monkeypatch.syspath_prepend(os.getcwd())
        try:
            model = Model(model_name).create()
            run_simulation(model)
            simulated_values = np.load(
                os.path.join(model.path, "simulation_data", "simulations_original.npy")
            )
        finally:
            sys.modules.pop(model_name, None)

        assert np.isfinite(simulated_values).all()
        if model_name == "Kholodenko1999":
            expected = np.load(
                os.path.join(os.path.dirname(__file__), "simulations_original_BN.npy")
            )
            assert np.allclose(simulated_values, expected)


def test_text2markdown(sandbox):
    for model in ["michaelis_menten", "Kholodenko1999"]:
        t2m = Text2Model(sandbox(f"{model}.txt"))
        if model == "michaelis_menten":
            t2m.register_word({"dissociate": ["releases"]})
        t2m.to_markdown()
        assert os.path.isfile(os.path.join("markdown", model, "rate.md"))
        assert os.path.isfile(os.path.join("markdown", model, "diffeq.md"))


def test_text2markdown_rxn_directive(sandbox):
    # the ``@rxn`` prefix must not reach the description column (stripped via ``removeprefix``)
    t2m = Text2Model(sandbox("fos_model.txt"))
    with pytest.warns(DeprecationWarning, match=r"num_reactions is deprecated"):
        t2m.to_markdown(num_reactions=6)
    with open(os.path.join("markdown", "fos_model", "rate.md")) as f:
        assert "|1|ERKc --> pERKc|" in f.read()


def test_julia_models(sandbox):
    necessities = [
        os.path.join("name2idx", "parameters.jl"),
        os.path.join("name2idx", "species.jl"),
        "ode.jl",
        "observable.jl",
        "simulation.jl",
        "experimental_data.jl",
        "search_param.jl",
        "problem.jl",
    ]
    for model in ["michaelis_menten", "Kholodenko1999"]:
        t2m = Text2Model(sandbox(f"{model}.txt"))
        if model == "michaelis_menten":
            t2m.register_word({"dissociate": ["releases"]})
        t2m.convert(lang="julia")
        for file in necessities:
            assert os.path.isfile(os.path.join(f"{model}_jl", file))
